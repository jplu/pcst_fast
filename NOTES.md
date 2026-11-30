# NOTES

## **Design**

1.  **Separation of Concerns:**
    *   **Core vs. Pruning:** The core Goemans-Williamson algorithm is isolated in `PCSTCoreAlgorithm`. Pruning strategies are separate classes (`NoPruner`, `SimplePruner`, `GWPruner`, `StrongPruner`) implementing the `IPruner` interface.
    *   **Interfaces:** The core and the pruners communicate through explicit data structures (`CoreAlgorithmResult`, `PruningInput`, `PruningResult`). Core internals (`pcst_core_internals.h`) are not exposed by `pcst_interfaces.h`.

2.  **Modularity:**
    *   Each component (core algorithm, pruners, logger, data structures) lives in its own files (`.h`/`.cc`).
    *   A new pruning strategy only needs to implement `IPruner`.

3.  **Localized State Management:**
    *   `PCSTCoreAlgorithm` holds only the state of the GW growth phase.
    *   Each pruner owns its internal state (`GWPruner`: `necessary` flags and deletion queue; `StrongPruner`: per-component tree arrays and payoffs).

4.  **Error Handling:** Invalid inputs raise standard exceptions (`std::invalid_argument`, `std::out_of_range`), mapped by pybind11 to `ValueError` / `IndexError`.

5.  **Logging:** A `Logger` class with severity levels (`FATAL` to `TRACE`), created by the Python binding and passed down. Messages are mostly input-validation errors and per-phase information; formatting only happens when the level is enabled.

6.  **Modern C++ (C++23)** and a hierarchical layout (`include/`, `src/`, `tests/`, `bindings/`).

7.  **Testing:** Dedicated tests for the core and for each pruner, end-to-end tests, a performance test, and Python tests (`tests/test_pcst_fast.py`).


## **Encountered Issues**

1. Core Algorithm Output Logic (Fixed)
    *   Issue: The initial refactoring produced different node/edge sets for NoPruning compared to the original code in some rooted cases (Simple2TestRootedNoPruning, Simple4TestRootedNoPruning).
    *   Root Cause: The original "No Pruning" option returned the unfiltered set of edges selected by the core algorithm and built the node set from all endpoints of those edges plus the good nodes (`node_good`). The refactored design initially filtered the edges by `node_good` first.
    *   Resolution: `CoreAlgorithmResult` stores the unfiltered `phase1_edges`; `NoPruner` reproduces the original node set construction; `SimplePruner`, `GWPruner` and `StrongPruner` start from the phase-1 edges whose endpoints pass `initial_node_filter` (the original `phase2_result`).

2. GW Pruning Logic (Fixed)
    *   Issue 1: GW pruning results differed in rooted cases where an edge reached the root cluster through an active-inactive merge (Simple3TestRootedGWPruning). The refactored core recorded merges into the root cluster as inactive-merge events; the original does not (the root cluster is always part of the solution). A first special case in `GWPruner` could still delete the root side when the root cluster had grown (~40% of random rooted instances).
    *   Resolution 1: merges into the root cluster are not inactive-merge events (original behaviour). Covered by `RootedGWKeepsRootWhenRootClusterHasGrown`.
    *   Issue 2: Simple6TestUnRootedGWPruning differed from the original. Resolved: the GW pruner follows the same necessity rule as the original and the test passes with the original expectation (all edges kept).

3. Tie-Breaking (accepted)
    *   Events that happen at exactly the same time can be processed in different orders, which may select different (equally valid) edges. `Medium1TestRootedGWPruning` (many equal costs) pins one such outcome (edge 17 rather than the original's 16). The current event queue resolves ties in its own deterministic order; it reproduces every test expectation. The documented rule that a cluster deactivation wins a tie against an edge event is kept (`TieBetweenEdgeAndDeactivationDeactivatesFirst`).

4. Event Ordering and Floating-Point Tolerances (Fixed)
    *   Issue: The main loop processed an edge event before a cluster deactivation when `edge_time <= cluster_time + 1e-6`, and the merge test also accepted `|remainder| < 1e-6`. Ties favoured merges, time could move backwards, and results depended on the scale of the input.
    *   Resolution: strict `edge_time < cluster_time` and the original relative merge test (`remainder < eps * cost || remainder == 0`). The strong pruner uses the original thresholds. Covered by `TieBetweenEdgeAndDeactivationDeactivatesFirst` and `ResultIsScaleInvariant`.

5. Build and Bindings (Fixed)
    *   `-ffast-math` removed: with finite-math-only the `== infinity()` loop exit was optimised away (crash on infinite prizes). `-march=native` is not used by `setup.py` (portable wheels); only the Makefile benchmark target uses it.
    *   Python edges accept int64 arrays and lists (C-contiguous int32 arrays are used without copy); no process-wide exception translator (it broke exceptions in other pybind11 modules).
    *   OpenMP is no longer used or linked.

6. Non-Terminating Run on Denormal Inputs (Fixed)
    *   Issue (present since the original refactoring): with denormal values (e.g. costs of `5e-324`), half of a remaining edge cost rounds to zero; the edge was rescheduled at the same time forever and unrooted calls never returned.
    *   Resolution: an edge whose next event would not advance time is treated as tight. Covered by `DenormalCostsTerminate`.


## **Performance**

The core loop is bound by the latency of *dependent* random memory accesses (~100 ns each on the
test VM once the working set exceeds a few MB), measured with rdtsc instrumentation on grids of
160k and 1M nodes.

### Core: monotone event queue

Edge-part events live in **one monotone radix queue** (`MonotoneRadixQueue`, radix 256: event times
never go back, so push/pop are amortised O(1) with sequential memory accesses only):

*   **Lazy decrease-key:** an edge part's state carries a version; a new event pushes a new entry
    and older entries are skipped when popped. Deleted parts are invalidated the same way.
*   **Pauses:** a deactivated cluster's parts stop progressing; when it is merged back into an
    active cluster, their events are delayed by the time it was inactive. Pauses are recorded on
    the merge tree and accumulated by the same path compression as moats, with an exact pause
    *count*: an entry whose path count changed since it was created is pushed back with the delay.
*   **Parking:** events popped while their cluster is inactive are parked on the cluster and pushed
    back (delayed) when it resumes. Events of nodes known to be in the root cluster are dropped
    (the root cluster never grows again).
*   **Merges** move no entries.
*   **Prefetch pipeline:** the queue exposes the entries that will be popped next, so their edge
    records and endpoint clusters are fetched ahead. Deeper stages that *load* data in order to
    prefetch further were slower (they stall).
*   **Deactivations** use a second radix queue (FIFO on equal times), with lazy invalidation of
    merged clusters. It is peeked without being reorganised, so that later pushes stay monotone.
*   **Compact records:** 16-byte queue entries, 32-byte `EdgeRec`, `ClusterHot` and `ClusterCold`.
*   **Huge pages:** large arrays use `HugePageAllocator` (2 MiB-aligned, `MADV_HUGEPAGE` on Linux),
    which also skips zero-filling arrays that are fully overwritten.

### Pruners

*   The core records each phase-1 edge's endpoints, cost and inactive-merge event
    (`CoreAlgorithmResult::phase1_edge_data`; optional, hand-built results fall back to the input),
    so the pruners read them sequentially.
*   The adjacency (`AdjacencyGraph`) is built with a stable LSD radix sort: sequential passes
    instead of one random read-modify-write per entry, with rows in phase-1 edge order (the strong
    pruner's floating-point sums and tie-breaking depend on that order).
*   The strong pruner works on flat per-component arrays in BFS order.
*   **GW pruner:** it does no floating-point arithmetic, so its output only depends on sets
    (deleted nodes, necessary clusters), not on any visiting order. On the grids a deletion walk
    removes ~1.02 nodes on average and a merge-tree walk takes ~1.5 steps.
    *   Its own neighbour lists hold node ids only (the deletion walk is a reachability query: no
        costs, no ordering), built on the first deletion in two sequential steps: pairs are
        distributed to at most 2048 buckets by the high bits of their node, then each bucket (in
        cache) is counting sorted into the final arrays.
    *   The necessity flags are a bitmap (cleared in O(#clusters / 64), stays in cache); the
        merge-tree walks read `cluster_merged_into` directly.
    *   The reverse loop prefetches in two stages: at distance 16 the addresses known from the
        edge (deletion flags, parents of the endpoints' singleton clusters, neighbour bounds of
        the inactive node), at distance 8 those that need a value from these lines.
    *   About -40% on the 1M-node grids, -42 to -49% on large trees, caterpillars and stars,
        -9% on a 1.5M-node path (tiny final forest). Outputs identical to the previous version
        on 20,000 random instances (all pruners, also under ASan/UBSan) and 50 large ones.
    *   Tried and dropped: a direct counting sort of the neighbour lists (one random
        read-modify-write per pair: 4x slower at 1M nodes); a copy of `cluster_merged_into` with
        the necessity flag packed in (faster on dense forests, but its O(#clusters) copy made
        large graphs with small forests slower).

### Results

Validated on ~3000 random instances (integer and real valued, rooted/unrooted, self-loops,
multi-edges), edge cases (infinite prizes/costs, zero costs/prizes, huge and tiny values, empty
graphs) and under ASan/UBSan. Real-valued instances give the same outputs as before the queue
redesign; integer-valued ones may resolve ties differently (total PCST objective on the random set:
none +0.46%, simple +0.31%, gw -0.05%, strong -0.05%).

Python, shuffled edges (noisy VM; baseline = `ef53e5b`, phase 1 = `58023c9`, layout and prefetching
with the previous pairing heaps):

| Graph | Mode | Baseline | Phase 1 | Current |
| :-- | :-- | --: | --: | --: |
| 160k nodes / 320k edges | unrooted, none | 1419 ms | 970 ms | 527 ms |
| 160k nodes / 320k edges | rooted, gw | 1217 ms | 917 ms | 524 ms |
| 1M nodes / 2M edges | unrooted, none | 17.2 s | 9.0 s | 4.9 s |
| 1M nodes / 2M edges | unrooted, strong | 17.1 s | 13.8 s | 6.4 s |
| 1M nodes / 2M edges | rooted, strong | 13.8 s | 6.8 s | 4.1 s |

Tried and dropped (no measurable gain): per-cluster array heaps with lazy decrease-key; several
speculative walkers; storing edges sorted by endpoint; bulk loading of the queues; contiguous
per-cluster parked blocks; prefetching parked events on resume.


## **Remaining Improvements**

**I. Performance**

1.  The core remains latency bound: path walks (`get_sums`), edge-event handling, merges and queue
    redistributions each take a significant share. About half of the popped entries do no useful
    work (stale versions, events parked while their cluster is inactive and popped again when it
    resumes); avoiding that would need per-cluster event lists.
2.  The strong pruner traverses each component twice (from an initial root, then from the best
    root); re-rooting the first traversal in place would save one traversal.
3.  **Python output:** results are copied from `std::vector` into new NumPy arrays; returning arrays
    that own the C++ buffers (`py::capsule`) would avoid the copy for very large results.

**II. Memory**

1.  Lazy invalidation keeps stale entries in the event queue until they are popped, and the parked
    entries of a run are only released at the end of the run.
2.  The strong pruner builds an adjacency list of the phase-1 forest (16-byte entries with costs);
    working directly on the edge list would save memory at the cost of algorithmic complexity. The
    GW pruner's neighbour lists are 4-byte node ids (peak about 3.5x smaller).

**III. Design & Testing**

1.  **GW pruner coupling:** `GWPruner` depends on the core's merge history (`cluster_merged_into`,
    `inactive_merge_events`), which makes testing it in isolation harder. Its unit tests use
    hand-built merge histories (no inactive merge, deletion of a non-necessary inactive side,
    inactive cluster made necessary by a later kept edge, missing merge tree); the other cases
    are covered end-to-end.
2.  **Core unit tests:** the core is tested through its constructor checks and end-to-end tests;
    direct tests of the event queue and of the pause bookkeeping would localise failures better.
3.  **Statistics:** the edge-event counters reflect the lazy queue (stale entries are skipped
    without being counted) and are not exposed to Python.

**IV. Correctness & Robustness**

1.  **Floating point:** the relative `eps_` merge test and the strict event ordering make results
    scale invariant, but exact ties remain sensitive to the processing order (see Encountered
    Issues 3).
2.  **Error handling:** inputs are validated in the core constructor and in the binding.

**V. Usability**

1.  Allow passing a Python logger instead of the C-level `StderrLogger`.
2.  Expose `Statistics` to Python.
