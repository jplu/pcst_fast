# NOTES

Current state of this fork of [fraenkel-lab/pcst_fast](https://github.com/fraenkel-lab/pcst_fast):
design, behaviour compared to the original package, implementation choices, benchmark, and what
remains to be done.

## **Design**

1.  **Core vs. pruning:** the Goemans-Williamson growth phase is `PCSTCoreAlgorithm`. Pruning
    strategies (`NoPruner`, `SimplePruner`, `GWPruner`, `StrongPruner`) implement `IPruner`. They
    communicate through `CoreAlgorithmResult`, `PruningInput` and `PruningResult`
    (`pcst_interfaces.h`); core internals (`pcst_core_internals.h`) are not exposed.
2.  **Modularity:** one component per `.h`/`.cc` pair (core, pruners, logger, data structures).
    A new pruning strategy only needs to implement `IPruner`.
3.  **State:** `PCSTCoreAlgorithm` holds only the growth-phase state and releases it at the end of
    `run()`; each pruner owns its own working arrays.
4.  **Error handling:** invalid inputs raise `std::invalid_argument` / `std::out_of_range`, mapped
    by pybind11 to `ValueError` / `IndexError` (no process-wide exception translator).
5.  **Logging:** `Logger` with levels `FATAL` to `TRACE`, created by the Python binding; messages
    are only formatted when their level is enabled.
6.  **C++23**, layout `include/`, `src/`, `tests/`, `bindings/`.
7.  **Build:** no `-ffast-math` (it breaks the handling of infinite prizes) and
    `-ffp-contract=off` (no fused multiply-add: results do not depend on the compiler or the CPU).
    `setup.py` builds portable wheels (no `-march=native`); only the Makefile benchmark uses it.
    No OpenMP.
8.  **Python binding:** edges may be int32 arrays (used without copy), int64 arrays or nested
    lists; prizes and costs are float64. The GIL is released during the computation. The result
    arrays take over the buffers of the C++ results (no copy: a capsule frees them with the
    array).

## **Behaviour compared to the original package**

The outputs are the original algorithm's, except for the following deliberate differences.

1.  **Tie-breaking.** Events at exactly the same time are processed in a fixed order: cluster
    deactivations first (a deactivation wins a tie against an edge event, as in the original:
    `TieBetweenEdgeAndDeactivationDeactivatesFirst`), in cluster index order, then edge events in
    edge index order (an edge's first endpoint before its second). This order only depends on
    the event times, not on how or when the events were scheduled internally. The original's
    order on ties depends on the internal structure of its heaps, so with exact ties (typically
    integer-valued inputs) the two can select different but equally valid edges; on real-valued
    inputs the outputs are the original ones (see the benchmark). `Medium1TestRootedGWPruning`
    pins one such case (edge 13, the smallest index of three equivalent edges, where the original
    keeps 16), and so does the Python test `test_simultaneous_events_go_to_the_smallest_edge_index`.
2.  **Scale invariance.** Edge events are processed strictly before deactivations
    (`edge_time < cluster_time`) and merges use the original relative test
    (`remainder < eps * cost || remainder == 0`), without absolute tolerances: multiplying all
    prizes and costs by a constant does not change the result (`ResultIsScaleInvariant`).
3.  **No pruning** returns the unfiltered phase-1 edges and the original node set (their endpoints
    plus the good nodes); the other pruners start from the phase-1 edges whose endpoints are good.
4.  **GW pruning** never treats a merge into the root cluster as an inactive merge, so the root
    side is never deleted (`RootedGWKeepsRootWhenRootClusterHasGrown`).
5.  **Robustness:** infinite prizes do not break the main loop; denormal costs terminate (an edge
    whose next event would not advance time is treated as tight, `DenormalCostsTerminate`); NaN
    and negative values are rejected.
6.  **Rounding.** Some event times are computed directly instead of through an intermediate event
    (zero-prize nodes, see Implementation): the same values in exact arithmetic, rounded
    differently. In the golden corpus, this changes the outputs of 319 of the 3,318 instances
    with extreme values (denormals mixed with 1e300 and infinities, where the moat sums lose all
    precision anyway) and of no other instance.

## **Implementation**

The core is bound by the latency of dependent random memory accesses (~100 ns each once the
working set exceeds a few MB). Most choices below reduce or hide that latency, or avoid events
that do no useful work, without changing the order in which the events are processed, so the
outputs do not depend on them (up to rounding, Behaviour 6).

### Core

*   **One monotone event queue** (`MonotoneRadixQueue`, radix heap on the 96-bit values (bit
    pattern of the non-negative double key, id)) for all edge-part events, and a second one for
    cluster deactivations, peeked without being reorganised.
    *   **Contract:** entries come out by increasing (key, id), whatever the order of the pushes.
        The results, tie-breaking included, depend on exactly this order, and not on when or in
        which order the events were pushed: `tests/radix_queue_test.cc` checks it against a
        reference binary heap.
    *   **Sorted run:** the smallest entries (up to 64) are kept in exact pop order. A small
        lowest bucket is sorted into the run directly; a large one is redistributed around its
        minimum. The 4 lowest levels are the bytes of the id (entries with the key of the last
        minimum): such a bucket is radix sorted by id into the run, so that large groups of equal
        times (integer inputs) only cost a few sequential passes. Following buckets are absorbed
        while they fit; smaller pushes are inserted at their place, or go to a small side heap
        when that would move more than 64 entries. Each bucket's minimum is maintained
        incrementally.
    *   **Prefetch pipeline:** after every pop the core prefetches each upcoming event in four
        stages (distance 15: its edge record; 7: its endpoints' clusters; 3: their parents, or the
        start of the part list of an endpoint with implicit parking; 1: their grandparents, or
        that part list), each stage loading what the previous one fetched.
*   **Lazy invalidation:** an edge part's state carries a version; rescheduling pushes a new entry
    and stale ones are skipped when popped. Deleted parts are invalidated the same way.
*   **Twin entries:** when both parts of an edge get events at the same time (initial events
    between two growing nodes, active-active growth events), only the first part's entry is
    queued; it carries the second part (`EdgeRec::kTwin`, `EventEntry::kCarriesTwin`). Processing
    the first part's event always reschedules or deletes the second part, whose own entry (same
    key, next id) would only have been popped stale. When the first part's event is not processed
    (stale, parked, delayed, root cluster), the second part's entry is pushed then, with the same
    key: the queue holds exactly the entries it would have held, so the outputs do not change
    (asserted in debug builds). On the 1M-node grid (unrooted), the popped entries go from 3.67 M
    to 3.14 M, the stale ones from 1.25 M to 0.72 M and the peak queue size from 1.50 M to 1.27 M
    entries: core 3-8% faster (more in rooted runs), peak memory 13 MB lower.
*   **Pauses and parking:** an inactive cluster's parts stop progressing. Events popped while their
    cluster is inactive are parked on it and pushed back, delayed by the pause, when it is merged
    into an active cluster. Pause sums and counts are accumulated along the merge tree like moats;
    an entry whose path pause count changed since it was created is pushed back with the delay.
    Events of nodes known to be in the root cluster are dropped.
*   **Zero-prize nodes (implicit parking):** nodes with a zero prize (most nodes of typical
    inputs) deactivate at time 0, before any edge event: they are created inactive, in index order
    while more clusters than the target are active. The events of their edge parts are never
    queued while they are inactive: their parts are listed by node (counting sort in two
    sequential steps, like the pruners' adjacency lists) and pushed when the node resumes, with
    the times they would have had. An edge between a growing node and such a node directly gets
    the times that its first event, which would only find the node inactive, would set (the
    growing side covers the whole cost, the other side is re-examined when the node resumes),
    both at initialisation and when a node resumes. On the 1M-node grid (70% zero prizes), the
    popped entries go from 7.3 M to 3.7 M, the edge events from 3.3 M to 2.4 M and the
    deactivations from 0.95 M to 0.25 M, and the queue holds far fewer entries.
*   **Merge tree:** path halving on skip pointers, kept in a compact array (`up_`, 4 bytes per
    cluster) apart from the sums (`ClusterHot`, 32 bytes); the state of a top-level cluster
    (active, inactive, inactive with implicit parking, root) is encoded in its skip pointer.
*   **Memory:** 16-byte queue entries, 32-byte `EdgeRec`, `ClusterHot` and `ClusterCold`; large
    arrays in 2 MiB huge pages (`HugePageAllocator`, no zero-filling); merged clusters initialised
    when created; pause sums only stored for non-zero pause counts; all working memory released at
    the end of `run()` (it slowed down the pruners' allocations while the binding prunes).
*   The core records each phase-1 edge's endpoints, cost and inactive-merge event
    (`CoreAlgorithmResult::phase1_edge_data`), so the pruners read them sequentially.

### Pruners

*   **Adjacency** (strong pruner): stable grouping of the edge records by node in two sequential
    steps (at most 2048 buckets by the high bits of the node, then a counting sort of each bucket in
    cache). Rows stay in phase-1 edge order, on which the strong pruner's floating-point sums and
    tie-breaking depend.
*   **Strong pruner:** each tree in flat arrays in BFS order (reserved once per run). The root's
    tree is traversed from the root. The best root is found in one sequential pass (each value
    depends only on its parent's), with the original tie-breaking (first position in the visiting
    order of the original stack-based walk, computed only on ties, which are frequent: every root
    inside the optimal subtree gives the same value). Re-rooting needs no second traversal: only
    the path between the old and new roots changes orientation, and its payoffs are recomputed
    with exactly the operations a new traversal would do.
*   **GW pruner:** no floating-point arithmetic, so its output only depends on sets (deleted nodes,
    necessary clusters). Necessity flags in a bitmap; the merge-tree walks read
    `cluster_merged_into` directly; its own neighbour lists (node ids only, built on the first
    deletion); two-stage prefetching in the reverse loop over the phase-1 edges.

### Tests

*   Unit tests for the core, the event queue (`radix_queue_test`), each pruner (including GW with
    hand-built merge histories), end-to-end tests with hand-checked subgraphs, a performance test,
    Python tests (`tests/test_pcst_fast.py`).
*   **Python tests** are part of `make test` (`make test_python`): standard `unittest` (pytest
    collects them too), run against the module built for `$(PYTHON)` (`make test
    PYTHON=.venv/bin/python` for a virtual environment). They need numpy, like the module: without
    it they are skipped with a warning, or fail with `REQUIRE_PYTHON_TESTS=1`.
*   **Golden corpus** (`tests/golden_corpus_test.cc`, ~10 s): 20,000 deterministic random instances
    (`tests/golden_corpus.h`: grids, trees with extra edges, shuffled edge lists, sparse disconnected
    graphs, caterpillars; small integers, reals, zeros, powers of two, dyadic values, infinities,
    denormals, 1e300; rooted and unrooted with 1 to 3 clusters; up to 3,500 nodes), generated with
    portable operations only.
    *   `OutputsAreValidSubgraphs` checks properties of any correct implementation: valid forests,
        no duplicates, the root kept, none ⊇ simple ⊇ {gw, strong}, and on each tree of the simple
        forest a connected GW subtree and a non-empty connected strong subtree worth at least as
        much as the whole tree and as the GW subtree.
    *   `OutputsMatchReference` compares the exact outputs of the four pruners (order included)
        with `tests/data/golden_corpus.txt`. After a deliberate change of behaviour, once the
        validity test passes, regenerate it with `PCST_GOLDEN_UPDATE=1 ./bin/golden_corpus_test`
        (from the repository root) and review the diff: its header gives the total value kept by
        each pruner, so it also shows the effect on solution quality.

## **Benchmark**

Original package (`25ab31a`, before the refactoring) against the current version, end to end
(core and pruning), in C++ with the same flags (those of `setup.py`: `-O3 -flto
-fomit-frame-pointer -ffp-contract=off`, no `-march=native`), on grids with random prizes (30%
terminals) and costs and shuffled edge order; median of 3 runs (original) or of 5 runs (current,
3 x 7 runs on the 160k-node grid) on a 2-vCPU VM. On all these cases both versions return the
same subgraphs. `benchmark/run.sh` reproduces both tables (see `benchmark/README.md`).

| Graph | Mode | Original | Current | Speed-up | RAM original | RAM current |
| :-- | :-- | --: | --: | --: | --: | --: |
| 160k nodes / 320k edges | unrooted, none | 2.73 s | 0.23 s | x12.1 | 142 MB | 78 MB |
| 160k nodes / 320k edges | unrooted, gw | 2.98 s | 0.23 s | x12.7 | 142 MB | 78 MB |
| 160k nodes / 320k edges | unrooted, strong | 3.09 s | 0.24 s | x12.7 | 142 MB | 78 MB |
| 160k nodes / 320k edges | rooted, gw | 2.75 s | 0.23 s | x12.2 | 142 MB | 76 MB |
| 160k nodes / 320k edges | rooted, strong | 2.69 s | 0.22 s | x12.1 | 142 MB | 76 MB |
| 1M nodes / 2M edges | unrooted, none | 28.7 s | 1.94 s | x14.8 | 808 MB | 465 MB |
| 1M nodes / 2M edges | unrooted, gw | 30.4 s | 2.01 s | x15.1 | 820 MB | 465 MB |
| 1M nodes / 2M edges | unrooted, strong | 32.3 s | 2.03 s | x15.9 | 820 MB | 465 MB |
| 1M nodes / 2M edges | rooted, gw | 23.7 s | 1.90 s | x12.5 | 786 MB | 419 MB |
| 1M nodes / 2M edges | rooted, strong | 24.3 s | 1.99 s | x12.2 | 809 MB | 419 MB |

The same comparison through the Python API (`pcst_fast.pcst_fast(edges, prizes, costs, root, 1,
pruning)`, int64 edge array, both modules built with the flags above, the current one by
`setup.py`, the original one against pybind11 3.1 (its bundled pybind11 predates Python 3.13, and
`PYBIND11_PLUGIN` replaced by `PYBIND11_MODULE`); Python 3.13, numpy 2.5; same kind of grids
generated with numpy, same medians). Again both versions return the same subgraphs on every case.

| Graph | Mode | Original | Current | Speed-up | RAM original | RAM current |
| :-- | :-- | --: | --: | --: | --: | --: |
| 160k nodes / 320k edges | unrooted, none | 3.06 s | 0.25 s | x12.3 | 183 MB | 116 MB |
| 160k nodes / 320k edges | unrooted, gw | 3.00 s | 0.26 s | x11.5 | 183 MB | 116 MB |
| 160k nodes / 320k edges | unrooted, strong | 3.07 s | 0.26 s | x12.0 | 183 MB | 116 MB |
| 160k nodes / 320k edges | rooted, gw | 2.88 s | 0.24 s | x11.9 | 183 MB | 116 MB |
| 160k nodes / 320k edges | rooted, strong | 2.96 s | 0.25 s | x11.7 | 183 MB | 115 MB |
| 1M nodes / 2M edges | unrooted, none | 29.3 s | 2.03 s | x14.4 | 918 MB | 532 MB |
| 1M nodes / 2M edges | unrooted, gw | 30.5 s | 2.08 s | x14.7 | 918 MB | 532 MB |
| 1M nodes / 2M edges | unrooted, strong | 31.4 s | 2.06 s | x15.2 | 918 MB | 536 MB |
| 1M nodes / 2M edges | rooted, gw | 24.1 s | 1.81 s | x13.3 | 885 MB | 503 MB |
| 1M nodes / 2M edges | rooted, strong | 25.0 s | 1.99 s | x12.6 | 899 MB | 503 MB |

RAM columns (both tables): peak resident memory of the whole process for one call, measured
separately from the timings (`ru_maxrss`). It includes the input graph and, in Python, the
interpreter and numpy: about 49 MB (160k nodes) and 126 MB (1M nodes) before the call, the same for
both versions.

On the 1M-node grid the core takes ~90% of the time (unrooted: core ~1.9 s, of which ~0.2 s of
initialisation; strong pruning ~0.2 s, GW pruning ~0.15 s).

Beyond these grids, a differential test against the original package on 23,000 random
real-valued instances (grids, trees with extra edges, sparse graphs and caterpillars with up to
3,000 nodes and shuffled edges; in two thirds of them 50 to 95% of the prizes are zero; rooted
and unrooted with 1 to 3 clusters) found no difference in the outputs of any pruner.

## **Remaining Improvements**

What remains to be done, by theme. What has already been measured without gain is listed
separately below (Already Tried), so that it is not retried.

**I. Performance**

Where the time goes (1M-node grid, unrooted): ~0.2 s of initialisation and ~1.6 s of main loop,
which pops 3.1 M edge-queue entries: 2.4 M edge events (0.97 M merges, 0.93 M edges found inside a
single cluster, 0.46 M growth events) and 0.72 M stale entries, plus 0.25 M deactivations (0.21 M
of merged clusters); 2 M events are pushed when zero-prize nodes resume. Every edge being examined
at least once, the event count is close to the minimum of this scheme: most of the remaining time
is the latency of the path walks (two per edge event) and of the queue.

1.  **Remaining stale entries** (0.72 M pops; peak queue 1.27 M entries of 16 bytes, so also a
    memory cost): mostly (0.63 M) parts deleted by an event of the other part that was not
    scheduled at the same time (active-inactive growth, initial events towards zero-prize nodes,
    resumed events), so twin entries do not cover them. Removing them from the queue costs more
    than it saves (Already Tried): the remedy left is to not create them, by recognising at
    scheduling time an entry that can only end stale. The possible gain has not been bounded
    since twin entries (the oracle bound was ~0.22 s before them, for all the stale entries).
2.  **Implicit parking for positive-prize nodes:** nodes that deactivate alone before their first
    events still park them one by one when they are popped; extending implicit parking to them
    needs the part lists of all nodes (memory and build time to weigh against the gain).

**II. Memory**

1.  The strong pruner's adjacency holds 16-byte entries (neighbour and cost); working directly on
    the edge list would save memory at the cost of algorithmic complexity.

**III. Design & Testing**

1.  `GWPruner` depends on the core's merge history (`cluster_merged_into`,
    `inactive_merge_events`); its unit tests use hand-built histories, the other cases are covered
    end to end and by the golden corpus.
2.  The pause bookkeeping, the implicit parking and the twin entries of the core have no direct
    unit test (they are covered end to end, by the golden corpus and by its assertions in debug
    builds).
3.  The statistics count the events actually processed, neither the stale entries nor the events
    that implicit parking and twin entries avoid.

**IV. Correctness & Robustness**

1.  That the outputs are the original's on real-valued inputs (Behaviour 1) is only checked by
    the benchmark and a one-off differential test (23,000 random instances), not by the test
    suite: it needs the original package (`25ab31a`).

**V. Usability**

1.  Allow passing a Python logger instead of the C-level `StderrLogger`.
2.  Expose `Statistics` to Python.

## **Already Tried**

Measured without gain (or with a loss) on the 1M-node grid, not worth retrying:

*   **Event queue structure:** per-cluster pairing heaps or array heaps; bulk-reserving the queues
    at initialisation; other run sizes (64 is best); sorting groups of equal keys by id with
    `std::sort` instead of radix passes (core ~20% slower on integer inputs).
*   **Stale entries:** an addressable queue (decrease-key and delete in place): an oracle that
    never pushes the entries that end up stale bounds the gain at ~0.22 s (before twin entries),
    but the queue moves each entry ~3 times (11 M placements for 3.7 M pushes), and only writing
    each entry's position on every placement (a random 4-byte write, without even the removals)
    costs 0.1-0.2 s and 10-15 MB, so the position array alone outweighs what removing the stale
    entries could save, in time and memory. Dropping the entries of dead parts when the queue
    redistributes or sorts them (1-bit-per-part live bitmap, in cache), with or without twin
    entries: within noise, no memory gain.
*   **Parked events:** blocks of parked entries per cluster; resuming parked entries in two
    passes.
*   **Memory layout:** storing edges sorted by endpoint; a 64-byte `EdgeRec`; huge pages for the
    filtered phase-1 edges.
*   **Prefetching:** other prefetch distances; speculative walkers; prefetching the clusters of
    the next deactivations, or the pause sums written when a zero-prize node resumes (~1%, within
    noise).
*   **Compilation:** PGO and `-march=native`.
