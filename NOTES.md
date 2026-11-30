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
    lists; prizes and costs are float64. The GIL is released during the computation.

## **Behaviour compared to the original package**

The outputs are the original algorithm's, except for the following deliberate differences.

1.  **Tie-breaking.** Events at exactly the same time may be processed in another order than in
    the original, which can select different but equally valid edges. This only happens with exact
    ties (typically integer-valued inputs); on real-valued inputs the outputs are the original
    ones (see the benchmark). The rule that a cluster deactivation wins a tie against an edge
    event is kept (`TieBetweenEdgeAndDeactivationDeactivatesFirst`). `Medium1TestRootedGWPruning`
    pins one such case (edge 17 instead of the original's 16).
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

## **Implementation**

The core is bound by the latency of dependent random memory accesses (~100 ns each once the
working set exceeds a few MB). Most choices below reduce or hide that latency without changing the
sequence of operations, so the outputs do not depend on them.

### Core

*   **One monotone event queue** (`MonotoneRadixQueue`, radix heap on the bit patterns of
    non-negative doubles) for all edge-part events, and a second one (FIFO on equal keys) for
    cluster deactivations, peeked without being reorganised.
    *   **Contract:** increasing keys, equal keys last pushed first (first pushed first for the
        deactivations). The results, tie-breaking included, depend on exactly this order:
        `tests/radix_queue_test.cc` checks it against a reference binary heap.
    *   **Sorted run:** the smallest elements (up to 64) are kept in exact pop order. A small lowest
        bucket is sorted into the run directly; a large one is redistributed around its minimum;
        following buckets are absorbed while they fit; smaller pushes are inserted at their place.
        Each bucket's minimum is maintained incrementally.
    *   **Prefetch pipeline:** after every pop the core prefetches each upcoming event in four
        stages (distance 15: its edge record; 7: its endpoints' clusters; 3: their parents; 1: their
        grandparents), each stage loading what the previous one fetched.
*   **Lazy invalidation:** an edge part's state carries a version; rescheduling pushes a new entry
    and stale ones are skipped when popped. Deleted parts are invalidated the same way.
*   **Pauses and parking:** an inactive cluster's parts stop progressing. Events popped while their
    cluster is inactive are parked on it and pushed back, delayed by the pause, when it is merged
    into an active cluster. Pause sums and counts are accumulated along the merge tree like moats;
    an entry whose path pause count changed since it was created is pushed back with the delay.
    Events of nodes known to be in the root cluster are dropped.
*   **Merge tree:** path halving on skip pointers, kept in a compact array (`up_`, 4 bytes per
    cluster) apart from the sums (`ClusterHot`, 32 bytes); the state of a top-level cluster
    (active, inactive, root) is encoded in its skip pointer.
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
(core and pruning), in C++ with the same flags (`-O3`, no `-march=native`), on grids with random
prizes (30% terminals) and costs and shuffled edge order; median of several runs on a 2-vCPU VM.
On all these cases both versions return the same subgraphs.

| Graph | Mode | Original | Current | Speed-up | RAM original | RAM current |
| :-- | :-- | --: | --: | --: | --: | --: |
| 160k nodes / 320k edges | unrooted, none | 2.87 s | 0.42 s | x6.9 | 142 MB | 110 MB |
| 160k nodes / 320k edges | unrooted, gw | 3.07 s | 0.43 s | x7.2 | 142 MB | 110 MB |
| 160k nodes / 320k edges | unrooted, strong | 3.07 s | 0.42 s | x7.3 | 142 MB | 110 MB |
| 160k nodes / 320k edges | rooted, gw | 2.61 s | 0.40 s | x6.6 | 142 MB | 108 MB |
| 160k nodes / 320k edges | rooted, strong | 2.86 s | 0.40 s | x7.2 | 142 MB | 107 MB |
| 1M nodes / 2M edges | unrooted, none | 31.6 s | 3.21 s | x9.8 | 809 MB | 664 MB |
| 1M nodes / 2M edges | unrooted, gw | 32.1 s | 3.34 s | x9.6 | 826 MB | 666 MB |
| 1M nodes / 2M edges | unrooted, strong | 31.6 s | 3.20 s | x9.9 | 825 MB | 666 MB |
| 1M nodes / 2M edges | rooted, gw | 24.8 s | 2.91 s | x8.5 | 805 MB | 633 MB |
| 1M nodes / 2M edges | rooted, strong | 26.1 s | 3.03 s | x8.6 | 812 MB | 632 MB |

The same comparison through the Python API (`pcst_fast.pcst_fast(edges, prizes, costs, root, 1,
pruning)`, int64 edge array, both modules built with `-O3` and the current one with the flags of
`setup.py`; Python 3.13, numpy 2.5; same kind of grids generated with numpy, median of several
calls). Again both versions return the same subgraphs on every case.

| Graph | Mode | Original | Current | Speed-up | RAM original | RAM current |
| :-- | :-- | --: | --: | --: | --: | --: |
| 160k nodes / 320k edges | unrooted, none | 2.85 s | 0.40 s | x7.1 | 183 MB | 147 MB |
| 160k nodes / 320k edges | unrooted, gw | 3.15 s | 0.44 s | x7.2 | 182 MB | 147 MB |
| 160k nodes / 320k edges | unrooted, strong | 3.29 s | 0.44 s | x7.6 | 182 MB | 147 MB |
| 160k nodes / 320k edges | rooted, gw | 2.95 s | 0.42 s | x7.0 | 182 MB | 146 MB |
| 160k nodes / 320k edges | rooted, strong | 3.20 s | 0.44 s | x7.3 | 182 MB | 146 MB |
| 1M nodes / 2M edges | unrooted, none | 30.5 s | 3.31 s | x9.2 | 891 MB | 729 MB |
| 1M nodes / 2M edges | unrooted, gw | 30.3 s | 3.31 s | x9.2 | 914 MB | 729 MB |
| 1M nodes / 2M edges | unrooted, strong | 30.3 s | 3.35 s | x9.0 | 914 MB | 728 MB |
| 1M nodes / 2M edges | rooted, gw | 24.5 s | 2.84 s | x8.6 | 878 MB | 681 MB |
| 1M nodes / 2M edges | rooted, strong | 23.9 s | 2.87 s | x8.3 | 893 MB | 681 MB |

RAM columns (both tables): peak resident memory of the whole process for one call, measured
separately from the timings (`ru_maxrss`). It includes the input graph and, in Python, the
interpreter and numpy: about 60 MB (160k nodes) and 190 MB (1M nodes) before the call, the same for
both versions.

On the 1M-node grid the core takes ~95% of the time (unrooted: core ~3.1 s, strong pruning
~0.17 s, GW pruning ~0.15 s).

## **Remaining Improvements**

**I. Performance**

1.  **Core.** Profile on the 1M-node grid: resuming parked events in `merge_clusters` ~24% (list
    walk, staleness checks, pushes), `get_sums` ~13%, the prefetch pipeline ~13% (mostly latency it
    hides), queue work ~12%, vector growth ~10%, initialisation ~5% (page faults of ~200 MB of fresh
    arrays). About half of the popped entries do no useful work (stale versions, events parked
    while their cluster is inactive and popped again when it resumes). Avoiding that would need
    per-cluster event lists, which changes the order of equal-time events and so the
    tie-breaking: the golden corpus validity test would then be the safety net, with a
    regenerated reference.
2.  **Python output:** results are copied from `std::vector` into new NumPy arrays; arrays owning
    the C++ buffers (`py::capsule`) would avoid the copy (a few ms for millions of nodes).
3.  Already measured without gain, not worth retrying: per-cluster pairing heaps or array heaps;
    blocks of parked entries per cluster; resuming parked entries in two passes; bulk-reserving
    the queues at initialisation; storing edges sorted by endpoint; a 64-byte `EdgeRec`;
    speculative walkers; PGO and `-march=native`; huge pages for the filtered phase-1 edges;
    other prefetch distances or run sizes (64 is best).

**II. Memory**

1.  Lazy invalidation keeps stale entries in the event queue until they are popped.
2.  The strong pruner's adjacency holds 16-byte entries (neighbour and cost); working directly on
    the edge list would save memory at the cost of algorithmic complexity.

**III. Design & Testing**

1.  `GWPruner` depends on the core's merge history (`cluster_merged_into`,
    `inactive_merge_events`); its unit tests use hand-built histories, the other cases are covered
    end to end and by the golden corpus.
2.  The pause bookkeeping of the core has no direct unit test (it is covered end to end and by
    the golden corpus).
3.  The edge-event statistics reflect the lazy queue (stale entries are not counted) and are not
    exposed to Python.

**IV. Correctness & Robustness**

1.  Exact ties remain sensitive to the processing order (see Behaviour 1).
2.  The Python tests need numpy and are not part of `make test`.

**V. Usability**

1.  Allow passing a Python logger instead of the C-level `StderrLogger`.
2.  Expose `Statistics` to Python.
