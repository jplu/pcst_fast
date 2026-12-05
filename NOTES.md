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
    are only formatted when their level is enabled. The binding writes them to the C-level stderr
    (`StderrLogger`, `verbosity_level`), or forwards them to a Python `logging.Logger` (`logger=`):
    its enabled levels are read once per call, the GIL is taken for each message (a handful per
    call, none in the loops), and an exception raised by the logger is kept and raised once the
    computation is done (it cannot cross the C++ code).
6.  **C++23**, layout `include/`, `src/`, `tests/`, `bindings/`.
7.  **Build:** no `-ffast-math` (it breaks the handling of infinite prizes) and
    `-ffp-contract=off` (no fused multiply-add: results do not depend on the compiler or the CPU).
    `setup.py` builds portable wheels (no `-march=native`); only the Makefile benchmark uses it.
    No OpenMP.
8.  **Python binding:** edges may be int32 arrays (used without copy), int64 arrays or nested
    lists; prizes and costs are float64. The GIL is released during the computation. The result
    arrays take over the buffers of the C++ results (no copy: a capsule frees them with the
    array). `return_statistics=True` also returns the core's `Statistics` as a dict
    (`Statistics::for_each` lists the counters, so the binding does not repeat them). `logger` and
    `return_statistics` are keyword-only: the positional signature is the original's.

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
*   **Statistics** (`CoreAlgorithmResult::statistics`, also returned to Python): the processed
    events, counted as in the original, and the work of this event scheme on top of them or
    avoided by it: stale entries, entries dropped in the root cluster, parked, delayed and resumed
    events, twin events and the twins released with their own entry, implicit nodes and parts,
    resumed implicit nodes and skipped initial events. On the 1M-node grid (unrooted): 0.72 M stale
    entries, 0.56 M twin events of which 26 k released, 2.8 M implicit parts, 1.8 M skipped initial
    events. The increments sit in branches already taken (initialisation: local counters): no
    measurable cost (two interleaved A/B runs of 6 and 8 rounds on the 1M-node grid: same minimum
    core time, medians within the ±5% noise of the VM).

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
    deletion); two-stage prefetching in the reverse loop over the phase-1 edges. The kept edges
    are returned in the order of that loop (reverse phase-1 order), as in the original (an earlier
    version reversed them back into phase-1 order: same sets, other order).

### Tests

*   Unit tests for the core, the event queue (`radix_queue_test`), each pruner (including GW with
    hand-built merge histories), end-to-end tests with hand-checked subgraphs, a performance test,
    Python tests (`tests/test_pcst_fast.py`, including the Python logger and the statistics).
*   **Reference implementation:** the original package (`25ab31a`), copied unmodified into
    `tests/reference/original/` (same MIT license) and compiled into the tests that need it
    (`tests/reference/original_pcst.cc`, its namespace renamed by a macro: it is also
    `cluster_approx`).
*   **Differential test** (`tests/differential_test.cc`, ~10 s): on 2,000 random real-valued
    instances (grids, trees with extra edges, sparse graphs, caterpillars, shuffled edges, up to
    3,000 nodes, 50 to 95% zero prizes in two thirds of them, rooted and unrooted with 1 to 3
    clusters), the outputs of the four pruners must be exactly the original's, in the same order,
    with the same merges. `PCST_DIFF_COUNT` / `PCST_DIFF_FIRST` run
    other ranges (23,000 instances: no difference).
*   **Event scheme** (`CoreEventSchemeTest` in `pcst_core_algorithm_test`): one small instance per
    mechanism, with its event times in the comments, where the mechanism decides the result:
    queued entries delayed by a pause, parked events resumed (delayed) when their cluster is
    merged, implicit parking (resumed or never reached), twin entries, events dropped in the root
    cluster. Each checks the phase-1 edges in order, the statistics that show the mechanism was
    used, and the outputs of the original; plus 400 small instances where clusters pause and
    resume many times. Counting a pause twice, never releasing twins, or a wrong time for the
    skipped initial events make them fail (a too short delay does not: an event examined too
    early is only rescheduled).
*   **Merge history contract** (`tests/merge_history_check.h`): what `GWPruner` expects of the
    core's merge history (merge tree created by the phase-1 edges in order, inactive-merge events
    naming the merged clusters and the edge's endpoints in them, no event for merges into the root
    cluster, good nodes as whole final clusters). The golden corpus checks it on the 20,000
    histories the core produces; the GW unit tests check their hand-built histories with it (so
    they are histories the core can produce), and one GW test prunes a history produced by the
    core.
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
        much as the whole tree and as the GW subtree; and the merge history contract.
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

On the 1M-node grid the core takes ~90% of the time (unrooted: core ~1.9 s; strong pruning
~0.2 s, GW pruning ~0.15 s). The core spends ~0.2 s in initialisation and ~1.6 s in its main
loop, which pops 3.1 M edge-queue entries: 2.4 M edge events (0.97 M merges, 0.93 M edges found
inside a single cluster, 0.46 M growth events) and 0.72 M stale entries (see Already Tried),
plus 0.25 M deactivations (0.21 M of merged clusters); 2 M events are pushed when zero-prize
nodes resume. Every edge being examined at least once, the event count is close to the minimum
of this scheme: most of the remaining time is the latency of the path walks (two per edge event)
and of the queue.

Beyond these grids, the differential test (see Tests) compares the outputs with the original's on
random real-valued instances: 2,000 in the test suite, and no difference on 23,000 either (order
of the outputs included).

## **Remaining Improvements**

What remains to be done. What has already been measured without gain is listed separately below
(Already Tried), so that it is not retried.

Nothing at the moment.

## **Already Tried**

Measured without gain (or with a loss) on the 1M-node grid, not worth retrying:

*   **Smaller strong-pruner adjacency** (16-byte entries, neighbour and cost): the strong pruner
    never sets the peak memory of a call. Peak resident memory (1M-node grid, VmHWM reset
    between phases): core 465 MB unrooted / 419 MB rooted, strong pruning 263 / 224 MB (GW:
    211 / 176 MB), for 0.97 M / 0.74 M phase-1 edges, i.e. ~31 MB of adjacency plus ~31 MB of
    transient records. 8-byte entries (neighbour and edge index, the cost read from the edge
    list) would save ~15-30 MB during pruning only, without changing the peak, at the cost of one
    more dependent random read per visited node.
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
*   **Not creating the remaining stale entries** (0.72 M pops on the 1M-node grid, unrooted).
    Nearly all of them (0.59 M of the 0.63 M parts deleted by the other part's event, and 0.09 M
    superseded ones) are *alone events*: the event of a growing node towards a zero-prize node
    still inactive, at the edge's cost (initial events, or the events of a resuming node). Such an
    event only matters if it is the first to reach the inactive node: once that node resumes, its
    own events reschedule or delete the parts of all its other edges. An oracle that does not
    push exactly the alone events that end stale (outputs unchanged) bounds the gain at
    0.07-0.15 s of the main loop (core -4 to -8%, more in rooted runs) and ~20 MB; no way of
    recognising them at scheduling time comes close to that bound:
    *   **Deferred alone events:** per zero-prize node still inactive, only the smallest alone
        event towards it is queued (its guard); the others are marked deferred, without entries
        (their time, cost + pause sum, can be recomputed). When the guard is not processed, or
        processed without merging the node, the next smallest becomes the guard (after a guard
        dropped in the root cluster, all get their entries). When the node resumes, each deferred
        event is carried by the resumed event of the other part of its edge, which comes out
        first and always reschedules or deletes it (like a twin, with another key), or gets its
        entry if it would come out first. Exact (golden corpus unchanged): stale pops 0.72 M ->
        0.24 M (unrooted) and 0.60 M -> 0.16 M (rooted), peak memory 20-28 MB lower, but core time
        unchanged unrooted and 2-5% higher rooted. Choosing the guards at initialisation costs
        ~40 ms (16-byte pairs in build_node_parts, a branch per part; choosing them in the edge
        loop instead: +45 ms), and in the main loop the guard replacements (scans of the node's
        parts, chains of dependent misses: 0.18 M in rooted runs, where many guards are dropped in
        the root cluster), the guard lookups of resuming nodes and the pushes landing inside the
        sorted run cost about what the stale entries did (sampling profile: 6% above the oracle
        unrooted, 9% rooted). Neither a second prefetch stage in resume_node_parts nor prefetching
        the edges of an implicit endpoint's parts right after the pop changes that.
    *   **Not prefetching for stale entries:** skipping, in prefetch_upcoming, the upcoming
        entries that are already stale (their edge record is loaded at distance 15): no gain, so
        the cost of a stale entry is not its prefetches.
*   **Implicit parking for positive-prize nodes** (bounded, not implemented): a node that
    deactivates alone while all its parts still have their initial event (version 1) could switch
    to implicit parking: its queued initial entries are dropped instead of parked when popped, and
    when it resumes an initial entry (key, part) has been popped iff it is smaller than the current
    event's (key, part). The part lists of all nodes only cost ~3-4 ms of initialisation and ~5 MB,
    but the parking it saves concerns 33 k (unrooted) / 40 k (rooted) events, ~1% of the pops, from
    19 k eligible deactivations: at most ~10 ms, minus an eligibility check at each singleton
    deactivation, so at most ~0.3%, not measurable, for a new cluster state and resume path.
*   **Parked events:** blocks of parked entries per cluster; resuming parked entries in two
    passes.
*   **Memory layout:** storing edges sorted by endpoint; a 64-byte `EdgeRec`; huge pages for the
    filtered phase-1 edges.
*   **Prefetching:** other prefetch distances; speculative walkers; prefetching the clusters of
    the next deactivations, or the pause sums written when a zero-prize node resumes (~1%, within
    noise).
*   **Compilation:** PGO and `-march=native`.
