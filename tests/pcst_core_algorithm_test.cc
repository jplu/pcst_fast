#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_types.h"
#include "pcst_fast/logger.h"
#include "test_helpers.h"
#include "golden_corpus.h"
#include "reference/original_pcst.h"

#include <vector>
#include <utility>
#include <span>
#include <limits>
#include <type_traits>

#include "gtest/gtest.h"

using namespace cluster_approx;

class PCSTCoreAlgorithmTest : public ::testing::Test {
  protected:
    test_utils::NullLogger logger;
};

TEST_F(PCSTCoreAlgorithmTest, ConstructorThrowsOnInvalidTargetClusters) {
    std::vector<std::pair<NodeId, NodeId>> edges_vec = {{0, 1}};
    std::vector<double> prizes_vec = {1.0, 1.0};
    std::vector<double> costs_vec = {1.0};
    GraphData graph{std::span(edges_vec), std::span(prizes_vec), std::span(costs_vec), 0};

    // Rooted problem must have target_clusters = 0 (handled internally usually, but constructor enforces 0 input if rooted)
    // Wait, implementation: if (root != -1 && target != 0) throw.
    EXPECT_THROW(PCSTCoreAlgorithm(graph, 1, &logger), std::invalid_argument);

    EXPECT_NO_THROW(PCSTCoreAlgorithm(graph, 0, &logger));
}

TEST_F(PCSTCoreAlgorithmTest, ConstructorThrowsOnNegativePrize) {
    std::vector<std::pair<NodeId, NodeId>> edges_vec = {{0, 1}};
    std::vector<double> prizes_vec = {1.0, -1.0};
    std::vector<double> costs_vec = {1.0};
    GraphData graph{std::span(edges_vec), std::span(prizes_vec), std::span(costs_vec), kInvalidNodeId};

    EXPECT_THROW(PCSTCoreAlgorithm(graph, 1, &logger), std::invalid_argument);
}
TEST_F(PCSTCoreAlgorithmTest, ConstructorThrowsOnNaNPrizeOrCost) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::pair<NodeId, NodeId>> edges_vec = {{0, 1}};
    std::vector<double> prizes_vec = {1.0, nan};
    std::vector<double> costs_vec = {1.0};
    GraphData graph{std::span(edges_vec), std::span(prizes_vec), std::span(costs_vec), kInvalidNodeId};
    EXPECT_THROW(PCSTCoreAlgorithm(graph, 1, &logger), std::invalid_argument);

    prizes_vec = {1.0, 1.0};
    costs_vec = {nan};
    EXPECT_THROW(PCSTCoreAlgorithm(graph, 1, &logger), std::invalid_argument);
}

// The algorithm keeps a reference to the graph: temporaries must be rejected at compile time,
// and the class is movable but not assignable (reference member).
static_assert(!std::is_constructible_v<PCSTCoreAlgorithm, GraphData, int, Logger*>);
static_assert(std::is_constructible_v<PCSTCoreAlgorithm, const GraphData&, int, Logger*>);
static_assert(std::is_move_constructible_v<PCSTCoreAlgorithm>);
static_assert(!std::is_move_assignable_v<PCSTCoreAlgorithm>);

// ---------------------------------------------------------------------------------------------
// Direct tests of the event scheme (pauses and parking, implicit parking of zero-prize nodes,
// twin entries, events dropped in the root cluster). Each instance is built so that the
// mechanism is used (checked with the statistics) and is small enough to follow by hand (event
// times in the comments); the outputs of every pruner must also be exactly those of the original
// pcst_fast (tests/reference), which has none of these mechanisms.
// ---------------------------------------------------------------------------------------------

namespace {

struct MechanismRun {
    CoreAlgorithmResult core;
    std::vector<EdgeId> phase1;  // in merge order
};

MechanismRun run_and_compare_with_original(const std::vector<std::pair<NodeId, NodeId>>& edges,
                                           const std::vector<double>& prizes, const std::vector<double>& costs,
                                           NodeId root, int target) {
    test_utils::NullLogger logger;
    GraphData graph{std::span(edges), std::span(prizes), std::span(costs), root};
    PCSTCoreAlgorithm core(graph, root == kInvalidNodeId ? target : 0, &logger);
    MechanismRun run{core.run(), {}};
    run.phase1 = run.core.phase1_edges;
    PruningInput input{graph, run.core, &logger};
    for (int k = 0; k < golden::kNumPruners; ++k) {
        const PruningResult ours = golden::make_pruner(k)->prune(input);
        const pcst_original::Output original =
            pcst_original::run(edges, prizes, costs, root, target, golden::kPrunerNames[k]);
        EXPECT_EQ(ours.nodes, original.nodes) << golden::kPrunerNames[k];
        EXPECT_EQ(ours.edges, original.edges) << golden::kPrunerNames[k];
    }
    return run;
}

}  // namespace

// Node 0 (prize 1) deactivates at time 1. Edge 0 (0-1, cost 4): its initial entry (time 2, first
// part, carrying the second) finds node 0 inactive: it is parked and its twin gets its own entry;
// node 1 then grows alone and merges node 0 at time 3 (pause of node 0: 2). Edge 1 (0-2, cost 30)
// was queued at 15 assuming node 0 kept growing: at 15 its path has a new pause, so the entry is
// delayed by 2 (the twin, node 2's side, reschedules both parts at 16: 1 + (16 - 3) + 16 = 30).
// Edge 2 (2-3, cost 31) merges at 15.5 in between: without the delay, edge 1 would come first.
TEST(CoreEventSchemeTest, PausedClusterDelaysItsQueuedEvents) {
    const MechanismRun run = run_and_compare_with_original(
        {{0, 1}, {0, 2}, {2, 3}}, {1.0, 100.0, 100.0, 100.0}, {4.0, 30.0, 31.0}, kInvalidNodeId, 1);
    EXPECT_EQ(run.phase1, (std::vector<EdgeId>{0, 2, 1}));
    const Statistics& stats = run.core.statistics;
    EXPECT_GE(stats.num_parked_events, 2);  // edge 0, first part: its initial entry, then at time 1
    EXPECT_EQ(stats.num_delayed_entries, 1);
    EXPECT_GE(stats.num_released_twins, 2);  // edges 0 and 1
    EXPECT_EQ(stats.num_active_inactive_merge_events, 1);
    EXPECT_EQ(stats.num_active_active_merge_events, 2);
}

// Edge 1 (0-2, cost 4.4) is examined at 2.2 while node 0 is inactive (since time 1): node 2 grows
// alone (next event at 3.4) and node 0's part is parked. When edge 0 merges node 0 at time 3, the
// parked event is resumed, delayed by the pause (key 1 + 2 = 3); it then schedules both parts at
// 3.2 (1 + 0.2 + 3.2 = 4.4), before edge 2 (2-3, cost 6.5, tight at 3.25).
TEST(CoreEventSchemeTest, ParkedEventsResumeDelayedWhenTheirClusterIsMerged) {
    const MechanismRun run = run_and_compare_with_original(
        {{0, 1}, {0, 2}, {2, 3}}, {1.0, 100.0, 100.0, 100.0}, {4.0, 4.4, 6.5}, kInvalidNodeId, 1);
    EXPECT_EQ(run.phase1, (std::vector<EdgeId>{0, 1, 2}));
    const Statistics& stats = run.core.statistics;
    EXPECT_GE(stats.num_parked_events, 2);
    EXPECT_GE(stats.num_resumed_events, 1);
    EXPECT_EQ(stats.num_implicit_nodes, 0);
}

// Node 1 has a zero prize: inactive from the start (implicit parking), its parts are never
// queued while it is inactive. Edges 0 (0-1, cost 2) and 1 (1-2, cost 3) skip their initial
// events: nodes 0 and 2 directly get events at the full cost (2 and 3). Edge 0 merges node 1 at
// time 2 (pause 2): node 1's part of edge 1 is resumed at time 2 and schedules both parts at
// 2.5 (0 + 0.5 + 2.5 = 3), before edge 2 (0-2, cost 5.1, tight at 2.55).
TEST(CoreEventSchemeTest, ImplicitParkingOfZeroPrizeNodes) {
    const MechanismRun run = run_and_compare_with_original(
        {{0, 1}, {1, 2}, {0, 2}}, {10.0, 0.0, 10.0}, {2.0, 3.0, 5.1}, kInvalidNodeId, 1);
    EXPECT_EQ(run.phase1, (std::vector<EdgeId>{0, 1}));
    const Statistics& stats = run.core.statistics;
    EXPECT_EQ(stats.num_implicit_nodes, 1);
    EXPECT_EQ(stats.num_implicit_parts, 2);
    EXPECT_EQ(stats.num_skipped_initial_events, 2);
    EXPECT_EQ(stats.num_resumed_implicit_nodes, 1);
    EXPECT_EQ(stats.num_resumed_events, 1);  // edge 1, node 1's part (edge 0's was deleted by the merge)
    EXPECT_EQ(stats.num_cluster_events, 1);  // the deactivation of node 1 at time 0
}

// A zero-prize node that is never reached keeps its implicit events: it is not part of the
// result, and none of its events is ever queued.
TEST(CoreEventSchemeTest, ImplicitNodeNeverReached) {
    const MechanismRun run = run_and_compare_with_original(
        {{0, 1}, {1, 2}}, {10.0, 10.0, 0.0}, {1.0, 50.0}, kInvalidNodeId, 1);
    EXPECT_EQ(run.phase1, (std::vector<EdgeId>{0}));
    const Statistics& stats = run.core.statistics;
    EXPECT_EQ(stats.num_implicit_nodes, 1);
    EXPECT_EQ(stats.num_resumed_implicit_nodes, 0);
    EXPECT_EQ(run.core.initial_node_filter, (std::vector<uint8_t>{1, 1, 0}));
}

// Between two growing nodes, both parts of an edge have their event at the same time: one queue
// entry carries both. Triangle with prizes 10: edge 0 (cost 2) merges at 1, edge 1 (cost 3) at
// 1.5; the merges consume the twins, which never get an entry of their own.
TEST(CoreEventSchemeTest, TwinEntriesCarryTheSecondPart) {
    const MechanismRun run = run_and_compare_with_original(
        {{0, 1}, {1, 2}, {0, 2}}, {10.0, 10.0, 10.0}, {2.0, 3.0, 4.0}, kInvalidNodeId, 1);
    EXPECT_EQ(run.phase1, (std::vector<EdgeId>{0, 1}));
    const Statistics& stats = run.core.statistics;
    EXPECT_EQ(stats.num_twin_events, 3);  // the initial events of the three edges
    EXPECT_EQ(stats.num_released_twins, 0);
    EXPECT_EQ(stats.num_stale_entries, 0);
}

// Rooted: once a node is in the root cluster (which never grows again), the events of its parts
// are dropped when popped. Root 0; node 1 (prize 10) joins it through edge 0 (cost 1) at time 1;
// the entry of edge 1 (1-2, cost 30) at node 1 is then dropped, and node 2 (prize 1) deactivates
// at time 1 alone.
TEST(CoreEventSchemeTest, EventsInTheRootClusterAreDropped) {
    const MechanismRun run = run_and_compare_with_original(
        {{0, 1}, {1, 2}, {0, 3}}, {0.0, 10.0, 1.0, 20.0}, {1.0, 30.0, 25.0}, 0, 1);
    EXPECT_EQ(run.phase1, (std::vector<EdgeId>{0}));
    const Statistics& stats = run.core.statistics;
    EXPECT_GE(stats.num_root_dropped_entries, 1);
}

// Many small instances where clusters pause and resume several times (prizes small against the
// costs): nested pauses, parked and delayed events, released twins. Same outputs as the original,
// and the mechanisms are used.
TEST(CoreEventSchemeTest, RepeatedPausesMatchTheOriginal) {
    golden::Rng rng(12345);
    Statistics totals;
    for (int instance = 0; instance < 400; ++instance) {
        const int n = 3 + rng.below_int(25);
        std::vector<std::pair<NodeId, NodeId>> edges;
        for (int v = 1; v < n; ++v) edges.push_back({rng.below_int(v), v});
        for (int k = rng.below_int(n); k > 0; --k) edges.push_back({rng.below_int(n), rng.below_int(n)});
        std::vector<double> prizes(n);
        for (double& prize : prizes) prize = rng.below(4) == 0 ? 0.0 : 0.05 + 2.0 * rng.unit();
        std::vector<double> costs(edges.size());
        for (double& cost : costs) cost = 0.05 + 4.0 * rng.unit();
        const bool rooted = rng.coin();
        SCOPED_TRACE("instance " + std::to_string(instance));
        const MechanismRun run = run_and_compare_with_original(edges, prizes, costs, rooted ? rng.below_int(n) : kInvalidNodeId,
                                                               rooted ? 1 : 1 + rng.below_int(2));
        const Statistics& stats = run.core.statistics;
        totals.num_parked_events += stats.num_parked_events;
        totals.num_delayed_entries += stats.num_delayed_entries;
        totals.num_resumed_events += stats.num_resumed_events;
        totals.num_released_twins += stats.num_released_twins;
        totals.num_resumed_implicit_nodes += stats.num_resumed_implicit_nodes;
    }
    EXPECT_GT(totals.num_parked_events, 100);
    EXPECT_GT(totals.num_delayed_entries, 100);
    EXPECT_GT(totals.num_resumed_events, 100);
    EXPECT_GT(totals.num_released_twins, 100);
    EXPECT_GT(totals.num_resumed_implicit_nodes, 100);
}
