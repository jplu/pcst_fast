#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_types.h"
#include "pcst_fast/logger.h"
#include "pcst_fast/pcst_core_internals.h"
#include "test_helpers.h"
#include "merge_history_check.h"
#include "pcst_fast/pcst_core_algorithm.h"

#include <vector>
#include <utility>
#include <span>

#include "gtest/gtest.h"

using namespace cluster_approx;

class GWPrunerTest : public ::testing::Test {
  protected:
    test_utils::NullLogger logger;
    std::vector<std::pair<NodeId, NodeId>> edges_vec = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
    std::vector<double> prizes_vec = {1.0, 1.0, 1.0, 1.0};
    std::vector<double> costs_vec = {1.0, 1.0, 1.0, 1.0};
    GraphData graph;
    CoreAlgorithmResult core_result;

    GWPrunerTest() :
        graph{std::span(edges_vec), std::span(prizes_vec), std::span(costs_vec), kInvalidNodeId}
    {}

    void SetUp() override {
        core_result.initial_node_filter = {true, true, true, true};
        core_result.edge_inactive_merge_event_ids.assign(edges_vec.size(), kInvalidEventId);
        core_result.inactive_merge_events.clear();
        core_result.phase1_edges.clear();
    }
};


// Active-active merges only (edges 0, 1, 2 of the 4-cycle; clusters 4 = {0,1}, 5 = 4 + {2},
// 6 = 5 + {3}): everything is kept.
TEST_F(GWPrunerTest, KeepAllActiveActive) {
    core_result.phase1_edges = {0, 1, 2};
    core_result.cluster_merged_into = {4, 4, 5, 6, 5, 6, kInvalidClusterId};
    std::vector<std::string> errors;
    test_utils::check_merge_history(graph, core_result, errors);
    EXPECT_TRUE(errors.empty()) << errors.front();

    PruningInput input{graph, core_result, &logger};
    pruning::GWPruner pruner;
    PruningResult result = pruner.prune(input);

    std::vector<EdgeId> expected_edges = {0, 1, 2};
    std::vector<NodeId> expected_nodes = {0, 1, 2, 3};
    CheckResult(expected_edges, result.edges);
    CheckResult(expected_nodes, result.nodes);
}

// ---------------------------------------------------------------------------------------------
// Inactive merges, with hand-built merge histories (the outputs are those of the original
// pcst_fast GW pruning on these histories).
// ---------------------------------------------------------------------------------------------

namespace {

struct HandBuiltRun {
    std::vector<std::pair<NodeId, NodeId>> edges;
    std::vector<double> prizes;
    std::vector<double> costs;
    CoreAlgorithmResult core;

    // `record_edge_data`: fill phase1_edge_data as PCSTCoreAlgorithm does (otherwise the pruner
    // falls back to the graph and edge_inactive_merge_event_ids).
    // The history satisfies the contract of the core's merge histories (merge_history_check.h).
    std::vector<std::string> check_history() {
        std::vector<std::string> errors;
        GraphData graph{std::span(edges), std::span(prizes), std::span(costs), kInvalidNodeId};
        test_utils::check_merge_history(graph, core, errors);
        return errors;
    }

    PruningResult prune(bool record_edge_data) {
        if (record_edge_data) {
            core.phase1_edge_data.clear();
            for (EdgeId e : core.phase1_edges) {
                core.phase1_edge_data.push_back({edges[e].first, edges[e].second, costs[e],
                                                 core.edge_inactive_merge_event_ids[e]});
            }
        }
        test_utils::NullLogger logger;
        GraphData graph{std::span(edges), std::span(prizes), std::span(costs), kInvalidNodeId};
        PruningInput input{graph, core, &logger};
        pruning::GWPruner pruner;
        return pruner.prune(input);
    }
};

// Merge history (clusters 0-4 are the nodes):
//   edge 2 (2,3) -> cluster 5 = {2,3};  edge 3 (2,4) -> cluster 6 = {2,3,4};
//   edge 0 (0,1) -> cluster 7 = {0,1};
//   edge 1 (1,2) -> cluster 8: inactive merge, active cluster 7 (node 1), inactive cluster 6 (node 2).
HandBuiltRun InactiveSideRun() {
    HandBuiltRun run;
    run.edges = {{0, 1}, {1, 2}, {2, 3}, {2, 4}};
    run.prizes = {1.0, 1.0, 1.0, 1.0, 1.0};
    run.costs = {1.0, 1.0, 1.0, 1.0};
    run.core.phase1_edges = {2, 3, 0, 1};
    run.core.initial_node_filter = {1, 1, 1, 1, 1};
    run.core.edge_inactive_merge_event_ids = {kInvalidEventId, 0, kInvalidEventId, kInvalidEventId};
    run.core.inactive_merge_events = {{7, 6, 1, 2}};
    run.core.cluster_merged_into = {7, 7, 5, 5, 6, 6, 8, 8, kInvalidClusterId};
    return run;
}

}  // namespace

// Nothing makes the inactive cluster {2,3,4} necessary: its whole side of the merge edge is
// deleted (a walk over several nodes), and so are the edges inside it.
TEST(GWPrunerInactiveMergeTest, DeletesInactiveSideThatIsNotNecessary) {
    for (bool record_edge_data : {false, true}) {
        HandBuiltRun run = InactiveSideRun();
        EXPECT_EQ(run.check_history(), std::vector<std::string>{});
        PruningResult result = run.prune(record_edge_data);
        CheckResult(std::vector<EdgeId>{0}, result.edges);
        CheckResult(std::vector<NodeId>{0, 1}, result.nodes);
    }
}

// Same history followed by edge 4 (4,5), an active-active merge of cluster 8 with node 5 (into
// cluster 10). Keeping it makes every cluster containing node 4 necessary, including the inactive
// cluster of the earlier merge: nothing is deleted.
TEST(GWPrunerInactiveMergeTest, LaterKeptEdgeMakesInactiveClusterNecessary) {
    for (bool record_edge_data : {false, true}) {
        HandBuiltRun run;
        run.edges = {{0, 1}, {1, 2}, {2, 3}, {2, 4}, {4, 5}};
        run.prizes = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        run.costs = {1.0, 1.0, 1.0, 1.0, 1.0};
        // Clusters 0-5 are the nodes; 6 = {2,3}, 7 = {2,3,4}, 8 = {0,1}, 9 = 8 + 7, 10 = 9 + {5}.
        run.core.phase1_edges = {2, 3, 0, 1, 4};
        run.core.initial_node_filter = {1, 1, 1, 1, 1, 1};
        run.core.edge_inactive_merge_event_ids = {kInvalidEventId, 0, kInvalidEventId, kInvalidEventId, kInvalidEventId};
        run.core.inactive_merge_events = {{8, 7, 1, 2}};
        run.core.cluster_merged_into = {8, 8, 6, 6, 7, 10, 7, 9, 9, 10, kInvalidClusterId};
        EXPECT_EQ(run.check_history(), std::vector<std::string>{});
        PruningResult result = run.prune(record_edge_data);
        CheckResult(std::vector<EdgeId>{0, 1, 2, 3, 4}, result.edges);
        CheckResult(std::vector<NodeId>{0, 1, 2, 3, 4, 5}, result.nodes);
    }
}

// Without a merge tree no cluster can be marked necessary: the inactive side is deleted.
TEST(GWPrunerInactiveMergeTest, MissingMergeTreeMeansNotNecessary) {
    HandBuiltRun run = InactiveSideRun();
    run.core.cluster_merged_into.clear();
    PruningResult result = run.prune(false);
    CheckResult(std::vector<EdgeId>{0}, result.edges);
    CheckResult(std::vector<NodeId>{0, 1}, result.nodes);
}
// The checker rejects histories the core cannot produce: here the event names the wrong side.
TEST(GWPrunerInactiveMergeTest, HistoryCheckRejectsInconsistentEvents) {
    HandBuiltRun run = InactiveSideRun();
    run.core.inactive_merge_events = {{7, 6, 2, 1}};  // the endpoints of the wrong clusters
    EXPECT_FALSE(run.check_history().empty());
    run = InactiveSideRun();
    run.core.cluster_merged_into[4] = 8;  // node 4 merged into the last cluster directly
    EXPECT_FALSE(run.check_history().empty());
}

// On a history produced by the core. Path 0 - 1 - 2 with prizes 10, 10, 0.5: node 2 deactivates
// at 0.5 (as edge 0, cost 1, merges nodes 0 and 1); edge 1 (cost 3) then merges it into the
// active cluster at 2.5, an active-inactive merge. Node 3 (prize 10, edge 2 of cost 100) keeps a
// second cluster active until it deactivates at 10, which ends the growth. Nothing makes node 2's
// cluster necessary: GW pruning deletes it.
TEST(GWPrunerOnCoreHistoryTest, DeletesInactiveLeafCluster) {
    test_utils::NullLogger logger;
    std::vector<std::pair<NodeId, NodeId>> edges = {{0, 1}, {1, 2}, {0, 3}};
    std::vector<double> prizes = {10.0, 10.0, 0.5, 10.0};
    std::vector<double> costs = {1.0, 3.0, 100.0};
    GraphData graph{std::span(edges), std::span(prizes), std::span(costs), kInvalidNodeId};
    PCSTCoreAlgorithm core(graph, 1, &logger);
    CoreAlgorithmResult core_result = core.run();
    std::vector<std::string> errors;
    test_utils::check_merge_history(graph, core_result, errors);
    EXPECT_EQ(errors, std::vector<std::string>{});
    EXPECT_EQ(core_result.phase1_edges, (std::vector<EdgeId>{0, 1}));
    ASSERT_EQ(core_result.inactive_merge_events.size(), 1u);
    EXPECT_EQ(core_result.inactive_merge_events[0].inactive_cluster_node, 2);
    EXPECT_EQ(core_result.inactive_merge_events[0].active_cluster_node, 1);

    PruningInput input{graph, core_result, &logger};
    pruning::GWPruner pruner;
    PruningResult result = pruner.prune(input);
    CheckResult(std::vector<EdgeId>{0}, result.edges);
    CheckResult(std::vector<NodeId>{0, 1}, result.nodes);
}
