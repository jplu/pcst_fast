#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_types.h"
#include "pcst_fast/logger.h"
#include "pcst_fast/pcst_core_internals.h"
#include "test_helpers.h"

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


TEST_F(GWPrunerTest, KeepAllActiveActive) {
    core_result.phase1_edges = {0, 1, 2, 3};

    PruningInput input{graph, core_result, &logger};
    pruning::GWPruner pruner;
    PruningResult result = pruner.prune(input);

    std::vector<EdgeId> expected_edges = {0, 1, 2, 3};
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