#pragma once

#include "pcst_fast/pcst_types.h"
#include "pcst_fast/statistics.h"
#include "pcst_fast/logger.h"

#include <vector>
#include <utility>
#include <span>
#include <optional>
#include <memory>

namespace cluster_approx {

struct InactiveMergeEvent {
    ClusterId active_cluster_index = kInvalidClusterId;
    ClusterId inactive_cluster_index = kInvalidClusterId;
    NodeId active_cluster_node = kInvalidNodeId;
    NodeId inactive_cluster_node = kInvalidNodeId;
};

struct GraphData {
    std::span<const std::pair<NodeId, NodeId>> edges;
    std::span<const double> prizes;
    std::span<const double> costs;
    NodeId root = kInvalidNodeId;
};

// Data of a phase-1 edge, recorded by the core algorithm when the edge is selected.
struct Phase1EdgeData {
    NodeId u;
    NodeId v;
    double cost;
    EventId inactive_merge_event;  // index in inactive_merge_events, or kInvalidEventId
};

struct CoreAlgorithmResult {
    std::vector<EdgeId> phase1_edges;
    // Optional, parallel to phase1_edges (filled by PCSTCoreAlgorithm): lets the pruners read the
    // selected edges sequentially instead of looking them up in the input. When its size does
    // not match phase1_edges, the pruners use the graph and edge_inactive_merge_event_ids.
    std::vector<Phase1EdgeData> phase1_edge_data;
    std::vector<uint8_t> initial_node_filter;
    std::vector<EventId> edge_inactive_merge_event_ids;
    std::vector<InactiveMergeEvent> inactive_merge_events;
    // Parent of each cluster in the merge tree (kInvalidClusterId for top-level clusters).
    // Clusters [0, num_nodes) are the singleton node clusters. Used by GW pruning.
    std::vector<ClusterId> cluster_merged_into;
    Statistics statistics;
};

struct PruningInput {
    const GraphData& graph;
    CoreAlgorithmResult& core_result;
    Logger* logger;
};

struct PruningResult {
    std::vector<NodeId> nodes;
    std::vector<EdgeId> edges;
};

class IPruner {
  public:
    virtual ~IPruner() = default;
    [[nodiscard]] virtual PruningResult prune(const PruningInput& input) = 0;
};

}