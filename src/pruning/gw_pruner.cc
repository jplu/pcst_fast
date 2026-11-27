#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pruning/pruning_utils.h"

#include <vector>
#include <cassert>
#include <algorithm>

namespace cluster_approx {
namespace pruning {

void GWPruner::mark_clusters_as_necessary_from_node(NodeId start_node_index) {
    const std::vector<ClusterId>& merged_into = *merged_into_;
    const size_t num_clusters = merged_into.size();

    ClusterId current_cluster_idx = start_node_index;
    while (current_cluster_idx >= 0 && static_cast<size_t>(current_cluster_idx) < num_clusters &&
            !cluster_necessary_[current_cluster_idx]) {
        cluster_necessary_[current_cluster_idx] = 1;
        current_cluster_idx = merged_into[current_cluster_idx];
    }
}

PruningResult GWPruner::prune(const PruningInput& input) {
    Logger* logger = input.logger;
    assert(logger != nullptr);
    const GraphData& graph = input.graph;
    const CoreAlgorithmResult& core = input.core_result;
    const size_t num_nodes = graph.prizes.size();

    logger->log(LogLevel::INFO, "Applying GWPruning strategy.");

    node_deleted_.assign(num_nodes, 0);
    merged_into_ = &core.cluster_merged_into;
    cluster_necessary_.assign(core.cluster_merged_into.size(), 0);

    const std::vector<EdgeId> intermediate_edges = filter_phase1_edges(graph, core);
    if (intermediate_edges.empty()) {
        return { build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter), {} };
    }

    build_adjacency_graph(intermediate_edges, graph, neighbors_);

    std::vector<EdgeId> final_edges;
    final_edges.reserve(intermediate_edges.size());

    for (size_t i = intermediate_edges.size(); i-- > 0;) {
        const EdgeId current_edge_index = intermediate_edges[i];
        const NodeId u = graph.edges[current_edge_index].first;
        const NodeId v = graph.edges[current_edge_index].second;

        if (node_deleted_[u] && node_deleted_[v]) {
            continue;
        }

        const EventId merge_event_id = core.edge_inactive_merge_event_ids[current_edge_index];

        if (merge_event_id == kInvalidEventId) {
            final_edges.push_back(current_edge_index);
            mark_clusters_as_necessary_from_node(u);
            mark_clusters_as_necessary_from_node(v);
        } else {
            const InactiveMergeEvent& merge_event = core.inactive_merge_events[merge_event_id];
            const ClusterId inactive_cluster_index = merge_event.inactive_cluster_index;

            if (static_cast<size_t>(inactive_cluster_index) < cluster_necessary_.size() &&
                    cluster_necessary_[inactive_cluster_index]) {
                final_edges.push_back(current_edge_index);
                mark_clusters_as_necessary_from_node(merge_event.active_cluster_node);
                mark_clusters_as_necessary_from_node(merge_event.inactive_cluster_node);
            } else {
                // Merges into the root cluster never produce inactive-merge events (see
                // PCSTCoreAlgorithm::merge_clusters), so the root side cannot be deleted here.
                mark_nodes_as_deleted(merge_event.inactive_cluster_node, merge_event.active_cluster_node);
            }
        }
    }

    std::reverse(final_edges.begin(), final_edges.end());

    PruningResult result;
    result.edges = std::move(final_edges);
    result.nodes = build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter);
    merged_into_ = nullptr;
    return result;
}

void GWPruner::mark_nodes_as_deleted(NodeId start_node_index, NodeId parent_node_index) {
    if (node_deleted_[start_node_index]) {
        return;
    }

    node_queue_.clear();
    node_deleted_[start_node_index] = 1;
    node_queue_.push_back(start_node_index);

    // As in the original pcst_fast, `parent_node_index` is excluded at every level of the walk.
    for (size_t current_idx = 0; current_idx < node_queue_.size(); ++current_idx) {
        const NodeId current_node = node_queue_[current_idx];
        for (const auto& neighbor : neighbors_.get_neighbors(current_node)) {
            const NodeId neighbor_node = neighbor.node;
            if (neighbor_node == parent_node_index || node_deleted_[neighbor_node]) {
                continue;
            }
            node_deleted_[neighbor_node] = 1;
            node_queue_.push_back(neighbor_node);
        }
    }
}

}
}
