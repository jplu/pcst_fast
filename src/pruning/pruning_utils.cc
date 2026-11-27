#include "pcst_fast/pruning/pruning_utils.h"
#include "pcst_fast/logger.h"

#include <vector>
#include <algorithm>
#include <cassert>

namespace cluster_approx {
namespace pruning {

std::vector<EdgeId> filter_phase1_edges(const GraphData& graph,
                                        const CoreAlgorithmResult& core_result) {
    const std::vector<uint8_t>& good = core_result.initial_node_filter;
    std::vector<EdgeId> edges;
    edges.reserve(core_result.phase1_edges.size());
    for (EdgeId edge_idx : core_result.phase1_edges) {
        const auto& edge = graph.edges[edge_idx];
        if (good[edge.first] && good[edge.second]) {
            edges.push_back(edge_idx);
        }
    }
    return edges;
}

std::vector<NodeId> build_final_node_set(
    size_t num_nodes,
    const std::vector<uint8_t>& node_deleted_filter,
    const std::vector<uint8_t>& initial_node_filter) {
    assert(node_deleted_filter.size() == num_nodes);
    assert(initial_node_filter.size() == num_nodes);

    std::vector<NodeId> final_nodes;
    for (NodeId i = 0; i < static_cast<NodeId>(num_nodes); ++i) {
        if (initial_node_filter[i] && !node_deleted_filter[i]) {
            final_nodes.push_back(i);
        }
    }
    return final_nodes;
}

void build_adjacency_graph(const std::vector<EdgeId>& edges,
                           const GraphData& graph,
                           AdjacencyGraph& out) {
    const size_t num_nodes = graph.prizes.size();
    std::vector<uint32_t>& row_ptr = out.row_ptr;
    row_ptr.assign(num_nodes + 1, 0);

    // Degrees, shifted by one so that the prefix sum directly yields the row starts.
    for (EdgeId edge_idx : edges) {
        const auto& edge = graph.edges[edge_idx];
        row_ptr[edge.first + 1]++;
        row_ptr[edge.second + 1]++;
    }
    for (size_t i = 0; i < num_nodes; ++i) {
        row_ptr[i + 1] += row_ptr[i];
    }

    out.neighbors.resize(row_ptr[num_nodes]);
    AdjacencyGraph::Neighbor* const neighbors = out.neighbors.data();

    // Fill using row_ptr[node] as the insertion cursor, then shift back.
    for (EdgeId edge_idx : edges) {
        const auto& edge = graph.edges[edge_idx];
        const double cost = graph.costs[edge_idx];
        neighbors[row_ptr[edge.first]++] = {edge.second, cost};
        neighbors[row_ptr[edge.second]++] = {edge.first, cost};
    }
    for (size_t i = num_nodes; i > 0; --i) {
        row_ptr[i] = row_ptr[i - 1];
    }
    row_ptr[0] = 0;
}

}
}
