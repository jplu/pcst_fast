#pragma once

#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_types.h"
#include "pcst_fast/datastructures/huge_page_allocator.h"

#include <vector>
#include <span>
#include <cstdint>

namespace cluster_approx {
namespace pruning {

// Compressed adjacency lists of an undirected edge subset. Each node's neighbours are listed
// in the order of the edge subset (pruning results depend on this order through floating-point
// sums and tie-breaking, so it must stay deterministic). Neighbour ids and edge costs are
// interleaved so that a traversal reads a single stream.
struct AdjacencyGraph {
    struct Neighbor {
        NodeId node;
        double cost;
    };

    std::vector<uint32_t> row_ptr;
    LargeVector<Neighbor> neighbors;

    [[nodiscard]] FORCE_INLINE std::span<const Neighbor> get_neighbors(NodeId node) const noexcept {
        const uint32_t start = row_ptr[node];
        const uint32_t end = row_ptr[node + 1];
        // data() + offset: &vec[size()] would be an out-of-bounds access (UB).
        return {neighbors.data() + start, end - start};
    }

    [[nodiscard]] FORCE_INLINE bool has_neighbors(NodeId node) const noexcept {
        return row_ptr[node] != row_ptr[node + 1];
    }
};

// A phase-1 edge kept for pruning, with its data (in phase-1 order).
struct IntermediateEdge {
    EdgeId id;
    NodeId u;
    NodeId v;
    EventId inactive_merge_event;
    double cost;
};

// Edges of `core_result.phase1_edges` whose two endpoints passed the initial node filter.
[[nodiscard]] std::vector<IntermediateEdge> filter_phase1_edges(const GraphData& graph,
                                                                const CoreAlgorithmResult& core_result);

[[nodiscard]] std::vector<NodeId> build_final_node_set(
    size_t num_nodes,
    const std::vector<uint8_t>& node_deleted_filter,
    const std::vector<uint8_t>& initial_node_filter);

// Rebuilds `out` in place (its buffers are reused across calls).
void build_adjacency_graph(const std::vector<IntermediateEdge>& edges,
                           size_t num_nodes,
                           AdjacencyGraph& out);

}
}
