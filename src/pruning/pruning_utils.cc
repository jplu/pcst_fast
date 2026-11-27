#include "pcst_fast/pruning/pruning_utils.h"
#include "pcst_fast/logger.h"

#include <vector>
#include <algorithm>
#include <cassert>
#include <bit>

namespace cluster_approx {
namespace pruning {

std::vector<IntermediateEdge> filter_phase1_edges(const GraphData& graph,
                                                  const CoreAlgorithmResult& core_result) {
    const std::vector<uint8_t>& good = core_result.initial_node_filter;
    const std::vector<EdgeId>& phase1 = core_result.phase1_edges;
    std::vector<IntermediateEdge> edges;
    edges.reserve(phase1.size());

    if (core_result.phase1_edge_data.size() == phase1.size()) {
        for (size_t i = 0; i < phase1.size(); ++i) {
            const Phase1EdgeData& data = core_result.phase1_edge_data[i];
            if (good[data.u] && good[data.v]) {
                edges.push_back({phase1[i], data.u, data.v, data.inactive_merge_event, data.cost});
            }
        }
        return edges;
    }

    // No recorded data (hand-built results): look the edges up in the input.
    const std::vector<EventId>& events = core_result.edge_inactive_merge_event_ids;
    for (EdgeId edge_idx : phase1) {
        const auto& edge = graph.edges[edge_idx];
        if (good[edge.first] && good[edge.second]) {
            const EventId event = static_cast<size_t>(edge_idx) < events.size() ? events[edge_idx] : kInvalidEventId;
            edges.push_back({edge_idx, edge.first, edge.second, event, graph.costs[edge_idx]});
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

void build_adjacency_graph(const std::vector<IntermediateEdge>& edges,
                           size_t num_nodes,
                           AdjacencyGraph& out) {
    // Each edge contributes one record per endpoint, (u -> v) then (v -> u), in edge order.
    // The records are grouped by source node with a stable LSD radix sort: unlike filling the
    // rows in place (one random read-modify-write per record), every pass reads and writes
    // sequential streams. Stability keeps each row in edge order, the order the pruners rely on.
    struct Record {
        uint32_t node;
        NodeId neighbor;
        double cost;
    };
    static_assert(sizeof(Record) == 16 && sizeof(AdjacencyGraph::Neighbor) == 16);

    const size_t num_records = 2 * edges.size();

    LargeVector<Record> records(num_records);
    for (size_t i = 0; i < edges.size(); ++i) {
        const IntermediateEdge& edge = edges[i];
        records[2 * i] = {static_cast<uint32_t>(edge.u), edge.v, edge.cost};
        records[2 * i + 1] = {static_cast<uint32_t>(edge.v), edge.u, edge.cost};
    }

    constexpr int kDigitBits = 11;
    constexpr uint32_t kRadix = 1u << kDigitBits;
    const int node_bits = num_nodes <= 1 ? 1 : std::bit_width(static_cast<uint32_t>(num_nodes - 1));
    LargeVector<Record> buffer(num_records);
    std::vector<uint32_t> offsets(kRadix);
    for (int shift = 0; shift < node_bits; shift += kDigitBits) {
        std::fill(offsets.begin(), offsets.end(), 0);
        for (const Record& r : records) ++offsets[(r.node >> shift) & (kRadix - 1)];
        uint32_t sum = 0;
        for (uint32_t& o : offsets) {
            const uint32_t count = o;
            o = sum;
            sum += count;
        }
        for (const Record& r : records) buffer[offsets[(r.node >> shift) & (kRadix - 1)]++] = r;
        records.swap(buffer);
    }

    std::vector<uint32_t>& row_ptr = out.row_ptr;
    row_ptr.assign(num_nodes + 1, 0);
    out.neighbors.resize(num_records);
    AdjacencyGraph::Neighbor* const neighbors = out.neighbors.data();
    for (size_t i = 0; i < num_records; ++i) {
        row_ptr[records[i].node + 1]++;  // sorted by node: sequential
        neighbors[i] = {records[i].neighbor, records[i].cost};
    }
    for (size_t i = 0; i < num_nodes; ++i) {
        row_ptr[i + 1] += row_ptr[i];
    }
}

}
}
