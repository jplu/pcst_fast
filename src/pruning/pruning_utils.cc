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
    // Each edge contributes one record per endpoint, (u -> v) then (v -> u), in edge order, and
    // the records are grouped by source node with a stable sort: each row stays in edge order,
    // the order the pruners rely on. Two steps with sequential accesses (filling the rows in
    // place does one random read-modify-write per record, much slower once the arrays leave the
    // cache): the records are distributed, in order, to at most 2048 buckets by the high bits of
    // their node; then each bucket (a small range of nodes, in cache) is counting sorted, in
    // order, straight into the rows.
    struct Record {
        uint32_t node;
        NodeId neighbor;
        double cost;
    };
    static_assert(sizeof(Record) == 16 && sizeof(AdjacencyGraph::Neighbor) == 16);

    const size_t num_records = 2 * edges.size();
    const int node_bits = num_nodes <= 1 ? 1 : std::bit_width(static_cast<uint32_t>(num_nodes - 1));
    const int high_bits = std::min(node_bits, 11);
    const int low_bits = node_bits - high_bits;
    const size_t num_buckets = size_t{1} << high_bits;

    std::vector<uint32_t> bucket_start(num_buckets + 1, 0);
    for (const IntermediateEdge& edge : edges) {
        ++bucket_start[(static_cast<uint32_t>(edge.u) >> low_bits) + 1];
        ++bucket_start[(static_cast<uint32_t>(edge.v) >> low_bits) + 1];
    }
    for (size_t b = 0; b < num_buckets; ++b) {
        bucket_start[b + 1] += bucket_start[b];
    }

    LargeVector<Record> records(num_records);
    std::vector<uint32_t> cursor(bucket_start.begin(), bucket_start.end() - 1);
    for (const IntermediateEdge& edge : edges) {
        const uint32_t u = static_cast<uint32_t>(edge.u);
        const uint32_t v = static_cast<uint32_t>(edge.v);
        records[cursor[u >> low_bits]++] = {u, edge.v, edge.cost};
        records[cursor[v >> low_bits]++] = {v, edge.u, edge.cost};
    }

    std::vector<uint32_t>& row_ptr = out.row_ptr;
    row_ptr.resize(num_nodes + 1);
    out.neighbors.resize(num_records);
    AdjacencyGraph::Neighbor* const neighbors = out.neighbors.data();
    std::vector<uint32_t>& local = cursor;  // reused: per-node cursors of one bucket
    local.assign(size_t{1} << low_bits, 0);
    for (size_t b = 0; b < num_buckets; ++b) {
        const size_t first_node = b << low_bits;
        if (first_node >= num_nodes) {
            break;
        }
        const size_t bucket_nodes = std::min(num_nodes - first_node, size_t{1} << low_bits);
        const uint32_t begin = bucket_start[b];
        const uint32_t end = bucket_start[b + 1];
        if (begin == end) {
            std::fill(row_ptr.begin() + first_node, row_ptr.begin() + first_node + bucket_nodes, begin);
            continue;
        }
        std::fill(local.begin(), local.begin() + bucket_nodes, 0);
        for (uint32_t k = begin; k < end; ++k) {
            ++local[records[k].node - first_node];
        }
        uint32_t offset = begin;
        for (size_t x = 0; x < bucket_nodes; ++x) {
            row_ptr[first_node + x] = offset;
            const uint32_t count = local[x];
            local[x] = offset;
            offset += count;
        }
        for (uint32_t k = begin; k < end; ++k) {
            const Record& record = records[k];
            neighbors[local[record.node - first_node]++] = {record.neighbor, record.cost};
        }
    }
    row_ptr[num_nodes] = static_cast<uint32_t>(num_records);
}

}
}
