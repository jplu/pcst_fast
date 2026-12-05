#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pruning/pruning_utils.h"

#include <vector>
#include <cassert>
#include <algorithm>
#include <bit>

namespace cluster_approx {
namespace pruning {

namespace {

// The main loop walks the phase-1 edges backwards: the edge processed `d` iterations later is
// intermediate_edges[i - d]. Its data is prefetched in two stages: at distance kFarPrefetch the
// addresses known from the edge itself, at kNearPrefetch the addresses that need a value loaded
// from the first stage's lines (in cache by then).
constexpr size_t kFarPrefetch = 16;
constexpr size_t kNearPrefetch = 8;

}  // namespace

void GWPruner::mark_clusters_as_necessary_from_node(NodeId start_node_index) {
    const ClusterId* const merged_into = merged_into_->data();
    ClusterId current_cluster_idx = start_node_index;
    while (current_cluster_idx >= 0 && static_cast<size_t>(current_cluster_idx) < num_clusters_) {
        uint64_t& word = cluster_necessary_[static_cast<size_t>(current_cluster_idx) >> 6];
        const uint64_t bit = uint64_t{1} << (current_cluster_idx & 63);
        if (word & bit) {
            break;
        }
        word |= bit;
        current_cluster_idx = merged_into[current_cluster_idx];
    }
}

// Addresses known from the edge itself: the deletion flags of its endpoints, the first step of
// the merge-tree walks from them (the parents of their singleton clusters) and the neighbour list
// bounds of the inactive node of its merge event. (The necessity bits stay in cache.)
// Prefetching only: every index is range checked, nothing is written.
FORCE_INLINE void GWPruner::prefetch_far(const IntermediateEdge& edge, const CoreAlgorithmResult& core) const {
    PCST_PREFETCH(&node_deleted_[edge.u]);
    PCST_PREFETCH(&node_deleted_[edge.v]);
    const ClusterId* const merged_into = merged_into_->data();
    if (static_cast<size_t>(edge.u) < num_clusters_) PCST_PREFETCH(merged_into + edge.u);
    if (static_cast<size_t>(edge.v) < num_clusters_) PCST_PREFETCH(merged_into + edge.v);
    const EventId event = edge.inactive_merge_event;
    if (event != kInvalidEventId && static_cast<size_t>(event) < core.inactive_merge_events.size()) {
        const InactiveMergeEvent& merge_event = core.inactive_merge_events[event];
        if (forest_built_ && static_cast<size_t>(merge_event.inactive_cluster_node) < num_nodes_) {
            PCST_PREFETCH(&forest_start_[merge_event.inactive_cluster_node]);
        }
    }
}

// Addresses that need a value from the lines prefetched by prefetch_far: the second step of the
// merge-tree walks (the parents of the endpoints' singleton clusters) and the neighbour list of
// the inactive node.
FORCE_INLINE void GWPruner::prefetch_near(const IntermediateEdge& edge, const CoreAlgorithmResult& core) const {
    const ClusterId* const merged_into = merged_into_->data();
    for (const NodeId node : {edge.u, edge.v}) {
        if (static_cast<size_t>(node) < num_clusters_) {
            const ClusterId parent = merged_into[node];
            if (parent >= 0 && static_cast<size_t>(parent) < num_clusters_) PCST_PREFETCH(merged_into + parent);
        }
    }
    const EventId event = edge.inactive_merge_event;
    if (forest_built_ && event != kInvalidEventId && static_cast<size_t>(event) < core.inactive_merge_events.size()) {
        const NodeId node = core.inactive_merge_events[event].inactive_cluster_node;
        if (static_cast<size_t>(node) < num_nodes_) {
            PCST_PREFETCH(forest_neighbors_.data() + forest_start_[node]);
        }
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
    num_clusters_ = core.cluster_merged_into.size();
    cluster_necessary_.assign((num_clusters_ + 63) / 64, 0);

    const std::vector<IntermediateEdge> intermediate_edges = filter_phase1_edges(graph, core);
    if (intermediate_edges.empty()) {
        return { build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter), {} };
    }

    // The neighbour lists are only needed to delete nodes: built on the first deletion.
    forest_edges_ = &intermediate_edges;
    num_nodes_ = num_nodes;
    forest_built_ = false;

    std::vector<EdgeId> final_edges;
    final_edges.reserve(intermediate_edges.size());

    const IntermediateEdge* const edges = intermediate_edges.data();
    for (size_t i = intermediate_edges.size(); i-- > 0;) {
        if (i >= kFarPrefetch) prefetch_far(edges[i - kFarPrefetch], core);
        if (i >= kNearPrefetch) prefetch_near(edges[i - kNearPrefetch], core);

        const IntermediateEdge& edge = edges[i];
        const EdgeId current_edge_index = edge.id;
        const NodeId u = edge.u;
        const NodeId v = edge.v;

        if (node_deleted_[u] && node_deleted_[v]) {
            continue;
        }

        const EventId merge_event_id = edge.inactive_merge_event;

        if (merge_event_id == kInvalidEventId) {
            final_edges.push_back(current_edge_index);
            mark_clusters_as_necessary_from_node(u);
            mark_clusters_as_necessary_from_node(v);
        } else {
            const InactiveMergeEvent& merge_event = core.inactive_merge_events[merge_event_id];
            const ClusterId inactive_cluster_index = merge_event.inactive_cluster_index;

            if (static_cast<size_t>(inactive_cluster_index) < num_clusters_ &&
                    is_necessary(inactive_cluster_index)) {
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

    // The edges are kept in the order of the loop (reverse phase-1 order), as in the original.
    PruningResult result;
    result.edges = std::move(final_edges);
    result.nodes = build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter);
    forest_edges_ = nullptr;
    merged_into_ = nullptr;
    return result;
}

void GWPruner::build_forest() {
    // Groups the (node, neighbour) pairs by node in two steps with sequential accesses (a direct
    // counting sort does one random read-modify-write per pair, which is much slower once the
    // node arrays leave the cache): the pairs are first distributed to at most 2048 buckets by the
    // high bits of their node, then each bucket (a small range of nodes, in cache) is counting
    // sorted into the final arrays. The order of a node's neighbours is irrelevant here.
    const std::vector<IntermediateEdge>& edges = *forest_edges_;
    const size_t num_nodes = num_nodes_;
    const size_t num_pairs = 2 * edges.size();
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

    struct Pair {
        uint32_t node;
        NodeId neighbor;
    };
    LargeVector<Pair> pairs(num_pairs);
    std::vector<uint32_t> cursor(bucket_start.begin(), bucket_start.end() - 1);
    for (const IntermediateEdge& edge : edges) {
        pairs[cursor[static_cast<uint32_t>(edge.u) >> low_bits]++] = {static_cast<uint32_t>(edge.u), edge.v};
        pairs[cursor[static_cast<uint32_t>(edge.v) >> low_bits]++] = {static_cast<uint32_t>(edge.v), edge.u};
    }

    std::vector<uint32_t>& start = forest_start_;
    start.resize(num_nodes + 1);
    forest_neighbors_.resize(num_pairs);
    NodeId* const neighbors = forest_neighbors_.data();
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
        if (begin == end) {  // no edge in this range of nodes (common when the forest is small)
            std::fill(start.begin() + first_node, start.begin() + first_node + bucket_nodes, begin);
            continue;
        }
        std::fill(local.begin(), local.begin() + bucket_nodes, 0);
        for (uint32_t k = begin; k < end; ++k) {
            ++local[pairs[k].node - first_node];
        }
        uint32_t offset = begin;
        for (size_t x = 0; x < bucket_nodes; ++x) {
            start[first_node + x] = offset;
            const uint32_t count = local[x];
            local[x] = offset;
            offset += count;
        }
        for (uint32_t k = begin; k < end; ++k) {
            neighbors[local[pairs[k].node - first_node]++] = pairs[k].neighbor;
        }
    }
    start[num_nodes] = static_cast<uint32_t>(num_pairs);
    forest_built_ = true;
}

void GWPruner::mark_nodes_as_deleted(NodeId start_node_index, NodeId parent_node_index) {
    if (node_deleted_[start_node_index]) {
        return;
    }
    if (!forest_built_) {
        build_forest();
    }

    node_deleted_[start_node_index] = 1;
    node_queue_.clear();

    // Breadth-first walk. As in the original pcst_fast, `parent_node_index` is excluded at every
    // level of the walk. The deleted set does not depend on the order of the visits. Most walks
    // only delete their start node (a leaf): the queue only holds the nodes deleted after it.
    const uint32_t* const start = forest_start_.data();
    const NodeId* const neighbors = forest_neighbors_.data();
    NodeId current_node = start_node_index;
    size_t next = 0;
    while (true) {
        const uint32_t end = start[current_node + 1];
        for (uint32_t k = start[current_node]; k < end; ++k) {
            const NodeId neighbor_node = neighbors[k];
            if (neighbor_node == parent_node_index || node_deleted_[neighbor_node]) {
                continue;
            }
            node_deleted_[neighbor_node] = 1;
            node_queue_.push_back(neighbor_node);
        }
        if (next == node_queue_.size()) {
            break;
        }
        if (next + 8 < node_queue_.size()) PCST_PREFETCH(&start[node_queue_[next + 8]]);
        if (next + 4 < node_queue_.size()) PCST_PREFETCH(neighbors + start[node_queue_[next + 4]]);
        current_node = node_queue_[next++];
    }
}

}
}
