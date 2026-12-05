#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/pcst_core_internals.h"

#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <limits>
#include <cassert>
#include <format>
#include <bit>
#include <type_traits>

namespace cluster_approx {

PCSTCoreAlgorithm::PCSTCoreAlgorithm(const GraphData& graph,
                                     int target_num_active_clusters,
                                     Logger* logger)
    : graph_(graph),
      target_num_active_clusters_(target_num_active_clusters),
      logger_(logger) {
    assert(logger_ != nullptr && "Logger cannot be null.");
    const size_t num_nodes = graph_.prizes.size();
    const size_t num_edges = graph_.edges.size();

    if (graph_.root != kInvalidNodeId && target_num_active_clusters != 0) {
        logger_->log(LogLevel::ERROR,
                     "Target number of active clusters ({}) must be 0 for rooted problems (root = {}).",
                     target_num_active_clusters, graph_.root);
        throw std::invalid_argument(std::format(
                                        "Target number of active clusters ({}) must be 0 for rooted problems (root = {}).",
                                        target_num_active_clusters, graph_.root));
    }
    if (target_num_active_clusters < 0) {
        logger_->log(LogLevel::ERROR,
                     "Target number of active clusters ({}) cannot be negative.",
                     target_num_active_clusters);
        throw std::invalid_argument(std::format(
                                        "Target number of active clusters ({}) cannot be negative.",
                                        target_num_active_clusters));
    }

    if (graph_.prizes.empty()) {
        logger_->log(LogLevel::ERROR, "Prizes data cannot be empty.");
        throw std::invalid_argument("Prizes data cannot be empty.");
    }
    if (graph_.edges.size() != graph_.costs.size()) {
        logger_->log(LogLevel::ERROR,
                     "Number of edges ({}) does not match number of costs ({}).",
                     graph_.edges.size(), graph_.costs.size());
        throw std::invalid_argument(std::format(
                                        "Number of edges ({}) does not match number of costs ({}).",
                                        graph_.edges.size(), graph_.costs.size()));
    }

    for (size_t i = 0; i < num_nodes; ++i) {
        // !(x >= 0) rejects both negative values and NaN with a single comparison.
        if (!(graph_.prizes[i] >= 0.0)) {
            logger_->log(LogLevel::ERROR, "Prize for node {} ({}) is negative or NaN.", i, graph_.prizes[i]);
            throw std::invalid_argument(std::format("Prize for node {} ({}) is negative or NaN.", i, graph_.prizes[i]));
        }
    }

    for (size_t i = 0; i < num_edges; ++i) {
        const double cost = graph_.costs[i];
        if (!(cost >= 0.0)) {
            logger_->log(LogLevel::ERROR, "Cost for edge {} ({}) is negative or NaN.", i, cost);
            throw std::invalid_argument(std::format("Cost for edge {} ({}) is negative or NaN.", i, cost));
        }
        
        const NodeId u = graph_.edges[i].first;
        const NodeId v = graph_.edges[i].second;
        if (u < 0 || static_cast<size_t>(u) >= num_nodes || v < 0 || static_cast<size_t>(v) >= num_nodes) {
            logger_->log(LogLevel::ERROR, "Edge {} ({}, {}) endpoint out of range [0, {}).", i, u, v, num_nodes);
            throw std::invalid_argument(std::format("Edge {} ({}, {}) endpoint out of range [0, {}).", i, u, v, num_nodes));
        }
    }

    logger_->log(LogLevel::INFO, "PCSTCoreAlgorithm initialized. Target clusters: {}.", target_num_active_clusters_);
}



PCSTCoreAlgorithm::~PCSTCoreAlgorithm() {}

// ---------------------------------------------------------------------------------------------
// Overview
//
// Edge events are kept in one monotone queue ordered by time (instead of one pairing heap per
// cluster plus a heap of clusters). An entry stores the event time computed when it was created,
// under the assumption that its clusters keep growing. Two things can invalidate that time:
//
//  * a newer event for the same edge part (decrease-key): entries carry the part's version and
//    stale ones are skipped when popped. When both parts of an edge get events at the same time,
//    only the first part's entry is queued and carries the second one (twin entries, see
//    EventEntry), which would otherwise always be popped stale;
//  * a pause: while a cluster is inactive its parts do not progress, and the events of its parts
//    are delayed by the time it spent inactive once it is merged back into an active cluster.
//    Pauses are recorded on the merge tree (like moats) and accumulated with the same path
//    compression; an entry whose path has seen new pauses is pushed back with the delay added.
//
// Events of an inactive cluster cannot be scheduled: they are parked on the cluster and pushed
// back (delayed by the pause) when the cluster is merged into an active one.
//
// Simultaneous events are processed in a fixed order, independent of the order in which their
// entries were pushed: cluster deactivations first, in cluster index order, then edge events in
// edge part index order (MonotoneRadixQueue orders its entries by (key, id)). Parking, resuming
// and delaying events only change when entries are pushed, so they do not affect the results
// (up to the rounding of the floating-point sums, which can be grouped differently).
//
// Nodes with a zero prize (most nodes of typical inputs) deactivate at time 0, before any edge
// event: they are created inactive, and the events of their edge parts are never queued while
// they are inactive. Their parts are listed by node (node_parts_), and the events are pushed
// when the node resumes, with the times they would have had. The edges between such a node and
// a growing one get the times that their first event, which would only find the node inactive,
// would give them (see initialize() and resume_node_parts()).
// ---------------------------------------------------------------------------------------------

namespace {

// Time of the initial event of the parts of an edge: both endpoints grow from time 0 and meet
// halfway, unless one of them is the root (which does not grow).
FORCE_INLINE double initial_event_time(const EdgeRec& edge, NodeId root) noexcept {
    return (edge.endpoint[0] != root && edge.endpoint[1] != root) ? edge.cost * 0.5 : edge.cost;
}

// Edges whose initial event, between a growing node and an inactive one, is a growth event
// (see initialize()): not a zero cost (the event is a merge) nor an infinite one (it never fires).
FORCE_INLINE bool has_positive_finite_cost(const EdgeRec& edge) noexcept {
    return edge.cost > 0.0 && edge.cost < std::numeric_limits<double>::infinity();
}

}  // namespace

FORCE_INLINE bool PCSTCoreAlgorithm::is_current(const EventEntry& entry) noexcept {
    const uint32_t state = part_state(entry.id);
    return (state & EdgeRec::kInHeap) && state / EdgeRec::kVersionUnit == (entry.version & ~EventEntry::kCarriesTwin);
}

FORCE_INLINE void PCSTCoreAlgorithm::park(ClusterId cluster_idx, EventEntry entry) {
    // The parts of a node with implicit parking never have a queued event while it is inactive.
    assert(up_[cluster_idx] != ClusterHot::kTopImplicit);
    stats_.num_parked_events++;
    int32_t& head = cluster_cold_[cluster_idx].parked_head;
    parked_.push_back(ParkedEntry{entry, head});
    head = static_cast<int32_t>(parked_.size() - 1);
}

FORCE_INLINE uint32_t PCSTCoreAlgorithm::new_version(EdgePartId part, const PathSums& sums) {
    uint32_t& state = part_state(part);
    state = ((state + EdgeRec::kVersionUnit) | EdgeRec::kInHeap) & ~EdgeRec::kTwin;
    edges_[part >> 1].base_pauses[part & 1] = sums.pauses;
    if (sums.pauses != 0) base_pause_[part] = sums.pause;
    return state / EdgeRec::kVersionUnit;
}

FORCE_INLINE void PCSTCoreAlgorithm::schedule(EdgePartId part, double time, const PathSums& sums) {
    assert(sums.top_state == ClusterHot::kTopActive);
    events_.push(EventEntry{time, part, new_version(part, sums)});
}

FORCE_INLINE void PCSTCoreAlgorithm::schedule_both(EdgeId edge, double time, const PathSums& sums0, const PathSums& sums1) {
    assert(sums0.top_state == ClusterHot::kTopActive && sums1.top_state == ClusterHot::kTopActive);
    const uint32_t version = new_version(2 * edge, sums0);
    new_version(2 * edge + 1, sums1);
    edges_[edge].state[1] |= EdgeRec::kTwin;
    stats_.num_twin_events++;
    events_.push(EventEntry{time, 2 * edge, version | EventEntry::kCarriesTwin});
}

FORCE_INLINE void PCSTCoreAlgorithm::release_twin(EdgePartId part, double key) {
    uint32_t& twin_state = part_state(part + 1);
    if (twin_state & EdgeRec::kTwin) {
        assert(twin_state & EdgeRec::kInHeap);
        twin_state &= ~EdgeRec::kTwin;
        stats_.num_released_twins++;
        events_.push(EventEntry{key, part + 1, twin_state / EdgeRec::kVersionUnit});
    }
}

FORCE_INLINE void PCSTCoreAlgorithm::schedule_inactive(EdgePartId part, const PathSums& sums) {
    const uint32_t version = new_version(part, sums);
    // With implicit parking, resume_node_parts() finds the part when the node resumes.
    if (sums.top_state != ClusterHot::kTopImplicit) {
        park(sums.top, EventEntry{cluster_cold_[sums.top].active_end_time, part, version});
    }
}

// The entry's time assumed that its clusters kept growing: it is delayed by the pause (and
// cannot be earlier than now). The pause is added to the base of the part's path sums, so that
// it is not counted again when the entry is popped.
FORCE_INLINE void PCSTCoreAlgorithm::resume(EventEntry entry, double pause, double event_time) {
    entry.key = std::max(entry.key + pause, event_time);
    stats_.num_resumed_events++;
    if (pause > 0.0) {
        uint32_t& base_pauses = edges_[entry.id >> 1].base_pauses[entry.id & 1];
        double& base_pause = base_pause_[entry.id];
        base_pause = (base_pauses != 0 ? base_pause : 0.0) + pause;
        ++base_pauses;
    }
    events_.push(entry);
}

// Prefetch pipeline over the next events, in pop order (MonotoneRadixQueue::upcoming), called
// after every pop: each event is seen at distances 15, 7, 3 and 1, and each stage uses what the
// previous one fetched: the edge record, then the clusters of its endpoints, then their parents,
// then their grandparents (the first steps of the event's path walks, see get_sums). For an
// endpoint with implicit parking (most often merged by the event, see resume_node_parts), the
// last two stages fetch its part list instead. Prefetching only: nothing is written, and a wrong
// guess (a later push coming first) only costs bandwidth.
FORCE_INLINE void PCSTCoreAlgorithm::prefetch_upcoming() {
    if (const EventEntry* next = events_.upcoming(15)) {
        PCST_PREFETCH(&edges_[next->id >> 1]);
    }
    if (const EventEntry* next = events_.upcoming(7)) {
        const EdgeRec& edge = edges_[next->id >> 1];
        for (const NodeId node : edge.endpoint) {
            PCST_PREFETCH(&up_[node]);
            PCST_PREFETCH(&clusters_[node]);
        }
    }
    if (const EventEntry* next = events_.upcoming(3)) {
        const EdgeRec& edge = edges_[next->id >> 1];
        for (const NodeId node : edge.endpoint) {
            const ClusterId parent = up_[node];
            if (parent >= 0) {
                PCST_PREFETCH(&up_[parent]);
                PCST_PREFETCH(&clusters_[parent]);
            } else if (parent == ClusterHot::kTopImplicit) {
                PCST_PREFETCH(&node_parts_start_[node]);
            }
        }
    }
    if (const EventEntry* next = events_.upcoming(1)) {
        const EdgeRec& edge = edges_[next->id >> 1];
        for (const NodeId node : edge.endpoint) {
            const ClusterId parent = up_[node];
            if (parent < 0) {
                if (parent == ClusterHot::kTopImplicit) PCST_PREFETCH(node_parts_.data() + node_parts_start_[node]);
                continue;
            }
            const ClusterId grandparent = up_[parent];
            if (grandparent >= 0) {
                PCST_PREFETCH(&up_[grandparent]);
                PCST_PREFETCH(&clusters_[grandparent]);
            }
        }
    }
}

void PCSTCoreAlgorithm::initialize() {
    current_time_ = 0.0;
    num_active_clusters_ = 0;
    stats_ = Statistics();
    phase1_result_edges_.clear();
    phase1_edge_data_.clear();
    {
        // Every merge reduces the number of clusters by one.
        const size_t max_merges = graph_.prizes.size() > 0 ? graph_.prizes.size() - 1 : 0;
        phase1_result_edges_.reserve(max_merges);
        phase1_edge_data_.reserve(max_merges);
    }
    inactive_merge_events_.clear();
    events_.clear();
    parked_.clear();
    parked_.reserve(2 * graph_.edges.size() + 1024);
    if (graph_.root != kInvalidNodeId) node_in_root_cluster_.assign(graph_.prizes.size(), 0);

    const size_t num_nodes = graph_.prizes.size();
    const size_t num_edges = graph_.edges.size();
    const size_t max_clusters = num_nodes + (num_nodes > 0 ? num_nodes - 1 : 0);
    const NodeId root = graph_.root;

    // Only the node clusters are initialised here; merged clusters are initialised when created.
    clusters_.resize(max_clusters);
    up_.resize(max_clusters);
    cluster_cold_.resize(max_clusters);
    root_cluster_ = (root != kInvalidNodeId) ? root : kInvalidClusterId;
    cluster_child_cluster_1_.resize(max_clusters);
    cluster_child_cluster_2_.resize(max_clusters);
    num_created_clusters_ = static_cast<int32_t>(num_nodes);

    edges_.resize(num_edges);
    edge_inactive_merge_event_ids_.assign(num_edges, kInvalidEventId);
    inactive_merge_events_.reserve(num_nodes);

    deactivations_.clear();
    base_pause_.resize(2 * num_edges);

    // Zero-prize nodes deactivate at time 0, before any edge event (a deactivation wins a tie
    // against an edge event), in index order, as long as more clusters than the target are
    // active: they are created inactive (moat 0, deactivated at time 0), with implicit parking.
    implicit_nodes_.assign((num_nodes + 63) / 64, 0);
    int64_t num_active = static_cast<int64_t>(num_nodes) - (root != kInvalidNodeId ? 1 : 0);
    for (NodeId i = 0; i < static_cast<NodeId>(num_nodes); ++i) {
        const double prize = graph_.prizes[i];
        clusters_[i] = ClusterHot{0.0, 0.0, 0.0, 0, 0};
        if (i == root) {
            up_[i] = ClusterHot::kTopRoot;
            cluster_cold_[i] = ClusterCold{prize, 0.0, 0.0, kInvalidClusterId, -1};
        } else if (prize == 0.0 && num_active > target_num_active_clusters_) {
            up_[i] = ClusterHot::kTopImplicit;
            cluster_cold_[i] = ClusterCold{prize, 0.0, 0.0, kInvalidClusterId, -1};
            implicit_nodes_[static_cast<uint32_t>(i) >> 6] |= uint64_t{1} << (i & 63);
            --num_active;
            stats_.num_cluster_events++;
            stats_.num_implicit_nodes++;
        } else {
            up_[i] = ClusterHot::kTopActive;
            cluster_cold_[i] = ClusterCold{prize, 0.0, -1.0, kInvalidClusterId, -1};
            deactivations_.push(EventEntry{prize, i, 0});
        }
    }
    num_active_clusters_ = static_cast<int>(num_active);

    // Edge records and initial events. The parts at implicit nodes get no queue entry: they are
    // counted per bucket of 2^low_bits consecutive nodes, then listed by build_node_parts().
    //
    // An edge between a growing node and an implicit one starts with the events that its first
    // event (at half its cost, the time at which two growing nodes would meet) would schedule:
    // the growing side has to cover the whole cost alone, and the inactive side is re-examined
    // as soon as it resumes (scheduled at its deactivation time, see handle_edge_event). Same
    // event times, without that first event (up to rounding: the first event would have computed
    // them from the moat sums at its time). resume_node_parts() does the same for the edges of
    // a resuming node towards nodes still inactive.
    const int node_bits = num_nodes <= 1 ? 1 : std::bit_width(static_cast<uint32_t>(num_nodes - 1));
    const int low_bits = node_bits - std::min(node_bits, 11);
    std::vector<uint32_t> bucket_start((size_t{1} << (node_bits - low_bits)) + 1, 0);
    size_t num_node_parts = 0;
    int64_t num_twins = 0;
    int64_t num_skipped = 0;
    constexpr uint32_t kFreshState = EdgeRec::kVersionUnit | EdgeRec::kInHeap;
    for (EdgeId e = 0; e < static_cast<EdgeId>(num_edges); ++e) {
        const NodeId u = graph_.edges[e].first;
        const NodeId v = graph_.edges[e].second;
        EdgeRec& edge = edges_[e];
        edge.cost = graph_.costs[e];
        edge.endpoint[0] = u;
        edge.endpoint[1] = v;
        edge.state[0] = 0;
        edge.state[1] = 0;
        edge.base_pauses[0] = 0;
        edge.base_pauses[1] = 0;
        if (u == v) {
            edge.state[0] = edge.state[1] = EdgeRec::kDeleted;
            continue;
        }
        const double key = initial_event_time(edge, root);
        const bool positive_finite_cost = has_positive_finite_cost(edge);
        const bool node_implicit[2] = {is_implicit(u), is_implicit(v)};
        for (int side = 0; side < 2; ++side) {
            const NodeId node = edge.endpoint[side];
            if (node == root) continue;  // the root does not grow: its parts never have events
            edge.state[side] = kFreshState;
            const NodeId other = edge.endpoint[side ^ 1];
            if (node_implicit[side]) {
                ++bucket_start[(static_cast<uint32_t>(node) >> low_bits) + 1];
                ++num_node_parts;
                if (positive_finite_cost && other != root && !node_implicit[side ^ 1]) {
                    edge.state[side] += EdgeRec::kVersionUnit;  // scheduled at its deactivation time
                    ++num_skipped;
                }
            } else if (side == 1 && edge.state[0] == kFreshState && !node_implicit[0]) {
                // Both parts start with the same event: the first part's entry carries it.
                edge.state[1] |= EdgeRec::kTwin;
                ++num_twins;
            } else {
                const bool alone = positive_finite_cost && node_implicit[side ^ 1];
                const bool both = side == 0 && !node_implicit[1] && v != root;
                events_.push(EventEntry{alone ? edge.cost : key, 2 * e + side, both ? 1 | EventEntry::kCarriesTwin : 1});
            }
        }
    }
    stats_.num_twin_events += num_twins;
    stats_.num_skipped_initial_events += num_skipped;
    stats_.num_implicit_parts += static_cast<int64_t>(num_node_parts);
    if (num_node_parts != 0) build_node_parts(low_bits, bucket_start, num_node_parts);
}

// Lists the parts of the implicit nodes by node (node_parts_start_, node_parts_) with a counting
// sort in two steps with sequential accesses (a direct counting sort does one random
// read-modify-write per part, much slower once the node arrays leave the cache; the pruners
// build their adjacency lists the same way): the parts are distributed to buckets of 2^low_bits
// consecutive nodes (bucket_start[b + 1]: number of parts of bucket b), then each bucket, a
// small range of nodes in cache, is counting sorted into node_parts_. The order of a node's
// parts is irrelevant (the queue orders the events by time and part).
void PCSTCoreAlgorithm::build_node_parts(int low_bits, std::vector<uint32_t>& bucket_start, size_t num_parts) {
    const size_t num_nodes = graph_.prizes.size();
    const size_t num_buckets = bucket_start.size() - 1;
    for (size_t b = 0; b < num_buckets; ++b) {
        bucket_start[b + 1] += bucket_start[b];
    }

    struct NodePart {
        uint32_t node;
        EdgePartId part;
    };
    LargeVector<NodePart> pairs(num_parts);
    std::vector<uint32_t> cursor(bucket_start.begin(), bucket_start.end() - 1);
    const EdgeId num_edges = static_cast<EdgeId>(edges_.size());
    for (EdgeId e = 0; e < num_edges; ++e) {
        const EdgeRec& edge = edges_[e];
        for (int side = 0; side < 2; ++side) {
            const NodeId node = edge.endpoint[side];
            if ((edge.state[side] & EdgeRec::kInHeap) && is_implicit(node)) {
                pairs[cursor[static_cast<uint32_t>(node) >> low_bits]++] = {static_cast<uint32_t>(node), 2 * e + side};
            }
        }
    }

    node_parts_start_.resize(num_nodes + 1);
    node_parts_.resize(num_parts);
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
            std::fill(node_parts_start_.begin() + first_node, node_parts_start_.begin() + first_node + bucket_nodes, begin);
            continue;
        }
        std::fill(local.begin(), local.begin() + bucket_nodes, 0);
        for (uint32_t k = begin; k < end; ++k) {
            ++local[pairs[k].node - first_node];
        }
        uint32_t offset = begin;
        for (size_t x = 0; x < bucket_nodes; ++x) {
            node_parts_start_[first_node + x] = offset;
            const uint32_t count = local[x];
            local[x] = offset;
            offset += count;
        }
        for (uint32_t k = begin; k < end; ++k) {
            node_parts_[local[pairs[k].node - first_node]++] = pairs[k].part;
        }
    }
    node_parts_start_[num_nodes] = static_cast<uint32_t>(num_parts);
}

CoreAlgorithmResult PCSTCoreAlgorithm::run() {
    initialize();

    constexpr double kInf = std::numeric_limits<double>::infinity();
    const bool has_root = graph_.root != kInvalidNodeId;

    while (num_active_clusters_ > target_num_active_clusters_) {
        const double edge_event_time = events_.empty() ? kInf : events_.min_key();

        const double cluster_event_time = deactivations_.empty() ? kInf : deactivations_.peek_min_key();

        if (edge_event_time == kInf && cluster_event_time == kInf) {
            break;
        }

        // Strict comparison (as in the original pcst_fast): on ties the cluster deactivation is
        // processed first. A tolerance here would favour merges and could move time backwards.
        if (edge_event_time < cluster_event_time) {
            EventEntry entry = events_.pop();
            prefetch_upcoming();

            // Entries that are not processed below give the twin they carry its own entry.
            const bool carries_twin = (entry.version & EventEntry::kCarriesTwin) != 0;
            entry.version &= ~EventEntry::kCarriesTwin;

            if (!is_current(entry)) {
                stats_.num_stale_entries++;
                if (carries_twin) release_twin(entry.id, entry.key);
                continue;  // superseded by a newer event of the part, or the part was deleted
            }
            const NodeId endpoint = edges_[entry.id >> 1].endpoint[entry.id & 1];
            if (has_root && node_in_root_cluster_[endpoint]) {
                stats_.num_root_dropped_entries++;
                if (carries_twin) release_twin(entry.id, entry.key);
                continue;  // the root cluster never grows again: this event can never fire
            }
            current_time_ = edge_event_time;

            const PathSums current = get_sums(entry.id);

            const bool top_active = current.top_state == ClusterHot::kTopActive;
            if (current.top_state == ClusterHot::kTopRoot) {
                node_in_root_cluster_[endpoint] = 1;  // skip this node's next events early
                stats_.num_root_dropped_entries++;
                if (carries_twin) release_twin(entry.id, entry.key);
                continue;
            }
            uint32_t& base_pauses = edges_[entry.id >> 1].base_pauses[entry.id & 1];
            if (carries_twin && (current.pauses != base_pauses || !top_active)) {
                release_twin(entry.id, entry.key);
            }
            if (current.pauses != base_pauses) {
                // Clusters on the part's path paused since the entry was created: delay it.
                stats_.num_delayed_entries++;
                const double base_pause = base_pauses != 0 ? base_pause_[entry.id] : 0.0;
                entry.key = std::max(entry.key + (current.pause - base_pause), edge_event_time);
                base_pause_[entry.id] = current.pause;
                base_pauses = current.pauses;
                if (top_active) events_.push(entry);
                else park(current.top, entry);
                continue;
            }
            if (!top_active) {
                park(current.top, entry);  // resumes when the cluster is merged
                continue;
            }

            part_state(entry.id) &= ~EdgeRec::kInHeap;
            stats_.total_num_edge_events++;
#ifndef NDEBUG
            const uint32_t twin_state_before = carries_twin ? part_state(entry.id + 1) : 0;
#endif
            handle_edge_event(edge_event_time, entry.id, current);
            // Processing the event gave the twin a new event or deleted it (see EventEntry).
            assert(!carries_twin || (part_state(entry.id + 1) & EdgeRec::kDeleted) ||
                   part_state(entry.id + 1) / EdgeRec::kVersionUnit != twin_state_before / EdgeRec::kVersionUnit);
        } else {
            const EventEntry entry = deactivations_.pop();
            if (!is_active(entry.id)) {
                continue;  // the cluster was merged before deactivating
            }
            stats_.num_cluster_events++;
            current_time_ = cluster_event_time;
            handle_cluster_event(current_time_, entry.id);
        }
    }

    node_good_.assign(graph_.prizes.size(), 0);
    if (graph_.root != kInvalidNodeId) {
        const ClusterId final_root_cluster = root_cluster_;
        if (final_root_cluster != kInvalidClusterId) mark_nodes_as_good(final_root_cluster);
        else if (graph_.root >= 0 && static_cast<size_t>(graph_.root) < node_good_.size()) node_good_[graph_.root] = 1;
    } else {
        for (ClusterId i = 0; i < num_created_clusters_; ++i) {
            // Active clusters are never merged.
            if (is_active(i)) {
                mark_nodes_as_good(i);
            }
        }
    }

    CoreAlgorithmResult result = build_core_result();
    release_working_memory();
    return result;
}

void PCSTCoreAlgorithm::handle_edge_event(double event_time, EdgePartId edge_part_index, const PathSums& current) {
    const EdgeId edge_index = edge_part_index / 2;
    EdgeRec& edge = edges_[edge_index];
    const int current_side = edge_part_index & 1;
    const int other_side = current_side ^ 1;
    const EdgePartId other_edge_part_index = get_other_edge_part_index(edge_part_index);

    if (edge.state[current_side] & EdgeRec::kDeleted) {
        stats_.num_deleted_edge_events++;
        return;
    }

    // Deleting a part also cancels its pending event.
    auto delete_part = [&edge](int side) {
        edge.state[side] = (edge.state[side] | EdgeRec::kDeleted) & ~(EdgeRec::kInHeap | EdgeRec::kTwin);
    };

    const double current_edge_cost = edge.cost;
    const PathSums other = get_sums(other_edge_part_index);
    // Merges and growth against an inactive cluster read the clusters' cold records.
    PCST_PREFETCH(&cluster_cold_[current.top]);
    PCST_PREFETCH(&cluster_cold_[other.top]);

    if (current.top == other.top) {
        stats_.num_merged_edge_events++;
        delete_part(current_side);
        delete_part(other_side);
        return;
    }

    if (edge.state[other_side] & EdgeRec::kDeleted) {
        stats_.num_deleted_edge_events++;
        delete_part(current_side);
        return;
    }

    const double remainder = current_edge_cost - current.total - other.total;

    const bool current_cluster_active = current.top_state == ClusterHot::kTopActive;
    const bool other_cluster_active = other.top_state == ClusterHot::kTopActive;
    // Time at which the edge would next be examined if it is not tight now.
    const double next_event_time = event_time + (current_cluster_active && other_cluster_active ? remainder * 0.5 : remainder);

    // Relative tolerance only, so that the result does not depend on the scale of the input.
    // The edge is also tight when the remainder is below the resolution of the current time:
    // rescheduling it at the same time would loop forever (e.g. denormal costs, where half the
    // remainder rounds to zero).
    if (remainder < eps_ * current_edge_cost || remainder == 0.0 || !(next_event_time > event_time)) {
        stats_.total_num_merge_events++;
        phase1_result_edges_.push_back(edge_index);
        phase1_edge_data_.push_back({edge.endpoint[0], edge.endpoint[1], current_edge_cost, kInvalidEventId});

        delete_part(other_side);
        const ClusterId u_top = current_side == 0 ? current.top : other.top;
        const ClusterId v_top = current_side == 0 ? other.top : current.top;
        merge_clusters(current.top, other.top, u_top, v_top, edge_index, event_time, std::max(0.0, remainder));
        return;
    }

    stats_.total_num_edge_growth_events++;

    if (current_cluster_active && other_cluster_active) {
        stats_.num_active_active_edge_growth_events++;

        const double time_to_meet = next_event_time;
        if (edge.state[other_side] & EdgeRec::kInHeap) {
            schedule_both(edge_index, time_to_meet, current_side == 0 ? current : other, current_side == 0 ? other : current);
        } else {
            schedule(edge_part_index, time_to_meet, current);
        }
    } else {
        stats_.num_active_inactive_edge_growth_events++;

        const EdgePartId active_part_idx = current_cluster_active ? edge_part_index : other_edge_part_index;
        const EdgePartId inactive_part_idx = current_cluster_active ? other_edge_part_index : edge_part_index;
        const PathSums& active = current_cluster_active ? current : other;
        const PathSums& inactive = current_cluster_active ? other : current;

        schedule(active_part_idx, next_event_time, active);
        if (edge.state[inactive_part_idx & 1] & EdgeRec::kInHeap) {
            schedule_inactive(inactive_part_idx, inactive);
        }
    }
}

void PCSTCoreAlgorithm::handle_cluster_event(double event_time, ClusterId cluster_index) {
    ClusterHot& cluster = clusters_[cluster_index];
    up_[cluster_index] = ClusterHot::kTopInactive;
    cluster_cold_[cluster_index].active_end_time = event_time;
    cluster.start_or_moat = event_time - cluster.start_or_moat;  // start time -> moat
    num_active_clusters_--;
}

void PCSTCoreAlgorithm::merge_clusters(ClusterId cluster1_idx, ClusterId cluster2_idx,
                                       ClusterId u_repr_cluster, ClusterId v_repr_cluster,
                                       EdgeId merge_edge_idx, double event_time, double remainder) {
    const ClusterId new_cluster_idx = num_created_clusters_++;
    const double merge_time = event_time + remainder;

    const bool cluster1_active = is_active(cluster1_idx);
    const bool cluster2_active = is_active(cluster2_idx);
    const bool cluster1_root = up_[cluster1_idx] == ClusterHot::kTopRoot;
    const bool cluster2_root = up_[cluster2_idx] == ClusterHot::kTopRoot;

    // Pause of an inactive (non-root) cluster that resumes growing through this merge.
    ClusterId paused_cluster = kInvalidClusterId;
    double pause = 0.0;

    if (cluster1_active && cluster2_active) {
        stats_.num_active_active_merge_events++;
    } else if (!(cluster1_active ? cluster2_root : cluster1_root)) {
        // Merges into the root cluster are not inactive-merge events: the root cluster is always
        // part of the solution, so GW pruning must never cut it off (original pcst_fast behaviour).
        stats_.num_active_inactive_merge_events++;

        const ClusterId active_original_cluster_idx = cluster1_active ? cluster1_idx : cluster2_idx;
        const ClusterId inactive_original_cluster_idx = cluster1_active ? cluster2_idx : cluster1_idx;

        const NodeId u_node = edges_[merge_edge_idx].endpoint[0];
        const NodeId v_node = edges_[merge_edge_idx].endpoint[1];

        NodeId active_node = (cluster1_active ? u_node : v_node);
        NodeId inactive_node = (cluster1_active ? v_node : u_node);

        if (u_repr_cluster == active_original_cluster_idx && v_repr_cluster == inactive_original_cluster_idx) {
            active_node = u_node;
            inactive_node = v_node;
        } else if (v_repr_cluster == active_original_cluster_idx && u_repr_cluster == inactive_original_cluster_idx) {
            active_node = v_node;
            inactive_node = u_node;
        }

        inactive_merge_events_.push_back({active_original_cluster_idx, inactive_original_cluster_idx, active_node, inactive_node});
        edge_inactive_merge_event_ids_[merge_edge_idx] = static_cast<EventId>(inactive_merge_events_.size() - 1);
        phase1_edge_data_.back().inactive_merge_event = edge_inactive_merge_event_ids_[merge_edge_idx];

        paused_cluster = inactive_original_cluster_idx;
        const double time_diff = merge_time - cluster_cold_[paused_cluster].active_end_time;
        if (time_diff > 0.0) {
            pause = time_diff;
        }
    }
    const bool new_contains_root = cluster1_root || cluster2_root;
    const bool implicit_parking = paused_cluster != kInvalidClusterId && up_[paused_cluster] == ClusterHot::kTopImplicit;

    ClusterHot& cluster1 = clusters_[cluster1_idx];
    if (cluster1_active) {
        cluster_cold_[cluster1_idx].active_end_time = merge_time;
        cluster1.start_or_moat = merge_time - cluster1.start_or_moat;
        num_active_clusters_--;
    }
    ClusterHot& cluster2 = clusters_[cluster2_idx];
    if (cluster2_active) {
        cluster_cold_[cluster2_idx].active_end_time = merge_time;
        cluster2.start_or_moat = merge_time - cluster2.start_or_moat;
        num_active_clusters_--;
    }

    for (ClusterId child : {cluster1_idx, cluster2_idx}) {
        ClusterHot& cluster = clusters_[child];
        cluster_cold_[child].merged_into = new_cluster_idx;
        up_[child] = new_cluster_idx;
        cluster.skip_sum = cluster.start_or_moat;  // the moat (the cluster is inactive now)
        const bool paused = (child == paused_cluster && pause > 0.0);
        cluster.skip_pause = paused ? pause : 0.0;
        cluster.skip_pauses = paused ? 1 : 0;
    }

    const ClusterCold& cold1 = cluster_cold_[cluster1_idx];
    const ClusterCold& cold2 = cluster_cold_[cluster2_idx];
    ClusterCold& new_cold = cluster_cold_[new_cluster_idx];
    new_cold.prize_sum = cold1.prize_sum + cold2.prize_sum;
    new_cold.subcluster_moat_sum = cold1.subcluster_moat_sum + cold2.subcluster_moat_sum + cluster1.start_or_moat + cluster2.start_or_moat;
    new_cold.merged_into = kInvalidClusterId;
    new_cold.parked_head = -1;

    cluster_child_cluster_1_[new_cluster_idx] = cluster1_idx;
    cluster_child_cluster_2_[new_cluster_idx] = cluster2_idx;

    // The parked events of a resuming cluster are delayed by its pause and scheduled again.
    if (implicit_parking) {
        resume_node_parts(paused_cluster, pause, event_time);
    } else if (paused_cluster != kInvalidClusterId) {
        int32_t& head = cluster_cold_[paused_cluster].parked_head;
        for (int32_t i = head; i != -1;) {
            const EventEntry entry = parked_[i].entry;
            i = parked_[i].next;
            if (is_current(entry)) resume(entry, pause, event_time);
        }
        head = -1;
    }

    ClusterHot& new_cluster = clusters_[new_cluster_idx];
    if (!new_contains_root) {
        up_[new_cluster_idx] = ClusterHot::kTopActive;
        new_cluster.start_or_moat = merge_time;
        new_cold.active_end_time = -1.0;
        num_active_clusters_++;

        double potential_deactivation_time = merge_time + new_cold.prize_sum - new_cold.subcluster_moat_sum;
        if (potential_deactivation_time < merge_time - eps_) {
            potential_deactivation_time = merge_time;
        }
        deactivations_.push(EventEntry{potential_deactivation_time, new_cluster_idx, 0});
    } else {
        // The root cluster never grows again: parked events of its parts never fire.
        up_[new_cluster_idx] = ClusterHot::kTopRoot;
        new_cluster.start_or_moat = 0.0;
        new_cold.active_end_time = merge_time;
        root_cluster_ = new_cluster_idx;
    }
}

// Same events as if they had been queued and parked one by one: the part's pending event is
// its initial event (version 1: the node deactivated at time 0, before it could fire), or the
// event scheduled while the node was inactive, at its deactivation time (schedule_inactive()).
void PCSTCoreAlgorithm::resume_node_parts(NodeId node, double pause, double event_time) {
    implicit_nodes_[static_cast<uint32_t>(node) >> 6] &= ~(uint64_t{1} << (node & 63));
    stats_.num_resumed_implicit_nodes++;
    const uint32_t begin = node_parts_start_[node];
    const uint32_t end = node_parts_start_[node + 1];
    const EdgePartId* const parts = node_parts_.data();
    const double inactive_time = cluster_cold_[node].active_end_time;
    constexpr uint32_t kAhead = 8;
    for (uint32_t k = begin; k < end && k < begin + kAhead; ++k) PCST_PREFETCH(&edges_[parts[k] >> 1]);
    for (uint32_t k = begin; k < end; ++k) {
        if (k + kAhead < end) PCST_PREFETCH(&edges_[parts[k + kAhead] >> 1]);
        const EdgePartId part = parts[k];
        EdgeRec& edge = edges_[part >> 1];
        const uint32_t state = edge.state[part & 1];
        if (!(state & EdgeRec::kInHeap)) continue;  // deleted
        const uint32_t version = state / EdgeRec::kVersionUnit;
        double key = inactive_time;
        if (version == 1) {
            // The initial event. If the other endpoint is still inactive since time 0, that event
            // would only find it inactive: as in initialize(), this side covers the whole cost,
            // and the other side is re-examined as soon as it resumes.
            const int other_side = (part & 1) ^ 1;
            if (has_positive_finite_cost(edge) && is_implicit(edge.endpoint[other_side])) {
                key = edge.cost;
                edge.state[other_side] += EdgeRec::kVersionUnit;  // scheduled at its deactivation time
                stats_.num_skipped_initial_events++;
            } else {
                key = initial_event_time(edge, graph_.root);
            }
        }
        resume(EventEntry{key, part, version}, pause, event_time);
    }
}

FORCE_INLINE PCSTCoreAlgorithm::PathSums PCSTCoreAlgorithm::get_sums(EdgePartId edge_part_index) {
    ClusterId curr = edges_[edge_part_index >> 1].endpoint[edge_part_index & 1];
    ClusterHot* const clusters = clusters_.data();
    double total_sum = 0.0;
    double pause_sum = 0.0;
    uint32_t pauses = 0;

    // Path halving along the skip pointers (each visited cluster skips to its grandparent).
    ClusterId* const up = up_.data();
    ClusterId top_state;
    while (true) {
        const ClusterId parent = up[curr];
        if (parent < 0) {
            top_state = parent;
            break;
        }
        const ClusterId grandparent = up[parent];
        ClusterHot& current = clusters[curr];
        const ClusterHot& parent_cluster = clusters[parent];

        if (grandparent >= 0) {
            const double moat = current.skip_sum + parent_cluster.skip_sum;
            const double pause = current.skip_pause + parent_cluster.skip_pause;
            const uint32_t count = current.skip_pauses + parent_cluster.skip_pauses;
            up[curr] = grandparent;
            current.skip_sum = moat;
            current.skip_pause = pause;
            current.skip_pauses = count;

            total_sum += moat;
            pause_sum += pause;
            pauses += count;
            curr = grandparent;
        } else {
            total_sum += current.skip_sum;
            pause_sum += current.skip_pause;
            pauses += current.skip_pauses;
            curr = parent;
            top_state = grandparent;
            break;
        }
    }

    PathSums sums;
    const ClusterHot& top = clusters[curr];
    if (top_state == ClusterHot::kTopActive) {
        sums.finished_moat = total_sum;
        total_sum += current_time_ - top.start_or_moat;
    } else {
        total_sum += top.start_or_moat;
        sums.finished_moat = total_sum;
    }
    sums.total = total_sum;
    sums.pause = pause_sum;
    sums.pauses = pauses;
    sums.top = curr;
    sums.top_state = top_state;
    return sums;
}

// The working arrays (several hundred MB for millions of edges, much of it in huge pages) are not
// needed once the result is built. Keeping them while the caller prunes the result made its own
// allocations slower (fewer free huge pages); initialize() allocates them again for another run.
void PCSTCoreAlgorithm::release_working_memory() {
    auto release = [](auto& array) { std::remove_reference_t<decltype(array)>().swap(array); };
    release(clusters_);
    release(up_);
    release(cluster_cold_);
    release(cluster_child_cluster_1_);
    release(cluster_child_cluster_2_);
    release(edges_);
    release(edge_inactive_merge_event_ids_);
    release(parked_);
    release(node_parts_start_);
    release(node_parts_);
    release(implicit_nodes_);
    release(base_pause_);
    release(node_in_root_cluster_);
    release(cluster_queue_);
    events_.release();
    deactivations_.release();
}

void PCSTCoreAlgorithm::mark_nodes_as_good(ClusterId start_cluster_index) {
    // The merge history is a forest: a breadth-first walk from a top-level cluster visits each
    // of its descendants exactly once, so no visited set is needed.
    const ClusterId num_nodes = static_cast<ClusterId>(graph_.prizes.size());
    cluster_queue_.clear();
    cluster_queue_.push_back(start_cluster_index);

    size_t queue_index = 0;
    while (queue_index < cluster_queue_.size()) {
        const ClusterId current_cluster_idx = cluster_queue_[queue_index++];

        if (current_cluster_idx < num_nodes) {
            node_good_[current_cluster_idx] = 1;  // singleton cluster of a node
        } else {
            cluster_queue_.push_back(cluster_child_cluster_1_[current_cluster_idx]);
            cluster_queue_.push_back(cluster_child_cluster_2_[current_cluster_idx]);
        }
    }
}

CoreAlgorithmResult PCSTCoreAlgorithm::build_core_result() {
    CoreAlgorithmResult result;
    result.statistics = stats_;
    result.phase1_edges = std::move(phase1_result_edges_);
    result.phase1_edge_data = std::move(phase1_edge_data_);
    result.initial_node_filter = std::move(node_good_);
    result.edge_inactive_merge_event_ids = std::move(edge_inactive_merge_event_ids_);
    result.inactive_merge_events = std::move(inactive_merge_events_);
    result.cluster_merged_into.resize(num_created_clusters_);
    for (ClusterId i = 0; i < num_created_clusters_; ++i) {
        result.cluster_merged_into[i] = cluster_cold_[i].merged_into;
    }
    return result;
}

}
