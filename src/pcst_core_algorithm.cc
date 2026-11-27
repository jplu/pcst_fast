#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/pcst_core_internals.h"

#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <limits>
#include <cassert>
#include <format>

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

void PCSTCoreAlgorithm::initialize() {
    current_time_ = 0.0;
    num_active_clusters_ = 0;
    stats_ = Statistics();
    phase1_result_edges_.clear();
    inactive_merge_events_.clear();

    const size_t num_nodes = graph_.prizes.size();
    const size_t num_edges = graph_.edges.size();
    const size_t max_clusters = num_nodes + (num_nodes > 0 ? num_nodes - 1 : 0);
    const NodeId root = graph_.root;

    clusters_.assign(max_clusters, ClusterHot{0.0, 0.0, 0.0, ClusterHot::kTopInactive, -1});
    cluster_cold_.assign(max_clusters, ClusterCold{-1.0, 0.0, 0.0, kInvalidClusterId, 0});
    cluster_child_cluster_1_.resize(max_clusters);
    cluster_child_cluster_2_.resize(max_clusters);

    num_created_clusters_ = static_cast<int32_t>(num_nodes);

    edges_.resize(num_edges);
    edge_parts_.resize(2 * num_edges);
    // Grown on demand by ph_delete_min (a heap root has at most one child per edge part).
    if (pairing_heap_buffer_.size() < 64) pairing_heap_buffer_.resize(64);
    edge_inactive_merge_event_ids_.assign(num_edges, kInvalidEventId);
    inactive_merge_events_.reserve(num_nodes);

    clusters_deactivation_.reserve(max_clusters, max_clusters);
    clusters_next_edge_event_.reserve(max_clusters, max_clusters);

    for (NodeId i = 0; i < static_cast<NodeId>(num_nodes); ++i) {
        const bool active = (i != root);
        clusters_[i].skip_up = active ? ClusterHot::kTopActive : ClusterHot::kTopInactive;
        ClusterCold& cold = cluster_cold_[i];
        cold.active_end_time = active ? -1.0 : 0.0;
        cold.prize_sum = graph_.prizes[i];
        cold.contains_root = !active;

        if (active) {
            num_active_clusters_++;
            clusters_deactivation_.push_back_fast(graph_.prizes[i], i);
        }
    }

    clusters_deactivation_.build_heap();

    constexpr double kInf = std::numeric_limits<double>::infinity();
    for (EdgeId i = 0; i < static_cast<EdgeId>(num_edges); ++i) {
        const NodeId u = graph_.edges[i].first;
        const NodeId v = graph_.edges[i].second;
        const double cost = graph_.costs[i];
        EdgeRec& edge = edges_[i];
        edge.cost = cost;
        edge.endpoint[0] = u;
        edge.endpoint[1] = v;
        edge.next_event_val[0] = kInf;
        edge.next_event_val[1] = kInf;

        EdgePartNode& u_part = edge_parts_[2 * i];
        EdgePartNode& v_part = edge_parts_[2 * i + 1];
        u_part = EdgePartNode{0.0, 0.0, -1, -1, -1, 0, 0};
        v_part = EdgePartNode{0.0, 0.0, -1, -1, -1, 0, 0};

        if (u == v) {
            u_part.deleted = 1;
            v_part.deleted = 1;
            continue;
        }

        const bool u_active = (u != root);
        const bool v_active = (v != root);

        if (u_active && v_active) {
            const double event_val = cost * 0.5;
            edge.next_event_val[0] = event_val;
            edge.next_event_val[1] = event_val;
        } else if (u_active) {
            edge.next_event_val[0] = cost;
            edge.next_event_val[1] = 0.0;
        } else if (v_active) {
            edge.next_event_val[0] = 0.0;
            edge.next_event_val[1] = cost;
        } else {
            edge.next_event_val[0] = 0.0;
            edge.next_event_val[1] = 0.0;
        }

        u_part.in_heap = u_active;
        v_part.in_heap = v_active;

        if (u_active) {
            clusters_[u].edge_parts_root = ph_insert(clusters_[u].edge_parts_root, 2 * i, edge.next_event_val[0]);
        }
        if (v_active) {
            clusters_[v].edge_parts_root = ph_insert(clusters_[v].edge_parts_root, 2 * i + 1, edge.next_event_val[1]);
        }
    }

    for (ClusterId i = 0; i < static_cast<ClusterId>(num_nodes); ++i) {
        const int32_t heap_root = clusters_[i].edge_parts_root;
        if (is_active(i) && heap_root != -1) {
            clusters_next_edge_event_.push_back_fast(edge_parts_[heap_root].value, i);
        }
    }

    clusters_next_edge_event_.build_heap();
}

CoreAlgorithmResult PCSTCoreAlgorithm::run() {
    initialize();

    constexpr double kInf = std::numeric_limits<double>::infinity();

    while (num_active_clusters_ > target_num_active_clusters_) {
        double edge_event_time = kInf;
        EdgePartId edge_part_idx = kInvalidEdgePartId;
        ClusterId edge_cluster_idx = kInvalidClusterId;

        if (!clusters_next_edge_event_.is_empty()) {
            edge_cluster_idx = clusters_next_edge_event_.min_index();
            edge_part_idx = clusters_[edge_cluster_idx].edge_parts_root;
            if (edge_part_idx != -1) {
                edge_event_time = edge_parts_[edge_part_idx].value;
            }
        }

        double cluster_event_time = kInf;
        ClusterId cluster_idx = kInvalidClusterId;
        if (!clusters_deactivation_.is_empty()) {
            cluster_event_time = clusters_deactivation_.min_value();
            cluster_idx = clusters_deactivation_.min_index();
        }

        if (edge_event_time == kInf && cluster_event_time == kInf) {
            break;
        }

        // Strict comparison (as in the original pcst_fast): on ties the cluster deactivation is
        // processed first. A tolerance here would favour merges and could move time backwards.
        if (edge_event_time < cluster_event_time) {
            stats_.total_num_edge_events++;
            current_time_ = edge_event_time;

            // Start fetching what handle_edge_event needs (edge record, endpoint clusters) so
            // that these independent cache misses overlap with the pointer chasing of
            // ph_delete_min instead of adding to it.
            {
                const EdgeRec& edge = edges_[edge_part_idx >> 1];
                PCST_PREFETCH(&clusters_[edge.endpoint[0]]);
                PCST_PREFETCH(&clusters_[edge.endpoint[1]]);
                // The other part (same cache line as the popped one) may be cut out of its
                // heap by ph_decrease_key, which writes to its heap neighbours.
                const EdgePartNode& other = edge_parts_[edge_part_idx ^ 1];
                if (other.in_heap) {
                    if (other.left_up != -1) PCST_PREFETCH_W(&edge_parts_[other.left_up]);
                    if (other.sibling != -1) PCST_PREFETCH_W(&edge_parts_[other.sibling]);
                }
            }

            // Predict the next event: the second smallest cluster of the queue.
            shadow_retarget(clusters_next_edge_event_.second_min_index());

            // Remove the event from the cluster's heap (the popped part is the old root).
            clusters_[edge_cluster_idx].edge_parts_root = ph_delete_min(edge_part_idx);
            edge_parts_[edge_part_idx].in_heap = 0;
            update_cluster_edge_pq(edge_cluster_idx);

            // Better prediction now that this cluster's next event is known.
            shadow_retarget(clusters_next_edge_event_.is_empty() ? kInvalidClusterId
                                                                  : clusters_next_edge_event_.min_index());

            handle_edge_event(current_time_, edge_part_idx);
        } else {
            stats_.num_cluster_events++;
            current_time_ = cluster_event_time;
            clusters_deactivation_.delete_min();
            handle_cluster_event(current_time_, cluster_idx);
        }
    }

    node_good_.assign(graph_.prizes.size(), 0);
    if (graph_.root != kInvalidNodeId) {
        ClusterId final_root_cluster = kInvalidClusterId;
        for (ClusterId i = 0; i < num_created_clusters_; ++i) {
            if (cluster_cold_[i].contains_root && cluster_cold_[i].merged_into == kInvalidClusterId) {
                final_root_cluster = i;
                break;
            }
        }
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

    return build_core_result();
}

void PCSTCoreAlgorithm::handle_edge_event(double event_time, EdgePartId edge_part_index) {
    EdgePartNode& current_part = edge_parts_[edge_part_index];
    if (current_part.deleted) {
        stats_.num_deleted_edge_events++;
        return;
    }

    const EdgePartId other_edge_part_index = get_other_edge_part_index(edge_part_index);
    EdgePartNode& other_part = edge_parts_[other_edge_part_index];
    const EdgeId edge_index = edge_part_index / 2;
    EdgeRec& edge = edges_[edge_index];
    const double current_edge_cost = edge.cost;
    double& current_next_event_val = edge.next_event_val[edge_part_index & 1];
    double& other_next_event_val = edge.next_event_val[other_edge_part_index & 1];

    double sum_current, finished_moat_current;
    const ClusterId cluster_idx_current = get_sum_on_edge_part(edge_part_index, &sum_current, &finished_moat_current);

    shadow_step();

    double sum_other, finished_moat_other;
    const ClusterId cluster_idx_other = get_sum_on_edge_part(other_edge_part_index, &sum_other, &finished_moat_other);

    // The other cluster's heap root is linked with (decrease_key or meld) below, after the
    // work on the current cluster: start fetching it now.
    if (const int32_t other_root = clusters_[cluster_idx_other].edge_parts_root; other_root != -1) {
        PCST_PREFETCH_W(&edge_parts_[other_root]);
    }

    shadow_step();

    if (cluster_idx_current == cluster_idx_other) {
        stats_.num_merged_edge_events++;
        current_part.deleted = 1;
        other_part.deleted = 1;
        return;
    }

    if (other_part.deleted) {
        stats_.num_deleted_edge_events++;
        current_part.deleted = 1;
        return;
    }

    const double remainder = current_edge_cost - sum_current - sum_other;

    // Relative tolerance only, so that the result does not depend on the scale of the input.
    if (remainder < eps_ * current_edge_cost || remainder == 0.0) {
        stats_.total_num_merge_events++;
        phase1_result_edges_.push_back(edge_index);

        other_part.deleted = 1;
        merge_clusters(cluster_idx_current, cluster_idx_other, edge_index, event_time, std::max(0.0, remainder));
        return;
    }

    const bool current_cluster_active = is_active(cluster_idx_current);
    const bool other_cluster_active = is_active(cluster_idx_other);
    stats_.total_num_edge_growth_events++;

    if (current_cluster_active && other_cluster_active) {
        stats_.num_active_active_edge_growth_events++;

        const double time_to_meet = event_time + remainder * 0.5;
        const double val_at_meet_current = sum_current + remainder * 0.5;
        const double val_at_meet_other = sum_other + remainder * 0.5;

        current_next_event_val = val_at_meet_current;
        clusters_[cluster_idx_current].edge_parts_root = ph_insert(
            clusters_[cluster_idx_current].edge_parts_root, edge_part_index, time_to_meet);
        current_part.in_heap = 1;
        update_cluster_edge_pq(cluster_idx_current);

        if (other_part.in_heap) {
            const double old_event_time_other = clusters_[cluster_idx_other].active_start_time + other_next_event_val - finished_moat_other;
            clusters_[cluster_idx_other].edge_parts_root = ph_decrease_key(
                clusters_[cluster_idx_other].edge_parts_root, other_edge_part_index, old_event_time_other, time_to_meet);
            other_next_event_val = val_at_meet_other;
            update_cluster_edge_pq(cluster_idx_other);
        } else {
            other_next_event_val = val_at_meet_other;
        }
    } else {
        stats_.num_active_inactive_edge_growth_events++;

        EdgePartNode& active_part = current_cluster_active ? current_part : other_part;
        EdgePartNode& inactive_part = current_cluster_active ? other_part : current_part;
        double& active_next_event_val = current_cluster_active ? current_next_event_val : other_next_event_val;
        double& inactive_next_event_val = current_cluster_active ? other_next_event_val : current_next_event_val;
        const EdgePartId active_part_idx = current_cluster_active ? edge_part_index : other_edge_part_index;
        const EdgePartId inactive_part_idx = current_cluster_active ? other_edge_part_index : edge_part_index;
        const ClusterId active_cluster_idx = current_cluster_active ? cluster_idx_current : cluster_idx_other;
        const ClusterId inactive_cluster_idx = current_cluster_active ? cluster_idx_other : cluster_idx_current;

        const double finished_moat_inactive = current_cluster_active ? finished_moat_other : finished_moat_current;
        const double time_to_meet = event_time + remainder;
        const double val_at_meet_active = current_edge_cost - finished_moat_inactive;

        active_next_event_val = val_at_meet_active;
        clusters_[active_cluster_idx].edge_parts_root = ph_insert(
            clusters_[active_cluster_idx].edge_parts_root, active_part_idx, time_to_meet);
        active_part.in_heap = 1;
        update_cluster_edge_pq(active_cluster_idx);

        if (inactive_part.in_heap) {
            const double inactive_deactivation_time = cluster_cold_[inactive_cluster_idx].active_end_time;
            const double old_event_time_inactive = inactive_deactivation_time + inactive_next_event_val - finished_moat_inactive;
            clusters_[inactive_cluster_idx].edge_parts_root = ph_decrease_key(
                clusters_[inactive_cluster_idx].edge_parts_root, inactive_part_idx, old_event_time_inactive, inactive_deactivation_time);
        }
        inactive_next_event_val = finished_moat_inactive;
    }
}

void PCSTCoreAlgorithm::handle_cluster_event(double event_time, ClusterId cluster_index) {
    ClusterHot& cluster = clusters_[cluster_index];
    cluster.skip_up = ClusterHot::kTopInactive;
    cluster_cold_[cluster_index].active_end_time = event_time;
    cluster.moat = event_time - cluster.active_start_time;
    num_active_clusters_--;

    clusters_next_edge_event_.delete_element(cluster_index);
}

void PCSTCoreAlgorithm::merge_clusters(ClusterId cluster1_idx, ClusterId cluster2_idx, EdgeId merge_edge_idx, double event_time, double remainder) {
    const ClusterId new_cluster_idx = num_created_clusters_++;

    const bool cluster1_active = is_active(cluster1_idx);
    const bool cluster2_active = is_active(cluster2_idx);

    if (cluster1_active && cluster2_active) {
        stats_.num_active_active_merge_events++;
    } else if (!cluster_cold_[cluster1_active ? cluster2_idx : cluster1_idx].contains_root) {
        // Merges into the root cluster are not inactive-merge events: the root cluster is always
        // part of the solution, so GW pruning must never cut it off (original pcst_fast behaviour).
        stats_.num_active_inactive_merge_events++;

        const ClusterId active_original_cluster_idx = cluster1_active ? cluster1_idx : cluster2_idx;
        const ClusterId inactive_original_cluster_idx = cluster1_active ? cluster2_idx : cluster1_idx;
        const int32_t inactive_edge_parts_root = clusters_[inactive_original_cluster_idx].edge_parts_root;

        const NodeId u_node = edges_[merge_edge_idx].endpoint[0];
        const NodeId v_node = edges_[merge_edge_idx].endpoint[1];
        double temp_sum, temp_moat;
        // These lookups also compress the skip paths: keep them (floating-point sums depend on it).
        const ClusterId u_repr_cluster = get_sum_on_edge_part(2 * merge_edge_idx, &temp_sum, &temp_moat);
        const ClusterId v_repr_cluster = get_sum_on_edge_part(2 * merge_edge_idx + 1, &temp_sum, &temp_moat);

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

        if (inactive_edge_parts_root != -1) {
            const double inactive_deact = cluster_cold_[inactive_original_cluster_idx].active_end_time;
            const double time_diff = (event_time + remainder) - inactive_deact;
            if (time_diff > 0.0) {
                ph_add_to_heap(inactive_edge_parts_root, time_diff);
            }
        }
    }

    const double merge_time = event_time + remainder;

    ClusterHot& cluster1 = clusters_[cluster1_idx];
    ClusterCold& cold1 = cluster_cold_[cluster1_idx];
    if (cluster1_active) {
        cold1.active_end_time = merge_time;
        cluster1.moat = merge_time - cluster1.active_start_time;
        clusters_deactivation_.delete_element(cluster1_idx);
        clusters_next_edge_event_.delete_element(cluster1_idx);
        num_active_clusters_--;
    }
    cold1.merged_into = new_cluster_idx;
    cluster1.skip_up = new_cluster_idx;
    cluster1.skip_sum = cluster1.moat;

    ClusterHot& cluster2 = clusters_[cluster2_idx];
    ClusterCold& cold2 = cluster_cold_[cluster2_idx];
    if (cluster2_active) {
        cold2.active_end_time = merge_time;
        cluster2.moat = merge_time - cluster2.active_start_time;
        clusters_deactivation_.delete_element(cluster2_idx);
        clusters_next_edge_event_.delete_element(cluster2_idx);
        num_active_clusters_--;
    }
    cold2.merged_into = new_cluster_idx;
    cluster2.skip_up = new_cluster_idx;
    cluster2.skip_sum = cluster2.moat;

    ClusterCold& new_cold = cluster_cold_[new_cluster_idx];
    new_cold.prize_sum = cold1.prize_sum + cold2.prize_sum;
    new_cold.subcluster_moat_sum = cold1.subcluster_moat_sum + cold2.subcluster_moat_sum + cluster1.moat + cluster2.moat;
    new_cold.contains_root = cold1.contains_root || cold2.contains_root;

    cluster_child_cluster_1_[new_cluster_idx] = cluster1_idx;
    cluster_child_cluster_2_[new_cluster_idx] = cluster2_idx;

    ClusterHot& new_cluster = clusters_[new_cluster_idx];
    new_cluster.edge_parts_root = ph_link(cluster1.edge_parts_root, cluster2.edge_parts_root);

    if (!new_cold.contains_root) {
        new_cluster.skip_up = ClusterHot::kTopActive;
        new_cluster.active_start_time = merge_time;
        num_active_clusters_++;

        double potential_deactivation_time = new_cluster.active_start_time + new_cold.prize_sum - new_cold.subcluster_moat_sum;
        if (potential_deactivation_time < new_cluster.active_start_time - eps_) {
            potential_deactivation_time = new_cluster.active_start_time;
        }

        clusters_deactivation_.insert(potential_deactivation_time, new_cluster_idx);
        update_cluster_edge_pq(new_cluster_idx);
    } else {
        new_cluster.skip_up = ClusterHot::kTopInactive;
        new_cold.active_end_time = merge_time;
    }
}

FORCE_INLINE ClusterId PCSTCoreAlgorithm::get_sum_on_edge_part(EdgePartId edge_part_index,
                                                               double* total_sum,
                                                               double* finished_moat_sum) {
    ClusterId curr = edges_[edge_part_index >> 1].endpoint[edge_part_index & 1];
    ClusterHot* const clusters = clusters_.data();
    double total_sum_val = 0.0;

    // Path halving along the skip pointers (each visited cluster skips to its grandparent).
    while (true) {
        ClusterHot& current = clusters[curr];
        const ClusterId parent = current.skip_up;
        if (parent < 0) {
            break;
        }

        const double parent_moat = current.skip_sum;
        const ClusterHot& parent_cluster = clusters[parent];
        const ClusterId grandparent = parent_cluster.skip_up;

        if (grandparent >= 0) {
            const double grandparent_moat = parent_cluster.skip_sum;
            current.skip_up = grandparent;
            current.skip_sum = parent_moat + grandparent_moat;

            total_sum_val += parent_moat + grandparent_moat;
            curr = grandparent;
        } else {
            total_sum_val += parent_moat;
            curr = parent;
            break;
        }
    }

    const ClusterHot& top = clusters[curr];
    if (top.skip_up == ClusterHot::kTopActive) {
        *finished_moat_sum = total_sum_val;
        total_sum_val += current_time_ - top.active_start_time;
    } else {
        total_sum_val += top.moat;
        *finished_moat_sum = total_sum_val;
    }

    *total_sum = total_sum_val;
    return curr;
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
    result.initial_node_filter = std::move(node_good_);
    result.edge_inactive_merge_event_ids = std::move(edge_inactive_merge_event_ids_);
    result.inactive_merge_events = std::move(inactive_merge_events_);
    result.cluster_merged_into.resize(num_created_clusters_);
    for (ClusterId i = 0; i < num_created_clusters_; ++i) {
        result.cluster_merged_into[i] = cluster_cold_[i].merged_into;
    }
    return result;
}

FORCE_INLINE int32_t PCSTCoreAlgorithm::ph_link(int32_t node1, int32_t node2) {
    if (node1 == -1) return node2;
    if (node2 == -1) return node1;

    EdgePartNode* const nodes = edge_parts_.data();
    EdgePartNode* s_node = &nodes[node1];
    EdgePartNode* l_node = &nodes[node2];
    int32_t smaller_node = node1;
    int32_t larger_node = node2;

    // On ties the first argument becomes the parent.
    if (l_node->value < s_node->value) {
        std::swap(smaller_node, larger_node);
        std::swap(s_node, l_node);
    }

    const int32_t old_first_child = s_node->child;
    l_node->sibling = old_first_child;
    if (old_first_child != -1) nodes[old_first_child].left_up = larger_node;
    l_node->left_up = smaller_node;
    s_node->child = larger_node;

    l_node->value -= s_node->child_offset;
    l_node->child_offset -= s_node->child_offset;

    return smaller_node;
}

FORCE_INLINE int32_t PCSTCoreAlgorithm::ph_insert(int32_t root, int32_t node, double value) {
    EdgePartNode& n = edge_parts_[node];
    n.value = value;
    n.child_offset = 0.0;
    n.sibling = -1;
    n.child = -1;
    n.left_up = -1;
    return ph_link(root, node);
}

FORCE_INLINE void PCSTCoreAlgorithm::ph_add_to_heap(int32_t root, double value) {
    if (root != -1 && value > 0.0) {
        edge_parts_[root].value += value;
        edge_parts_[root].child_offset += value;
    }
}

FORCE_INLINE int32_t PCSTCoreAlgorithm::ph_decrease_key(int32_t root, int32_t node, double from_value, double to_value) {
    EdgePartNode* const nodes = edge_parts_.data();
    EdgePartNode& n = nodes[node];
    n.child_offset += (from_value - n.value);
    n.value = to_value;

    if (node == root) return root;

    if (n.left_up != -1) {
        const int32_t p_or_l = n.left_up;
        EdgePartNode& p = nodes[p_or_l];
        if (p.child == node) p.child = n.sibling;
        else p.sibling = n.sibling;

        if (n.sibling != -1) nodes[n.sibling].left_up = p_or_l;

        n.left_up = -1;
        n.sibling = -1;

        return ph_link(root, node);
    }
    return root;
}

// Removes the root and returns the new root. Standard two-pass pairing (left-to-right pairs,
// then right-to-left accumulation), with the first pass fused into the traversal of the
// children list.
FORCE_INLINE int32_t PCSTCoreAlgorithm::ph_delete_min(int32_t root) {
    EdgePartNode* const nodes = edge_parts_.data();
    const EdgePartNode& old_root = nodes[root];
    const double root_offset = old_root.child_offset;
    int32_t current_child = old_root.child;

    if (current_child == -1) return -1;

    auto detach = [nodes, root_offset](int32_t idx) {
        EdgePartNode& c = nodes[idx];
        c.value += root_offset;
        c.child_offset += root_offset;
        c.left_up = -1;
        c.sibling = -1;
    };

    int32_t* buffer = pairing_heap_buffer_.data();
    int num_pairs = 0;
    while (current_child != -1) {
        const int32_t first = current_child;
        const int32_t second = nodes[first].sibling;
        // ph_link writes to the first child of the winner: fetch it off the critical path.
        if (nodes[first].child != -1) PCST_PREFETCH_W(&nodes[nodes[first].child]);
        detach(first);
        if (second == -1) {
            if (static_cast<size_t>(num_pairs) == pairing_heap_buffer_.size()) [[unlikely]] {
                pairing_heap_buffer_.resize(2 * pairing_heap_buffer_.size());
                buffer = pairing_heap_buffer_.data();
            }
            buffer[num_pairs++] = first;
            break;
        }
        current_child = nodes[second].sibling;
        if (nodes[second].child != -1) PCST_PREFETCH_W(&nodes[nodes[second].child]);
        detach(second);
        if (static_cast<size_t>(num_pairs) == pairing_heap_buffer_.size()) [[unlikely]] {
            pairing_heap_buffer_.resize(2 * pairing_heap_buffer_.size());
            buffer = pairing_heap_buffer_.data();
        }
        buffer[num_pairs++] = ph_link(first, second);
        shadow_step();
    }

    int32_t new_root = buffer[num_pairs - 1];
    for (int i = num_pairs - 2; i >= 0; --i) {
        new_root = ph_link(new_root, buffer[i]);
    }
    return new_root;
}

FORCE_INLINE void PCSTCoreAlgorithm::shadow_retarget(ClusterId cluster_idx) {
    if (cluster_idx == shadow_.cluster) return;
    shadow_.cluster = cluster_idx;
    if (cluster_idx == kInvalidClusterId) {
        shadow_.state = ShadowPrefetch::kIdle;
        return;
    }
    PCST_PREFETCH(&clusters_[cluster_idx]);
    shadow_.state = ShadowPrefetch::kCluster;
}

FORCE_INLINE void PCSTCoreAlgorithm::shadow_step() {
    // Every index read here is either -1 or a valid node/cluster/edge index, whatever the state
    // of the heaps (they may have changed since the walk started: the prefetches are then
    // useless but harmless).
    switch (shadow_.state) {
    case ShadowPrefetch::kIdle:
        return;
    case ShadowPrefetch::kCluster:
        // Heap root of the predicted cluster: its node and its edge record.
        shadow_.node = clusters_[shadow_.cluster].edge_parts_root;
        if (shadow_.node == -1) {
            shadow_.state = ShadowPrefetch::kIdle;
            return;
        }
        PCST_PREFETCH(&edge_parts_[shadow_.node]);
        PCST_PREFETCH(&edges_[shadow_.node >> 1]);
        shadow_.state = ShadowPrefetch::kRoot;
        return;
    case ShadowPrefetch::kRoot: {
        // First child (start of the children list) and the clusters of the edge endpoints.
        shadow_.next = edge_parts_[shadow_.node].child;
        if (shadow_.next != -1) PCST_PREFETCH(&edge_parts_[shadow_.next]);
        shadow_.state = ShadowPrefetch::kEdge;
        return;
    }
    case ShadowPrefetch::kEdge: {
        const EdgeRec& edge = edges_[shadow_.node >> 1];
        PCST_PREFETCH(&clusters_[edge.endpoint[0]]);
        PCST_PREFETCH(&clusters_[edge.endpoint[1]]);
        shadow_.node = shadow_.next;
        shadow_.state = ShadowPrefetch::kChildren;
        break;
    }
    case ShadowPrefetch::kChildren:
        shadow_.node = edge_parts_[shadow_.node].sibling;
        break;
    }
    if (shadow_.node == -1) {
        shadow_.state = ShadowPrefetch::kIdle;
        return;
    }
    PCST_PREFETCH(&edge_parts_[shadow_.node]);
}

FORCE_INLINE void PCSTCoreAlgorithm::update_cluster_edge_pq(ClusterId cluster_idx) {
    const int32_t heap_root = clusters_[cluster_idx].edge_parts_root;
    if (heap_root != -1) {
        clusters_next_edge_event_.insert_or_update(edge_parts_[heap_root].value, cluster_idx);
    } else {
        clusters_next_edge_event_.delete_element(cluster_idx);
    }
}

}
