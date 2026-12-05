#pragma once

#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_core_internals.h"
#include "pcst_fast/datastructures/radix_queue.h"
#include "pcst_fast/datastructures/huge_page_allocator.h"

#include <vector>
#include <limits>
#include <optional>
#include <cstdint>

namespace cluster_approx {

class PCSTCoreAlgorithm {
  public:
    PCSTCoreAlgorithm(const GraphData& graph,
                      int target_num_active_clusters,
                      Logger* logger);

    // The algorithm keeps a reference to `graph`: binding it to a temporary would dangle.
    PCSTCoreAlgorithm(const GraphData&& graph,
                      int target_num_active_clusters,
                      Logger* logger) = delete;

    ~PCSTCoreAlgorithm();

    PCSTCoreAlgorithm(const PCSTCoreAlgorithm&) = delete;
    PCSTCoreAlgorithm& operator=(const PCSTCoreAlgorithm&) = delete;

    PCSTCoreAlgorithm(PCSTCoreAlgorithm&&) noexcept = default;
    // Not assignable: the reference member `graph_` cannot be rebound.
    PCSTCoreAlgorithm& operator=(PCSTCoreAlgorithm&&) = delete;

    [[nodiscard]] CoreAlgorithmResult run();

  private:
    // Sums along the merge tree from the endpoint node of an edge part to its top-level cluster.
    struct PathSums {
        double total;          // moat sum (including the growth of an active top cluster)
        double finished_moat;  // moat sum of the finished moats
        double pause;          // pause sum
        uint32_t pauses;       // number of pauses
        ClusterId top;
        ClusterId top_state;   // state of the top cluster (ClusterHot::kTop*)
    };

    void initialize();
    void build_node_parts(int low_bits, std::vector<uint32_t>& bucket_start, size_t num_parts);
    void handle_edge_event(double event_time, EdgePartId edge_part_index, const PathSums& current);
    void handle_cluster_event(double cluster_event_time, ClusterId cluster_index);
    // u/v_repr_cluster: top-level clusters of the merge edge's endpoints (known by the caller).
    void merge_clusters(ClusterId cluster1_idx, ClusterId cluster2_idx,
                        ClusterId u_repr_cluster, ClusterId v_repr_cluster,
                        EdgeId merge_edge_idx, double event_time, double remainder);
    void mark_nodes_as_good(ClusterId start_cluster_index);
    [[nodiscard]] CoreAlgorithmResult build_core_result();
    void release_working_memory();

    FORCE_INLINE PathSums get_sums(EdgePartId edge_part_index);
    FORCE_INLINE void prefetch_upcoming();

    FORCE_INLINE bool is_active(ClusterId cluster_idx) const noexcept {
        return up_[cluster_idx] == ClusterHot::kTopActive;
    }

    FORCE_INLINE uint32_t& part_state(EdgePartId part) noexcept {
        return edges_[part >> 1].state[part & 1];
    }

    // The node still has implicit parking (see node_parts_).
    [[nodiscard]] FORCE_INLINE bool is_implicit(NodeId node) const noexcept {
        return ((implicit_nodes_[static_cast<uint32_t>(node) >> 6] >> (node & 63)) & 1) != 0;
    }

    // Gives `part` a new pending event (invalidates any previous one), with `sums` its current
    // path sums; returns its version.
    FORCE_INLINE uint32_t new_version(EdgePartId part, const PathSums& sums);
    // New pending event at `time` for a part of an active cluster (queued).
    FORCE_INLINE void schedule(EdgePartId part, double time, const PathSums& sums);
    // New pending event for a part of an inactive cluster: frozen at the cluster's deactivation
    // time, parked on the cluster until it resumes.
    FORCE_INLINE void schedule_inactive(EdgePartId part, const PathSums& sums);
    // Queues one entry for both parts of `edge` at `time` (see EventEntry: twin entries).
    FORCE_INLINE void schedule_both(EdgeId edge, double time, const PathSums& sums0, const PathSums& sums1);
    // The twin carried by a popped entry of `part` (first part of its edge) is not consumed by
    // processing that entry: pushes the twin's own entry, at `key`.
    FORCE_INLINE void release_twin(EdgePartId part, double key);
    FORCE_INLINE void park(ClusterId cluster_idx, EventEntry entry);
    FORCE_INLINE bool is_current(const EventEntry& entry) noexcept;
    // Pushes back a pending event of a cluster that resumes growing after a pause.
    FORCE_INLINE void resume(EventEntry entry, double pause, double event_time);
    // Resumes the pending events of a node deactivated at initialisation (see node_parts_).
    void resume_node_parts(NodeId node, double pause, double event_time);

    [[nodiscard]] static FORCE_INLINE constexpr EdgePartId get_other_edge_part_index(EdgePartId edge_part_index) noexcept {
        return edge_part_index ^ 1;
    }

    const GraphData& graph_;
    int target_num_active_clusters_;
    Logger* logger_;

    double current_time_ = 0.0;
    double eps_ = 1e-6;
    int num_active_clusters_ = 0;
    int32_t num_created_clusters_ = 0;
    ClusterId root_cluster_ = kInvalidClusterId;  // current top-level cluster containing the root

    LargeVector<ClusterHot> clusters_;
    // Skip pointer of each cluster (>= 0 once merged), or the state of a top-level cluster
    // (ClusterHot::kTop*). Kept apart from ClusterHot: the dependent pointer chase of get_sums
    // runs over this compact array (16 clusters per cache line), and the sums it needs can then
    // be loaded in parallel.
    LargeVector<ClusterId> up_;
    LargeVector<ClusterCold> cluster_cold_;
    // Merge tree (written sequentially, read by the final extraction).
    LargeVector<ClusterId> cluster_child_cluster_1_;
    LargeVector<ClusterId> cluster_child_cluster_2_;

    LargeVector<EdgeRec> edges_;
    std::vector<EventId> edge_inactive_merge_event_ids_;
    std::vector<InactiveMergeEvent> inactive_merge_events_;

    MonotoneRadixQueue<EventEntry> events_;
    // Storage of the parked lists. Reserved for 2 entries per edge (address space only: pages are
    // touched when used), so that it does not get copied as it grows.
    LargeVector<ParkedEntry> parked_;
    // Edge parts of the nodes deactivated at initialisation (zero prize), grouped by node: the
    // parts of node x are node_parts_[node_parts_start_[x] .. node_parts_start_[x + 1]). Such a
    // node's pending events are implicit (ClusterHot::kTopImplicit): never queued while it is
    // inactive, and found here when it resumes.
    std::vector<uint32_t> node_parts_start_;
    LargeVector<EdgePartId> node_parts_;
    // One bit per node: the node has implicit parking (still inactive since initialisation).
    // The same information as up_[x] == kTopImplicit, compact enough to stay in cache.
    std::vector<uint64_t> implicit_nodes_;
    // Per part: pause sum on its path when its pending event was created. Only meaningful when the
    // part's pause count (EdgeRec::base_pauses) is not zero: a zero count means a zero sum, so the
    // array is neither initialised nor written for parts without pauses.
    LargeVector<double> base_pause_;
    // Nodes known to belong to the root cluster (filled lazily). The root cluster never grows
    // again, so events of edge parts at these nodes can be dropped without a path lookup.
    std::vector<uint8_t> node_in_root_cluster_;

    // Deactivation times of active clusters (entries of merged clusters are stale).
    // Simultaneous deactivations happen in cluster index order, which decides which clusters
    // survive in unrooted runs.
    MonotoneRadixQueue<EventEntry> deactivations_;

    Statistics stats_;

    std::vector<uint8_t> node_good_;
    std::vector<EdgeId> phase1_result_edges_;
    std::vector<Phase1EdgeData> phase1_edge_data_;

    std::vector<ClusterId> cluster_queue_;
};

}
