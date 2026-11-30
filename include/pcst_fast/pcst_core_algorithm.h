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
        ClusterId top_state;   // state of the top cluster (kTopActive / kTopInactive / kTopRoot)
    };

    void initialize();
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

    // Gives `part` a new pending event at `time` (invalidates any previous one). The event goes
    // to the queue if the part's cluster is active, otherwise it is parked on the cluster.
    FORCE_INLINE void schedule(EdgePartId part, double time, const PathSums& sums);
    FORCE_INLINE void park(ClusterId cluster_idx, EventEntry entry);
    FORCE_INLINE bool is_current(const EventEntry& entry) noexcept;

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
    // Per part: pause sum on its path when its pending event was created. Only meaningful when the
    // part's pause count (EdgeRec::base_pauses) is not zero: a zero count means a zero sum, so the
    // array is neither initialised nor written for parts without pauses.
    LargeVector<double> base_pause_;
    // Nodes known to belong to the root cluster (filled lazily). The root cluster never grows
    // again, so events of edge parts at these nodes can be dropped without a path lookup.
    std::vector<uint8_t> node_in_root_cluster_;

    // Deactivation times of active clusters (entries of merged clusters are stale).
    // FIFO on equal times: simultaneous deactivations happen in creation order (cluster index
    // order for the initial clusters), which decides which cluster survives in unrooted runs.
    MonotoneRadixQueue<EventEntry, true> deactivations_;

    Statistics stats_;

    std::vector<uint8_t> node_good_;
    std::vector<EdgeId> phase1_result_edges_;
    std::vector<Phase1EdgeData> phase1_edge_data_;

    std::vector<ClusterId> cluster_queue_;
};

}
