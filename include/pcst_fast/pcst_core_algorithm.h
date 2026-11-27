#pragma once

#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pcst_core_internals.h"
#include "pcst_fast/datastructures/priority_queue.h"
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
    using PriorityQueueType = PriorityQueue<double, ClusterId>;

    void initialize();
    void handle_edge_event(double edge_event_time, EdgePartId edge_part_index);
    void handle_cluster_event(double cluster_event_time, ClusterId cluster_index);
    void merge_clusters(ClusterId cluster1_idx, ClusterId cluster2_idx, EdgeId merge_edge_idx, double event_time, double remainder);
    void mark_nodes_as_good(ClusterId start_cluster_index);
    [[nodiscard]] CoreAlgorithmResult build_core_result();

    FORCE_INLINE ClusterId get_sum_on_edge_part(EdgePartId edge_part_index,
                                                double* total_sum,
                                                double* finished_moat_sum);

    FORCE_INLINE bool is_active(ClusterId cluster_idx) const noexcept {
        return clusters_[cluster_idx].skip_up == ClusterHot::kTopActive;
    }

    FORCE_INLINE int32_t ph_link(int32_t node1, int32_t node2);
    FORCE_INLINE int32_t ph_insert(int32_t root, int32_t node, double value);
    FORCE_INLINE void ph_add_to_heap(int32_t root, double value);
    FORCE_INLINE int32_t ph_decrease_key(int32_t root, int32_t node, double from_value, double to_value);
    FORCE_INLINE int32_t ph_delete_min(int32_t root);
    FORCE_INLINE void update_cluster_edge_pq(ClusterId cluster_idx);

    // Speculative prefetching of the next edge event. The event loop is bound by the latency
    // of dependent memory accesses (mostly the children list walked by ph_delete_min). The
    // prefetcher walks, one step at a time and interleaved with the current event, the chain
    // cluster -> heap root -> children list of the cluster predicted to hold the next event,
    // so that two independent miss chains are in flight instead of one. It only reads and
    // prefetches: it has no effect on the algorithm.
    FORCE_INLINE void shadow_retarget(ClusterId cluster_idx);
    FORCE_INLINE void shadow_step();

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

    // Hot per-cluster state (one 32-byte record per cluster).
    LargeVector<ClusterHot> clusters_;
    // Cold per-cluster state (one 32-byte record per cluster).
    LargeVector<ClusterCold> cluster_cold_;
    // Merge tree (written sequentially, read by the final extraction).
    LargeVector<ClusterId> cluster_child_cluster_1_;
    LargeVector<ClusterId> cluster_child_cluster_2_;

    LargeVector<EdgeRec> edges_;
    LargeVector<EdgePartNode> edge_parts_;
    std::vector<EventId> edge_inactive_merge_event_ids_;
    std::vector<InactiveMergeEvent> inactive_merge_events_;

    std::vector<int32_t> pairing_heap_buffer_;

    struct ShadowPrefetch {
        enum State : uint8_t { kIdle, kCluster, kRoot, kEdge, kChildren };
        ClusterId cluster = kInvalidClusterId;
        int32_t node = -1;
        int32_t next = -1;   // first child of the root (kEdge state)
        State state = kIdle;
    };
    ShadowPrefetch shadow_;

    PriorityQueueType clusters_deactivation_;
    PriorityQueueType clusters_next_edge_event_;

    Statistics stats_;

    std::vector<uint8_t> node_good_;
    std::vector<EdgeId> phase1_result_edges_;

    std::vector<ClusterId> cluster_queue_;
};

}
