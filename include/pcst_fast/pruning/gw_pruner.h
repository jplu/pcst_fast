#pragma once

#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pruning/pruning_utils.h"
#include "pcst_fast/datastructures/huge_page_allocator.h"
#include <vector>
#include <utility>
#include <cstdint>

namespace cluster_approx {
namespace pruning {

class GWPruner final : public IPruner {
  public:
    [[nodiscard]] PruningResult prune(const PruningInput& input) override;

  private:
    const std::vector<ClusterId>* merged_into_ = nullptr;
    size_t num_clusters_ = 0;
    // One bit per cluster: a few hundred KB even for millions of clusters, so it stays in cache
    // (unlike one byte per cluster) and costs almost nothing to clear.
    std::vector<uint64_t> cluster_necessary_;
    std::vector<uint8_t> node_deleted_;

    // Neighbour lists of the pruning forest, as node ids only: the deletion walk is a
    // reachability query, so it needs neither the edge costs nor any particular order of the
    // neighbours. Built on the first deletion (a run without deletions never needs them).
    const std::vector<IntermediateEdge>* forest_edges_ = nullptr;
    size_t num_nodes_ = 0;
    bool forest_built_ = false;
    std::vector<uint32_t> forest_start_;    // neighbours of x: [forest_start_[x], forest_start_[x + 1])
    LargeVector<NodeId> forest_neighbors_;
    std::vector<NodeId> node_queue_;

    // Precondition: 0 <= cluster < num_clusters_.
    [[nodiscard]] FORCE_INLINE bool is_necessary(ClusterId cluster) const noexcept {
        return (cluster_necessary_[static_cast<size_t>(cluster) >> 6] >> (cluster & 63)) & 1;
    }
    void mark_clusters_as_necessary_from_node(NodeId start_node_index);
    void mark_nodes_as_deleted(NodeId start_node_index, NodeId parent_node_index);
    void build_forest();
    FORCE_INLINE void prefetch_far(const IntermediateEdge& edge, const CoreAlgorithmResult& core) const;
    FORCE_INLINE void prefetch_near(const IntermediateEdge& edge, const CoreAlgorithmResult& core) const;
};

}
}
