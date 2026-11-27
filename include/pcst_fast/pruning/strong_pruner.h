#pragma once

#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pruning/pruning_utils.h"
#include <vector>
#include <cstdint>

namespace cluster_approx {
namespace pruning {

class StrongPruner final : public IPruner {
  public:
    [[nodiscard]] PruningResult prune(const PruningInput& input) override;

  private:
    const GraphData* graph_ = nullptr;
    AdjacencyGraph neighbors_;
    std::vector<uint8_t> node_visited_;
    std::vector<uint8_t> node_deleted_;

    // Current component as a rooted tree, stored in BFS order ("positions"): the children of
    // a position form a contiguous range, in adjacency order. All passes after the BFS work on
    // these arrays sequentially instead of chasing the adjacency lists again.
    std::vector<NodeId> order_;          // position -> node
    std::vector<int32_t> parent_;        // position -> parent position (-1 for the root)
    std::vector<double> parent_cost_;    // position -> cost of the edge to the parent
    std::vector<double> prize_;          // position -> prize
    std::vector<int32_t> children_end_;  // children of x: [children_end_[x - 1] or 1, children_end_[x])
    std::vector<double> payoff_;
    std::vector<uint8_t> cut_;           // the subtree at this position is pruned away
    std::vector<int32_t> stack_;

    // BFS of the tree containing `start`; returns whether it contains `root`.
    bool build_tree(NodeId start, NodeId root);
    // Bottom-up subtree payoffs; marks children whose net payoff is not positive.
    void compute_payoffs();
    // Position of the root maximising the pruned tree value (payoffs rooted at position 0).
    [[nodiscard]] int32_t find_best_root();
    // Deletes the subtrees of all cut positions.
    void delete_cut_subtrees();

    [[nodiscard]] int32_t children_begin(int32_t x) const noexcept {
        return x == 0 ? 1 : children_end_[x - 1];
    }
};

}
}
