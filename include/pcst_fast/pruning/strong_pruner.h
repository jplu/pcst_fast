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
    // a position form a contiguous range, in adjacency order (so parent_ is non-decreasing). All
    // passes after the BFS work on these arrays sequentially instead of chasing the adjacency
    // lists again. Capacity for the largest possible tree is reserved once per run (pages are
    // only touched when used): no reallocation while a large tree is traversed.
    LargeVector<NodeId> order_;          // position -> node
    LargeVector<int32_t> parent_;        // position -> parent position (-1 for the root)
    LargeVector<double> parent_cost_;    // position -> cost of the edge to the parent
    LargeVector<double> prize_;          // position -> prize
    LargeVector<int32_t> children_end_;  // children of x: [children_end_[x - 1] or 1, children_end_[x])
    LargeVector<double> payoff_;         // payoff of the subtree at each position
    LargeVector<double> full_payoff_;    // payoff of the whole tree re-rooted at each position
    LargeVector<uint8_t> cut_;           // the subtree at this position is pruned away
    // Tie-breaking of the best-root search (see first_in_walk_order).
    LargeVector<int32_t> subtree_size_;
    LargeVector<int32_t> walk_rank_;
    // Re-rooting: path from position 0 to the best root, and the new payoffs along it.
    std::vector<int32_t> path_;
    std::vector<double> path_payoff_;
    LargeVector<uint8_t> on_path_;

    // BFS of the tree containing `start` (marks its nodes as visited).
    void build_tree(NodeId start);
    // Bottom-up subtree payoffs; marks children whose net payoff is not positive.
    void compute_payoffs();
    // Position of the root maximising the pruned tree value (payoffs rooted at position 0).
    [[nodiscard]] int32_t find_best_root();
    // Among the positions whose whole-tree value is `best_value`, the first one visited by the
    // original best-root search.
    [[nodiscard]] int32_t first_in_walk_order(double best_value);
    // Deletes the subtrees of all cut positions.
    void delete_cut_subtrees();
    // Prunes the tree rooted at `best_root` without traversing it again.
    void reroot_and_delete(int32_t best_root);

    [[nodiscard]] int32_t children_begin(int32_t x) const noexcept {
        return x == 0 ? 1 : children_end_[x - 1];
    }
};

}
}
