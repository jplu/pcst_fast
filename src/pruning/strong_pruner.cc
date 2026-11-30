#include "pcst_fast/pruning/strong_pruner.h"
#include "pcst_fast/pruning/pruning_utils.h"

#include <vector>
#include <cassert>
#include <algorithm>

namespace cluster_approx {
namespace pruning {

// The phase-1 edges form a forest (every merge joins two distinct clusters), so every
// component is a tree and traversals only need to skip the parent.
//
// Results are identical to the original recursive formulation: a node's payoff is its prize
// plus the positive net payoffs of its children, accumulated in adjacency order; the best-root
// search visits nodes in the same (stack) order, so ties are resolved identically.

PruningResult StrongPruner::prune(const PruningInput& input) {
    Logger* logger = input.logger;
    assert(logger != nullptr);
    const GraphData& graph = input.graph;
    const CoreAlgorithmResult& core = input.core_result;
    const size_t num_nodes = graph.prizes.size();

    logger->log(LogLevel::INFO, "Applying StrongPruning strategy.");

    node_deleted_.assign(num_nodes, 0);

    const std::vector<IntermediateEdge> intermediate_edges = filter_phase1_edges(graph, core);
    if (intermediate_edges.empty()) {
        return { build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter), {} };
    }

    graph_ = &graph;
    build_adjacency_graph(intermediate_edges, num_nodes, neighbors_);
    node_visited_.assign(num_nodes, 0);
    for (auto* positions : {&order_, &parent_, &children_end_, &subtree_size_, &walk_rank_}) positions->reserve(num_nodes);
    for (auto* values : {&parent_cost_, &prize_, &payoff_, &full_payoff_}) values->reserve(num_nodes);
    cut_.reserve(num_nodes);
    on_path_.reserve(num_nodes);

    // The root's tree first, traversed from the root: it is pruned as rooted at the root (no
    // best-root search). The trees are pruned independently, so the order does not matter.
    const NodeId root = graph.root;
    if (root != kInvalidNodeId && neighbors_.has_neighbors(root)) {
        build_tree(root);
        compute_payoffs();
        delete_cut_subtrees();
    }

    for (NodeId i = 0; i < static_cast<NodeId>(num_nodes); ++i) {
        // Isolated nodes (good nodes without edges) are single-node components: nothing to prune.
        if (node_visited_[i] || !neighbors_.has_neighbors(i)) {
            continue;
        }
        build_tree(i);
        compute_payoffs();
        const int32_t best_root = find_best_root();
        if (best_root == 0) {
            delete_cut_subtrees();  // find_best_root leaves the cut flags of compute_payoffs intact
        } else {
            reroot_and_delete(best_root);
        }
    }

    std::vector<EdgeId> final_edges;
    final_edges.reserve(intermediate_edges.size());
    for (const IntermediateEdge& edge : intermediate_edges) {
        if (!node_deleted_[edge.u] && !node_deleted_[edge.v]) {
            final_edges.push_back(edge.id);
        }
    }

    PruningResult result;
    result.edges = std::move(final_edges);
    result.nodes = build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter);
    graph_ = nullptr;
    return result;
}

void StrongPruner::build_tree(NodeId start) {
    order_.clear();
    parent_.clear();
    parent_cost_.clear();
    children_end_.clear();

    order_.push_back(start);
    parent_.push_back(-1);
    parent_cost_.push_back(0.0);

    const uint32_t* const row_ptr = neighbors_.row_ptr.data();
    const AdjacencyGraph::Neighbor* const neighbors = neighbors_.neighbors.data();
    NodeId parent_node = kInvalidNodeId;
    for (size_t x = 0; x < order_.size(); ++x) {
        // The queue tells which adjacency rows come next: fetch them ahead.
        if (x + 8 < order_.size()) PCST_PREFETCH(&row_ptr[order_[x + 8]]);
        if (x + 4 < order_.size()) PCST_PREFETCH(neighbors + row_ptr[order_[x + 4]]);
        const NodeId current = order_[x];
        if (x > 0) parent_node = order_[parent_[x]];
        for (const auto& neighbor : neighbors_.get_neighbors(current)) {
            if (neighbor.node == parent_node) continue;
            order_.push_back(neighbor.node);
            parent_.push_back(static_cast<int32_t>(x));
            parent_cost_.push_back(neighbor.cost);
        }
        children_end_.push_back(static_cast<int32_t>(order_.size()));
    }

    // Per-node data, gathered after the traversal: independent iterations, so the random reads
    // overlap instead of lengthening the traversal's chain of dependent loads.
    const size_t n = order_.size();
    const double* const prizes = graph_->prizes.data();
    prize_.resize(n);
    for (size_t x = 0; x < n; ++x) {
        if (x + 16 < n) PCST_PREFETCH(&prizes[order_[x + 16]]);
        const NodeId node = order_[x];
        node_visited_[node] = 1;
        prize_[x] = prizes[node];
    }
    payoff_.resize(n);
    cut_.resize(n);  // compute_payoffs sets the flag of every position but the root
    cut_[0] = 0;
}

void StrongPruner::compute_payoffs() {
    const int32_t n = static_cast<int32_t>(order_.size());
    // Reverse BFS order: every child is finalised before its parent.
    for (int32_t x = n - 1; x >= 0; --x) {
        double payoff = prize_[x];
        const int32_t end = children_end_[x];
        for (int32_t c = children_begin(x); c < end; ++c) {
            const double child_net_payoff = payoff_[c] - parent_cost_[c];
            // Exactly `<= 0.0` (infinite prizes and costs can produce a NaN payoff).
            const bool cut = child_net_payoff <= 0.0;
            cut_[c] = cut;
            if (!cut) {
                payoff += child_net_payoff;
            }
        }
        payoff_[x] = payoff;
    }
}

int32_t StrongPruner::find_best_root() {
    // Value of the whole tree re-rooted at each position: its subtree payoff extended with the
    // value of the tree on its parent's side. Each value only depends on the parent's, and
    // parents come first in BFS order (parent_ is non-decreasing), so one sequential pass
    // computes them, with the same operations as the original walk. The values go to
    // full_payoff_ (the original updated payoff_ in place): the subtree payoffs stay available
    // for re-rooting.
    const int32_t n = static_cast<int32_t>(payoff_.size());
    full_payoff_.resize(n);
    full_payoff_[0] = payoff_[0];
    double best_value = payoff_[0];
    bool improved = false;
    for (int32_t x = 1; x < n; ++x) {
        const double parent_edge_cost = parent_cost_[x];
        double parent_val_without_current = full_payoff_[parent_[x]];
        const double current_node_net_payoff = payoff_[x] - parent_edge_cost;
        if (current_node_net_payoff > 0.0) {
            parent_val_without_current -= current_node_net_payoff;
        }
        double value = payoff_[x];
        if (parent_val_without_current > parent_edge_cost) {
            value += parent_val_without_current - parent_edge_cost;
        }
        full_payoff_[x] = value;
        if (value > best_value) {
            best_value = value;
            improved = true;
        }
    }
    // The original walk (a pre-order walk with a stack, starting from position 0) keeps the first
    // position, in its visiting order, whose value exceeds the best so far: position 0 unless a
    // value is larger (a NaN never is), otherwise the first position reaching the maximum.
    if (!improved) {
        return 0;
    }
    int32_t first = -1;
    int32_t count = 0;
    for (int32_t x = 1; x < n; ++x) {
        if (full_payoff_[x] == best_value) {
            if (first < 0) first = x;
            ++count;
        }
    }
    return count == 1 ? first : first_in_walk_order(best_value);
}

int32_t StrongPruner::first_in_walk_order(double best_value) {
    // Rank of each position in the visiting order of the original walk: a pre-order walk in which
    // the children of a node are visited from the last one to the first (they were pushed on a
    // stack in order), so rank(x) = rank(parent) + 1 + the sizes of the subtrees of x's later
    // siblings. Siblings are contiguous and parent_ is non-decreasing: two sequential passes.
    const int32_t n = static_cast<int32_t>(payoff_.size());
    subtree_size_.assign(n, 1);
    walk_rank_.resize(n);  // first the sizes of the later siblings' subtrees, then the ranks
    for (int32_t x = n - 1; x >= 1; --x) {
        // Every child of x has a larger position: subtree_size_[x] is complete.
        const bool has_later_sibling = x + 1 < n && parent_[x + 1] == parent_[x];
        walk_rank_[x] = has_later_sibling ? walk_rank_[x + 1] + subtree_size_[x + 1] : 0;
        subtree_size_[parent_[x]] += subtree_size_[x];
    }
    walk_rank_[0] = 0;
    for (int32_t x = 1; x < n; ++x) {
        walk_rank_[x] += walk_rank_[parent_[x]] + 1;
    }
    int32_t best_root = -1;
    for (int32_t x = 1; x < n; ++x) {
        if (full_payoff_[x] == best_value && (best_root < 0 || walk_rank_[x] < walk_rank_[best_root])) best_root = x;
    }
    return best_root;
}

void StrongPruner::delete_cut_subtrees() {
    // BFS order: a parent is decided before its children. cut_ is reused as "deleted".
    const int32_t n = static_cast<int32_t>(order_.size());
    for (int32_t x = 1; x < n; ++x) {
        cut_[x] |= cut_[parent_[x]];
        if (cut_[x]) node_deleted_[order_[x]] = 1;
    }
}

// Same result as a new traversal from `best_root` followed by compute_payoffs() and
// delete_cut_subtrees(), without traversing the tree again. Re-rooting only changes the
// orientation of the path between position 0 and the best root: every other subtree, with its
// payoff and cut flags, stays the same. The payoffs along the path are recomputed with exactly
// the floating-point operations compute_payoffs() would do in the new orientation (children in
// adjacency order, the new parent skipped, the former parent added at its place).
void StrongPruner::reroot_and_delete(int32_t best_root) {
    path_.clear();  // path_[0] = position 0, ..., path_.back() = best_root
    for (int32_t x = best_root; x != -1; x = parent_[x]) {
        path_.push_back(x);
    }
    std::reverse(path_.begin(), path_.end());
    const size_t k = path_.size() - 1;
    path_payoff_.resize(k + 1);

    for (size_t j = 0; j <= k; ++j) {
        const int32_t x = path_[j];
        const NodeId new_parent = j < k ? order_[path_[j + 1]] : kInvalidNodeId;
        const NodeId former_parent = j > 0 ? order_[path_[j - 1]] : kInvalidNodeId;
        double payoff = prize_[x];
        int32_t c = children_begin(x);  // children in the old orientation, in adjacency order
        for (const auto& neighbor : neighbors_.get_neighbors(order_[x])) {
            double child_payoff;
            if (neighbor.node == former_parent) {
                child_payoff = path_payoff_[j - 1];
            } else {
                assert(c < children_end_[x] && order_[c] == neighbor.node);
                child_payoff = payoff_[c++];
                if (neighbor.node == new_parent) continue;
            }
            const double child_net_payoff = child_payoff - neighbor.cost;
            if (!(child_net_payoff <= 0.0)) {
                payoff += child_net_payoff;
            }
        }
        path_payoff_[j] = payoff;
    }

    // Deletion in the new orientation: a node is deleted when a cut edge separates it from the
    // best root. Along the path first (from the best root, which is never deleted), then all the
    // other positions in BFS order: their parent is unchanged and decided before them.
    on_path_.assign(order_.size(), 0);
    for (int32_t x : path_) {
        on_path_[x] = 1;
    }
    bool deleted = false;
    cut_[path_[k]] = 0;
    for (size_t j = k; j-- > 0;) {
        // The edge to the new parent path_[j + 1] is the old edge of child path_[j + 1].
        deleted = deleted || path_payoff_[j] - parent_cost_[path_[j + 1]] <= 0.0;
        cut_[path_[j]] = deleted;
    }
    const int32_t n = static_cast<int32_t>(order_.size());
    for (int32_t x = 0; x < n; ++x) {
        if (!on_path_[x]) cut_[x] |= cut_[parent_[x]];
        if (cut_[x]) node_deleted_[order_[x]] = 1;
    }
}

}
}
