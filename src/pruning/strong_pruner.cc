#include "pcst_fast/pruning/strong_pruner.h"
#include "pcst_fast/pruning/pruning_utils.h"

#include <vector>
#include <cassert>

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

    const std::vector<EdgeId> intermediate_edges = filter_phase1_edges(graph, core);
    if (intermediate_edges.empty()) {
        return { build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter), {} };
    }

    graph_ = &graph;
    build_adjacency_graph(intermediate_edges, graph, neighbors_);
    node_visited_.assign(num_nodes, 0);

    const NodeId root = graph.root;

    for (NodeId i = 0; i < static_cast<NodeId>(num_nodes); ++i) {
        // Isolated nodes (good nodes without edges) are single-node components: nothing to prune.
        if (node_visited_[i] || !neighbors_.has_neighbors(i)) {
            continue;
        }

        const bool contains_root = build_tree(i, root);
        for (NodeId node : order_) {
            node_visited_[node] = 1;
        }

        if (contains_root) {
            if (i != root) build_tree(root, root);
            compute_payoffs();
        } else {
            compute_payoffs();
            const int32_t best_root = find_best_root();
            if (best_root != 0) build_tree(order_[best_root], root);
            compute_payoffs();  // the best-root search modified the payoffs
        }
        delete_cut_subtrees();
    }

    std::vector<EdgeId> final_edges;
    final_edges.reserve(intermediate_edges.size());
    for (EdgeId edge_idx : intermediate_edges) {
        const NodeId u = graph.edges[edge_idx].first;
        const NodeId v = graph.edges[edge_idx].second;
        if (!node_deleted_[u] && !node_deleted_[v]) {
            final_edges.push_back(edge_idx);
        }
    }

    PruningResult result;
    result.edges = std::move(final_edges);
    result.nodes = build_final_node_set(num_nodes, node_deleted_, core.initial_node_filter);
    graph_ = nullptr;
    return result;
}

bool StrongPruner::build_tree(NodeId start, NodeId root) {
    const double* const prizes = graph_->prizes.data();
    order_.clear();
    parent_.clear();
    parent_cost_.clear();
    prize_.clear();
    children_end_.clear();

    order_.push_back(start);
    parent_.push_back(-1);
    parent_cost_.push_back(0.0);
    prize_.push_back(prizes[start]);
    bool contains_root = (start == root);

    NodeId parent_node = kInvalidNodeId;
    for (size_t x = 0; x < order_.size(); ++x) {
        const NodeId current = order_[x];
        if (x > 0) parent_node = order_[parent_[x]];
        for (const auto& neighbor : neighbors_.get_neighbors(current)) {
            if (neighbor.node == parent_node) continue;
            order_.push_back(neighbor.node);
            parent_.push_back(static_cast<int32_t>(x));
            parent_cost_.push_back(neighbor.cost);
            prize_.push_back(prizes[neighbor.node]);
            contains_root |= (neighbor.node == root);
        }
        children_end_.push_back(static_cast<int32_t>(order_.size()));
    }

    const size_t n = order_.size();
    payoff_.resize(n);
    cut_.assign(n, 0);
    return contains_root;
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
    int32_t best_root = 0;
    double best_value = payoff_[0];

    // Pre-order walk with an explicit stack (same visiting order as the original algorithm):
    // each payoff is extended with the value of the tree on the parent's side.
    stack_.clear();
    for (int32_t c = children_begin(0); c < children_end_[0]; ++c) {
        stack_.push_back(c);
    }

    while (!stack_.empty()) {
        const int32_t x = stack_.back();
        stack_.pop_back();

        const double parent_edge_cost = parent_cost_[x];
        double parent_val_without_current = payoff_[parent_[x]];
        const double current_node_net_payoff = payoff_[x] - parent_edge_cost;
        if (current_node_net_payoff > 0.0) {
            parent_val_without_current -= current_node_net_payoff;
        }
        if (parent_val_without_current > parent_edge_cost) {
            payoff_[x] += parent_val_without_current - parent_edge_cost;
        }
        if (payoff_[x] > best_value) {
            best_root = x;
            best_value = payoff_[x];
        }

        for (int32_t c = children_begin(x); c < children_end_[x]; ++c) {
            stack_.push_back(c);
        }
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

}
}
