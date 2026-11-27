#include "pcst_fast/pruning/simple_pruner.h"
#include "pcst_fast/pruning/pruning_utils.h"

#include <vector>
#include <cassert>

namespace cluster_approx {
namespace pruning {

PruningResult SimplePruner::prune(const PruningInput& input) {
    assert(input.logger != nullptr);
    input.logger->log(LogLevel::INFO, "Applying SimplePruning strategy.");

    PruningResult result;
    size_t num_nodes = input.graph.prizes.size();

    const std::vector<IntermediateEdge> edges = filter_phase1_edges(input.graph, input.core_result);
    result.edges.reserve(edges.size());
    for (const IntermediateEdge& edge : edges) {
        result.edges.push_back(edge.id);
    }
    input.logger->log(LogLevel::DEBUG, "SimplePruning: Filtered phase1 edges down to {} intermediate edges.", result.edges.size());

    std::vector<uint8_t> node_deleted(num_nodes, 0);
    result.nodes = build_final_node_set(num_nodes, node_deleted, input.core_result.initial_node_filter);

    input.logger->log(LogLevel::DEBUG, "SimplePruning: Derived {} nodes.", result.nodes.size());

    return result;
}

}
}