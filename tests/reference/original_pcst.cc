// Compiles the original pcst_fast package (see original_pcst.h). Its code is kept unmodified:
// its warnings are silenced here.
#include "original_pcst.h"

#include <stdexcept>
#include <string>

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wall"
#pragma GCC diagnostic ignored "-Wextra"
#pragma GCC diagnostic ignored "-Wpedantic"
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wunused-variable"
#endif
#define cluster_approx pcst_original
#include "original/pcst_fast.cc"
#undef cluster_approx
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

namespace pcst_original {

Output run(const std::vector<std::pair<int, int>>& edges, const std::vector<double>& prizes,
           const std::vector<double>& costs, int root, int target, const char* pruning,
           PCSTFast::Statistics* statistics) {
    const PCSTFast::PruningMethod method = PCSTFast::parse_pruning_method(pruning);
    if (method == PCSTFast::kUnknownPruning) throw std::invalid_argument(std::string("unknown pruning ") + pruning);
    PCSTFast algorithm(edges, prizes, costs, root < 0 ? PCSTFast::kNoRoot : root, root < 0 ? target : 0, method, 0,
                       nullptr);
    Output output;
    if (!algorithm.run(&output.nodes, &output.edges)) throw std::runtime_error("the original pcst_fast failed");
    if (statistics != nullptr) algorithm.get_statistics(statistics);
    return output;
}

}  // namespace pcst_original
