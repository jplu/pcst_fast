#pragma once

// Reference implementation for the differential tests: the original pcst_fast package (commit
// 25ab31a, before the refactoring, MIT license like this repository), copied unmodified into
// tests/reference/original/. Its namespace, `cluster_approx` like ours, is renamed to
// `pcst_original` so that both can be linked into one test executable. The implementation is
// compiled by tests/reference/original_pcst.cc.

#define cluster_approx pcst_original
#include "original/pcst_fast.h"
#undef cluster_approx

#include <utility>
#include <vector>

namespace pcst_original {

struct Output {
    std::vector<int> nodes;
    std::vector<int> edges;
};

// Runs the original package (root < 0: unrooted, then `target` clusters; rooted: target 0) with
// the given pruning method ("none", "simple", "gw" or "strong").
Output run(const std::vector<std::pair<int, int>>& edges, const std::vector<double>& prizes,
           const std::vector<double>& costs, int root, int target, const char* pruning,
           PCSTFast::Statistics* statistics = nullptr);

}  // namespace pcst_original
