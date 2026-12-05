// Time split of the current version: core, GW pruning and strong pruning, measured separately on
// the same grids as e2e.cc.
// usage: core_split <width> <unrooted|rooted> <reps>
// Prints the median of each part, in seconds.
#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/logger.h"
#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pruning/strong_pruner.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <span>
#include <vector>

using namespace cluster_approx;

int main(int argc, char** argv) {
    if (argc != 4) {
        std::fprintf(stderr, "usage: %s <width> <unrooted|rooted> <reps>\n", argv[0]);
        return 2;
    }
    const int w = std::atoi(argv[1]);
    const bool rooted = std::strcmp(argv[2], "rooted") == 0;
    const int reps = std::max(1, std::atoi(argv[3]));

    // Same generator as e2e.cc.
    const int n = w * w;
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> prize_dist(0.0, 100.0), cost_dist(1.0, 50.0);
    std::bernoulli_distribution terminal_dist(0.3);
    std::vector<double> prizes(n);
    for (auto& p : prizes) p = terminal_dist(rng) ? prize_dist(rng) : 0.0;
    std::vector<std::pair<NodeId, NodeId>> edges;
    for (int y = 0; y < w; ++y) {
        for (int x = 0; x < w; ++x) {
            const int u = y * w + x;
            if (x + 1 < w) edges.push_back({u, u + 1});
            if (y + 1 < w) edges.push_back({u, u + w});
        }
    }
    std::shuffle(edges.begin(), edges.end(), rng);
    std::vector<double> costs(edges.size());
    for (auto& c : costs) c = cost_dist(rng);

    GraphData graph;
    graph.edges = std::span<const std::pair<NodeId, NodeId>>(edges.data(), edges.size());
    graph.prizes = prizes;
    graph.costs = costs;
    graph.root = rooted ? n / 2 : kInvalidNodeId;
    StderrLogger logger(LogLevel::FATAL);

    auto now = [] { return std::chrono::steady_clock::now(); };
    auto seconds = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
    std::vector<double> core_times, gw_times, strong_times;
    for (int r = 0; r < reps; ++r) {
        const auto t0 = now();
        PCSTCoreAlgorithm core(graph, rooted ? 0 : 1, &logger);
        CoreAlgorithmResult core_result = core.run();
        core_times.push_back(seconds(t0, now()));
        const PruningInput input{.graph = graph, .core_result = core_result, .logger = &logger};
        {
            pruning::GWPruner pruner;
            const auto t1 = now();
            const PruningResult result = pruner.prune(input);
            gw_times.push_back(seconds(t1, now()));
        }
        {
            pruning::StrongPruner pruner;
            const auto t1 = now();
            const PruningResult result = pruner.prune(input);
            strong_times.push_back(seconds(t1, now()));
        }
    }
    auto median = [](std::vector<double>& v) {
        std::sort(v.begin(), v.end());
        return v[v.size() / 2];
    };
    std::printf("core %.3f gw %.3f strong %.3f\n", median(core_times), median(gw_times), median(strong_times));
}
