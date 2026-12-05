// End-to-end benchmark (core and pruning) on grids, built against the current version or, with
// -DORIGINAL, against the original package (25ab31a).
// usage: e2e <width> <unrooted|rooted> <none|gw|strong> <reps>
//
// Grid of width x width nodes, 30% terminals with prizes uniform in [0, 100), costs uniform in
// [1, 50), shuffled edge order (fixed seed: both builds get exactly the same input). Rooted runs
// use the node n / 2 as root. Prints the median time in seconds, the size of the result, a hash
// of the sorted result nodes and edges (equal hashes: same subgraph) and the peak resident memory
// of the process (ru_maxrss, run with reps = 1 for the memory of one call).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>
#include <sys/resource.h>

#ifdef ORIGINAL
#include "pcst_fast.h"
#else
#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/logger.h"
#include "pcst_fast/pruning/no_pruner.h"
#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pruning/strong_pruner.h"
#include <memory>
#include <span>
#endif

int main(int argc, char** argv) {
    if (argc != 5) {
        std::fprintf(stderr, "usage: %s <width> <unrooted|rooted> <none|gw|strong> <reps>\n", argv[0]);
        return 2;
    }
    const int w = std::atoi(argv[1]);
    const bool rooted = std::strcmp(argv[2], "rooted") == 0;
    const std::string pruning = argv[3];
    const int reps = std::max(1, std::atoi(argv[4]));

    std::mt19937 rng(42);
    std::uniform_real_distribution<double> prize_dist(0.0, 100.0), cost_dist(1.0, 50.0);
    std::bernoulli_distribution terminal_dist(0.3);
    const int n = w * w;
    std::vector<double> prizes(n);
    for (auto& p : prizes) p = terminal_dist(rng) ? prize_dist(rng) : 0.0;
    std::vector<std::pair<int, int>> edges;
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
    const int root = rooted ? n / 2 : -1;
    const int target = rooted ? 0 : 1;

    std::vector<double> times;
    unsigned long long hash = 0;
    size_t num_nodes = 0, num_edges = 0;
    for (int r = 0; r < reps; ++r) {
        std::vector<int> nodes, result_edges;
        const auto t0 = std::chrono::steady_clock::now();
#ifdef ORIGINAL
        {
            cluster_approx::PCSTFast algo(edges, prizes, costs, root, target,
                                          cluster_approx::PCSTFast::parse_pruning_method(pruning), 0, nullptr);
            algo.run(&nodes, &result_edges);
        }
#else
        {
            using namespace cluster_approx;
            GraphData graph;
            graph.edges = std::span<const std::pair<NodeId, NodeId>>(edges.data(), edges.size());
            graph.prizes = prizes;
            graph.costs = costs;
            graph.root = root;
            StderrLogger logger(LogLevel::FATAL);
            PCSTCoreAlgorithm core(graph, target, &logger);
            CoreAlgorithmResult core_result = core.run();
            std::unique_ptr<IPruner> pruner;
            if (pruning == "none") pruner = std::make_unique<pruning::NoPruner>();
            else if (pruning == "gw") pruner = std::make_unique<pruning::GWPruner>();
            else pruner = std::make_unique<pruning::StrongPruner>();
            const PruningResult result =
                pruner->prune(PruningInput{.graph = graph, .core_result = core_result, .logger = &logger});
            nodes.assign(result.nodes.begin(), result.nodes.end());
            result_edges.assign(result.edges.begin(), result.edges.end());
        }
#endif
        times.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        std::sort(nodes.begin(), nodes.end());
        std::sort(result_edges.begin(), result_edges.end());
        hash = 1469598103934665603ull;  // FNV-1a
        for (int v : nodes) hash = (hash ^ static_cast<unsigned>(v)) * 1099511628211ull;
        hash = (hash ^ 0xffffffffu) * 1099511628211ull;
        for (int e : result_edges) hash = (hash ^ static_cast<unsigned>(e)) * 1099511628211ull;
        num_nodes = nodes.size();
        num_edges = result_edges.size();
    }
    std::sort(times.begin(), times.end());
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    std::printf("median %.3f nodes %zu edges %zu hash %016llx maxrss_mb %ld\n",
                times[times.size() / 2], num_nodes, num_edges, hash, usage.ru_maxrss / 1024);
}
