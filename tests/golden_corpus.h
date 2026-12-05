#pragma once

// Deterministic corpus of random PCST instances, used as a differential regression test
// (golden_corpus_test.cc) and by the tools that compare two builds.
//
// Only portable operations are used to generate the instances: the output of std::mt19937_64 is
// fully specified by the standard, but the standard distributions and std::shuffle are not (they
// give different values with libstdc++, libc++ and MSVC). Fingerprints hash integer values, not
// memory bytes, so they do not depend on the byte order either.

#include "pcst_fast/pcst_core_algorithm.h"
#include "pcst_fast/pcst_interfaces.h"
#include "pcst_fast/pruning/no_pruner.h"
#include "pcst_fast/pruning/simple_pruner.h"
#include "pcst_fast/pruning/gw_pruner.h"
#include "pcst_fast/pruning/strong_pruner.h"
#include "merge_history_check.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace cluster_approx {
namespace golden {

constexpr size_t kNumInstances = 20000;
constexpr int kNumPruners = 4;
inline constexpr const char* kPrunerNames[kNumPruners] = {"none", "simple", "gw", "strong"};

inline std::unique_ptr<IPruner> make_pruner(int index) {
    switch (index) {
    case 0: return std::make_unique<pruning::NoPruner>();
    case 1: return std::make_unique<pruning::SimplePruner>();
    case 2: return std::make_unique<pruning::GWPruner>();
    default: return std::make_unique<pruning::StrongPruner>();
    }
}

class Rng {
  public:
    explicit Rng(uint64_t seed) : engine_(seed) {}
    // Uniform in [0, n) (n > 0). The modulo bias is irrelevant here; what matters is that the
    // values are the same everywhere.
    uint64_t below(uint64_t n) { return engine_() % n; }
    int below_int(int n) { return static_cast<int>(below(static_cast<uint64_t>(n))); }
    // Uniform in [0, 1), 53 random bits.
    double unit() { return static_cast<double>(engine_() >> 11) * 0x1.0p-53; }
    bool coin() { return (engine_() >> 63) != 0; }

  private:
    std::mt19937_64 engine_;
};

enum ValueKind : int {
    kSmallIntegers = 0,  // many exact ties
    kReals,
    kManyZeros,
    kPowersOfTwo,
    kExtremes,           // infinities, denormals, 1e300, 1e-300
    kDyadic,             // multiples of 1/8 (exact sums, many ties)
    kNumValueKinds
};

enum Shape : int {
    kGrid = 0,
    kTreePlusEdges,          // random spanning tree, extra edges (self-loops, multi-edges)
    kShuffledTreePlusEdges,  // the same, edge order and endpoint orientation shuffled
    kSparseRandom,           // disconnected graph with isolated nodes
    kCaterpillar,            // path with leaves (long merge chains)
    kNumShapes
};

struct Instance {
    std::vector<std::pair<NodeId, NodeId>> edges;
    std::vector<double> prizes;
    std::vector<double> costs;
    NodeId root = kInvalidNodeId;
    int target = 1;  // target number of active clusters given to the core (0 when rooted)
    int value_kind = 0;
    int shape = 0;

    [[nodiscard]] GraphData graph() const {
        return GraphData{std::span<const std::pair<NodeId, NodeId>>(edges), std::span<const double>(prizes),
                         std::span<const double>(costs), root};
    }

    [[nodiscard]] std::string describe() const {
        static constexpr const char* kShapes[] = {"grid", "tree+edges", "shuffled tree+edges", "sparse", "caterpillar"};
        static constexpr const char* kKinds[] = {"small integers", "reals", "many zeros", "powers of two", "extremes", "dyadic"};
        return std::to_string(prizes.size()) + " nodes, " + std::to_string(edges.size()) + " edges, " +
               kShapes[shape] + ", " + kKinds[value_kind] + ", " +
               (root == kInvalidNodeId ? "unrooted, target " + std::to_string(target) : "root " + std::to_string(root));
    }
};

inline double draw_value(Rng& rng, int kind, bool prize) {
    switch (kind) {
    case kSmallIntegers: return static_cast<double>(rng.below(11));
    case kReals: return rng.unit() * (prize ? 10.0 : 5.0);
    case kManyZeros: return rng.below(3) == 0 ? 0.0 : static_cast<double>(rng.below(4));
    case kPowersOfTwo: return std::ldexp(1.0, rng.below_int(20) - 10);
    case kExtremes: {
        const int r = rng.below_int(10);
        if (r == 0) return prize ? std::numeric_limits<double>::infinity() : 1e300;
        if (r == 1) return std::numeric_limits<double>::denorm_min() * static_cast<double>(1 + rng.below(5));
        if (r == 2) return 1e-300;
        return rng.unit() * 100.0;
    }
    default: return static_cast<double>(rng.below(8001)) / 8.0;
    }
}

inline Instance make_instance(uint64_t index) {
    Rng rng(index * 0x9E3779B97F4A7C15ull + 0x5851F42D4C957F2Dull);
    Instance inst;
    int n;
    const uint64_t size_class = index % 10;
    if (size_class < 6) n = 1 + rng.below_int(30);
    else if (size_class < 9) n = 30 + rng.below_int(300);
    else n = 500 + rng.below_int(3000);
    inst.value_kind = rng.below_int(kNumValueKinds);
    inst.shape = rng.below_int(kNumShapes);

    auto add_edge = [&inst](int a, int b) { inst.edges.push_back({a, b}); };
    switch (inst.shape) {
    case kGrid: {
        const int w = std::max(1, static_cast<int>(std::sqrt(static_cast<double>(n))));
        const int h = std::max(1, n / w);
        n = w * h;
        for (int y = 0; y < h; ++y) {
            for (int x = 0; x < w; ++x) {
                const int u = y * w + x;
                if (x + 1 < w) add_edge(u, u + 1);
                if (y + 1 < h) add_edge(u, u + w);
            }
        }
        break;
    }
    case kTreePlusEdges:
    case kShuffledTreePlusEdges: {
        for (int v = 1; v < n; ++v) add_edge(rng.below_int(v), v);
        const int extra = rng.below_int(2 * n + 1);
        for (int k = 0; k < extra; ++k) add_edge(rng.below_int(n), rng.below_int(n));
        if (inst.shape == kShuffledTreePlusEdges) {
            for (size_t i = inst.edges.size(); i > 1; --i) std::swap(inst.edges[i - 1], inst.edges[rng.below(i)]);
            for (auto& edge : inst.edges) {
                if (rng.coin()) std::swap(edge.first, edge.second);
            }
        }
        break;
    }
    case kSparseRandom: {
        const int m = rng.below_int(n + 1);
        for (int k = 0; k < m; ++k) add_edge(rng.below_int(n), rng.below_int(n));
        break;
    }
    default: {  // caterpillar
        const int spine = std::max(1, n / 3);
        for (int v = 1; v < spine; ++v) add_edge(v - 1, v);
        for (int v = spine; v < n; ++v) add_edge(rng.below_int(spine), v);
        break;
    }
    }

    inst.prizes.resize(n);
    for (double& prize : inst.prizes) prize = rng.below(3) == 0 ? 0.0 : draw_value(rng, inst.value_kind, true);
    inst.costs.resize(inst.edges.size());
    for (double& cost : inst.costs) cost = draw_value(rng, inst.value_kind, false);
    if (rng.coin()) {
        inst.root = rng.below_int(n);
        inst.target = 0;
    } else {
        inst.root = kInvalidNodeId;
        inst.target = 1 + rng.below_int(3);
    }
    return inst;
}

// FNV-1a over the exact output: nodes then edges, in output order.
inline uint64_t fingerprint(const PruningResult& result) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](uint32_t value) {
        for (int byte = 0; byte < 4; ++byte) {
            h ^= (value >> (8 * byte)) & 0xff;
            h *= 1099511628211ull;
        }
    };
    for (NodeId node : result.nodes) mix(static_cast<uint32_t>(node));
    mix(0xffffffffu);  // separator
    for (EdgeId edge : result.edges) mix(static_cast<uint32_t>(edge));
    return h;
}

struct InstanceResult {
    std::array<PruningResult, kNumPruners> outputs;
    std::array<uint64_t, kNumPruners> fingerprints{};
    std::array<double, kNumPruners> values{};  // prizes kept minus costs paid (finite instances)
    bool finite = true;
    std::vector<std::string> history_errors;  // violations of the merge history contract
};

inline InstanceResult run_instance(const Instance& inst, Logger* logger) {
    InstanceResult result;
    const GraphData graph = inst.graph();
    PCSTCoreAlgorithm core(graph, inst.target, logger);
    CoreAlgorithmResult core_result = core.run();
    test_utils::check_merge_history(graph, core_result, result.history_errors);
    PruningInput input{graph, core_result, logger};
    for (int k = 0; k < kNumPruners; ++k) {
        result.outputs[k] = make_pruner(k)->prune(input);
        result.fingerprints[k] = fingerprint(result.outputs[k]);
    }
    for (double prize : inst.prizes) result.finite = result.finite && std::isfinite(prize);
    for (int k = 0; k < kNumPruners; ++k) {
        double value = 0.0;
        for (NodeId node : result.outputs[k].nodes) value += inst.prizes[node];
        for (EdgeId edge : result.outputs[k].edges) value -= inst.costs[edge];
        result.values[k] = value;
        result.finite = result.finite && std::isfinite(value);
    }
    return result;
}

// Checks that the outputs are valid PCST solutions and consistent with each other. Independent
// of the exact outputs: it must hold for any correct implementation. Appends one message per
// violation to `errors`.
inline void check_instance(const Instance& inst, const InstanceResult& result, std::vector<std::string>& errors) {
    const size_t n = inst.prizes.size();
    const size_t m = inst.edges.size();
    auto fail = [&errors](const std::string& message) { errors.push_back(message); };
    for (const std::string& error : result.history_errors) fail(error);

    // Union-find over nodes.
    std::vector<int> parent(n);
    auto reset = [&parent]() { std::iota(parent.begin(), parent.end(), 0); };
    auto find = [&parent](int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };

    std::array<std::vector<uint8_t>, kNumPruners> node_in;
    std::array<std::vector<uint8_t>, kNumPruners> edge_in;
    for (int k = 0; k < kNumPruners; ++k) {
        const PruningResult& out = result.outputs[k];
        const std::string who = std::string(kPrunerNames[k]) + ": ";
        node_in[k].assign(n, 0);
        edge_in[k].assign(m, 0);
        bool ids_ok = true;
        for (NodeId node : out.nodes) {
            if (node < 0 || static_cast<size_t>(node) >= n) { fail(who + "node id out of range"); ids_ok = false; continue; }
            if (node_in[k][node]) fail(who + "duplicate node " + std::to_string(node));
            node_in[k][node] = 1;
        }
        for (EdgeId edge : out.edges) {
            if (edge < 0 || static_cast<size_t>(edge) >= m) { fail(who + "edge id out of range"); ids_ok = false; continue; }
            if (edge_in[k][edge]) fail(who + "duplicate edge " + std::to_string(edge));
            edge_in[k][edge] = 1;
        }
        if (!ids_ok) continue;
        reset();
        for (EdgeId edge : out.edges) {
            const auto [u, v] = inst.edges[edge];
            if (!node_in[k][u] || !node_in[k][v]) fail(who + "edge " + std::to_string(edge) + " has an endpoint outside the node set");
            const int ru = find(u), rv = find(v);
            if (ru == rv) fail(who + "edge " + std::to_string(edge) + " closes a cycle");
            else parent[ru] = rv;
        }
        if (inst.root != kInvalidNodeId && !node_in[k][inst.root]) fail(who + "the root is missing");
    }

    // Each pruner refines the previous one: none ⊇ simple ⊇ {gw, strong}.
    auto contained = [&](int inner, int outer) {
        for (size_t x = 0; x < n; ++x) {
            if (node_in[inner][x] && !node_in[outer][x]) {
                fail(std::string(kPrunerNames[inner]) + " keeps node " + std::to_string(x) + " that " + kPrunerNames[outer] + " does not");
                return;
            }
        }
        for (size_t e = 0; e < m; ++e) {
            if (edge_in[inner][e] && !edge_in[outer][e]) {
                fail(std::string(kPrunerNames[inner]) + " keeps edge " + std::to_string(e) + " that " + kPrunerNames[outer] + " does not");
                return;
            }
        }
    };
    contained(1, 0);
    contained(2, 1);
    contained(3, 1);
    if (!errors.empty()) return;

    // Per tree of the simple forest: the GW and strong subtrees are connected, the strong one is
    // not empty, and the strong one is worth at least as much as the whole tree and as the GW one
    // (strong pruning keeps the most valuable connected subtree).
    reset();
    for (EdgeId edge : result.outputs[1].edges) {
        const auto [u, v] = inst.edges[edge];
        parent[find(u)] = find(v);
    }
    struct Tree {
        long nodes[kNumPruners] = {};
        long edges[kNumPruners] = {};
        double value[kNumPruners] = {};
        double magnitude = 0.0;
    };
    std::vector<Tree> trees(n);
    for (int k = 1; k < kNumPruners; ++k) {
        for (NodeId node : result.outputs[k].nodes) {
            Tree& tree = trees[find(node)];
            ++tree.nodes[k];
            tree.value[k] += inst.prizes[node];
            if (k == 1) tree.magnitude += std::fabs(inst.prizes[node]);
        }
        for (EdgeId edge : result.outputs[k].edges) {
            Tree& tree = trees[find(inst.edges[edge].first)];
            ++tree.edges[k];
            tree.value[k] -= inst.costs[edge];
            if (k == 1) tree.magnitude += inst.costs[edge];
        }
    }
    for (size_t x = 0; x < n; ++x) {
        const Tree& tree = trees[x];
        if (tree.nodes[1] == 0) continue;
        const std::string where = "tree of node " + std::to_string(x) + ": ";
        if (tree.nodes[2] - tree.edges[2] > 1) fail(where + "the gw subtree is not connected");
        if (tree.nodes[3] - tree.edges[3] != 1) fail(where + "the strong subtree is empty or not connected");
        if (!result.finite || !std::isfinite(tree.magnitude)) continue;
        const double tolerance = 1e-9 * tree.magnitude;
        if (tree.value[3] < tree.value[1] - tolerance) fail(where + "strong is worth less than the whole tree");
        if (tree.value[3] < tree.value[2] - tolerance) fail(where + "strong is worth less than gw");
    }
}

}  // namespace golden
}  // namespace cluster_approx
