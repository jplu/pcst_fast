// Differential test against the original pcst_fast package (commit 25ab31a, compiled from
// tests/reference/original, see original_pcst.h).
//
// On real-valued inputs (no two events at exactly the same time), the outputs of every pruner
// must be exactly those of the original, in the same order (see Behaviour 1 of NOTES.md: the two
// implementations only differ in how they break exact ties and in the rounding of extreme
// values). The instances are random and deterministic: grids, trees with extra edges (self-loops
// and multi-edges included), sparse disconnected graphs and caterpillars, with shuffled edges, up
// to 3,000 nodes; in two thirds of them 50 to 95% of the prizes are zero (implicit parking); rooted
// and unrooted with 1 to 3 clusters.
//
// Environment: PCST_DIFF_COUNT=<n> runs n instances (default 2,000; the one-off test that this
// replaces ran 23,000), PCST_DIFF_FIRST=<i> starts at instance i.

#include "reference/original_pcst.h"
#include "golden_corpus.h"
#include "test_helpers.h"

#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "gtest/gtest.h"

using namespace cluster_approx;

namespace {

constexpr size_t kDefaultCount = 2000;
constexpr size_t kMaxReported = 10;

size_t env_size(const char* name, size_t fallback) {
    const char* env = std::getenv(name);
    if (env == nullptr || *env == '\0') return fallback;
    return static_cast<size_t>(std::strtoull(env, nullptr, 10));
}

// Random real-valued instance (see the top of this file).
golden::Instance make_real_instance(uint64_t index) {
    golden::Rng rng(index * 0xD1B54A32D192ED03ull + 0x8CB92BA72F3D8DD7ull);
    golden::Instance inst;
    inst.value_kind = golden::kReals;
    int n;
    const uint64_t size_class = index % 10;
    if (size_class < 5) n = 2 + rng.below_int(30);
    else if (size_class < 9) n = 30 + rng.below_int(300);
    else n = 300 + rng.below_int(2700);

    auto add_edge = [&inst](int a, int b) { inst.edges.push_back({a, b}); };
    inst.shape = rng.below_int(4);
    switch (inst.shape) {
    case 0: {  // grid
        inst.shape = golden::kGrid;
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
    case 1: {  // random tree with extra edges
        inst.shape = golden::kShuffledTreePlusEdges;
        for (int v = 1; v < n; ++v) add_edge(rng.below_int(v), v);
        const int extra = rng.below_int(n + 1);
        for (int k = 0; k < extra; ++k) add_edge(rng.below_int(n), rng.below_int(n));
        break;
    }
    case 2: {  // sparse, disconnected
        inst.shape = golden::kSparseRandom;
        const int m = rng.below_int(n + 1);
        for (int k = 0; k < m; ++k) add_edge(rng.below_int(n), rng.below_int(n));
        break;
    }
    default: {  // caterpillar
        inst.shape = golden::kCaterpillar;
        const int spine = std::max(1, n / 3);
        for (int v = 1; v < spine; ++v) add_edge(v - 1, v);
        for (int v = spine; v < n; ++v) add_edge(rng.below_int(spine), v);
        break;
    }
    }
    for (size_t i = inst.edges.size(); i > 1; --i) std::swap(inst.edges[i - 1], inst.edges[rng.below(i)]);
    for (auto& edge : inst.edges) {
        if (rng.coin()) std::swap(edge.first, edge.second);
    }

    // Zero prizes in two thirds of the instances (50% to 95% of the nodes), real values otherwise.
    const double zero_fraction = rng.below(3) != 0 ? 0.5 + 0.45 * rng.unit() : 0.0;
    inst.prizes.resize(n);
    for (double& prize : inst.prizes) prize = rng.unit() < zero_fraction ? 0.0 : 10.0 * rng.unit();
    inst.costs.resize(inst.edges.size());
    for (double& cost : inst.costs) cost = 0.01 + 5.0 * rng.unit();
    if (rng.coin()) {
        inst.root = rng.below_int(n);
        inst.target = 0;
    } else {
        inst.root = kInvalidNodeId;
        inst.target = 1 + rng.below_int(3);
    }
    return inst;
}

template <typename T>
std::string format_vector(const std::vector<T>& values) {
    std::ostringstream out;
    out << "[";
    for (size_t i = 0; i < values.size() && i < 12; ++i) out << (i ? " " : "") << values[i];
    if (values.size() > 12) out << " ... (" << values.size() << ")";
    out << "]";
    return out.str();
}

}  // namespace

TEST(DifferentialTest, OutputsMatchOriginalOnRealValuedInputs) {
    const size_t first = env_size("PCST_DIFF_FIRST", 0);
    const size_t count = env_size("PCST_DIFF_COUNT", kDefaultCount);
    test_utils::NullLogger logger;
    logger.set_level(LogLevel::FATAL);

    size_t mismatches = 0;
    std::ostringstream report;
    Statistics totals;
    for (size_t i = first; i < first + count; ++i) {
        const golden::Instance inst = make_real_instance(i);
        const GraphData graph = inst.graph();
        PCSTCoreAlgorithm core(graph, inst.target, &logger);
        CoreAlgorithmResult core_result = core.run();
        const Statistics& stats = core_result.statistics;
        totals.num_parked_events += stats.num_parked_events;
        totals.num_delayed_entries += stats.num_delayed_entries;
        totals.num_released_twins += stats.num_released_twins;
        totals.num_resumed_implicit_nodes += stats.num_resumed_implicit_nodes;
        totals.num_root_dropped_entries += stats.num_root_dropped_entries;

        bool reported = false;
        auto mismatch = [&](const std::string& what) {
            if (!reported && mismatches < kMaxReported) {
                report << "  instance " << i << " (" << inst.describe() << "): " << what << "\n";
            }
            if (!reported) ++mismatches;
            reported = true;
        };

        PruningInput input{graph, core_result, &logger};
        for (int k = 0; k < golden::kNumPruners; ++k) {
            const PruningResult ours = golden::make_pruner(k)->prune(input);
            pcst_original::PCSTFast::Statistics original_stats;
            const pcst_original::Output original =
                pcst_original::run(inst.edges, inst.prizes, inst.costs, inst.root, inst.target, golden::kPrunerNames[k],
                                   &original_stats);
            if (ours.nodes != original.nodes || ours.edges != original.edges) {
                mismatch(std::string(golden::kPrunerNames[k]) + ": nodes " + format_vector(ours.nodes) + " vs " +
                         format_vector(original.nodes) + ", edges " + format_vector(ours.edges) + " vs " +
                         format_vector(original.edges));
            }
            if (k == 0) {
                // Same merges. The original also counts merges into the root cluster as
                // active-inactive merges, this implementation does not (Behaviour 4).
                if (stats.total_num_merge_events != original_stats.total_num_merge_events ||
                    stats.num_active_active_merge_events != original_stats.num_active_active_merge_events ||
                    stats.num_active_inactive_merge_events > original_stats.num_active_inactive_merge_events) {
                    mismatch("merge statistics differ");
                }
            }
        }
    }
    EXPECT_EQ(mismatches, 0u) << mismatches << " of " << count << " instances differ from the original, first ones:\n"
                              << report.str();
    // The instances exercise the mechanisms specific to this implementation.
    EXPECT_GT(totals.num_parked_events, 0);
    EXPECT_GT(totals.num_delayed_entries, 0);
    EXPECT_GT(totals.num_released_twins, 0);
    EXPECT_GT(totals.num_resumed_implicit_nodes, 0);
    EXPECT_GT(totals.num_root_dropped_entries, 0);
}
