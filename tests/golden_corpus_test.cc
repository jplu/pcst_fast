// Differential regression test over a corpus of 20,000 random instances (see golden_corpus.h).
//
// * OutputsAreValidSubgraphs: every output is a valid solution, consistent with the other
//   pruners (independent of the exact outputs: it must hold for any correct implementation), and
//   the merge history given to the GW pruner satisfies its contract (merge_history_check.h).
// * OutputsMatchReference: the exact outputs (nodes and edges, in output order) of all pruners
//   match tests/data/golden_corpus.txt. Any change of behaviour, even a different but equally
//   valid tie-breaking, shows up here.
//
// After a deliberate change of behaviour (and once the validity test passes), regenerate the
// reference from the repository root with:
//     PCST_GOLDEN_UPDATE=1 ./bin/golden_corpus_test
// and review the diff (it also shows the change of the total value kept by each pruner).
// Environment: PCST_GOLDEN_COUNT=<n> runs the first n instances only; PCST_GOLDEN_FILE=<path>
// overrides the reference file.

#include "golden_corpus.h"
#include "test_helpers.h"

#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "gtest/gtest.h"

using namespace cluster_approx;

namespace {

constexpr const char* kDefaultReferenceFile = "tests/data/golden_corpus.txt";
constexpr const char* kFormatLine = "# pcst_fast golden corpus v1";
constexpr size_t kMaxReported = 20;

struct CorpusRun {
    size_t count = 0;
    std::vector<std::array<uint32_t, golden::kNumPruners>> fingerprints;
    std::vector<std::string> violations;
    std::array<double, golden::kNumPruners> value_totals{};
};

size_t corpus_size() {
    const char* env = std::getenv("PCST_GOLDEN_COUNT");
    if (env == nullptr) return golden::kNumInstances;
    const unsigned long long count = std::strtoull(env, nullptr, 10);
    return count == 0 ? golden::kNumInstances : std::min<size_t>(count, golden::kNumInstances);
}

std::string reference_path() {
    const char* env = std::getenv("PCST_GOLDEN_FILE");
    return env != nullptr ? env : kDefaultReferenceFile;
}

const CorpusRun& run_corpus() {
    static const CorpusRun run = [] {
        CorpusRun r;
        r.count = corpus_size();
        r.fingerprints.resize(r.count);
        test_utils::NullLogger logger;
        logger.set_level(LogLevel::FATAL);
        for (size_t i = 0; i < r.count; ++i) {
            const golden::Instance inst = golden::make_instance(i);
            const golden::InstanceResult result = golden::run_instance(inst, &logger);
            for (int k = 0; k < golden::kNumPruners; ++k) {
                r.fingerprints[i][k] = static_cast<uint32_t>(result.fingerprints[k]);
                if (result.finite && inst.value_kind != golden::kExtremes) r.value_totals[k] += result.values[k];
            }
            std::vector<std::string> errors;
            golden::check_instance(inst, result, errors);
            for (const std::string& error : errors) {
                r.violations.push_back("instance " + std::to_string(i) + " (" + inst.describe() + "): " + error);
            }
        }
        return r;
    }();
    return run;
}

std::string totals_line(const std::array<double, golden::kNumPruners>& totals) {
    std::string line = "# total value kept (prizes - costs, instances without extreme values):";
    char buffer[64];
    for (int k = 0; k < golden::kNumPruners; ++k) {
        std::snprintf(buffer, sizeof(buffer), " %s=%.17g", golden::kPrunerNames[k], totals[k]);
        line += buffer;
    }
    return line;
}

}  // namespace

TEST(GoldenCorpusTest, OutputsAreValidSubgraphs) {
    const CorpusRun& run = run_corpus();
    std::ostringstream report;
    for (size_t i = 0; i < run.violations.size() && i < kMaxReported; ++i) report << "  " << run.violations[i] << "\n";
    EXPECT_TRUE(run.violations.empty()) << run.violations.size() << " violation(s) over " << run.count
                                        << " instances, first ones:\n" << report.str();
}

TEST(GoldenCorpusTest, OutputsMatchReference) {
    const CorpusRun& run = run_corpus();
    const std::string path = reference_path();

    if (std::getenv("PCST_GOLDEN_UPDATE") != nullptr) {
        ASSERT_EQ(run.count, golden::kNumInstances) << "the reference must cover the whole corpus (unset PCST_GOLDEN_COUNT)";
        std::ofstream out(path);
        ASSERT_TRUE(out) << "cannot write " << path;
        out << kFormatLine << ": " << run.count << " instances (tests/golden_corpus.h), one line per instance:\n"
            << "# low 32 bits of the FNV-1a fingerprint of the exact output of none, simple, gw, strong\n"
            << totals_line(run.value_totals) << "\n";
        char buffer[48];
        for (const auto& row : run.fingerprints) {
            std::snprintf(buffer, sizeof(buffer), "%08" PRIx32 " %08" PRIx32 " %08" PRIx32 " %08" PRIx32 "\n",
                          row[0], row[1], row[2], row[3]);
            out << buffer;
        }
        std::printf("[ GOLDEN ] wrote %zu instances to %s\n", run.count, path.c_str());
        return;
    }

    std::ifstream in(path);
    ASSERT_TRUE(in) << "cannot read " << path << " (run the tests from the repository root, or set PCST_GOLDEN_FILE)";
    std::string line;
    std::string reference_totals;
    std::vector<std::array<uint32_t, golden::kNumPruners>> reference;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (line.rfind("# total value kept", 0) == 0) reference_totals = line;
            continue;
        }
        std::array<uint32_t, golden::kNumPruners> row{};
        std::istringstream fields(line);
        for (int k = 0; k < golden::kNumPruners; ++k) fields >> std::hex >> row[k];
        ASSERT_FALSE(fields.fail()) << "malformed line in " << path << ": " << line;
        reference.push_back(row);
    }
    ASSERT_GE(reference.size(), run.count) << path << " has fewer instances than the corpus";

    size_t mismatches = 0;
    std::array<size_t, golden::kNumPruners> per_pruner{};
    std::ostringstream report;
    for (size_t i = 0; i < run.count; ++i) {
        bool reported = false;
        for (int k = 0; k < golden::kNumPruners; ++k) {
            if (run.fingerprints[i][k] == reference[i][k]) continue;
            ++per_pruner[k];
            if (!reported && mismatches < kMaxReported) {
                report << "  instance " << i << " (" << golden::make_instance(i).describe() << "): " << golden::kPrunerNames[k] << "\n";
            }
            reported = true;
        }
        if (reported) ++mismatches;
    }
    if (run.count == golden::kNumInstances) {
        std::printf("[ GOLDEN ] reference: %s\n[ GOLDEN ] current:   %s\n", reference_totals.c_str(),
                    totals_line(run.value_totals).c_str());
    }
    EXPECT_EQ(mismatches, 0u) << mismatches << " of " << run.count << " instances differ from " << path
                              << " (none " << per_pruner[0] << ", simple " << per_pruner[1] << ", gw " << per_pruner[2]
                              << ", strong " << per_pruner[3] << "); first ones:\n" << report.str()
                              << "If the change is deliberate and OutputsAreValidSubgraphs passes, regenerate the "
                                 "reference with PCST_GOLDEN_UPDATE=1 (see the top of this file).";
}
