// Contract of MonotoneRadixQueue, checked against a reference binary heap: elements come out by
// increasing key; equal keys come out last pushed first (first pushed first with kFifo). The
// core algorithm's results (tie-breaking included) depend on exactly this order, so any change
// of the queue's implementation must keep it.

#include "pcst_fast/datastructures/radix_queue.h"
#include "pcst_fast/pcst_core_internals.h"

#include <cmath>
#include <cstdint>
#include <queue>
#include <random>
#include <vector>

#include "gtest/gtest.h"

using namespace cluster_approx;

namespace {

template <bool kFifo>
class ReferenceQueue {
  public:
    void push(const EventEntry& entry) { heap_.push(Item{entry.key == 0.0 ? 0.0 : entry.key, sequence_++, entry}); }
    [[nodiscard]] bool empty() const { return heap_.empty(); }
    [[nodiscard]] size_t size() const { return heap_.size(); }
    [[nodiscard]] double min_key() const { return heap_.top().key; }
    EventEntry pop() {
        const EventEntry entry = heap_.top().entry;
        heap_.pop();
        return entry;
    }

  private:
    struct Item {
        double key;
        uint64_t sequence;
        EventEntry entry;
    };
    struct LowerPriority {
        bool operator()(const Item& a, const Item& b) const {
            if (a.key != b.key) return a.key > b.key;
            return kFifo ? a.sequence > b.sequence : a.sequence < b.sequence;
        }
    };
    std::priority_queue<Item, std::vector<Item>, LowerPriority> heap_;
    uint64_t sequence_ = 0;
};

// Random interleaving of pushes, pops and minimum queries, with many exact ties, keys spread
// over many binary orders of magnitude, zeros and repeated clears.
template <bool kFifo>
void RunRandomized(uint64_t seed, int initial_pushes = 0) {
    std::mt19937_64 rng(seed);
    MonotoneRadixQueue<EventEntry, kFifo> queue;
    ReferenceQueue<kFifo> reference;
    double floor = 0.0;  // last key returned by pop() / min_key(): pushes must not go below it
    int32_t next_id = 0;
    auto random_key = [&]() {
        switch (rng() % 6) {
        case 0: return floor;                                                      // tie with the minimum
        case 1: return floor + static_cast<double>(rng() % 4);                     // small integer steps
        case 2: return floor + static_cast<double>(rng() % 1000) / 1024.0;         // dyadic fractions
        case 3: return floor + std::ldexp(static_cast<double>(rng() % 1000 + 1), static_cast<int>(rng() % 60) - 30);
        case 4: return floor * (1.0 + static_cast<double>(rng() % 1000) * 1e-12);  // near ties
        default: return floor + static_cast<double>(rng() >> 11) * 0x1.0p-53 * 100.0;
        }
    };
    for (int k = 0; k < initial_pushes; ++k) {
        // Bulk loading, as the core does: long runs of equal keys and large buckets.
        const double key = (rng() % 4 == 0) ? 0.0 : static_cast<double>(rng() % 64) * 0.5 + static_cast<double>(rng() >> 11) * 0x1.0p-53 * ((rng() % 2) ? 1.0 : 0.0);
        const EventEntry entry{key, next_id++, static_cast<uint32_t>(rng())};
        queue.push(entry);
        reference.push(entry);
    }
    for (int step = 0; step < 20000; ++step) {
        const uint64_t action = rng() % 100;
        if (action < 55 || reference.empty()) {
            const EventEntry entry{random_key(), next_id++, static_cast<uint32_t>(rng())};
            queue.push(entry);
            reference.push(entry);
        } else if (action < 90) {
            const EventEntry expected = reference.pop();
            const EventEntry actual = queue.pop();
            ASSERT_EQ(actual.id, expected.id) << "seed " << seed << ", step " << step;
            ASSERT_EQ(actual.key, expected.key);
            ASSERT_EQ(actual.version, expected.version);
            floor = actual.key;
        } else if (action < 95) {
            ASSERT_EQ(queue.peek_min_key(), reference.min_key()) << "seed " << seed << ", step " << step;
        } else if (action < 99) {
            const double key = queue.min_key();
            ASSERT_EQ(key, reference.min_key()) << "seed " << seed << ", step " << step;
            floor = key;
        } else {
            // Drain and clear: the queue must be reusable.
            while (!reference.empty()) {
                ASSERT_EQ(queue.pop().id, reference.pop().id);
            }
            queue.clear();
            floor = 0.0;
        }
        ASSERT_EQ(queue.size(), reference.size());
        ASSERT_EQ(queue.empty(), reference.empty());
    }
    while (!reference.empty()) {
        ASSERT_EQ(queue.pop().id, reference.pop().id) << "seed " << seed;
    }
}

}  // namespace

TEST(RadixQueueTest, EqualKeysComeOutLastPushedFirst) {
    MonotoneRadixQueue<EventEntry> queue;
    queue.push({2.0, 0, 0});
    queue.push({1.0, 1, 0});
    queue.push({2.0, 2, 0});
    queue.push({1.0, 3, 0});
    EXPECT_EQ(queue.pop().id, 3);
    queue.push({1.0, 4, 0});  // pushed after the first pop, same key as the minimum
    EXPECT_EQ(queue.pop().id, 4);
    EXPECT_EQ(queue.pop().id, 1);
    EXPECT_EQ(queue.pop().id, 2);
    EXPECT_EQ(queue.pop().id, 0);
    EXPECT_TRUE(queue.empty());
}

TEST(RadixQueueTest, EqualKeysComeOutFirstPushedFirstInFifoMode) {
    MonotoneRadixQueue<EventEntry, true> queue;
    queue.push({2.0, 0, 0});
    queue.push({1.0, 1, 0});
    queue.push({2.0, 2, 0});
    queue.push({1.0, 3, 0});
    EXPECT_EQ(queue.pop().id, 1);
    queue.push({1.0, 4, 0});
    EXPECT_EQ(queue.pop().id, 3);
    EXPECT_EQ(queue.pop().id, 4);
    EXPECT_EQ(queue.pop().id, 0);
    EXPECT_EQ(queue.pop().id, 2);
    EXPECT_TRUE(queue.empty());
}

TEST(RadixQueueTest, PeekDoesNotReorganise) {
    // peek_min_key() must not raise the floor of later pushes (the core peeks at the
    // deactivation queue and may push smaller keys afterwards).
    MonotoneRadixQueue<EventEntry, true> queue;
    queue.push({5.0, 0, 0});
    EXPECT_EQ(queue.peek_min_key(), 5.0);
    queue.push({3.0, 1, 0});
    EXPECT_EQ(queue.peek_min_key(), 3.0);
    EXPECT_EQ(queue.pop().id, 1);
    EXPECT_EQ(queue.pop().id, 0);
}

TEST(RadixQueueTest, MatchesReferenceLifo) {
    for (uint64_t seed = 1; seed <= 60; ++seed) RunRandomized<false>(seed);
}

TEST(RadixQueueTest, MatchesReferenceFifo) {
    for (uint64_t seed = 1; seed <= 60; ++seed) RunRandomized<true>(seed);
}

TEST(RadixQueueTest, MatchesReferenceAfterBulkLoadingLifo) {
    for (uint64_t seed = 1; seed <= 6; ++seed) RunRandomized<false>(seed, 50000);
}

TEST(RadixQueueTest, MatchesReferenceAfterBulkLoadingFifo) {
    for (uint64_t seed = 1; seed <= 6; ++seed) RunRandomized<true>(seed, 50000);
}
