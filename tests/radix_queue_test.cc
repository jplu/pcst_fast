// Contract of MonotoneRadixQueue, checked against a reference binary heap: entries come out by
// increasing (key, id), whatever the order of the pushes. The core algorithm's results
// (tie-breaking included) depend on exactly this order, so any change of the queue's
// implementation must keep it.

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

class ReferenceQueue {
  public:
    void push(const EventEntry& entry) { heap_.push(entry); }
    [[nodiscard]] bool empty() const { return heap_.empty(); }
    [[nodiscard]] size_t size() const { return heap_.size(); }
    [[nodiscard]] double min_key() const { return heap_.top().key; }
    EventEntry pop() {
        const EventEntry entry = heap_.top();
        heap_.pop();
        return entry;
    }

  private:
    struct LowerPriority {
        bool operator()(const EventEntry& a, const EventEntry& b) const {
            if (a.key != b.key) return a.key > b.key;  // +0.0 == -0.0
            return a.id > b.id;
        }
    };
    std::priority_queue<EventEntry, std::vector<EventEntry>, LowerPriority> heap_;
};

// Distinct ids in a scrambled order: multiplication by an odd constant is a bijection modulo 2^31.
int32_t scrambled_id(uint32_t counter) {
    return static_cast<int32_t>((counter * 2654435761u) & 0x7fffffffu);
}

// Random interleaving of pushes, pops and minimum queries, with many exact ties, keys spread
// over many binary orders of magnitude, zeros and repeated clears. `initial_pushes` entries are
// loaded first (large buckets and long runs of equal keys); `tie_bias` is the percentage of the
// pushes whose key is the current minimum (pushes among a run of equal keys).
void RunRandomized(uint64_t seed, int initial_pushes = 0, int tie_bias = 0) {
    std::mt19937_64 rng(seed);
    MonotoneRadixQueue<EventEntry> queue;
    ReferenceQueue reference;
    double floor = 0.0;  // last key returned by pop() / min_key(): pushes must not go below it
    uint32_t counter = 0;
    auto random_key = [&]() {
        if (static_cast<int>(rng() % 100) < tie_bias) return floor;
        switch (rng() % 7) {
        case 0: return floor;                                                      // tie with the minimum
        case 1: return floor + static_cast<double>(rng() % 4);                     // small integer steps
        case 2: return floor + static_cast<double>(rng() % 1000) / 1024.0;         // dyadic fractions
        case 3: return floor + std::ldexp(static_cast<double>(rng() % 1000 + 1), static_cast<int>(rng() % 60) - 30);
        case 4: return floor * (1.0 + static_cast<double>(rng() % 1000) * 1e-12);  // near ties
        case 5: return floor == 0.0 ? -0.0 : floor;                                // -0.0 is the smallest key too
        default: return floor + static_cast<double>(rng() >> 11) * 0x1.0p-53 * 100.0;
        }
    };
    for (int k = 0; k < initial_pushes; ++k) {
        // Bulk loading, as the core does: long runs of equal keys and large buckets.
        const double key = (rng() % 4 == 0) ? 0.0 : static_cast<double>(rng() % 64) * 0.5 + static_cast<double>(rng() >> 11) * 0x1.0p-53 * ((rng() % 2) ? 1.0 : 0.0);
        const EventEntry entry{key, scrambled_id(counter++), static_cast<uint32_t>(rng())};
        queue.push(entry);
        reference.push(entry);
    }
    for (int step = 0; step < 20000; ++step) {
        const uint64_t action = rng() % 100;
        if (action < 55 || reference.empty()) {
            const EventEntry entry{random_key(), scrambled_id(counter++), static_cast<uint32_t>(rng())};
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

TEST(RadixQueueTest, EqualKeysComeOutByIdWhateverThePushOrder) {
    MonotoneRadixQueue<EventEntry> queue;
    queue.push({2.0, 7, 0});
    queue.push({1.0, 5, 0});
    queue.push({2.0, 3, 0});
    queue.push({1.0, 9, 0});
    queue.push({1.0, 1, 0});
    EXPECT_EQ(queue.pop().id, 1);
    queue.push({1.0, 4, 0});  // pushed after the first pop, same key as the minimum
    queue.push({1.0, 0, 0});  // smaller id than every remaining entry: comes out next
    EXPECT_EQ(queue.pop().id, 0);
    EXPECT_EQ(queue.pop().id, 4);
    EXPECT_EQ(queue.pop().id, 5);
    EXPECT_EQ(queue.pop().id, 9);
    EXPECT_EQ(queue.pop().id, 3);
    EXPECT_EQ(queue.pop().id, 7);
    EXPECT_TRUE(queue.empty());
}

TEST(RadixQueueTest, PeekDoesNotReorganise) {
    // peek_min_key() must not raise the floor of later pushes (the core peeks at the
    // deactivation queue and may push smaller keys afterwards).
    MonotoneRadixQueue<EventEntry> queue;
    queue.push({5.0, 0, 0});
    EXPECT_EQ(queue.peek_min_key(), 5.0);
    queue.push({3.0, 1, 0});
    EXPECT_EQ(queue.peek_min_key(), 3.0);
    EXPECT_EQ(queue.pop().id, 1);
    EXPECT_EQ(queue.pop().id, 0);
}

// Many entries with the same key (bulk loading), popped while entries with the same key and
// random ids keep arriving (before, among or after the ones already sorted).
TEST(RadixQueueTest, ManyEqualKeysWithInterleavedPushes) {
    std::mt19937_64 rng(3);
    MonotoneRadixQueue<EventEntry> queue;
    ReferenceQueue reference;
    uint32_t counter = 0;
    auto push = [&](double key) {
        const EventEntry entry{key, scrambled_id(counter++), 0};
        queue.push(entry);
        reference.push(entry);
    };
    for (int k = 0; k < 20000; ++k) push(k % 2 ? 1.0 : 2.0);
    for (int step = 0; step < 30000 && !reference.empty(); ++step) {
        if (rng() % 3 == 0) {
            push(reference.min_key());
        } else {
            ASSERT_EQ(queue.pop().id, reference.pop().id) << "step " << step;
        }
        if (!reference.empty()) {
            ASSERT_EQ(queue.peek_min_key(), reference.min_key());
        }
    }
    while (!reference.empty()) ASSERT_EQ(queue.pop().id, reference.pop().id);
    EXPECT_TRUE(queue.empty());
}

// Bursts of pushes that all belong inside the current run: the run grows past the size up to
// which it is shifted, and the later pushes go to the side heap.
TEST(RadixQueueTest, BurstsOfPushesInsideTheRun) {
    std::mt19937_64 rng(5);
    MonotoneRadixQueue<EventEntry> queue;
    ReferenceQueue reference;
    auto push = [&](double key, int32_t id) {
        const EventEntry entry{key, id, 0};
        queue.push(entry);
        reference.push(entry);
    };
    for (int round = 0; round < 20; ++round) {
        const double key = 1.0 + round;
        // 64 entries with widely spaced ids form the next run...
        for (int32_t k = 0; k < 64; ++k) push(key, 1000 * k);
        push(key + 0.5, 0);
        ASSERT_EQ(queue.min_key(), reference.min_key());
        // ... then entries with ids between them arrive before most of it is popped.
        for (int k = 0; k < 2000; ++k) {
            if (rng() % 8 == 0) {
                ASSERT_EQ(queue.pop().id, reference.pop().id) << "round " << round << ", step " << k;
            } else {
                push(reference.min_key(), static_cast<int32_t>(rng() % 63000));
            }
        }
        while (!reference.empty()) ASSERT_EQ(queue.pop().id, reference.pop().id) << "round " << round;
        ASSERT_TRUE(queue.empty());
    }
}

TEST(RadixQueueTest, MatchesReference) {
    for (uint64_t seed = 1; seed <= 60; ++seed) RunRandomized(seed);
}

TEST(RadixQueueTest, MatchesReferenceWithManyTies) {
    for (uint64_t seed = 1; seed <= 30; ++seed) RunRandomized(seed, 0, 40);
}

TEST(RadixQueueTest, MatchesReferenceAfterBulkLoading) {
    for (uint64_t seed = 1; seed <= 6; ++seed) RunRandomized(seed, 50000);
    for (uint64_t seed = 7; seed <= 9; ++seed) RunRandomized(seed, 50000, 40);
}
