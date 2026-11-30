#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <vector>

#include "pcst_fast/pcst_types.h"

namespace cluster_approx {

// Monotone priority queue (radix heap, radix 256) on non-negative double keys.
//
// Contract (tests/radix_queue_test.cc): elements come out by increasing key; equal keys come out
// last pushed first, or first pushed first with kFifo. The core algorithm's results, tie-breaking
// included, depend on exactly this order.
//
// Precondition of push(): key >= the key of the last element returned by min_key()/pop()
// (event times never go back). peek_min_key() does not count: it does not reorganise the queue.
//
// Non-negative doubles compare like their bit patterns. The elements are split in two parts:
//  * the "run": the smallest elements, kept in exact pop order (upcoming() exposes them, which
//    lets the caller prefetch the data of the next events);
//  * buckets for all the others: an element sits in bucket (level, digit), where `level` is the
//    highest byte in which its key differs from `last_` (the smallest key when the run was last
//    built) and `digit` the value of that byte. Buckets are ordered by (level, digit), and every
//    key in a bucket is larger than every key in the run.
// When the run is empty it is rebuilt from the lowest bucket: a small bucket is sorted into it
// directly, a large one is redistributed around its minimum (its elements all move to lower
// levels, so an element moves at most 8 times; those equal to the minimum form the run). The
// following buckets are then absorbed while the run stays small. Pushes smaller than the largest
// key of the run are inserted into it at their place. The minimum of each bucket is maintained as
// elements are added, so a redistribution reads its bucket only once.
template <typename Entry, bool kFifo = false>
class MonotoneRadixQueue {
  public:
    // Number of elements up to which buckets are sorted into the run instead of redistributed.
    static constexpr size_t kRunCapacity = 64;

    void clear() {
        run_.clear();
        head_ = 0;
        for (int level = 0; level < kLevels; ++level) {
            if (level_mask_ & (1u << level)) {
                for (int digit = 0; digit < kDigits; ++digit) bucket(level, digit).clear();
            }
            digit_mask_[level] = {};
        }
        level_mask_ = 0;
        last_ = 0;
        size_ = 0;
    }

    // Empties the queue and frees its memory.
    void release() {
        *this = MonotoneRadixQueue();
    }

    [[nodiscard]] FORCE_INLINE bool empty() const noexcept { return size_ == 0; }
    [[nodiscard]] FORCE_INLINE size_t size() const noexcept { return size_; }

    FORCE_INLINE void push(const Entry& entry) {
        const uint64_t bits = key_bits(entry.key);
        assert(bits >= last_ && "MonotoneRadixQueue: key smaller than the last minimum");
        assert(!(bits >> 63) && "MonotoneRadixQueue: negative key");
        if (run_empty() ? bits == last_ : bits <= key_bits(run_largest().key)) {
            insert_into_run(bits, entry);
        } else {
            put(bits, entry);
        }
        ++size_;
    }

    // Smallest key, without reorganising the queue (so that later pushes only need to be >= the
    // last popped key). Precondition: !empty().
    [[nodiscard]] FORCE_INLINE double peek_min_key() const {
        if (!run_empty()) return run_next().key;
        const int level = lowest_level();
        const uint64_t bits = bucket_min_[level * kDigits + lowest_digit(level)];
        double key;
        std::memcpy(&key, &bits, sizeof(key));
        return key;
    }

    // Precondition: !empty().
    [[nodiscard]] FORCE_INLINE double min_key() {
        refill();
        return run_next().key;
    }

    // Precondition: !empty().
    FORCE_INLINE Entry pop() {
        refill();
        Entry entry;
        if constexpr (kFifo) {
            entry = run_[head_++];
            if (head_ == run_.size()) {
                run_.clear();
                head_ = 0;
            }
        } else {
            entry = run_.back();
            run_.pop_back();
        }
        --size_;
        return entry;
    }

    // The element that pop() will return after `i` more pops (0: the next one), if it is already
    // known (in the run), otherwise nullptr. Pushes made in between can come before it.
    [[nodiscard]] FORCE_INLINE const Entry* upcoming(size_t i) const noexcept {
        if constexpr (kFifo) {
            return head_ + i < run_.size() ? &run_[head_ + i] : nullptr;
        } else {
            return i < run_.size() ? &run_[run_.size() - 1 - i] : nullptr;
        }
    }

  private:
    static constexpr int kLevels = 8;
    static constexpr int kDigits = 256;
    // Redistributions of at least this many elements first size their target buckets, so that
    // each grows once instead of geometrically (with a copy at every growth).
    static constexpr size_t kPresizeThreshold = 4096;

    [[nodiscard]] static FORCE_INLINE uint64_t key_bits(double key) noexcept {
        // +0.0 and -0.0 must map to the same (smallest) pattern.
        if (key == 0.0) return 0;
        uint64_t bits;
        std::memcpy(&bits, &key, sizeof(bits));
        return bits;
    }

    // The run is stored so that the usual insertions (equal keys, or keys larger than most of the
    // run) are at the cheap end: in reverse pop order without kFifo (the next element is at the
    // back), in pop order with kFifo (the next element is at head_).
    [[nodiscard]] FORCE_INLINE bool run_empty() const noexcept {
        if constexpr (kFifo) return head_ == run_.size();
        else return run_.empty();
    }
    [[nodiscard]] FORCE_INLINE const Entry& run_next() const noexcept {
        if constexpr (kFifo) return run_[head_];
        else return run_.back();
    }
    [[nodiscard]] FORCE_INLINE const Entry& run_largest() const noexcept {
        if constexpr (kFifo) return run_.back();
        else return run_.front();
    }

    // Inserts after the elements that must come out first: smaller keys, and equal keys pushed
    // earlier with kFifo; before equal keys pushed earlier without it.
    FORCE_INLINE void insert_into_run(uint64_t bits, const Entry& entry) {
        if constexpr (kFifo) {
            if (run_.empty() || key_bits(run_.back().key) <= bits) {
                run_.push_back(entry);
                return;
            }
            const auto position = std::partition_point(run_.begin() + head_, run_.end(),
                                                       [bits](const Entry& e) { return key_bits(e.key) <= bits; });
            run_.insert(position, entry);
        } else {
            if (run_.empty() || key_bits(run_.back().key) >= bits) {
                run_.push_back(entry);
                return;
            }
            const auto position = std::partition_point(run_.begin(), run_.end(),
                                                       [bits](const Entry& e) { return key_bits(e.key) >= bits; });
            run_.insert(position, entry);
        }
    }

    [[nodiscard]] FORCE_INLINE std::vector<Entry>& bucket(int level, int digit) noexcept {
        return buckets_[level * kDigits + digit];
    }
    [[nodiscard]] FORCE_INLINE const std::vector<Entry>& bucket(int level, int digit) const noexcept {
        return buckets_[level * kDigits + digit];
    }

    [[nodiscard]] FORCE_INLINE int lowest_level() const noexcept {
        return std::countr_zero(level_mask_);
    }

    [[nodiscard]] FORCE_INLINE int lowest_digit(int level) const noexcept {
        const auto& mask = digit_mask_[level];
        for (int w = 0; w < 3; ++w) {
            if (mask[w]) return 64 * w + std::countr_zero(mask[w]);
        }
        return 192 + std::countr_zero(mask[3]);
    }

    [[nodiscard]] static FORCE_INLINE int bucket_index(uint64_t bits, uint64_t last) noexcept {
        const int level = (63 - std::countl_zero(bits ^ last)) >> 3;
        return level * kDigits + static_cast<int>((bits >> (8 * level)) & 0xff);
    }

    // Adds an element to its bucket. Precondition: bits > last_.
    FORCE_INLINE void put(uint64_t bits, const Entry& entry) {
        const int index = bucket_index(bits, last_);
        std::vector<Entry>& target = buckets_[index];
        if (target.empty()) {
            const int level = index / kDigits;
            const int digit = index % kDigits;
            digit_mask_[level][digit >> 6] |= uint64_t{1} << (digit & 63);
            level_mask_ |= 1u << level;
            bucket_min_[index] = bits;
        } else if (bits < bucket_min_[index]) {
            bucket_min_[index] = bits;
        }
        target.push_back(entry);
    }

    // Removes the lowest bucket from the masks and returns it (its elements stay in it).
    FORCE_INLINE std::vector<Entry>& take_lowest_bucket(uint64_t* min_bits) {
        const int level = lowest_level();
        const int digit = lowest_digit(level);
        *min_bits = bucket_min_[level * kDigits + digit];
        digit_mask_[level][digit >> 6] &= ~(uint64_t{1} << (digit & 63));
        const auto& mask = digit_mask_[level];
        if (!(mask[0] | mask[1] | mask[2] | mask[3])) level_mask_ &= ~(1u << level);
        return bucket(level, digit);
    }

    // Appends the elements of a bucket to staging_ in pop order. Their keys are all larger than
    // the keys already staged. Within a bucket, elements with equal keys are in push order (an
    // element only ever joins the end of a bucket, and an earlier one is always in the same
    // bucket or in one redistributed into it before the later one is pushed).
    void stage_sorted(const std::vector<Entry>& source) {
        const size_t begin = staging_.size();
        if constexpr (kFifo) staging_.insert(staging_.end(), source.begin(), source.end());
        else staging_.insert(staging_.end(), source.rbegin(), source.rend());
        // Stable insertion sort by key (the buckets sorted here are small).
        for (size_t i = begin + 1; i < staging_.size(); ++i) {
            const Entry entry = staging_[i];
            const uint64_t bits = key_bits(entry.key);
            size_t j = i;
            while (j > begin && key_bits(staging_[j - 1].key) > bits) {
                staging_[j] = staging_[j - 1];
                --j;
            }
            staging_[j] = entry;
        }
    }

    FORCE_INLINE void refill() {
        if (!run_empty()) return;
        assert(size_ > 0);
        rebuild_run();
    }

    void rebuild_run() {
        run_.clear();
        head_ = 0;
        staging_.clear();  // the new run, in pop order
        uint64_t min_bits;
        std::vector<Entry>& source = take_lowest_bucket(&min_bits);
        last_ = min_bits;
        if (source.size() <= kRunCapacity) {
            stage_sorted(source);
        } else {
            // Redistribution around the minimum; the elements equal to it form the run.
            if (source.size() >= kPresizeThreshold) presize_targets(source);
            for (const Entry& entry : source) {
                const uint64_t bits = key_bits(entry.key);
                if (bits == last_) staging_.push_back(entry);
                else put(bits, entry);
            }
            if constexpr (!kFifo) std::reverse(staging_.begin(), staging_.end());  // last pushed first
        }
        source.clear();

        // Absorb the following buckets (all their keys are larger) while the run stays small.
        while (level_mask_ != 0) {
            const int level = lowest_level();
            const std::vector<Entry>& next = bucket(level, lowest_digit(level));
            if (staging_.size() + next.size() > kRunCapacity) break;
            uint64_t ignored;
            std::vector<Entry>& absorbed = take_lowest_bucket(&ignored);
            stage_sorted(absorbed);
            absorbed.clear();
        }

        if constexpr (kFifo) run_.assign(staging_.begin(), staging_.end());
        else run_.assign(staging_.rbegin(), staging_.rend());
    }

    // Grows every bucket that `source` is about to be redistributed to (around last_) to its
    // final size at once.
    void presize_targets(const std::vector<Entry>& source) {
        size_t run_count = 0;
        for (const Entry& entry : source) {
            const uint64_t bits = key_bits(entry.key);
            if (bits == last_) ++run_count;
            else ++counts_[bucket_index(bits, last_)];
        }
        staging_.reserve(run_count);
        for (size_t i = 0; i < counts_.size(); ++i) {
            if (counts_[i] != 0) {
                buckets_[i].reserve(buckets_[i].size() + counts_[i]);
                counts_[i] = 0;
            }
        }
    }

    std::vector<Entry> run_;
    size_t head_ = 0;  // kFifo: next element of run_
    std::vector<Entry> staging_;
    // Heap-allocated (2048 vectors and their minima): the queue lives in objects that may be on
    // the stack.
    std::vector<std::vector<Entry>> buckets_ = std::vector<std::vector<Entry>>(kLevels * kDigits);
    std::vector<uint64_t> bucket_min_ = std::vector<uint64_t>(kLevels * kDigits);  // valid while non-empty
    // Bucket sizes counted by presize_targets (all zero in between).
    std::vector<uint32_t> counts_ = std::vector<uint32_t>(kLevels * kDigits);
    std::array<std::array<uint64_t, 4>, kLevels> digit_mask_{};
    uint32_t level_mask_ = 0;
    uint64_t last_ = 0;
    size_t size_ = 0;
};

}
