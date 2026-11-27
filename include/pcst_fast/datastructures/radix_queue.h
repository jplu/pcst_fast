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
// Precondition of push(): key >= the key of the last element returned by min_key()/pop()
// (event times never go back). peek_min_key() does not count: it does not reorganise the queue.
//
// Non-negative doubles compare like their bit patterns. An element whose key equals the last
// minimum sits in the "front" bucket; any other element sits in bucket (level, digit), where
// `level` is the highest byte in which its key differs from the last minimum and `digit` the
// value of that byte. Buckets are ordered by (level, digit). When the front bucket is empty the
// lowest non-empty bucket is redistributed around its minimum: its elements all move to lower
// levels, so an element moves at most 8 times. All accesses are sequential.
//
// Order of equal keys: with kFifo, first pushed first (redistributions preserve the relative
// order of elements); otherwise last pushed first.
template <typename Entry, bool kFifo = false>
class MonotoneRadixQueue {
  public:
    void clear() {
        front_.clear();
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
        peek_cache_ = kNoCache;
    }

    [[nodiscard]] FORCE_INLINE bool empty() const noexcept { return size_ == 0; }
    [[nodiscard]] FORCE_INLINE size_t size() const noexcept { return size_; }

    FORCE_INLINE void push(const Entry& entry) {
        const uint64_t bits = key_bits(entry.key);
        assert(bits >= last_ && "MonotoneRadixQueue: key smaller than the last minimum");
        assert(!(bits >> 63) && "MonotoneRadixQueue: negative key");
        put(bits, entry);
        ++size_;
        if (peek_cache_ != kNoCache && bits < peek_cache_) peek_cache_ = bits;
    }

    // Smallest key, without reorganising the queue (so that later pushes only need to be >= the
    // last popped key). Precondition: !empty().
    [[nodiscard]] FORCE_INLINE double peek_min_key() const {
        if (!front_empty()) return front().key;
        if (peek_cache_ == kNoCache) {
            const std::vector<Entry>& lowest = lowest_bucket();
            uint64_t m = key_bits(lowest[0].key);
            for (const Entry& entry : lowest) m = std::min(m, key_bits(entry.key));
            peek_cache_ = m;
        }
        double key;
        std::memcpy(&key, &peek_cache_, sizeof(key));
        return key;
    }

    // Precondition: !empty().
    [[nodiscard]] FORCE_INLINE double min_key() {
        refill();
        return front().key;
    }

    // Precondition: !empty().
    FORCE_INLINE Entry pop() {
        refill();
        Entry entry;
        if constexpr (kFifo) {
            entry = front_[head_++];
            if (head_ == front_.size()) {
                front_.clear();
                head_ = 0;
            }
        } else {
            entry = front_.back();
            front_.pop_back();
        }
        --size_;
        return entry;
    }

    // Calls f(entry) on (up to `max_count`) elements that are likely to be popped next, without
    // modifying the queue: the rest of the front bucket, then the lowest bucket if it is small.
    // Used for prefetching only (the lowest bucket is not sorted).
    template <typename F>
    FORCE_INLINE void for_each_upcoming(size_t max_count, F&& f) const {
        size_t n = 0;
        if constexpr (kFifo) {
            for (size_t i = head_; i < front_.size() && n < max_count; ++i, ++n) f(front_[i]);
        } else {
            for (size_t i = front_.size(); i-- > 0 && n < max_count; ++n) f(front_[i]);
        }
        if (n >= max_count || level_mask_ == 0) return;
        const std::vector<Entry>& next = lowest_bucket();
        if (next.size() > max_count - n) return;
        for (const Entry& entry : next) f(entry);
    }

  private:
    static constexpr int kLevels = 8;
    static constexpr int kDigits = 256;
    static constexpr uint64_t kNoCache = ~uint64_t{0};

    [[nodiscard]] static FORCE_INLINE uint64_t key_bits(double key) noexcept {
        // +0.0 and -0.0 must map to the same (smallest) pattern.
        if (key == 0.0) return 0;
        uint64_t bits;
        std::memcpy(&bits, &key, sizeof(bits));
        return bits;
    }

    [[nodiscard]] FORCE_INLINE bool front_empty() const noexcept {
        return front_.empty();  // (in FIFO mode a fully consumed front bucket is cleared)
    }

    [[nodiscard]] FORCE_INLINE const Entry& front() const noexcept {
        if constexpr (kFifo) return front_[head_];
        else return front_.back();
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

    [[nodiscard]] FORCE_INLINE const std::vector<Entry>& lowest_bucket() const noexcept {
        const int level = lowest_level();
        return bucket(level, lowest_digit(level));
    }

    FORCE_INLINE void put(uint64_t bits, const Entry& entry) {
        if (bits == last_) {
            front_.push_back(entry);
            return;
        }
        const int level = (63 - std::countl_zero(bits ^ last_)) >> 3;
        const int digit = static_cast<int>((bits >> (8 * level)) & 0xff);
        std::vector<Entry>& target = bucket(level, digit);
        if (target.empty()) {
            digit_mask_[level][digit >> 6] |= uint64_t{1} << (digit & 63);
            level_mask_ |= 1u << level;
        }
        target.push_back(entry);
    }

    FORCE_INLINE void refill() {
        if (!front_empty()) return;
        assert(size_ > 0);
        peek_cache_ = kNoCache;
        const int level = lowest_level();
        const int digit = lowest_digit(level);
        std::vector<Entry>& source = bucket(level, digit);

        uint64_t new_last = key_bits(source[0].key);
        for (const Entry& entry : source) new_last = std::min(new_last, key_bits(entry.key));
        last_ = new_last;

        // Unregister the bucket first: its elements all go to lower levels (or the front).
        digit_mask_[level][digit >> 6] &= ~(uint64_t{1} << (digit & 63));
        const auto& mask = digit_mask_[level];
        if (!(mask[0] | mask[1] | mask[2] | mask[3])) level_mask_ &= ~(1u << level);

        for (const Entry& entry : source) put(key_bits(entry.key), entry);
        source.clear();
    }

    std::vector<Entry> front_;
    size_t head_ = 0;  // FIFO mode: next element of front_
    // Heap-allocated (2048 vectors): the queue lives in objects that may be on the stack.
    std::vector<std::vector<Entry>> buckets_ = std::vector<std::vector<Entry>>(kLevels * kDigits);
    std::array<std::array<uint64_t, 4>, kLevels> digit_mask_{};
    uint32_t level_mask_ = 0;
    uint64_t last_ = 0;
    size_t size_ = 0;
    mutable uint64_t peek_cache_ = kNoCache;  // minimum key bits while the front bucket is empty
};

}
