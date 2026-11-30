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

// Monotone priority queue (radix heap, radix 256) of entries with a non-negative double `key`
// and an int32_t `id`.
//
// Contract (tests/radix_queue_test.cc): entries come out by increasing (key, id); entries with
// the same key and the same id come out in an unspecified order. The order does not depend on
// the order of the pushes: the core algorithm's results, tie-breaking included, only depend on
// the keys and ids of its events, not on how and when they were pushed.
//
// Precondition of push(): key >= the key of the last entry returned by min_key()/pop() (event
// times never go back); the id is arbitrary. peek_min_key() does not count: it does not
// reorganise the queue.
//
// The queue orders the 96-bit values (bit pattern of the key, id): non-negative doubles compare
// like their bit patterns. The entries are split in two parts:
//  * the "run": the smallest entries, in exact pop order (upcoming() exposes them, which lets
//    the caller prefetch the data of the next events);
//  * buckets for all the others: an entry sits in bucket (level, digit), where `level` is the
//    highest byte in which its value differs from `last_` (the smallest value when the run was
//    last built) and `digit` the value of that byte. Levels 0-3 are the bytes of the id (entries
//    with the same key as last_), levels 4-11 the bytes of the key. Buckets are ordered by
//    (level, digit), and every value in a bucket is larger than every value in the run.
// When the run is empty it is rebuilt from the lowest bucket: a small bucket is sorted into it
// directly, a large one is redistributed around its minimum (its entries all move to lower
// levels, so an entry moves at most 12 times; those equal to the minimum form the run). The
// following buckets are then absorbed while the run stays small. Many entries with the same key
// are thus ordered by radix passes over their ids, and runs stay small. Pushes not larger than
// the largest value of the run join it at their place (an entry with the current key and a
// smaller id than the run's comes out next); a push that would move many entries of the run
// goes to a small binary heap (`side_`) instead. The minimum of each bucket is maintained as
// entries are added, so a redistribution reads its bucket only once.
template <typename Entry>
class MonotoneRadixQueue {
  public:
    // Number of entries up to which buckets are sorted into the run instead of redistributed.
    static constexpr size_t kRunCapacity = 64;

    void clear() {
        run_.clear();
        head_ = 0;
        side_.clear();
        for (int level = 0; level < kLevels; ++level) {
            if (level_mask_ & (1u << level)) {
                for (int digit = 0; digit < kDigits; ++digit) bucket(level, digit).clear();
            }
            digit_mask_[level] = {};
        }
        level_mask_ = 0;
        last_ = Value{};
        run_max_ = Value{};
        size_ = 0;
    }

    // Empties the queue and frees its memory.
    void release() {
        *this = MonotoneRadixQueue();
    }

    [[nodiscard]] FORCE_INLINE bool empty() const noexcept { return size_ == 0; }
    [[nodiscard]] FORCE_INLINE size_t size() const noexcept { return size_; }

    FORCE_INLINE void push(const Entry& entry) {
        const Value value = value_of(entry);
        assert(value.key >= last_.key && "MonotoneRadixQueue: key smaller than the last minimum");
        assert(!(value.key >> 63) && "MonotoneRadixQueue: negative key");
        if (run_max_ < value) {
            put(value, entry);
        } else {
            insert_into_run(value, entry);
        }
        ++size_;
    }

    // Smallest key, without reorganising the queue (so that later pushes only need to be >= the
    // last popped key). Precondition: !empty().
    [[nodiscard]] FORCE_INLINE double peek_min_key() const {
        if (!run_.empty() || !side_.empty()) return run_next().key;
        const int level = lowest_level();
        const uint64_t bits = bucket_min_[level * kDigits + lowest_digit(level)].key;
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
        if (side_.empty() || (!run_.empty() && !(value_of(side_.front()) < value_of(run_[head_])))) {
            entry = run_[head_++];
            if (head_ == run_.size()) {
                run_.clear();
                head_ = 0;
            }
        } else {
            std::pop_heap(side_.begin(), side_.end(), comes_after);
            entry = side_.back();
            side_.pop_back();
        }
        --size_;
        return entry;
    }

    // The entry that pop() will return after `i` more pops (0: the next one), if it is already
    // known (in the run), otherwise nullptr. Pushes made in between can come before it, and so
    // can the entries of the side heap (rare): callers may only use it as a hint.
    [[nodiscard]] FORCE_INLINE const Entry* upcoming(size_t i) const noexcept {
        return head_ + i < run_.size() ? &run_[head_ + i] : nullptr;
    }

  private:
    static constexpr int kIdLevels = 4;
    static constexpr int kLevels = kIdLevels + 8;
    static constexpr int kDigits = 256;
    // Redistributions of at least this many entries first size their target buckets, so that
    // each grows once instead of geometrically (with a copy at every growth).
    static constexpr size_t kPresizeThreshold = 4096;
    // A push into the run moves at most this many entries; one that would move more goes to the
    // side heap.
    static constexpr size_t kMaxRunShift = 64;

    // Sort value of an entry, compared lexicographically.
    struct Value {
        uint64_t key = 0;  // bit pattern of the key
        uint32_t id = 0;   // id with its sign bit flipped: unsigned order = signed order

        [[nodiscard]] friend FORCE_INLINE bool operator<(const Value& a, const Value& b) noexcept {
            return a.key < b.key || (a.key == b.key && a.id < b.id);
        }
        [[nodiscard]] friend FORCE_INLINE bool operator==(const Value& a, const Value& b) noexcept {
            return a.key == b.key && a.id == b.id;
        }
    };

    [[nodiscard]] static FORCE_INLINE Value value_of(const Entry& entry) noexcept {
        Value value;
        // +0.0 and -0.0 must map to the same (smallest) pattern.
        if (entry.key != 0.0) std::memcpy(&value.key, &entry.key, sizeof(value.key));
        value.id = static_cast<uint32_t>(entry.id) ^ 0x80000000u;
        return value;
    }

    // Heap order of side_ (std heaps put the largest element first: this makes it the smallest).
    [[nodiscard]] static FORCE_INLINE bool comes_after(const Entry& a, const Entry& b) noexcept {
        return value_of(b) < value_of(a);
    }

    // Next entry of the run or of the side heap. Precondition: one of them is not empty.
    [[nodiscard]] FORCE_INLINE const Entry& run_next() const noexcept {
        if (side_.empty()) return run_[head_];
        if (run_.empty() || value_of(side_.front()) < value_of(run_[head_])) return side_.front();
        return run_[head_];
    }

    // The run is stored in pop order from head_ (the entries before head_ have been popped).
    // Precondition: value <= run_max_ (the entry comes out before every bucket entry).
    FORCE_INLINE void insert_into_run(const Value& value, const Entry& entry) {
        if (run_.empty() || !(value < value_of(run_.back()))) {
            run_.push_back(entry);
            return;
        }
        if (head_ > 0 && value < value_of(run_[head_])) {
            run_[--head_] = entry;  // comes out next: reuse a popped slot
            return;
        }
        const auto position = std::partition_point(run_.begin() + head_, run_.end(),
                                                   [&value](const Entry& e) { return !(value < value_of(e)); });
        if (static_cast<size_t>(run_.end() - position) <= kMaxRunShift) {
            run_.insert(position, entry);
        } else {
            side_.push_back(entry);
            std::push_heap(side_.begin(), side_.end(), comes_after);
        }
    }

    [[nodiscard]] FORCE_INLINE std::vector<Entry>& bucket(int level, int digit) noexcept {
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

    // Precondition: last < value.
    [[nodiscard]] static FORCE_INLINE int bucket_index(const Value& value, const Value& last) noexcept {
        const uint64_t key_diff = value.key ^ last.key;
        if (key_diff != 0) {
            const int byte = (63 - std::countl_zero(key_diff)) >> 3;
            return (kIdLevels + byte) * kDigits + static_cast<int>((value.key >> (8 * byte)) & 0xff);
        }
        const int byte = (31 - std::countl_zero(value.id ^ last.id)) >> 3;
        return byte * kDigits + static_cast<int>((value.id >> (8 * byte)) & 0xff);
    }

    // Adds an entry to its bucket. Precondition: last_ < value.
    FORCE_INLINE void put(const Value& value, const Entry& entry) {
        const int index = bucket_index(value, last_);
        std::vector<Entry>& target = buckets_[index];
        if (target.empty()) {
            const int level = index / kDigits;
            const int digit = index % kDigits;
            digit_mask_[level][digit >> 6] |= uint64_t{1} << (digit & 63);
            level_mask_ |= 1u << level;
            bucket_min_[index] = value;
        } else if (value < bucket_min_[index]) {
            bucket_min_[index] = value;
        }
        target.push_back(entry);
    }

    // Removes the lowest bucket from the masks and returns it (its entries stay in it).
    FORCE_INLINE std::vector<Entry>& take_lowest_bucket(Value* min_value) {
        const int level = lowest_level();
        const int digit = lowest_digit(level);
        *min_value = bucket_min_[level * kDigits + digit];
        digit_mask_[level][digit >> 6] &= ~(uint64_t{1} << (digit & 63));
        const auto& mask = digit_mask_[level];
        if (!(mask[0] | mask[1] | mask[2] | mask[3])) level_mask_ &= ~(1u << level);
        return bucket(level, digit);
    }

    // Appends the entries of a bucket to the run, sorted. Their values are all larger than the
    // values already in the run.
    void append_sorted(const std::vector<Entry>& source) {
        const size_t begin = run_.size();
        run_.insert(run_.end(), source.begin(), source.end());
        // Insertion sort (the buckets sorted here are small).
        for (size_t i = begin + 1; i < run_.size(); ++i) {
            const Entry entry = run_[i];
            const Value value = value_of(entry);
            size_t j = i;
            while (j > begin && value < value_of(run_[j - 1])) {
                run_[j] = run_[j - 1];
                --j;
            }
            run_[j] = entry;
        }
    }

    FORCE_INLINE void refill() {
        if (!run_.empty() || !side_.empty()) return;
        assert(size_ > 0);
        rebuild_run();
    }

    // Sorts the entries of an id-level bucket into the (empty) run: they all have the key of
    // last_ and the same id bytes from `level` up, so they only need sorting by the id bytes
    // below `level` (LSD radix sort, one pass per byte that is not constant).
    void sort_id_bucket_into_run(const std::vector<Entry>& source, int level) {
        const std::vector<Entry>* from = &source;
        // Entries are often pushed in id order already (bulk loading, deactivations).
        const bool sorted = std::is_sorted(source.begin(), source.end(),
                                           [](const Entry& a, const Entry& b) { return a.id < b.id; });
        for (int byte = 0; byte < (sorted ? 0 : level); ++byte) {
            const int shift = 8 * byte;
            std::array<uint32_t, kDigits> count{};
            for (const Entry& entry : *from) ++count[(static_cast<uint32_t>(entry.id) >> shift) & 0xff];
            if (count[(static_cast<uint32_t>(from->front().id) >> shift) & 0xff] == from->size()) continue;
            uint32_t offset = 0;
            for (uint32_t& c : count) {
                const uint32_t n = c;
                c = offset;
                offset += n;
            }
            std::vector<Entry>& to = (from == &scratch_) ? run_ : scratch_;
            to.resize(from->size());
            for (const Entry& entry : *from) to[count[(static_cast<uint32_t>(entry.id) >> shift) & 0xff]++] = entry;
            from = &to;
        }
        if (from != &run_) run_.assign(from->begin(), from->end());
    }

    void rebuild_run() {
        head_ = 0;
        const int level = lowest_level();
        std::vector<Entry>& source = take_lowest_bucket(&last_);
        if (level < kIdLevels) {
            sort_id_bucket_into_run(source, level);
        } else if (source.size() <= kRunCapacity) {
            append_sorted(source);
        } else {
            // Redistribution around the minimum; the entries equal to it form the run.
            if (source.size() >= kPresizeThreshold) presize_targets(source);
            for (const Entry& entry : source) {
                const Value value = value_of(entry);
                if (value == last_) run_.push_back(entry);
                else put(value, entry);
            }
        }
        source.clear();

        // Absorb the following buckets (all their values are larger) while the run stays small.
        while (level_mask_ != 0) {
            const int level = lowest_level();
            const std::vector<Entry>& next = bucket(level, lowest_digit(level));
            if (run_.size() + next.size() > kRunCapacity) break;
            Value ignored;
            std::vector<Entry>& absorbed = take_lowest_bucket(&ignored);
            append_sorted(absorbed);
            absorbed.clear();
        }
        run_max_ = value_of(run_.back());
    }

    // Grows every bucket that `source` is about to be redistributed to (around last_) to its
    // final size at once.
    void presize_targets(const std::vector<Entry>& source) {
        size_t run_count = 0;
        for (const Entry& entry : source) {
            const Value value = value_of(entry);
            if (value == last_) ++run_count;
            else ++counts_[bucket_index(value, last_)];
        }
        run_.reserve(run_count);
        for (size_t i = 0; i < counts_.size(); ++i) {
            if (counts_[i] != 0) {
                buckets_[i].reserve(buckets_[i].size() + counts_[i]);
                counts_[i] = 0;
            }
        }
    }

    std::vector<Entry> run_;
    size_t head_ = 0;          // next entry of run_
    // Pushes not larger than run_max_ join the run, the others go to the buckets: every bucket
    // value is larger than run_max_, and last_ <= run_max_.
    Value run_max_;
    std::vector<Entry> side_;  // min-heap (comes_after) of entries of the run's range
    std::vector<Entry> scratch_;  // buffer of sort_id_bucket_into_run
    // Heap-allocated (3072 vectors and their minima): the queue lives in objects that may be on
    // the stack.
    std::vector<std::vector<Entry>> buckets_ = std::vector<std::vector<Entry>>(kLevels * kDigits);
    std::vector<Value> bucket_min_ = std::vector<Value>(kLevels * kDigits);  // valid while non-empty
    // Bucket sizes counted by presize_targets (all zero in between).
    std::vector<uint32_t> counts_ = std::vector<uint32_t>(kLevels * kDigits);
    std::array<std::array<uint64_t, 4>, kLevels> digit_mask_{};
    uint32_t level_mask_ = 0;
    Value last_;
    size_t size_ = 0;
};

}
