#pragma once

#include <vector>
#include <utility>
#include <optional>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include "pcst_fast/pcst_types.h"
#include "pcst_fast/datastructures/huge_page_allocator.h"

namespace cluster_approx {

// Indexed 4-ary min-heap with O(log N) update/delete by index.
//
// Layout: elements are 16 bytes and the storage is shifted by kPad slots on a 64-byte aligned
// buffer, so that the 4 children of any node (4i+1 .. 4i+4) sit on exactly one cache line.
// On equal values the element found first wins (sift loops use strict comparisons), which
// makes the order of equal elements a deterministic function of the operation sequence.
template <typename ValueType, typename IndexType>
class PriorityQueue {
public:
    struct Element {
        ValueType value;
        IndexType index;
    };

    PriorityQueue() = default;

    void reserve(size_t max_elements, size_t max_index) {
        storage_.resize(max_elements + kPad);
        heap_ = storage_.data() + kPad;
        size_ = 0;
        pos_.assign(max_index, -1);
    }

    [[nodiscard]] FORCE_INLINE bool is_empty() const noexcept {
        return size_ == 0;
    }

    [[nodiscard]] FORCE_INLINE size_t size() const noexcept {
        return static_cast<size_t>(size_);
    }

    // Precondition: !is_empty().
    [[nodiscard]] FORCE_INLINE ValueType min_value() const noexcept {
        assert(size_ > 0);
        return heap_[0].value;
    }

    // Precondition: !is_empty().
    [[nodiscard]] FORCE_INLINE IndexType min_index() const noexcept {
        assert(size_ > 0);
        return heap_[0].index;
    }

    // Index of the second smallest element (the smallest child of the root), or -1 if size < 2.
    // Used only as a prediction of the next minimum, ties are irrelevant.
    [[nodiscard]] FORCE_INLINE IndexType second_min_index() const noexcept {
        const int32_t n = size_;
        if (n < 2) return static_cast<IndexType>(-1);
        int32_t best = 1;
        const int32_t limit = std::min<int32_t>(5, n);
        for (int32_t c = 2; c < limit; ++c) {
            if (heap_[c].value < heap_[best].value) best = c;
        }
        return heap_[best].index;
    }

    [[nodiscard]] FORCE_INLINE std::optional<std::pair<ValueType, IndexType>> get_min() const {
        if (size_ == 0) return std::nullopt;
        return std::make_pair(heap_[0].value, heap_[0].index);
    }

    FORCE_INLINE std::optional<std::pair<ValueType, IndexType>> delete_min() {
        if (size_ == 0) return std::nullopt;

        const Element min_elem = heap_[0];
        pos_[min_elem.index] = -1;

        if (size_ > 1) {
            heap_[0] = heap_[--size_];
            pos_[heap_[0].index] = 0;
            sift_down(0);
        } else {
            --size_;
        }
        return std::make_pair(min_elem.value, min_elem.index);
    }

    // Appends without restoring the heap property; call build_heap() afterwards.
    FORCE_INLINE void push_back_fast(ValueType value, IndexType index) {
        ensure_capacity(index);
        pos_[static_cast<size_t>(index)] = size_;
        heap_[size_++] = {value, index};
    }

    FORCE_INLINE void build_heap() {
        const int32_t n = size_;
        if (n <= 1) return;
        for (int32_t i = (n - 2) / 4; i >= 0; --i) {
            sift_down(i);
        }
    }

    FORCE_INLINE void insert_or_update(ValueType value, IndexType index) {
        ensure_capacity(index);
        const size_t idx = static_cast<size_t>(index);
        const int32_t p = pos_[idx];

        if (p == -1) {
            const int32_t q = size_++;
            heap_[q] = {value, index};
            pos_[idx] = q;
            sift_up(q);
        } else if (value < heap_[p].value) {
            heap_[p].value = value;
            sift_up(p);
        } else if (value > heap_[p].value) {
            heap_[p].value = value;
            sift_down(p);
        }
    }

    FORCE_INLINE void insert(ValueType value, IndexType index) {
        insert_or_update(value, index);
    }

    FORCE_INLINE void decrease_key(ValueType new_value, IndexType index) {
        insert_or_update(new_value, index);
    }

    FORCE_INLINE void delete_element(IndexType index) {
        const size_t idx = static_cast<size_t>(index);
        if (idx >= pos_.size()) return;
        const int32_t p = pos_[idx];
        if (p == -1) return;

        const int32_t last_idx = size_ - 1;
        pos_[idx] = -1;
        --size_;
        if (p != last_idx) {
            heap_[p] = heap_[last_idx];
            pos_[heap_[p].index] = p;

            if (p > 0 && heap_[p].value < heap_[(p - 1) / 4].value) {
                sift_up(p);
            } else {
                sift_down(p);
            }
        }
    }

private:
    static constexpr int32_t kPad = 3;  // children groups 4i+1..4i+4 start on 4-element boundaries
    static_assert(sizeof(Element) == 16 || sizeof(ValueType) != 8,
                  "4 children per 64-byte cache line expected");

    LargeVector<Element> storage_;
    Element* heap_ = nullptr;
    int32_t size_ = 0;
    LargeVector<int32_t> pos_;

    // Grows the storage when reserve() was not called with large enough bounds (cold path).
    FORCE_INLINE void ensure_capacity(IndexType index) {
        if (static_cast<size_t>(size_) + kPad >= storage_.size() ||
                static_cast<size_t>(index) >= pos_.size()) [[unlikely]] {
            grow(static_cast<size_t>(index));
        }
    }

    void grow(size_t index) {
        const size_t new_size = std::max<size_t>(16, 2 * (static_cast<size_t>(size_) + kPad));
        if (static_cast<size_t>(size_) + kPad >= storage_.size()) {
            LargeVector<Element> bigger(new_size);
            std::copy(heap_, heap_ + size_, bigger.data() + kPad);
            storage_.swap(bigger);
            heap_ = storage_.data() + kPad;
        }
        if (index >= pos_.size()) {
            pos_.resize(std::max(index + 1, 2 * pos_.size()), -1);
        }
    }

    FORCE_INLINE void sift_up(int32_t i) {
        if (i == 0) return;
        const Element val = heap_[i];
        while (i > 0) {
            const int32_t p = (i - 1) / 4;
            if (val.value < heap_[p].value) {
                heap_[i] = heap_[p];
                pos_[heap_[i].index] = i;
                i = p;
            } else {
                break;
            }
        }
        heap_[i] = val;
        pos_[val.index] = i;
    }

    FORCE_INLINE void sift_down(int32_t i) {
        const int32_t n = size_;
        if (n <= 1) return;
        const Element val = heap_[i];

        while (true) {
            const int32_t first_child = 4 * i + 1;
            if (first_child >= n) break;

            int32_t min_child = first_child;
            ValueType min_val = heap_[first_child].value;

            const int32_t limit = std::min(first_child + 4, n);
            for (int32_t child = first_child + 1; child < limit; ++child) {
                if (heap_[child].value < min_val) {
                    min_val = heap_[child].value;
                    min_child = child;
                }
            }

            if (min_val < val.value) {
                heap_[i] = heap_[min_child];
                pos_[heap_[i].index] = i;
                i = min_child;
            } else {
                break;
            }
        }
        heap_[i] = val;
        pos_[val.index] = i;
    }
};

}
