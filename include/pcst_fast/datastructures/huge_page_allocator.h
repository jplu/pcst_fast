#pragma once

#include <cstddef>
#include <cstdlib>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__linux__)
#include <sys/mman.h>
#endif

namespace cluster_approx {

// Allocator for the large, randomly accessed arrays of the algorithm. On Linux, blocks of at
// least 2 MiB are 2 MiB-aligned and advised as transparent huge pages: the core algorithm is
// bound by the latency of random memory accesses, a large part of which is TLB misses.
// Elsewhere (or for small blocks) it behaves like std::allocator.
// Value-less construction default-initialises (resize() does not zero trivial types: the
// arrays using it are fully written before being read).
template <typename T>
struct HugePageAllocator {
    using value_type = T;

    HugePageAllocator() noexcept = default;
    template <typename U>
    HugePageAllocator(const HugePageAllocator<U>&) noexcept {}

    [[nodiscard]] T* allocate(std::size_t n) {
        if (n > static_cast<std::size_t>(-1) / sizeof(T)) throw std::bad_array_new_length();
        const std::size_t bytes = n * sizeof(T);
#if defined(__linux__)
        constexpr std::size_t kHugePage = std::size_t{2} << 20;
        if (bytes >= kHugePage) {
            const std::size_t rounded = (bytes + kHugePage - 1) & ~(kHugePage - 1);
            void* p = std::aligned_alloc(kHugePage, rounded);
            if (p == nullptr) throw std::bad_alloc();
            madvise(p, rounded, MADV_HUGEPAGE);  // best effort: ignore failures
            return static_cast<T*>(p);
        }
#endif
        return static_cast<T*>(::operator new(bytes, std::align_val_t{alignof(T) > 64 ? alignof(T) : 64}));
    }

    void deallocate(T* p, std::size_t n) noexcept {
#if defined(__linux__)
        constexpr std::size_t kHugePage = std::size_t{2} << 20;
        if (n * sizeof(T) >= kHugePage) {
            std::free(p);
            return;
        }
#endif
        ::operator delete(p, std::align_val_t{alignof(T) > 64 ? alignof(T) : 64});
    }

    template <typename U>
    void construct(U* p) noexcept(std::is_nothrow_default_constructible_v<U>) {
        ::new (static_cast<void*>(p)) U;
    }

    template <typename U, typename... Args>
    void construct(U* p, Args&&... args) {
        ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
    }

    template <typename U>
    bool operator==(const HugePageAllocator<U>&) const noexcept { return true; }
};

template <typename T>
using LargeVector = std::vector<T, HugePageAllocator<T>>;

}
