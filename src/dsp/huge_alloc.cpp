// Large-allocation policy for the command-line encoder/decoder (Linux).
//
// The encoder keeps song-length working sets (spectra, per-frame statistics,
// RD/KKT cells).  With 4 KiB pages every first touch is a page fault
// (~2-5 us incl. zeroing and memcg accounting): ~9 k faults per 20 s of audio.
// Blocks of at least 2 MiB are therefore mapped directly and advised as
// transparent huge pages, which cuts the fault count per byte by 512.
// Smaller blocks keep the ordinary malloc path.  Every block carries a 16-byte
// header with its mapping length (0 = malloc), so delete needs no lookup.
#if defined(__linux__) && !defined(LXVOXEL_NO_HUGE_ALLOC)
#include <sys/mman.h>
#include <malloc.h>
#include <cstdlib>
#include <cstddef>
#include <cstdint>
#include <new>

namespace {
// Blocks below the huge-page threshold come from the heap, and the heap is never
// trimmed: freed working sets are reused instead of being unmapped and faulted in again.
struct HeapPolicy { HeapPolicy() { (void)mallopt(M_MMAP_THRESHOLD, int(2) << 20); (void)mallopt(M_TRIM_THRESHOLD, -1); } };
const HeapPolicy heap_policy;
constexpr std::size_t HDR = 16;                       // keeps the default new alignment (16)
constexpr std::size_t HUGE = std::size_t(2) << 20;    // one huge page

void* lx_alloc(std::size_t n) {
    if (n >= HUGE - HDR) {
        const std::size_t len = (n + HDR + HUGE - 1) & ~(HUGE - 1);
        void* m = ::mmap(nullptr, len, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (m != MAP_FAILED) {
            (void)::madvise(m, len, MADV_HUGEPAGE);
            *static_cast<std::size_t*>(m) = len;
            return static_cast<unsigned char*>(m) + HDR;
        }
    }
    void* m = std::malloc(n + HDR);
    if (!m) return nullptr;
    *static_cast<std::size_t*>(m) = 0;
    return static_cast<unsigned char*>(m) + HDR;
}
void lx_free(void* p) noexcept {
    if (!p) return;
    unsigned char* b = static_cast<unsigned char*>(p) - HDR;
    const std::size_t len = *reinterpret_cast<std::size_t*>(b);
    if (len) ::munmap(b, len); else std::free(b);
}
void* lx_new(std::size_t n) {
    void* p = lx_alloc(n ? n : 1);
    if (!p) throw std::bad_alloc();
    return p;
}
}

void* operator new(std::size_t n) { return lx_new(n); }
void* operator new[](std::size_t n) { return lx_new(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept { return lx_alloc(n ? n : 1); }
void* operator new[](std::size_t n, const std::nothrow_t&) noexcept { return lx_alloc(n ? n : 1); }
void operator delete(void* p) noexcept { lx_free(p); }
void operator delete[](void* p) noexcept { lx_free(p); }
void operator delete(void* p, std::size_t) noexcept { lx_free(p); }
void operator delete[](void* p, std::size_t) noexcept { lx_free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { lx_free(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { lx_free(p); }
#endif
