// Minimal reproducer v3 (no GPU kernels) for intermittent GPU memory access
// faults when mixing hipHostRegister/hipHostUnregister with OpenMP target
// offload H2D/D2H transfers (hsa_amd_memory_lock/unlock on the KFD SVM API
// path).
//
// Uses explicit sub-slices of a single 16 MiB [heap] arena so that:
//   - coefs_small (2.65 MiB, unpinned),
//   - hipHostRegister'd + OpenMP-transferred buffers (b0..b5) and a
//     hipHostRegister-only buffer (b6),
//   - a LIVE hipHostRegister'd neighbor sharing the exact first 4 KB page of
//     coefs_large, and
//   - coefs_large (5.30 MiB, unpinned, at offset +0x201c20 from coefs_small)
// are guaranteed to overlap in the same [heap] VMA with no brk() shrinking.

#include <hip/hip_runtime_api.h>
#include <omp.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <malloc.h>
#include <string>
#include <vector>

#define HIP_CHECK(call)                                                        \
  do {                                                                         \
    hipError_t err__ = (call);                                                 \
    if (err__ != hipSuccess) {                                                 \
      std::fprintf(stderr, "HIP error %d (%s) at %s:%d: %s\n",                 \
                   static_cast<int>(err__), hipGetErrorString(err__),          \
                   __FILE__, __LINE__, #call);                                 \
      std::abort();                                                            \
    }                                                                          \
  } while (0)

namespace {

struct SliceBuf {
  unsigned char* host_ptr = nullptr;
  void* dev_ptr = nullptr;
  size_t bytes = 0;
  bool hip_registered = false;
  bool omp_associated = false;
  bool omp_mapped = false;
  int omp_dev = 0;

  void attach(unsigned char* ptr, size_t nbytes, int dev, bool use_hip_register,
              bool use_omp_associate) {
    host_ptr = ptr;
    bytes = nbytes;
    omp_dev = dev;

    if (use_hip_register) {
      HIP_CHECK(hipHostRegister(host_ptr, bytes, hipHostRegisterDefault));
      hip_registered = true;
    }

    if (use_omp_associate) {
      HIP_CHECK(hipSetDevice(dev));
      HIP_CHECK(hipMalloc(&dev_ptr, bytes));
      int rc = omp_target_associate_ptr(host_ptr, dev_ptr, bytes, 0, dev);
      if (rc != 0) {
        std::fprintf(stderr, "omp_target_associate_ptr failed (rc=%d)\n", rc);
        std::abort();
      }
      omp_associated = true;
    } else {
      unsigned char* p = host_ptr;
      size_t n = bytes;
#pragma omp target enter data map(alloc : p[0 : n])
      omp_mapped = true;
    }
  }

  void update_to() {
    unsigned char* p = host_ptr;
    size_t n = bytes;
#pragma omp target update to(p[0 : n])
  }

  void update_from() {
    unsigned char* p = host_ptr;
    size_t n = bytes;
#pragma omp target update from(p[0 : n])
  }

  void detach() {
    if (!host_ptr)
      return;
    if (omp_associated) {
      int rc = omp_target_disassociate_ptr(host_ptr, omp_dev);
      if (rc != 0) {
        std::fprintf(stderr, "omp_target_disassociate_ptr failed (rc=%d)\n", rc);
        std::abort();
      }
      HIP_CHECK(hipSetDevice(omp_dev));
      HIP_CHECK(hipFree(dev_ptr));
      dev_ptr = nullptr;
      omp_associated = false;
    } else if (omp_mapped) {
      unsigned char* p = host_ptr;
      size_t n = bytes;
#pragma omp target exit data map(delete : p[0 : n])
      omp_mapped = false;
    }
    if (hip_registered) {
      HIP_CHECK(hipHostUnregister(host_ptr));
      hip_registered = false;
    }
    host_ptr = nullptr;
  }
};

} // namespace

int main(int argc, char** argv) {
  int num_iters = 50;
  bool use_hip_register = true;
  bool use_omp_associate = true;
  bool verbose = false;

  for (int i = 1; i < argc; ++i) {
    std::string arg(argv[i]);
    if (arg == "--iters" && i + 1 < argc) {
      num_iters = std::atoi(argv[++i]);
    } else if (arg == "--no-hip-register") {
      use_hip_register = false;
    } else if (arg == "--no-associate") {
      use_omp_associate = false;
    } else if (arg == "--verbose") {
      verbose = true;
    } else if (arg == "--help" || arg == "-h") {
      std::printf(
          "Usage: %s [--iters N] [--no-hip-register] [--no-associate] "
          "[--verbose]\n",
          argv[0]);
      return 0;
    } else {
      std::fprintf(stderr, "Unknown argument: %s\n", argv[i]);
      return 1;
    }
  }

  mallopt(M_MMAP_THRESHOLD, 32 * 1024 * 1024);
  mallopt(M_TRIM_THRESHOLD, -1);

  int hip_devs = 0;
  HIP_CHECK(hipGetDeviceCount(&hip_devs));
  int omp_devs = omp_get_num_devices();
  int omp_dev = omp_get_default_device();

  std::printf("hipGetDeviceCount=%d omp_get_num_devices=%d default_dev=%d "
              "hipHostRegister=%s omp_associate=%s iters=%d\n",
              hip_devs, omp_devs, omp_dev, use_hip_register ? "ON" : "OFF",
              use_omp_associate ? "ON" : "OFF", num_iters);
  std::fflush(stdout);

  if (hip_devs <= 0 || omp_devs <= 0) {
    std::fprintf(stderr, "ERROR: Need >= 1 HIP and OpenMP offload device.\n");
    return 1;
  }

  constexpr size_t kArenaBytes = 16 * 1024 * 1024;
  void* raw_arena = nullptr;
  if (posix_memalign(&raw_arena, 4096, kArenaBytes) != 0 || !raw_arena) {
    std::fprintf(stderr, "posix_memalign(%zu) failed\n", kArenaBytes);
    return 1;
  }
  auto* arena = static_cast<unsigned char*>(raw_arena);
  for (size_t off = 0; off < kArenaBytes; off += 4096)
    arena[off] = static_cast<unsigned char>((off >> 12) & 0xff);

  constexpr size_t kSmallCoefsBytes = 2780896; // ~2.65 MiB (0x2a6ee0)
  constexpr size_t kLargeCoefsBytes = 5561792; // ~5.30 MiB (0x54dd80)

  struct Spec {
    size_t offset;
    size_t size;
  };
  // Strictly disjoint slices inside [base + 0x980, base + 0x2a7860),
  // explicitly covering base + 0x202000 (first page of coefs_large) and
  // base + 0x218000 (+0x15a60 into coefs_large).
  const std::vector<Spec> kOmpPinnedSpecs = {
      {0x001000, 57800},
      {0x020000, 384384},
      {0x090000, 384384},
      {0x100000, 192192},
      {0x201800, 71400}, // overlaps coefs_large start page (0x202000)
      {0x215000, 71400}, // overlaps coefs_large +0x15a60 page (0x218000)
  };
  constexpr size_t kHipOnlyOffset = 0x230000;
  constexpr size_t kHipOnlyBytes = 256 * 1024;

  const std::vector<Spec> kLiveSmallSpecs = {
      {0x100, 8},  {0x180, 8},  {0x200, 36},
      {0x280, 36}, {0x300, 20}, {0x202000, 96}, // shares page with coefs_large!
  };

  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    unsigned char* coefs_small = base + 0x980;
    unsigned char* coefs_large = base + 0x2025a0; // +0x201c20 from coefs_small

    if (verbose) {
      std::printf("Iteration %d/%d (base=%p)\n", iter + 1, num_iters,
                  static_cast<void*>(base));
      std::printf("  [coefs_small]   [%p, %p)\n",
                  static_cast<void*>(coefs_small),
                  static_cast<void*>(coefs_small + kSmallCoefsBytes));
      std::printf("  [b4 overlap]    [%p, %p)\n",
                  static_cast<void*>(base + 0x201800),
                  static_cast<void*>(base + 0x201800 + 71400));
      std::printf("  [live_neighbor] [%p, %p)\n",
                  static_cast<void*>(base + 0x202000),
                  static_cast<void*>(base + 0x202000 + 96));
      std::printf("  [coefs_large]   [%p, %p)\n",
                  static_cast<void*>(coefs_large),
                  static_cast<void*>(coefs_large + kLargeCoefsBytes));
      std::fflush(stdout);
    }

    // 1. Unpinned coefs_small H2D via OpenMP offload (CLR_FLAGS COHERENT).
#pragma omp target enter data map(alloc : coefs_small[0 : kSmallCoefsBytes])
#pragma omp target update to(coefs_small[0 : kSmallCoefsBytes])
#pragma omp target exit data map(delete : coefs_small[0 : kSmallCoefsBytes])

    // 2. hipHostRegister (SET_FLAGS COHERENT) + OpenMP H2D/D2H (CLR_FLAGS
    //    COHERENT) on overlapping sub-ranges inside coefs_small, including the
    //    exact pages coefs_large will use.
    std::vector<SliceBuf> bufs(kOmpPinnedSpecs.size());
    for (size_t i = 0; i < kOmpPinnedSpecs.size(); ++i) {
      bufs[i].attach(base + kOmpPinnedSpecs[i].offset, kOmpPinnedSpecs[i].size,
                     omp_dev, use_hip_register, use_omp_associate);
      bufs[i].update_to();
      bufs[i].update_from();
    }

    unsigned char* hip_only = base + kHipOnlyOffset;
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(hip_only, kHipOnlyBytes, hipHostRegisterDefault));

    for (auto& b : bufs) {
      b.update_to();
      b.update_from();
    }

    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(hip_only));
    for (auto& b : bufs)
      b.detach();

    // 3. Keep tiny hipHostRegister'd buffers LIVE — including one on the exact
    //    same 4 KB page (base + 0x202000) as coefs_large (base + 0x2025a0) —
    //    then map & update coefs_large H2D across all previously split ranges.
    std::vector<SliceBuf> live_small(kLiveSmallSpecs.size());
    for (size_t i = 0; i < kLiveSmallSpecs.size(); ++i) {
      live_small[i].attach(base + kLiveSmallSpecs[i].offset,
                           kLiveSmallSpecs[i].size, omp_dev, use_hip_register,
                           use_omp_associate);
    }

#pragma omp target enter data map(alloc : coefs_large[0 : kLargeCoefsBytes])
    for (auto& s : live_small)
      s.update_to();
#pragma omp target update to(coefs_large[0 : kLargeCoefsBytes])
#pragma omp target exit data map(delete : coefs_large[0 : kLargeCoefsBytes])

    for (auto& s : live_small)
      s.detach();
  }

  std::free(raw_arena);
  std::printf("PASSED (%d iterations)\n", num_iters);
  return 0;
}
