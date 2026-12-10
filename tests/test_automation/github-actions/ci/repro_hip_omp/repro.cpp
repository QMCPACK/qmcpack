// Minimal reproducer (no GPU kernels) for intermittent GPU memory access faults
// when mixing hipHostRegister/hipHostUnregister with OpenMP target offload
// H2D/D2H transfers (hsa_amd_memory_lock/unlock on the KFD SVM API path) on
// buffers sharing the glibc [heap] VMA.
//
// See README.md for build and run instructions.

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

void* alloc_aligned_heap(size_t bytes, size_t alignment = 64) {
  void* ptr = nullptr;
  if (posix_memalign(&ptr, alignment, bytes) != 0 || ptr == nullptr) {
    std::fprintf(stderr, "posix_memalign(%zu, %zu) failed\n", alignment, bytes);
    std::abort();
  }
  // Fault in every 4 KB host page so the backing memory is populated.
  auto* p = static_cast<unsigned char*>(ptr);
  for (size_t off = 0; off < bytes; off += 4096)
    p[off] = static_cast<unsigned char>((off >> 12) & 0xff);
  if (bytes > 0)
    p[bytes - 1] = 0x5a;
  return ptr;
}

struct PinnedOffloadBuf {
  unsigned char* host_ptr = nullptr;
  void* dev_ptr = nullptr;
  size_t bytes = 0;
  bool hip_registered = false;
  bool omp_associated = false;
  int omp_dev = 0;

  void allocate(size_t nbytes, int dev, bool use_hip_register,
                bool use_omp_associate) {
    bytes = nbytes;
    omp_dev = dev;
    host_ptr = static_cast<unsigned char*>(alloc_aligned_heap(bytes));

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

  void release() {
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
    } else {
      unsigned char* p = host_ptr;
      size_t n = bytes;
#pragma omp target exit data map(delete : p[0 : n])
    }
    if (hip_registered) {
      HIP_CHECK(hipHostUnregister(host_ptr));
      hip_registered = false;
    }
    std::free(host_ptr);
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

  // Keep multi-MB allocations inside the glibc [heap] (brk) VMA and prevent
  // glibc from shrinking brk() on free() (which would invoke Linux MMU
  // notifiers and tear down surviving KFD SVM ranges).
  // Note: glibc caps M_MMAP_THRESHOLD at 32 MiB on 64-bit Linux.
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

  // Pre-expand [heap] and place a permanent top-of-heap anchor so all
  // subsequent allocations reuse pages inside the same [heap] VMA without brk
  // shrinking.
  void* heap_warmup = alloc_aligned_heap(16 * 1024 * 1024);
  void* top_anchor = alloc_aligned_heap(4096);
  std::free(heap_warmup);

  // Sizes matching the QMCPACK test_wavefunction_sposet transfer pattern.
  constexpr size_t kSmallCoefsBytes = 2780896; // ~2.65 MiB
  constexpr size_t kLargeCoefsBytes = 5561792; // ~5.30 MiB
  const std::vector<size_t> kPinnedSizes = {
      36, 96, 57800, 71400, 192192, 384384, 384384, 71400, 57800};
  // Tiny buffers kept live & hipHostRegister'd while coefs_large is copied
  // (exact sizes observed in QMCPACK right before the faulting coefs copy).
  const std::vector<size_t> kLiveSmallSizes = {8, 8, 36, 36, 20, 96};

  for (int iter = 0; iter < num_iters; ++iter) {
    if (verbose)
      std::printf("Iteration %d/%d\n", iter + 1, num_iters);

    // 1. Allocate an unpinned ~2.65 MiB buffer in [heap], transfer H2D via
    //    OpenMP offload (AMDKFD_IOC_SVM CLR_FLAGS COHERENT), then free it
    //    without shrinking brk().
    size_t lead_bytes = 64 * 1024 + (iter % 7) * 4096 + 0x580;
    void* lead_spacer = alloc_aligned_heap(lead_bytes);
    auto* coefs_small =
        static_cast<unsigned char*>(alloc_aligned_heap(kSmallCoefsBytes));
    if (verbose) {
      std::printf("  [coefs_small] host=[%p, %p) size=%zu\n",
                  static_cast<void*>(coefs_small),
                  static_cast<void*>(coefs_small + kSmallCoefsBytes),
                  kSmallCoefsBytes);
    }
#pragma omp target enter data map(alloc : coefs_small[0 : kSmallCoefsBytes])
#pragma omp target update to(coefs_small[0 : kSmallCoefsBytes])
#pragma omp target exit data map(delete : coefs_small[0 : kSmallCoefsBytes])
    std::free(coefs_small);

    // 2. Carve hipHostRegister'd + OpenMP-transferred buffers right inside the
    //    freed coefs_small [heap] range (splitting the surviving KFD SVM range
    //    with SET_FLAGS COHERENT from hipHostRegister vs CLR_FLAGS COHERENT
    //    from libomptarget's hsa_amd_memory_lock).
    std::vector<PinnedOffloadBuf> bufs(kPinnedSizes.size());
    for (size_t i = 0; i < kPinnedSizes.size(); ++i) {
      bufs[i].allocate(kPinnedSizes[i], omp_dev, use_hip_register,
                       use_omp_associate);
      bufs[i].update_to();
      bufs[i].update_from();
    }
    if (verbose && !bufs.empty()) {
      std::printf("  [bufs[0..%zu]] first=%p last=%p\n", bufs.size() - 1,
                  static_cast<void*>(bufs.front().host_ptr),
                  static_cast<void*>(bufs.back().host_ptr));
    }

    // Also include a HIP-only registered heap buffer (no OpenMP transfer)
    // inside the same [heap] range.
    void* hip_only = alloc_aligned_heap(256 * 1024);
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(hip_only, 256 * 1024, hipHostRegisterDefault));

    for (size_t i = 0; i < bufs.size(); ++i) {
      bufs[i].update_to();
      bufs[i].update_from();
    }

    // Free a stagger spacer before allocating coefs_large so coefs_large lands
    // at a non-zero offset overlapping the split SVM ranges (like +0x201c20 in
    // QMCPACK).
    void* mid_spacer = alloc_aligned_heap(2 * 1024 * 1024 + 0x1c00);

    // Keep several tiny hipHostRegister'd buffers LIVE while coefs_large is
    // allocated, mapped, and copied (matching QMCPACK's live map table).
    std::vector<PinnedOffloadBuf> live_small(kLiveSmallSizes.size());
    for (size_t i = 0; i < kLiveSmallSizes.size(); ++i) {
      live_small[i].allocate(kLiveSmallSizes[i], omp_dev, use_hip_register,
                             use_omp_associate);
    }

    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(hip_only));
    std::free(hip_only);
    for (auto& b : bufs)
      b.release();
    std::free(lead_spacer);

    // 3. Allocate unpinned ~5.3 MiB coefs_large overlapping the surviving
    //    [heap] SVM ranges, map it, update the live small hipHostRegister'd
    //    buffers, and then transfer coefs_large H2D.
    auto* coefs_large =
        static_cast<unsigned char*>(alloc_aligned_heap(kLargeCoefsBytes));
    if (verbose) {
      std::printf("  [coefs_large] host=[%p, %p) size=%zu\n",
                  static_cast<void*>(coefs_large),
                  static_cast<void*>(coefs_large + kLargeCoefsBytes),
                  kLargeCoefsBytes);
      std::fflush(stdout);
    }
#pragma omp target enter data map(alloc : coefs_large[0 : kLargeCoefsBytes])
    for (auto& s : live_small)
      s.update_to();
#pragma omp target update to(coefs_large[0 : kLargeCoefsBytes])
#pragma omp target exit data map(delete : coefs_large[0 : kLargeCoefsBytes])
    std::free(coefs_large);

    for (auto& s : live_small)
      s.release();
    std::free(mid_spacer);
  }

  std::free(top_anchor);
  std::printf("PASSED (%d iterations)\n", num_iters);
  return 0;
}
