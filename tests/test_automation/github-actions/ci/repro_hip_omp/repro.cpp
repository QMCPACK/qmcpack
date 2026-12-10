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

void unpinned_omp_h2d_cycle(size_t bytes, bool verbose, const char* tag) {
  auto* p = static_cast<unsigned char*>(alloc_aligned_heap(bytes));
  if (verbose) {
    std::printf("  [%s] host=[%p, %p) size=%zu\n", tag,
                static_cast<void*>(p), static_cast<void*>(p + bytes), bytes);
    std::fflush(stdout);
  }
#pragma omp target enter data map(alloc : p[0 : bytes])
#pragma omp target update to(p[0 : bytes])
#pragma omp target exit data map(delete : p[0 : bytes])
  std::free(p);
}

} // namespace

int main(int argc, char** argv) {
  int num_iters = 200;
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

  // Keep multi-MB allocations in the glibc [heap] (brk) VMA rather than
  // separate anonymous mmap() regions, matching glibc's dynamic mmap threshold
  // growth observed in long-running processes.
  mallopt(M_MMAP_THRESHOLD, 64 * 1024 * 1024);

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

  // Sizes matching the QMCPACK test_wavefunction_sposet transfer pattern.
  constexpr size_t kSmallCoefsBytes = 2780896; // ~2.65 MiB
  constexpr size_t kLargeCoefsBytes = 5561792; // ~5.30 MiB
  const std::vector<size_t> kPinnedSizes = {
      36, 96, 57800, 71400, 192192, 384384, 384384, 71400, 57800};

  for (int iter = 0; iter < num_iters; ++iter) {
    if (verbose)
      std::printf("Iteration %d/%d\n", iter + 1, num_iters);

    // 1. Unpinned ~2.65 MiB heap buffer transferred via OpenMP offload, then
    //    freed back to glibc [heap].
    unpinned_omp_h2d_cycle(kSmallCoefsBytes, verbose, "coefs_small");

    // 2. Allocate smaller/medium buffers from the same [heap] VMA, pin via
    //    hipHostRegister, transfer via OpenMP offload (which calls
    //    hsa_amd_memory_lock/unlock on the same pages), then unregister & free.
    std::vector<PinnedOffloadBuf> bufs(kPinnedSizes.size());
    for (size_t i = 0; i < kPinnedSizes.size(); ++i) {
      bufs[i].allocate(kPinnedSizes[i], omp_dev, use_hip_register,
                       use_omp_associate);
      bufs[i].update_to();
      bufs[i].update_from();
    }

    // Also include a HIP-only registered heap buffer (no OpenMP transfer)
    // sharing the same [heap] VMA.
    void* hip_only = alloc_aligned_heap(256 * 1024);
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(hip_only, 256 * 1024, hipHostRegisterDefault));

    // Repeat H2D/D2H updates while hipHostRegister entries are live.
    for (size_t i = 0; i < bufs.size(); ++i) {
      bufs[i].update_to();
      bufs[i].update_from();
    }

    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(hip_only));
    std::free(hip_only);

    for (auto& b : bufs)
      b.release();

    // 3. Unpinned ~5.3 MiB heap buffer reusing freed [heap] pages, transferred
    //    H2D via OpenMP offload (hsa_amd_memory_lock -> asyncMemCopy -> unlock).
    unpinned_omp_h2d_cycle(kLargeCoefsBytes, verbose, "coefs_large");
  }

  std::printf("PASSED (%d iterations)\n", num_iters);
  return 0;
}
