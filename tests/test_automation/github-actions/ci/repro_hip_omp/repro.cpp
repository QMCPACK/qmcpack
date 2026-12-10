// Minimal reproducer (~15-line core loop, no GPU kernels, no hipMalloc, no
// special env vars) for intermittent MI210 / ROCm 10.2 GPU memory access faults
// when hipHostRegister (AMDKFD_IOC_SVM SET_FLAGS COHERENT) splits an existing
// libomptarget hsa_amd_memory_lock (CLR_FLAGS COHERENT) KFD SVM range in [heap]
// and a subsequent OpenMP H2D transfer spans across the split boundary.

#include <hip/hip_runtime_api.h>
#include <omp.h>

#include <cstdio>
#include <cstdlib>
#include <malloc.h>
#include <string>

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

static void omp_h2d_once(unsigned char* p, size_t n) {
#pragma omp target enter data map(alloc : p[0 : n])
#pragma omp target update to(p[0 : n])
#pragma omp target exit data map(delete : p[0 : n])
}

int main(int argc, char** argv) {
  int num_iters = 50;
  bool use_hip_register = true;
  bool defer_unregister = false;

  for (int i = 1; i < argc; ++i) {
    std::string arg(argv[i]);
    if (arg == "--iters" && i + 1 < argc) {
      num_iters = std::atoi(argv[++i]);
    } else if (arg == "--no-hip-register") {
      use_hip_register = false;
    } else if (arg == "--defer-unregister") {
      defer_unregister = true;
    } else {
      std::fprintf(stderr, "Usage: %s [--iters N] [--no-hip-register] [--defer-unregister]\n",
                   argv[0]);
      return 1;
    }
  }

  // Keep the 16 MiB arena inside glibc's [heap] (brk) VMA rather than mmap().
  mallopt(M_MMAP_THRESHOLD, 32 * 1024 * 1024);
  mallopt(M_TRIM_THRESHOLD, -1);

  int hip_devs = 0;
  HIP_CHECK(hipGetDeviceCount(&hip_devs));
  int omp_devs = omp_get_num_devices();

  constexpr size_t kArenaBytes = 16 * 1024 * 1024;
  void* raw_arena = nullptr;
  if (posix_memalign(&raw_arena, 4096, kArenaBytes) != 0 || !raw_arena) {
    std::fprintf(stderr, "posix_memalign failed\n");
    return 1;
  }
  auto* arena = static_cast<unsigned char*>(raw_arena);
  for (size_t off = 0; off < kArenaBytes; off += 4096)
    arena[off] = static_cast<unsigned char>((off >> 12) & 0xff);

  std::printf("arena=%p hipDevs=%d ompDevs=%d hipReg=%s deferUnreg=%s iters=%d\n",
              raw_arena, hip_devs, omp_devs, use_hip_register ? "ON" : "OFF",
              defer_unregister ? "ON" : "OFF", num_iters);
  std::fflush(stdout);

  if (hip_devs <= 0 || omp_devs <= 0)
    return 1;

  constexpr size_t kSmallBytes = 2780896; // ~2.65 MiB (> 64 KB default lock threshold)
  constexpr size_t kMidBytes = 71400;     // ~70 KiB sub-range inside kSmallBytes
  constexpr size_t kLargeBytes = 5561792; // ~5.30 MiB spanning past mid's end

  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    unsigned char* small = base + 0x000980;
    unsigned char* mid = base + 0x201800;   // inside [small, small + kSmallBytes)
    unsigned char* large = base + 0x2025a0; // spans across mid's end (base + 0x213000)

    // 1. OpenMP H2D locks [small, small + kSmallBytes) via hsa_amd_memory_lock
    //    (AMDKFD_IOC_SVM CLR_FLAGS COHERENT).
    omp_h2d_once(small, kSmallBytes);

    // 2. hipHostRegister locks [mid, mid + kMidBytes) via hsa_amd_memory_lock_to_pool
    //    (AMDKFD_IOC_SVM SET_FLAGS COHERENT), splitting the outer SVM range.
    if (use_hip_register) {
      HIP_CHECK(hipHostRegister(mid, kMidBytes, hipHostRegisterDefault));
      if (!defer_unregister)
        HIP_CHECK(hipHostUnregister(mid));
    }

    // 3. OpenMP H2D locks [large, large + kLargeBytes) spanning the split boundary;
    //    SDMA intermittently faults at page_align_up(mid + kMidBytes).
    omp_h2d_once(large, kLargeBytes);

    if (use_hip_register && defer_unregister)
      HIP_CHECK(hipHostUnregister(mid));
  }

  std::free(raw_arena);
  std::printf("PASSED (%d iters)\n", num_iters);
  return 0;
}
