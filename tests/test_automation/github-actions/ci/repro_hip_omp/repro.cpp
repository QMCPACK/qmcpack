// Ablation reproducer (no GPU kernels) to isolate the minimal HIP + OpenMP
// offload call sequence that triggers GPU memory access faults on MI210 / ROCm.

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

void omp_h2d_once(unsigned char* p, size_t n) {
#pragma omp target enter data map(alloc : p[0 : n])
#pragma omp target update to(p[0 : n])
#pragma omp target exit data map(delete : p[0 : n])
}

void run_full(unsigned char* arena, int num_iters, int omp_dev,
              bool use_hip_register, bool use_omp_associate) {
  constexpr size_t kSmallCoefsBytes = 2780896;
  constexpr size_t kLargeCoefsBytes = 5561792;
  struct Spec {
    size_t offset;
    size_t size;
  };
  const std::vector<Spec> kOmpPinnedSpecs = {
      {0x001000, 57800},  {0x020000, 384384}, {0x090000, 384384},
      {0x100000, 192192}, {0x201800, 71400},  {0x215000, 71400},
  };
  const std::vector<Spec> kLiveSmallSpecs = {
      {0x100, 8},  {0x180, 8},  {0x200, 36},
      {0x280, 36}, {0x300, 20}, {0x202000, 96},
  };

  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    omp_h2d_once(base + 0x980, kSmallCoefsBytes);

    std::vector<SliceBuf> bufs(kOmpPinnedSpecs.size());
    for (size_t i = 0; i < kOmpPinnedSpecs.size(); ++i) {
      bufs[i].attach(base + kOmpPinnedSpecs[i].offset, kOmpPinnedSpecs[i].size,
                     omp_dev, use_hip_register, use_omp_associate);
      bufs[i].update_to();
      bufs[i].update_from();
    }
    unsigned char* hip_only = base + 0x230000;
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(hip_only, 256 * 1024, hipHostRegisterDefault));
    for (auto& b : bufs) {
      b.update_to();
      b.update_from();
    }
    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(hip_only));
    for (auto& b : bufs)
      b.detach();

    std::vector<SliceBuf> live_small(kLiveSmallSpecs.size());
    for (size_t i = 0; i < kLiveSmallSpecs.size(); ++i) {
      live_small[i].attach(base + kLiveSmallSpecs[i].offset,
                           kLiveSmallSpecs[i].size, omp_dev, use_hip_register,
                           use_omp_associate);
    }
    unsigned char* coefs_large = base + 0x2025a0;
#pragma omp target enter data map(alloc : coefs_large[0 : kLargeCoefsBytes])
    for (auto& s : live_small)
      s.update_to();
#pragma omp target update to(coefs_large[0 : kLargeCoefsBytes])
#pragma omp target exit data map(delete : coefs_large[0 : kLargeCoefsBytes])
    for (auto& s : live_small)
      s.detach();
  }
}

// Case 1 (2 slices, no live neighbor, no hipMalloc/associate):
//   hipHostRegister + omp update + hipHostUnregister on s1,
//   then omp update on overlapping large s2.
void run_case1(unsigned char* arena, int num_iters, bool use_hip_register) {
  constexpr size_t kLargeBytes = 5561792;
  constexpr size_t kMidBytes = 71400;
  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    unsigned char* s1 = base + 0x1800;
    unsigned char* s2 = base + 0x25a0;
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(s1, kMidBytes, hipHostRegisterDefault));
#pragma omp target enter data map(alloc : s1[0 : kMidBytes])
#pragma omp target update to(s1[0 : kMidBytes])
#pragma omp target update from(s1[0 : kMidBytes])
#pragma omp target exit data map(delete : s1[0 : kMidBytes])
    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(s1));

    omp_h2d_once(s2, kLargeBytes);
  }
}

// Case 2a (2 slices, live same-page hipHostRegister neighbor ONLY, no omp on s1):
void run_case2a(unsigned char* arena, int num_iters, bool use_hip_register) {
  constexpr size_t kLargeBytes = 5561792;
  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    unsigned char* s1 = base + 0x2000;
    unsigned char* s2 = base + 0x25a0; // shares page base + 0x2000
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(s1, 96, hipHostRegisterDefault));
    omp_h2d_once(s2, kLargeBytes);
    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(s1));
  }
}

// Case 2b (2 slices, live same-page hipHostRegister neighbor + omp update on s1):
void run_case2b(unsigned char* arena, int num_iters, bool use_hip_register) {
  constexpr size_t kLargeBytes = 5561792;
  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    unsigned char* s1 = base + 0x2000;
    unsigned char* s2 = base + 0x25a0; // shares page base + 0x2000
    if (use_hip_register)
      HIP_CHECK(hipHostRegister(s1, 96, hipHostRegisterDefault));
#pragma omp target enter data map(alloc : s1[0 : 96])
#pragma omp target enter data map(alloc : s2[0 : kLargeBytes])
#pragma omp target update to(s1[0 : 96])
#pragma omp target update to(s2[0 : kLargeBytes])
#pragma omp target exit data map(delete : s2[0 : kLargeBytes])
#pragma omp target exit data map(delete : s1[0 : 96])
    if (use_hip_register)
      HIP_CHECK(hipHostUnregister(s1));
  }
}

// Case 3 (2 slices, HIP-only register/unregister on s1, then omp update on s2):
void run_case3(unsigned char* arena, int num_iters, bool use_hip_register) {
  constexpr size_t kLargeBytes = 5561792;
  constexpr size_t kMidBytes = 71400;
  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    unsigned char* s1 = base + 0x1800;
    unsigned char* s2 = base + 0x25a0;
    if (use_hip_register) {
      HIP_CHECK(hipHostRegister(s1, kMidBytes, hipHostRegisterDefault));
      HIP_CHECK(hipHostUnregister(s1));
    }
    omp_h2d_once(s2, kLargeBytes);
  }
}

// Case 4 (3 slices, split range):
//   omp update coefs_small -> hipHostRegister/Unregister mid inside it ->
//   omp update coefs_large spanning the split.
void run_case4(unsigned char* arena, int num_iters, bool use_hip_register) {
  constexpr size_t kSmallBytes = 2780896;
  constexpr size_t kLargeBytes = 5561792;
  constexpr size_t kMidBytes = 71400;
  for (int iter = 0; iter < num_iters; ++iter) {
    unsigned char* base = arena + static_cast<size_t>(iter % 16) * 4096;
    omp_h2d_once(base + 0x980, kSmallBytes);
    unsigned char* mid = base + 0x201800;
    if (use_hip_register) {
      HIP_CHECK(hipHostRegister(mid, kMidBytes, hipHostRegisterDefault));
      HIP_CHECK(hipHostUnregister(mid));
    }
    omp_h2d_once(base + 0x2025a0, kLargeBytes);
  }
}

} // namespace

int main(int argc, char** argv) {
  int num_iters = 50;
  bool use_hip_register = true;
  bool use_omp_associate = true;
  bool use_mallopt = true;
  std::string mode = "full";

  for (int i = 1; i < argc; ++i) {
    std::string arg(argv[i]);
    if (arg == "--iters" && i + 1 < argc) {
      num_iters = std::atoi(argv[++i]);
    } else if (arg == "--mode" && i + 1 < argc) {
      mode = argv[++i];
    } else if (arg == "--no-hip-register") {
      use_hip_register = false;
    } else if (arg == "--no-associate") {
      use_omp_associate = false;
    } else if (arg == "--no-mallopt") {
      use_mallopt = false;
    } else {
      std::fprintf(stderr, "Unknown argument: %s\n", argv[i]);
      return 1;
    }
  }

  if (use_mallopt) {
    mallopt(M_MMAP_THRESHOLD, 32 * 1024 * 1024);
    mallopt(M_TRIM_THRESHOLD, -1);
  }

  int hip_devs = 0;
  HIP_CHECK(hipGetDeviceCount(&hip_devs));
  int omp_devs = omp_get_num_devices();
  int omp_dev = omp_get_default_device();

  constexpr size_t kArenaBytes = 16 * 1024 * 1024;
  void* raw_arena = nullptr;
  if (posix_memalign(&raw_arena, 4096, kArenaBytes) != 0 || !raw_arena) {
    std::fprintf(stderr, "posix_memalign(%zu) failed\n", kArenaBytes);
    return 1;
  }
  auto* arena = static_cast<unsigned char*>(raw_arena);
  for (size_t off = 0; off < kArenaBytes; off += 4096)
    arena[off] = static_cast<unsigned char>((off >> 12) & 0xff);

  std::printf("mode=%s arena=%p hipDevs=%d ompDevs=%d hipReg=%s assoc=%s "
              "mallopt=%s iters=%d\n",
              mode.c_str(), raw_arena, hip_devs, omp_devs,
              use_hip_register ? "ON" : "OFF", use_omp_associate ? "ON" : "OFF",
              use_mallopt ? "ON" : "OFF", num_iters);
  std::fflush(stdout);

  if (hip_devs <= 0 || omp_devs <= 0) {
    std::fprintf(stderr, "ERROR: Need >= 1 HIP and OpenMP offload device.\n");
    return 1;
  }

  if (mode == "full") {
    run_full(arena, num_iters, omp_dev, use_hip_register, use_omp_associate);
  } else if (mode == "case1") {
    run_case1(arena, num_iters, use_hip_register);
  } else if (mode == "case2a") {
    run_case2a(arena, num_iters, use_hip_register);
  } else if (mode == "case2b") {
    run_case2b(arena, num_iters, use_hip_register);
  } else if (mode == "case3") {
    run_case3(arena, num_iters, use_hip_register);
  } else if (mode == "case4") {
    run_case4(arena, num_iters, use_hip_register);
  } else {
    std::fprintf(stderr, "Unknown mode: %s\n", mode.c_str());
    return 1;
  }

  std::free(raw_arena);
  std::printf("PASSED mode=%s (%d iters)\n", mode.c_str(), num_iters);
  return 0;
}
