# Minimal HIP + OpenMP Offload `hipHostRegister` / `hsa_amd_memory_lock` Reproducer

This standalone C++ reproducer exercises **only HIP and OpenMP offload memory/transfer runtime calls (no GPU kernels)** to reproduce intermittent GPU memory access faults on MI210 (`gfx90a`) / ROCm 10.2 when `hipHostRegister` and `libomptarget`'s `hsa_amd_memory_lock` operate on buffers sharing the glibc `[heap]` (`brk`) VMA.

## What `repro.cpp` Does

Each iteration performs three steps on a single host thread:

1. Allocates an unpinned ~2.65 MiB (`2,780,896` B) 64-byte-aligned heap buffer, maps it with `#pragma omp target enter data`, copies H2D with `#pragma omp target update to`, unmaps it, and frees it.
2. Allocates several small/medium heap buffers (`36` B to `384,384` B) from the same `[heap]` VMA, pins them with `hipHostRegister(..., hipHostRegisterDefault)`, associates device buffers with `hipMalloc` + `omp_target_associate_ptr`, runs `#pragma omp target update to/from` (which still triggers `libomptarget`'s `hsa_amd_memory_lock` / `hsa_amd_memory_unlock` because `libomptarget` does not track HIP-pinned pointers), then disassociates, calls `hipHostUnregister`, and frees them.
3. Allocates an unpinned ~5.3 MiB (`5,561,792` B) heap buffer reusing pages from the same `[heap]` VMA, maps it with `#pragma omp target enter data`, and copies H2D with `#pragma omp target update to`.

## Compile

Set `ROCM_PATH` if ROCm is not installed at `/opt/rocm` (for example `/opt/rocm/core-10.2`), and adjust `--offload-arch` for your GPU (`gfx90a` for MI210):

```bash
export ROCM_PATH=${ROCM_PATH:-/opt/rocm}

amdclang++ -O2 -g -std=c++17 \
  -fopenmp --offload-arch=gfx90a \
  -D__HIP_PLATFORM_AMD__ \
  -I"${ROCM_PATH}/include" \
  -L"${ROCM_PATH}/lib" -Wl,-rpath,"${ROCM_PATH}/lib" \
  repro.cpp -lamdhip64 -o repro
```

> **Note:** If `libomptarget.so` is not on the default runtime search path, also add `-Wl,-rpath,"${ROCM_PATH}/lib/llvm/lib/x86_64-unknown-linux-gnu"` (or `${ROCM_PATH}/lib/llvm/lib`, depending on your ROCm layout).

## Run

### Reproduce the fault (with `hipHostRegister` enabled)

Force `libomptarget` onto the `hsa_amd_memory_lock` / `hsa_amd_memory_unlock` path for all transfers and run multiple process invocations (matching the `ctest --repeat until-fail:100` setup):

```bash
export LIBOMPTARGET_AMDGPU_MAX_ASYNC_COPY_BYTES=0

for i in $(seq 1 100); do
  echo "=== Run $i ==="
  ./repro --iters 200 || { echo "FAILED on run $i"; break; }
done
```

### Verify the workaround (`hipHostRegister` disabled)

```bash
export LIBOMPTARGET_AMDGPU_MAX_ASYNC_COPY_BYTES=0

for i in $(seq 1 100); do
  echo "=== Run $i ==="
  ./repro --iters 200 --no-hip-register || { echo "FAILED on run $i"; break; }
done
```

### Useful diagnostic flags & env vars

- `./repro --verbose --iters 2` — prints host VA ranges of the large unpinned buffers to verify `[heap]` (`0x55...`) placement and address reuse.
- `./repro --no-associate` — uses `#pragma omp target enter/exit data` instead of `hipMalloc` + `omp_target_associate_ptr`.
- `LIBOMPTARGET_INFO=16` (or `-1`) — prints every OpenMP offload H2D/D2H copy address and size right before any GPU fault.
- `LIBOMP_USE_HIDDEN_HELPER_TASK=0` — disables OpenMP hidden helper threads if you want strictly single-threaded host execution.
