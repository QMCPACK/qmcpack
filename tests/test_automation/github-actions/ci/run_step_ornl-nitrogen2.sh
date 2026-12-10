#!/bin/bash

# Executes pipeline steps for the nitrogen2 CI jobs

# ci-debug: only run MI210-AMDClang-NoMPI-Offload-HIP-Complex-Mixed
if [ "${GH_JOBNAME}" != "MI210-AMDClang-NoMPI-Offload-HIP-Complex-Mixed" ]; then
  echo "Disabled in ci-debug branch: ${GH_JOBNAME}"
  exit 1
fi

set -x
HOST_NAME=$(hostname -s)

case "$1" in 

  configure)

    # Make current environment variables available to subsequent steps, ctest
    echo "PATH=$PATH" >> $GITHUB_ENV

    QMC_DATA_DIR=/scratch/pk7/QMC_DATA_FULL

    if [ -d ${GITHUB_WORKSPACE}/../qmcpack-build ]
    then
      echo "Found existing out-of-source build directory ${GITHUB_WORKSPACE}/../qmcpack-build, removing"
      rm -fr ${GITHUB_WORKSPACE}/../qmcpack-build
    fi

    echo "Creating new out-of-source build directory ${GITHUB_WORKSPACE}/../qmcpack-build"
    cd ${GITHUB_WORKSPACE}/.. && mkdir qmcpack-build && cd qmcpack-build

    # Build variants
    # Real or Complex configuration
    case "${GH_JOBNAME}" in
      *"Real"*)
        echo 'Configure for real build -DQMC_COMPLEX=0'
        IS_COMPLEX=0
      ;;
      *"Complex"*)
        echo 'Configure for complex build -DQMC_COMPLEX=1'
        IS_COMPLEX=1
      ;; 
    esac

    # Mixed or Non-Mixed (default, full) precision, used with GPU code
    case "${GH_JOBNAME}" in
      *"Mixed"*)
        echo 'Configure for mixed precision build -DQMC_MIXED_PRECISION=1'
        IS_MIXED_PRECISION=1
      ;; 
      *)
        IS_MIXED_PRECISION=0
      ;;
    esac

    # GPU settings
    case "${GH_JOBNAME}" in
      *"Offload-HIP"*)
        echo 'Configure for building OpenMP Offload+HIP with AMDClang compilers'
        QMC_GPU="openmp;hip" # Default when not specified
      ;;
      *"Offload"*)
        echo 'Configure for building OpenMP Offload with AMDClang compilers'
        QMC_GPU="openmp"
      ;;
      *"HIP"*)
        echo 'Configure for building HIP with AMDClang compilers'
        QMC_GPU=hip
      ;;
    esac
       
    # check the GPU architecture in use
    whoami
    groups
    amdgpu-arch
    echo "CI debug: skipping full QMCPACK configure to run standalone reproducer"
    ;;
  
  build)
    cd ${GITHUB_WORKSPACE}/../qmcpack-build
    ROCM_ROOT=$(hipconfig -R 2>/dev/null || true)
    if [ -z "${ROCM_ROOT}" ] || [ ! -d "${ROCM_ROOT}" ]; then
      if [ -d /opt/rocm/core-10.2 ]; then
        ROCM_ROOT=/opt/rocm/core-10.2
      else
        ROCM_ROOT=/opt/rocm
      fi
    fi
    OMP_LIB_FLAGS=""
    if [ -d "${ROCM_ROOT}/lib/llvm/lib/x86_64-unknown-linux-gnu" ]; then
      OMP_LIB_FLAGS="-L${ROCM_ROOT}/lib/llvm/lib/x86_64-unknown-linux-gnu -Wl,-rpath,${ROCM_ROOT}/lib/llvm/lib/x86_64-unknown-linux-gnu"
    elif [ -d "${ROCM_ROOT}/lib/llvm/lib" ]; then
      OMP_LIB_FLAGS="-L${ROCM_ROOT}/lib/llvm/lib -Wl,-rpath,${ROCM_ROOT}/lib/llvm/lib"
    fi
    amdclang++ -O2 -g -std=c++17 \
      -fopenmp --offload-arch=gfx90a \
      -D__HIP_PLATFORM_AMD__ \
      -I"${ROCM_ROOT}/include" \
      -L"${ROCM_ROOT}/lib" -Wl,-rpath,"${ROCM_ROOT}/lib" \
      ${OMP_LIB_FLAGS} \
      "${GITHUB_WORKSPACE}/tests/test_automation/github-actions/ci/repro_hip_omp/repro.cpp" \
      -lamdhip64 -o repro || exit 1
    ldd ./repro || true
    ;;
   
  test)
    echo "Running standalone HIP+OpenMP reproducer"
    amd-smi version
    amd-smi firmware || true
    amd-smi static --driver || true
    amd-smi static --vbios || true
    amd-smi static --ifwi || true
    export LIBOMPTARGET_AMDGPU_MAX_ASYNC_COPY_BYTES=0
    cd ${GITHUB_WORKSPACE}/../qmcpack-build

    echo "=== Smoke check (verbose, 2 iters) ==="
    ./repro --verbose --iters 2 || true

    echo "=== Phase A1: hipHostRegister ON, 2 GPUs visible (up to 50 runs x 50 iters) ==="
    repro_failed=0
    for i in $(seq 1 50); do
      if ! ./repro --iters 50; then
        echo "REPRODUCED FAULT with hipHostRegister ON (2 GPUs) at run ${i}"
        repro_failed=1
        break
      fi
    done
    if [ "${repro_failed}" -eq 0 ]; then
      echo "No fault observed in 50 runs (2 GPUs) with hipHostRegister ON"
    fi

    echo "=== Phase A2: hipHostRegister ON, ROCR_VISIBLE_DEVICES=0 (up to 50 runs x 50 iters) ==="
    repro_failed_1gpu=0
    for i in $(seq 1 50); do
      if ! ROCR_VISIBLE_DEVICES=0 ./repro --iters 50; then
        echo "REPRODUCED FAULT with hipHostRegister ON (1 GPU) at run ${i}"
        repro_failed_1gpu=1
        break
      fi
    done
    if [ "${repro_failed_1gpu}" -eq 0 ]; then
      echo "No fault observed in 50 runs (1 GPU) with hipHostRegister ON"
    fi

    echo "=== Phase B: hipHostRegister OFF (--no-hip-register, 50 runs x 50 iters) ==="
    for i in $(seq 1 50); do
      if ! ./repro --iters 50 --no-hip-register; then
        echo "UNEXPECTED FAILURE with --no-hip-register at run ${i}"
        exit 1
      fi
    done
    echo "PASSED 50 runs with --no-hip-register"
    ;;
    
esac
