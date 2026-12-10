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

    cmake -GNinja \
          -DCMAKE_CXX_COMPILER=amdclang++ \
          -DPython3_EXECUTABLE=python3.14 \
          -DQMC_MPI=0 \
          -DQMC_GPU=$QMC_GPU \
          -DQMC_OFFLOAD_MEM_ASSOCIATED=ON \
          -DQMC_DISABLE_HIP_HOST_REGISTER=ON \
          -DQMC_GPU_ARCHS=gfx90a \
          -DQMC_CTEST_NUM_GPUS=2 \
          -DQMC_COMPLEX=$IS_COMPLEX \
          -DQMC_MIXED_PRECISION=$IS_MIXED_PRECISION \
          -DCMAKE_BUILD_TYPE=RelWithDebInfo \
          -DQMC_DATA=$QMC_DATA_DIR \
          ${GITHUB_WORKSPACE}
          
    ;;
  
  build)
    cd ${GITHUB_WORKSPACE}/../qmcpack-build
    ninja
    ;;
   
  test)
    echo "Running deterministic tests"
    amd-smi version
    amd-smi firmware || true
    amd-smi static --driver || true
    amd-smi static --vbios || true
    amd-smi static --ifwi || true
    export LIBOMPTARGET_AMDGPU_MAX_ASYNC_COPY_BYTES=0
    export AMD_SERIALIZE_KERNEL=3
    export AMD_SERIALIZE_COPY=3
    # export HSA_ENABLE_SDMA=0  # temporarily disabled: blit-kernel H2D copies of unlocked host pages fault
    export OFFLOAD_TRACK_ALLOCATION_TRACES=true
    export OFFLOAD_TRACK_NUM_KERNEL_LAUNCH_TRACES=8
    export LIBOMPTARGET_INFO=-1
    export LIBOMP_USE_HIDDEN_HELPER_TASK=0
    cd ${GITHUB_WORKSPACE}/../qmcpack-build
    ctest --output-on-failure -R deterministic-unit_test_wavefunction_sposet-r1-t1 -j 1 --timeout 600 --repeat until-fail:100
    ;;
    
esac
