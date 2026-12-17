######################################################################
# CMake version and policies
######################################################################
cmake_minimum_required(VERSION 3.28.0)
# Note that cmake_minimum_required affects policy defaults.
# All policies known to the running version of CMake and introduced in
# cmake_minimum_required version or earlier will be set to use NEW behavior

if(POLICY CMP0127)
  cmake_policy(SET CMP0127 NEW) # Condition evaluation v3.22+ https://cmake.org/cmake/help/latest/policy/CMP0127.html
endif()
if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW) # v3.27+ find_package() uses upper-case <PACKAGENAME>_ROOT variables.
endif()

######################################################################
# QMCPACK project
######################################################################
project(
  qmcpack
  VERSION 4.4.9
  LANGUAGES CXX)

#--------------------------------------------------------------------
# Directory where customize cmake files reside
#--------------------------------------------------------------------
set(PROJECT_CMAKE ${qmcpack_SOURCE_DIR}/CMake)
list(APPEND CMAKE_MODULE_PATH ${PROJECT_CMAKE})
include(macros)

# add the automatically determined parts of the RPATH
# which point to directories outside the build tree to the install RPATH
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
include(AddRPATH)

#--------------------------------------------------------------------
# Check environment variables
#--------------------------------------------------------------------
if(DEFINED ENV{CPATH} OR DEFINED ENV{CPLUS_INCLUDE_PATH})
  set(_env_include_msg "Include environment variable(s) are set:\n")
  if(DEFINED ENV{CPATH})
    string(APPEND _env_include_msg "  CPATH = $ENV{CPATH}\n")
  endif()
  if(DEFINED ENV{CPLUS_INCLUDE_PATH})
    string(APPEND _env_include_msg "  CPLUS_INCLUDE_PATH = $ENV{CPLUS_INCLUDE_PATH}\n")
  endif()
  string(APPEND _env_include_msg
    "If QMCPACK dependent library header files are located in these directories, "
    "ensure these variables carry consistent entries during compilation as during CMake configuration.\n"
    "Commonly on HPC systems using modules, the same modules loaded during CMake configuration "
    "must also be loaded during compilation.")
  message(WARNING "${_env_include_msg}")
endif()

if(DEFINED ENV{LIBRARY_PATH})
  message(WARNING
    "LIBRARY_PATH environment variable is set:\n"
    "  LIBRARY_PATH = $ENV{LIBRARY_PATH}\n"
    "LIBRARY_PATH is used by the linker during compilation. If QMCPACK dependent libraries (static or dynamic) "
    "are located in these directories, ensure LIBRARY_PATH remains consistent during compilation as during CMake configuration.\n"
    "Additionally, if dependent dynamic libraries are located in these directories, LD_LIBRARY_PATH must carry "
    "consistent entries during run time as during CMake configuration.\n"
    "Commonly on HPC systems using modules, the same modules loaded during CMake configuration must be loaded "
    "during compilation, and for dynamic libraries, also during run time.")
endif()

######################################################################
# Build and install options
######################################################################

#--------------------------------------------------------------------
# Set C++ standard and run basic checks
#--------------------------------------------------------------------
include(InspectCompilerCXXDefaultSTD)
set(QMC_CXX_STANDARD
    ${COMPILER_CXX_STANDARD_DEFAULT}
    CACHE STRING "QMCPACK C++ language standard")
message(STATUS "Compiling with C++${QMC_CXX_STANDARD} language standard")
if(NOT (QMC_CXX_STANDARD EQUAL 17 OR QMC_CXX_STANDARD EQUAL 20))
  message(WARNING "C++17 and C++20 are the only versions of language standard officially supported by this QMCPACK version. "
                  "Using other versions of the C++ standard is unsupported and done entirely at user's own risk.")
endif()

set(CMAKE_CXX_STANDARD ${QMC_CXX_STANDARD})
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Check that a C++ compiler is compatible with the underlying libstdc++
include(Testlibstdc++)
# Check that a C++ standard library is configured properly
include(TestCxx17Library)

#--------------------------------------------------------------------
# Programmind model related build options
# MPI, OpenMP, GPU acceleration
#--------------------------------------------------------------------
include(CMakeDependentOption)
option(QMC_MPI "Enable/disable MPI" ON)
option(QMC_OMP "Enable/disable OpenMP" ON)
option(QMC_COMPLEX "Build for complex binary" OFF)
if(DEFINED ENABLE_CUDA OR DEFINED ENABLE_ROCM OR DEFINED QMC_CUDA2HIP OR DEFINED ENABLE_SYCL OR DEFINED ENABLE_OFFLOAD)
  message(
    FATAL_ERROR "ENABLE_CUDA, ENABLE_ROCM, QMC_CUDA2HIP, ENABLE_SYCL and ENABLE_OFFLOAD CMake options are removed. "
                "Use QMC_GPU instead. See details of this option explained in the user guide. "
                "When not building from scratch, their cached entries in CMakeCache.txt needs to be removed.")
endif()

include(DetermineGPUFeatures)
# Use CMake object library targets to workaround clang linker not being able to handle fat
# binary archives which contain both host and device codes, for example OpenMP offload regions.
# CMake does not propagate indirect object files by design.
# So the dependency must be explicitly specified with USE_OBJECT_TARGET.
cmake_dependent_option(USE_OBJECT_TARGET "Use CMake object library target" OFF "ENABLE_OFFLOAD" OFF)
cmake_dependent_option(QMC_OFFLOAD_USM "Require OpenMP unified shared memory" OFF "ENABLE_OFFLOAD" OFF)

include(DetermineDeviceArchitectures)

#--------------------------------------------------------------------
# Set compiler-time parameters
# WALKER_MAX_PROPERTIES max number of observables + 12 or so standard
#   properties. Properties such forces are per particle so you may need this
#   to be rather large.  Each property increases walker size by
#   sizeof(FULLPRECREALTYPE)
# OHMMS_DIM =  dimension of the problem
# OHMMS_INDEXTYPE = type of index
# OHMMS_PRECISION  = base precision, float, double etc
# OHMMS_PRECISION_FULL  = full precision, double etc
#--------------------------------------------------------------------
set(WALKER_MAX_PROPERTIES
    2048
    CACHE STRING "Maximum number of properties tracked by walkers")
mark_as_advanced(WALKER_MAX_PROPERTIES)
set(OHMMS_DIM
    3
    CACHE STRING "Select physical dimension")
set(OHMMS_INDEXTYPE int)
set(OHMMS_PRECISION_FULL double)

if(QMC_VERBOSE_CONFIGURATION)
  message(WARNING "QMC_VERBOSE_CONFIGURATION option has been removed. Use --log-level=VERBOSE cmake option instead.")
endif()

#--------------------------------------------------------------------
message(STATUS "Defining the float point precision")
#--------------------------------------------------------------------
option(QMC_MIXED_PRECISION "Enable/disable mixed precision" OFF)
if(QMC_MIXED_PRECISION)
  set(OHMMS_PRECISION float)
  set(MIXED_PRECISION ON)
else(QMC_MIXED_PRECISION)
  set(OHMMS_PRECISION double)
endif(QMC_MIXED_PRECISION)
message("   Base precision = ${OHMMS_PRECISION}")
message("   Full precision = ${OHMMS_PRECISION_FULL}")

#--------------------------------------------------------------------
# Set debug printout
# DEBUG_PSIBUFFER_ON keep track buffer's locator
#--------------------------------------------------------------------
option(PRINT_DEBUG "Enable/disable debug printing" OFF)
option(DEBUG_PSIBUFFER_ON "Debug messages for PSIBUFFER locator" OFF)
mark_as_advanced(DEBUG_PSIBUFFER_ON)
option(DEBUG_PER_STEP_ACCEPT_REJECT "Print accepts and rejects at each step" OFF)
mark_as_advanced(DEBUG_PER_STEP_ACCEPT_REJECT)

#--------------------------------------------------------------------
# Set build feature options
#--------------------------------------------------------------------
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_TOOLCHAIN_FILE)
  set(CMAKE_BUILD_TYPE Release)
endif()
string(TOUPPER "${CMAKE_BUILD_TYPE}" CMAKE_BUILD_TYPE)
message(STATUS "CMAKE_BUILD_TYPE is ${CMAKE_BUILD_TYPE}")

option(VPL_OMP "Use OpenMP threading for Vendor Performance Libraries" ${QMC_OMP})
set(QMC_VECLIB
    "AUTO"
    CACHE STRING "Vector math library for compiler auto-vectorization (AUTO, none, libmvec, or compiler-specific)")
option(QMC_BUILD_SANDBOX_ONLY "Build only applications in Sandbox directory" OFF)
option(ENABLE_GCOV "Enable code coverage" OFF)
option(ENABLE_PYCOV "Enable python code coverage" OFF)
option(BUILD_UNIT_TESTS "Build unit tests" ON)
option(BUILD_MICRO_BENCHMARKS "Build micro benchmarks" ON)
option(BUILD_AFQMC "Build with AFQMC" OFF)
option(ENABLE_DEEPQMC_INFERENCE "Enable experimental DeepQMC wavefunction inference support" OFF)
set(QMC_DEEPQMC_TEST_DATA_DIR "" CACHE PATH "Local extracted DeepQMC He test fixture directory")
if(ENABLE_DEEPQMC_INFERENCE)
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
endif()
if(QMC_DEEPQMC_TEST_DATA_DIR)
  if(NOT ENABLE_DEEPQMC_INFERENCE)
    message(FATAL_ERROR "QMC_DEEPQMC_TEST_DATA_DIR requires ENABLE_DEEPQMC_INFERENCE=ON")
  endif()
  include(CMake/DeepQMCTestData.cmake)
elseif(ENABLE_DEEPQMC_INFERENCE)
  message(STATUS "DeepQMC inference enabled without local test data; real-checkpoint tests are not added")
endif()
# explicit HIP source codes only exist in AFQMC.
cmake_dependent_option(BUILD_AFQMC_HIP "Build with with GPU support in AFQMC through explicit HIP source code" OFF "BUILD_AFQMC" OFF)
if(BUILD_AFQMC_HIP)
  set(ENABLE_ROCM ON)
endif()
option(BUILD_AFQMC_WITH_NCCL "Build AFQMC with NCCL library." OFF)
# AFQMC requires MPI.
if(BUILD_AFQMC AND NOT QMC_MPI)
  message(FATAL_ERROR "AFQMC requires building with MPI (QMC_MPI=1). Set BUILD_AFQMC=0 or configure MPI.")
endif()
option(QMC_BUILD_STATIC "Link to static libraries" OFF)
option(ENABLE_TIMERS "Enable internal timers" ON)
option(ENABLE_STACKTRACE "Enable use of boost::stacktrace" OFF)
set(HAVE_EINSPLINE 1) # to be removed
option(QMC_EXP_THREADING "Experimental non openmp threading models" OFF)
mark_as_advanced(QMC_EXP_THREADING)

# Add optional sanitizers ASAN, UBSAN, MSAN, TYPESAN
set(VALID_SANITIZERS "asan" "ubsan" "tsan" "msan" "typesan")
set(ENABLE_SANITIZER "" CACHE STRING "Valid input: ${VALID_SANITIZERS} or left empty")

option(QMC_INSTALL_NEXUS "Install Nexus alongside QMCPACK" ON)
option(QMC_DOXYGEN "Enable use of Doxygen documentation generator tool" ON)

######################################################################
# Set compiler specific options/flags
######################################################################
#-------------------------------------------------------------------------------
# Check for OpenMP compiler support
#
# The CMake OpenMP package is *only* used to to verify compiler support.
# No feature of the package is used and we customize OpenMP options directly
# on a per vendor/compiler basis.
#-------------------------------------------------------------------------------
if(QMC_OMP)
  find_package(OpenMP)
  if(NOT OpenMP_FOUND)
    message(
      FATAL_ERROR "No compiler support for OpenMP found. Switching to a compiler with OpenMP support is recommended."
                  "Alternatively, you will need to run CMake configure with -DQMC_OMP=OFF")
  endif()

  # explicitly set OpenMP runtime library rpath like other normal libraries.
  AddRPATH("OpenMP" ${OpenMP_CXX_LIBRARIES})
endif(QMC_OMP)

#-------------------------------------------------------------------------------
# Set vendor specific compiler options
#-------------------------------------------------------------------------------
include(TestCXXMainCompiles)
TestCXXMainCompiles("Before_Customization")
if(CMAKE_TOOLCHAIN_FILE)
  message(STATUS "Using ${CMAKE_TOOLCHAIN_FILE} toolchain ")
else(CMAKE_TOOLCHAIN_FILE)
  message(STATUS "Trying to figure out compiler options ....")

  #------------------------
  # On Cray's machine
  #------------------------
  get_filename_component(BASE_CXX_COMPILER_NAME ${CMAKE_CXX_COMPILER} NAME)
  if(NOT "$ENV{CRAYPE_VERSION}" STREQUAL "")
    if(BASE_CXX_COMPILER_NAME STREQUAL "CC")
      message(WARNING
        "Cray compiler wrapper CC is used (CRAYPE_VERSION=$ENV{CRAYPE_VERSION}). "
        "Cray compiler wrappers can cause issues with include and library paths. "
        "Please avoid using CC: unload the craype module (module unload craype) to completely hide Cray compiler wrappers "
        "and avoid unintended side effects (e.g., in HDF5 library detection), "
        "and specify the underlying C++ compiler directly as CMAKE_CXX_COMPILER.")
    else()
      message(WARNING
        "Cray Programming Environment (craype) is loaded (CRAYPE_VERSION=$ENV{CRAYPE_VERSION}). "
        "Please unload the craype module (module unload craype) to completely hide Cray compiler wrappers "
        "and avoid unintended side effects (e.g., in HDF5 library detection).")
    endif()
  endif()

  include(inspectCompiler)
  TestCXXMainCompiles("After_Customization")
endif(CMAKE_TOOLCHAIN_FILE)

#-----------------------------------------------------------------------
# SETUP SANITIZERS FLAGS
#-----------------------------------------------------------------------
if(ENABLE_SANITIZER)
  message(STATUS "Enable sanitizer ENABLE_SANITIZER=${ENABLE_SANITIZER}")
  # Perform sanitizer option check
  if(NOT ENABLE_SANITIZER IN_LIST VALID_SANITIZERS)
    message(FATAL_ERROR "Invalid ENABLE_SANITIZER input, value must be one of ${VALID_SANITIZERS}")
  endif()

  if(NOT ${COMPILER} MATCHES "GNU" AND NOT ${COMPILER} MATCHES "Clang")
    message(FATAL_ERROR "-DENABLE_SANITIZER=${ENABLE_SANITIZER} only works with GNU or Clang compilers")
  endif()

  if("${ENABLE_SANITIZER}" STREQUAL "asan")
    set(CMAKE_CXX_FLAGS_SAN
        "-fsanitize=address -fno-optimize-sibling-calls -fsanitize-address-use-after-scope -fno-omit-frame-pointer"
        CACHE STRING "AddressSanitizer C++ compiler builds." FORCE)
    if(NOT DEFINED LSAN_OPTIONS)
      if(QMC_MPI)
        set(LSAN_OPTIONS "suppressions=${PROJECT_SOURCE_DIR}/config/sanitizers/lsan_mpi.supp")
      else()
        set(LSAN_OPTIONS "")
      endif()
    endif()
    if(LSAN_OPTIONS)
      message(STATUS "Set environment variable LSAN_OPTIONS for CTest: ${LSAN_OPTIONS}")
    endif()
  elseif("${ENABLE_SANITIZER}" STREQUAL "ubsan")
    set(CMAKE_CXX_FLAGS_SAN
        "-fsanitize=undefined"
        CACHE STRING "UndefinedBehaviorSanitizer C++ compiler builds." FORCE)
  elseif("${ENABLE_SANITIZER}" STREQUAL "msan")
    set(CMAKE_CXX_FLAGS_SAN
        "-fsanitize=memory"
        CACHE STRING "MemorySanitizer C++ compiler builds." FORCE)
  elseif("${ENABLE_SANITIZER}" STREQUAL "tsan")
    set(CMAKE_CXX_FLAGS_SAN
        "-fsanitize=thread"
        CACHE STRING "ThreadSanitizer C++ compiler builds." FORCE)
  elseif("${ENABLE_SANITIZER}" STREQUAL "typesan")
    set(CMAKE_CXX_FLAGS_SAN
        "-fsanitize=type"
        CACHE STRING "TypeSanitizer C++ compiler builds." FORCE)
  endif()

  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_SAN}")
  TestCXXMainCompiles("With_Sanitizers")
endif()

#-----------------------------------------------------------------------
# verify code coverage compiler support
#-----------------------------------------------------------------------
if(ENABLE_GCOV)
  if(GCOV_SUPPORTED)
    message(STATUS "GCOV is enabled")
  else()
    message(FATAL_ERROR "ENABLE_GCOV was specified but compiler does not support GCC coverage flag")
  endif()
endif(ENABLE_GCOV)

if(ENABLE_PYCOV)
  find_program(PYTHON_COVERAGE_EXECUTABLE NAMES python3-coverage coverage.py coverage3 coverage REQUIRED)
  message(STATUS "Python coverage is enabled. Using ${PYTHON_COVERAGE_EXECUTABLE}")
endif(ENABLE_PYCOV)

#-------------------------------------------------------------------------------
# Check SIMD alignment for CPU only
#-------------------------------------------------------------------------------
# This is intentionally placed before adding OpenMP offload compile options
# to avoid contamination from device compilation pass.
# When '-march=skylake-avx512 -fopenmp-targets=nvptx64 -march=sm_70' is added
# for Clang, the source code is parsed twice for both host and offload targets.
# A trap for macro __AVX512F__ always fails because the offload pass doesn't
# carry '-march=skylake-avx512' but only takes '-march=sm_70'.
#-------------------------------------------------------------------------------
include(CheckSIMDAlignment)
set(QMC_SIMD_ALIGNMENT
    ${default_alignment}
    CACHE STRING "Cache/SIMD alignment in bytes")
math(EXPR alignment_remainder "${QMC_SIMD_ALIGNMENT} % ${default_alignment}")
if(alignment_remainder)
  message(
    FATAL_ERROR
      "QMC_SIMD_ALIGNMENT must be a multiple of ${default_alignment}. Bad cached value is ${QMC_SIMD_ALIGNMENT}")
endif()
message(STATUS "QMC_SIMD_ALIGNMENT is set to ${QMC_SIMD_ALIGNMENT}")

if(QMC_OMP)
  #---------------------------------------------------------
  # Determine if OpenMP taskloop works with the CXX compiler
  #---------------------------------------------------------
  include(TestOpenMPtaskloop)
  option(ENABLE_OMP_TASKLOOP "Enable OpenMP taskloop" ${OMP_TASKLOOP_OKAY})
  message(STATUS "ENABLE_OMP_TASKLOOP is set to ${ENABLE_OMP_TASKLOOP}")

  #---------------------------------------------------------
  # Set up OpenMP offload compile options
  #---------------------------------------------------------
  if(ENABLE_OFFLOAD AND DEFINED OPENMP_OFFLOAD_COMPILE_OPTIONS)
    message(STATUS "OpenMP offload CXX flags: ${OPENMP_OFFLOAD_COMPILE_OPTIONS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OPENMP_OFFLOAD_COMPILE_OPTIONS}")
    if(DEFINED OpenMP_OFFLOAD_LINKER_FLAGS)
      set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_OFFLOAD_LINKER_FLAGS}")
    endif()
  endif()

  TestCXXMainCompiles("With_OpenMP")
endif()

#-------------------------------------------------------------------------------------
# consider making this always on if OpenMP is no longer UB with Thread Support Library
# We should test out abstractions consistently and c++17 stdlib's all have support for
# std::thread and std::atomic
#-------------------------------------------------------------------------------------
if(QMC_EXP_THREADING)
  include(CheckAtomic)
  if(HAVE_LIBATOMIC)
    link_libraries("${HAVE_LIBATOMIC}")
  endif(HAVE_LIBATOMIC)
  add_definitions(-DQMC_EXP_THREADING)
endif(QMC_EXP_THREADING)

######################################################################
# Check external libraries.
######################################################################

#-------------------------------------------------------------------
# Check MPI installation. MPI is treated as a library
#-------------------------------------------------------------------
if(QMC_MPI)
  # for backward compatibility with MPIEXEC
  if(DEFINED MPIEXEC AND NOT DEFINED MPIEXEC_EXECUTABLE)
    message(
      WARNING
        "Setting MPIEXEC_EXECUTABLE based on MPIEXEC. MPIEXEC has been deprecated! Use MPIEXEC_EXECUTABLE instead!")
    set(MPIEXEC_EXECUTABLE ${MPIEXEC})
  endif(DEFINED MPIEXEC AND NOT DEFINED MPIEXEC_EXECUTABLE)
  set(MPI_CXX_SKIP_MPICXX
      TRUE
      CACHE BOOL "Must be TRUE for QMCPACK. Cached for working around CMake FindMPI issue.")
  if(NOT CMAKE_CROSSCOMPILING)
    set(MPI_DETERMINE_LIBRARY_VERSION TRUE)
  endif()
  find_package(MPI COMPONENTS CXX)

  if(NOT MPI_FOUND)
    message(
      FATAL_ERROR
        "MPI support not found! Provide MPI via MPI_HOME, CMAKE_PREFIX_PATH, or MPI_CXX_COMPILER, "
        "or build without MPI by passing '-DQMC_MPI=OFF' to cmake."
    )
  endif(NOT MPI_FOUND)

  if(${MPI_CXX_LIBRARY_VERSION_STRING} MATCHES "MVAPICH2")
    string(REGEX REPLACE "\n" ";" ONE_LINE "${MPI_CXX_LIBRARY_VERSION_STRING}")
    string(REGEX REPLACE " +|\t" ";" ONE_LINE "${ONE_LINE}")
    list(GET ONE_LINE 3 MVAPICH2_VERSION)
    message(STATUS "MVAPICH2 version ${MVAPICH2_VERSION}")
    if(${MVAPICH2_VERSION} VERSION_LESS "2.4" AND NOT ${MPI_CXX_LIBRARY_VERSION_STRING} MATCHES
                                                  "disable-registration-cache")
      message(
        FATAL_ERROR
          "MVAPICH2 (version < 2.4) with registration cache enabled breaks QMCPACK. "
          "Use a different MPI library or a MVAPICH2 >=2.4 "
          "or build MVAPICH2 with --disable-registration-cache configure option.")
    endif()
  endif()

  set(MPI_IS_OPENMPI FALSE)
  if("${MPI_CXX_LIBRARY_VERSION_STRING}" MATCHES "Open MPI"
     OR "${MPI_CXX_COMPILER}" MATCHES "openmpi"
     OR "${MPI_CXX_LIBRARIES}" MATCHES "openmpi")
    set(MPI_IS_OPENMPI TRUE)
  endif()
  if(MPI_IS_OPENMPI)
    if(NOT MPIEXEC_PREFLAGS)
      set(MPIEXEC_PREFLAGS "--bind-to;none")
      message(STATUS "Detected Open MPI. Setting bind-to options for thread affinity in MPIEXEC_PREFLAGS.")
    else(NOT MPIEXEC_PREFLAGS)
      if(NOT "${MPIEXEC_PREFLAGS}" MATCHES "--bind-to")
        message(
          WARNING "Default Open MPI thread affinity policy may bind all the threads to a single core and "
                  "significantly slow down testing. Add proper --bind-to options via MPIEXEC_PREFLAGS. "
                  "If you don't know exactly what affinity to add, "
                  "add '--bind-to;none' to your current MPIEXEC_PREFLAGS to stop this warning.")
      endif()
    endif(NOT MPIEXEC_PREFLAGS)
  endif()

  if("${CMAKE_CXX_COMPILER}" STREQUAL "${MPI_CXX_COMPILER}")
    message(
      WARNING
        "Using an MPI compiler wrapper (${CMAKE_CXX_COMPILER}) as CMAKE_CXX_COMPILER is discouraged.\n"
        "Please specify the underlying C++ compiler directly via -DCMAKE_CXX_COMPILER=<compiler> "
        "(e.g., g++, clang++, icpx) and let CMake's FindMPI locate MPI "
        "(optionally passing -DMPI_CXX_COMPILER=<wrapper> or setting MPI_HOME / CMAKE_PREFIX_PATH).")
  endif()

  message(STATUS "MPI runner MPIEXEC_EXECUTABLE : ${MPIEXEC_EXECUTABLE}")
  message(STATUS "MPIEXEC_NUMPROC_FLAG : ${MPIEXEC_NUMPROC_FLAG}")
  message(STATUS "MPIEXEC_PREFLAGS : ${MPIEXEC_PREFLAGS}")
  string(REPLACE ";" " " MPIEXEC_PREFLAGS_PRINT "${MPIEXEC_PREFLAGS}")
  message(
    STATUS "Tests run as : ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} NUM_PROCS ${MPIEXEC_PREFLAGS_PRINT} EXECUTABLE"
  )

  set(HAVE_MPI 1)
  message(STATUS "MPI is enabled")
else(QMC_MPI)
  set(HAVE_MPI 0)
  message(STATUS "MPI is disabled")
endif(QMC_MPI)

#-------------------------------------------------------------------
# check OS related libraries
#-------------------------------------------------------------------
include(CheckCXXSymbolExists)
check_cxx_symbol_exists(posix_memalign "cstdlib" HAVE_POSIX_MEMALIGN)

#-------------------------------------------------------------------
# Check LAPACK/BLAS
#-------------------------------------------------------------------
# Add Math::BLAS_LAPACK target
add_library(Math::BLAS_LAPACK INTERFACE IMPORTED)

find_package(VendorPerfLibs REQUIRED COMPONENTS lapack)
target_link_libraries(Math::BLAS_LAPACK INTERFACE VPL::lapack)
get_target_property(VPL_LAPACK_VENDOR VPL::lapack VPL_VENDOR)
if(VPL_LAPACK_VENDOR STREQUAL "IntelMKL")
  target_compile_definitions(Math::BLAS_LAPACK INTERFACE "HAVE_MKL")
endif()

#-------------------------------------------------------------------
#  set up scalar/vector math libraries
#-------------------------------------------------------------------
add_library(Math::scalar_vector_functions INTERFACE IMPORTED)
find_package(VendorPerfLibs COMPONENTS vml)
if(VendorPerfLibs_FOUND)
  get_target_property(VPL_VML_VENDOR VPL::vml VPL_VENDOR)
  if(VPL_VML_VENDOR STREQUAL "IntelMKL")
    target_compile_definitions(Math::scalar_vector_functions INTERFACE "HAVE_MKL;HAVE_MKL_VML")
  elseif(VPL_VML_VENDOR STREQUAL "AOCL")
    target_compile_definitions(Math::scalar_vector_functions INTERFACE "HAVE_AMD_LIBM")
  endif()
  target_link_libraries(Math::scalar_vector_functions INTERFACE VPL::vml)
endif()

# check the existence of sincos function.
include(CheckCXXSymbolExists)
check_cxx_symbol_exists(sincos "cmath" HAVE_SINCOS)

#-------------------------------------------------------------------
#  set up FFTW3 library
#-------------------------------------------------------------------
add_library(Math::FFTW3 INTERFACE IMPORTED)
find_package(VendorPerfLibs REQUIRED COMPONENTS fft)
target_link_libraries(Math::FFTW3 INTERFACE VPL::fft)

set(HAVE_LIBFFTW 1)
target_compile_definitions(Math::FFTW3 INTERFACE "HAVE_LIBFFTW")

set(QMC_UTIL_LIBS ${QMC_UTIL_LIBS} ${FORTRAN_LIBRARIES})

#-------------------------------------------------------------------
#  set up Libxml2 library
#-------------------------------------------------------------------
find_package(ZLIB)
find_package(LibXml2 REQUIRED)

#-------------------------------------------------------------------
#  set up HDF5 library
#-------------------------------------------------------------------
if(HAVE_MPI)
  option(HDF5_PREFER_PARALLEL "Request parallel/serial HDF5 library" ON)
else(HAVE_MPI)
  option(HDF5_PREFER_PARALLEL "Request parallel/serial HDF5 library" OFF)
  if(HDF5_PREFER_PARALLEL)
    message(FATAL_ERROR "Parallel HDF5 library cannot be selected with QMCPACK non-MPI build. "
                        "Please set HDF5_PREFER_PARALLEL=0.")
  endif(HDF5_PREFER_PARALLEL)
endif(HAVE_MPI)

if(QMC_BUILD_STATIC)
  message(STATUS "Linking static HDF5 library")
  set(HDF5_USE_STATIC_LIBRARIES on)
else()
  message(STATUS "Linking dynamic HDF5 library")
  set(HDF5_USE_STATIC_LIBRARIES off)
endif()

find_package(HDF5 COMPONENTS C) # Note: minimum version check is done below to bypass find_package
                                # and HDF5 version compatibility subtleties

if(HDF5_FOUND)
  if(HDF5_VERSION)
    if (HDF5_VERSION VERSION_LESS 1.10.0)
      message(FATAL_ERROR "QMCPACK requires HDF5 version >= 1.10.0")
    endif()
  endif(HDF5_VERSION)
  if(HDF5_IS_PARALLEL)
    if(NOT HAVE_MPI)
      message(FATAL_ERROR "Parallel HDF5 library found but cannot be used with QMCPACK non-MPI build. "
                          "Please provide a serial HDF5 library or switch to building QMCPACK with MPI.")
    endif(NOT HAVE_MPI)
    message(STATUS "Parallel HDF5 library found")
  else(HDF5_IS_PARALLEL)
    message(STATUS "Serial HDF5 library found")
  endif(HDF5_IS_PARALLEL)

  option(ENABLE_PHDF5 "Enable code paths using parallel HDF5" ${HDF5_IS_PARALLEL})

  if(ENABLE_PHDF5)
    if(NOT HDF5_IS_PARALLEL)
        message(FATAL_ERROR "Parallel HDF5 code paths requested but serial HDF5 library in use! "
                            "Please either provide parallel HDF5 library or set ENABLE_PHDF5=OFF.")
    endif()
    message(STATUS "Using HDF5 parallel collective I/O code paths")
  else(ENABLE_PHDF5)
    message(STATUS "Using HDF5 non-scalable serial I/O code paths")
  endif(ENABLE_PHDF5)

  # best effort to check if parallel hdf5 library is built with the same flavor of MPI
  if(HDF5_IS_PARALLEL AND HDF5_C_LIBRARIES)
    list(GET HDF5_C_LIBRARIES 0 _hdf5_main_lib)
    if(EXISTS "${_hdf5_main_lib}")
      get_filename_component(_hdf5_lib_dir "${_hdf5_main_lib}" DIRECTORY)
      set(HDF5_SETTINGS_FILE "${_hdf5_lib_dir}/libhdf5.settings")
      if(EXISTS "${HDF5_SETTINGS_FILE}")
        file(STRINGS "${HDF5_SETTINGS_FILE}" _hdf5_flavor_line REGEX "Flavor name:")
        if(_hdf5_flavor_line)
          list(GET _hdf5_flavor_line 0 _hdf5_flavor_first_line)
          if(_hdf5_flavor_first_line MATCHES "Flavor name:[ \t]*([a-zA-Z0-9_-]+)")
            string(TOLOWER "${CMAKE_MATCH_1}" _hdf5_flavor)
            if(_hdf5_flavor STREQUAL "openmpi" AND NOT MPI_IS_OPENMPI)
              message(
                FATAL_ERROR
                  "Parallel HDF5 was built with Open MPI (Flavor name: openmpi), but MPI is not Open MPI! "
                  "Please use Open MPI or an HDF5 library consistent with the MPI vendor. "
                  "Alternatively, search for serial HDF5 library by setting HDF5_PREFER_PARALLEL=OFF. ")
            elseif(_hdf5_flavor STREQUAL "mpich" AND MPI_IS_OPENMPI)
              message(
                FATAL_ERROR
                  "Parallel HDF5 was built with MPICH (Flavor name: mpich), but MPI is Open MPI! "
                  "Please use Open MPI or an HDF5 library consistent with the MPI vendor. "
                  "Alternatively, search for serial HDF5 library by setting HDF5_PREFER_PARALLEL=OFF. ")
            endif()
          endif()
        endif()
      endif()
    endif()
  endif()

  if(HAVE_MPI AND NOT ENABLE_PHDF5)
    message(
      WARNING
        "MPI builds may have performance loss by not using parallel HDF5! (Safe to ignore for workstation builds).")
  endif()

  if(CMAKE_BUILD_TYPE AND HDF5_LIBRARIES_DEBUG)
    if(CMAKE_BUILD_TYPE MATCHES DEBUG)
      set(HDF5_LIBRARIES ${HDF5_LIBRARIES_DEBUG})
    else()
      set(HDF5_LIBRARIES ${HDF5_LIBRARIES_RELEASE})
    endif()
  endif()

  add_library(IO::HDF5 INTERFACE IMPORTED)
  target_include_directories(IO::HDF5 INTERFACE "${HDF5_INCLUDE_DIR}")
  target_compile_definitions(IO::HDF5 INTERFACE "H5_USE_110_API")
  target_link_libraries(IO::HDF5 INTERFACE "${HDF5_LIBRARIES}")
  if(ENABLE_PHDF5)
    target_compile_definitions(IO::HDF5 INTERFACE "ENABLE_PHDF5")
  endif(ENABLE_PHDF5)
else(HDF5_FOUND)
  message(FATAL_ERROR "HDF5 not found. Set HDF5_ROOT")
endif(HDF5_FOUND)

#-------------------------------------------------------------------
#  set up libboost library, header only
#-------------------------------------------------------------------
find_package(Boost 1.70.0 CONFIG REQUIRED headers)
target_compile_definitions(Boost::boost INTERFACE "HAVE_LIBBOOST")
message(STATUS "Setting Boost_INCLUDE_DIRS=${Boost_INCLUDE_DIRS}")

#-------------------------------------------------------------------
#  set up CUDA compiler options and libraries
#-------------------------------------------------------------------
set(HAVE_CUDA 0)
if(ENABLE_CUDA AND NOT QMC_CUDA2HIP)
  if(NOT DEFINED CMAKE_CUDA_STANDARD)
    set(CMAKE_CUDA_STANDARD 17)
  endif()
  set(CMAKE_CUDA_STANDARD_REQUIRED TRUE)
  set(CMAKE_CUDA_EXTENSIONS OFF)
  # CMAKE_CUDA_STANDARD doesn't affect nvcc detection and using unsupported compilers may choke the detection.
  # This happens when Clang default to C++17. Setting CMAKE_CUDA_FLAGS directly works around the issue.
  # but CUDA_FLAGS in flags.make may contain -std=c++17 twice with no harm.
  set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -std=c++${CMAKE_CUDA_STANDARD}")

  set(CMAKE_CUDA_HOST_COMPILER
      ${CMAKE_CXX_COMPILER}
      CACHE STRING "nvcc host compiler passed via -ccbin")
  if(NOT CMAKE_CUDA_FLAGS MATCHES "allow-unsupported-compiler")
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --allow-unsupported-compiler")
  endif()

  enable_language(CUDA)
  if(ENABLE_CUDA)
    include(TestCUDAHostCompatibility)
  endif()
  find_package(CUDAToolkit 12.3 REQUIRED)
  if(NOT TARGET CUDA::cublas)
    message(
      FATAL_ERROR
        "Found an incomplete CUDA toolkit installation, target CUDA::cublas not found. "
        "This often happens when CMake failed in recognizing the NVHPC internal CUDA toolkit with libcublas. "
        "Set CMAKE_CUDA_COMPILER to the full path of nvcc from a complete CUDA toolkit installation.")
  endif()
  # Automatically set the default NVCC flags
  set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -Drestrict=__restrict__ -DNO_CUDA_MAIN")
  if(QMC_COMPLEX)
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -DQMC_COMPLEX=${QMC_COMPLEX}")
  endif()
  set(HAVE_CUDA 1)
  message("Project CUDA_FLAGS: ${CMAKE_CUDA_FLAGS}")
endif()

#-------------------------------------------------------------------
#  set up ROCM compiler options and libraries
#-------------------------------------------------------------------
if(ENABLE_ROCM)
  enable_language(HIP)
  set(CMAKE_HIP_LINKER_PREFERENCE_PROPAGATES 0)
  if(DEFINED ROCM_ROOT)
    message(STATUS "Using ROCM_ROOT: ${ROCM_ROOT}")
    # explicit ROCM_ROOT takes precedence
    list(PREPEND CMAKE_PREFIX_PATH ${ROCM_ROOT})
  elseif(CMAKE_HIP_COMPILER_ROCM_ROOT)
    list(PREPEND CMAKE_PREFIX_PATH ${CMAKE_HIP_COMPILER_ROCM_ROOT})
  endif()

  # use hip package to supply the hip runtime for CXX source code.
  find_package(hip CONFIG)
  if(NOT hip_FOUND)
    message(
      FATAL_ERROR
        "The HIP runtime library cmake configure file hip-config.cmake cannot be found! "
        "This happens when the ROCm installation cannot be found by CMake. "
        "Rerun cmake with -DROCM_ROOT=<your ROCm installation root directory> added.")
  endif()

  find_package(hipblas CONFIG REQUIRED)
  # Check for minimum required rocBLAS version
  if(hipblas_VERSION VERSION_LESS "2.0.0")
    message(FATAL_ERROR "QMCPACK requires hipBLAS minimum version 2.0.0 from ROCm 6.0. Detected ${hipblas_VERSION}.")
  endif()

  # rocBLAS is used directly, not through hipBLAS, for the batched BLAS1/2 calls in
  # Platforms/ROCm/rocBLAS.cpp that hipBLAS does not re-export. rocSOLVER pulls rocBLAS
  # in as a PUBLIC dependency, which links the library but leaves rocblas_VERSION unset,
  # so this call is what makes the version check below possible.
  find_package(rocblas CONFIG REQUIRED)

  # Opt-in. QMCPACK's own batched gemv and ger kernels remain the default.
  # (copy_batched needs no alpha and is used unconditionally.)
  option(QMC_ROCBLAS_ALPHA_BETA_ARRAYS "Use rocBLAS batched gemv/ger with alpha/beta arrays" OFF)

  if(QMC_ROCBLAS_ALPHA_BETA_ARRAYS)
    # rocBLAS 5.5.0 added alpha/beta arrays via rocblas_set_batch_alpha_stride and
    # rocblas_set_batch_beta_stride, absent from rocBLAS 5.2 (ROCm 7.2) and earlier.
    # 5.3 and 5.4 were never publicly released.
    if(rocblas_VERSION VERSION_LESS "5.5.0")
      message(FATAL_ERROR "QMC_ROCBLAS_ALPHA_BETA_ARRAYS=ON requires rocBLAS 5.5.0 or newer, "
                          "found ${rocblas_VERSION}. rocblas_set_batch_alpha_stride is absent, "
                          "so the build would fail to link.")
    endif()
    message(STATUS "Using rocBLAS batched gemv and ger with alpha/beta arrays "
                   "(rocBLAS ${rocblas_VERSION})")
  else()
    message(STATUS "Using QMCPACK's own batched gemv and ger kernels. Set "
                   "QMC_ROCBLAS_ALPHA_BETA_ARRAYS=ON for the rocBLAS implementations "
                   "(requires rocBLAS 5.5.0 or newer, found ${rocblas_VERSION}).")
  endif()

  find_package(rocsolver CONFIG REQUIRED)
  find_package(rocthrust CONFIG REQUIRED)

  # architecture flags
  if(DEFINED HIP_ARCH)
    unset(HIP_ARCH CACHE)
    message(
      FATAL_ERROR
        "HIP_ARCH option has been removed. Use -DCMAKE_HIP_ARCHITECTURES=gfx90a if -DHIP_ARCH=gfx90a was used.")
  endif()
  if(NOT DEFINED CMAKE_HIP_ARCHITECTURES)
    set(CMAKE_HIP_ARCHITECTURES ${QMC_GPU_ARCHS})
  endif()

  set(CMAKE_HIP_FLAGS "${CMAKE_HIP_FLAGS} -fPIC -ffast-math --gpu-max-threads-per-block=256")
  # warning suppression
  set(CMAKE_HIP_FLAGS "${CMAKE_HIP_FLAGS} -Wno-vla -Wno-deprecated-declarations -Wno-unused-command-line-argument")

  if(NOT DEFINED ROCM_ROOT)
    list(PREPEND CMAKE_PREFIX_PATH ${CMAKE_HIP_COMPILER_ROCM_ROOT})
  endif()

  if(BUILD_AFQMC)
    find_package(rocrand CONFIG REQUIRED)
    # connect ROCm shipped libraries
    add_library(ROCM::libraries INTERFACE IMPORTED)
    # temporarily put rocsolver rocrand here for convenience, should be moved to Platforms.
    target_link_libraries(ROCM::libraries INTERFACE roc::rocsolver roc::rocrand)
  endif()
  message("Project HIP_FLAGS: ${CMAKE_HIP_FLAGS}")
  # Default ON to work around ROCm/KFD SVM memory access faults when mixing
  # hipHostRegister with OpenMP offload transfers (see issue #6503).
  option(QMC_DISABLE_HIP_HOST_REGISTER "Disable hipHostRegister for pinning host memory" ON)
  if(QMC_DISABLE_HIP_HOST_REGISTER)
    message(STATUS "Use of hipHostRegister disabled")
  endif()
endif(ENABLE_ROCM)

#-------------------------------------------------------------------
#  set up AFQMC-specific HIP compiler options
#-------------------------------------------------------------------
if(BUILD_AFQMC_HIP)
  if(NOT ENABLE_ROCM)
    message(FATAL_ERROR "ROCM is required to use HIP. Please set ENABLE_ROCM=ON.")
  endif()

  find_package(hipsparse CONFIG REQUIRED)
  add_library(HIP::HIP INTERFACE IMPORTED)
  # temporarily put hipsparse hipblas here for convenience, should be moved to Platforms.
  target_link_libraries(HIP::HIP INTERFACE roc::hipsparse roc::hipblas)
  target_compile_definitions(HIP::HIP INTERFACE "BUILD_AFQMC_HIP")

  # FindHIP sets HIP_PLATFORM to amd or nvcc
  message(STATUS "FindHIP determined HIP_PLATFORM is ${HIP_PLATFORM}.")
  if(HIP_PLATFORM STREQUAL "amd")
    target_compile_definitions(HIP::HIP INTERFACE "__HIP_PLATFORM_AMD__")
  elseif(HIP_PLATFORM STREQUAL "nvcc")
    target_compile_definitions(HIP::HIP INTERFACE "__HIP_PLATFORM_NVIDIA__")
  else()
    message(FATAL_ERROR "Unknown HIP platform ${HIP_PLATFORM} only support 'amd' or 'nvcc'")
  endif()
endif(BUILD_AFQMC_HIP)

#-------------------------------------------------------------------
#  set up SYCL compiler options and libraries
#-------------------------------------------------------------------
if(ENABLE_SYCL)
  if(NOT "x${CMAKE_CXX_COMPILER_ID}" STREQUAL "xIntelLLVM")
    message(FATAL_ERROR "QMCPACK only supports SYCL with LLVM-based Intel oneAPI compiler (icpx).")
  endif()
  if(CMAKE_CXX_COMPILER_VERSION VERSION_LESS 2023.0)
    message(FATAL_ERROR "Requires Intel oneAPI 2023.0 or higher!")
  endif()
  add_library(SYCL::host INTERFACE IMPORTED)
  add_library(SYCL::device INTERFACE IMPORTED)
  find_package(
    IntelDPCPP
    REQUIRED
    CONFIGS
    IntelDPCPPConfig-modified.cmake
    PATHS
    ${PROJECT_CMAKE}
    NO_DEFAULT_PATH)
  target_link_libraries(SYCL::host INTERFACE OneAPI::DPCPP-host)
  target_link_libraries(SYCL::device INTERFACE OneAPI::DPCPP-device)

  find_package(MKLsycl REQUIRED)

  if(TARGET MKL::sycl)
    target_link_libraries(MKL::sycl INTERFACE OneAPI::DPCPP-host)
  endif()
endif(ENABLE_SYCL)

#-------------------------------------------------------------------
#  set up GPU collective communication libraries
#-------------------------------------------------------------------
set(CCL_FOUND OFF)
if(QMC_MPI AND ENABLE_OFFLOAD AND (NOT DEFINED QMC_CCL OR QMC_CCL))
  if(ENABLE_CUDA AND NOT QMC_CUDA2HIP)
    find_package(NCCL 2.29.0)
    set(CCL_FOUND ${NCCL_FOUND})
  elseif(ENABLE_ROCM)
    find_package(rccl 2.30.7 CONFIG)
    set(CCL_FOUND ${rccl_FOUND})
  elseif(ENABLE_SYCL)
    find_package(oneCCL 2022.2.0 CONFIG)
    set(CCL_FOUND ${oneCCL_FOUND})
  endif()
endif()

cmake_dependent_option(QMC_CCL "Enable collective communication library for GPU" ${CCL_FOUND}
                       "QMC_MPI;ENABLE_OFFLOAD;ENABLE_CUDA OR ENABLE_SYCL" OFF)

if(QMC_CCL)
  if(NOT CCL_FOUND)
    message(FATAL_ERROR "QMC_CCL=ON requested, but a compatible GPU collective communication library "
                        "(NCCL >= 2.29.0, RCCL >= 2.30.7, or oneCCL >= 2022.2.0) was not found! "
                        "Please provide a compatible library or set QMC_CCL=OFF.")
  endif()
  add_library(Platform::CCL INTERFACE IMPORTED)
  if(ENABLE_CUDA AND NOT QMC_CUDA2HIP)
    target_link_libraries(Platform::CCL INTERFACE NCCL::NCCL)
  elseif(ENABLE_ROCM)
    target_link_libraries(Platform::CCL INTERFACE roc::rccl)
  elseif(ENABLE_SYCL)
    target_link_libraries(Platform::CCL INTERFACE oneCCL)
  else()
    message(FATAL_ERROR "QMC_CCL requires a supported GPU vendor backend (CUDA, ROCm, or SYCL).")
  endif()
  message(STATUS "QMC_CCL is enabled")
else()
  message(STATUS "QMC_CCL is disabled")
endif()

#-----------------------------------------------------
#  Resolve Vendor and OpenMP runtime incompatibilities
#-----------------------------------------------------
# Some OpenMP offload runtime libraries have composibility issue with vendor native ones.
# A workaround is making the vendor native runtime responsible for memory allocations and OpenMP associate/disassocate them.
# CUDA/HIP/SYCL supported
if(${COMPILER} MATCHES "Clang" AND QMC_CUDA2HIP AND ENABLE_OFFLOAD)
  # Known issue HIP<5.5 https://github.com/ROCm/aomp/issues/253
  # Known performance issue remains in 6.3.3
  set(QMC_OFFLOAD_MEM_ASSOCIATED_DEFAULT ON)
else()
  set(QMC_OFFLOAD_MEM_ASSOCIATED_DEFAULT OFF)
endif()
cmake_dependent_option(QMC_OFFLOAD_MEM_ASSOCIATED "Use omp_target_associate_ptr instead of direct OpenMP offload maps in dual-space allocators"
                       ${QMC_OFFLOAD_MEM_ASSOCIATED_DEFAULT} "ENABLE_OFFLOAD;ENABLE_CUDA OR ENABLE_SYCL" OFF)
if(QMC_OFFLOAD_MEM_ASSOCIATED)
  message(STATUS "Use omp_target_associate_ptr instead of direct OpenMP offload maps in dual-space allocators")
endif()

#-------------------------------------------------------------------
# Link profiler runtime libraries (NVTX, Ittnotify, HPCToolkit)
#-------------------------------------------------------------------
include("CMake/FindProfilerLibs.cmake")

#-------------------------------------------------------------------
# Add user extra flags
#-------------------------------------------------------------------
if(QMC_INCLUDE)
  foreach(tmp ${QMC_INCLUDE})
    message(STATUS "Adding '${tmp}' to include directories")
    include_directories("${tmp}")
  endforeach()
endif()

if(QMC_EXTRA_LIBS)
  string(REPLACE " " ";" QMC_EXTRA_LIBS ${QMC_EXTRA_LIBS})
  set(QMC_UTIL_LIBS ${QMC_UTIL_LIBS} ${QMC_EXTRA_LIBS})
  message("QMC_UTIL_LIBS=${QMC_UTIL_LIBS}")
endif()

if(BUILD_AFQMC AND NOT APPLE)
  link_libraries("rt")
endif()

######################################################################
# All the settings related to building QMCPACK are complete
######################################################################

#include build/src
include_directories(${qmcpack_BINARY_DIR}/src)
#include qmcpack/src
include_directories(${PROJECT_SOURCE_DIR}/src)

#-------------------------------------------------------------------
# add definitions DO NOT EXPAND
#-------------------------------------------------------------------
add_definitions(-DHAVE_CONFIG_H -DADD_)

#-------------------------------------------------------------------
# qmcpack.settings
#-------------------------------------------------------------------
execute_process(
  COMMAND hostname
  OUTPUT_VARIABLE QMC_HOSTNAME
  OUTPUT_STRIP_TRAILING_WHITESPACE)
configure_file(${qmcpack_SOURCE_DIR}/src/qmcpack.settings ${qmcpack_BINARY_DIR}/bin/qmcpack.settings)
install(FILES ${qmcpack_BINARY_DIR}/bin/qmcpack.settings DESTINATION bin)

#-------------------------------------------------------------------
# FLAGS at the project level
#-------------------------------------------------------------------
#this might be redundant but maybe not in all CMake versions.
string(TOUPPER "${CMAKE_BUILD_TYPE}" THIS_CONFIG)

foreach(lang IN ITEMS CXX)
  set(PROJECT_CMAKE_${lang}_FLAGS ${CMAKE_${lang}_FLAGS})
  #pre 3.0 cmake does not have string CONCAT
  set(TMP_PROJECT_CMAKE_${lang}_FLAGS "${PROJECT_CMAKE_${lang}_FLAGS} ${CMAKE_${lang}_FLAGS_${THIS_CONFIG}}")
  message("Project ${lang}_FLAGS: ${TMP_PROJECT_CMAKE_${lang}_FLAGS}")
endforeach(lang IN ITEMS CXX)

get_directory_property(TMP_PROJECT_INCLUDE_DIRECTORIES INCLUDE_DIRECTORIES)
message("Project INCLUDE_DIRECTORIES: ${TMP_PROJECT_INCLUDE_DIRECTORIES}")

foreach(target_type IN ITEMS EXE SHARED)
  set(PROJECT_CMAKE_${target_type}_LINKER_FLAGS ${CMAKE_${target_type}_LINKER_FLAGS})
  set(TMP_PROJECT_CMAKE_${target_type}_LINKER_FLAGS
      "${PROJECT_CMAKE_${target_type}_LINKER_FLAGS} ${CMAKE_${target_type}_LINKER_FLAGS_${THIS_CONFIG}}")
  message("Project ${target_type}_LINKER_FLAGS: ${TMP_PROJECT_CMAKE_${target_type}_LINKER_FLAGS}")
endforeach(target_type IN ITEMS EXE SHARED)

#-------------------------------------------------------------------
# Git information (see src/CMakeLists.txt for the
# command to get repository information)
#-------------------------------------------------------------------
find_package(Git)

if(GIT_FOUND AND EXISTS "${qmcpack_SOURCE_DIR}/.git")
  set(IS_GIT_PROJECT 1)
endif()

# set up config.h
configure_file(${qmcpack_SOURCE_DIR}/src/config.h.cmake.in ${qmcpack_BINARY_DIR}/src/config.h)

######################################################################
# Testing related settings
######################################################################

# The following option disables the extremely slow setup of full system run tests
# This is a developer option
# It offers a more reasonable compile debug loop if CMakeLists.txt files are being changed
# These constom commands execution time far exceeds even the feature and compiler checks for time consumed
# when rerunning cmake.
#
# On leconte: rerun of cmake with
# slow custom commands 27 secs
# without 8 secs
option(QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS "Disable the slow cmake custom commands for integration tests." OFF)
mark_as_advanced(QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS)

if(NOT TEST_MAX_PROCS)
  set(TEST_MAX_PROCS 100)
endif()

option(QMC_SYMLINK_TEST_FILES "Use symbolic links for test files to save space.  Set to false to copy files instead."
       ON)

if(QMC_SYMLINK_TEST_FILES)
  set(SYMLINK_MSG
      "Using symbolic links for large test files may cause test failures if the build is installed on a separate filesystem from the source."
  )
else()
  set(SYMLINK_MSG "Copying large test files uses more disk space than using symbolic links.")
endif()
message(STATUS "QMC_SYMLINK_TEST_FILES = ${QMC_SYMLINK_TEST_FILES}.  ${SYMLINK_MSG}")

if(QMC_DATA)
  message(STATUS "QMC_DATA is ${QMC_DATA}")
endif()

#-------------------------------------------------------------------
# Verify Python3 available
#-------------------------------------------------------------------
find_package(Python3)
if(NOT Python3_FOUND)
  message(FATAL_ERROR "Could not find required python3")
endif(NOT Python3_FOUND)

include(python)

#-------------------------------------------------------------------
# CTest
#-------------------------------------------------------------------
set(DROP_METHOD "http")
set(DROP_SITE "cdash.qmcpack.org")
set(DROP_LOCATION "/CDash/submit.php?project=QMCPACK")
set(TRIGGER_SITE "")
set(DROP_SITE_CDASH TRUE)
# Increase timeout per test over the default of 1500 seconds (25 minutes)
set(DART_TESTING_TIMEOUT
    3600
    CACHE STRING "Maximum time for one test")
enable_testing()

set(QMC_CTEST_NUM_GPUS 1 CACHE STRING "Number of GPUs available to CTest on the local node")
if(NOT QMC_CTEST_NUM_GPUS MATCHES "^[1-9][0-9]*$")
  message(FATAL_ERROR "QMC_CTEST_NUM_GPUS must be a positive integer, but is \"${QMC_CTEST_NUM_GPUS}\"")
endif()

set(VALID_GPU_VISIBILITY_VARIABLES "CUDA_VISIBLE_DEVICES" "ROCR_VISIBLE_DEVICES" "ZE_AFFINITY_MASK")
set(QMC_GPU_VISIBILITY_VARIABLE ${QMC_GPU_VISIBILITY_VARIABLE_DEFAULT} CACHE STRING "GPU visibility environment variable name. Valid input ${VALID_GPU_VISIBILITY_VARIABLES}")
if(QMC_GPU_VISIBILITY_VARIABLE)
  if(NOT QMC_GPU_VISIBILITY_VARIABLE IN_LIST VALID_GPU_VISIBILITY_VARIABLES)
    message(FATAL_ERROR "Invalid QMC_GPU_VISIBILITY_VARIABLE input, value must be one of ${VALID_GPU_VISIBILITY_VARIABLES}")
  endif()
  math(EXPR QMC_LAST_GPU_ID "${QMC_CTEST_NUM_GPUS} - 1")
  set(QMC_CTEST_GPU_RESOURCES "")
  foreach(QMC_GPU_ID RANGE 0 ${QMC_LAST_GPU_ID})
    if(QMC_CTEST_GPU_RESOURCES)
      string(APPEND QMC_CTEST_GPU_RESOURCES ",\n")
    endif()
    string(APPEND QMC_CTEST_GPU_RESOURCES "        { \"id\": \"${QMC_GPU_ID}\", \"slots\": 1 }")
  endforeach()

  set(CTEST_RESOURCE_SPEC_FILE "${qmcpack_BINARY_DIR}/CTestGPUResourceSpec.json")
  file(
    GENERATE
    OUTPUT "${CTEST_RESOURCE_SPEC_FILE}"
    CONTENT
      "{\n  \"version\": { \"major\": 1, \"minor\": 0 },\n  \"local\": [\n    {\n      \"gpus\": [\n${QMC_CTEST_GPU_RESOURCES}\n      ]\n    }\n  ]\n}\n"
  )
  message(STATUS "CTest GPU resources: ${QMC_CTEST_NUM_GPUS}")
  message(STATUS "CTest GPU visibility environment variable: ${QMC_GPU_VISIBILITY_VARIABLE}")
  set(QMC_GPU_TEST_LAUNCHER ${Python3_EXECUTABLE} ${qmcpack_SOURCE_DIR}/tests/scripts/gpu_test_resource_launcher.py
                            ${QMC_GPU_VISIBILITY_VARIABLE})
elseif(QMC_GPU)
  message(WARNING "QMC_GPU_VISIBILITY_VARIABLE is empty. CTest GPU resource management feature cannot be used. "
                  "CTest may show slow or failing tests due to GPU oversubscription when running concurrent tests. "
                  "Set QMC_GPU_VISIBILITY_VARIABLE to the GPU visibility environment variable name based on your GPU. "
                  "Candidates are ${VALID_GPU_VISIBILITY_VARIABLES}.")
endif()
include(CTest)

#-------------------------------------------------------------------
# Check if PySCF is available
#-------------------------------------------------------------------
if(NOT QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS)
  check_python_reqs(pyscf "" HAVE_PYSCF)
  if(NOT ${HAVE_PYSCF})
    message(STATUS "Unable to import PySCF python module. PySCF tests will not be run.")
  else()
    message(STATUS "Successfully imported PySCF python module.")
  endif()
endif()

#-------------------------------------------------------------------
# Check if GPAW is available
#-------------------------------------------------------------------
if(NOT QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS)
  check_python_reqs(gpaw "" HAVE_GPAW)
  if(NOT ${HAVE_GPAW})
    message(STATUS "Unable to import GPAW python module. GPAW converter tests will not be run.")
  else()
    message(STATUS "Successfully imported GPAW python modules.")
  endif()
endif()

#-------------------------------------------------------------------
# Check if QE executables available at QE_BIN or on the PATH
#-------------------------------------------------------------------
if(NOT QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS)
  include("CMake/FindQE.cmake")
  if(QE_FOUND)
    message(STATUS "Found and using patched Quantum ESPRESSO (QE) with pw2qmcpack.x at ${QE_PW_DIR}")
  else(QE_FOUND)
    message(
      STATUS "Did not find a patched Quantum ESPRESSO (QE) distribution with pw2qmcpack.x. QE tests will not be run.")
  endif(QE_FOUND)
endif()

#-------------------------------------------------------------------
# Check if RMG executable available at RMG_BIN or on the PATH
#-------------------------------------------------------------------
if(NOT QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS)
  include("CMake/FindRMG.cmake")
  if(RMG_FOUND)
    message(STATUS "Found and using RMG (rmg-cpu) at ${RMG_CPU_EXE}")
  else(RMG_FOUND)
    message(STATUS "Did not find RMG (rmg-cpu). RMG tests will not be run.")
  endif(RMG_FOUND)
endif()

#-------------------------------------------------------------------
# If the timestamp of test_labels.py changes, unset any cached values
#-------------------------------------------------------------------

file(TIMESTAMP ${qmcpack_SOURCE_DIR}/tests/scripts/test_labels.py TIMESTAMP_TEST_LABELS)
if(NOT DEFINED CACHE_TIMESTAMP_TEST_LABELS)
  set(CACHE_TIMESTAMP_TEST_LABELS
      ${TIMESTAMP_TEST_LABELS}
      CACHE INTERNAL "Timestamp used to validate TEST_LABELS_ cache variables")
endif()
if(NOT ${TIMESTAMP_TEST_LABELS} STREQUAL ${CACHE_TIMESTAMP_TEST_LABELS})
  get_cmake_property(_variableNames VARIABLES)
  list(FILTER _variableNames INCLUDE REGEX "^TEST_LABELS_*")
  foreach(_variableName ${_variableNames})
    unset(${_variableName} CACHE)
  endforeach()
  set(CACHE_TIMESTAMP_TEST_LABELS
      ${TIMESTAMP_TEST_LABELS}
      CACHE INTERNAL "Timestamp used to validate TEST_LABELS_ cache variables" FORCE)
endif()

######################################################################
message(STATUS "Ready to parse QMCPACK source tree")
######################################################################

add_subdirectory(external_codes)
add_subdirectory(src)
if(QMC_DOXYGEN)
  add_subdirectory(doxygen)
endif(QMC_DOXYGEN)

if(NOT QMC_BUILD_SANDBOX_ONLY)
  if(NOT QMC_NO_SLOW_CUSTOM_TESTING_COMMANDS)
    add_subdirectory(tests)
    add_subdirectory(examples)
  endif()
  #--------------------------------------------------------------------
  # INSTALL_NEXUS install Nexus alongside QMCPACK
  #--------------------------------------------------------------------
  if(QMC_INSTALL_NEXUS)
    add_subdirectory(nexus/nexus/tests)
    install(DIRECTORY ${qmcpack_SOURCE_DIR}/nexus/nexus DESTINATION ${CMAKE_INSTALL_PREFIX}/lib USE_SOURCE_PERMISSIONS PATTERN "__pycache__" EXCLUDE)
    set(QMCPACK_NEXUS_SCRIPTS qmca qmc-fit qdens qdens-radial)
    foreach(NEXUS_SCRIPT IN LISTS QMCPACK_NEXUS_SCRIPTS)
      install(CODE "execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink ../lib/nexus/bin/${NEXUS_SCRIPT} ${CMAKE_INSTALL_PREFIX}/bin/${NEXUS_SCRIPT})")
    endforeach()
    install(PROGRAMS ${qmcpack_SOURCE_DIR}/nexus/manual_install DESTINATION ${CMAKE_INSTALL_PREFIX}/lib RENAME nexus-setup-env)
  endif()
endif()
