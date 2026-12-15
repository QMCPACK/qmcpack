#############################################################
# Add tests to ctest
#############################################################

include("${qmcpack_SOURCE_DIR}/CMake/python.cmake")

message("Adding estimator tests for QMCPACK")

if(NOT TEST_MAX_PROCS)
  set(TEST_MAX_PROCS 16)
  message("TEST_MAX_PROCS was unset. Set to 16")
endif()

set(QMCAPP_ERR "")
if((NOT ${TEST_MAX_PROCS}) OR (${TEST_MAX_PROCS} STREQUAL ""))
  set(QMCAPP_ERR "${QMCAPP_ERR}  TEST_MAX_PROCS not set: '${TEST_MAX_PROCS}'\n")
endif()
#
#
if(NOT ${QMCAPP_ERR} STREQUAL "")
  message("${QMCAPP_ERR}  skipping tests")
endif()

check_python_reqs("numpy;h5py" estimator-skinetic add_tests)

if(add_tests)
  qmc_run_and_check(
    BASE_NAME deterministic-estimator-skinetic
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/skinetic"
    INPUT_FILE vmc.xml
    THREADS 16
    CHECK_SCRIPT skinetic_check.py)
endif()

check_python_reqs("numpy;h5py" estimator-latdev add_tests)

if(add_tests)
  qmc_run_and_check(
    BASE_NAME deterministic-estimator-latdev
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/latdev"
    INPUT_FILE vmc.xml
    THREADS 16
    CHECK_SCRIPT latdev_check.py)
endif()

check_python_reqs("numpy;h5py" estimator-latdev-free add_tests)

if(add_tests)
  qmc_run_and_check(
    BASE_NAME short-estimator-latdev-free
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/latdev/free"
    INPUT_FILE two.xml
    THREADS 16
    CHECK_SCRIPT flatdev.py)
endif()

check_python_reqs("numpy;h5py" estimator-sofk add_tests)

if(add_tests)
  qmc_run_and_check(
    BASE_NAME deterministic-estimator-sofk_pbyp
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/sofk"
    INPUT_FILE pbyp_dat-h5.xml
    THREADS 16)
  add_test_check_script(
    deterministic-estimator-sofk_pbyp-r1-t16
    check_properties_h5dat.py
    CHECK_SUFFIX properties
    CHECK_ARGS dat-h5_pbyp)
  add_test_check_script(
    deterministic-estimator-sofk_pbyp-r1-t16
    check_collectables_h5dat.py
    CHECK_SUFFIX collectables
    CHECK_ARGS dat-h5_pbyp)

  qmc_run_and_check(
    BASE_NAME deterministic-estimator-sofk_allp
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/sofk"
    INPUT_FILE allp_dat-h5.xml
    THREADS 16)
  add_test_check_script(
    deterministic-estimator-sofk_allp-r1-t16
    check_properties_h5dat.py
    CHECK_SUFFIX properties
    CHECK_ARGS dat-h5_allp)
  add_test_check_script(
    deterministic-estimator-sofk_allp-r1-t16
    check_collectables_h5dat.py
    CHECK_SUFFIX collectables
    CHECK_ARGS dat-h5_allp)

  if(NOT QMC_MIXED_PRECISION)
    qmc_run_and_check(
      BASE_NAME deterministic-estimator-acforce-legacy
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/acforce"
      INPUT_FILE vmc.legacy.in.xml
      THREADS 16
      CHECK_SCRIPT check_forces.py)
    qmc_run_and_check(
      BASE_NAME deterministic-estimator-acforce-fast
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/acforce"
      INPUT_FILE vmc.fast.in.xml
      THREADS 16
      CHECK_SCRIPT check_forces.py
      CHECK_ARGS vmc.fast.s000.scalar.dat)
  else()
    message(VERBOSE "Skipping deterministic-estimator-acforce tests in mixed precision builds (QMC_MIXED_PRECISION=1)")
  endif()
endif()

# ACStress (zero-variance zero-bias stress).  Complex builds use the twisted strained plane-wave orbitals, real builds
# the Gamma point ones; like acforce it is skipped in mixed precision.  The orbital file and the pseudopotential are
# shared with tests/solids and tests/pseudopotentials_for_tests to avoid copies.
if(NOT QMC_MIXED_PRECISION)
  if(QMC_COMPLEX)
    set(acstress_build complex)
    set(acstress_orbitals "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1_pp_strained_cplx/pwscf.pwscf.h5")
  else()
    set(acstress_build real)
    set(acstress_orbitals "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1_pp_strained_gamma/pwscf.pwscf.h5")
  endif()
  foreach(acstress_driver legacy batch)
    set(acstress_name deterministic-estimator-acstress-${acstress_driver})
    qmc_run_and_check(
      BASE_NAME ${acstress_name}
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/estimator/acstress"
      INPUT_FILE vmc.${acstress_driver}.in.xml
      THREADS 2
      CHECK_SCRIPT check_stress.py
      CHECK_ARGS ${acstress_driver} ${acstress_build})
    symlink_list_of_files("${acstress_orbitals};${qmcpack_SOURCE_DIR}/tests/pseudopotentials_for_tests/C.ccECP.xml"
                          "${CMAKE_CURRENT_BINARY_DIR}/${acstress_name}-r1-t2")
  endforeach()
else()
  message(VERBOSE "Skipping deterministic-estimator-acstress tests (not supported in mixed precision)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
