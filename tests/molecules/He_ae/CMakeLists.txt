# Deterministic test for QMC optimizer

if(MIXED_PRECISION)
  message(VERBOSE "Skipping optimizer deterministic He tests in mixed precision (QMC_MIXED_PRECISION=1)")
else()
  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-opt
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_opt.xml
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_opt -r reference.det_He_opt.s001.opt.xml)

  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-opt
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_opt_mwalkers.xml
    THREADS 16
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_opt_mwalkers -r reference.det_He_opt_mwalkers_1-16.s001.opt.xml)

  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-opt
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_opt_mwalkers.xml
    PROCS 2
    THREADS 3
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_opt_mwalkers -r reference.det_He_opt_mwalkers_2-3.s001.opt.xml)

  list(APPEND He_VMC_SCALARS "totenergy" "-3.25291030 0.000001")

  list(APPEND He_VMC_MWALKERS_1-16_SCALAR "totenergy" "-2.84983901 0.000001")

  list(APPEND He_VMC_MWALKERS_2-3_SCALAR "totenergy" "-2.81743526 0.000001")

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-opt_vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_opt.xml
    SERIES 2
    SCALAR_VALUES He_VMC_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-opt_vmc_mwalkers
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_opt_mwalkers.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES He_VMC_MWALKERS_1-16_SCALAR # VMC
  )

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-opt_vmc_mwalkers
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_opt_mwalkers.xml
    PROCS 2
    THREADS 3
    SERIES 2
    SCALAR_VALUES He_VMC_MWALKERS_2-3_SCALAR # VMC
  )

  # Test batched version of optimizer

  list(APPEND He_batch_VMC_SCALARS "totenergy" "-3.25291030 0.000001")

  list(APPEND He_batch_VMC_MWALKERS_1-16_SCALARS "totenergy" "-2.82592127 0.000001")

  list(APPEND He_batch_VMC_MWALKERS_2-3_SCALARS "totenergy" "-2.92537421 0.000001")

  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch.xml
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_optbatch -r reference.det_He_opt.s001.opt.xml)

  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_empty_crowds
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch_empty_crowds.xml
    THREADS 2
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_optbatch_empty_crowds -r reference.det_He_opt.s001.opt.xml)

  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_mwalkers
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch_mwalkers.xml
    THREADS 16
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_optbatch_mwalkers -r reference.det_He_optbatch_mwalkers_1-16.s001.opt.xml)

  simple_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_mwalkers
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch_mwalkers.xml
    PROCS 2
    THREADS 3
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_He_optbatch_mwalkers -r reference.det_He_optbatch_mwalkers_2-3.s001.opt.xml)

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch.xml
    SERIES 2
    SCALAR_VALUES He_batch_VMC_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_vmcbatch_empty_crowds
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch_empty_crowds.xml
    THREADS 2
    SERIES 2
    SCALAR_VALUES He_batch_VMC_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_vmcbatch_mwalkers
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch_mwalkers.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES He_batch_VMC_MWALKERS_1-16_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME deterministic-He_ae-sd_lcao_jas-optbatch_vmcbatch_mwalkers
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    INPUT_FILE det_He_optbatch_mwalkers.xml
    PROCS 2
    THREADS 3
    SERIES 2
    SCALAR_VALUES He_batch_VMC_MWALKERS_2-3_SCALARS # VMC
  )

  set(HE_OPTBATCH_RUNTIME_TEST deterministic-He_ae-sd_lcao_jas-optbatch_cpu_limit)
  run_qmc_app(
    ${HE_OPTBATCH_RUNTIME_TEST}
    "${qmcpack_SOURCE_DIR}/tests/molecules/He_ae"
    1
    1
    HE_OPTBATCH_RUNTIME_TEST_ADDED
    det_He_optbatch_cpu_limit.xml)
  if(HE_OPTBATCH_RUNTIME_TEST_ADDED)
    set_tests_properties(
      ${HE_OPTBATCH_RUNTIME_TEST}
      PROPERTIES TIMEOUT 120 PASS_REGULAR_EXPRESSION
                 "Insufficient time for the current optimization iteration. Stopping before optimization iteration [1-9][0-9]*(.|\\n)*QMCPACK execution completed successfully")
    add_test_check_file_existence(${HE_OPTBATCH_RUNTIME_TEST} det_He_optbatch_cpu_limit.s000.opt.xml TRUE)
  endif()
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
