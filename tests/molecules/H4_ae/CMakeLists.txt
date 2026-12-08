if(NOT QMC_COMPLEX)
  #
  # 4 H atom cluster gaussian tests, all electron
  # Also check results for different number of mpi tasks and threads keeping total constant
  #
  list(APPEND H4_OPT_SCALARS "totenergy" "-2.140786 0.0009") # total energy

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_linear
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-linear.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_linear
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-linear.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )


  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_linear_rescale
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-linear-rescale.xml
    PROCS 4
    THREADS 4
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_linear_rescale
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-linear-rescale.xml
    PROCS 4
    THREADS 4
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )


  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_linear_linemin
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-linear-linemin.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_linear_linemin
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-linear-linemin.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )


  if(NOT MIXED_PRECISION)
    check_python_reqs(h5py deterministic-H4-descent-vp ADD_DESCENT_VP_TESTS)

    set(H4_DETERMINISTIC_BATCHED_DESCENT_TEST deterministic-H4_ae-msd_lcao_jas-optbatch_descent_r1_t4)
    set(H4_DETERMINISTIC_BATCHED_DESCENT_TEST_ADDED FALSE)
    run_qmc_app(
      ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}
      "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
      1
      4
      H4_DETERMINISTIC_BATCHED_DESCENT_TEST_ADDED
      det-optm-batched-descent.xml)

    if(H4_DETERMINISTIC_BATCHED_DESCENT_TEST_ADDED)
      add_test(
        NAME ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}-energy
        COMMAND
          ${Python3_EXECUTABLE} ${qmcpack_SOURCE_DIR}/tests/scripts/check_scalars.py --ns 3 --series 1 -p
          det-H4-batched-descent -e 0 --le "-1.2857706733 0.000001"
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}")

      add_test(
        NAME ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}-coefficients
        COMMAND
          ${Python3_EXECUTABLE} ${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae/check_h4_descent.py
          det-H4-batched-descent.s000.opt.xml reference.det-H4-batched-descent.s000.opt.xml
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}")

      set_tests_properties(
        ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}-energy ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}-coefficients
        PROPERTIES DEPENDS ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST} LABELS
                   "QMCPACK-checking-results;deterministic")

      if(ADD_DESCENT_VP_TESTS)
        add_test(
          NAME ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}-vp-h5
          COMMAND
            ${Python3_EXECUTABLE} ${qmcpack_SOURCE_DIR}/tests/scripts/check_vp_h5.py
            det-H4-batched-descent.s000.vp.h5 det-H4-batched-descent.s000.opt.xml
          WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}")
        set_tests_properties(
          ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST}-vp-h5
          PROPERTIES DEPENDS ${H4_DETERMINISTIC_BATCHED_DESCENT_TEST} LABELS
                     "QMCPACK-checking-results;deterministic")
      endif()
    endif()
  endif()

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_OneShiftOnly
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-OneShiftOnly.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_OneShiftOnly
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-OneShiftOnly.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-OneShiftOnly.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-OneShiftOnly.xml
    PROCS 2
    THREADS 4
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-OneShiftOnly.xml
    PROCS 3
    THREADS 2
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )

  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly_general
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-OneShiftOnly-general.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS # OPT step 5
  )

  list(APPEND H4_OPT_SCALARS_ONLY_JAS "totenergy" "-2.066504 0.0009") # total energy
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_OneShiftOnly_onlyjas
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-OneShiftOnly-onlyjas.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS_ONLY_JAS # OPT step 5
  )
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly_onlyjas
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-OneShiftOnly-onlyjas.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS_ONLY_JAS # OPT step 5
  )


  list(APPEND H4_OPT_SCALARS_ONLY_MSD "totenergy" "-2.138635 0.0009") # total energy
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-opt_OneShiftOnly_onlymsd
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-OneShiftOnly-onlymsd.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS_ONLY_MSD # OPT step 5
  )
  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly_onlymsd
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-batch-OneShiftOnly-onlymsd.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 5
    SCALAR_VALUES H4_OPT_SCALARS_ONLY_MSD # OPT step 5
  )


  qmc_run_and_check(
    BASE_NAME short-H4_ae-msd_lcao_jas-optbatch_OneShiftOnly_multistep
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE optm-OneShiftOnly-multistep.xml
    THREADS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 11
    SCALAR_VALUES H4_OPT_SCALARS_ONLY_MSD # OPT step 011
  )

  qmc_run_and_check(
    BASE_NAME deterministic-input_check-invalid_variational_subset
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    INPUT_FILE det-input-check-optm-invalid-subset.xml
    PROCS 2
    SHOULD_SUCCEED FALSE)

  run_qmc_app(
    deterministic-H4_ae-msd_lcao_jas-opt_eigenvalue_choice
    "${qmcpack_SOURCE_DIR}/tests/molecules/H4_ae"
    1
    1
    TEST_ADDED_EIGENVALUE_CHOICE
    det-check-eigenvalue-choice.xml
    )
  # Check that the general eigenvalue solver was chosen. Overwrite the usual passing regular expression.
  set_property(TEST deterministic-H4_ae-msd_lcao_jas-opt_eigenvalue_choice PROPERTY PASS_REGULAR_EXPRESSION "Using generalized eigenvalue solver")
  if (NOT ${SUCCESS_STATUS_MP})
    set_property(TEST deterministic-H4_ae-msd_lcao_jas-opt_eigenvalue_choice PROPERTY WILL_FAIL TRUE)
  endif()

else()
  message(VERBOSE "Skipping H4_ae tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
