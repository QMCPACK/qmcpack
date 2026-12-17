if(NOT MIXED_PRECISION)

  if(NOT QMC_COMPLEX)
    set(OFEXT "_real")
  else()
    set(OFEXT "_comp")
  endif()

  qmc_run_and_check(
    BASE_NAME short-bccH_2x2x2_ae-sd_jas-grad_lap
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE grad_lap.xml
    CHECK_SCRIPT check_grad_lap.py)

  qmc_run_and_check(
    BASE_NAME short-bccH_2x2x2_ae-sd_jas-deriv
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE deriv.xml
    CHECK_SCRIPT check_deriv.py)

  qmc_run_and_check(
    BASE_NAME short-bccH_2x2x2_ae_gamma-sd_jas-deriv
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE gamma_deriv.xml
    CHECK_SCRIPT check_deriv.py)

  # Batched backflow is supported by the batched optimization and VMC drivers.
  if(QMC_COMPLEX)
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "totenergy" "-7.62121181 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "kinetic" "11.22340468 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "potential" "-18.84461649 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "eeenergy" "-6.40735757 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "ionion" "-10.94265701 0.00001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "samples" "9 0.0")
  else()
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "totenergy" "-3.96816375 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "kinetic" "11.05092299 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "potential" "-15.01908674 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "eeenergy" "-4.70764480 0.0001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "ionion" "-10.94265701 0.00001")
    list(APPEND DET_BCCH_OPTBATCH_SCALARS "samples" "9 0.0")
  endif()

  qmc_run_and_check(
    BASE_NAME deterministic-bccH_2x2x2_ae-sd_bf_jas-optbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE det_qmc-bf-optbatch.in.xml
    SERIES 2
    SCALAR_VALUES DET_BCCH_OPTBATCH_SCALARS # VMC
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_qmc-bf-optbatch -r ./qmc-ref/ref_det_qmc-bf-optbatch${OFEXT}.s001.opt.xml)

  list(APPEND SHORT_BCCH_SCALARS "totenergy" "-6.60791746 0.0163198")
  list(APPEND SHORT_BCCH_SCALARS "kinetic" "11.38644428 0.0049810")
  list(APPEND SHORT_BCCH_SCALARS "potential" "-17.99436173 0.017268")
  list(APPEND SHORT_BCCH_SCALARS "eeenergy" "-6.20440454 0.0094955")
  list(APPEND SHORT_BCCH_SCALARS "ionion" "-10.94265693 0.000001")
  list(APPEND SHORT_BCCH_SCALARS "samples" "64000 0.000000")

  qmc_run_and_check(
    BASE_NAME short-bccH_2x2x2_ae-sd_bf_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE qmc-short-bf.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES SHORT_BCCH_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-bccH_2x2x2_ae-sd_bf_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE qmc-short-bf-batch.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES SHORT_BCCH_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-bccH_2x2x2_ae-sd_pw_bf_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_2x2x2_ae"
    INPUT_FILE qmc-short-bf-pw-batch.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES SHORT_BCCH_SCALARS # VMC
  )

else()
  message(VERBOSE "Skipping bccH_2x2x2_ae derivative and optimization tests in mixed precision (QMC_MIXED_PRECISION=1)")
endif(NOT MIXED_PRECISION)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
