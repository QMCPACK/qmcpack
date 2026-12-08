if(NOT MIXED_PRECISION)
  simple_run_and_check(
    BASE_NAME short-bccH_3x3x3_ae-sd_jas-deriv
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
    INPUT_FILE deriv.xml
    CHECK_SCRIPT check_deriv.py)

  simple_run_and_check(
    BASE_NAME short-bccH_3x3x3_ae-sd_jas-grad_lap
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
    INPUT_FILE grad_lap.xml
    CHECK_SCRIPT check_grad_lap.py)

  simple_run_and_check(
    BASE_NAME short-bccH_3x3x3_ae_gamma-sd_jas-deriv
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
    INPUT_FILE gamma_deriv.xml
    CHECK_SCRIPT check_deriv.py)

  simple_run_and_check(
    BASE_NAME short-bccH_3x3x3_not_orth_ae-sd_jas-deriv
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
    INPUT_FILE not-orth_deriv.xml
    CHECK_SCRIPT check_deriv.py)
else()
  message(VERBOSE "Skipping bccH_3x3x3_ae derivative tests in mixed precision (QMC_MIXED_PRECISION=1)")
endif(NOT MIXED_PRECISION)

list(APPEND SHORT_BCCH333_SCALARS "totenergy" "-28.88967350 0.1")
list(APPEND SHORT_BCCH333_SCALARS "kinetic" "38.55257604 0.5")
list(APPEND SHORT_BCCH333_SCALARS "potential" "-67.97693634 0.5")
list(APPEND SHORT_BCCH333_SCALARS "eeenergy" "-22.90804712 0.1")
list(APPEND SHORT_BCCH333_SCALARS "ionion" "-36.93144136 0.000001")
list(APPEND SHORT_BCCH333_SCALARS "samples" "1600 0.000000")

qmc_run_and_check(
  BASE_NAME short-bccH_3x3x3_ae-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
  INPUT_FILE qmc-short-bf.in.xml
  THREADS 4
  SERIES 0
  SCALAR_VALUES SHORT_BCCH333_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-bccH_3x3x3_ae-sd_bf_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
  INPUT_FILE qmc-short-bf-batch.in.xml
  THREADS 4
  SERIES 0
  SCALAR_VALUES SHORT_BCCH333_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-bccH_3x3x3_ae-sd_pw_bf_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
  INPUT_FILE qmc-short-bf-pw-batch.in.xml
  THREADS 4
  SERIES 0
  SCALAR_VALUES SHORT_BCCH333_SCALARS # VMC
)

list(APPEND DET_BCCH333_SCALARS "totenergy" "-29.43672031 0.5")
list(APPEND DET_BCCH333_SCALARS "kinetic" "33.78052518 2.5")
list(APPEND DET_BCCH333_SCALARS "potential" "-63.21724549 2.5")
list(APPEND DET_BCCH333_SCALARS "eeenergy" "-22.83921666 1.0")
list(APPEND DET_BCCH333_SCALARS "ionion" "-36.93144136 0.000001")
list(APPEND DET_BCCH333_SCALARS "samples" "20 0.000000")

qmc_run_and_check(
  BASE_NAME deterministic-bccH_3x3x3_ae-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
  INPUT_FILE det-qmc-bf.in.xml
  SERIES 0
  SCALAR_VALUES DET_BCCH333_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME deterministic-bccH_3x3x3_ae-sd_bf_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccH_3x3x3_ae"
  INPUT_FILE det-qmc-bf-batch.in.xml
  SERIES 0
  SCALAR_VALUES DET_BCCH333_SCALARS # VMC
)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
