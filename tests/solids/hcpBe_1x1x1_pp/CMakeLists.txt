list(APPEND HCP_BE_SCALARS "totenergy" "-1.481656 0.0005")
list(APPEND HCP_BE_SCALARS "samples" "416000 0.0")
#  LIST(APPEND HCP_BE_SCALARS "flux" "0.0 0.003")

qmc_run_and_check(
  BASE_NAME short-hcpBe_1x1x1_pp-sd_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/hcpBe_1x1x1_pp"
  INPUT_FILE qmc_short.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HCP_BE_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-hcpBe_1x1x1_pp-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/hcpBe_1x1x1_pp"
  INPUT_FILE qmc_short_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HCP_BE_SCALARS # VMC
)

#
# Long test
#

list(APPEND LONG_HCP_BE_SCALARS "totenergy" "-1.481656 0.000017")
list(APPEND LONG_HCP_BE_SCALARS "samples" "399360000 0.0")
list(APPEND LONG_HCP_BE_SCALARS "flux" "0.0 0.0001")

qmc_run_and_check(
  BASE_NAME long-hcpBe_1x1x1_pp-sd_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/hcpBe_1x1x1_pp"
  INPUT_FILE qmc_long.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_HCP_BE_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-hcpBe_1x1x1_pp-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/hcpBe_1x1x1_pp"
  INPUT_FILE qmc_long_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_HCP_BE_SCALARS # VMC
)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
