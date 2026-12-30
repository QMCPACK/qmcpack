list(APPEND MONO_O_SCALARS "totenergy" "-31.776596 0.006")
list(APPEND MONO_O_SCALARS "samples" "64000 0.0")
#  LIST(APPEND MONO_O_SCALARS "flux" "0.0 0.5")

qmc_run_and_check(
  BASE_NAME short-monoO_1x1x1_pp-sd_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_short.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES MONO_O_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-monoO_1x1x1_pp-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_short_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES MONO_O_SCALARS # VMC
)

list(APPEND MONO_O_J3_SCALARS "totenergy" "-31.913838 0.0025")
list(APPEND MONO_O_J3_SCALARS "samples" "204800 0.0")
qmc_run_and_check(
  BASE_NAME short-monoO_1x1x1_pp-sd_j3-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_j3_short.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES MONO_O_J3_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-monoO_1x1x1_pp-sd_j3-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_j3_short_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES MONO_O_J3_SCALARS # VMC
)

#
# Long test
#

list(APPEND LONG_MONO_O_SCALARS "totenergy" "-31.776596 0.0002")
list(APPEND LONG_MONO_O_SCALARS "samples" "61440000 0.0")
list(APPEND LONG_MONO_O_SCALARS "flux" "0.0 0.05")

qmc_run_and_check(
  BASE_NAME long-monoO_1x1x1_pp-sd_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_long.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_MONO_O_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-monoO_1x1x1_pp-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_long_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_MONO_O_SCALARS # VMC
)

list(APPEND LONG_MONO_O_J3_SCALARS "totenergy" "-31.913838 0.0008")
list(APPEND LONG_MONO_O_J3_SCALARS "samples" "2048000 0.0")
list(APPEND LONG_MONO_O_J3_SCALARS "flux" "0.0 0.27")

qmc_run_and_check(
  BASE_NAME long-monoO_1x1x1_pp-sd_j3-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_j3_long.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_MONO_O_J3_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-monoO_1x1x1_pp-sd_j3-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/monoO_1x1x1_pp"
  INPUT_FILE qmc_j3_long_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_MONO_O_J3_SCALARS # VMC
)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
