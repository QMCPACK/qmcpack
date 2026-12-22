# Reference VMC run in qmc-ref "-10.495941  0.000073"
list(APPEND DIAMOND_SCALARS "totenergy" "-10.495941 0.0065")
list(APPEND DIAMOND_SCALARS "kinetic" "11.51198 0.078")
list(APPEND DIAMOND_SCALARS "potential" "-22.00792 0.079")
list(APPEND DIAMOND_SCALARS "eeenergy" "-2.68548 0.018")
list(APPEND DIAMOND_SCALARS "ionion" "-12.77566 0.0001")
list(APPEND DIAMOND_SCALARS "localecp" "-7.2011 0.090")
list(APPEND DIAMOND_SCALARS "nonlocalecp" "0.65437 0.024")
list(APPEND DIAMOND_SCALARS "samples" "16000 0.0")

qmc_run_and_check(
  BASE_NAME short-diamondC_1x1x1_pp-sd_lcao_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE qmc_short.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES DIAMOND_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-diamondC_1x1x1_pp-sd_lcao_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE qmc_short_vmcbatch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES DIAMOND_SCALARS # VMC
)

#
# Long tests
#

list(APPEND LONG_DIAMOND_SCALARS "totenergy" "-10.495941 0.0017")
list(APPEND LONG_DIAMOND_SCALARS "samples" "160000 0.0")
qmc_run_and_check(
  BASE_NAME long-diamondC_1x1x1_pp-sd_lcao_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE qmc_long.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_DIAMOND_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-diamondC_1x1x1_pp-sd_lcao_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE qmc_long_vmcbatch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES LONG_DIAMOND_SCALARS # VMC
)

# Reference DMC run in qmc-ref "-10.532497 0.000470"
list(APPEND LONG_DIAMOND_DMC_SCALARS "totenergy" "-10.532497 0.006127")

qmc_run_and_check(
  BASE_NAME long-diamondC_1x1x1_pp-sd_lcao_jas-dmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE qmc_long_vmc_dmc.in.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES LONG_DIAMOND_DMC_SCALARS # DMC
)

qmc_run_and_check(
  BASE_NAME long-diamondC_1x1x1_pp-sd_lcao_jas-dmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE qmc_long_vmcbatch_dmcbatch.in.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES LONG_DIAMOND_DMC_SCALARS # DMC
)

# Deterministic test
if(QMC_MIXED_PRECISION)
  list(APPEND DET_DIAMOND_SCALARS "totenergy" "-10.26910069 0.000222")
  list(APPEND DET_DIAMOND_SCALARS "kinetic" "10.15426733 0.000221")
  list(APPEND DET_DIAMOND_SCALARS "potential" "-20.42328009 0.000005")
  list(APPEND DET_DIAMOND_SCALARS "eeenergy" "-1.329163913 0.000003")
  list(APPEND DET_DIAMOND_SCALARS "ionion" "-12.77566507 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "localecp" "-6.762353003 0.000007")
  list(APPEND DET_DIAMOND_SCALARS "nonlocalecp" "0.44390473 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "samples" "9 0.0")
else()
  list(APPEND DET_DIAMOND_SCALARS "totenergy" "-10.26894006 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "kinetic" "10.15433651 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "potential" "-20.42327657 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "eeenergy" "-1.32916126 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "ionion" "-12.77566743 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "localecp" "-6.76235283 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "nonlocalecp" "0.44390498 0.000001")
  list(APPEND DET_DIAMOND_SCALARS "samples" "9 0.0")
endif()

qmc_run_and_check(
  BASE_NAME deterministic-diamondC_1x1x1_pp-sd_lcao_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE det_qmc.in.xml
  SERIES 0
  SCALAR_VALUES DET_DIAMOND_SCALARS # VMC
)

if(QMC_MIXED_PRECISION)
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "totenergy" "-10.82674512 0.000222")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "kinetic" "12.23702380 0.000221")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "potential" "-23.06376891 0.000015")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "eeenergy" "-3.00267948 0.000003")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "ionion" "-12.77566507 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "localecp" "-7.99462588 0.00002")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "nonlocalecp" "0.70920650 0.00001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "samples" "9 0.0")
else()
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "totenergy" "-10.82674404 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "kinetic" "12.23702514 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "potential" "-23.06376918 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "eeenergy" "-3.00267968 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "ionion" "-12.77566743 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "localecp" "-7.99462875 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "nonlocalecp" "0.70920645 0.000001")
  list(APPEND DET_DIAMOND_VMCBATCH_SCALARS "samples" "9 0.0")
endif()

qmc_run_and_check(
  BASE_NAME deterministic-diamondC_1x1x1_pp-sd_lcao_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp"
  INPUT_FILE det_qmc_vmcbatch.in.xml
  SERIES 0
  SCALAR_VALUES DET_DIAMOND_VMCBATCH_SCALARS # VMC
)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
