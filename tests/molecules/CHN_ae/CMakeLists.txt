if(NOT QMC_COMPLEX)
  #
  # CHN molecular Cusp Correction test for all electron B3LYP using pyscf
  # This test checks VMC energy. The use of Jastrow increases sensitivity to bad Cusp parameters
  # Energy from pyscf: E=-93.4096773055448
  #
  #   "kinetic" " 93.179 0.045") # kinetic energy
  #   "totenergy" " -93.33934 0.00021 ") # total energy
  #   "eeenergy" " 55.2876 0.0013") # e-e energy
  #   "samples" "409600000 0") # samples

  list(APPEND CHN_SHORT "kinetic" "93.179 0.95") # kinetic energy
  list(APPEND CHN_SHORT "totenergy" "-93.33934 0.01") # total energy
  list(APPEND CHN_SHORT "eeenergy" "55.2876 0.06") # e-e energy
  list(APPEND CHN_SHORT "samples" "160000 0.0") # samples
  qmc_run_and_check(
    BASE_NAME short-chn_ae-sd_lcao_cuspCorrection_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/CHN_ae"
    INPUT_FILE vmc_short.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES CHN_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-chn_ae-sd_lcao_cuspCorrection_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/CHN_ae"
    INPUT_FILE vmcbatch_short.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES CHN_SHORT # VMC
  )

else()
  message(
    VERBOSE
    "Skipping CuspCorrection tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
