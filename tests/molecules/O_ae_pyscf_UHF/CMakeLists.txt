if(NOT QMC_COMPLEX)
  #
  # O triplet UHF molecule gaussian tests, all electron using pyscf
  # Also check results for different number of mpi tasks and threads keeping total constant
  # Energy from Pyscf: E=-74.7923237196089
  #
  #   "kinetic" "74.7451 0.0018") # kinetic energy
  #   "totenergy" "-74.793488 0.000038 ") # total energy
  #   "eeenergy" "28.483604 0.000065") # e-e energy
  #   "samples" "98304000000 0.0") # samples

  list(APPEND O_UHF_SHORT "kinetic" "74.7451  0.39") # kinetic energy
  list(APPEND O_UHF_SHORT "totenergy" "-74.793488 0.0075") # total energy
  list(APPEND O_UHF_SHORT "eeenergy" "28.483604 0.011") # e-e energy
  list(APPEND O_UHF_SHORT "samples" "9600000 0.0") # samples
  qmc_run_and_check(
    BASE_NAME short-O_ae-sd_lcao_uhf_pyscf_noj-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/O_ae_pyscf_UHF"
    INPUT_FILE vmc_short_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES O_UHF_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-O_ae-sd_lcao_uhf_pyscf_noj-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/O_ae_pyscf_UHF"
    INPUT_FILE vmcbatch_short_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES O_UHF_SHORT # VMC
  )

  list(APPEND O_UHF_LONG "kinetic" "74.7451 0.057") # kinetic energy
  list(APPEND O_UHF_LONG "totenergy" "-74.793488 0.0010") # total energy
  list(APPEND O_UHF_LONG "eeenergy" "28.483604 0.0018") # e-e energy
  list(APPEND O_UHF_LONG "samples" "96000000 0.0") # samples
  qmc_run_and_check(
    BASE_NAME long-O_ae-sd_lcao_uhf_pyscf_noj-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/O_ae_pyscf_UHF"
    INPUT_FILE vmc_long_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES O_UHF_LONG # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-O_ae-sd_lcao_uhf_pyscf_noj-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/O_ae_pyscf_UHF"
    INPUT_FILE vmcbatch_long_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES O_UHF_LONG # VMC
  )

else()
  message(VERBOSE
          "Skipping O_ae_uhf tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
