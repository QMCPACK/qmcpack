if(NOT QMC_COMPLEX)

  # 4 H atom cluster gaussian tests, all electron
  #
  # H4 Multi-Slater Jastrow wfn. Fixed CI and J parameters but the orbitals are allowed to relax
  #
  list(APPEND H4_MSD_OPT_ORB_SCALARS "totenergy" "-2.160310 0.001") # total energy

  qmc_run_and_check(
    BASE_NAME short-H4-msd_lcao-opt_orb
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_msd_ae"
    INPUT_FILE H4_msd_opt_orb.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 4
    SCALAR_VALUES H4_MSD_OPT_ORB_SCALARS # OPT step 4
  )
  qmc_run_and_check(
    BASE_NAME short-H4-msd_lcao-optbatch_orb
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H4_msd_ae"
    INPUT_FILE H4_msd_optbatch_orb.xml
    PROCS 16
    SHOULD_SUCCEED ${SUCCESS_STATUS_MP}
    SERIES 4
    SCALAR_VALUES H4_MSD_OPT_ORB_SCALARS # OPT step 4
  )

else()
  message(VERBOSE
          "Skipping H4_msd_ae tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
