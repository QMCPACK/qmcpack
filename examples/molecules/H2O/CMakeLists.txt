# Test example

if(NOT QMC_COMPLEX)

  list(APPEND H2O_SCALARS "totenergy" "-17.26138 .006") # total energy

  qmc_run_and_check(
    BASE_NAME example-H2O_pp-sd_lcao_hf_jas-vmcbatch_dmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/examples/molecules/H2O"
    INPUT_FILE simple-H2O.xml
    SERIES 2
    SCALAR_VALUES H2O_SCALARS # check the DMC data
  )
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
