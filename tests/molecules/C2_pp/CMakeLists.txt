if(NOT QMC_COMPLEX)

  #C2_PP test targets the Multideterminant route of the code. The wavefunction data is  stored in a XML format AND HDF5 Format. Both files should be run
  # Energy from QP: E=-10.9015995458600 Ha
  #
  #   "kinetic" " 7.74018 0.00065") # kinetic energy
  #   "totenergy" " -11.060274 0.000055 ") # total energy
  #   "eeenergy" " 12.14369 0.00036") # e-e energy
  #   "samples" "67174400 0") # samples

  list(APPEND C2_PP_MSDJ_SHORT "kinetic" "7.74018 0.012") # kinetic energy
  list(APPEND C2_PP_MSDJ_SHORT "totenergy" "-11.060274 0.00099") # total energy
  list(APPEND C2_PP_MSDJ_SHORT "eeenergy" "12.14369 0.0052") # e-e energy
  list(APPEND C2_PP_MSDJ_SHORT "samples" "160000 0.0") # samples
  qmc_run_and_check(
    BASE_NAME short-C2_pp-msd_lcao_H5_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmc_short_pp_msdj-H5.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-C2_pp-msd_lcao_H5_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmcbatch_short_pp_msdj-H5.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-C2_pp-msd_lcao_H5_no_precompute_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmc_short_pp_msd_no_precompute_jas-H5.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-C2_pp-msd_lcao_H5_no_precompute_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmcbatch_short_pp_msd_no_precompute_jas-H5.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-C2_pp-msd_lcao_XML_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmc_short_pp_msdj-XML.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_SHORT # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-C2_pp-msd_lcao_XML_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmcbatch_short_pp_msdj-XML.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_SHORT # VMC
  )

  list(APPEND C2_PP_MSDJ_LONG "kinetic" "7.74018 0.0034") # kinetic energy
  list(APPEND C2_PP_MSDJ_LONG "totenergy" "-11.060274 0.00037") # total energy
  list(APPEND C2_PP_MSDJ_LONG "eeenergy" "12.14369 0.0020") # e-e energy
  list(APPEND C2_PP_MSDJ_LONG "samples" "1280000 0.0") # samples
  qmc_run_and_check(
    BASE_NAME long-C2_pp-msd_lcao_H5_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmc_long_pp_msdj-H5.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_LONG # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-C2_pp-msd_lcao_H5_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmcbatch_long_pp_msdj-H5.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_LONG # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-C2_pp-msd_lcao_XML_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmc_long_pp_msdj-XML.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_LONG # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-C2_pp-msd_lcao_XML_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/C2_pp"
    INPUT_FILE vmcbatch_long_pp_msdj-XML.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES C2_PP_MSDJ_LONG # VMC
  )

  if(NOT QMC_MIXED_PRECISION)
    list(APPEND DET_C2_PP_MSDJ_PARAM CIcoeff_4 0.29020162 0.00001)
    list(APPEND DET_C2_PP_MSDJ_PARAM ud_4 0.47996413 0.00001)
    list(APPEND DET_C2_PP_MSDJ_PARAM udC_25 -4.40621245 0.00001)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      deterministic-C2_pp-msd_lcao_H5_jas-optbatch_param_grad
      BASE_DIR
      ${CMAKE_CURRENT_SOURCE_DIR}
      INPUT_FILE
      opt_det_pp_msdj-H5-param-grad.xml
      PROCS
      1
      THREADS
      1
      SERIES
      0
      EQUILIBRATION
      0
      SCALAR_VALUES
      DET_C2_PP_MSDJ_PARAM)
  endif()

else()
  message(VERBOSE "Skipping C2_pp tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
