if(NOT QMC_COMPLEX)

  # 2 water molecules far away test for Tmoves.
  # short tests
  list(APPEND H2OS2_DMCLA_SCALARS "totenergy" "-34.550288  0.0015") # total energy
  list(APPEND H2OS2_DMCLA_SCALARS "nonlocalecp" "3.7922 0.012") # non local ecp

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmc_la
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-LA.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCLA_SCALARS)

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_la
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-LA-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCLA_SCALARS)

  list(APPEND H2OS2_DMCTM0_SCALARS "totenergy" "-34.556348  0.0015") # total energy
  list(APPEND H2OS2_DMCTM0_SCALARS "nonlocalecp" "3.339723 0.012") # non local ecp

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmc_tm0
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-TM0.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCTM0_SCALARS)

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_tm0
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-TM0-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCTM0_SCALARS)

  list(APPEND H2OS2_DMCTM1_SCALARS "totenergy" "-34.560303  0.0015") # total energy
  list(APPEND H2OS2_DMCTM1_SCALARS "nonlocalecp" "3.177908 0.012") # non local ecp

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmc_tm1
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-TM1.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCTM1_SCALARS)

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_tm1
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-TM1-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCTM1_SCALARS)

  list(APPEND H2OS2_DMCTM3_SCALARS "totenergy" "-34.560980  0.0015") # total energy
  list(APPEND H2OS2_DMCTM3_SCALARS "nonlocalecp" "3.174425 0.018") # non local ecp

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmc_tm3
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-TM3.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCTM3_SCALARS)

  qmc_run_and_check(
    BASE_NAME short-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_tm3
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE short-H2O-TM3-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES H2OS2_DMCTM3_SCALARS)

  # long tests
  list(APPEND LONG_H2OS2_DMCLA_SCALARS "totenergy" "-34.550288  0.0005") # total energy
  list(APPEND LONG_H2OS2_DMCLA_SCALARS "nonlocalecp" "3.7922 0.0045") # non local ecp

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmc_la
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-LA.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCLA_SCALARS)

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_la
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-LA-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCLA_SCALARS)

  list(APPEND LONG_H2OS2_DMCTM0_SCALARS "totenergy" "-34.556348  0.0005") # total energy
  list(APPEND LONG_H2OS2_DMCTM0_SCALARS "nonlocalecp" "3.339723 0.0045") # non local ecp

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmc_tm0
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-TM0.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCTM0_SCALARS)

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_tm0
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-TM0-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCTM0_SCALARS)

  list(APPEND LONG_H2OS2_DMCTM1_SCALARS "totenergy" "-34.560303  0.0005") # total energy
  list(APPEND LONG_H2OS2_DMCTM1_SCALARS "nonlocalecp" "3.177908 0.0045") # non local ecp

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmc_tm1
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-TM1.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCTM1_SCALARS)

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_tm1
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-TM1-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCTM1_SCALARS)

  list(APPEND LONG_H2OS2_DMCTM3_SCALARS "totenergy" "-34.560980  0.0005") # total energy
  list(APPEND LONG_H2OS2_DMCTM3_SCALARS "nonlocalecp" "3.174425 0.0045") # non local ecp

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmc_tm3
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-TM3.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCTM3_SCALARS)

  qmc_run_and_check(
    BASE_NAME long-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_tm3
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/H2O_dimer_sep_pp"
    INPUT_FILE long-H2O-TM3-batch.xml
    THREADS 16
    SERIES 2
    SCALAR_VALUES LONG_H2OS2_DMCTM3_SCALARS)

  foreach(LENGTH short long)
    foreach(MOVE LA TM1)
      string(TOLOWER "${MOVE}" MOVE_SUFFIX)
      set(SCALARS H2OS2_DMC${MOVE}_SCALARS)
      if(LENGTH STREQUAL "long")
        set(SCALARS LONG_${SCALARS})
      endif()
      qmc_run_and_check(
        BASE_NAME ${LENGTH}-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_${MOVE_SUFFIX}_reconf
        BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
        INPUT_FILE ${LENGTH}-H2O-${MOVE}-batch-reconfig.xml
        THREADS 16
        SERIES 2
        SCALAR_VALUES ${SCALARS})
      add_test_check_fixed_population(${LENGTH}-H2O_dimer_sep_pp-sd_lcao_j3-dmcbatch_${MOVE_SUFFIX}_reconf-r1-t16
                                     H2O.reconfig.s002.dmc.dat 512)
    endforeach()
  endforeach()

else()
  message(
    VERBOSE
    "Skipping H2O_dimer_sep_pp tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
