if(NOT QMC_COMPLEX)
  #
  # Li2 molecular dimer STO tests, all electron
  #   Reproduces UNR 1993
  #

  # Short tests
  list(APPEND LI2STOSJS_VMC_SCALARS "totenergy" "-14.947214  0.000502") # total energy
  list(APPEND LI2STOSJS_VMC_SCALARS "variance" "  0.170618  0.001035") # energy variance
  list(APPEND LI2STOSJS_DMC_SCALARS "totenergy" "-14.989438  0.000643") # total energy
  list(APPEND LI2STOSJS_DMC_SCALARS "variance" "  0.151118  0.000312") # energy variance

  qmc_run_and_check(
    BASE_NAME short-Li2_STO_ae-sd_lcao_jas-dmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Li2_STO_ae"
    INPUT_FILE Li2.STO.short.in.xml
    THREADS 16
    SERIES 0 2
    SCALAR_VALUES
      LI2STOSJS_VMC_SCALARS # VMC
      LI2STOSJS_DMC_SCALARS # DMC
  )

  qmc_run_and_check(
    BASE_NAME short-Li2_STO_ae-sd_lcao_jas-dmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Li2_STO_ae"
    INPUT_FILE Li2.STO.short-batch.in.xml
    THREADS 16
    SERIES 0 2
    SCALAR_VALUES
      LI2STOSJS_VMC_SCALARS # VMC
      LI2STOSJS_DMC_SCALARS # DMC
  )
  add_test_check_variable_population(short-Li2_STO_ae-sd_lcao_jas-dmcbatch-r1-t16 Li2.STO.short.s002.dmc.dat)

  qmc_run_and_check(
    BASE_NAME short-Li2_STO_ae-sd_lcao_jas-dmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Li2_STO_ae"
    INPUT_FILE Li2.STO.short.in.xml
    PROCS 4
    THREADS 4
    SERIES 0 2
    SCALAR_VALUES
      LI2STOSJS_VMC_SCALARS # VMC
      LI2STOSJS_DMC_SCALARS # DMC
  )

  qmc_run_and_check(
    BASE_NAME short-Li2_STO_ae-sd_lcao_jas-dmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Li2_STO_ae"
    INPUT_FILE Li2.STO.short-batch.in.xml
    PROCS 4
    THREADS 4
    SERIES 0 2
    SCALAR_VALUES
      LI2STOSJS_VMC_SCALARS # VMC
      LI2STOSJS_DMC_SCALARS # DMC
  )
  add_test_check_variable_population(short-Li2_STO_ae-sd_lcao_jas-dmcbatch-r4-t4 Li2.STO.short.s002.dmc.dat)

  # Long tests
  list(APPEND LI2STOSJL_VMC_SCALARS "totenergy" "-14.947214  0.000166") # total energy
  list(APPEND LI2STOSJL_VMC_SCALARS "variance" "  0.170618  0.000342") # energy variance
  list(APPEND LI2STOSJL_DMC_SCALARS "totenergy" "-14.989438  0.000212") # total energy
  list(APPEND LI2STOSJL_DMC_SCALARS "variance" "  0.151118  0.000103") # energy variance

  qmc_run_and_check(
    BASE_NAME long-Li2_STO_ae-sd_lcao_jas-dmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Li2_STO_ae"
    INPUT_FILE Li2.STO.long.in.xml
    THREADS 16
    SERIES 0 2
    SCALAR_VALUES
      LI2STOSJL_VMC_SCALARS # VMC
      LI2STOSJL_DMC_SCALARS # DMC
  )

  qmc_run_and_check(
    BASE_NAME long-Li2_STO_ae-sd_lcao_jas-dmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Li2_STO_ae"
    INPUT_FILE Li2.STO.long-batch.in.xml
    THREADS 16
    SERIES 0 2
    SCALAR_VALUES
      LI2STOSJL_VMC_SCALARS # VMC
      LI2STOSJL_DMC_SCALARS # DMC
  )

  foreach(PROCS 1 4)
    math(EXPR THREADS "16 / ${PROCS}")
    qmc_run_and_check(
      BASE_NAME short-Li2_STO_ae-sd_lcao_jas-dmcbatch_reconf
      BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
      INPUT_FILE Li2.STO.short-batch-reconfig.in.xml
      PROCS ${PROCS}
      THREADS ${THREADS}
      SERIES 0 2
      SCALAR_VALUES LI2STOSJS_VMC_SCALARS LI2STOSJS_DMC_SCALARS)
    add_test_check_fixed_population(short-Li2_STO_ae-sd_lcao_jas-dmcbatch_reconf-r${PROCS}-t${THREADS}
                                   Li2.STO.short.reconfig.s002.dmc.dat 1600)
  endforeach()

  qmc_run_and_check(
    BASE_NAME long-Li2_STO_ae-sd_lcao_jas-dmcbatch_reconf
    BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
    INPUT_FILE Li2.STO.long-batch-reconfig.in.xml
    THREADS 16
    SERIES 0 2
    SCALAR_VALUES LI2STOSJL_VMC_SCALARS LI2STOSJL_DMC_SCALARS)
  add_test_check_fixed_population(long-Li2_STO_ae-sd_lcao_jas-dmcbatch_reconf-r1-t16 Li2.STO.long.reconfig.s002.dmc.dat 1600)

else()
  message(VERBOSE "Skipping Li2_STO_ae tests because the basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
