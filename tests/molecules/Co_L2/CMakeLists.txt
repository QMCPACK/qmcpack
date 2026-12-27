if(NOT QMC_COMPLEX)
  if(NOT QMC_MIXED_PRECISION)
    #
    #  Co atom L2 tests
    #

    #
    # Deterministic tests
    #

    list(APPEND DET_CO_L2_STD_VMC_1_1_SCALARS "totenergy" "-144.46113333 0.000001")
    list(APPEND DET_CO_L2_STD_VMC_1_1_SCALARS "kinetic" "  52.20699764 0.000001")
    list(APPEND DET_CO_L2_STD_VMC_1_1_SCALARS "potential" "-196.66813096 0.000001")
    list(APPEND DET_CO_L2_STD_VMC_1_1_SCALARS "localecp" "-266.85397100 0.000001")
    list(APPEND DET_CO_L2_STD_VMC_1_1_SCALARS "samples" " 768.00000000 0.000001")

    list(APPEND DET_CO_L2_STD_DMC_1_1_SCALARS "totenergy" "-145.07726145 0.000001")
    list(APPEND DET_CO_L2_STD_DMC_1_1_SCALARS "kinetic" "  75.69234768 0.000001")
    list(APPEND DET_CO_L2_STD_DMC_1_1_SCALARS "potential" "-220.76960913 0.000001")
    list(APPEND DET_CO_L2_STD_DMC_1_1_SCALARS "localecp" "-297.60619331 0.000001")
    list(APPEND DET_CO_L2_STD_DMC_1_1_SCALARS "samples" "1127.00000000 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-Co_L2_std-sd_lcao_jas-vmc_dmc
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Co_L2"
      INPUT_FILE det_dmc_std_diff.in.xml
      SERIES 0 1
      SCALAR_VALUES
        DET_CO_L2_STD_VMC_1_1_SCALARS # VMC
        DET_CO_L2_STD_DMC_1_1_SCALARS # DMC
    )

    list(APPEND DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS "totenergy" "-144.30217710 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS "kinetic" "51.86904420 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS "potential" "-196.17122130 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS "localecp" "-269.04428919 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS "samples" "768.00000000 0.000001")

    list(APPEND DET_CO_L2_STD_BATCHED_DMC_1_1_SCALARS "totenergy" "-145.21780084 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_DMC_1_1_SCALARS "kinetic" "75.19585253 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_DMC_1_1_SCALARS "potential" "-220.41365336 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_DMC_1_1_SCALARS "localecp" "-296.93654748 0.000001")
    list(APPEND DET_CO_L2_STD_BATCHED_DMC_1_1_SCALARS "samples" "1139.51884547 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-Co_L2_std-sd_lcao_jas-vmcbatch_dmcbatch
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Co_L2"
      INPUT_FILE det_dmc_std_diff_batched.in.xml
      SERIES 0 1
      SCALAR_VALUES DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS DET_CO_L2_STD_BATCHED_DMC_1_1_SCALARS)

    list(APPEND DET_CO_L2_L2_BATCHED_VMC_1_4_SCALARS "totenergy" "-144.52461662 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_VMC_1_4_SCALARS "kinetic" "55.60906845 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_VMC_1_4_SCALARS "potential" "-200.13368507 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_VMC_1_4_SCALARS "localecp" "-274.51810939 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_VMC_1_4_SCALARS "samples" "768.00000000 0.000001")

    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_4_SCALARS "totenergy" "-145.26227032 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_4_SCALARS "kinetic" "70.14652628 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_4_SCALARS "potential" "-215.40879660 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_4_SCALARS "localecp" "-291.65712180 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_4_SCALARS "samples" "1257.91866872 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-Co_L2_L2-sd_lcao_jas-vmcbatch_dmcbatch
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Co_L2"
      INPUT_FILE det_dmc_L2_diff_batched.in.xml
      THREADS 4
      SERIES 0 1
      SCALAR_VALUES DET_CO_L2_L2_BATCHED_VMC_1_4_SCALARS DET_CO_L2_L2_BATCHED_DMC_1_4_SCALARS)

    list(APPEND DET_CO_L2_L2_VMC_1_1_SCALARS "totenergy" "-144.46113333 0.000001")
    list(APPEND DET_CO_L2_L2_VMC_1_1_SCALARS "kinetic" "  52.20699764 0.000001")
    list(APPEND DET_CO_L2_L2_VMC_1_1_SCALARS "potential" "-196.66813096 0.000001")
    list(APPEND DET_CO_L2_L2_VMC_1_1_SCALARS "localecp" "-266.85397100 0.000001")
    list(APPEND DET_CO_L2_L2_VMC_1_1_SCALARS "samples" " 768.00000000 0.000001")

    list(APPEND DET_CO_L2_L2_DMC_1_1_SCALARS "totenergy" "-145.41190911 0.000001")
    list(APPEND DET_CO_L2_L2_DMC_1_1_SCALARS "kinetic" "  69.14536606 0.000001")
    list(APPEND DET_CO_L2_L2_DMC_1_1_SCALARS "potential" "-214.55727517 0.000001")
    list(APPEND DET_CO_L2_L2_DMC_1_1_SCALARS "localecp" "-291.18582120 0.000001")
    list(APPEND DET_CO_L2_L2_DMC_1_1_SCALARS "samples" "1144.00000000 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-Co_L2_L2-sd_lcao_jas-vmc_dmc
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Co_L2"
      INPUT_FILE det_dmc_L2_diff.in.xml
      SERIES 0 1
      SCALAR_VALUES
        DET_CO_L2_L2_VMC_1_1_SCALARS # VMC
        DET_CO_L2_L2_DMC_1_1_SCALARS # DMC
    )

    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_1_SCALARS "totenergy" "-145.23443851 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_1_SCALARS "kinetic" "73.09023927 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_1_SCALARS "potential" "-218.32467778 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_1_SCALARS "localecp" "-292.99258254 0.000001")
    list(APPEND DET_CO_L2_L2_BATCHED_DMC_1_1_SCALARS "samples" "1114.00846151 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-Co_L2_L2-sd_lcao_jas-vmcbatch_dmcbatch
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/Co_L2"
      INPUT_FILE det_dmcbatch_L2_diff.in.xml
      SERIES 0 1
      SCALAR_VALUES
        DET_CO_L2_STD_BATCHED_VMC_1_1_SCALARS # VMC
        DET_CO_L2_L2_BATCHED_DMC_1_1_SCALARS # DMC
    )

  endif()

else()
  message(VERBOSE "Skipping Co_L2 test because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
