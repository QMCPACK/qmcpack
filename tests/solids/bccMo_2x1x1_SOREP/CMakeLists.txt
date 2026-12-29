if(QMC_COMPLEX)
  list(APPEND BCC_MO_VMC_SCALARS "totenergy" "-136.52078308 0.016914")
  list(APPEND BCC_MO_VMC_SCALARS "kinetic" "47.99405288 0.094614")
  list(APPEND BCC_MO_VMC_SCALARS "potential" "-184.51483596 0.095482")
  list(APPEND BCC_MO_VMC_SCALARS "eeenergy" "1.57730687 0.047504")
  list(APPEND BCC_MO_VMC_SCALARS "ionion" "-119.82754015 0.00002")
  list(APPEND BCC_MO_VMC_SCALARS "localecp" "-91.69929753 0.183567")
  list(APPEND BCC_MO_VMC_SCALARS "nonlocalecp" "25.45993896 0.126237")
  list(APPEND BCC_MO_VMC_SCALARS "soecp" "-0.02524410 0.000991")
  list(APPEND BCC_MO_VMC_SCALARS "samples" "40000 0.0")

  qmc_run_and_check(
    BASE_NAME short-bccMo_2x1x1_SOREP-sd_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-short.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES BCC_MO_VMC_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-bccMo_2x1x1_SOREP-sd_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-short_batch.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES BCC_MO_VMC_SCALARS # VMC
  )

  #
  # Long tests
  #

  list(APPEND LONG_BCC_MO_VMC_SCALARS "totenergy" "-136.52078308 0.002674")
  list(APPEND LONG_BCC_MO_VMC_SCALARS "soecp" "-0.02524410 0.000157")
  list(APPEND LONG_BCC_MO_VMC_SCALARS "samples" "1600000 0.0")
  qmc_run_and_check(
    BASE_NAME long-bccMo_2x1x1_SOREP-sd_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-long.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LONG_BCC_MO_VMC_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-bccMo_2x1x1_SOREP-sd_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-long_batch.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LONG_BCC_MO_VMC_SCALARS # VMC
  )

  list(APPEND BCC_MO_DMC_SCALARS "totenergy" "-136.77956168 0.063003")
  list(APPEND BCC_MO_DMC_SCALARS "kinetic" "48.07180161 0.451909")
  list(APPEND BCC_MO_DMC_SCALARS "potential" "-184.85136330 0.454768")
  list(APPEND BCC_MO_DMC_SCALARS "eeenergy" "1.53598049 0.291135")
  list(APPEND BCC_MO_DMC_SCALARS "ionion" "-119.82754015 0.00002")
  list(APPEND BCC_MO_DMC_SCALARS "localecp" "-92.14260260 1.147154")
  list(APPEND BCC_MO_DMC_SCALARS "nonlocalecp" "25.60831010 0.643639")
  list(APPEND BCC_MO_DMC_SCALARS "soecp" "-0.02551113 0.003011")

  qmc_run_and_check(
    BASE_NAME short-bccMo_2x1x1_SOREP-sd_jas-dmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-dmc-short.in.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES BCC_MO_DMC_SCALARS # DMC
  )

  qmc_run_and_check(
    BASE_NAME short-bccMo_2x1x1_SOREP-sd_jas-dmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-dmc-short_batch.in.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES BCC_MO_DMC_SCALARS # DMC
  )

  list(APPEND LONG_BCC_MO_DMC_SCALARS "totenergy" "-136.77956168 0.009961")
  list(APPEND LONG_BCC_MO_DMC_SCALARS "soecp" "-0.02551113 0.000476")
  qmc_run_and_check(
    BASE_NAME long-bccMo_2x1x1_SOREP-sd_jas-dmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-dmc-long.in.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES LONG_BCC_MO_DMC_SCALARS # DMC
  )

  qmc_run_and_check(
    BASE_NAME long-bccMo_2x1x1_SOREP-sd_jas-dmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE Mo-vmc-dmc-long_batch.in.xml
    THREADS 16
    SERIES 1
    SCALAR_VALUES LONG_BCC_MO_DMC_SCALARS # DMC
  )

  # Rank 3 exercises full updates and a partial flush in each 28-electron sweep.
  # Both ranks share the rank-1 references in both precisions.
  list(APPEND DET_BCC_MO_DELAY_SCALARS "totenergy" "-135.05872503 0.00003")
  list(APPEND DET_BCC_MO_DELAY_SCALARS "kinetic" "32.38553635 0.00002")
  list(APPEND DET_BCC_MO_DELAY_SCALARS "soecp" "-0.03538336 0.000001")
  list(APPEND DET_BCC_MO_DELAY_SCALARS "samples" "12 0.0")

  set(delay1_test deterministic-bccMo_2x1x1_SOREP-sd_delayed_update1_jas-vmcbatch)
  set(delay1_common det_Mo-vmcbatch-delayedupdate1.qmcsystem.xml)
  qmc_run_and_check(
    BASE_NAME ${delay1_test}
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE det_Mo-vmcbatch-delayedupdate1.in.xml
    SERIES 0
    SCALAR_VALUES DET_BCC_MO_DELAY_SCALARS
  )
  maybe_symlink("${CMAKE_CURRENT_SOURCE_DIR}/${delay1_common}"
                "${CMAKE_CURRENT_BINARY_DIR}/${delay1_test}-r1-t1/${delay1_common}")

  check_python_reqs("numpy;h5py" vmcbatch-observable-invariance add_observable_tests)
  if(add_observable_tests)
    set(observables_test "${delay1_test}-observables_on")
    qmc_run_and_check(
      BASE_NAME ${observables_test}
      BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
      INPUT_FILE det_Mo-vmcbatch-delayedupdate1-observables.in.xml
      SERIES 0
      SCALAR_VALUES DET_BCC_MO_DELAY_SCALARS
      CHECK_SCRIPT check_observable_invariance.py
      CHECK_ARGS
        "../${delay1_test}-r1-t1/det_Mo-vmcbatch-delayedupdate1.s000"
        det_Mo-vmcbatch-delayedupdate1-observables.s000
        --dataset
        structure_factor/sfk_e_e
        structure_factor/rhok_e
        magnetization/value)
    maybe_symlink("${CMAKE_CURRENT_SOURCE_DIR}/${delay1_common}"
                  "${CMAKE_CURRENT_BINARY_DIR}/${observables_test}-r1-t1/${delay1_common}")
    if(TEST ${observables_test}-r1-t1-check)
      set_tests_properties(${delay1_test}-r1-t1 ${observables_test}-r1-t1
                           PROPERTIES FIXTURES_SETUP bccmo_vmcbatch_observable_runs)
      set_tests_properties(${observables_test}-r1-t1-check PROPERTIES FIXTURES_REQUIRED bccmo_vmcbatch_observable_runs)
    endif()
  endif()

  qmc_run_and_check(
    BASE_NAME deterministic-bccMo_2x1x1_SOREP-sd_delayed_update3_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
    INPUT_FILE det_Mo-vmcbatch-delayedupdate3.in.xml
    SERIES 0
    SCALAR_VALUES DET_BCC_MO_DELAY_SCALARS
  )

  #Deterministic test

  if(NOT QMC_MIXED_PRECISION)
    list(APPEND DET_BCC_MO_VMC_SCALARS "totenergy" "-136.88580235 0.000002")
    list(APPEND DET_BCC_MO_VMC_SCALARS "kinetic" "48.19451127 0.000001")
    list(APPEND DET_BCC_MO_VMC_SCALARS "potential" "-185.08031362 0.000002")
    list(APPEND DET_BCC_MO_VMC_SCALARS "eeenergy" "0.73302788 0.000001")
    list(APPEND DET_BCC_MO_VMC_SCALARS "ionion" "-119.82754227 0.000002")
    list(APPEND DET_BCC_MO_VMC_SCALARS "localecp" "-90.13681859 0.000001")
    list(APPEND DET_BCC_MO_VMC_SCALARS "nonlocalecp" "24.16783601 0.000001")
    list(APPEND DET_BCC_MO_VMC_SCALARS "soecp" "-0.01681613 0.000001")
    list(APPEND DET_BCC_MO_VMC_SCALARS "samples" "144 0.0")

    qmc_run_and_check(
      BASE_NAME deterministic-bccMo_2x1x1_SOREP-sd_jas-vmc
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
      INPUT_FILE det_Mo-vmc.in.xml
      SERIES 0
      SCALAR_VALUES DET_BCC_MO_VMC_SCALARS # VMC
    )

    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "totenergy" "-136.83168203 0.000002")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "kinetic" "47.51512677 0.000001")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "potential" "-184.34680880 0.000002")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "eeenergy" "1.70262948 0.000001")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "ionion" "-119.82754227 0.000002")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "localecp" "-92.25629590 0.000001")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "nonlocalecp" "26.06677301 0.000001")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "soecp" "-0.03237245 0.000001")
    list(APPEND DET_BCC_MO_VMCBATCH_SCALARS "samples" "144 0.0")

    qmc_run_and_check(
      BASE_NAME deterministic-bccMo_2x1x1_SOREP-sd_jas-vmcbatch
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
      INPUT_FILE det_Mo-vmcbatch.in.xml
      SERIES 0
      SCALAR_VALUES DET_BCC_MO_VMCBATCH_SCALARS # VMC
    )

    list(APPEND DET_BCC_MO_DMC_SCALARS "totenergy" "-135.34032696 0.000002")
    list(APPEND DET_BCC_MO_DMC_SCALARS "kinetic" "29.19088964 0.000001")
    list(APPEND DET_BCC_MO_DMC_SCALARS "potential" "-164.53121661 0.000002")
    list(APPEND DET_BCC_MO_DMC_SCALARS "eeenergy" "-2.19402623 0.000001")
    list(APPEND DET_BCC_MO_DMC_SCALARS "ionion" "-119.82754227 0.000002")
    list(APPEND DET_BCC_MO_DMC_SCALARS "localecp" "-64.57264081 0.000001")
    list(APPEND DET_BCC_MO_DMC_SCALARS "nonlocalecp" "22.07409626 0.000001")
    list(APPEND DET_BCC_MO_DMC_SCALARS "soecp" "-0.01110304 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-bccMo_2x1x1_SOREP-sd_jas-dmc
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
      INPUT_FILE det_Mo-vmc-dmc.in.xml
      SERIES 1
      SCALAR_VALUES DET_BCC_MO_DMC_SCALARS # DMC
    )

    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "totenergy" "-135.77458823 0.000002")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "kinetic" "33.81023399 0.000001")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "potential" "-169.58482222 0.000002")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "eeenergy" "-1.89565777 0.000001")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "ionion" "-119.82754227 0.000002")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "localecp" "-65.93483104 0.000001")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "nonlocalecp" "18.10088733 0.000001")
    list(APPEND DET_BCC_MO_DMCBATCH_SCALARS "soecp" "-0.02767779 0.000001")

    qmc_run_and_check(
      BASE_NAME deterministic-bccMo_2x1x1_SOREP-sd_jas-dmcbatch
      BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/bccMo_2x1x1_SOREP"
      INPUT_FILE det_Mo-vmcbatch-dmcbatch.in.xml
      SERIES 1
      SCALAR_VALUES DET_BCC_MO_DMCBATCH_SCALARS # DMC
    )
  endif()
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
