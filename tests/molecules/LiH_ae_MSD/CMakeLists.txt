if(NOT QMC_COMPLEX)

  # VMC short run with no Jastrows and UN-Truncated WF
  # Compare directly to sCI Variational Energy of: E=-8.04250444504137
  #Data generated using utils/make_ref_data.sh  LiH_ae_MSD_NOJ_SHORT qmc-ref/vmc_short_noj.s000.scalar.dat  qmc-ref/qmc-ref-vmc-long-noj.s000.scalar.dat
  list(APPEND LiH_ae_MSD_NOJ_SHORT_SCALARS "totenergy" "-8.042553312461 0.002407485304")
  list(APPEND LiH_ae_MSD_NOJ_SHORT_SCALARS "variance" "1.245679324458 0.07")
  list(APPEND LiH_ae_MSD_NOJ_SHORT_SCALARS "kinetic" "8.004096666221 0.066070685701")
  list(APPEND LiH_ae_MSD_NOJ_SHORT_SCALARS "potential" "-16.046649978685 0.066254492826")
  list(APPEND LiH_ae_MSD_NOJ_SHORT_SCALARS "eeenergy" "3.379729221478 0.003550933783")
  list(APPEND LiH_ae_MSD_NOJ_SHORT_SCALARS "ionion" "0.995380119260 0.001000000000")
  qmc_run_and_check(
    BASE_NAME short-LiH_ae-msd_lcao_hf_noj-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmc_short_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_NOJ_SHORT_SCALARS #VMC
  )

  qmc_run_and_check(
    BASE_NAME short-LiH_ae-msd_lcao_hf_noj-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmcbatch_short_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_NOJ_SHORT_SCALARS #VMC
  )

  #
  # VMC short run with Jastrows and Truncated WF
  # Reference VMC run in qmc-ref-vmc-short.s000.scalar.dat
  # VMC short run with Jastrow with 184 Determinants out  of 1847.
  #Data generated using utils/make_ref_data.sh  LiH_ae_MSD qmc-ref/vmc_short.s000.scalar.dat qmc-ref/qmc-ref-vmc-long.s000.scalar.dat
  list(APPEND LiH_ae_MSD_SHORT_SCALARS "totenergy" "-8.035845817205 0.000819929165")
  list(APPEND LiH_ae_MSD_SHORT_SCALARS "variance" "0.255494207230 0.003183663838")
  list(APPEND LiH_ae_MSD_SHORT_SCALARS "kinetic" "8.151755889083 0.036091574258")
  list(APPEND LiH_ae_MSD_SHORT_SCALARS "potential" "-16.187601706300 0.035811850526")
  list(APPEND LiH_ae_MSD_SHORT_SCALARS "eeenergy" "3.262235428602 0.002235254233")
  list(APPEND LiH_ae_MSD_SHORT_SCALARS "ionion" "0.995380119260 0.001000000000")
  qmc_run_and_check(
    BASE_NAME short-LiH_ae-msd_lcao_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmc_short.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_SHORT_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-LiH_ae-msd_lcao_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmcbatch_short.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_SHORT_SCALARS # VMC
  )

  #
  # VMC short run with Jastrows and optimized 184 determinants read from previously saved coefficients
  # Purpose: Reading and Replacing optimized Coeffs from previously optimized run.
  #Data generated using utils/make_ref_data.sh make_ref_data.sh LiH_ae_MSD_OPT_CI_SHORT  qmc-ref/vmc_short_opt_CI.s000.scalar.dat  qmc-ref/qmc-ref-vmc-long-opt-CI.s000.scalar.dat
  list(APPEND LiH_ae_MSD_OPT_CI_SHORT_SCALARS "totenergy" "-8.065033555875 0.000853294542")
  list(APPEND LiH_ae_MSD_OPT_CI_SHORT_SCALARS "variance" "0.053562868983 0.003478707706")
  list(APPEND LiH_ae_MSD_OPT_CI_SHORT_SCALARS "kinetic" "8.099258390791 0.045167286002")
  list(APPEND LiH_ae_MSD_OPT_CI_SHORT_SCALARS "potential" "-16.164291946667 0.044848012272")
  list(APPEND LiH_ae_MSD_OPT_CI_SHORT_SCALARS "eeenergy" "3.346222009202 0.002397327879")
  list(APPEND LiH_ae_MSD_OPT_CI_SHORT_SCALARS "ionion" "0.995380119260 0.001000000000")
  qmc_run_and_check(
    BASE_NAME short-LiH_ae-msd_lcao_optCI_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmc_short_opt_CI.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_OPT_CI_SHORT_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME short-LiH_ae-msd_lcao_optCI_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmcbatch_short_opt_CI.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_OPT_CI_SHORT_SCALARS # VMC
  )

  #
  # VMC Long run with Jastrows and Truncated WF
  # Reference VMC run in qmc-ref-vmc-long.s000.scalar.dat
  # VMC long run with Jastrow with 184 Determinants out  of 1847.
  #Data generated using utils/make_ref_data.sh  LiH_ae_MSD qmc-ref/vmc_long.s000.scalar.dat qmc-ref/qmc-ref-vmc-long.s000.scalar.dat
  list(APPEND LiH_ae_MSD_SCALARS "totenergy" "-8.035845817205 0.000266400021")
  list(APPEND LiH_ae_MSD_SCALARS "variance" "0.255494207230 0.000880077660")
  list(APPEND LiH_ae_MSD_SCALARS "kinetic" "8.151755889083 0.015127181063")
  list(APPEND LiH_ae_MSD_SCALARS "potential" "-16.187601706300 0.015063626138")
  list(APPEND LiH_ae_MSD_SCALARS "eeenergy" "3.262235428602 0.000802865851")
  list(APPEND LiH_ae_MSD_SCALARS "ionion" "0.995380119260 0.001000000000")
  qmc_run_and_check(
    BASE_NAME long-LiH_ae-msd_lcao_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmc_long.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-LiH_ae-msd_lcao_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmcbatch_long.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_SCALARS # VMC
  )

  #
  # VMC Long run with no Jastrows and UN-Truncated WF
  # Compare directly to sCI Variational Energy of: E=-8.04250444504137
  #Data generated using utils/make_ref_data.sh  LiH_ae_MSD_NOJ qmc-ref/vmc_long_noj.s000.scalar.dat  qmc-ref/qmc-ref-vmc-long-noj.s000.scalar.dat
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "HartreeFock" "-8.04250444504137 0.0")
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "totenergy" "-8.042553312461 0.000488533041")
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "variance" "1.245679324458 0.048598851230")
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "kinetic" "8.004096666221 0.014528024773")
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "potential" "-16.046649978685 0.014554358540")
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "eeenergy" "3.379729221478 0.000841913994")
  list(APPEND LiH_ae_MSD_NOJ_SCALARS "ionion" "0.995380119260 0.001000000000")
  qmc_run_and_check(
    BASE_NAME long-LiH_ae-msd_lcao_hf_noj-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmc_long_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_NOJ_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-LiH_ae-msd_lcao_hf_noj-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmcbatch_long_noj.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_NOJ_SCALARS # VMC
  )
  #
  # VMC Long run with Jastrows and optimized 184 determinants read from previously saved coefficients
  # Purpose: Reading and Replacing optimized Coeffs from previously optimized run.
  #Data generated using utils/make_ref_data.sh make_ref_data.sh LiH_ae_MSD_OPT_CI  qmc-ref/vmc_long_opt_CI.s000.scalar.dat  qmc-ref/qmc-ref-vmc-long-opt-CI.s000.scalar.dat
  list(APPEND LiH_ae_MSD_OPT_CI_SCALARS "totenergy" "-8.065033555875 0.000289417316")
  list(APPEND LiH_ae_MSD_OPT_CI_SCALARS "variance" "0.053562868983 0.000909787243")
  list(APPEND LiH_ae_MSD_OPT_CI_SCALARS "kinetic" "8.099258390791 0.012893891746")
  list(APPEND LiH_ae_MSD_OPT_CI_SCALARS "potential" "-16.164291946667 0.012803640465")
  list(APPEND LiH_ae_MSD_OPT_CI_SCALARS "eeenergy" "3.346222009202 0.000692976585")
  list(APPEND LiH_ae_MSD_OPT_CI_SCALARS "ionion" "0.995380119260 0.001000000000")
  qmc_run_and_check(
    BASE_NAME long-LiH_ae-msd_lcao_optCI_jas-vmc
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmc_long_opt_CI.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_OPT_CI_SCALARS # VMC
  )

  qmc_run_and_check(
    BASE_NAME long-LiH_ae-msd_lcao_optCI_jas-vmcbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE vmcbatch_long_opt_CI.in.xml
    THREADS 16
    SERIES 0
    SCALAR_VALUES LiH_ae_MSD_OPT_CI_SCALARS # VMC
  )

  # Minimal test of ensemble run
  # No check on results
  # Arrange for "imbalanced" ensemble and assume will crash or hang/timeout on major error
  # Should abort if number of MPI tasks is smaller than ensemble
  qmc_run_and_check(
    BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmc_ensemble_blocks
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE det_ensemble_blocks_vmc_msdj.txt
    PROCS 4
    CMD_OPTIONS --vnode-ranks 1
    CHECK_SCRIPT check_ensemble.py
    CHECK_ARGS --ranks 4 --prefix det_ensemble_blocks_vmc_msdj --ionion 0.995380119260)

  qmc_run_and_check(
    BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmcbatch_ensemble_blocks
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE det_ensemble_blocks_vmcbatch_msdj.txt
    PROCS 4
    CMD_OPTIONS --vnode-ranks 1
    CHECK_SCRIPT check_ensemble.py
    CHECK_ARGS --ranks 4 --prefix det_ensemble_blocks_vmc_msdj --ionion 0.995380119260)

  qmc_run_and_check(
    BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmc_ensemble_blocks
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE det_ensemble_blocks_vmc_msdj.txt
    PROCS 3
    SHOULD_SUCCEED FALSE)

  qmc_run_and_check(
    BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmc_ensemble_blocks
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE det_ensemble_blocks_vmc_msdj.txt
    PROCS 5
    CMD_OPTIONS --vnode-ranks 1
    CHECK_SCRIPT check_ensemble.py
    CHECK_ARGS --ranks 5 --prefix det_ensemble_blocks_vmc_msdj --ionion 0.995380119260)

  qmc_run_and_check(
    BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmcbatch_ensemble_blocks
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
    INPUT_FILE det_ensemble_blocks_vmcbatch_msdj.txt
    PROCS 5
    CMD_OPTIONS --vnode-ranks 1
    CHECK_SCRIPT check_ensemble.py
    CHECK_ARGS --ranks 5 --prefix det_ensemble_blocks_vmc_msdj --ionion 0.995380119260)


  # self-healing deterministic vmc tests
  check_python_reqs("numpy;h5py" estimator-sh_coeff add_tests)
  if(add_tests)
    if(QMC_MIXED_PRECISION)
      qmc_run_and_check(
        BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmc-sh_coeff
        BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
        INPUT_FILE det_vmc_sh_legacy.in.xml
        PROCS 4
        THREADS 4
        CHECK_SCRIPT check_stats.py
        CHECK_ARGS -s 0 -q sh_coeff -a 2e-6 -e 0 -c 5 -p det_vmc_sh_legacy -r qmc-ref/det_vmc_sh.s000.stat_ref_sh_coeff.dat)

      qmc_run_and_check(
        BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmcbatch-sh_coeff
        BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
        INPUT_FILE det_vmc_sh_batched.in.xml
        PROCS 4
        THREADS 4
        CHECK_SCRIPT check_stats.py
        CHECK_ARGS -s 0 -q sh_coeff -a 2e-6 -e 0 -c 5 -p det_vmc_sh_batched -r qmc-ref/det_vmc_sh.s000.stat_ref_sh_coeff.dat)
    else()
      qmc_run_and_check(
        BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmc-sh_coeff
        BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
        INPUT_FILE det_vmc_sh_legacy.in.xml
        PROCS 4
        THREADS 4
        CHECK_SCRIPT check_stats.py
        CHECK_ARGS -s 0 -q sh_coeff -a 1e-8 -e 0 -c 5 -p det_vmc_sh_legacy -r qmc-ref/det_vmc_sh.s000.stat_ref_sh_coeff.dat)

      qmc_run_and_check(
        BASE_NAME deterministic-LiH_ae-msd_lcao_jas-vmcbatch-sh_coeff
        BASE_DIR "${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD"
        INPUT_FILE det_vmc_sh_batched.in.xml
        PROCS 4
        THREADS 4
        CHECK_SCRIPT check_stats.py
        CHECK_ARGS -s 0 -q sh_coeff -a 1e-8 -e 0 -c 5 -p det_vmc_sh_batched -r qmc-ref/det_vmc_sh.s000.stat_ref_sh_coeff.dat)
    endif()
  endif()

  check_python_reqs("numpy;h5py" vmcbatch-observable-invariance add_observable_tests)
  if(add_observable_tests)
    set(observables_test deterministic-LiH_ae-msd_lcao_jas-vmcbatch-observables)
    set(energy_tolerance_args)
    if(QMC_MIXED_PRECISION)
      # Per-particle kinetic energy uses a different summation order.
      set(energy_tolerance_args --energy-rtol 2e-7)
    endif()
    qmc_run_and_check(
      BASE_NAME ${observables_test}_off
      BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
      INPUT_FILE det_vmc_observables_off.in.xml)

    qmc_run_and_check(
      BASE_NAME ${observables_test}_on
      BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
      INPUT_FILE det_vmc_observables_on.in.xml
      CHECK_SCRIPT check_observable_invariance.py
      CHECK_ARGS
        "../${observables_test}_off-r1-t1/det_vmc_observables_off.s000"
        det_vmc_observables_on.s000
        --dataset
        sh_coeff/value
        spin_density/u/value
        spin_density/d/value
        pair_correlation/gofr_e_0_1/values
        energy_density/spacegrid1/value
        --particle-log rank_0_particle_energy.dat
        ${energy_tolerance_args})

    set(observables_common det_vmc_observables.qmcsystem.xml)
    foreach(run IN ITEMS ${observables_test}_off-r1-t1 ${observables_test}_on-r1-t1)
      maybe_symlink("${CMAKE_CURRENT_SOURCE_DIR}/${observables_common}"
                    "${CMAKE_CURRENT_BINARY_DIR}/${run}/${observables_common}")
    endforeach()
    if(TEST ${observables_test}_on-r1-t1-check)
      set_tests_properties(${observables_test}_off-r1-t1 ${observables_test}_on-r1-t1
                           PROPERTIES FIXTURES_SETUP lih_vmcbatch_observable_runs)
      set_tests_properties(${observables_test}_on-r1-t1-check PROPERTIES FIXTURES_REQUIRED lih_vmcbatch_observable_runs)
    endif()
  endif()

else()
  message(VERBOSE
          "Skipping LiH_ae_MSD tests because gaussian basis sets are not supported by complex build (QMC_COMPLEX=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
