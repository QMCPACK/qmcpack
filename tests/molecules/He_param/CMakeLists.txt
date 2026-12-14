if(NOT QMC_MIXED_PRECISION)

  list(APPEND HE_BSPLINE_PARAM jud_0 -0.121914 0.002) # scalar name, value, error
  list(APPEND HE_BSPLINE_PARAM jud_1 0.069689 0.002)
  list(APPEND HE_BSPLINE_PARAM jud_2 0.051412 0.0005)
  list(APPEND HE_BSPLINE_PARAM jud_3 0.000812 0.000038)

  qmc_run_and_check_custom_scalar(
    BASE_NAME
    short-He_ae-sd_lcao_jas-optbatch_param_grad
    BASE_DIR
    "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
    INPUT_FILE
    He_param_grad.xml
    PROCS
    1
    THREADS
    16
    SERIES
    0
    SCALAR_VALUES
    HE_BSPLINE_PARAM)

  # Check the parameter gradient code for the legacy driver
  qmc_run_and_check_custom_scalar(
    BASE_NAME
    short-He_ae-sd_lcao_jas-opt_param_grad
    BASE_DIR
    "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
    INPUT_FILE
    He_param_grad_legacy_driver.xml
    PROCS
    1
    THREADS
    16
    SERIES
    0
    SCALAR_VALUES
    HE_BSPLINE_PARAM)

  #  Test loading from variational parameter file
  check_python_reqs(h5py he_param_h5 add_h5_tests)
  if(add_h5_tests)
    set(SDIR "${CMAKE_CURRENT_SOURCE_DIR}")
    set(HE_PARAM_GRAD_LOAD_NAME short-He_ae-sd_lcao_jas-optbatch_param_grad_load)
    # Normally the directory is created by qmc_run_and_check_custom_scalar,
    # but we need to write a file there before that runs
    set(TDIR "${CMAKE_CURRENT_BINARY_DIR}/${HE_PARAM_GRAD_LOAD_NAME}-r1-t16")
    file(MAKE_DIRECTORY ${TDIR})
    execute_process(COMMAND ${Python3_EXECUTABLE} ${qmcpack_SOURCE_DIR}/tests/molecules/He_param/convert_vp_format.py
                            ${SDIR}/he_vp_opt.txt -o ${TDIR}/he_vp_opt.h5)

    list(APPEND HE_BSPLINE_OPT_PARAM jud_0 0.00000124 0.002) # scalar name, value, error
    list(APPEND HE_BSPLINE_OPT_PARAM jud_1 -0.000273 0.0012)
    list(APPEND HE_BSPLINE_OPT_PARAM jud_2 -0.000181 0.00082)
    list(APPEND HE_BSPLINE_OPT_PARAM jud_3 0.0004463 0.00008)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      ${HE_PARAM_GRAD_LOAD_NAME}
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_param_grad_load.xml
      PROCS
      1
      THREADS
      16
      SERIES
      0
      SCALAR_VALUES
      HE_BSPLINE_OPT_PARAM)

  endif()

  if(NOT QMC_COMPLEX)

    # Orbital Rotation

    # Two atomic orbitals, no jastrow

    list(APPEND HE_ORB_ROT_PARAM rot-spo-up_orb_rot_0000_0001_r -0.218 0.01) # scalar name, value, error
    list(APPEND HE_ORB_ROT_PARAM rot-spo-down_orb_rot_0000_0001_r -0.218 0.01) # scalar name, value, error

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_orb_rot_noj-opt_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_param_grad_legacy.xml
      PROCS
      1
      THREADS
      1
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_PARAM)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_orb_rot_noj-opt_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_param_grad_legacy.xml
      PROCS
      1
      THREADS
      16
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_PARAM)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_orb_rot_noj-optbatch_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_param_grad_batch.xml
      PROCS
      1
      THREADS
      1
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_PARAM)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_orb_rot_noj-optbatch_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_param_grad_batch.xml
      PROCS
      1
      THREADS
      16
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_PARAM)

    list(APPEND HE_ORB_ROT_RHF_PARAM rot-spo-up_orb_rot_0000_0001_r -0.766 0.01) # scalar name, value, error
    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_rhf_orb_rot_noj-optbatch_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_param_grad_rhf.xml
      PROCS
      1
      THREADS
      16
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_RHF_PARAM)

    # Two atomic orbitals, with jastrow

    list(APPEND HE_ORB_ROT_JASTROW_PARAM rot-spo-up_orb_rot_0000_0001_r 0.078 0.02) # scalar name, value, error
    list(APPEND HE_ORB_ROT_JASTROW_PARAM rot-spo-down_orb_rot_0000_0001_r 0.078 0.02)
    list(APPEND HE_ORB_ROT_JASTROW_PARAM jud_b -0.106 0.013)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_orb_rot_jas-opt_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_jastrow_param_grad_legacy.xml
      PROCS
      1
      THREADS
      16
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_JASTROW_PARAM)

    qmc_run_and_check_custom_scalar(
      BASE_NAME
      short-He_ae-sd_lcao_orb_rot_jas-optbatch_param_grad
      BASE_DIR
      "${qmcpack_SOURCE_DIR}/tests/molecules/He_param"
      INPUT_FILE
      He_orb_rot_jastrow_param_grad_batch.xml
      PROCS
      1
      THREADS
      16
      SERIES
      0
      SCALAR_VALUES
      HE_ORB_ROT_JASTROW_PARAM)

  else()
    message(
      VERBOSE
      "Skipping He_orb_rot_param_grad tests because orbital rotation optimization is not supported by complex build (QMC_COMPLEX=1)"
    )
  endif()

else()
  message(
    VERBOSE
    "Skipping He_param tests because parameter output is not supported by mixed precison build (QMC_MIXED_PRECISION=1)")
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
