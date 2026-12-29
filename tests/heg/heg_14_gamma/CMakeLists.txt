#
# Homogeneous electron gas (HEG) tests
#

#
# Tests for HEG with 14 electrons at the gamma point and various wavefunctions
# See tests/heg/heg_14_gamma/README for full details
#

#
# Short HEG 14 gamma tests
#

#
#  HEG14G - non-interacting Slater only VMC (exact)
#
list(APPEND HEG14GSNI_SCALARS "totenergy" " 0.627711  0.000001") # total energy
list(APPEND HEG14GSNI_SCALARS "variance" " 0.000000  0.000001") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_noj-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-NI.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSNI_SCALARS)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_noj-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-NI_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSNI_SCALARS)

#
#  HEG14G - non-interacting Slater only DMC (exact)
#
list(APPEND HEG14GSNI_DMC_SCALARS "totenergy" " 0.627711  0.000001") # total energy
list(APPEND HEG14GSNI_DMC_SCALARS "variance" " 0.000000  0.000001") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_noj-dmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-NI-dmc.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES HEG14GSNI_DMC_SCALARS # DMC
)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_noj-dmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-NI-dmc_batch.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES HEG14GSNI_DMC_SCALARS # DMC
)

#
#  HEG14G - Slater only VMC (Hartree-Fock)
#
list(APPEND HEG14GSHF_SCALARS "totenergy" "-0.812484  0.000271") # total energy
list(APPEND HEG14GSHF_SCALARS "variance" " 0.193169  0.018612") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_hf_noj-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-HF.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSHF_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_hf_noj-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-HF_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSHF_SCALARS # VMC
)

#
#  HEG14G - Slater-Jastrow VMC
#
list(APPEND HEG14GSSJ_SCALARS "totenergy" "-1.073323  0.000271") # total energy
list(APPEND HEG14GSSJ_SCALARS "variance" " 0.024574  0.000181") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJ.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSSJ_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-vmcbatch_legacy_input
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJ_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSSJ_SCALARS # VMC
)

#
#  HEG14G - Slater-Jastrow VMC with newer input format
#
list(APPEND HEG14GSSJ_NEW_SCALARS "totenergy" "-1.073286  0.000271") # total energy
list(APPEND HEG14GSSJ_NEW_SCALARS "variance" " 0.024564  0.000342") # energy variance

# legacy driver
qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_new_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJ-new.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSSJ_NEW_SCALARS # VMC
)

# batch driver
qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma/batch"
  INPUT_FILE short-heg-SJ-batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSSJ_NEW_SCALARS # VMC
)

list(APPEND HEG14GSSJ_DMC_SCALARS "totenergy" "-1.110199  0.000322") # total energy
list(APPEND HEG14GSSJ_DMC_SCALARS "variance" " 0.022894  0.000060") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-dmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma/batch"
  INPUT_FILE short-heg-SJ-dmc-batch.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES HEG14GSSJ_DMC_SCALARS # DMC
)


# batch driver energy density
qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-vmcbatch_eden
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma/batch"
  INPUT_FILE short-heg-SJ-eden-batch.xml
  PROCS 4
  THREADS 4
  SERIES 0
  SCALAR_VALUES HEG14GSSJ_NEW_SCALARS # VMC
)

# batch driver energy density
qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-dmcbatch_eden
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma/batch"
  INPUT_FILE short-heg-SJ-dmc-eden-batch.xml
  PROCS 4
  THREADS 4
  SERIES 1
  SCALAR_VALUES HEG14GSSJ_DMC_SCALARS # DMC
)

function(add_heg_eden_stats_check test_name output_prefix series reference_filename)
  set(full_name "${test_name}-r4-t4")
  set(check_name "${full_name}-energydensity")
  if(QMC_OMP AND HAVE_MPI AND NOT TEST_MAX_PROCS LESS 16)
    add_test(
      NAME ${check_name}
      COMMAND
        ${Python3_EXECUTABLE}
        ${qmcpack_SOURCE_DIR}/tests/scripts/check_stats.py
        -s
        ${series}
        -q
        energydensity,EDcell
        -e
        2
        -c
        8
        -p
        ${output_prefix}
        -r
        ${reference_filename}
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${full_name}")
    set_property(TEST ${check_name} APPEND PROPERTY DEPENDS ${full_name})
    set_property(TEST ${check_name} APPEND PROPERTY LABELS "QMCPACK-checking-results")
  endif()
endfunction()

add_heg_eden_stats_check(
  short-heg_14_gamma-sd_jas-vmcbatch_eden
  short_heg_SJ_eden_batch
  0
  qmc-ref/short_heg_SJ_eden_batch.s000.stat_ref_energydensity.dat)
add_heg_eden_stats_check(
  short-heg_14_gamma-sd_jas-dmcbatch_eden
  short_heg_SJ_dmc_eden_batch
  1
  qmc-ref/short_heg_SJ_dmc_eden_batch.s001.stat_ref_energydensity.dat)

# batch deterministic
if(QMC_MIXED_PRECISION)
  list(APPEND DET_HEG14GSSJ_SCALARS "totenergy" "-1.24699382 0.00002")
  list(APPEND DET_HEG14GSSJ_SCALARS "kinetic" "0.77668442 0.000005")
  list(APPEND DET_HEG14GSSJ_SCALARS "potential" "-2.02367775 0.00002")
else()
  list(APPEND DET_HEG14GSSJ_SCALARS "totenergy" "-1.24699388 0.000001")
  list(APPEND DET_HEG14GSSJ_SCALARS "kinetic" "0.77668380 0.000001")
  list(APPEND DET_HEG14GSSJ_SCALARS "potential" "-2.02367769 0.000001")
endif()

qmc_run_and_check(
  BASE_NAME deterministic-heg_14_gamma-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma/batch"
  INPUT_FILE deter-heg-SJ-batch.xml
  SERIES 0
  SCALAR_VALUES DET_HEG14GSSJ_SCALARS # VMC
)

#
#  HEG14G - Slater-Jastrow DMC
#
list(APPEND HEG14GSSJ_DMC_SCALARS "totenergy" "-1.110199  0.000322") # total energy
list(APPEND HEG14GSSJ_DMC_SCALARS "variance" " 0.022894  0.000060") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-dmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJ-dmc.xml
  THREADS 16
  SERIES 2
  SCALAR_VALUES HEG14GSSJ_DMC_SCALARS # DMC
)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_jas-dmcbatch_legacy_stats
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJ-dmc_batch.xml
  THREADS 16
  SERIES 2
  SCALAR_VALUES HEG14GSSJ_DMC_SCALARS # DMC
)

#
# Long HEG 14 gamma tests
#

#
#  HEG14G - non-interacting Slater only VMC (exact)
#
list(APPEND HEG14GLNI_SCALARS "totenergy" " 0.627711  0.000001") # total energy
list(APPEND HEG14GLNI_SCALARS "variance" " 0.000000  0.000001") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_noj-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-NI.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLNI_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_noj-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-NI_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLNI_SCALARS # VMC
)

#
#  HEG14G - non-interacting Slater only DMC (exact)
#
list(APPEND HEG14GLNI_DMC_SCALARS "totenergy" " 0.627711  0.000001") # total energy
list(APPEND HEG14GLNI_DMC_SCALARS "variance" " 0.000000  0.000001") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_noj-dmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-NI-dmc.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES HEG14GLNI_DMC_SCALARS # DMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_noj-dmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-NI-dmc_batch.xml
  THREADS 16
  SERIES 1
  SCALAR_VALUES HEG14GLNI_DMC_SCALARS # DMC
)

#
#  HEG14G - Slater only VMC (Hartree-Fock)
#
list(APPEND HEG14GLHF_SCALARS "totenergy" "-0.812484  0.000090") # total energy
list(APPEND HEG14GLHF_SCALARS "variance" " 0.193169  0.006142") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_hf_noj-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-HF.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLHF_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_hf_noj-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-HF_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLHF_SCALARS # VMC
)

#
#  HEG14G - Slater-Jastrow VMC
#
list(APPEND HEG14GLSJ_SCALARS "totenergy" "-1.073323  0.000090") # total energy
list(APPEND HEG14GLSJ_SCALARS "variance" " 0.024574  0.000060") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJ.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLSJ_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJ_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLSJ_SCALARS # VMC
)

#
#  HEG14G - Slater-Jastrow VMC with newer input format
#
list(APPEND HEG14GLSJ_NEW_SCALARS "totenergy" "-1.073286  0.000090") # total energy
list(APPEND HEG14GLSJ_NEW_SCALARS "variance" " 0.024564  0.000113") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_new_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJ-new.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLSJ_NEW_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_new_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJ-new_batch.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLSJ_NEW_SCALARS # VMC
)

#
#  HEG14G - Slater-Jastrow DMC
#
list(APPEND HEG14GLSJ_DMC_SCALARS "totenergy" "-1.110199  0.000106") # total energy
list(APPEND HEG14GLSJ_DMC_SCALARS "variance" " 0.022894  0.000020") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_jas-dmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJ-dmc.xml
  THREADS 16
  SERIES 2
  SCALAR_VALUES HEG14GLSJ_DMC_SCALARS # DMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_jas-dmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJ-dmc_batch.xml
  THREADS 16
  SERIES 2
  SCALAR_VALUES HEG14GLSJ_DMC_SCALARS # DMC
)

#
#  HEG14G - Slater-Jastrow-Backflow VMC
#           Run 16x1, 4x4, 1x16 to test SJB cloning
#
list(APPEND HEG14GSSJB_SCALARS "totenergy" "-1.084963  0.0006") # total energy
list(APPEND HEG14GSSJB_SCALARS "variance" " 0.022667  0.000764") # energy variance

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJB.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES HEG14GSSJB_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJB.xml
  PROCS 4
  THREADS 4
  SERIES 0
  SCALAR_VALUES HEG14GSSJB_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-short-SJB.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GSSJB_SCALARS # VMC
)
#
#  HEG14G - Slater-Jastrow-Backflow VMC
#           Run 16x1, 4x4, 1x16 to test SJB cloning
#
list(APPEND HEG14GLSJB_SCALARS "totenergy" "-1.084963  0.000083") # total energy
list(APPEND HEG14GLSJB_SCALARS "variance" " 0.022667  0.000252") # energy variance

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJB.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES HEG14GLSJB_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJB.xml
  PROCS 4
  THREADS 4
  SERIES 0
  SCALAR_VALUES HEG14GLSJB_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME long-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE heg-long-SJB.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES HEG14GLSJB_SCALARS # VMC
)

if(QMC_MIXED_PRECISION)
  list(APPEND DET_HEG14GSSJB_SCALARS "totenergy" "-0.92843602  0.00002")
  list(APPEND DET_HEG14GSSJB_SCALARS "kinetic" "0.76941696  0.000005")
  list(APPEND DET_HEG14GSSJB_SCALARS "potential" "-1.69785298 0.00002")
else()
  list(APPEND DET_HEG14GSSJB_SCALARS "totenergy" "-0.92845399  0.000001")
  list(APPEND DET_HEG14GSSJB_SCALARS "kinetic" "0.76941751  0.000001")
  list(APPEND DET_HEG14GSSJB_SCALARS "potential" "-1.69787150 0.000001")
endif()

qmc_run_and_check(
  BASE_NAME deterministic-heg_14_gamma-sd_bf_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE det_heg-SJB.xml
  SERIES 0
  SCALAR_VALUES DET_HEG14GSSJB_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME deterministic-heg_14_gamma-sd_bf_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
  INPUT_FILE det_heg-SJB_batched.xml)

if(NOT QMC_MIXED_PRECISION)
  list(APPEND DET_HEG14GSSJB_OPTBATCH_SCALARS "totenergy" "-0.93078893 0.000001")

  qmc_run_and_check(
    BASE_NAME deterministic-heg_14_gamma-sd_bf_jas-optbatch
    BASE_DIR "${qmcpack_SOURCE_DIR}/tests/heg/heg_14_gamma"
    INPUT_FILE det_heg-SJB_optbatch.xml
    SERIES 2
    SCALAR_VALUES DET_HEG14GSSJB_OPTBATCH_SCALARS # VMC
    CHECK_SCRIPT check_opt.py
    CHECK_ARGS -s 1 -p det_heg_SJB_optbatch -r ./qmc-ref/ref_det_heg_SJB_optbatch.s001.opt.xml)

endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
