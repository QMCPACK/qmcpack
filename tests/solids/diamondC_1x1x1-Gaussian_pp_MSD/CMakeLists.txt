# VMC long run with no Jastrows
# Compare directly to sCI Energy of: E=-10.39616312, T=11.2105174, and V=-21.60668054
# The other references are from VMC reference runs.
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "totenergy" "-10.39616312 0.0080035848")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "kinetic" "11.2105174 0.0344527216")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "potential" "-21.60668054 0.034737248")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "eeenergy" "-2.51687510 0.0123828708")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "localecp" "-7.13621881 0.0461973356")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "nonlocalecp" "0.82585828 0.015849296")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS "ionion" "-12.77566743 0.000001")
qmc_run_and_check(
  BASE_NAME long-diamondC_1x1x1_pp-msd_lcao_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_MSD"
  INPUT_FILE vmc_long.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS #VMC
)

qmc_run_and_check(
  BASE_NAME long-diamondC_1x1x1_pp-msd_lcao_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_MSD"
  INPUT_FILE vmc_long_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES diamondC_1x1x1-Gaussian_pp_MSD_LONG_SCALARS #VMC
)

# VMC short run with no Jastrows
# Compare directly to sCI Energy of: E=-10.39616312, T=11.2105174, and V=-21.60668054
# The other references are from VMC reference runs.
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "totenergy" "-10.39616312 0.025291327968")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "kinetic" "11.2105174 0.108870600256")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "potential" "-21.60668054 0.10976970368")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "eeenergy" "-2.51687510 0.039129871728")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "localecp" "-7.13621881 0.145983580496")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "nonlocalecp" "0.82585828 0.05008377536")
list(APPEND diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS "ionion" "-12.77566743 0.000001")
qmc_run_and_check(
  BASE_NAME short-diamondC_1x1x1_pp-msd_lcao_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_MSD"
  INPUT_FILE vmc_short.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS #VMC
)

qmc_run_and_check(
  BASE_NAME short-diamondC_1x1x1_pp-msd_lcao_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_MSD"
  INPUT_FILE vmc_short_batch.in.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES diamondC_1x1x1-Gaussian_pp_MSD_SHORT_SCALARS #VMC
)

#Deterministic test
if(QMC_MIXED_PRECISION)
  #VMC
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "totenergy" "-10.62293537 0.00002")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "kinetic" "12.00640791 0.00002")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "potential" "-22.62934328 0.00001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "eeenergy" "-2.50996032 0.000002")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "localecp" "-7.67975015 0.00001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "nonlocalecp" "0.33604476 0.000005")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "ionion" "-12.77566507 0.000001")
  if(QMC_COMPLEX)
    #DMC
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "totenergy" "-10.99915119 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "kinetic" "11.94458085 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "potential" "-22.94378393 0.000003")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "eeenergy" "-2.97216487 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "localecp" "-6.84338204 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "nonlocalecp" "-0.35256283 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "ionion" "-12.77566507 0.000001")
  else()
    #DMC
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "totenergy" "-10.63742696 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "kinetic" "12.07373931 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "potential" "-22.71116627 0.00004")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "eeenergy" "-2.72638743 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "localecp" "-7.91852665 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "nonlocalecp" "0.70941796 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "ionion" "-12.77566507 0.000001")
  endif()
else()
  #VMC
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "totenergy" "-10.62292565 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "kinetic" "12.00640819 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "potential" "-22.62933384 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "eeenergy" "-2.50995954 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "localecp" "-7.67975160 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "nonlocalecp" "0.33604476 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS "ionion" "-12.77566743 0.000001")
  if(QMC_COMPLEX)
    #DMC
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "totenergy" "-10.99920259 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "kinetic" "11.94457971 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "potential" "-22.94378230 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "eeenergy" "-2.97216524 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "localecp" "-6.84338340 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "nonlocalecp" "-0.35256619 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "ionion" "-12.77566743 0.000001")
  else()
    #DMC
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "totenergy" "-10.63742902 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "kinetic" "12.07372470 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "potential" "-22.71115372 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "eeenergy" "-2.72638698 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "localecp" "-7.91851937 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "nonlocalecp" "0.70942010 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS "ionion" "-12.77566743 0.000001")
  endif()
endif()

qmc_run_and_check(
  BASE_NAME deterministic-diamondC_1x1x1_pp-msd_lcao_jas-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_MSD"
  INPUT_FILE det_vmc_dmc.in.xml
  SERIES 0 1
  SCALAR_VALUES
    det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_VMC_SCALARS #VMC
    det_diamondC_1x1x1-Gaussian_pp_MSD_SHORT_DMC_SCALARS #DMC
)

if(QMC_MIXED_PRECISION)
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "totenergy" "-10.47281521 0.00002")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "kinetic" "11.64925876 0.00002")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "potential" "-22.12207397 0.00001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "eeenergy" "-2.30029742 0.000002")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "localecp" "-8.06514493 0.00001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "nonlocalecp" "1.01903583 0.000005")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "ionion" "-12.77566746 0.000001")
  if(QMC_COMPLEX)
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "totenergy" "-10.48206709 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "kinetic" "11.80413119 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "potential" "-22.28619828 0.000003")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "eeenergy" "-2.39168593 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "localecp" "-7.77724308 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "nonlocalecp" "0.65839819 0.000002")
  else()
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "totenergy" "-10.88250620 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "kinetic" "13.16778193 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "potential" "-24.05028813 0.00004")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "eeenergy" "-2.53873969 0.000002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "localecp" "-8.41319765 0.00002")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "nonlocalecp" "-0.32268333 0.00002")
  endif()
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "ionion" "-12.77566746 0.000005")
else()
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "totenergy" "-10.47281521 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "kinetic" "11.64925876 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "potential" "-22.12207397 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "eeenergy" "-2.30029742 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "localecp" "-8.06514493 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "nonlocalecp" "1.01903583 0.000001")
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS "ionion" "-12.77566746 0.000001")
  if(QMC_COMPLEX)
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "totenergy" "-10.48206709 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "kinetic" "11.80413119 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "potential" "-22.28619828 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "eeenergy" "-2.39168593 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "localecp" "-7.77724308 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "nonlocalecp" "0.65839819 0.000001")
  else()
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "totenergy" "-10.88250620 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "kinetic" "13.16778193 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "potential" "-24.05028813 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "eeenergy" "-2.53873969 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "localecp" "-8.41319765 0.000001")
    list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "nonlocalecp" "-0.32268333 0.000001")
  endif()
  list(APPEND det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS "ionion" "-12.77566746 0.000001")
endif()

qmc_run_and_check(
  BASE_NAME deterministic-diamondC_1x1x1_pp-msd_lcao_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_MSD"
  INPUT_FILE det_vmc_dmc_batched.in.xml
  SERIES 0 1
  SCALAR_VALUES
    det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_VMC_SCALARS
    det_diamondC_1x1x1-Gaussian_pp_MSD_BATCHED_DMC_SCALARS)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
