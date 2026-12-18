# add short tests
list(APPEND SHORT_SCALARS "Eloc" "-10.55274 0.00261")
list(APPEND SHORT_HYBRID_SCALARS "ElocEstim" "-10.55149 0.00643")

qmc_run_and_check(
  BASE_NAME short-diamondC_pp-nomsd-afqmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_short.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES SHORT_SCALARS # AFQMC
)

# distribute cholesky matrix
qmc_run_and_check(
  BASE_NAME short-diamondC_pp-nomsd-afqmc_nn2
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_short_nnodes2.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES SHORT_SCALARS # AFQMC
)

# hybrid weighting
qmc_run_and_check(
  BASE_NAME short-diamondC_pp-nomsd-afqmc_hyb
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_short_hybrid.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES SHORT_HYBRID_SCALARS # AFQMC
)

# hybrid weighting with cholesky distribution
qmc_run_and_check(
  BASE_NAME short-diamondC_pp-nomsd-afqmc_hyb_nn2
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_short_hybrid_nnodes2.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES SHORT_HYBRID_SCALARS # AFQMC
)

# include mean field
qmc_run_and_check(
  BASE_NAME short-diamondC_pp-nomsd-afqmc_incmf
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_short_includeMF.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES SHORT_SCALARS # AFQMC
)

# include mean field with cholesky distribution
qmc_run_and_check(
  BASE_NAME short-diamondC_pp-nomsd-afqmc_incmf_nn2
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_short_includeMF_nnodes2.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES SHORT_SCALARS # AFQMC
)

# add long tests
list(APPEND LONG_SCALARS "Eloc" "-10.55274 0.00086")
list(APPEND LONG_HYBRID_SCALARS "ElocEstim" "-10.55149 0.00212")

qmc_run_and_check(
  BASE_NAME long-diamondC_pp-nomsd-afqmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_long.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES LONG_SCALARS # AFQMC
)

qmc_run_and_check(
  BASE_NAME long-diamondC_pp-nomsd-afqmc_hyb
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/diamondC_afqmc"
  INPUT_FILE qmc_long_hybrid.in.xml
  PROCS 16
  SERIES 0
  SCALAR_VALUES LONG_HYBRID_SCALARS # AFQMC
)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
