# The errors on the total energy are numerical noise, not statistical errors
list(APPEND SHO_SCALARS "totenergy" "0.45  0.00000004")
list(APPEND SHO_SCALARS "kinetic" "0.225 0.0028")
list(APPEND SHO_SCALARS "potential" "0.225 0.0028")
list(APPEND SHO_SCALARS "latdev" "1.0   0.013")

# The errors on the total energy are statistical errors
list(APPEND GEP_SCALARS "totenergy" "0.45  1e-6")
list(APPEND GEP_SCALARS "kinetic" "0.225 0.0030")
list(APPEND GEP_SCALARS "potential" "0.225 0.0030")
list(APPEND GEP_SCALARS "latdev" "1.0   0.013")

list(APPEND DET_SHO_VMC_SCALARS "totenergy" "0.4500000000 0.000001")
list(APPEND DET_SHO_VMC_SCALARS "kinetic" "0.3142864882 0.000001")
list(APPEND DET_SHO_VMC_SCALARS "potential" "0.1357135118 0.000001")
list(APPEND DET_SHO_VMC_SCALARS "latdev" "0.6031711637 0.000001")

list(APPEND DET_SHO_ALLP_VMC_SCALARS "totenergy" "0.4500000000 0.000001")
list(APPEND DET_SHO_ALLP_VMC_SCALARS "kinetic" "0.3142864882 0.000001")
list(APPEND DET_SHO_ALLP_VMC_SCALARS "potential" "0.1357135118 0.000001")
list(APPEND DET_SHO_ALLP_VMC_SCALARS "latdev" "0.6031711637 0.000001")

list(APPEND DET_SHO_NODRIFT_VMC_SCALARS "totenergy" "0.4500000000 0.000001")
list(APPEND DET_SHO_NODRIFT_VMC_SCALARS "kinetic" "0.3545249251 0.000001")
list(APPEND DET_SHO_NODRIFT_VMC_SCALARS "potential" "0.0954750749 0.000001")
list(APPEND DET_SHO_NODRIFT_VMC_SCALARS "latdev" "0.4243336664 0.000001")

list(APPEND DET_SHO_NODRIFT_VMCBATCH_SCALARS "totenergy" "0.4500000000 0.000001")
list(APPEND DET_SHO_NODRIFT_VMCBATCH_SCALARS "kinetic" "0.3545249251 0.000001")
list(APPEND DET_SHO_NODRIFT_VMCBATCH_SCALARS "potential" "0.0954750749 0.000001")
list(APPEND DET_SHO_NODRIFT_VMCBATCH_SCALARS "latdev" "0.4243336664 0.000001")

list(APPEND DET_SHO_VMCBATCH_SCALARS "totenergy" "0.4500000000 0.000001")
list(APPEND DET_SHO_VMCBATCH_SCALARS "kinetic" "0.3142864882 0.000001")
list(APPEND DET_SHO_VMCBATCH_SCALARS "potential" "0.1357135118 0.000001")
list(APPEND DET_SHO_VMCBATCH_SCALARS "latdev" "0.6031711637 0.000001")

# The two occupied SHO orbitals give E = (3/2 + 5/2) * omega = 8 Ha at every sample.
list(APPEND DET_SHO_SPO_VMCBATCH_SCALARS "totenergy" "8.0 0.000001")
list(APPEND DET_SHO_SPO_VMCBATCH_SCALARS "variance" "0.0 0.000001")
list(APPEND DET_SHO_SPO_VMCBATCH_SCALARS "samples" "1024 0.0") # 8 blocks * 8 steps * 16 walkers
# The virial means <T> = <V> = E/2 have sampling error from the 768 retained samples.
# Frozen walkers would give T = 5 Ha and V = 3 Ha and fail these checks.
list(APPEND DET_SHO_SPO_VMCBATCH_SCALARS "kinetic" "4.0 0.17")
list(APPEND DET_SHO_SPO_VMCBATCH_SCALARS "potential" "4.0 0.17")

list(APPEND DET_GEP_VMC_SCALARS "totenergy" "0.4500000396 0.000001")
list(APPEND DET_GEP_VMC_SCALARS "kinetic" "0.3142864882 0.000001")
list(APPEND DET_GEP_VMC_SCALARS "potential" "0.1357135514 0.000001")
list(APPEND DET_GEP_VMC_SCALARS "latdev" "0.6031711637 0.000001")

list(APPEND DET_GEP_VMCBATCH_SCALARS "totenergy" "0.4500000666 0.000001")
list(APPEND DET_GEP_VMCBATCH_SCALARS "kinetic" "0.3142864882 0.000001")
list(APPEND DET_GEP_VMCBATCH_SCALARS "potential" "0.1357135118 0.000001")
list(APPEND DET_GEP_VMCBATCH_SCALARS "latdev" "0.6031711637 0.000001")

qmc_run_and_check(
  BASE_NAME short-sho-ionwf-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE vmc_sho.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES SHO_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-sho-ionwf-vmc_allp
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE vmc_sho_allp.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES SHO_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-sho-ionwf-vmc_nodrift
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE vmc_sho_nodrift.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES SHO_SCALARS # VMC
)


qmc_run_and_check(
  BASE_NAME deterministic-sho-ionwf-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE det_vmc_sho.xml
  SERIES 0
  SCALAR_VALUES DET_SHO_VMC_SCALARS)

qmc_run_and_check(
  BASE_NAME deterministic-sho-ionwf-vmc_allp
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE det_vmc_sho_allp.xml
  SERIES 0
  SCALAR_VALUES DET_SHO_ALLP_VMC_SCALARS)


qmc_run_and_check(
  BASE_NAME deterministic-sho-ionwf-vmc_nodrift
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE det_vmc_sho_nodrift.xml
  SERIES 0
  SCALAR_VALUES DET_SHO_NODRIFT_VMC_SCALARS)

qmc_run_and_check(
  BASE_NAME short-sho-ionwf-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE vmcbatch_sho.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES SHO_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME short-sho-ionwf-vmcbatch_nodrift
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE vmcbatch_sho_nodrift.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES SHO_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME deterministic-sho-ionwf-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE det_vmcbatch_sho.xml
  SERIES 0
  SCALAR_VALUES DET_SHO_VMCBATCH_SCALARS)

qmc_run_and_check(
  BASE_NAME deterministic-sho-ionwf-vmcbatch_nodrift
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE det_vmcbatch_sho_nodrift.xml
  SERIES 0
  SCALAR_VALUES DET_SHO_NODRIFT_VMCBATCH_SCALARS)

qmc_run_and_check(
  BASE_NAME deterministic-sho-ionwf-grad_lap
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE grad_lap.xml
  CHECK_SCRIPT check_grad_lap.py)

qmc_run_and_check(
  BASE_NAME deterministic-sho-spo-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/sho"
  INPUT_FILE det_vmcbatch_sho_spo.xml
  SERIES 0
  SCALAR_VALUES DET_SHO_SPO_VMCBATCH_SCALARS)

qmc_run_and_check(
  BASE_NAME short-grid_ext_pot-ionwf-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/grid_external_potential"
  INPUT_FILE vmc_grid_ext_pot.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES GEP_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME deterministic-grid_ext_pot-ionwf-vmc
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/grid_external_potential"
  INPUT_FILE det_vmc_grid_ext_pot.xml
  SERIES 0
  SCALAR_VALUES DET_GEP_VMC_SCALARS)

qmc_run_and_check(
  BASE_NAME short-grid_ext_pot-ionwf-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/grid_external_potential"
  INPUT_FILE vmcbatch_grid_ext_pot.xml
  THREADS 16
  SERIES 0
  SCALAR_VALUES GEP_SCALARS # VMC
)

qmc_run_and_check(
  BASE_NAME deterministic-grid_ext_pot-ionwf-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/models/grid_external_potential"
  INPUT_FILE det_vmcbatch_grid_ext_pot.xml
  SERIES 0
  SCALAR_VALUES DET_GEP_VMCBATCH_SCALARS)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
