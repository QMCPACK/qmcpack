# Q.E. reference
#  LIST(APPEND DET_GRAPHENE_Z10_SCALARS "ionion" "14.002118125 0.000001")

list(APPEND DET_GRAPHENE_Z10_SCALARS "ionion" "14.00211652 0.000002")

qmc_run_and_check(
  BASE_NAME deterministic-grapheneC_1x1_z10_pp-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/grapheneC_1x1_pp"
  INPUT_FILE det_qmc_z10.in.xml
  SERIES 0
  SCALAR_VALUES DET_GRAPHENE_Z10_SCALARS # VMC
)

# Q.E. References
#  LIST(APPEND DET_GRAPHENE_Z30_SCALARS "ionion" "81.60597872 0.000001")

list(APPEND DET_GRAPHENE_Z30_SCALARS "ionion" "81.60576396 0.000006")

qmc_run_and_check(
  BASE_NAME deterministic-grapheneC_1x1_z30_pp-sd_jas-vmcbatch
  BASE_DIR "${qmcpack_SOURCE_DIR}/tests/solids/grapheneC_1x1_pp"
  INPUT_FILE det_qmc_z30.in.xml
  SERIES 0
  SCALAR_VALUES DET_GRAPHENE_Z30_SCALARS # VMC
)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
