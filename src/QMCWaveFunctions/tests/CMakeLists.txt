#//////////////////////////////////////////////////////////////////////////////////////
#// This file is distributed under the University of Illinois/NCSA Open Source License.
#// See LICENSE file in top directory for details.
#//
#// Copyright (c) 2020 QMCPACK developers.
#//
#// File developed by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
#//                    Mark Dewing, markdewing@gmail.com, University of Illinois at Urbana-Champaign
#//
#// File created by: Ye Luo, yeluo@anl.gov, Argonne National Laboratory
#//////////////////////////////////////////////////////////////////////////////////////

add_library(minimal_wavefunction_pool MinimalWaveFunctionPool.cpp)
target_include_directories(minimal_wavefunction_pool PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(minimal_wavefunction_pool PUBLIC qmcwfs)

set(SRC_DIR wavefunction)
set(UTEST_DIR ${CMAKE_CURRENT_BINARY_DIR})

set(ALIASED_FILES)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1_pp/pwscf.pwscf.h5 diamondC_1x1x1.pwscf.h5)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/solids/diamondC_2x1x1_pp/pwscf.pwscf.h5 diamondC_2x1x1.pwscf.h5)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/solids/bccH_1x1x1_ae/pwscf.pwscf.h5 bccH.pwscf.h5)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/solids/hcpBe_1x1x1_pp/pwscf.pwscf.h5 hcpBe.pwscf.h5)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/converter/test_Bi_dirac/gold.orbs.h5 Bi.orbs.h5)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/solids/diamondC_2x1x1-Gaussian_pp/C_Diamond.h5 C_Diamond_2x1x1-Gaussian.h5)
make_file_alias(${qmcpack_SOURCE_DIR}/tests/solids/diamondC_2x1x1-Gaussian_pp_cplx/C_diamond-tiled-cplx.h5 C_Diamond_2x1x1-Gaussian-tiled-cplx.h5)

set(UTEST_INPUT_FILES ${ALIASED_FILES}
    ${qmcpack_SOURCE_DIR}/tests/solids/LiH_solid_1x1x1_pp/LiH-arb.pwscf.h5
    ${qmcpack_SOURCE_DIR}/tests/solids/LiH_solid_1x1x1_pp/LiH-x.pwscf.h5
    ${qmcpack_SOURCE_DIR}/tests/solids/monoO_noncollinear_1x1x1_pp/o2_45deg_spins.pwscf.h5
    ${qmcpack_SOURCE_DIR}/tests/solids/diamondC_1x1x1-Gaussian_pp_Tw_cplx/C_diamond-twist-third.h5
    ${qmcpack_SOURCE_DIR}/src/QMCWaveFunctions/tests/lcao_spinor.h5
    ${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD/LiH.orbs.h5
    ${qmcpack_SOURCE_DIR}/tests/molecules/LiH_ae_MSD/LiH.Multidet.h5
    ${qmcpack_SOURCE_DIR}/src/QMCWaveFunctions/tests/lcao_spinor_molecule.h5)

if(NOT QMC_DATA)
  message(VERBOSE "QMC_DATA not set. NiO_a16 based tests not added.")
elseif(NOT EXISTS ${QMC_DATA}/NiO)
  message("NiO directory under QMC_DATA does not exist. NiO_a16 based tests not added.")
else()

  set(H5_FILE NiO-fcc-supertwist111-supershift000-S4.h5)
  set(H5_FULL_PATH "${QMC_DATA}/NiO/${H5_FILE}")

  if(EXISTS ${H5_FULL_PATH})
    list(APPEND UTEST_INPUT_FILES ${H5_FULL_PATH})
    set(NiO_a16_H5_FOUND TRUE)
  else()
    message(VERBOSE "NiO_a16 based tests not added because the corresponding h5 file not found: ${H5_FULL_PATH}")
  endif()
endif()

list(APPEND UTEST_INPUT_FILES
    he_sto3g.wfj.xml
    ne_def2_svp.wfnoj.xml
    hcn.structure.xml
    hcn.wfnoj.xml
    hcn_downdet.cuspInfo.xml
    hcn_updet.cuspInfo.xml
    ethanol.structure.xml
    ethanol.wfnoj.xml
    ethanol_updet.cuspInfo.xml
    ethanol_downdet.cuspInfo.xml
    C_diamond-twist-third.structure.xml
    C_diamond-twist-third.wfj.xml
    cartesian_order.wfnoj.xml
    dirac_order.wfnoj.xml
    rot_Be_STO.wfnoj.xml
    rot_multi_1det_Be_STO.wfnoj.xml
    rot_multi_2det_Be_STO.wfnoj.xml)

if(NOT QMC_COMPLEX)
  set(MO_SRCS test_MO.cpp test_multiquintic_spline.cpp test_cartesian_ao.cpp test_RotatedSPOs_LCAO.cpp)
  if(NOT QMC_MIXED_PRECISION)
    set(MO_SRCS ${MO_SRCS} test_soa_cusp_corr.cpp)
  endif()
else()
  set(MO_SRCS test_pyscf_complex_MO.cpp test_MO_spinor.cpp test_LCAOSpinorBuilder.cpp)
endif()

set(COMMON_SRC test_variable_set.cpp test_OptimizableObject.cpp test_NaNguard.cpp)
set(TRIALWF_SRC
    test_TrialWaveFunction.cpp
    test_wavefunction_factory.cpp
    test_TrialWaveFunction_diamondC_2x1x1.cpp
    test_TrialWaveFunction_He.cpp
    test_wavefunction_pool.cpp
    test_example_he.cpp
    test_lattice_gaussian.cpp
    test_twf_fastderiv_raii.cpp
    test_twf_fastderiv.cpp
    test_TWFGrads.cpp)
if(ENABLE_DEEPQMC_INFERENCE)
  set(COMMON_SRC ${COMMON_SRC} test_deepqmc_bridge.cpp)
  set(TRIALWF_SRC ${TRIALWF_SRC} test_deepqmc_wfc.cpp)

  set(DEEPQMC_PYTHON_TEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/deepqmc_python_tests)
  file(MAKE_DIRECTORY ${DEEPQMC_PYTHON_TEST_DIR}/tmp)
  add_test(NAME deepqmc_hydra_config_discovery
    COMMAND ${Python3_EXECUTABLE} -m unittest test_deepqmc_infer_bridge)
  set_tests_properties(deepqmc_hydra_config_discovery PROPERTIES
    WORKING_DIRECTORY ${DEEPQMC_PYTHON_TEST_DIR}
    ENVIRONMENT "PYTHONPATH=${qmcpack_SOURCE_DIR}/src/QMCWaveFunctions/DeepQMC;TMPDIR=${DEEPQMC_PYTHON_TEST_DIR}/tmp")
endif()

set(SPOSET_SRC
    test_spo_collection_input_spline.cpp
    test_spo_collection_input_LCAO_xml.cpp
    test_spo_collection_input_MSD_LCAO_h5.cpp
    test_einset_diamondC.cpp
    test_einset_LiH.cpp
    test_einset_spinor.cpp
    test_spline_applyrotation.cpp
    test_spline_coefficient_staging.cpp
    test_CompositeSPOSet.cpp
    test_hybridrep.cpp
    test_pw.cpp
    test_ConstantSPOSet.cpp
    test_LCAOrbitalBuilder.cpp
    test_LCAO_diamondC_2x1x1.cpp
    test_RotatedSPOs.cpp
    ${MO_SRCS})
if(NiO_a16_H5_FOUND)
  set(SPOSET_SRC ${SPOSET_SRC} test_einset_NiO_a16.cpp)
endif()

set(JASTROW_SRC
    test_counting_jastrow.cpp
    test_polynomial_eeI_jastrow.cpp
    test_rpa_jastrow.cpp
    test_user_jastrow.cpp
    test_kspace_jastrow.cpp
    test_pade_jastrow.cpp
    test_short_range_cusp_jastrow.cpp
    test_J1_bspline.cpp
    test_J1OrbitalSoA.cpp
    test_J1Spin.cpp
    test_J2_bspline.cpp
    test_J2_derivatives.cpp
    test_jastrow_strain.cpp
    test_2d_jastrow.cpp)

set(DETERMINANT_SRC
    test_BackflowTransformation.cpp
    test_DiracDeterminant.cpp
    test_DiracDeterminantBatched.cpp
    test_DiracDeterminantWithBackflow.cpp
    test_multi_dirac_determinant.cpp
    test_DiracMatrix.cpp
    test_ci_configuration.cpp
    test_multi_slater_determinant.cpp
    test_SlaterDet.cpp
    test_SlaterDetWithBackflow.cpp
    test_slater_det_builder.cpp)

add_library(sposets_for_testing FakeSPO.cpp ConstantSPOSet.cpp)
target_include_directories(sposets_for_testing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(sposets_for_testing PUBLIC qmcwfs)

# @TODO: Remove when rotations work for complex stuff
#if(NOT QMC_COMPLEX)
#  if(NOT ENABLE_CUDA)
#    set(SPOSET_SRC test_RotatedSPOs.cpp ${SPOSET_SRC})
#  endif()
#endif()

if(ENABLE_CUDA)
  set(DETERMINANT_SRC ${DETERMINANT_SRC} test_DiracMatrixInverterCUDA.cpp test_cuBLAS_LU.cpp)
endif(ENABLE_CUDA)
if(ENABLE_SYCL OR ENABLE_CUDA)
  set(DETERMINANT_SRC ${DETERMINANT_SRC} test_SolverInverters.cpp)
endif()
if(ENABLE_OFFLOAD)
  set(DETERMINANT_SRC ${DETERMINANT_SRC} test_DiracMatrixInverterOMPTarget.cpp)
endif(ENABLE_OFFLOAD)

set(CATEGORY_MPI sposet)
set(CATEGORY_MPI_2_3 trialwf jastrow determinant)

foreach(CATEGORY common trialwf sposet jastrow determinant)
  set(UTEST_EXE test_${SRC_DIR}_${CATEGORY})
  set(UTEST_NAME deterministic-unit_${UTEST_EXE})
  string(TOUPPER "${CATEGORY}_SRC" SOURCE_FILE_VAR_NAME)
  add_executable(${UTEST_EXE} ${${SOURCE_FILE_VAR_NAME}})

  target_link_libraries(
    ${UTEST_EXE}
    catch_main
    qmcwfs
    platform_LA
    platform_runtime
    sposets_for_testing
    utilities_for_test
    container_testing
    minimal_particle_pool
    minimal_wavefunction_pool)
  if(USE_OBJECT_TARGET)
    target_link_libraries(${UTEST_EXE} qmcparticle qmcparticle_omptarget qmcwfs_omptarget spline2 spline2_omptarget qmcutil platform_omptarget_LA)
  endif()

  add_unit_test(BASENAME ${UTEST_NAME} TEST_BINARY $<TARGET_FILE:${UTEST_EXE}> INPUT_FILES ${UTEST_INPUT_FILES})

  if(CATEGORY IN_LIST CATEGORY_MPI)
    foreach(NUM_RANKS 2 3 6)
      add_unit_test(BASENAME ${UTEST_NAME} PROCS ${NUM_RANKS} TEST_BINARY $<TARGET_FILE:${UTEST_EXE}> INPUT_FILES ${UTEST_INPUT_FILES})
    endforeach()
  elseif(CATEGORY IN_LIST CATEGORY_MPI_2_3)
    add_unit_test(BASENAME ${UTEST_NAME} PROCS 2 THREADS 3 TEST_BINARY $<TARGET_FILE:${UTEST_EXE}> INPUT_FILES ${UTEST_INPUT_FILES})
  endif()

endforeach()

if(QMC_DEEPQMC_TEST_DATA_DIR AND BUILD_UNIT_TESTS)
  set(_deepqmc_test_name deepqmc-he-inference)
  add_unit_test(BASENAME ${_deepqmc_test_name} TEST_BINARY $<TARGET_FILE:test_wavefunction_trialwf>
    ARGS "PythonDeepQMCBridge can load a real DeepQMC He checkpoint" -s THREADS 1 PROCS 1)
  if(ADDED_UNIT_TEST_NAME)
    deepqmc_set_test_environment(${ADDED_UNIT_TEST_NAME})
    set_property(TEST ${ADDED_UNIT_TEST_NAME} APPEND PROPERTY LABELS "deepqmc;integration")
    set_tests_properties(${ADDED_UNIT_TEST_NAME} PROPERTIES TIMEOUT 120)
  endif()
endif()

if(ENABLE_DEEPQMC_INFERENCE AND BUILD_MICRO_BENCHMARKS)
  set(UTEST_EXE benchmark_deepqmc_wfc)
  add_executable(${UTEST_EXE} benchmark_deepqmc_wfc.cpp)
  target_link_libraries(
    ${UTEST_EXE}
    catch_main
    qmcwfs
    platform_LA
    platform_runtime
    utilities_for_test
    container_testing)
  if(USE_OBJECT_TARGET)
    target_link_libraries(${UTEST_EXE} qmcutil qmcparticle qmcparticle_omptarget qmcwfs_omptarget platform_omptarget_LA)
  endif()
  target_include_directories(${UTEST_EXE} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/..")
endif()

if((ENABLE_CUDA OR ENABLE_SYCL) AND BUILD_MICRO_BENCHMARKS)
  set(UTEST_EXE benchmark_diracmatrixcompute)
  set(UTEST_NAME deterministic-unit_${UTEST_EXE})
  set(BENCHMARK_SRC benchmark_SolverInverters.cpp)
  if(ENABLE_CUDA)
    set(BENCHMARK_SRC ${BENCHMARK_SRC} benchmark_DiracMatrixInverterCUDA.cpp)
  endif()
  add_executable(${UTEST_EXE} ${BENCHMARK_SRC})
  target_link_libraries(
    ${UTEST_EXE}
    catch_main
    qmcwfs
    platform_LA
    platform_runtime
    utilities_for_test
    container_testing)
  if(USE_OBJECT_TARGET)
    target_link_libraries(${UTEST_EXE} qmcutil qmcparticle qmcparticle_omptarget qmcwfs_omptarget platform_omptarget_LA)
  endif()
  #  target_include_directories(${UTEST_EXE} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../..")
  target_include_directories(${UTEST_EXE} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/..")
  add_unit_test(BASENAME ${UTEST_NAME} TEST_BINARY $<TARGET_FILE:${UTEST_EXE}> INPUT_FILES ${UTEST_INPUT_FILES})
endif()

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
