include("${PROJECT_SOURCE_DIR}/CMake/test_labels.cmake")

# Add tests for conversion of GAMESS to QMCPACK input (via convert4qmc)

function(ADD_CONVERTER_TEST test_name)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/${test_name}"
                          "${CMAKE_CURRENT_BINARY_DIR}/${test_name}")
  set(EXE_NAME $<TARGET_FILE:convert4qmc>)
  if(HAVE_MPI)
    set(EXE_NAME ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:convert4qmc>)
    string(REPLACE ";" " " EXE_NAME "${EXE_NAME}")
  endif()
  add_test(NAME converter_${test_name}
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_BINARY_DIR}/converter_test.py"
                   "${CMAKE_CURRENT_BINARY_DIR}/${test_name}" --exe "${EXE_NAME}" --h5diff "${HDF5_DIFF_EXECUTABLE}")
  set_tests_properties(
    converter_${test_name}
    PROPERTIES FAIL_REGULAR_EXPRESSION
               "  FAIL"
               PASS_REGULAR_EXPRESSION
               "  pass"
               TIMEOUT
               120
               LABELS
               "converter;deterministic")
  if("asan" IN_LIST ENABLE_SANITIZER)
    set_property(
      TEST converter_${test_name}
      APPEND
      PROPERTY ENVIRONMENT LSAN_OPTIONS=${LSAN_OPTIONS})
  endif()
endfunction()

function(ADD_CONVERTER_JASTROW_TEST test_name)
  set(test_instance "${test_name}_jastrow")
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/${test_name}"
                          "${CMAKE_CURRENT_BINARY_DIR}/${test_instance}")
  set(EXE_NAME $<TARGET_FILE:convert4qmc>)
  if(HAVE_MPI)
    set(EXE_NAME ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:convert4qmc>)
    string(REPLACE ";" " " EXE_NAME "${EXE_NAME}")
  endif()
  add_test(NAME converter_${test_instance}
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_BINARY_DIR}/converter_test.py"
                   "${CMAKE_CURRENT_BINARY_DIR}/${test_instance}" --exe "${EXE_NAME}"
                   --h5diff "${HDF5_DIFF_EXECUTABLE}" --jastrow)
  set_tests_properties(
    converter_${test_instance}
    PROPERTIES FAIL_REGULAR_EXPRESSION
               "  FAIL"
               PASS_REGULAR_EXPRESSION
               "  pass"
               TIMEOUT
               120
               LABELS
               "converter;deterministic")
  if("asan" IN_LIST ENABLE_SANITIZER)
    set_property(
      TEST converter_${test_instance}
      APPEND
      PROPERTY ENVIRONMENT LSAN_OPTIONS=${LSAN_OPTIONS})
  endif()
endfunction()

function(ADD_PWCONVERTER_TEST test_name)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/${test_name}"
                          "${CMAKE_CURRENT_BINARY_DIR}/${test_name}")
  set(EXE_NAME $<TARGET_FILE:convertpw4qmc>)
  if(HAVE_MPI)
    set(EXE_NAME ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:convertpw4qmc>)
    string(REPLACE ";" " " EXE_NAME "${EXE_NAME}")
  endif()
  add_test(NAME converter_${test_name}
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_BINARY_DIR}/pwconverter_test.py"
                   "${CMAKE_CURRENT_BINARY_DIR}/${test_name}" --exe "${EXE_NAME}" --h5diff "${HDF5_DIFF_EXECUTABLE}")
  set_tests_properties(
    converter_${test_name}
    PROPERTIES FAIL_REGULAR_EXPRESSION
               "  FAIL"
               PASS_REGULAR_EXPRESSION
               "  pass"
               TIMEOUT
               120
               LABELS
               "converter;deterministic")
  if("asan" IN_LIST ENABLE_SANITIZER)
    set_property(
      TEST converter_${test_name}
      APPEND
      PROPERTY ENVIRONMENT LSAN_OPTIONS=${LSAN_OPTIONS})
  endif()
endfunction()

execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${CMAKE_CURRENT_SOURCE_DIR}/converter_test.py"
                        "${CMAKE_CURRENT_BINARY_DIR}")
add_converter_test(test_He_sto3g)
add_converter_jastrow_test(test_He_sto3g)
add_converter_test(test_Be_sto3g)
add_converter_test(test_Be_ccd)
add_converter_test(test_O_ext)
add_converter_test(test_C_sto3g)
add_converter_test(test_HCNp)
add_converter_test(test_aldet1)
add_converter_test(test_aldet5)
add_converter_test(test_aldet6)
if(HDF5_DIFF_EXECUTABLE)
  add_converter_test(test_HDF5_FeCO6)
  add_converter_test(test_HDF5_Be_ccd)
  add_converter_test(test_Bi_dirac)
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${CMAKE_CURRENT_SOURCE_DIR}/pwconverter_test.py"
                          "${CMAKE_CURRENT_BINARY_DIR}")
  add_pwconverter_test(test_NaCl_qbox)
  add_pwconverter_test(test_O2_pwscf)
  set(H5_REF ${qmcpack_SOURCE_DIR}/tests/solids/monoO_noncollinear_1x1x1_pp/o2_45deg_spins.pwscf.h5)
  maybe_symlink(${H5_REF} ${CMAKE_CURRENT_BINARY_DIR}/test_O2_pwscf/gold.h5)
else()
  message("Skipping converter tests with HDF output because executable h5diff was not found")
endif()
add_converter_test(test_LiH_pyscf)
add_converter_test(test_LiH_pyscf_UHF)
add_converter_test(test_LiH_MSD_pyscf)
add_converter_test(test_LiH_qp)
add_converter_test(test_C4_MSD_excited)
add_converter_test(test_diamond2_rmg)
add_converter_test(test_O_rmg)

set(converter_exe $<TARGET_FILE:convert4qmc>)
if(HAVE_MPI)
  list(PREPEND converter_exe ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS})
endif()

function(ADD_CONVERTER_ARGUMENT_FAILURE_TEST test_name expected)
  add_test(
    NAME deterministic-converter-${test_name}
    COMMAND
      ${Python3_EXECUTABLE} "${PROJECT_SOURCE_DIR}/src/QMCTools/ppconvert/test/expect_failure.py" --contains
      "${expected}" -- ${converter_exe} ${ARGN})
  set_tests_properties(deterministic-converter-${test_name} PROPERTIES LABELS "converter;deterministic" TIMEOUT 120)
endfunction()

add_converter_argument_failure_test(missing-input "Missing argument for -gamess" -gamess)
add_converter_argument_failure_test(missing-image-count "Missing argument for -NbImages" -NbImages 2 3)
add_converter_argument_failure_test(invalid-state "Invalid integer for -TargetState" -TargetState 3bad)
add_converter_argument_failure_test(overflowing-count "Invalid integer for -NaturalOrbitals" -NaturalOrbitals 999999999999)
add_converter_argument_failure_test(nonfinite-threshold "Invalid real number for -threshold" -threshold nan)
add_converter_argument_failure_test(invalid-grid-first "Invalid real number for -first" -gamess ignored.out -first 1e-6junk)
add_converter_argument_failure_test(missing-grid-size "Missing argument for -size" -gamess ignored.out -size)
add_converter_argument_failure_test(missing-grid-type-before-flag "Missing argument for -gridtype" -gamess ignored.out
                                    -gridtype -hdf5)
add_converter_argument_failure_test(invalid-grid-type "Invalid grid type for -gridtype" -gamess ignored.out -gridtype
                                    unknown)

add_test(
  NAME deterministic-converter-valid-options
  COMMAND ${converter_exe} -gamess "${CMAKE_CURRENT_SOURCE_DIR}/test_He_sto3g/he.out" -prefix validated-options
          -threshold 1e-8 -NbImages 2 3 4 -first 1e-6 -last 100 -size +1001 -numMO 1)
add_test(
  NAME deterministic-converter-prefix-matches-grid-option
  COMMAND ${converter_exe} -gamess "${CMAKE_CURRENT_SOURCE_DIR}/test_He_sto3g/he.out" -prefix -first)
set_tests_properties(deterministic-converter-valid-options deterministic-converter-prefix-matches-grid-option
                     PROPERTIES LABELS "converter;deterministic" TIMEOUT 120)
if("asan" IN_LIST ENABLE_SANITIZER)
  set_property(
    TEST deterministic-converter-valid-options deterministic-converter-prefix-matches-grid-option
    APPEND
    PROPERTY ENVIRONMENT LSAN_OPTIONS=${LSAN_OPTIONS})
endif()

if(HAVE_GPAW)
  include("${qmcpack_SOURCE_DIR}/CMake/python.cmake")
  check_python_reqs("numpy;h5py;ase;gpaw" gpaw4qmcpack_test add_tests)
  if(add_tests)
    message("Python dependencies met. Adding GPAW4QMCPACK tests")
    add_subdirectory("gpaw")
  endif()
endif()
