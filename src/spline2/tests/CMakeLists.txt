#//////////////////////////////////////////////////////////////////////////////////////
#// This file is distributed under the University of Illinois/NCSA Open Source License.
#// See LICENSE file in top directory for details.
#//
#// Copyright (c) 2018 Jeongnim Kim and QMCPACK developers.
#//
#// File developed by:  Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
#//
#// File created by: Mark Dewing, mdewing@anl.gov, Argonne National Laboratory
#//////////////////////////////////////////////////////////////////////////////////////

set(SRC_DIR spline2)
set(UTEST_EXE test_${SRC_DIR})
set(UTEST_NAME deterministic-unit_test_${SRC_DIR})

set(SRCS test_multi_spline.cpp test_multi_spline_setter.cpp)
if(HAVE_MPI)
  list(APPEND SRCS test_multi_spline_MPI_shared.cpp)
endif()

add_executable(${UTEST_EXE} ${SRCS})
if(HAVE_MPI)
  target_link_libraries(${UTEST_EXE} message)
endif()
target_link_libraries(${UTEST_EXE} catch_main spline2 einspline qmcutil)
if(USE_OBJECT_TARGET)
  target_link_libraries(${UTEST_EXE} spline2_omptarget)
endif()

add_unit_test(BASENAME ${UTEST_NAME} TEST_BINARY $<TARGET_FILE:${UTEST_EXE}>)

get_property(CURRENT_TESTS DIRECTORY PROPERTY TESTS)
add_labels_for_tests("${CURRENT_TESTS}")
