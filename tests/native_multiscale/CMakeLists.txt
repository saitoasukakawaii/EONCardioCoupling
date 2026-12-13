cmake_minimum_required(VERSION 3.21)
project(EONNativeMultiscale LANGUAGES CXX Fortran)
# A targeted test consumer avoids changing or rebuilding unrelated tests.
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
add_subdirectory("${CMAKE_CURRENT_LIST_DIR}/../.." coupling EXCLUDE_FROM_ALL)
foreach(target EON::CardioCoupling0D EON::CardioCoupling1D EON::CardioCouplingFSI)
  if(NOT TARGET "${target}")
    message(FATAL_ERROR "Missing real native solver adapter: ${target}")
  endif()
endforeach()
# The pinned PETSc environment already contains the GNU Fortran runtime used
# by OpenBLAS/FFTW. An outer CXX consumer of a nested static Fortran target
# did not propagate libgfortran in the final link. Bind the runtime from
# the very same prefix, not a second system runtime or an ABI stub.
set(EON_MULTISCALE_RUNTIME_ROOT "" CACHE PATH "Locked EONSim runtime prefix")
if(NOT EON_MULTISCALE_RUNTIME_ROOT OR NOT TARGET SmallTree)
  message(FATAL_ERROR "Native SmallTree and locked runtime prefix are required")
endif()
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  message(FATAL_ERROR "This qualification environment requires GNU Fortran")
endif()
find_file(EON_MULTISCALE_GFORTRAN NAMES libgfortran.so.5
  PATHS "${EON_MULTISCALE_RUNTIME_ROOT}/lib" NO_DEFAULT_PATH REQUIRED)
get_filename_component(_runtime "${EON_MULTISCALE_GFORTRAN}" REALPATH)
get_filename_component(_root "${EON_MULTISCALE_RUNTIME_ROOT}" REALPATH)
string(FIND "${_runtime}" "${_root}/lib/" _prefix)
if(NOT _prefix EQUAL 0)
  message(FATAL_ERROR "Fortran runtime escaped the locked dependency prefix")
endif()
target_link_libraries(SmallTree INTERFACE "${EON_MULTISCALE_GFORTRAN}")
message(STATUS "Explicit SmallTree Fortran runtime: ${_runtime}")
add_executable(test_native_multiscale test_native_multiscale.cpp)
target_link_libraries(test_native_multiscale PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D EON::CardioCouplingFSI)
target_compile_features(test_native_multiscale PRIVATE cxx_std_20)
