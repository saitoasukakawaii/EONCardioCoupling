cmake_minimum_required(VERSION 3.16)
project(EONCardioCoupling VERSION 0.2.0 LANGUAGES CXX)
include(CTest)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
find_package(Threads REQUIRED)

add_library(eoncardiocoupling STATIC src/coupling.cpp src/reference_models.cpp)
add_library(EON::CardioCoupling ALIAS eoncardiocoupling)
set_target_properties(eoncardiocoupling PROPERTIES EXPORT_NAME CardioCoupling)
target_compile_features(eoncardiocoupling PUBLIC cxx_std_17)
target_link_libraries(eoncardiocoupling PUBLIC Threads::Threads)
target_include_directories(eoncardiocoupling PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
if(MSVC)
  target_compile_options(eoncardiocoupling PRIVATE /W4 /fp:strict)
else()
  target_compile_options(eoncardiocoupling PRIVATE -Wall -Wextra -Wpedantic)
endif()

set(EON_CARDIO0D_SOURCE_DIR "" CACHE PATH "Optional EONCardio0D checkout")
if(EON_CARDIO0D_SOURCE_DIR AND NOT TARGET EON::Cardio0D)
  add_subdirectory("${EON_CARDIO0D_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/cardio0d" EXCLUDE_FROM_ALL)
endif()
if(TARGET EON::Cardio0D)
  add_library(eoncardiocoupling_cardio0d STATIC src/cardio0d_adapter.cpp)
  add_library(EON::CardioCoupling0D ALIAS eoncardiocoupling_cardio0d)
  target_link_libraries(eoncardiocoupling_cardio0d PUBLIC EON::CardioCoupling EON::Cardio0D)
  if(BUILD_TESTING)
    add_executable(test_cardio0d_adapter tests/test_cardio0d_adapter.cpp)
    target_link_libraries(test_cardio0d_adapter PRIVATE EON::CardioCoupling0D)
    add_test(NAME coupling_cardio0d_adapter COMMAND test_cardio0d_adapter)
    add_executable(test_cardio0d_closed_loop tests/test_cardio0d_closed_loop.cpp)
    target_link_libraries(test_cardio0d_closed_loop PRIVATE EON::CardioCoupling0D)
    add_test(NAME coupling_cardio0d_closed_loop COMMAND test_cardio0d_closed_loop)
  endif()
endif()

add_executable(eon-coupled-tube examples/coupled_tube.cpp)
target_link_libraries(eon-coupled-tube PRIVATE EON::CardioCoupling)
add_executable(eon-closed-loop examples/closed_loop.cpp)
target_link_libraries(eon-closed-loop PRIVATE EON::CardioCoupling)
if(BUILD_TESTING)
  add_executable(test_extended tests/test_extended.cpp)
  target_link_libraries(test_extended PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_extended COMMAND test_extended)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME coupling_closed_loop COMMAND ${CMAKE_COMMAND}
      "-DEXE=$<TARGET_FILE:eon-closed-loop>" "-DCASE=${CMAKE_CURRENT_SOURCE_DIR}/cases/closed_loop.case"
      "-DCSV=${CMAKE_CURRENT_BINARY_DIR}/closed_loop.csv" "-DPYTHON=${Python3_EXECUTABLE}"
      "-DVERIFY=${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_closed_loop.py" -P "${CMAKE_CURRENT_SOURCE_DIR}/tools/run_closed_loop.cmake")
  else()
    add_test(NAME coupling_closed_loop COMMAND eon-closed-loop "${CMAKE_CURRENT_SOURCE_DIR}/cases/closed_loop.case")
  endif()
  add_executable(test_coupling tests/test_coupling.cpp)
  target_link_libraries(test_coupling PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_core COMMAND test_coupling)
  add_test(NAME coupling_example COMMAND eon-coupled-tube)
endif()

install(TARGETS eoncardiocoupling EXPORT EONCardioCouplingTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES include/eoncardiocoupling/coupling.hpp include/eoncardiocoupling/reference_models.hpp include/eoncardiocoupling/domain_adapter.hpp
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/eoncardiocoupling)
set(config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/EONCardioCoupling")
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfigVersion.cmake"
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfig.cmake"
  "include(CMakeFindDependencyMacro)\nfind_dependency(Threads)\ninclude(\"\${CMAKE_CURRENT_LIST_DIR}/EONCardioCouplingTargets.cmake\")\n")
install(EXPORT EONCardioCouplingTargets NAMESPACE EON:: DESTINATION "${config_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfigVersion.cmake" DESTINATION "${config_dir}")
