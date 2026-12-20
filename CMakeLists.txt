cmake_minimum_required(VERSION 3.16)
project(EONCardioCoupling VERSION 0.2.0 LANGUAGES CXX)
include(CTest)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
find_package(Threads REQUIRED)

add_library(eoncardiocoupling STATIC
  src/coupling.cpp src/coupling_state.cpp src/coupling_trials.cpp src/reference_models.cpp
  src/reduced_petsc.cpp src/full_field.cpp)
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

option(EON_COUPLING_PETSC "Enable real-double PETSc interface GMRES (serial AIJ and reduced MatShell)" OFF)
set(petsc_package_dependencies "")
if(EON_COUPLING_PETSC)
  find_package(PkgConfig REQUIRED)
  pkg_search_module(PETSC REQUIRED IMPORTED_TARGET PETSc petsc)
  find_package(MPI REQUIRED COMPONENTS CXX)
  target_compile_definitions(eoncardiocoupling PRIVATE EON_COUPLING_HAS_PETSC=1)
  target_sources(eoncardiocoupling PRIVATE src/distributed_reduced.cpp src/team_coupler.cpp src/distributed_full_field.cpp)
  install(FILES include/eoncardiocoupling/distributed_reduced.hpp include/eoncardiocoupling/team_coupler.hpp include/eoncardiocoupling/distributed_full_field.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/eoncardiocoupling)
  # Installed distributed headers expose MPI_Comm. PETSc stays implementation-only.
  target_link_libraries(eoncardiocoupling PUBLIC MPI::MPI_CXX PRIVATE PkgConfig::PETSC)
  set(petsc_package_dependencies "find_dependency(PkgConfig)\npkg_search_module(PETSC REQUIRED IMPORTED_TARGET PETSc petsc)\nfind_dependency(MPI COMPONENTS CXX)\n")
  if(BUILD_TESTING)
    add_executable(test_petsc tests/test_petsc.cpp)
    target_link_libraries(test_petsc PRIVATE EON::CardioCoupling PkgConfig::PETSC MPI::MPI_CXX)
    add_test(NAME coupling_petsc COMMAND test_petsc)
    add_executable(test_distributed_reduced tests/test_distributed_reduced.cpp)
    target_link_libraries(test_distributed_reduced PRIVATE EON::CardioCoupling PkgConfig::PETSC MPI::MPI_CXX)
    foreach(ranks 1 2)
      add_test(NAME coupling_distributed_reduced_rank${ranks}
        COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:test_distributed_reduced> ${MPIEXEC_POSTFLAGS} "${CMAKE_CURRENT_BINARY_DIR}/distributed-rank${ranks}.csv")
      set_tests_properties(coupling_distributed_reduced_rank${ranks} PROPERTIES TIMEOUT 180)
    endforeach()
    add_executable(test_distributed_full_field tests/test_distributed_full_field.cpp)
    target_link_libraries(test_distributed_full_field PRIVATE EON::CardioCoupling PkgConfig::PETSC MPI::MPI_CXX)
    foreach(ranks 1 2)
      add_test(NAME coupling_distributed_full_field_rank${ranks}
        COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:test_distributed_full_field> ${MPIEXEC_POSTFLAGS} "${CMAKE_CURRENT_BINARY_DIR}/full-field-rank${ranks}.csv")
      set_tests_properties(coupling_distributed_full_field_rank${ranks} PROPERTIES TIMEOUT 180)
    endforeach()
    add_executable(test_team_coupler tests/test_team_coupler.cpp)
    target_link_libraries(test_team_coupler PRIVATE EON::CardioCoupling PkgConfig::PETSC MPI::MPI_CXX)
    foreach(ranks 2 4)
      add_test(NAME coupling_team_coupler_rank${ranks}
        COMMAND "${MPIEXEC_EXECUTABLE}" ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:test_team_coupler> ${MPIEXEC_POSTFLAGS})
      set_tests_properties(coupling_team_coupler_rank${ranks} PROPERTIES TIMEOUT 180
        ENVIRONMENT "OMPI_MCA_rmaps_base_oversubscribe=1;PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe")
    endforeach()
  endif()
endif()

option(EON_CARDIO0D_STAGE_WAVEFORM "Use patched upstream RK4 stage pressure waveform API" OFF)
set(EON_CARDIO0D_SOURCE_DIR "" CACHE PATH "Optional EONCardio0D checkout")
option(EON_CARDIO0D_NUMERIC_ONLY "Link the pinned upstream numerical kernels without case-file parsers" OFF)
if(EON_CARDIO0D_SOURCE_DIR AND NOT TARGET EON::Cardio0D)
  if(EON_CARDIO0D_NUMERIC_ONLY)
    add_library(eoncardio0d_numeric STATIC
      "${EON_CARDIO0D_SOURCE_DIR}/src/network.cpp"
      "${EON_CARDIO0D_SOURCE_DIR}/src/rk4.cpp"
      "${EON_CARDIO0D_SOURCE_DIR}/src/mynard.cpp"
      "${EON_CARDIO0D_SOURCE_DIR}/src/coronary.cpp")
    target_include_directories(eoncardio0d_numeric PUBLIC "${EON_CARDIO0D_SOURCE_DIR}/include")
    target_compile_features(eoncardio0d_numeric PUBLIC cxx_std_17)
    add_library(EON::Cardio0D ALIAS eoncardio0d_numeric)
  else()
    add_subdirectory("${EON_CARDIO0D_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/cardio0d" EXCLUDE_FROM_ALL)
  endif()
endif()
if(TARGET EON::Cardio0D)
  add_library(eoncardiocoupling_cardio0d STATIC src/cardio0d_adapter.cpp)
  add_library(EON::CardioCoupling0D ALIAS eoncardiocoupling_cardio0d)
  target_link_libraries(eoncardiocoupling_cardio0d PUBLIC EON::CardioCoupling EON::Cardio0D)
  if(EON_CARDIO0D_STAGE_WAVEFORM)
    target_compile_definitions(eoncardiocoupling_cardio0d PUBLIC EON_CARDIO0D_STAGE_WAVEFORM=1)
  endif()
  if(BUILD_TESTING)
    add_executable(test_cardio0d_tangent tests/test_cardio0d_tangent.cpp)
    target_link_libraries(test_cardio0d_tangent PRIVATE EON::CardioCoupling0D)
    add_test(NAME coupling_cardio0d_tangent COMMAND test_cardio0d_tangent)
    add_executable(test_cardio0d_adapter tests/test_cardio0d_adapter.cpp)
    target_link_libraries(test_cardio0d_adapter PRIVATE EON::CardioCoupling0D)
    add_test(NAME coupling_cardio0d_adapter COMMAND test_cardio0d_adapter)
    add_executable(test_cardio0d_closed_loop tests/test_cardio0d_closed_loop.cpp)
    target_link_libraries(test_cardio0d_closed_loop PRIVATE EON::CardioCoupling0D)
    add_test(NAME coupling_cardio0d_closed_loop COMMAND test_cardio0d_closed_loop)
  endif()
endif()

# The core stays C++17; only the optional native 1D adapter needs C++20.
set(EON_CARDIO1D_SOURCE_DIR "" CACHE PATH "Patched EONCardio1D source checkout")
if(EON_CARDIO1D_SOURCE_DIR AND NOT TARGET EON::Cardio1D)
  enable_language(Fortran)
  add_subdirectory("${EON_CARDIO1D_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/cardio1d" EXCLUDE_FROM_ALL)
endif()
if(TARGET EON::Cardio1D)
  add_library(eoncardiocoupling_cardio1d STATIC src/cardio1d_adapter.cpp)
  add_library(EON::CardioCoupling1D ALIAS eoncardiocoupling_cardio1d)
  target_link_libraries(eoncardiocoupling_cardio1d PUBLIC EON::CardioCoupling EON::Cardio1D)
  target_compile_features(eoncardiocoupling_cardio1d PUBLIC cxx_std_20)
  if(BUILD_TESTING)
    add_executable(test_cardio1d_adapter tests/test_cardio1d_adapter.cpp)
    target_link_libraries(test_cardio1d_adapter PRIVATE EON::CardioCoupling1D)
    add_test(NAME coupling_cardio1d_adapter COMMAND test_cardio1d_adapter)
    if(TARGET EON::CardioCoupling0D)
      add_executable(test_native_impedance_reflection tests/test_impedance_reflection.cpp)
      target_compile_definitions(test_native_impedance_reflection PRIVATE EON_IMPEDANCE_NATIVE=1)
      target_link_libraries(test_native_impedance_reflection PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_impedance_reflection COMMAND test_native_impedance_reflection
        "${CMAKE_CURRENT_BINARY_DIR}/native_impedance_reflection.csv")
      set_tests_properties(coupling_native_impedance_reflection PROPERTIES TIMEOUT 300 FIXTURES_SETUP native_impedance_raw)
    endif()
    if(TARGET EON::CardioCoupling0D)
      add_executable(test_native_refinement tests/test_native_refinement.cpp)
      target_link_libraries(test_native_refinement PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_refinement COMMAND test_native_refinement
        "${CMAKE_CURRENT_BINARY_DIR}/native_refinement_ledger.csv"
        "${CMAKE_CURRENT_BINARY_DIR}/native_refinement_fields.csv")
      set_tests_properties(coupling_native_refinement PROPERTIES TIMEOUT 300)
      add_executable(test_native_full_field_1d tests/test_native_full_field_1d.cpp)
      target_link_libraries(test_native_full_field_1d PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_full_field_1d COMMAND test_native_full_field_1d)
      add_executable(test_native_closed_loop tests/test_native_closed_loop.cpp)
      target_link_libraries(test_native_closed_loop PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_closed_loop COMMAND test_native_closed_loop "${CMAKE_CURRENT_BINARY_DIR}/native_closed_loop.csv")
      add_executable(test_native_y_rcr tests/test_native_y_rcr.cpp)
      target_link_libraries(test_native_y_rcr PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_y_rcr COMMAND test_native_y_rcr "${CMAKE_CURRENT_BINARY_DIR}/native_y_rcr.csv")
      set_tests_properties(coupling_native_y_rcr PROPERTIES TIMEOUT 120)
      add_test(NAME coupling_native_y_multirate COMMAND test_native_y_rcr --multirate "${CMAKE_CURRENT_BINARY_DIR}/native_y_multirate.csv")
      set_tests_properties(coupling_native_y_multirate PROPERTIES TIMEOUT 180)
      add_executable(test_native_periodic tests/test_native_periodic.cpp)
      target_link_libraries(test_native_periodic PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_periodic COMMAND test_native_periodic
        "${CMAKE_CURRENT_BINARY_DIR}/periodic_previous.csv" "${CMAKE_CURRENT_BINARY_DIR}/periodic_next.csv"
        "${CMAKE_CURRENT_BINARY_DIR}/periodic_metadata.json")
      set_tests_properties(coupling_native_periodic PROPERTIES TIMEOUT 600)
      add_executable(test_native_biventricular_full_field tests/test_native_biventricular_full_field.cpp)
      target_link_libraries(test_native_biventricular_full_field PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
      add_test(NAME coupling_native_biventricular_full_field COMMAND test_native_biventricular_full_field
        "${CMAKE_CURRENT_BINARY_DIR}/biventricular_ledger.csv"
        "${CMAKE_CURRENT_BINARY_DIR}/biventricular_zero.csv"
        "${CMAKE_CURRENT_BINARY_DIR}/biventricular_cells.csv")
      set_tests_properties(coupling_native_biventricular_full_field PROPERTIES TIMEOUT 300)
      # Long, opt-in qualification: do not repeat this beat in the ordinary
      # native regression suite or on unrelated source changes.
      option(EON_COUPLING_LONG_BEAT_VALIDATION "Enable continuous full-field cardiac beat qualification" OFF)
      if(EON_COUPLING_LONG_BEAT_VALIDATION)
        add_executable(test_native_biventricular_beat tests/test_native_biventricular_beat.cpp)
        target_link_libraries(test_native_biventricular_beat PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
        add_test(NAME coupling_native_biventricular_beat COMMAND test_native_biventricular_beat
          "${CMAKE_CURRENT_BINARY_DIR}/biventricular_beat.csv")
        set_tests_properties(coupling_native_biventricular_beat PROPERTIES TIMEOUT 1200)
      endif()
    endif()
  endif()
endif()

# Optional native MPI FSI source integration; default core remains C++17
# without EONSim/PETSc. The checkout must carry the pinned external-port overlay.
set(EON_COUPLING_EONSIM_SOURCE_DIR "" CACHE PATH "Patched EONSim-new source checkout")
if(EON_COUPLING_EONSIM_SOURCE_DIR AND NOT TARGET EONSim::core)
  enable_language(C)
  function(eon_coupling_add_eonsim)
    set(BUILD_TESTING OFF)
    add_subdirectory("${EON_COUPLING_EONSIM_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/eonsim-native" EXCLUDE_FROM_ALL)
  endfunction()
  eon_coupling_add_eonsim()
endif()
if(TARGET EONSim::core)
  # The pinned external-window overlay uses the standalone ALE geometry header.
  # Only its native FSI translation units require this include path.
  if(TARGET eonsim_physics_objects)
    target_include_directories(eonsim_physics_objects PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
  endif()
  add_library(eoncardiocoupling_fsi STATIC src/eonsim_fsi_adapter.cpp)
  add_library(EON::CardioCouplingFSI ALIAS eoncardiocoupling_fsi)
  target_link_libraries(eoncardiocoupling_fsi PUBLIC EON::CardioCoupling EONSim::core)
  if(BUILD_TESTING)
    add_executable(test_fsi_face_pressures tests/test_fsi_face_pressures.cpp)
    target_link_libraries(test_fsi_face_pressures PRIVATE EONSim::kernels)
    add_test(NAME coupling_fsi_face_pressures COMMAND test_fsi_face_pressures)
    add_executable(test_eonsim_fsi_multiport tests/test_eonsim_fsi_multiport.cpp)
    target_link_libraries(test_eonsim_fsi_multiport PRIVATE EON::CardioCouplingFSI)
    add_executable(test_eonsim_fsi_moving tests/test_eonsim_fsi_moving.cpp)
    target_link_libraries(test_eonsim_fsi_moving PRIVATE EON::CardioCouplingFSI)
    add_executable(test_eonsim_fsi_time tests/test_eonsim_fsi_time.cpp)
    target_link_libraries(test_eonsim_fsi_time PRIVATE EON::CardioCouplingFSI)
    add_executable(test_eonsim_fsi_tangent tests/test_eonsim_fsi_tangent.cpp)
    target_link_libraries(test_eonsim_fsi_tangent PRIVATE EON::CardioCouplingFSI)
  endif()
  if(BUILD_TESTING AND TARGET EON::CardioCoupling0D)
    add_executable(test_eonsim_fsi_adapter tests/test_eonsim_fsi_adapter.cpp)
    target_link_libraries(test_eonsim_fsi_adapter PRIVATE EON::CardioCouplingFSI EON::CardioCoupling0D)
  endif()
endif()

add_executable(eon-coupled-tube examples/coupled_tube.cpp)
target_link_libraries(eon-coupled-tube PRIVATE EON::CardioCoupling)
add_executable(eon-closed-loop examples/closed_loop.cpp)
target_link_libraries(eon-closed-loop PRIVATE EON::CardioCoupling)
if(BUILD_TESTING)
  add_executable(test_interface_schur tests/test_interface_schur.cpp)
  target_link_libraries(test_interface_schur PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_interface_schur COMMAND test_interface_schur)
  add_executable(test_linearization tests/test_linearization.cpp)
  target_link_libraries(test_linearization PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_linearization COMMAND test_linearization)
  add_executable(test_full_field tests/test_full_field.cpp)
  target_link_libraries(test_full_field PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_full_field COMMAND test_full_field)
  add_executable(test_full_field_periodic tests/test_full_field_periodic.cpp)
  target_link_libraries(test_full_field_periodic PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_full_field_periodic COMMAND test_full_field_periodic)
  add_executable(test_be_branch tests/test_be_branch.cpp)
  target_include_directories(test_be_branch PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_compile_features(test_be_branch PRIVATE cxx_std_17)
  add_test(NAME coupling_be_branch COMMAND test_be_branch)
  add_executable(test_reduced_operator tests/test_reduced_operator.cpp)
  target_link_libraries(test_reduced_operator PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_reduced_operator COMMAND test_reduced_operator)
  add_executable(test_time_exchange tests/test_time_exchange.cpp)
  target_link_libraries(test_time_exchange PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_time_exchange COMMAND test_time_exchange)
  add_executable(test_substep_sensitivity tests/test_substep_sensitivity.cpp)
  target_link_libraries(test_substep_sensitivity PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_substep_sensitivity COMMAND test_substep_sensitivity)
  add_executable(test_ale_face tests/test_ale_face.cpp)
  target_link_libraries(test_ale_face PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_ale_face COMMAND test_ale_face)
  add_executable(test_periodic tests/test_periodic.cpp)
  target_link_libraries(test_periodic PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_periodic COMMAND test_periodic)
  add_executable(test_extended tests/test_extended.cpp)
  target_link_libraries(test_extended PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_extended COMMAND test_extended)
  add_executable(test_linear_impedance_reflection tests/test_impedance_reflection.cpp)
  target_link_libraries(test_linear_impedance_reflection PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_linear_impedance_reflection COMMAND test_linear_impedance_reflection
    "${CMAKE_CURRENT_BINARY_DIR}/linear_impedance_reflection.csv")
  set_tests_properties(coupling_linear_impedance_reflection PROPERTIES TIMEOUT 120 FIXTURES_SETUP linear_impedance_raw)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME coupling_multiscale_graph COMMAND "${Python3_EXECUTABLE}" -B
      "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_multiscale_graph.py")
    add_test(NAME coupling_impedance_audit_self_test COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_impedance_reflection.py" --self-test)
    add_test(NAME coupling_linear_impedance_audit COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_impedance_reflection.py" linear
      "${CMAKE_CURRENT_BINARY_DIR}/linear_impedance_reflection.csv"
      "${CMAKE_CURRENT_BINARY_DIR}/linear_impedance_audit.json")
    set_tests_properties(coupling_linear_impedance_audit PROPERTIES FIXTURES_REQUIRED linear_impedance_raw)
    if(TARGET test_native_impedance_reflection)
      add_test(NAME coupling_native_impedance_audit COMMAND "${Python3_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_impedance_reflection.py" native
        "${CMAKE_CURRENT_BINARY_DIR}/native_impedance_reflection.csv"
        "${CMAKE_CURRENT_BINARY_DIR}/native_impedance_audit.json")
      set_tests_properties(coupling_native_impedance_audit PROPERTIES FIXTURES_REQUIRED native_impedance_raw)
    endif()
    add_test(NAME coupling_waveform_metrics COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tools/test_compare_waveforms.py")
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
  add_executable(test_window_transactions tests/test_window_transactions.cpp)
  target_link_libraries(test_window_transactions PRIVATE EON::CardioCoupling)
  add_test(NAME coupling_window_transactions COMMAND test_window_transactions)
  add_test(NAME coupling_example COMMAND eon-coupled-tube)
endif()

install(TARGETS eoncardiocoupling EXPORT EONCardioCouplingTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES
  include/eoncardiocoupling/coupling.hpp
  include/eoncardiocoupling/reference_models.hpp
  include/eoncardiocoupling/domain_adapter.hpp
  include/eoncardiocoupling/periodic.hpp
  include/eoncardiocoupling/ale_face.hpp
  include/eoncardiocoupling/time_exchange.hpp
  include/eoncardiocoupling/linearization.hpp
  include/eoncardiocoupling/reduced_operator.hpp
  include/eoncardiocoupling/reduced_petsc.hpp
  include/eoncardiocoupling/substep_sensitivity.hpp
  include/eoncardiocoupling/full_field.hpp
  include/eoncardiocoupling/full_field_periodic.hpp
  include/eoncardiocoupling/csr_field.hpp
  include/eoncardiocoupling/fsi_field_partition.hpp
  include/eoncardiocoupling/storage_port.hpp
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/eoncardiocoupling)
set(config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/EONCardioCoupling")
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfigVersion.cmake"
  VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfig.cmake"
  "include(CMakeFindDependencyMacro)\nfind_dependency(Threads)\n${petsc_package_dependencies}include(\"\${CMAKE_CURRENT_LIST_DIR}/EONCardioCouplingTargets.cmake\")\n")
install(EXPORT EONCardioCouplingTargets NAMESPACE EON:: DESTINATION "${config_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfig.cmake"
  "${CMAKE_CURRENT_BINARY_DIR}/EONCardioCouplingConfigVersion.cmake" DESTINATION "${config_dir}")

# Native mixed graph manifest consumer; deliberately unavailable for numeric-only 0D builds.
if(TARGET EON::CardioCoupling0D AND TARGET EON::CardioCoupling1D AND NOT EON_CARDIO0D_NUMERIC_ONLY)
  add_executable(eon-multiscale apps/multiscale.cpp)
  target_link_libraries(eon-multiscale PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
endif()

if(TARGET EON::CardioCoupling0D AND BUILD_TESTING)
  add_executable(test_multiscale_storage tests/test_multiscale_storage.cpp)
  target_link_libraries(test_multiscale_storage PRIVATE EON::CardioCoupling0D)
  add_test(NAME coupling_multiscale_storage COMMAND test_multiscale_storage)
endif()

# Independent native multiterritory qualification; only available with both native solvers.
if(BUILD_TESTING AND TARGET EON::CardioCoupling0D AND TARGET EON::CardioCoupling1D)
  add_executable(test_native_multiterritory tests/test_native_multiterritory.cpp)
  target_link_libraries(test_native_multiterritory PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
  add_test(NAME coupling_native_multiterritory COMMAND test_native_multiterritory
    "${CMAKE_CURRENT_BINARY_DIR}/native_multiterritory_ledger.csv"
    "${CMAKE_CURRENT_BINARY_DIR}/native_multiterritory_fields.csv")
  set_tests_properties(coupling_native_multiterritory PROPERTIES TIMEOUT 300 FIXTURES_SETUP native_multiterritory_raw)
  if(Python3_Interpreter_FOUND)
    add_test(NAME coupling_native_multiterritory_audit COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/tools/verify_native_multiterritory.py"
      "${CMAKE_CURRENT_BINARY_DIR}/native_multiterritory_ledger.csv"
      "${CMAKE_CURRENT_BINARY_DIR}/native_multiterritory_fields.csv"
      "${CMAKE_CURRENT_BINARY_DIR}/native_multiterritory_audit.json")
    set_tests_properties(coupling_native_multiterritory_audit PROPERTIES FIXTURES_REQUIRED native_multiterritory_raw)
  endif()
endif()

# Published mixed-boundary benchmark, built only with explicitly compatible
# native snapshots containing physical coordinates and static wall pressure.
option(EON_COUPLING_BOILEAU_VALIDATION "Build the original-data external RCR benchmark" OFF)
if(EON_COUPLING_BOILEAU_VALIDATION)
  if(NOT TARGET EON::CardioCoupling0D OR NOT TARGET EON::CardioCoupling1D)
    message(FATAL_ERROR "Boileau validation requires both native adapters")
  endif()
  add_executable(eon-boileau-coupler validation/boileau_native_coupler.cpp)
  target_link_libraries(eon-boileau-coupler PRIVATE EON::CardioCoupling0D EON::CardioCoupling1D)
endif()
