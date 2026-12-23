cmake_minimum_required(VERSION 3.20)
project(rcslacpol_cpp VERSION 0.3 LANGUAGES CXX)

# C++ translation of RCSLACPOL (radiative corrections to polarized inclusive electron
# scattering, SLAC/JLab), 2012 configuration.

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
# No -ffast-math: the port must keep IEEE evaluation order to match gfortran -O2.
# -ffp-contract=off: never fuse a*b+c into FMA (gfortran -O2 on x86-64 has no FMA either).
set(CMAKE_CXX_FLAGS_RELEASE "-O2")
add_compile_options(-Wall -Wextra -Wno-unused-parameter -ffp-contract=off)

# Source layout: main.cpp at the top; headers in include/rcslacpol/<module>/, sources in
# src/<module>/ (with the two table files private to one source).  Modules:
#   core/      constants, shared run state (Context), gfortran-arithmetic helpers
#   models/    structure functions, form factors, asymmetries (2012 and 2021 model sets)
#   rc/        internal (Kukhto-Shumeiko) and external (Tsai) radiative corrections
#   numerics/  integrators (adaptive Simpson, Runge-Kutta)
#   target/    radiator models of the experiments and the integration over the target
#   io/        run-file / control-file / kinematics input, result writers (+ ROOT writer)
#   driver/    per-point calculation (Engine) and the run loop (program)
set(RCSLACPOL_SOURCES
    src/models/allm07.cpp src/models/christy_bosted09.cpp src/models/christy_kalantarians14.cpp src/models/christy21.cpp src/models/form_factors.cpp src/models/r1998.cpp
    src/models/sf2012.cpp src/models/sf2012_deuteron.cpp src/models/sf2021.cpp
    src/rc/eloss.cpp src/rc/external_rc.cpp src/rc/internal_rc.cpp
    src/target/radiator_e143.cpp src/target/radiator_e155.cpp src/target/radiator_eg1.cpp
    src/target/target_integration.cpp
    src/io/fortran_format.cpp src/io/list_directed.cpp src/io/run_config.cpp src/io/run_file.cpp
    src/io/legacy_control_file.cpp src/io/kinematics.cpp src/io/writers.cpp
    src/driver/engine.cpp src/driver/program.cpp)
add_library(rcslacpol STATIC ${RCSLACPOL_SOURCES})
target_include_directories(rcslacpol PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
# toml++ (header-only, MIT, vendored): used only by src/io/run_file.cpp
set_source_files_properties(src/io/run_file.cpp PROPERTIES
    INCLUDE_DIRECTORIES ${CMAKE_CURRENT_SOURCE_DIR}/third_party/tomlplusplus)

# Reproduce gfortran's use of glibc libmvec (vectorised pow in RESMODD) bit-for-bit.
option(RCSLACPOL_LIBMVEC "Call libmvec _ZGVbN2vv_pow where the Fortran oracle does" ON)
if(RCSLACPOL_LIBMVEC)
  find_library(MVEC_LIB NAMES mvec libmvec.so.1)
  if(MVEC_LIB AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
    target_compile_definitions(rcslacpol PUBLIC RCSLACPOL_LIBMVEC=1)
    target_link_libraries(rcslacpol PUBLIC ${MVEC_LIB})
  else()
    message(WARNING "libmvec not found: scalar pow used (1-ulp differences vs Fortran oracle)")
  endif()
endif()

add_executable(rcslacpol_cpp main.cpp)
target_link_libraries(rcslacpol_cpp PRIVATE rcslacpol)

# Model tables (data/): the executable looks for them in run.data_dir, $RCSLACPOL_DATA, then
# in the two directories compiled in here (source tree, installation), then in ".".
include(GNUInstallDirs)
set(RCSLACPOL_DATA "${CMAKE_CURRENT_SOURCE_DIR}/data" CACHE PATH "Directory with the model tables")
set(RCSLACPOL_INSTALL_DATA "${CMAKE_INSTALL_FULL_DATADIR}/rcslacpol/data")
set_property(SOURCE src/driver/program.cpp APPEND PROPERTY COMPILE_DEFINITIONS
             RCSLACPOL_SOURCE_DATA_DIR="${RCSLACPOL_DATA}" RCSLACPOL_INSTALL_DATA_DIR="${RCSLACPOL_INSTALL_DATA}")
install(TARGETS rcslacpol_cpp RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY data/ DESTINATION ${CMAKE_INSTALL_DATADIR}/rcslacpol/data)

# ---------------------------------------------------------------------------
# Optional ROOT output (results.root with tree and plots, rc_plots.pdf): src/io/root_writer.cpp
# is compiled into its own library only when ROOT is found, so the rest builds without ROOT.
# ---------------------------------------------------------------------------
option(RCSLACPOL_WITH_ROOT "Build the ROOT output (results.root, rc_plots.pdf) if ROOT is found" ON)
if(RCSLACPOL_WITH_ROOT)
  if(DEFINED ENV{ROOTSYS})
    list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
  endif()
  find_package(ROOT QUIET COMPONENTS RIO Tree Hist Gpad Graf)
  if(ROOT_FOUND)
    message(STATUS "ROOT ${ROOT_VERSION} found: building the ROOT output")
    add_library(rcslacpol_root STATIC src/io/root_writer.cpp)
    target_link_libraries(rcslacpol_root PUBLIC rcslacpol PRIVATE ROOT::Core ROOT::RIO ROOT::Tree ROOT::Hist
                          ROOT::Gpad ROOT::Graf)
    target_compile_definitions(rcslacpol PUBLIC RCSLACPOL_HAS_ROOT=1)
    target_link_libraries(rcslacpol_cpp PRIVATE rcslacpol_root)
  else()
    message(STATUS "ROOT not found: building without the ROOT output (formats root, pdf unavailable)")
  endif()
endif()

# ---------------------------------------------------------------------------
# Regression tests (always available): run the program on the cases of tests/regression and
# compare results.txt with the stored references (tests/tools/compare_results.cpp).
# ---------------------------------------------------------------------------
enable_testing()
set(RCSLACPOL_REGRESSION_TOLERANCE "1e-5" CACHE STRING
    "Relative tolerance of the regression tests (0 = identical printed values)")
add_executable(compare_results tests/tools/compare_results.cpp)
add_test(NAME regression_prepare_data
         COMMAND ${CMAKE_COMMAND} -DSRC=${CMAKE_CURRENT_SOURCE_DIR} -DWORK=${CMAKE_CURRENT_BINARY_DIR}/regression
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/prepare_data.cmake)
set_tests_properties(regression_prepare_data PROPERTIES FIXTURES_SETUP regression_data)
file(GLOB REGRESSION_CASES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/*.toml)
foreach(case_file ${REGRESSION_CASES})
  get_filename_component(case ${case_file} NAME_WE)
  add_test(NAME regression_${case}
           COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:rcslacpol_cpp> -DCOMPARE=$<TARGET_FILE:compare_results>
                   -DCASE=${case} -DSRC=${CMAKE_CURRENT_SOURCE_DIR} -DWORK=${CMAKE_CURRENT_BINARY_DIR}/regression
                   -DTOLERANCE=${RCSLACPOL_REGRESSION_TOLERANCE}
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/run_case.cmake)
  set_tests_properties(regression_${case} PROPERTIES FIXTURES_REQUIRED regression_data LABELS regression)
endforeach()
# After an intended change of the numbers: copy the new results into the references.
add_custom_target(regression_update_references
                  COMMAND ${CMAKE_COMMAND} -DSRC=${CMAKE_CURRENT_SOURCE_DIR} -DWORK=${CMAKE_CURRENT_BINARY_DIR}/regression
                          -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/update_references.cmake
                  COMMENT "Copying regression results into tests/regression/reference/")

# ---------------------------------------------------------------------------
# Unit-level validation against the original Fortran (maintainers only): the tests in
# tests/test_*.cpp call each C++ function and its Fortran twin, from the static library of
# the Fortran reference package of the suite, 2012 build ('make MODELS=2012 lib' in its folder).
# Configure with
#   -DRCSLACPOL_ORACLE_TESTS=ON -DORACLE_LIB=/path/to/fortran/build-2012/librcslacpol_fortran.a
# ---------------------------------------------------------------------------
set(ORACLE_LIB "" CACHE FILEPATH "Static library of the original Fortran routines (optional)")
option(RCSLACPOL_ORACLE_TESTS "Build the unit tests against the original Fortran" OFF)

if(RCSLACPOL_ORACLE_TESTS AND EXISTS "${ORACLE_LIB}")
  # Tests run in a scratch directory with symlinks to the data tables (some Fortran
  # routines write files into the working directory, e.g. RESMODD -> nhd.tbl1).
  set(TESTRUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/testrun)
  file(MAKE_DIRECTORY ${TESTRUN_DIR})
  file(GLOB DATA_FILES ${RCSLACPOL_DATA}/*)
  foreach(f ${DATA_FILES})
    get_filename_component(fn ${f} NAME)
    if(NOT EXISTS ${TESTRUN_DIR}/${fn})
      file(CREATE_LINK ${f} ${TESTRUN_DIR}/${fn} SYMBOLIC)
    endif()
  endforeach()
  file(GLOB ORACLE_TESTS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_*.cpp)
  list(FILTER ORACLE_TESTS EXCLUDE REGEX "test_sf2021\\.cpp$")   # 2021 oracle: see below
  foreach(t ${ORACLE_TESTS})
    get_filename_component(name ${t} NAME_WE)
    add_executable(${name} ${t})
    target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
    target_link_libraries(${name} PRIVATE rcslacpol ${ORACLE_LIB} gfortran m)
    target_compile_definitions(${name} PRIVATE RCSLACPOL_TESTDATA="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
    add_test(NAME ${name} COMMAND ${name} ${TESTRUN_DIR})
  endforeach()
endif()

# The 2021 model set (models.model_set = "2021", the default) against the 2021 build of the
# Fortran package (newSFs.f of 1/19/2026 with the fixes of defects B19, B55, B56; 'make lib';
# maintainers only): same routine names as the 2012 oracle, hence its own library and
# executable.  Configure with
#   -DRCSLACPOL_ORACLE_TESTS=ON -DORACLE_LIB_2021=/path/to/fortran/build/librcslacpol_fortran.a
set(ORACLE_LIB_2021 "" CACHE FILEPATH "Static library of the Fortran package, 2021 build (optional)")
if(RCSLACPOL_ORACLE_TESTS AND EXISTS "${ORACLE_LIB_2021}")
  set(TESTRUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/testrun)
  file(MAKE_DIRECTORY ${TESTRUN_DIR})
  file(GLOB DATA_FILES ${RCSLACPOL_DATA}/*)
  foreach(f ${DATA_FILES})
    get_filename_component(fn ${f} NAME)
    if(NOT EXISTS ${TESTRUN_DIR}/${fn})
      file(CREATE_LINK ${f} ${TESTRUN_DIR}/${fn} SYMBOLIC)
    endif()
  endforeach()
  add_executable(test_sf2021 tests/test_sf2021.cpp)
  target_include_directories(test_sf2021 PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(test_sf2021 PRIVATE rcslacpol ${ORACLE_LIB_2021} gfortran m)
  target_compile_definitions(test_sf2021 PRIVATE RCSLACPOL_TESTDATA="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
  add_test(NAME test_sf2021 COMMAND test_sf2021 ${TESTRUN_DIR})
endif()
