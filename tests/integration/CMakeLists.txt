cmake_minimum_required(VERSION 3.16)

find_package(Python3 COMPONENTS Interpreter REQUIRED)

# This test is intentionally optional because it runs a full docking workflow
# and can take significantly longer than unit tests.
# STATES, for a multi-state (F3Dock flex or domain sampling) case, lists the
# per-state output files the run produces, by the tag dockingMain appends to
# outFile: `f<flex index>d<domain index>`. Each state's table is then compared
# against its own baseline, `<expected stem>.<tag>.txt`. Without STATES the
# case is single-state and compares EXPECTED itself.
# THREADS, when given, overrides the input's own `numThreads`, so a case can
# re-run an existing input on several threads against the same baseline
# without a second copy of the input.
function(add_f2dock_integration_case case_name)
  cmake_parse_arguments(ARG "ALLOW_GENERATE_BASELINE" "INPUT;EXPECTED;ROWS;ABS_TOL;REL_TOL;THREADS" "STATES" ${ARGN})

  if(NOT EXISTS "${ARG_INPUT}")
    message(FATAL_ERROR "Missing integration input file: ${ARG_INPUT}")
  endif()
  if(ARG_ALLOW_GENERATE_BASELINE)
    set(_allow_generate ON)
  elseif(ARG_STATES)
    # The per-state baselines are checked by the runner, which knows how to
    # derive each one's name from EXPECTED.
    set(_allow_generate OFF)
  else()
    if(NOT EXISTS "${ARG_EXPECTED}")
      message(FATAL_ERROR "Missing integration expected output: ${ARG_EXPECTED}")
    endif()
    set(_allow_generate OFF)
  endif()

  add_test(
    NAME integration_${case_name}
    COMMAND ${CMAKE_COMMAND}
      -DF2DOCK_EXE=$<TARGET_FILE:F2Dock>
      -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
      -DBINARY_DIR=${CMAKE_BINARY_DIR}
      -DCASE_NAME=${case_name}
      -DINPUT_TEMPLATE=${ARG_INPUT}
      -DEXPECTED_OUTPUT=${ARG_EXPECTED}
      -DCOMPARE_ROWS=${ARG_ROWS}
      -DABS_TOL=${ARG_ABS_TOL}
      -DREL_TOL=${ARG_REL_TOL}
      -DALLOW_GENERATE_BASELINE=${_allow_generate}
      -DSTATE_TAGS=${ARG_STATES}
      -DTHREADS=${ARG_THREADS}
      -DPYTHON_EXECUTABLE=${Python3_EXECUTABLE}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/RunAndCompareF2Dock.cmake
  )

  set_tests_properties(integration_${case_name} PROPERTIES
    LABELS "integration"
    TIMEOUT 1800
  )
endfunction()

add_f2dock_integration_case(
  1ACB
  INPUT    "${CMAKE_CURRENT_SOURCE_DIR}/inputs/1ACB_smoke.inp"
  EXPECTED "${CMAKE_CURRENT_SOURCE_DIR}/expected/1ACB_smoke_out.txt"
  ROWS     50
  ABS_TOL  1e-3
  REL_TOL  1e-5
)

add_f2dock_integration_case(
  1A2K
  INPUT    "${CMAKE_CURRENT_SOURCE_DIR}/inputs/1A2K_smoke.inp"
  EXPECTED "${CMAKE_CURRENT_SOURCE_DIR}/expected/1A2K_smoke_out.txt"
  ROWS     50
  ABS_TOL  1e-3
  REL_TOL  1e-5
)

# The same two complexes on four threads, against the same baselines. Every
# golden ran on one thread while four is both the built-in default
# (`numThreads` in `f2dock::set_default_params`, src/f2dock/Params.cpp) and
# what all five shipped example parameter files ask for, so the path users
# actually take was the one path never checked.
#
# They share the single-threaded baselines deliberately: the claim under test
# is that thread count does not change results beyond the tolerances, not that
# four threads has results of its own. Measured on this pair, four threads is
# byte-identical run to run and differs from one thread only in the last
# printed digit -- `58.94757` against `58.94756`, and the sign of a printed
# zero. `numThreads` is clamped only to the rotation count, never to the
# machine's core count, so the partition is the same on every runner.
add_f2dock_integration_case(
  1ACB_threads
  INPUT    "${CMAKE_CURRENT_SOURCE_DIR}/inputs/1ACB_smoke.inp"
  EXPECTED "${CMAKE_CURRENT_SOURCE_DIR}/expected/1ACB_smoke_out.txt"
  THREADS  4
  ROWS     50
  ABS_TOL  1e-3
  REL_TOL  1e-5
)

add_f2dock_integration_case(
  1A2K_threads
  INPUT    "${CMAKE_CURRENT_SOURCE_DIR}/inputs/1A2K_smoke.inp"
  EXPECTED "${CMAKE_CURRENT_SOURCE_DIR}/expected/1A2K_smoke_out.txt"
  THREADS  4
  ROWS     50
  ABS_TOL  1e-3
  REL_TOL  1e-5
)

# Phase 3 F3Dock multi-state regression: same complex as 1A2K but with
# the F3Dock outer flex-state loop enabled. The input's
# "flexHingeAxis ... 0.0 0.0872664626 2" is a two-step sweep about one
# z-axis hinge -- 0 deg and 5 deg, so two states, not three. Verifies
# that dockingMain is correctly re-entered once per state, that A-side
# (receptor) coordinates are perturbed per state, and that pose
# records are tagged with the originating flex state id.
#
# One baseline per state. There used to be a single baseline said to hold
# "the expected three per-state result tables in sequence", but it held one
# table: dockingMain opened outFile with "w" once per state, so a run kept
# only the last state's. State f0 is the identity hinge, and its table now
# matches the rigid 1A2K case's baseline, which is the check that each state
# starts from the coordinates the caller passed rather than the ones the
# state before it centred.
add_f2dock_integration_case(
  1A2K_flex
  INPUT    "${CMAKE_CURRENT_SOURCE_DIR}/inputs/1A2K_flex_smoke.inp"
  EXPECTED "${CMAKE_CURRENT_SOURCE_DIR}/expected/1A2K_flex_smoke_out.txt"
  STATES   f0d0 f1d0
  ROWS     50
  ABS_TOL  1e-3
  REL_TOL  1e-5
)

# Phase 4 F3Dock domain-graph regression: same complex as 1A2K but
# with the receptor split into two halves at atom 1948 and joined by
# a z-axis hinge through the origin, swept across two angles
# (0 deg, 5 deg) via receptorJointHingeSweep. Verifies that:
#   * dockMode f3 with a domainSampling cross-product runs dockingMain
#     once per (flex_state, domain_state) pair (here 1 x 2 = 2 states)
#   * DomainPartition::apply mutates the rotated child domain's atoms
#     before each FFT pass while the root domain remains fixed
#   * pose rows from the non-identity domain state diverge from the
#     identity-state results (the two per-state baselines differ)
add_f2dock_integration_case(
  1A2K_domain
  INPUT    "${CMAKE_CURRENT_SOURCE_DIR}/inputs/1A2K_domain_smoke.inp"
  EXPECTED "${CMAKE_CURRENT_SOURCE_DIR}/expected/1A2K_domain_smoke_out.txt"
  STATES   f0d0 f0d1
  ROWS     50
  ABS_TOL  1e-3
  REL_TOL  1e-5
)

if(TARGET F2DockServer)
  add_test(
    NAME integration_F2DockServer
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_f2dock_server.py
      --server-exe $<TARGET_FILE:F2DockServer>
      --work-dir ${CMAKE_BINARY_DIR}/tests/integration/f2dockserver_smoke
      --platform 0
  )

  set_tests_properties(integration_F2DockServer PROPERTIES
    LABELS "integration"
    TIMEOUT 120
  )
endif()

# -- The collecting path, run (ROADMAP §3.2 F1, "results by value") --
#
# tests/unit/test_dock_results.cpp pins the bytes of a row. This one docks
# 1ACB in process with DOCK_CONTEXT::collectResults set and checks that what
# the engine collected says the same thing as the .out it wrote beside it,
# read back with cvc::mol::read_dock_results -- so the collecting path is run
# by the suite rather than only compiled by it.
#
# 1ACB is the smaller of the two smoke cases (numSolutions 100, 54 rows).
# Each TEST is its own ctest entry and so its own process: dock() allocates
# FFTW plans and the engine keeps file-scope state, and nothing in this tree
# has ever called it twice in one executable.
find_package(GTest CONFIG REQUIRED)
include(GoogleTest)

# The case's parameters come from its own .inp, read by the same
# setParamFromFile the command line uses -- so the test cannot drift from the
# golden case the way a PARAMS_IN filled in by hand would. That reader lives in
# src/f2dock/F2Dock.cpp, which src/f2dock/CMakeLists.txt keeps OUT of
# libf2dock (the file also holds main()), so the test compiles that file too,
# with F2DOCK_OMIT_CLI_MAIN to leave the CLI's main behind. Moving the reader
# into the engine, where it belongs, is its own change.
add_executable(test_dock_results_roundtrip
  test_dock_results_roundtrip.cpp
  "${CMAKE_SOURCE_DIR}/src/f2dock/F2Dock.cpp")
target_include_directories(test_dock_results_roundtrip
  PRIVATE "${CMAKE_SOURCE_DIR}/inc" "${CMAKE_SOURCE_DIR}/inc/f2dock")
target_link_libraries(test_dock_results_roundtrip
  PRIVATE f2dock-engine GTest::gtest)
target_compile_definitions(test_dock_results_roundtrip PRIVATE
  F2DOCK_OMIT_CLI_MAIN
  F2DOCK_TEST_INPUT="${CMAKE_CURRENT_SOURCE_DIR}/inputs/1ACB_smoke.inp"
  F2DOCK_TEST_GOLDEN="${CMAKE_CURRENT_SOURCE_DIR}/expected/1ACB_smoke_out.txt"
  F2DOCK_TEST_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")

# The .inp names its molecules by paths relative to the source root, as the
# golden cases' runner does, so the run has to start there.
gtest_discover_tests(test_dock_results_roundtrip
  WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
  DISCOVERY_TIMEOUT 300
  PROPERTIES LABELS "integration" TIMEOUT 1800)
