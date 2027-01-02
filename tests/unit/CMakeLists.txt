cmake_minimum_required(VERSION 3.16)

# GoogleTest comes from cvcpkg like every other dependency -- it is declared
# in cvcpkg/recipes/f2dock/recipe.yaml, so `cvcpkg install-deps` puts it in
# the same prefix as libcvc and FFTW. This used to FetchContent v1.14.0 from
# github at configure time, which was the last network fetch in an otherwise
# hermetic build.
find_package(GTest CONFIG REQUIRED)

include(GoogleTest)

# Common include path for all test targets
set(F2DOCK_INC "${CMAKE_SOURCE_DIR}/inc")
set(F2DOCK_TESTS_DATA "${CMAKE_SOURCE_DIR}/tests")

# ── Helper: add a test executable that links against specific F2Dock libs ──
function(f2dock_add_test TEST_NAME)
  cmake_parse_arguments(ARG "" "" "SOURCES;LIBS" ${ARGN})
  add_executable(${TEST_NAME} ${ARG_SOURCES})
  target_include_directories(${TEST_NAME} PRIVATE ${F2DOCK_INC})
  target_link_libraries(${TEST_NAME} PRIVATE ${ARG_LIBS} GTest::gtest_main)
  target_compile_definitions(${TEST_NAME} PRIVATE
    F2DOCK_TEST_DATA_DIR="${F2DOCK_TESTS_DATA}"
  )
  gtest_discover_tests(${TEST_NAME})
endfunction()

# ── Math library tests (Matrix, Vector, Tuple) ──
f2dock_add_test(test_math
  SOURCES test_math.cpp
  LIBS math
)

# ── PG-range data structure tests ──
f2dock_add_test(test_pg_range
  SOURCES test_pg_range.cpp
  LIBS PG-range
)

# ── PairingHeap tests ──
f2dock_add_test(test_pairing_heap
  SOURCES test_pairing_heap.cpp
  LIBS fast-PQ
)

# ── clashFilter tests ──
set(CLASH_FILTER_LIBS fast-clash math Threads::Threads)
if(WIN32)
  list(APPEND CLASH_FILTER_LIBS PThreads4W::PThreads4W)
endif()
f2dock_add_test(test_clash_filter
  SOURCES test_clash_filter.cpp
  LIBS ${CLASH_FILTER_LIBS}
)

# ── Complex-type identification (the antibody / enzyme auto-detect) ──
# misc-ident builds the clash and residue-contact filters for the antibody and
# enzyme paths, and reports through utils, so the whole set comes along --
# including the thread libraries test_clash_filter needs.
set(COMPLEX_TYPE_LIBS misc-ident fast-clash fast-resCont utils math
                      Threads::Threads)
if(WIN32)
  list(APPEND COMPLEX_TYPE_LIBS PThreads4W::PThreads4W)
endif()
f2dock_add_test(test_complex_type
  SOURCES test_complex_type.cpp
  LIBS ${COMPLEX_TYPE_LIBS}
)

# ── File format tests (F2D, PQR, QUAD, parameter parsing) ──
f2dock_add_test(test_file_formats
  SOURCES test_file_formats.cpp
  LIBS utils
)

# ── ValuePosition3D tests ──
# ValuePosition3D.cpp is part of libf2dock, but this test compiles it directly
# on purpose: it needs one translation unit and links only math, whereas
# libf2dock would pull in fast-GB, fast-hydro, libmol and the FFT provider --
# and with them the bundled GpolTest and LJTest main()s, which resolve main
# ahead of GTest::gtest_main. Linking the library here would cost more and
# break the entry point for nothing.
add_executable(test_value_position
  test_value_position.cpp
  ${CMAKE_SOURCE_DIR}/src/f2dock/ValuePosition3D.cpp
)
target_include_directories(test_value_position PRIVATE
  ${F2DOCK_INC}
  ${F2DOCK_INC}/f2dock   # ValuePosition3D.cpp includes "ValuePosition3D.h"
)
target_link_libraries(test_value_position PRIVATE math GTest::gtest_main)
target_compile_definitions(test_value_position PRIVATE
  F2DOCK_TEST_DATA_DIR="${F2DOCK_TESTS_DATA}"
)
gtest_discover_tests(test_value_position)

if(TARGET f3dock-loop-closure)
  f2dock_add_test(test_f3dock_loop_closure
    SOURCES test_f3dock_loop_closure.cpp
    LIBS f3dock-loop-closure
  )
endif()

if(TARGET f3dock-icp)
  f2dock_add_test(test_f3dock_icp
    SOURCES test_f3dock_icp.cpp
    LIBS f3dock-icp
  )
  f2dock_add_test(test_f2dock_icp_refine
    SOURCES
      test_f2dock_icp_refine.cpp
      ${CMAKE_SOURCE_DIR}/src/f2dock/IcpRefine.cpp
    LIBS f3dock-icp
  )
endif()

if(TARGET f3dock-flex)
  f2dock_add_test(test_f3dock_flex
    SOURCES test_f3dock_flex.cpp
    LIBS f3dock-flex
  )
  f2dock_add_test(test_f3dock_flex_sampler
    SOURCES test_f3dock_flex_sampler.cpp
    LIBS f3dock-flex
  )
  f2dock_add_test(test_f3dock_flex_apply
    SOURCES test_f3dock_flex_apply.cpp
    LIBS f3dock-flex
  )
endif()

if(TARGET f3dock-domain)
  f2dock_add_test(test_f3dock_domain
    SOURCES test_f3dock_domain.cpp
    LIBS f3dock-domain
  )
  f2dock_add_test(test_f3dock_domain_spec
    SOURCES test_f3dock_domain_spec.cpp
    LIBS f3dock-domain
  )
  f2dock_add_test(test_f3dock_domain_partition
    SOURCES test_f3dock_domain_partition.cpp
    LIBS f3dock-domain
  )
  f2dock_add_test(test_f3dock_domain_sampler
    SOURCES test_f3dock_domain_sampler.cpp
    LIBS f3dock-domain
  )
endif()

if(TARGET f3dock-nfft)
  f2dock_add_test(test_f3dock_nfft_fast_gaussian_sum
    SOURCES test_f3dock_nfft_fast_gaussian_sum.cpp
    LIBS f3dock-nfft
  )
endif()

# ── Header-only DockMode parser tests (no library dep) ──
add_executable(test_dock_mode test_dock_mode.cpp)
target_include_directories(test_dock_mode PRIVATE ${F2DOCK_INC})
target_link_libraries(test_dock_mode PRIVATE GTest::gtest_main)
gtest_discover_tests(test_dock_mode)
# -- Per-job engine state (F1) --
# Two docking jobs in one process must not share the rotation cursor, the
# pose-queue bookkeeping or the adaptive cutoff accumulators; every one of
# them used to be a file-scope global or a function-local static. The test
# links libf2dock, which is the whole point of having it: running the engine
# twice in one process is what the library makes possible.
f2dock_add_test(test_dock_context
  SOURCES test_dock_context.cpp
  LIBS f2dock-engine
)

# -- PG-range's allocation paths (F1) --
# alloc_dict() called exit(0) on a failed calloc; it throws now. The success
# path is what a test can reach, so that is what this covers.
f2dock_add_test(test_pg_range_alloc
  SOURCES test_pg_range_alloc.cpp
  LIBS f2dock-engine
)
target_include_directories(test_pg_range_alloc
  PRIVATE ${CMAKE_SOURCE_DIR}/inc/PG-range)

# -- Bad input does not end the process (F1) --
# The 53 exit() calls across the engine and its filters are throws now, so a
# host survives a bad job. The test needs fast-hydro's header as well as the
# library, since it constructs a filter directly.
f2dock_add_test(test_no_exit
  SOURCES test_no_exit.cpp
  LIBS f2dock-engine
)
target_include_directories(test_no_exit
  PRIVATE ${CMAKE_SOURCE_DIR}/inc/fast-hydro)

# -- A host can take the engine's messages (F1) --
# The engine's console writes go to the sink its DOCK_CONTEXT carries, so a
# host can capture them instead of the console.
f2dock_add_test(test_message_sink
  SOURCES test_message_sink.cpp
  LIBS f2dock-engine
)

# -- The lookup that replaced those handlers (F1) --
f2dock_add_test(test_param_lookup
  SOURCES test_param_lookup.cpp
  LIBS f2dock-engine
)

# -- The pose table as a function over cvc::mol::dock_pose (F1) --
f2dock_add_test(test_dock_results
  SOURCES test_dock_results.cpp
  LIBS f2dock-engine
)

# -- The parameter table agrees with the handlers it replaces (F1) --
f2dock_add_test(test_param_table
  SOURCES test_param_table.cpp
  LIBS f2dock-engine
)

# -- A host gets the command line's own parameter defaults (F1) --
# PARAMS_IN has no default member initialisers, so the ~300 lines that filled
# it in main() were the only way to get a usable one. They are two functions
# now, and these pin their values and which fields each preset owns.
f2dock_add_test(test_params_defaults
  SOURCES test_params_defaults.cpp
  LIBS f2dock-engine
)

# -- A host can take each filter's messages (F1) --
# Each filter carries a message_sink handed to it by the job that built it,
# so a host collects a filter's errors instead of reading the console.
f2dock_add_test(test_filter_sink
  SOURCES test_filter_sink.cpp
  LIBS f2dock-engine fast-clash fast-resCont
)
target_include_directories(test_filter_sink
  PRIVATE ${CMAKE_SOURCE_DIR}/inc/fast-clash ${CMAKE_SOURCE_DIR}/inc/fast-resCont)
