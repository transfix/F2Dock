cmake_minimum_required(VERSION 3.16)

# Command-line behaviour of the F2Dock binary that needs no docking run, so
# these are cheap enough to run on every lane: they carry no "integration"
# label and go with the unit tests.

function(add_f2dock_cli_failure_case case_name)
  cmake_parse_arguments(ARG "" "INPUT;MATCH" "" ${ARGN})

  if(NOT EXISTS "${ARG_INPUT}")
    message(FATAL_ERROR "Missing CLI test input: ${ARG_INPUT}")
  endif()

  add_test(
    NAME cli_${case_name}
    COMMAND ${CMAKE_COMMAND}
      -DF2DOCK_EXE=$<TARGET_FILE:F2Dock>
      -DINPUT=${ARG_INPUT}
      -DEXPECT_MATCH=${ARG_MATCH}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/RunF2DockExpectFailure.cmake
  )

  set_tests_properties(cli_${case_name} PROPERTIES
    LABELS "cli"
    TIMEOUT 120
  )
endfunction()

# A key with no value used to dereference NULL in setParamFromFile.
add_f2dock_cli_failure_case(param_key_without_value
  INPUT "${CMAKE_CURRENT_SOURCE_DIR}/inputs/key_without_value.inp"
  MATCH "has no value"
)

# A key whose value is only the line terminator used to read val[-1].
add_f2dock_cli_failure_case(param_key_with_empty_value
  INPUT "${CMAKE_CURRENT_SOURCE_DIR}/inputs/key_with_empty_value.inp"
  MATCH "has no value"
)

# A value below the minimum the parameter table records: the per-key guard that
# printed this by hand is gone, so this is the table's own complaint reaching
# the command line.
add_f2dock_cli_failure_case(param_value_below_minimum
  INPUT "${CMAKE_CURRENT_SOURCE_DIR}/inputs/param_below_minimum.inp"
  MATCH "numThreads must be a positive integer"
)

# A value that is not a number: atoi folded it to 0 and the guard rejected the
# zero, so the message a user sees is the same one as before.
add_f2dock_cli_failure_case(param_value_not_a_number
  INPUT "${CMAKE_CURRENT_SOURCE_DIR}/inputs/param_not_a_number.inp"
  MATCH "distCutoff must be a positive real value"
)
