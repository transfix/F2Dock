cmake_minimum_required(VERSION 3.16)

# Run F2Dock on a parameter file it must reject, and require a clean refusal:
# exit code 1 from main(), with an explanatory line on stdout. An exit code
# other than 1 is what a crash looks like on both platforms -- a segfault is
# 139 under a POSIX shell and 0xC0000005 (-1073741819) under Windows -- so the
# exact code is the assertion that matters here, not just "non-zero".

foreach(var F2DOCK_EXE INPUT EXPECT_MATCH)
  if(NOT DEFINED ${var})
    message(FATAL_ERROR "Missing required variable: ${var}")
  endif()
endforeach()

if(NOT EXISTS "${F2DOCK_EXE}")
  message(FATAL_ERROR "F2Dock executable not found: ${F2DOCK_EXE}")
endif()
if(NOT EXISTS "${INPUT}")
  message(FATAL_ERROR "Input file not found: ${INPUT}")
endif()

execute_process(
  COMMAND "${F2DOCK_EXE}" "${INPUT}"
  RESULT_VARIABLE rc
  OUTPUT_VARIABLE out
  ERROR_VARIABLE err
)

if(NOT rc EQUAL 1)
  message(FATAL_ERROR
    "F2Dock exited with ${rc}, expected 1 (a reported parameter error).\n"
    "STDOUT:\n${out}\n"
    "STDERR:\n${err}")
endif()

if(NOT "${out}${err}" MATCHES "${EXPECT_MATCH}")
  message(FATAL_ERROR
    "F2Dock did not report \"${EXPECT_MATCH}\".\n"
    "STDOUT:\n${out}\n"
    "STDERR:\n${err}")
endif()

message(STATUS "F2Dock rejected ${INPUT} with exit 1 and reported: ${EXPECT_MATCH}")
