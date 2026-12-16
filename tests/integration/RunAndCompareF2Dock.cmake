cmake_minimum_required(VERSION 3.16)

foreach(var F2DOCK_EXE SOURCE_DIR BINARY_DIR CASE_NAME INPUT_TEMPLATE EXPECTED_OUTPUT COMPARE_ROWS ABS_TOL REL_TOL ALLOW_GENERATE_BASELINE PYTHON_EXECUTABLE)
  if(NOT DEFINED ${var})
    message(FATAL_ERROR "Missing required variable: ${var}")
  endif()
endforeach()

if(NOT EXISTS "${F2DOCK_EXE}")
  message(FATAL_ERROR "F2Dock executable not found: ${F2DOCK_EXE}")
endif()
if(NOT EXISTS "${INPUT_TEMPLATE}")
  message(FATAL_ERROR "Input template not found: ${INPUT_TEMPLATE}")
endif()
if(NOT EXISTS "${PYTHON_EXECUTABLE}")
  message(FATAL_ERROR "Python executable not found: ${PYTHON_EXECUTABLE}")
endif()

set(work_dir "${BINARY_DIR}/tests/integration")
file(MAKE_DIRECTORY "${work_dir}")

set(actual_output "${work_dir}/${CASE_NAME}_out.actual.txt")
set(temp_input "${work_dir}/${CASE_NAME}.integration.inp")
set(generated_baseline "${work_dir}/${CASE_NAME}_out.generated_baseline.txt")
set(compare_script "${SOURCE_DIR}/tests/integration/compare_f2dock_outputs.py")

if(NOT EXISTS "${compare_script}")
  message(FATAL_ERROR "Comparison script not found: ${compare_script}")
endif()

# STATE_TAGS names the per-state output files a multi-state (F3Dock flex or
# domain sampling) case produces: one tag per state, in the order
# runFlexStates visits them, spelled as dockingMain spells them -- `f<flex
# index>d<domain index>`. Each tag's table is compared against its own
# baseline, so a state whose results stop differing from its neighbours'
# cannot hide behind another state's table. Without STATE_TAGS the case is
# single-state and writes `outFile` itself, which is every rigid F2Dock run.
if(NOT DEFINED STATE_TAGS)
  set(STATE_TAGS "")
endif()
if(NOT DEFINED THREADS)
  set(THREADS "")
endif()

# `<stem>.<tag><ext>`, the same insertion dockingMain's stateOutputFilename()
# makes.
function(state_tagged_path path tag out_var)
  get_filename_component(_dir "${path}" DIRECTORY)
  get_filename_component(_stem "${path}" NAME_WLE)
  get_filename_component(_ext "${path}" LAST_EXT)
  if(_dir STREQUAL "")
    set(${out_var} "${_stem}.${tag}${_ext}" PARENT_SCOPE)
  else()
    set(${out_var} "${_dir}/${_stem}.${tag}${_ext}" PARENT_SCOPE)
  endif()
endfunction()

# Remove last run's output, so a run that writes nothing fails instead of
# passing on a stale file.
file(REMOVE "${actual_output}")
foreach(tag IN LISTS STATE_TAGS)
  state_tagged_path("${actual_output}" "${tag}" _stale)
  file(REMOVE "${_stale}")
endforeach()

file(READ "${INPUT_TEMPLATE}" input_text)
string(REGEX REPLACE "outFile[ \t]+[^\r\n]+" "outFile ${actual_output}" input_text "${input_text}")

# THREADS, when set, overrides the template's `numThreads`, so one input file
# serves both the single-threaded case and its multithreaded twin instead of
# two copies that can drift apart. numThreads is clamped only to the rotation
# count (F2Dock.cpp), never to the machine's core count, so the work
# partition -- and with it the summation order -- is fixed by this number
# alone and does not vary with the runner.
if(NOT THREADS STREQUAL "")
  if(NOT input_text MATCHES "numThreads[ \t]+[0-9]+")
    message(FATAL_ERROR
      "THREADS=${THREADS} was given but ${INPUT_TEMPLATE} has no numThreads "
      "line to override.")
  endif()
  string(REGEX REPLACE "numThreads[ \t]+[0-9]+" "numThreads ${THREADS}"
         input_text "${input_text}")
endif()

file(WRITE "${temp_input}" "${input_text}")

execute_process(
  COMMAND "${F2DOCK_EXE}" "${temp_input}"
  WORKING_DIRECTORY "${SOURCE_DIR}"
  RESULT_VARIABLE run_rc
)

if(NOT run_rc EQUAL 0)
  message(FATAL_ERROR "F2Dock execution failed with code ${run_rc}")
endif()

# Build the (expected, actual) pairs to compare: one for a single-state case,
# one per state otherwise.
set(compare_pairs "")
if(STATE_TAGS STREQUAL "")
  if(NOT EXISTS "${actual_output}")
    message(FATAL_ERROR "F2Dock did not produce output file: ${actual_output}")
  endif()

  set(reference_output "${EXPECTED_OUTPUT}")
  set(generate_requested FALSE)
  if(ALLOW_GENERATE_BASELINE)
    if(ALLOW_GENERATE_BASELINE STREQUAL "ON" OR ALLOW_GENERATE_BASELINE STREQUAL "TRUE" OR ALLOW_GENERATE_BASELINE STREQUAL "1")
      set(generate_requested TRUE)
    endif()
  endif()

  set(use_generated_baseline FALSE)
  if(generate_requested)
    set(source_expected_size 0)
    if(EXISTS "${EXPECTED_OUTPUT}")
      file(SIZE "${EXPECTED_OUTPUT}" source_expected_size)
    endif()
    if(source_expected_size GREATER 0)
      set(reference_output "${EXPECTED_OUTPUT}")
    else()
      file(COPY_FILE "${actual_output}" "${generated_baseline}" ONLY_IF_DIFFERENT)
      set(reference_output "${generated_baseline}")
      set(use_generated_baseline TRUE)
    endif()
  else()
    if(NOT EXISTS "${EXPECTED_OUTPUT}")
      message(FATAL_ERROR "Expected output not found: ${EXPECTED_OUTPUT}")
    endif()
  endif()

  list(APPEND compare_pairs "${reference_output}|${actual_output}|${CASE_NAME}")
else()
  set(use_generated_baseline FALSE)

  # A multi-state run writes one file per state and nothing at the plain
  # `outFile` name, so finding that name means the per-state naming was lost.
  if(EXISTS "${actual_output}")
    message(FATAL_ERROR
      "A multi-state run wrote the un-tagged output file ${actual_output}; "
      "each state must write its own `.f<N>d<M>` file instead.")
  endif()

  foreach(tag IN LISTS STATE_TAGS)
    state_tagged_path("${actual_output}" "${tag}" state_actual)
    state_tagged_path("${EXPECTED_OUTPUT}" "${tag}" state_expected)

    if(NOT EXISTS "${state_actual}")
      message(FATAL_ERROR
        "F2Dock did not produce the output file for state ${tag}: ${state_actual}")
    endif()
    if(NOT EXISTS "${state_expected}")
      message(FATAL_ERROR
        "Expected output for state ${tag} not found: ${state_expected}")
    endif()

    list(APPEND compare_pairs "${state_expected}|${state_actual}|${CASE_NAME} state ${tag}")
  endforeach()
endif()

foreach(pair IN LISTS compare_pairs)
  string(REPLACE "|" ";" pair_parts "${pair}")
  list(GET pair_parts 0 pair_expected)
  list(GET pair_parts 1 pair_actual)
  list(GET pair_parts 2 pair_label)

  execute_process(
    COMMAND "${PYTHON_EXECUTABLE}" "${compare_script}"
      --expected "${pair_expected}"
      --actual "${pair_actual}"
      --rows "${COMPARE_ROWS}"
      --abs-tol "${ABS_TOL}"
      --rel-tol "${REL_TOL}"
    RESULT_VARIABLE compare_rc
    OUTPUT_VARIABLE compare_out
    ERROR_VARIABLE compare_err
  )

  if(NOT compare_rc EQUAL 0)
    message(FATAL_ERROR
      "Integration regression comparison failed for ${pair_label}.\n"
      "EXPECTED: ${pair_expected}\n"
      "ACTUAL:   ${pair_actual}\n"
      "STDOUT:\n${compare_out}\n"
      "STDERR:\n${compare_err}")
  endif()

  message(STATUS
    "Integration regression check passed for ${pair_label}: ${compare_out}")
endforeach()

if(use_generated_baseline)
  message(WARNING
    "Expected baseline for ${CASE_NAME} is missing/empty; generated temporary baseline at ${generated_baseline}")
endif()
