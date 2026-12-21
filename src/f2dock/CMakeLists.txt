cmake_minimum_required(VERSION 3.16)


FILE(GLOB SOURCE_FILES *.cpp)
FILE(GLOB INCLUDE_FILES ../../inc/f2dock/*.[Hh])

SOURCE_GROUP("Source Files" FILES ${SOURCE_FILES})
SOURCE_GROUP("Header Files" FILES ${HEADER_FILES})

INCLUDE_DIRECTORIES(
  ../../inc
  ../../inc/f2dock
)


LINK_DIRECTORIES(
  $ENV{TACC_FFTW3_LIB}
)


SET(F2DOCK_LINK_LIBS 
  # say() and sayf() live in src/messages now, because the filters call
  # them too and are linked without the engine. See src/messages.
  f2dock-messages
  fast-clash
  fast-GB 
  fast-hydro
  fast-LJ 
  fast-PQ
  fast-resCont
  PG-range
  math
  utils
  vol
  fft-utils
  misc-ident
  # No ${FFTW_LIB} here: the transform library is whatever
  # F2DOCK_FFT_PROVIDER selected, and fft-utils links it PUBLIC so it
  # propagates. Naming FFTW here would drag the GPL library into every
  # build regardless of the provider chosen.
  Threads::Threads
)
if(UNIX)
  list(APPEND F2DOCK_LINK_LIBS c m)
endif()
if(WIN32)
  list(APPEND F2DOCK_LINK_LIBS PThreads4W::PThreads4W)
endif()

if(HAVE_LIBMOL)
SET(F2DOCK_LINK_LIBS  ${F2DOCK_LINK_LIBS} 
  hbondFilter
  libmol
)
endif(HAVE_LIBMOL)

if(TARGET f3dock-flex)
  list(APPEND F2DOCK_LINK_LIBS f3dock-flex)
endif()

if(TARGET f3dock-domain)
  list(APPEND F2DOCK_LINK_LIBS f3dock-domain)
endif()

if(TARGET f3dock-icp)
  list(APPEND F2DOCK_LINK_LIBS f3dock-icp)
endif()

# Phase 5 task 1: pull in the optional scientific stack INTERFACE
# target so F2Dock's startup diagnostic can compile-time detect
# F2DOCK_HAVE_NFFT (and future F2DOCK_HAVE_* macros). The INTERFACE
# target adds nothing to the link line when the optional deps are
# not present.
if(TARGET f3dock_science_stack)
  list(APPEND F2DOCK_LINK_LIBS f3dock_science_stack)
endif()


# -- libf2dock: the engine without its command line --
#
# F2Dock.cpp is the only translation unit here that defines main(), so
# everything else is the engine proper. F1 needs it as a library: the stepper,
# the in-process docking service (ROADMAP §3.2 F3) and the unit tests all link
# it instead of recompiling its objects, and a second docking job in one
# process is now a supported thing to do rather than an accident.
#
# The target is called f2dock-engine and the artifact libf2dock, because a
# target named f2dock differs from the F2Dock executable only in case.
set(F2DOCK_ENGINE_SOURCES ${SOURCE_FILES})
list(REMOVE_ITEM F2DOCK_ENGINE_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/F2Dock.cpp)
list(LENGTH F2DOCK_ENGINE_SOURCES _f2dock_engine_count)
if(_f2dock_engine_count EQUAL 0)
  message(FATAL_ERROR
    "No engine sources left after removing F2Dock.cpp: the glob or the file "
    "name changed, and libf2dock would be empty.")
endif()

ADD_LIBRARY (f2dock-engine STATIC ${F2DOCK_ENGINE_SOURCES} ${INCLUDE_FILES})

set_target_properties(f2dock-engine PROPERTIES OUTPUT_NAME f2dock)

# PUBLIC, so anything linking the engine gets its headers and its dependencies
# without repeating them. The unit tests rely on this.
target_include_directories(f2dock-engine PUBLIC
  ${CMAKE_SOURCE_DIR}/inc
  ${CMAKE_SOURCE_DIR}/inc/f2dock
)
TARGET_LINK_LIBRARIES(f2dock-engine PUBLIC ${F2DOCK_LINK_LIBS})

ADD_EXECUTABLE (F2Dock F2Dock.cpp ${INCLUDE_FILES})


TARGET_LINK_LIBRARIES(F2Dock f2dock-engine)
