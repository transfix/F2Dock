cmake_minimum_required(VERSION 3.16)
project(F2Dock VERSION 2.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Global Variables
if(MSVC)
  include_directories(${CMAKE_SOURCE_DIR}/inc)
  add_compile_options(/W3 /EHsc)
  add_definitions(-D_CRT_SECURE_NO_WARNINGS -DNOMINMAX -D_USE_MATH_DEFINES)
  # POSIX strcasecmp is _stricmp on MSVC
  add_definitions(-Dstrcasecmp=_stricmp -Dstrncasecmp=_strnicmp)
else()
  set(CMAKE_CXX_FLAGS "$ENV{CPPFLAGS} -I${CMAKE_SOURCE_DIR}/inc -O2")
  set(CMAKE_LD_FLAGS "$ENV{LDFLAGS}")
endif()

# CMake Modules
SET(CMAKE_MODULE_PATH
  ${CMAKE_SOURCE_DIR}/CMake
  ${CMAKE_MODULE_PATH})

find_package(Threads REQUIRED)
if(WIN32)
  # CMake/FindPThreads4W.cmake: the cvcpkg bundle ships no package config.
  find_package(PThreads4W REQUIRED)
  # <pthread.h> is included from the headers of most of F2Dock's static
  # libraries (utils, fast-GB, fast-clash, ...), not only from the executables
  # that link PThreads4W::PThreads4W, so its include directory goes on every
  # target. vcpkg's MSBuild integration used to do this implicitly.
  include_directories(
    $<TARGET_PROPERTY:PThreads4W::PThreads4W,INTERFACE_INCLUDE_DIRECTORIES>)
endif()

# ── FFT provider ─────────────────────────────────────────────────────
# F2Dock is LGPL-2.1-only. FFTW is GPL-2.0-or-later, so linking it makes the
# binary a combined work under the GPL -- that is why the default is NOT FFTW,
# and why this is a licence control rather than a tuning knob.
#
#   pocketfft  BSD-3-Clause. Default. Verified against FFTW to float64
#              round-off (<= 7.3e-12, N=64..256). ~1.4-1.7x slower on
#              throughput at equal core count.
#   fftw       GPL-2.0-or-later. OPT-IN, warns loudly, and the binary reports
#              itself as GPL at startup.
#
# Intel oneMKL and NVIDIA cuFFT are proprietary but redistributable, which
# LGPL permits linking, so they are the planned non-GPL alternatives to FFTW's
# speed. Neither has a backend yet (src/fft-utils/fft_<provider>.cpp), so
# asking for one is a configure error rather than a missing-file build error.
set(F2DOCK_FFT_PROVIDER "pocketfft" CACHE STRING
    "FFT backend: pocketfft (default, BSD-3) | fftw (GPL)")
set_property(CACHE F2DOCK_FFT_PROVIDER PROPERTY STRINGS pocketfft fftw)

string(TOLOWER "${F2DOCK_FFT_PROVIDER}" _f2dock_fft_provider)
set(_f2dock_fft_known pocketfft fftw)
set(_f2dock_fft_planned mkl cufft)
if(_f2dock_fft_provider IN_LIST _f2dock_fft_planned)
  message(FATAL_ERROR
    "F2DOCK_FFT_PROVIDER='${F2DOCK_FFT_PROVIDER}' is planned but not "
    "implemented: there is no src/fft-utils/fft_${_f2dock_fft_provider}.cpp "
    "yet. Use one of: ${_f2dock_fft_known}")
elseif(NOT _f2dock_fft_provider IN_LIST _f2dock_fft_known)
  message(FATAL_ERROR
    "F2DOCK_FFT_PROVIDER='${F2DOCK_FFT_PROVIDER}' is not one of: "
    "${_f2dock_fft_known}")
endif()

if(_f2dock_fft_provider STREQUAL "fftw")
  # SetupFFTW is only invoked on this path: an LGPL build should not even
  # search for a GPL library, let alone link it.
  include(SetupFFTW)
  SetupFFTW()
  message(WARNING
    "\n"
    "  ============================================================\n"
    "   F2DOCK_FFT_PROVIDER=fftw selects FFTW3, which is\n"
    "   GPL-2.0-or-later. The F2Dock binary produced by this build\n"
    "   is a COMBINED WORK COVERED BY THE GNU GPL, not by F2Dock's\n"
    "   own LGPL-2.1. Do not redistribute it under F2Dock's licence.\n"
    "\n"
    "   Reconfigure with -DF2DOCK_FFT_PROVIDER=pocketfft (BSD-3)\n"
    "   to keep the build LGPL.\n"
    "  ============================================================\n")
endif()


# ── Optional GPL components ──────────────────────────────────────────
# F2Dock itself is LGPL-2.1-only (see LICENSE). Two vendored modules are
# not:
#
#   inc/fft-utils/sparsefft3*.h, src/fft-utils/sparsefft3*.cpp
#       GPL-2.0-or-later (MIT 2000, modified at CVC Lab) -- the sparse
#       3-D FFT used by the `useSparseFFT` parameter.
#   inc/libicp/*.h, src/f3dock-icp/{icp,icpPointToPoint,icpPointToPlane,
#   matrix}.cpp
#       GPL-2.0-or-later (Andreas Geiger, KIT) -- the ICP solver behind
#       the `icpRefine` parameter. src/f3dock-icp/kdtree.cpp is AFL-1.1
#       and references a LICENSE file that is not in the tree.
#
# Linking either into F2Dock makes the resulting binary a combined work
# covered by the GPL, which is not what this project distributes. They are
# therefore OFF by default. With the option OFF the sources are not
# compiled and not linked, `useSparseFFT` is forced off in favour of the
# provider's dense transform, and `icpRefine` is rejected with an error.
#
# sparsefft3 calls FFTW's plan_many_dft / execute_dft directly, so it is
# built only when F2DOCK_FFT_PROVIDER=fftw as well. With any other provider
# the option builds libicp alone. libicp does no transforms.
#
# Turning this ON produces a GPL-2.0-or-later binary. Do not ship the
# result under F2Dock's own licence. See THIRD-PARTY.md.
option(F2DOCK_ENABLE_GPL_COMPONENTS
  "Build the GPL-licensed sparse FFT and libicp modules. The resulting binary is covered by the GPL, not the LGPL."
  OFF)

set(_f2dock_with_libicp OFF)
set(_f2dock_with_sparsefft OFF)
if(F2DOCK_ENABLE_GPL_COMPONENTS)
  set(_f2dock_with_libicp ON)
  if(_f2dock_fft_provider STREQUAL "fftw")
    set(_f2dock_with_sparsefft ON)
  endif()
endif()

if(F2DOCK_ENABLE_GPL_COMPONENTS)
  message(WARNING
    "F2DOCK_ENABLE_GPL_COMPONENTS=ON: sparsefft3 and libicp are GPL-2.0-or-later. "
    "The F2Dock binary produced by this build is a combined work covered by the "
    "GNU GPL v2 or later, not by F2Dock's own LGPL-2.1. See THIRD-PARTY.md.")
  if(NOT _f2dock_with_sparsefft)
    message(STATUS
      "F2Dock: building libicp only. sparsefft3 is written against FFTW and "
      "needs -DF2DOCK_FFT_PROVIDER=fftw as well; useSparseFFT is unavailable.")
  endif()
else()
  message(STATUS
    "F2Dock: GPL components disabled (default). Sparse FFT and ICP refinement "
    "are unavailable; the dense transform of the selected FFT provider is used. "
    "Re-run with -DF2DOCK_ENABLE_GPL_COMPONENTS=ON to build them.")
endif()

option(F2DOCK_ENABLE_F3DOCK_EXPERIMENTAL "Build experimental features ported from F3Dock" ON)
option(F2DOCK_ENABLE_F3DOCK_SCIENCE_STACK "Discover optional scientific dependencies for F3Dock ports" ON)
# NFFT3 is GPL-2.0-or-later: opt-in only, like the FFTW provider, and counted
# in the startup licence banner. See THIRD-PARTY.md.
option(F2DOCK_ENABLE_NFFT "Link NFFT3 (GPL-2.0-or-later) for the fast Gaussian sum" OFF)

if(F2DOCK_ENABLE_F3DOCK_EXPERIMENTAL)
  add_library(f3dock_science_stack INTERFACE)
  if(F2DOCK_ENABLE_F3DOCK_SCIENCE_STACK)
    find_package(Eigen3 QUIET)
    if(Eigen3_FOUND)
      target_link_libraries(f3dock_science_stack INTERFACE Eigen3::Eigen)
      target_compile_definitions(f3dock_science_stack INTERFACE F2DOCK_HAVE_EIGEN3=1)
    endif()

    find_package(LAPACK QUIET)
    if(LAPACK_FOUND)
      if(TARGET LAPACK::LAPACK)
        target_link_libraries(f3dock_science_stack INTERFACE LAPACK::LAPACK)
      elseif(LAPACK_LIBRARIES)
        target_link_libraries(f3dock_science_stack INTERFACE ${LAPACK_LIBRARIES})
      endif()
      target_compile_definitions(f3dock_science_stack INTERFACE F2DOCK_HAVE_LAPACK=1)
    endif()

    # NFFT3 is GPL-2.0-or-later (its own COPYING), so linking it makes the
    # binary a combined work under the GPL rather than F2Dock's LGPL-2.1 --
    # exactly like FFTW, and it is selected the same way: never by discovery.
    # This used to link NFFT3 into every build whose machine happened to have
    # it on pkg-config's path, silently and without the licence banner
    # counting it. Nothing in the tree calls NFFT3 yet either
    # (f3dock::nfft::FastGaussianSum::evaluate falls back to the direct
    # evaluator and is_accelerated() returns false), so the default build loses
    # nothing by not linking it.
    if(F2DOCK_ENABLE_NFFT)
      find_package(PkgConfig QUIET)
      if(NOT PKG_CONFIG_FOUND)
        message(FATAL_ERROR
          "F2DOCK_ENABLE_NFFT=ON needs pkg-config to locate NFFT3, and "
          "pkg-config was not found.")
      endif()
      pkg_check_modules(NFFT QUIET IMPORTED_TARGET nfft3)
      if(NOT NFFT_FOUND)
        message(FATAL_ERROR
          "F2DOCK_ENABLE_NFFT=ON but NFFT3 was not found via pkg-config. "
          "Install libnfft3 (and put its .pc file on PKG_CONFIG_PATH), or "
          "leave F2DOCK_ENABLE_NFFT OFF.")
      endif()
      target_link_libraries(f3dock_science_stack INTERFACE PkgConfig::NFFT)
      target_compile_definitions(f3dock_science_stack INTERFACE
        F2DOCK_HAVE_NFFT=1 F2DOCK_WITH_NFFT=1)
      message(WARNING
        "F2Dock: NFFT3 ${NFFT_VERSION} linked by request "
        "(F2DOCK_ENABLE_NFFT=ON). NFFT3 is GPL-2.0-or-later, so this binary "
        "is a combined work under the GNU GPL v2 or later, not F2Dock's "
        "LGPL-2.1. It reports itself as GPL at startup. See THIRD-PARTY.md.")
    else()
      message(STATUS
        "F2Dock: NFFT3 not linked (default). Re-run with "
        "-DF2DOCK_ENABLE_NFFT=ON to link it; it is GPL-2.0-or-later.")
    endif()
  endif()
endif()

# ── libcvc dependency ────────────────────────────────────────────────
# libcvc comes from cvcpkg. Nothing else: no FetchContent source build, no
# release-tarball download, no system package manager.
#
# Provision the prefix from F2Dock's own recipe, which declares the closure:
#
#     cvcpkg install-deps cvcpkg/recipes/f2dock --prefix deps \
#         --config release --link shared
#     cmake -B build -DCMAKE_PREFIX_PATH="$PWD/deps"
#
# That installs libcvc plus everything cvcConfig.cmake find_dependency()s
# (Boost, assimp) and everything F2Dock builds against directly (PocketFFT,
# GoogleTest, pthreads4w on Windows), all hermetic cvcpkg bundles. FFTW is not
# in the closure: the FFTW provider is opt-in, so a build that selects it adds
# it with `cvcpkg install fftw3 --prefix deps`.
#
# Why the source build is gone rather than kept as a fallback: compiling
# libcvc here is what pulled CGAL and the host toolchain into F2Dock's build,
# and it broke on both non-Linux platforms at once. CGAL 6.2 (which Homebrew
# and vcpkg both ship now) collides with a `#define error(x)` in libcvc's
# reg3data.h, and windows-latest's VS18 v180 crashes CL.exe outright compiling
# cvc.vcxproj. A published bundle compiles none of that. A fallback that only
# runs when the fast path fails is a fallback that only runs on the broken
# platforms, so there is no version of it worth keeping.

# Which libcvc this source compiles against: 4.0.18 or newer, up to but not
# including 5. cvc::cvc for volume I/O (src/vol/RAWIV.cpp) and cvc::xmlrpc for
# F2DockServer have been there since 3.3, but F1's results by value are
# cvc::mol::dock_results (cvc/mol/dock.h, T4), and that header first
# appears in 4.0.18 -- against anything older src/f2dock/Results.cpp does not
# compile. The bound is stated here, and as a version range on libcvc in
# cvcpkg/recipes/f2dock/recipe.yaml.
#
# The range is checked by hand below, for the error message rather than because
# a version range cannot express it. libcvc installs the stock
# write_basic_package_version_file(COMPATIBILITY SameMajorVersion) version
# file, whose range branch requires the LOWER endpoint's major to equal the
# installed major (the upper one only has to be at most installed major + 1).
# With the floor at 3.3.0 that is what refused a 4.0.x prefix outright:
#
#     find_package(cvc 3.3.0...<5 CONFIG)
#     Could not find a configuration file for package "cvc" that is
#     compatible with requested version range "3.3.0...<5".
#     ... deps/lib/cmake/cvc/cvcConfig.cmake, version: 4.0.16
#
# At 4.0.18 a range would now be accepted by a 4.0.x prefix. It is still not
# used, because find_package()'s refusal says only that nothing compatible was
# found: a 3.x prefix and a 5.x prefix produce the same message, and neither
# names the version that is installed or what to do about it. Finding whatever
# libcvc is there and judging its version here gives an error that does.
set(LIBCVC_VERSION "4.0.18" CACHE STRING
    "Oldest libcvc version F2Dock accepts (cvc/mol/dock.h landed in 4.0.18)")
set(LIBCVC_VERSION_BELOW "5.0.0" CACHE STRING
    "First libcvc version F2Dock does not accept (exclusive upper bound)")

find_package(cvc CONFIG QUIET)

if(NOT cvc_FOUND)
  message(FATAL_ERROR
    "libcvc was not found. F2Dock accepts ${LIBCVC_VERSION} or newer, below "
    "${LIBCVC_VERSION_BELOW}.\n"
    "F2Dock consumes libcvc from cvcpkg. Provision it with:\n"
    "    cvcpkg install-deps cvcpkg/recipes/f2dock --prefix deps "
    "--config release --link shared\n"
    "then configure with -DCMAKE_PREFIX_PATH=<abs path to deps>.")
endif()

if("${cvc_VERSION}" VERSION_LESS "${LIBCVC_VERSION}"
   OR "${cvc_VERSION}" VERSION_GREATER_EQUAL "${LIBCVC_VERSION_BELOW}")
  message(FATAL_ERROR
    "libcvc ${cvc_VERSION} was found in ${cvc_DIR}, but F2Dock accepts "
    "${LIBCVC_VERSION} or newer, below ${LIBCVC_VERSION_BELOW}.\n"
    "Install a libcvc in that range, or -- once F2Dock is known to build "
    "against a newer line -- raise LIBCVC_VERSION_BELOW.")
endif()

# F2DockServer is built on libcvc's XML-RPC module. A libcvc bundle published
# without -DCVC_USING_XMLRPC=ON exports no cvc::xmlrpc and ships no
# lib/libxmlrpc archive, only include/xmlrpc/ headers -- fail loudly, naming
# the version found and where to get one that works, rather than letting the
# link fail later.
if(NOT TARGET cvc::xmlrpc)
  message(FATAL_ERROR
    "libcvc ${cvc_VERSION} was found but exports no cvc::xmlrpc target.\n"
    "F2DockServer requires it, and is built unconditionally. libcvc builds "
    "its XML-RPC module only with -DCVC_USING_XMLRPC=ON, so this bundle was "
    "published without it.\n"
    "Install a libcvc bundle built with -DCVC_USING_XMLRPC=ON: the cvcpkg "
    "bundles named in cvcpkg/recipes/f2dock/recipe.yaml are.")
endif()

message(STATUS "Using libcvc ${cvc_VERSION} from ${cvc_DIR}")
#output 
set(LIBRARY_OUTPUT_PATH "${CMAKE_BINARY_DIR}/lib")
set(EXECUTABLE_OUTPUT_PATH "${CMAKE_BINARY_DIR}/bin")
mark_as_advanced(LIBRARY_OUTPUT_PATH EXECUTABLE_OUTPUT_PATH)

IF(APPLE)
ADD_DEFINITIONS(-DMACOS_X)
ENDIF(APPLE)

# ── Version header ──
configure_file(
  "${CMAKE_SOURCE_DIR}/inc/f2dock/Version.h.in"
  "${CMAKE_BINARY_DIR}/inc/f2dock/Version.h"
  @ONLY)
include_directories("${CMAKE_BINARY_DIR}/inc")

# Applied here, after find_package(cvc), so the definitions reach F2Dock's
# own targets (src/ and tests/unit/, which compiles IcpRefine.cpp directly)
# and nothing else.
if(_f2dock_with_sparsefft)
  add_compile_definitions(F2DOCK_WITH_SPARSEFFT=1)
endif()
if(_f2dock_with_libicp)
  add_compile_definitions(F2DOCK_WITH_LIBICP=1)
endif()

add_subdirectory (src)

# ── Testing ──
option(F2DOCK_BUILD_TESTS "Build unit tests" ON)
if(F2DOCK_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests/unit)
  # Command-line behaviour that needs no docking run (parameter-file errors):
  # cheap, so it runs on every lane beside the unit tests.
  add_subdirectory(tests/cli)
endif()

option(F2DOCK_BUILD_INTEGRATION_TESTS "Build long-running integration tests" OFF)
if(F2DOCK_BUILD_TESTS AND F2DOCK_BUILD_INTEGRATION_TESTS)
  add_subdirectory(tests/integration)
endif()

# ── Install targets ──
set(_F2DOCK_INSTALL_TARGETS F2Dock GB-Rerank FilterOutput)
if(TARGET F2DockServer)
  list(APPEND _F2DOCK_INSTALL_TARGETS F2DockServer)
endif()
install(TARGETS ${_F2DOCK_INSTALL_TARGETS}
        RUNTIME DESTINATION bin)

# Install data files needed at runtime
# deg15.mtx is the rotation set every example parameter file names
# (`rotFile deg15.mtx`), and it was the one rotation file not installed.
install(FILES
  deg04.matrix deg06.matrix deg08.matrix deg10.matrix
  deg12.matrix deg15.mtx deg20.matrix
  DESTINATION share/F2Dock/data)

# Install documentation and examples
install(FILES README.md LICENSE DESTINATION .)
install(FILES
  tests/1A2K.inp tests/1ACB.inp tests/1AHW.inp tests/1JZD.inp
  DESTINATION share/F2Dock/examples)
install(DIRECTORY tests/
  DESTINATION share/F2Dock/examples
  FILES_MATCHING
    PATTERN "*.f2d"
    PATTERN "*.pqr"
    PATTERN "*.quad"
    PATTERN "*.txt"
    PATTERN "unit" EXCLUDE)

# ── CPack configuration ──
set(CPACK_PACKAGE_NAME "F2Dock")
set(CPACK_PACKAGE_VENDOR "CVC, The University of Texas at Austin")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "Fast Fourier protein-protein docking")
set(CPACK_PACKAGE_VERSION_MAJOR ${PROJECT_VERSION_MAJOR})
set(CPACK_PACKAGE_VERSION_MINOR ${PROJECT_VERSION_MINOR})
set(CPACK_PACKAGE_VERSION_PATCH ${PROJECT_VERSION_PATCH})
set(CPACK_RESOURCE_FILE_LICENSE "${CMAKE_SOURCE_DIR}/LICENSE")

# DEB-specific
set(CPACK_DEBIAN_PACKAGE_MAINTAINER "CVC Lab <bajaj@cs.utexas.edu>")
set(CPACK_DEBIAN_PACKAGE_SECTION "science")
if(_f2dock_fft_provider STREQUAL "fftw")
  set(CPACK_DEBIAN_PACKAGE_DEPENDS "libfftw3-3")
endif()

include(CPack)
