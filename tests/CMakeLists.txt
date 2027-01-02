cmake_minimum_required(VERSION 3.10)

# Mathilda builds with real GCC only, never Apple clang (mirrors the makefile's CC
# rule). CMake otherwise defaults to the system compiler — clang on macOS — so pick a
# genuine gcc BEFORE project() unless the caller set CMAKE_C_COMPILER explicitly.
if(NOT DEFINED CMAKE_C_COMPILER)
  find_program(MATHILDA_GCC NAMES gcc-16 gcc-15 gcc-14 gcc-13 gcc)
  if(MATHILDA_GCC)
    set(CMAKE_C_COMPILER "${MATHILDA_GCC}" CACHE FILEPATH "C compiler (real GCC required)")
  endif()
endif()

# Tests are C only; naming the language stops CMake probing for a C++ (clang++)
# compiler it would never use.
project(Mathilda_tests C)

# Enforce the rule: the resolved compiler must be GNU GCC, not clang / AppleClang. A
# stale build dir configured earlier with clang keeps its cached compiler, so this
# fires there too — remove the build dir (rm -rf build) and reconfigure.
if(NOT CMAKE_C_COMPILER_ID STREQUAL "GNU")
  message(FATAL_ERROR
    "Mathilda tests must be built with real GCC, not '${CMAKE_C_COMPILER_ID}' "
    "(${CMAKE_C_COMPILER}). Install Homebrew GCC (brew install gcc), then configure a "
    "CLEAN build dir (rm -rf build) or pass -DCMAKE_C_COMPILER=gcc-16.")
endif()

# Without this, CMake generates no CTestTestfile.cmake and `ctest` silently
# runs zero tests — every add_test() below was inert.  Note that enabling it
# only makes the registered targets runnable; targets still lacking an
# add_test() line remain invisible to ctest.
enable_testing()

# Optimise by default. With no build type CMake passes no -O at all, so the whole
# library the tests link -- evaluator, compiled-code VM, kernels -- ran at -O0, about
# 2.6x slower than the -O3 binary users run: NMinimize's fixed-charge-flow test took
# 34 s here against 12 s in ./Mathilda, and suites crept toward the 120 s watchdog in
# test_utils.h for no reason in Mathilda itself. Not CMAKE_BUILD_TYPE=Release: that adds
# -DNDEBUG, which turns every assert() in the tests into a no-op. A caller who sets
# a build type or an -O level of their own (-DCMAKE_C_FLAGS=-O0 for a debugging build)
# keeps it.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_C_FLAGS MATCHES "-O")
    add_compile_options(-O2 -g)
endif()
# ...and whatever build type IS chosen, the asserts stay live: every check in
# test_utils.h reports its failure through assert(), so under -DNDEBUG a suite
# prints FAIL and still exits 0. A Release-configured tree hid a dozen stale
# expectations that only CI's default build reported. The define is stripped from
# the per-configuration flags themselves (a -UNDEBUG option is not enough: CMake
# repeats the configuration flags after it on the command line).
foreach(_cfg RELEASE RELWITHDEBINFO MINSIZEREL)
    string(REPLACE "-DNDEBUG" "" CMAKE_C_FLAGS_${_cfg} "${CMAKE_C_FLAGS_${_cfg}}")
endforeach()
# The kernels are compiled as the shipped binary compiles them: no fused
# multiply-add contraction (see CFLAGS in the makefile). The suites build in GNU
# mode, whose GCC default is -ffp-contract=fast, so on an FMA-capable target
# (CI's ubuntu-26.04 GCC 15) they tested different arithmetic from ./Mathilda --
# the double-double kernels drifted by ~1e-13 and five suites failed on Linux only.
add_compile_options(-ffp-contract=off)

option(USE_ECM "Use ECM library for factorisation" ON)
option(USE_MPFR "Use MPFR for arbitrary-precision reals (N[expr, prec])" ON)
option(USE_LAPACK "Use BLAS/LAPACK for fast machine-precision linear algebra" ON)
option(USE_GRAPHICS "Use Raylib for the 2D graphics engine (Graphics[]/Show[]/Plot[] rendering)" ON)
option(USE_FLINT "Use FLINT (>= 3.0) for algebraic-extension polynomial arithmetic" ON)
option(USE_REGEX "Use PCRE2 for RegularExpression[] and regex string functions" ON)

if(USE_MPFR)
    add_compile_definitions(USE_MPFR)
    link_libraries(mpfr)
endif()

# UpValues subsystem (trial). Mirror the top-level makefile's default-ON flag so
# the test build's SymbolDef layout matches the library it links. Turn off with
# -DUP_VALUES=OFF to build/run the suite against the pre-UpValues behaviour.
option(UP_VALUES "Build the UpValues subsystem (UpSet/TagSet/UpValues/...)" ON)
if(UP_VALUES)
    add_compile_definitions(UP_VALUES=1)
endif()

# Threads.  The top-level makefile has always set -DMATHILDA_THREADS -pthread;
# this build did not, so every `nd_parallel_for` / `nd_parallel_reduce` call
# compiled down to its serial fallback and NO test ever executed the threaded ND
# path or the compiler's parallel fused loop.  A test suite that cannot reach the
# code it is guarding is worse than no guard, because it reads as covered.
find_package(Threads)
if(Threads_FOUND)
    add_compile_definitions(MATHILDA_THREADS)
    add_compile_options(-pthread)
    link_libraries(Threads::Threads)
endif()

# BLAS/LAPACK autodetection — mirror the four-tier ladder used by the
# top-level makefile.  Auto-degrades to USE_LAPACK=OFF when not found
# so the test build never fails purely on a missing system library.
if(USE_LAPACK)
    if(APPLE)
        find_library(MATHILDA_ACCELERATE Accelerate)
        if(MATHILDA_ACCELERATE)
            add_compile_definitions(USE_LAPACK MATHILDA_USE_ACCELERATE)
            # Apple's vecLib SSE headers (vBasicOps.h) feed Apple vector types
            # (vUInt32, …) to the _mm_* intrinsics; real GCC rejects those as
            # incompatible with __m128i without this flag, while clang accepts them
            # natively. The top-level makefile pairs Accelerate with the same flag
            # (search -flax-vector-conversions there) — mirror it so the GCC-only
            # test build compiles the Accelerate path.
            add_compile_options(-flax-vector-conversions)
            link_libraries(${MATHILDA_ACCELERATE})
        else()
            message(WARNING "Accelerate framework not found; building tests with USE_LAPACK=OFF")
            set(USE_LAPACK OFF)
        endif()
    else()
        find_package(LAPACK)
        find_path(MATHILDA_LAPACKE_INCLUDE_DIR lapacke.h)
        find_library(MATHILDA_LAPACKE_LIB lapacke)
        if(LAPACK_FOUND AND MATHILDA_LAPACKE_INCLUDE_DIR AND MATHILDA_LAPACKE_LIB)
            add_compile_definitions(USE_LAPACK)
            include_directories(${MATHILDA_LAPACKE_INCLUDE_DIR})
            link_libraries(${MATHILDA_LAPACKE_LIB} ${LAPACK_LIBRARIES})
        else()
            message(WARNING "LAPACK/LAPACKE not detected; building tests with USE_LAPACK=OFF")
            message(WARNING "  Ubuntu/Debian:  sudo apt install liblapacke-dev libopenblas-dev")
            message(WARNING "  Fedora/RHEL:    sudo dnf install lapack-devel lapacke-devel openblas-devel")
            message(WARNING "  Arch:           sudo pacman -S openblas lapacke")
            set(USE_LAPACK OFF)
        endif()
    endif()
endif()

# Homebrew prefix discovery (issue #90), mirroring the makefile. An explicit
# HOMEBREW — cache (-DHOMEBREW=...) or environment — always wins and is the
# opt-out: HOMEBREW= (empty) or HOMEBREW=/nonexisting makes the EXISTS guards
# below skip, disabling all Homebrew discovery. Otherwise auto-detect via
# `brew --prefix` (Apple-Silicon /opt/homebrew, Intel /usr/local, Linuxbrew, or
# a custom prefix — uniformly), falling back to the conventional macOS prefixes.
if(DEFINED HOMEBREW)
    # cache / -D override (possibly empty) wins as-is
elseif(DEFINED ENV{HOMEBREW})
    set(HOMEBREW "$ENV{HOMEBREW}")
else()
    execute_process(COMMAND brew --prefix
                    OUTPUT_VARIABLE HOMEBREW OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET)
    if(NOT HOMEBREW AND APPLE)
        foreach(_p "/opt/homebrew" "/usr/local")
            if(EXISTS "${_p}")
                set(HOMEBREW "${_p}")
                break()
            endif()
        endforeach()
    endif()
endif()

# On macOS, Homebrew installs its .pc files outside the search path used by a
# MacPorts/system pkg-config, so the pkg_check_modules probes below fail on a
# stock shell even when the library is installed. Prepend the resolved Homebrew
# prefix's pkgconfig dir once, so raylib / flint / pcre2 / fftw are all detected
# by default — matching the makefile. Empty/absent HOMEBREW (opt-out, Linux,
# Windows) leaves PKG_CONFIG_PATH untouched.
if(HOMEBREW AND EXISTS "${HOMEBREW}/lib/pkgconfig")
    set(ENV{PKG_CONFIG_PATH} "${HOMEBREW}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()

# MacPorts prefix discovery, mirroring the makefile. An explicit MACPORTS
# (-DMACPORTS=... or environment) always wins; MACPORTS= (empty) is the opt-out.
# Otherwise, on macOS only and only when Homebrew does not provide GMP (the
# tree that provides GMP owns the build, so two GMPs never meet in one link;
# see the makefile), use the prefix of the `port` command on PATH, falling back
# to /opt/local.
if(DEFINED MACPORTS)
    # cache / -D override (possibly empty) wins as-is
elseif(DEFINED ENV{MACPORTS})
    set(MACPORTS "$ENV{MACPORTS}")
elseif(APPLE AND NOT (HOMEBREW AND EXISTS "${HOMEBREW}/include/gmp.h"))
    find_program(_MTH_PORT port)
    if(_MTH_PORT)
        get_filename_component(MACPORTS "${_MTH_PORT}" DIRECTORY)
        get_filename_component(MACPORTS "${MACPORTS}" DIRECTORY)
    elseif(EXISTS "/opt/local/bin/port")
        set(MACPORTS "/opt/local")
    endif()
endif()
if(MACPORTS AND EXISTS "${MACPORTS}/lib/pkgconfig")
    set(ENV{PKG_CONFIG_PATH} "${MACPORTS}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()
# Also a find_path/find_library root, so the SuiteSparse/ARPACK probes below
# (which use no pkg-config) search <prefix>/include and <prefix>/lib.
if(MACPORTS AND EXISTS "${MACPORTS}")
    list(APPEND CMAKE_PREFIX_PATH "${MACPORTS}")
endif()

# Raylib autodetection for the graphics engine.  Mirrors the makefile's
# pkg-config probe; degrades to USE_GRAPHICS=OFF (sampling.c and the
# symbolic Graphics[]/Plot[] construction path are still fully testable —
# only render.c/label_font.c, which need a live display, are excluded).
if(USE_GRAPHICS)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(RAYLIB QUIET raylib)
    endif()
    if(RAYLIB_FOUND)
        add_compile_definitions(USE_GRAPHICS)
        include_directories(${RAYLIB_INCLUDE_DIRS})
        # On Linux, libraylib is commonly a static archive (Ubuntu's
        # libraylib-dev, or a from-source `make install`) whose transitive
        # windowing deps — X11, GL, pthread, dl, rt, ... — live in the .pc
        # file's `Libs.private:` line. pkg_check_modules exposes those only via
        # its _STATIC_ variables; linking the plain _LIBRARIES set drops them,
        # so every test executable fails with undefined `XInternAtom`, `XSync`,
        # `XFree`, etc. (issue #18). The _STATIC_ set is a superset that equals
        # the plain set on macOS (Libs.private is empty there — frameworks are
        # recorded in the dylib), so prefer it unconditionally, keeping
        # pkg-config's link order (raylib before its deps) that static archives
        # require. Fall back to the plain set if _STATIC_ ever comes back empty.
        if(RAYLIB_STATIC_LIBRARIES)
            link_directories(${RAYLIB_STATIC_LIBRARY_DIRS})
            link_libraries(${RAYLIB_STATIC_LIBRARIES})
        else()
            link_directories(${RAYLIB_LIBRARY_DIRS})
            link_libraries(${RAYLIB_LIBRARIES})
        endif()
        # render.c's graphics_render_rgba screens for a usable GUI session via
        # CGSessionCopyCurrentDictionary (CoreGraphics) / CFRelease
        # (CoreFoundation) before InitWindow; mirror the makefile's framework
        # link so the graphics test executables resolve those symbols.
        if(APPLE)
            link_libraries("-framework CoreGraphics" "-framework CoreFoundation")
        endif()
    else()
        message(WARNING "Raylib not detected; building tests with USE_GRAPHICS=OFF")
        message(WARNING "  macOS (Homebrew): brew install raylib")
        message(WARNING "  Ubuntu/Debian:    sudo apt install libraylib-dev")
        set(USE_GRAPHICS OFF)
    endif()
endif()

# FLINT (>= 3.0) autodetection for the algebraic-extension engine. Mirrors the
# makefile's pkg-config probe with the same >= 3.0 version floor (ANTIC) and
# graceful degrade: when absent, flint_bridge.c compiles to stubs and the
# flint_bridge_tests binary skips itself at runtime.
if(USE_FLINT)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(FLINT QUIET flint>=3.0)
    endif()
    if(FLINT_FOUND)
        add_compile_definitions(USE_FLINT)
        include_directories(${FLINT_INCLUDE_DIRS})
        link_directories(${FLINT_LIBRARY_DIRS})
        # Debian/Ubuntu's flint.pc lists only the transitive gmp/mpfr and omits
        # flint itself (the makefile's FLINT block has the same fixup).
        if(NOT "flint" IN_LIST FLINT_LIBRARIES)
            list(INSERT FLINT_LIBRARIES 0 flint)
        endif()
        link_libraries(${FLINT_LIBRARIES})
    else()
        message(WARNING "FLINT >= 3.0 not detected; building tests with USE_FLINT=OFF")
        message(WARNING "  macOS (Homebrew): brew install flint")
        message(WARNING "  Ubuntu/Debian:    sudo apt install libflint-dev   (needs >= 3.0)")
        set(USE_FLINT OFF)
    endif()
endif()

# SuiteSparse (UMFPACK + CHOLMOD) and ARPACK for sparse linear algebra,
# mirroring the makefile's probes: headers under <prefix>/include/suitesparse
# and <arpack/arpack.h>; SUITESPARSE_PREFIX / ARPACK_PREFIX (cache variables or
# environment) point at a non-standard install. Graceful degrade as in the
# makefile: the sparse direct solvers fall back to a dense LU / Krylov and the
# eigensolvers to the native Krylov-Schur.
option(USE_SUITESPARSE "Use SuiteSparse UMFPACK/CHOLMOD for sparse direct solves" ON)
option(USE_ARPACK "Use ARPACK for sparse eigenvalue problems" ON)
set(SUITESPARSE_PREFIX "$ENV{SUITESPARSE_PREFIX}" CACHE PATH "Non-standard SuiteSparse install prefix")
set(ARPACK_PREFIX "$ENV{ARPACK_PREFIX}" CACHE PATH "Non-standard ARPACK install prefix")
if(USE_SUITESPARSE)
    find_path(SUITESPARSE_INCLUDE_DIR umfpack.h
              HINTS ${SUITESPARSE_PREFIX}/include/suitesparse
              PATH_SUFFIXES suitesparse)
    find_library(SS_UMFPACK umfpack HINTS ${SUITESPARSE_PREFIX}/lib)
    find_library(SS_CHOLMOD cholmod HINTS ${SUITESPARSE_PREFIX}/lib)
    find_library(SS_AMD amd HINTS ${SUITESPARSE_PREFIX}/lib)
    find_library(SS_COLAMD colamd HINTS ${SUITESPARSE_PREFIX}/lib)
    find_library(SS_CONFIG suitesparseconfig HINTS ${SUITESPARSE_PREFIX}/lib)
    if(SUITESPARSE_INCLUDE_DIR AND SS_UMFPACK AND SS_CHOLMOD AND SS_AMD AND SS_COLAMD AND SS_CONFIG)
        add_compile_definitions(USE_UMFPACK USE_CHOLMOD)
        include_directories(${SUITESPARSE_INCLUDE_DIR})
        link_libraries(${SS_UMFPACK} ${SS_CHOLMOD} ${SS_AMD} ${SS_COLAMD} ${SS_CONFIG})
        get_filename_component(SS_LIBDIR ${SS_UMFPACK} DIRECTORY)
        set(CMAKE_BUILD_RPATH "${CMAKE_BUILD_RPATH};${SS_LIBDIR}")
    else()
        message(WARNING "SuiteSparse (UMFPACK/CHOLMOD) not detected; building tests with USE_SUITESPARSE=OFF")
        message(WARNING "  macOS (Homebrew): brew install suite-sparse")
        message(WARNING "  Ubuntu/Debian:    sudo apt install libsuitesparse-dev")
        set(USE_SUITESPARSE OFF)
    endif()
endif()
if(USE_ARPACK)
    find_path(ARPACK_INCLUDE_DIR arpack/arpack.h HINTS ${ARPACK_PREFIX}/include)
    find_library(ARPACK_LIB arpack HINTS ${ARPACK_PREFIX}/lib)
    if(ARPACK_INCLUDE_DIR AND ARPACK_LIB)
        add_compile_definitions(USE_ARPACK)
        include_directories(${ARPACK_INCLUDE_DIR})
        link_libraries(${ARPACK_LIB})
    else()
        message(WARNING "ARPACK (arpack-ng >= 3.8) not detected; building tests with USE_ARPACK=OFF")
        message(WARNING "  macOS (Homebrew): brew install arpack")
        message(WARNING "  Ubuntu/Debian:    sudo apt install libarpack2-dev")
        set(USE_ARPACK OFF)
    endif()
endif()

# PCRE2 autodetection — mirror the makefile's libpcre2-8 pkg-config probe with
# graceful degrade: when absent, the regex engine wrapper compiles to stubs and
# the regex string builtins warn and stay unevaluated at runtime.
if(USE_REGEX)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(PCRE2 QUIET libpcre2-8)
    endif()
    if(PCRE2_FOUND)
        add_compile_definitions(USE_REGEX PCRE2_CODE_UNIT_WIDTH=8)
        include_directories(${PCRE2_INCLUDE_DIRS})
        link_directories(${PCRE2_LIBRARY_DIRS})
        link_libraries(${PCRE2_LIBRARIES})
    else()
        message(WARNING "PCRE2 not detected; building tests with USE_REGEX=OFF")
        message(WARNING "  macOS (Homebrew): brew install pcre2")
        message(WARNING "  Ubuntu/Debian:    sudo apt install libpcre2-dev")
        set(USE_REGEX OFF)
    endif()
endif()

# FFTW autodetection — mirror the makefile's fftw3 pkg-config probe. When
# absent, the Fourier machine path compiles to a naive O(n^2) DFT fallback.
option(USE_FFTW "Use FFTW for the machine-precision Fourier transform" ON)
if(USE_FFTW)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(FFTW QUIET fftw3)
    endif()
    if(FFTW_FOUND)
        add_compile_definitions(USE_FFTW)
        include_directories(${FFTW_INCLUDE_DIRS})
        link_directories(${FFTW_LIBRARY_DIRS})
        link_libraries(${FFTW_LIBRARIES})
    else()
        message(WARNING "FFTW not detected; building tests with USE_FFTW=OFF")
        message(WARNING "  macOS (Homebrew): brew install fftw")
        message(WARNING "  Ubuntu/Debian:    sudo apt install libfftw3-dev")
        set(USE_FFTW OFF)
    endif()
endif()

# Scientific array formats (src/sciio/) -- mirror the makefile's optional,
# autodetected HDF5 / netCDF / ecCodes and the Parquet codecs (snappy, zstd,
# zlib). Each is optional: without one the format's Import/Export emits
# ::nolib and the matching sciio_tests checks are skipped.
option(USE_HDF5 "HDF5 Import/Export via libhdf5" ON)
option(USE_NETCDF "netCDF Import/Export via libnetcdf" ON)
option(USE_ECCODES "GRIB Import/Export via ecCodes" ON)
option(USE_SNAPPY "Snappy codec for Parquet" ON)
option(USE_ZSTD "ZSTD codec for Parquet" ON)
option(USE_ZLIB "GZIP codec for Parquet" ON)
find_package(PkgConfig QUIET)
# ecCodes from a source install: ECCODES_PREFIX (environment or -D), else,
# when pkg-config has no ecCodes of its own, the per-user places the makefile
# also tries.
if(USE_ECCODES)
    if(DEFINED ENV{ECCODES_PREFIX})
        set(_ec_prefix "$ENV{ECCODES_PREFIX}")
    elseif(ECCODES_PREFIX)
        set(_ec_prefix "${ECCODES_PREFIX}")
    elseif(PkgConfig_FOUND)
        pkg_check_modules(_EC_SYSTEM QUIET eccodes)
        if(NOT _EC_SYSTEM_FOUND)
            foreach(_d "$ENV{HOME}/.local/eccodes" "$ENV{HOME}/.local" "/opt/eccodes")
                if(EXISTS "${_d}/lib/pkgconfig/eccodes.pc" OR EXISTS "${_d}/lib64/pkgconfig/eccodes.pc")
                    set(_ec_prefix "${_d}")
                    break()
                endif()
            endforeach()
        endif()
    endif()
    if(_ec_prefix)
        set(ENV{PKG_CONFIG_PATH} "${_ec_prefix}/lib/pkgconfig:${_ec_prefix}/lib64/pkgconfig:$ENV{PKG_CONFIG_PATH}")
    endif()
endif()
foreach(_sci IN ITEMS HDF5:hdf5 NETCDF:netcdf ECCODES:eccodes ZSTD:libzstd)
    string(REPLACE ":" ";" _sci_pair "${_sci}")
    list(GET _sci_pair 0 _sci_var)
    list(GET _sci_pair 1 _sci_pc)
    if(USE_${_sci_var})
        if(PkgConfig_FOUND)
            pkg_check_modules(SCI_${_sci_var} QUIET ${_sci_pc})
            if(NOT SCI_${_sci_var}_FOUND AND _sci_var STREQUAL "HDF5")
                pkg_check_modules(SCI_HDF5 QUIET hdf5-serial)
            endif()
        endif()
        if(SCI_${_sci_var}_FOUND)
            add_compile_definitions(USE_${_sci_var})
            include_directories(${SCI_${_sci_var}_INCLUDE_DIRS})
            link_directories(${SCI_${_sci_var}_LIBRARY_DIRS})
            link_libraries(${SCI_${_sci_var}_LIBRARIES})
            if(SCI_${_sci_var}_LIBRARY_DIRS)
                set(CMAKE_BUILD_RPATH "${CMAKE_BUILD_RPATH};${SCI_${_sci_var}_LIBRARY_DIRS}")
            endif()
        else()
            message(WARNING "${_sci_pc} not detected; building tests with USE_${_sci_var}=OFF")
            set(USE_${_sci_var} OFF)
        endif()
    endif()
endforeach()
if(USE_SNAPPY)
    find_library(SNAPPY_LIB snappy)
    find_path(SNAPPY_INC snappy-c.h)
    if(SNAPPY_LIB AND SNAPPY_INC)
        add_compile_definitions(USE_SNAPPY)
        include_directories(${SNAPPY_INC})
        link_libraries(${SNAPPY_LIB})
    else()
        set(USE_SNAPPY OFF)
    endif()
endif()
if(USE_ZLIB)
    find_package(ZLIB QUIET)
    if(ZLIB_FOUND)
        add_compile_definitions(USE_ZLIB)
        include_directories(${ZLIB_INCLUDE_DIRS})
        link_libraries(${ZLIB_LIBRARIES})
    else()
        set(USE_ZLIB OFF)
    endif()
endif()

include_directories(/usr/local/include)
# ../src is the base include dir (expr.h, symtab.h, ...). It was previously added
# per-target via target_include_directories(<test> PRIVATE ../src); making it
# global lets the shared mathilda_common OBJECT library resolve those headers too
# (and is harmless for the executables, which already relied on it).
include_directories(../src)
include_directories(../src/compile)
include_directories(../src/list)
include_directories(../src/ml)
include_directories(../src/linalg)
include_directories(../src/alg_curves)
include_directories(../src/numbertheory)
include_directories(../src/numbertheory/factorinteger)
include_directories(../src/bitwise)
include_directories(../src/poly)
include_directories(../src/simp)
include_directories(../src/stats)
include_directories(../src/signal)
include_directories(../src/calculus)
include_directories(../src/sum)
include_directories(../src/special_functions)
include_directories(../src/numerical_calculus)
include_directories(../src/numerical_roots)
include_directories(../src/graphics)
include_directories(../src/graph)
include_directories(../src/strings)
include_directories(../src/strings/regex)
include_directories(../src/solve)
if(HOMEBREW AND EXISTS "${HOMEBREW}/include")
    include_directories(${HOMEBREW}/include)
endif()
link_directories(/usr/local/lib)
if(HOMEBREW AND EXISTS "${HOMEBREW}/lib")
    link_directories(${HOMEBREW}/lib)
endif()
if(MACPORTS AND EXISTS "${MACPORTS}/include")
    include_directories(${MACPORTS}/include)
endif()
if(MACPORTS AND EXISTS "${MACPORTS}/lib")
    link_directories(${MACPORTS}/lib)
endif()

# GMP-ECM is a system library (brew install gmp-ecm / apt install libecm-dev),
# no longer vendored. Detect the public header + shared lib and link -lecm.
if(USE_ECM)
    find_path(ECM_INCLUDE_DIR ecm.h PATHS /usr/local/include ${HOMEBREW}/include ${MACPORTS}/include)
    find_library(ECM_LIBRARY NAMES ecm PATHS /usr/local/lib ${HOMEBREW}/lib ${MACPORTS}/lib)
    if(ECM_INCLUDE_DIR AND ECM_LIBRARY)
        include_directories(${ECM_INCLUDE_DIR})
        set(ECM_LIB ${ECM_LIBRARY})
    else()
        message(WARNING "GMP-ECM not found; building tests with NO_ECM. Install it: brew install gmp-ecm / sudo apt install libecm-dev")
        set(USE_ECM OFF)
    endif()
endif()

# A no-op target so the many `add_dependencies(<test> build_ecm)` calls below
# keep resolving whether or not ECM is present (nothing to build any more).
add_custom_target(build_ecm)

if(USE_ECM)
    link_libraries(gmp m ${ECM_LIB})
else()
    add_compile_definitions(NO_ECM)
    link_libraries(gmp m)
endif()

set(COMMON_SRC
    ../src/expr.c
    ../src/expr_gmp64.c
    ../src/parse.c
    ../src/linear_boxes.c
    ../src/boxes.c
    ../src/notation.c
    ../src/eval.c
    ../src/eval_fused.c
    ../src/trace.c
    ../src/message.c
    ../src/internal.c
    ../src/attr.c
    ../src/core.c
    ../src/hash_digest.c
    ../src/int.c
    ../src/bitwise/bitwise.c
    ../src/bitwise/bitlength.c
    ../src/bitwise/bitxor.c
    ../src/bitwise/bitand.c
    ../src/bitwise/bitor.c
    ../src/bitwise/bitnot.c
    ../src/bitwise/bitset.c
    ../src/bitwise/bitclear.c
    ../src/bitwise/bitget.c
    ../src/bitwise/bitshiftleft.c
    ../src/bitwise/bitshiftright.c
    ../src/real.c
    ../src/numberform.c
    ../src/comparisons.c
    ../src/numeric_order.c
    ../src/equal_tol.c
    ../src/alg_curves/alg_curves.c
    ../src/alg_curves/ac_util.c
    ../src/alg_curves/ac_perm.c
    ../src/alg_curves/ac_bpoly.c
    ../src/alg_curves/ac_cache.c
    ../src/alg_curves/ac_object.c
    ../src/alg_curves/ac_nf.c
    ../src/alg_curves/ac_local.c
    ../src/alg_curves/ac_singular.c
    ../src/alg_curves/ac_puiseux.c
    ../src/alg_curves/ac_linalg.c
    ../src/alg_curves/ac_diff.c
    ../src/alg_curves/ac_intbasis.c
    ../src/alg_curves/ac_intbasis_modp.c
    ../src/alg_curves/ac_zeta.c
    ../src/alg_curves/ac_kedlaya.c
    ../src/alg_curves/ac_tuitman.c
    ../src/alg_curves/ac_intbasis_nf.c
    ../src/alg_curves/ac_etale.c
    ../src/alg_curves/ac_intersect.c
    ../src/alg_curves/ac_divisor.c
    ../src/alg_curves/ac_forms.c
    ../src/alg_curves/ac_numeric.c
    ../src/alg_curves/ac_theta.c
    ../src/alg_curves/ac_riemann.c
    ../src/sparse/sparse_core.c
    ../src/sparse/sparse_build.c
    ../src/sparse/sparse_thread.c
    ../src/sparse/sparse_arith.c
    ../src/sparse/sparse_part.c
    ../src/sparse/sparse_builtins.c
    ../src/sparse/sparse_gate.c
    ../src/sparse/sparse_reduce.c
    ../src/sparse/sparse_struct.c
    ../src/sparse/sparse_dot.c
    ../src/sparse/sparse_func.c
    ../src/experimental/feyncalc/diractr.c
    ../src/experimental/ec/ec.c
    ../src/experimental/ec/ec_count.c
    ../src/sparse/sparse_la_core.c
    ../src/sparse/sparse_la_factor.c
    ../src/sparse/sparse_la_band.c
    ../src/sparse/sparse_la_mpsolve.c
    ../src/sparse/sparse_la_krylov.c
    ../src/sparse/sparse_la_solve.c
    ../src/sparse/sparse_la_func.c
    ../src/sparse/sparse_la_pred.c
    ../src/sparse/sparse_la_exact.c
    ../src/sparse/sparse_la_eigen.c
    ../src/linalg/rref_numeric.c
    ../src/symtab.c
    ../src/match.c
    ../src/part.c
    ../src/vectors.c
    ../src/vectoranal.c
    ../src/assoc.c
    ../src/assoc_index.c
    ../src/ds_ops.c
    ../src/pvec.c
    ../src/pvec_ops.c
    ../src/assoc_ops.c
    ../src/ndarray.c
    ../src/ndinteger.c
    ../src/ndkernels.c
    ../src/ndreduce.c
    ../src/ndstruct.c
    ../src/pack.c
    ../src/print.c
    ../src/print_latex.c
    ../src/print_fortran.c
    ../src/print_lean.c
    ../src/lean_run.c
    ../src/lean_check.c
    ../src/plus.c
    ../src/times.c
    ../src/radcanon.c
    ../src/arithmetic.c
    ../src/interval.c
    ../src/infinity_rules.c
    ../src/numbertheory/numbertheory.c
    ../src/numbertheory/nt_util.c
    ../src/numbertheory/nt_dlog.c
    ../src/numbertheory/nt_gaussian.c
    ../src/numbertheory/gcd.c
    ../src/numbertheory/lcm.c
    ../src/numbertheory/extendedgcd.c
    ../src/numbertheory/chineseremainder.c
    ../src/numbertheory/powermod.c
    ../src/numbertheory/factorial.c
    ../src/numbertheory/factorialpower.c
    ../src/numbertheory/factorial2.c
    ../src/numbertheory/binomial.c
    ../src/numbertheory/multinomial.c
    ../src/numbertheory/primitiveroot.c
    ../src/numbertheory/multiplicativeorder.c
    ../src/numbertheory/divisible.c
    ../src/numbertheory/coprimeq.c
    ../src/numbertheory/divisors.c
    ../src/numbertheory/divisorsigma.c
    ../src/numbertheory/moebiusmu.c
    ../src/numbertheory/cyclotomic.c
    ../src/numbertheory/liouvillelambda.c
    ../src/numbertheory/mangoldtlambda.c
    ../src/numbertheory/primeomega.c
    ../src/numbertheory/primenu.c
    ../src/numbertheory/combinatorial.c
    ../src/numbertheory/jacobisymbol.c
    ../src/numbertheory/prime.c
    ../src/numbertheory/primecount.c
    ../src/numbertheory/numberfield.c
    ../src/numbertheory/nfunits.c
    ../src/numbertheory/nfvoronoi.c
    ../src/numbertheory/nfvoronoi2.c
    ../src/numbertheory/nfround2.c
    ../src/partitions.c
    ../src/special_functions/gamma.c
    ../src/special_functions/beta.c
    ../src/special_functions/erf.c
    ../src/special_functions/erfc.c
    ../src/special_functions/erfi.c
    ../src/special_functions/expintegralei.c
    ../src/special_functions/expintegrale.c
    ../src/special_functions/struveh.c
    ../src/special_functions/struvel.c
    ../src/special_functions/angerweber.c
    ../src/special_functions/kelvin.c
    ../src/special_functions/sf_dispatch2.c
    ../src/special_functions/sf_machine_angerkelvin.c
    ../src/special_functions/logintegral.c
    ../src/special_functions/sinintegral.c
    ../src/special_functions/cosintegral.c
    ../src/special_functions/sinhintegral.c
    ../src/special_functions/coshintegral.c
    ../src/special_functions/fresnel.c
    ../src/special_functions/elliptic.c
    ../src/special_functions/sinc.c
    ../src/special_functions/sf_extra.c
    ../src/special_functions/sf_machine_nielsen.c
    ../src/special_functions/surd.c
    ../src/special_functions/riemannr.c
    ../src/special_functions/kroneckerdelta.c
    ../src/special_functions/inverf.c
    ../src/special_functions/sf_machine.c
    ../src/special_functions/sf_machine_gamma.c
    ../src/special_functions/sf_machine_plog.c
    ../src/special_functions/sf_machine_zeta.c
    ../src/special_functions/sf_lowprec.c
    ../src/special_functions/sf_machine_hyper.c
    ../src/special_functions/sf_machine_meijerg.c
    ../src/special_functions/sf_machine_mathieu.c
    ../src/special_functions/mathieu.c
    ../src/special_functions/mathieu_arb.c
    ../src/special_functions/meijer_g.c
    ../src/special_functions/hrep_core.c
    ../src/special_functions/hrep_certs.c
    ../src/special_functions/functionexpand.c
    ../src/special_functions/sf_scalar.c
    ../src/special_functions/sf_machine_ellk.c
    ../src/special_functions/sf_machine_expint.c
    ../src/special_functions/sf_machine_error.c
    ../src/special_functions/sf_machine_bessel.c
    ../src/special_functions/sf_machine_airy_tab.c
    ../src/special_functions/sf_machine_bessel_tab.c
    ../src/special_functions/sf_machine_bessel_ktab.c
    ../src/special_functions/inverfc.c
    ../src/special_functions/invgammareg.c
    ../src/special_functions/invbetareg.c
    ../src/special_functions/gammaregularized.c
    ../src/special_functions/sf_machine_incgamma.c
    ../src/special_functions/sf_machine_incbeta.c
    ../src/special_functions/loggamma.c
    ../src/special_functions/polygamma.c
    ../src/special_functions/harmonicnumber.c
    ../src/special_functions/pochhammer.c
    ../src/special_functions/eulergamma.c
    ../src/special_functions/zeta.c
    ../src/special_functions/hurwitzzeta.c
    ../src/special_functions/stieltjesgamma.c
    ../src/special_functions/carlsonrf.c
    ../src/special_functions/jacobizeta.c
    ../src/special_functions/bernoullib.c
    ../src/special_functions/eulere.c
    ../src/special_functions/polylog.c
    ../src/special_functions/lerchphi.c
    ../src/special_functions/dirichlet.c
    ../src/special_functions/dirichlet_character.c
    ../src/special_functions/dirichlet_l.c
    ../src/special_functions/sf_machine_dirichlet.c
    ../src/special_functions/productlog.c
    ../src/special_functions/legendre.c
    ../src/special_functions/chebyshev_common.c
    ../src/special_functions/chebyshev_t.c
    ../src/special_functions/chebyshev_u.c
    ../src/special_functions/laguerre_l.c
    ../src/special_functions/jacobi_p.c
    ../src/special_functions/riemann_siegel.c
    ../src/special_functions/hermite_h.c
    ../src/special_functions/whittaker.c
    ../src/special_functions/parabolic_cylinder.c
    ../src/special_functions/gegenbauer.c
    ../src/special_functions/jacobi_elliptic.c
    ../src/special_functions/hankel_spherical.c
    ../src/special_functions/elliptic_theta.c
    ../src/special_functions/weierstrass.c
    ../src/special_functions/betaregularized.c
    ../src/special_functions/appell.c
    ../src/special_functions/appell_arb.c
    ../src/special_functions/hypergeometricu.c
    ../src/special_functions/airyai.c
    ../src/special_functions/airybi.c
    ../src/special_functions/bessel.c
    ../src/facint.c
    ../src/numbertheory/factorinteger/fi_core.c
    ../src/numbertheory/factorinteger/fi_builtin.c
    ../src/numbertheory/factorinteger/fi_u64.c
    ../src/numbertheory/factorinteger/fi_u128.c
    ../src/numbertheory/factorinteger/fi_trial.c
    ../src/numbertheory/factorinteger/fi_rho.c
    ../src/numbertheory/factorinteger/fi_fermat.c
    ../src/numbertheory/factorinteger/fi_squfof.c
    ../src/numbertheory/factorinteger/fi_ecm.c
    ../src/numbertheory/factorinteger/fi_qs.c
    ../src/numbertheory/factorinteger/fi_cfrac.c
    ../src/numbertheory/factorinteger/fi_dixon.c
    ../src/numbertheory/factorinteger/fi_gf2.c
    ../src/numbertheory/factorinteger/fi_lanczos.c
    ../src/numbertheory/factorinteger/fi_rbd.c
    ../src/numbertheory/factorinteger/fi_rbd_descent.c
    ../src/numbertheory/factorinteger/fi_rbd_modacc.c
    ../src/numbertheory/factorinteger/fi_rbd_bases.c
    ../src/numbertheory/factorinteger/fi_rbd_lattice.c
    ../src/numbertheory/factorinteger/fi_rbd_lll.c
    ../src/numbertheory/factorinteger/fi_par.c
    ../src/numbertheory/factorinteger/fi_smooth.c
    ../src/special_functions/fibonacci.c
    ../src/special_functions/lucas.c
    ../src/special_functions/hyperfactorial.c
    ../src/special_functions/barnesg.c
    ../src/special_functions/qpochhammer.c
    ../src/special_functions/besseljzero.c
    ../src/special_functions/zetazero.c
    ../src/special_functions/airyzero.c
    ../src/special_functions/mathieu_char.c
    ../src/special_functions/mathieu_exponent.c
    ../src/poly/countroots.c
    ../src/power.c
    ../src/funcprog.c
    ../src/permutations.c
    ../src/tc_unwind_safe.c
    ../src/stack_guard.c
    ../src/geometry.c
    ../src/geometry_curves.c
    ../src/geometry_regions.c
    ../src/wavelets.c
    ../src/numloop.c
    ../src/boolean.c
    ../src/logic.c
    ../src/funcutil.c
    ../src/names.c
    ../src/quit.c
    ../src/list/table.c
    ../src/list/range.c
    ../src/list/array.c
    ../src/list/constant_array.c
    ../src/list/array_flatten.c
    ../src/list/array_reshape.c
    ../src/list/array_pad.c
    ../src/list/pad_schemes.c
    ../src/list/take_drop.c
    ../src/list/flatten.c
    ../src/list/flatten_at.c
    ../src/list/partition.c
    ../src/list/pick.c
    ../src/list/rotate.c
    ../src/list/reverse.c
    ../src/list/transpose.c
    ../src/list/setops.c
    ../src/list/split.c
    ../src/list/splitby.c
    ../src/list/rescale.c
    ../src/list/pad.c
    ../src/list/total.c
    ../src/list/accumulate.c
    ../src/list/differences.c
    ../src/list/list_gradient.c
    ../src/list/ratios.c
    ../src/list/listpredicates.c
    ../src/list/matrixq.c
    ../src/list/minmax.c
    ../src/list/join.c
    ../src/list/list_common.c
    ../src/list/list_init.c
    ../src/list/subsets.c
    ../src/list/riffle.c
    ../src/list/gather.c
    ../src/list/subdivide.c
    ../src/list/nearest.c
    ../src/list/find_clusters.c
    ../src/ml/gmm.c
    ../src/ml/mlutil.c
    ../src/ml/dist.c
    ../src/ml/dist_formula.c
    ../src/ml/dist_extra.c
    ../src/ml/dist_betagamma.c
    ../src/ml/encode.c
    ../src/ml/tree.c
    ../src/ml/classify.c
    ../src/ml/pca.c
    ../src/ml/predict.c
    ../src/list/distance.c
    ../src/patterns.c
    ../src/patterns.c
    ../src/replace.c
    ${CMAKE_SOURCE_DIR}/../src/simp/trigsimp.c
    ${CMAKE_SOURCE_DIR}/../src/simp/trigrat.c
    ${CMAKE_SOURCE_DIR}/../src/simp/trig_fourier.c
    ${CMAKE_SOURCE_DIR}/../src/simp/radrat.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_constfield.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_bessel.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_engine.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_gamma.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_gamma_cond.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_zeta.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_errexp.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_orthopoly.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_airy.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_hyper.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_sf_misc.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_log.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_complexity.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_assume.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_util.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_assume_rewrite.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_trig_roundtrip.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_denest.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_cuberoot.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_kummer.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_rationalize.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_algebraic.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_canon.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_trig_pi.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_power.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_tan_add.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_logexp_abs.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_search.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_stats.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_factorial.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_bottomup.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_builtins.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_trigexp_zero.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_trig_multiangle.c
    ${CMAKE_SOURCE_DIR}/../src/simp/simp_transform.c
    ../src/complex.c
    ../src/complex_expand.c
    ../src/fourier.c
    ../src/convolutions.c
    ../src/trig.c
    ../src/trig_canon.c
    ../src/hyperbolic.c
    ../src/logexp.c
    ../src/special_functions/hypergeopfq.c
    ../src/piecewise.c
    ../src/interp.c
    ../src/interp_mpfr.c
    ../src/purefunc.c
    ../src/minus.c
    ../src/opform.c
    ../src/modular.c
    ../src/symsum.c
    ../src/sort.c
    ../src/sowreap.c
    ../src/linkedlist.c
    ../src/linkedlist_ops.c
    ../src/linkedlist_struct.c
    ../src/linkedlist_seq.c
    ../src/linkedlist_gate.c
    ../src/assoc_gate.c
    ../src/nd_gate.c
    ../src/stats/stats.c
    ../src/stats/means_extra.c
    ../src/stats/stats_common.c
    ../src/stats/stats_ll.c
    ../src/stats/mean.c
    ../src/stats/rootmeansquare.c
    ../src/stats/median.c
    ../src/stats/quartiles.c
    ../src/stats/quantile.c
    ../src/stats/interquartilerange.c
    ../src/stats/meandeviation.c
    ../src/stats/mediandeviation.c
    ../src/stats/variance.c
    ../src/stats/moment.c
    ../src/stats/central_moment.c
    ../src/stats/skewness.c
    ../src/stats/kurtosis.c
    ../src/stats/standarddeviation.c
    ../src/stats/corrcov.c
    ../src/stats/movingaverage.c
    ../src/stats/movingmedian.c
    ../src/stats/exponentialmovingaverage.c
    ../src/fit.c
    ../src/find_fit.c
    ../src/fit_convex.c
    ../src/info.c
    ../src/info_symbols.c
    ../src/meminfo.c
    ../src/checked_alloc.c
    ../src/memacct.c
    ../src/parallel.c
    ../src/image.c
    ../src/imagefilter.c
    ../src/imagegeom.c
    ../src/imageio.c
    ../src/imagecompose.c
    ../src/imagethin.c
    ../src/imagecolor.c
    ../src/expand.c
    ../src/expand_power.c
    ../src/poly/poly.c
    ../src/poly/poly_dense_q.c
    ../src/poly/monomials.c
    ../src/poly/polynomialreduce.c
    ../src/poly/minpoly.c
    ../src/poly/subresultants.c
    ../src/poly/subresultantpoly.c
    ../src/rat.c
    ../src/rootreduce.c
    ../src/poly/rootapproximant.c
    ../src/refine.c
    ../src/poly/facpoly.c
    ../src/parfrac.c
    ../src/contfrac.c
    ../src/datetime.c
    ../src/datestring.c
    ../src/mtime.c
    ../src/linalg/linalg.c
    ../src/linalg/linsolvefn.c
    ../src/linalg/projection.c
    ../src/linalg/tensorproduct.c
    ../src/linalg/util.c
    ../src/linalg/dot.c
    ../src/linalg/dot_mpfr.c
    ../src/linalg/mp_parallel.c
    ../src/linalg/det.c
    ../src/linalg/permanent.c
    ../src/linalg/linalg_mod.c
    ../src/linalg/flint_mat_bridge.c
    ../src/linalg/cross.c
    ../src/linalg/rotationmatrix.c
    ../src/linalg/norm.c
    ../src/linalg/normalize.c
    ../src/linalg/tr.c
    ../src/linalg/construct.c
    ../src/linalg/kronecker.c
    ../src/linalg/triangularize.c
    ../src/linalg/diagonal.c
    ../src/linalg/hankelmat.c
    ../src/linalg/toeplitzmat.c
    ../src/linalg/vandermondemat.c
    ../src/linalg/hilbertmat.c
    ../src/linalg/matpow.c
    ../src/linalg/linsolve.c
    ../src/linalg/inv.c
    ../src/linalg/lstsq.c
    ../src/linalg/nullspace.c
    ../src/linalg/matrank.c
    ../src/linalg/latticereduce.c
    ../src/linalg/hnf.c
    ../src/linalg/qrdecomp.c
    ../src/linalg/qrdecomp_machine.c
    ../src/linalg/qrdecomp_mpfr.c
    ../src/linalg/ludecomp.c
    ../src/linalg/ludecomp_machine.c
    ../src/linalg/ludecomp_mpfr.c
    ../src/linalg/lubacksub.c
    ../src/linalg/svdecomp.c
    ../src/linalg/svdecomp_machine.c
    ../src/linalg/svdecomp_mpfr.c
    ../src/linalg/lapack.c
    ../src/linalg/numarray.c
    ../src/linalg/ndlinalg.c
    ../src/linalg/ndcorrcov.c
    ../src/linalg/blas_bridge.c
    ../src/linalg/lapack_bridge.c
    ../src/linalg/posdef_q.c
    ../src/linalg/definite_minors.c
    ../src/linalg/negdef_q.c
    ../src/linalg/eigen.c
    ../src/linalg/eigen_common.c
    ../src/linalg/eigen_defect.c
    ../src/linalg/charpoly.c
    ../src/linalg/eigen_direct.c
    ../src/linalg/eigen_arnoldi.c
    ../src/linalg/krylov_schur.c
    ../src/linalg/eigen_banded.c
    ../src/linalg/eigen_feast.c
    ../src/linalg/jordandecomp.c
    ../src/linalg/schurdecomp.c
    ../src/linalg/schurdecomp_machine.c
    ../src/linalg/schurdecomp_mpfr.c
    ../src/linalg/hessenberg.c
    ../src/linalg/orthogonalize.c
    ../src/linalg/minors.c
    ../src/linalg/singularvaluelist.c
    ../src/linalg/la_dense.c
    ../src/linalg/cholesky.c
    ../src/linalg/matfunc.c
    ../src/linalg/matfunc_machine.c
    ../src/linalg/matfunc_mpfr.c
    ../src/linalg/matfunc_exact.c
    ../src/linalg/matfunc_symbolic.c
    ../src/readwrite.c
    ../src/loadmodule.c
    ../src/files.c
    ../src/settings.c
    ../src/indexed.c
    ../src/internal_utils.c
    ../src/io/atomicfile.c
    ../src/io/readlist.c
    ../src/io/read.c
    ../src/io/streams.c
    ../src/io/process.c
    ../src/io/texttable.c
    ../src/io/urlfetch.c
    ../src/iter.c
    ../src/cond.c
    ../src/default_helper.c
    ../src/random.c
    ../src/strings/stringlength.c
    ../src/strings/characters.c
    ../src/strings/stringjoin.c
    ../src/strings/stringpart.c
    ../src/strings/stringtake.c
    ../src/strings/stringdrop.c
    ../src/strings/stringreverse.c
    ../src/strings/stringinsert.c
    ../src/strings/stringreplacepart.c
    ../src/strings/stringsplit.c
    ../src/strings/stringtrim.c
    ../src/strings/stringextract.c
    ../src/strings/stringpartition.c
    ../src/strings/stringrepeat.c
    ../src/strings/stringpad.c
    ../src/strings/stringriffle.c
    ../src/strings/strings_init.c
    ../src/strings/stringtemplate.c
    ../src/strings/utf8.c
    ../src/strings/strings_common.c
    ../src/strings/stringcase.c
    ../src/strings/charcode.c
    ../src/strings/stringrotate.c
    ../src/strings/stringtakedrop.c
    ../src/strings/regex/regex_engine.c
    ../src/strings/regex/regex_common.c
    ../src/strings/regex/string_pattern.c
    ../src/strings/regex/regularexpression.c
    ../src/strings/regex/stringmatchq.c
    ../src/strings/regex/stringcases.c
    ../src/strings/regex/stringcount.c
    ../src/strings/regex/stringreplace.c
    ../src/strings/regex/stringposition.c
    ../src/strings/regex/stringcontainsq.c
    ../src/strings/regex/regex_init.c
    ../src/calculus/series.c
    ../src/calculus/series_ratpoly.c
    ../src/calculus/series_numeric.c
    ../src/calculus/deriv.c
    ../src/calculus/minimize.c
    ../src/calculus/transforms_extra.c
    ../src/calculus/rsolve.c
    ../src/calculus/limit.c
    ../src/calculus/limit_leadterm.c
    ../src/calculus/limit_osc.c
    ../src/calculus/limit_mv.c
    ../src/calculus/limit_expoly.c
    ../src/calculus/gruntz.c
    ../src/calculus/residue.c
    ../src/context.c
    ../src/numeric.c
    ../src/precision.c
    ../src/rationalize.c
    ../src/common.c
    ../src/arity.c
    ../src/arity_table.c
    ../src/poly/zupoly.c
    ../src/poly/flint_bridge.c
    ../src/poly/flint_trager.c
    ../src/poly/flint_polymat.c
    ../src/poly/flint_ffreduce.c
    ../src/poly/ffield/ff_fnx.c
    ../src/poly/ffield/ff_expr.c
    ../src/poly/ffield/ff_hnf.c
    ../src/poly/ffield/ff_modular.c
    ../src/poly/ffield/ff_xgcd.c
    ../src/poly/ffield/ff_wpopov.c
    ../src/poly/flint_qqbar.c
    ../src/poly/algfield.c
    ../src/poly/symrad.c
    ../src/poly/nfrat.c
    ../src/poly/algebraicnumber.c
    ../src/poly/tonumberfield.c
    ../src/poly/algebraicnumberpolynomial.c
    ../src/poly/algebraicintegerq.c
    ../src/poly/algebraicnumberdenominator.c
    ../src/poly/algebraicnumbernorm.c
    ../src/poly/algebraicnumbertrace.c
    ../src/poly/numberfieldintegralbasis.c
    ../src/poly/bpoly.c
    ../src/poly/mpoly.c
    ../src/poly/mvfactor.c
    ../src/poly/mvfactor3.c
    ../src/poly/qa.c
    ../src/poly/qaupoly.c
    ../src/poly/qafactor.c
    ../src/poly/ratcanon.c
    ../src/poly/ratfun.c
    ../src/poly/rootofunity.c
    ../src/poly/squarefreeq.c
    ../src/poly/exponent.c
    ../src/poly/facpoly_list.c
    ../src/poly/expsplit.c
    ../src/poly/irrpolyq.c
    ../src/poly/gbmod.c
    ../src/poly/gb_flint.c
    ../src/poly/gb_ratfun.c
    ../src/poly/gb_f4.c
    ../src/poly/gb_f5.c
    ../src/poly/gb_dense.c
    ../src/poly/gb_gf2.c
    ../src/poly/gb_prof.c
    ../src/poly/gb_fglm_sparse.c
    ../src/poly/groebner.c
    ../src/poly/groebnerbasis.c
    ../src/poly/groebnerwalk.c
    ../src/poly/eliminate.c
    ../src/sym_intern.c
    ../src/sym_names.c
    ../src/version.c
    ../src/repl_hooks.c
    ../src/dialog.c
    ../src/options.c
    ../src/options_builtin.c
    ../src/calculus/integrate.c
    ../src/calculus/integrate_interp.c
    ../src/calculus/integrate_unknown.c
    ../src/calculus/integrate_derivdivides.c
    ../src/calculus/integrate_linrad.c
    ../src/calculus/integrate_quadrad.c
    ../src/calculus/integrate_linratiorad.c
    ../src/calculus/integrate_chebychev.c
    ../src/calculus/integrate_fresnel.c
    ../src/calculus/integrate_gaussian.c
    ../src/calculus/integrate_gammapower.c
    ../src/calculus/integrate_jeffrey.c
    ../src/calculus/integrate_linarg.c
    ../src/calculus/integrate_logbyparts.c
    ../src/calculus/integrate_newton_leibniz.c
    ../src/calculus/integrate_symmetry.c
    ../src/calculus/integrate_logsubst.c
    ../src/calculus/integrate_glasser.c
    ../src/calculus/integrate_piecewise.c
    ../src/calculus/integrate_beta.c
    ../src/calculus/integrate_line.c
    ../src/calculus/integrate_residue.c
    ../src/calculus/integrate_dirac.c
    ../src/calculus/integrate_diffunderint.c
    ../src/calculus/integrate_ramanujan.c
    ../src/calculus/integrate_intrep.c
    ../src/calculus/integrate_converge.c
    ../src/calculus/integrate_series.c
    ../src/calculus/integrate_king.c
    ../src/calculus/integrate_feynparam.c
    ../src/calculus/integrate_sample.c
    ../src/calculus/integrate_elliptic.c
    ../src/calculus/laplace.c
    ../src/calculus/intrat.c
    ../src/calculus/intrat_subres.c
    ../src/calculus/intrat_alg.c
    ../src/calculus/integrate_risch_transcendental.c
    ../src/calculus/risch_util.c
    ../src/calculus/risch_logkernel.c
    ../src/calculus/integrate_risch_rde.c
    ../src/calculus/risch_tower.c
    ../src/calculus/risch_field_integrate.c
    ../src/calculus/risch_singleext.c
    ../src/calculus/risch_trig_frontend.c
    ../src/calculus/risch_special.c
    ../src/calculus/cherry_driver.c
    ../src/calculus/cherry_ei.c
    ../src/calculus/cherry_li.c
    ../src/calculus/cherry_dilog.c
    ../src/calculus/cherry_dilog_exp.c
    ../src/calculus/cherry_polylog_exp.c
    ../src/calculus/knowles_erf.c
    ../src/calculus/cherry_sigma_decomp.c
    ../src/calculus/risch_field.c
    ../src/calculus/risch_canonical.c
    ../src/calculus/risch_structure.c
    ../src/calculus/risch_hypertangent.c
    ../src/calculus/risch_coupled.c
    ../src/calculus/risch_hermite.c
    ../src/calculus/risch_verbose.c
    ../src/calculus/intsimp.c
    ../src/calculus/dsolve.c
    ../src/calculus/dsolve_common.c
    ../src/calculus/dsolve_factorable.c
    ../src/calculus/dsolve_nth_algebraic.c
    ../src/calculus/dsolve_quadrature.c
    ../src/calculus/dsolve_linear1.c
    ../src/calculus/dsolve_bernoulli.c
    ../src/calculus/dsolve_homogeneous.c
    ../src/calculus/dsolve_separable.c
    ../src/calculus/dsolve_exact.c
    ../src/calculus/dsolve_clairaut.c
    ../src/calculus/dsolve_lagrange.c
    ../src/calculus/dsolve_undetcoeff.c
    ../src/calculus/dsolve_constcoeff.c
    ../src/calculus/dsolve_euler.c
    ../src/calculus/dsolve_exactode.c
    ../src/calculus/dsolve_specialform.c
    ../src/calculus/dsolve_reduce_order.c
    ../src/calculus/dsolve_lower_reduce.c
    ../src/calculus/dsolve_symsquare.c
    ../src/calculus/dsolve_fos.c
    ../src/calculus/dsolve_riccati.c
    ../src/calculus/dsolve_chini.c
    ../src/calculus/dsolve_abel.c
    ../src/calculus/dsolve_abel_air.c
    ../src/calculus/dsolve_polyshift.c
    ../src/calculus/dsolve_lincoeff.c
    ../src/calculus/dsolve_almostlinear.c
    ../src/calculus/dsolve_sepreduced.c
    ../src/calculus/dsolve_linearizable.c
    ../src/calculus/dsolve_lie.c
    ../src/calculus/dsolve_lie2.c
    ../src/calculus/dsolve_ifactor.c
    ../src/calculus/dsolve_changevar.c
    ../src/calculus/dsolve_solvefor.c
    ../src/calculus/dsolve_inverse.c
    ../src/calculus/dsolve_knownsol.c
    ../src/calculus/dsolve_tangentline.c
    ../src/calculus/dsolve_ratsubst.c
    ../src/calculus/dsolve_homogeneous_g.c
    ../src/calculus/dsolve_paramquad.c
    ../src/calculus/dsolve_scaling2.c
    ../src/calculus/dsolve_ratsol2.c
    ../src/calculus/dsolve_nonhomog_vop.c
    ../src/calculus/dsolve_piecewise.c
    ../src/calculus/dsolve_autonomous.c
    ../src/calculus/dsolve_liouville.c
    ../src/calculus/dsolve_pde1.c
    ../src/calculus/dsolve_pde2.c
    ../src/calculus/dsolve_pdequasi.c
    ../src/calculus/dsolve_pdeclairaut.c
    ../src/calculus/dsolve_pdecharpit.c
    ../src/calculus/dsolve_pdesep.c
    ../src/calculus/dsolve_pdeclassify.c
    ../src/calculus/dsolve_wave.c
    ../src/calculus/dsolve_heat.c
    ../src/calculus/dsolve_pde_ivp.c
    ../src/calculus/dsolve_pde_char_n.c
    ../src/calculus/dsolve_pde_firstint.c
    ../src/calculus/dsolve_pde_cauchy.c
    ../src/calculus/dsolve_decouple.c
    ../src/calculus/dsolve_triangular.c
    ../src/calculus/dsolve_sys_reduce.c
    ../src/calculus/dsolve_linsys.c
    ../src/calculus/dsolve_linsys_varcoeff.c
    ../src/calculus/dsolve_linsys_commutative.c
    ../src/calculus/dsolve_autosys.c
    ../src/calculus/dsolve_eigenvalue.c
    ../src/calculus/dsolve_normalform.c
    ../src/calculus/dsolve_frobenius.c
    ../src/calculus/dsolve_genairy.c
    ../src/calculus/dsolve_kovacic.c
    ../src/calculus/dsolve_operator_factor.c
    ../src/sum/sum.c
    ../src/sum/sum_util.c
    ../src/sum/sum_converge.c
    ../src/sum/sum_conv_scale.c
    ../src/sum/sum_conv_cond.c
    ../src/sum/sum_convergence.c
    ../src/sum/sum_conv_methods.c
    ../src/sum/sum_conv_osc.c
    ../src/sum/sum_polynomial.c
    ../src/sum/sum_geometric.c
    ../src/sum/sum_gosper.c
    ../src/sum/sum_hypergeometric.c
    ../src/sum/sum_rational.c
    ../src/sum/sum_euler.c
    ../src/sum/sum_euler_nonlinear.c
    ../src/sum/sum_dirichlet.c
    ../src/sum/sum_zetaseries.c
    ../src/sum/sum_alternating.c
    ../src/sum/sum_trigonometric.c
    ../src/sum/sum_logzeta.c
    ../src/sum/sum_lambert.c
    ../src/sum/sum_logrational.c
    ../src/sum/sum_hurwitz.c
    ../src/sum/sum_bilateral.c
    ../src/sum/sum_periodic.c
    ../src/sum/sum_tidy.c
    ../src/sum/sum_zeilberger.c
    ../src/product/product.c
    ../src/product/product_util.c
    ../src/product/product_telescoping.c
    ../src/product/product_rational.c
    ../src/product/product_geometric.c
    ../src/product/product_qproduct.c
    ../src/product/product_special.c
    ../src/product/product_infinite.c
    ../src/product/product_cantor.c
    ../src/product/product_viete.c
    ../src/product/product_eulerprime.c
    ../src/product/product_rational_infinite.c
    ../src/product/product_besselzero.c
    ../src/product/product_logsum.c
    ../src/product/product_finite.c
    ../src/root.c
    ../src/root_numeric.c
    ../src/root_trans.c
    ../src/radicals.c
    ../src/poly/poly_eval_mpfr.c
    ../src/solve/solve.c
    ../src/solve/roots.c
    ../src/solve/solvealways.c
    ../src/solve/reduce.c
    ../src/solve/reduce_opts.c
    ../src/solve/reduce_form.c
    ../src/solve/reduce_atom.c
    ../src/solve/reduce_eq.c
    ../src/solve/reduce_real_util.c
    ../src/solve/reduce_univar.c
    ../src/solve/reduce_cxbool.c
    ../src/solve/reduce_cxmixed.c
    ../src/solve/reduce_fm.c
    ../src/solve/reduce_int.c
    ../src/solve/reduce_sys.c
    ../src/solve/reduce_cad.c
    ../src/solve/reduce_sos.c
    ../src/solve/reduce_algfiber.c
    ../src/solve/reduce_realfn.c
    ../src/solve/reduce_realdiag.c
    ../src/solve/reduce_qe.c
    ../src/solve/reduce_zerodim.c
    ../src/solve/reduce_ineq.c
    ../src/solve/reduce_realparam.c
    ../src/solve/reduce_logsum.c
    ../src/solve/reduce_companions.c
    ../src/solve/reduce_trigregion.c
    ../src/numerical_roots/findroot.c
    ../src/numerical_calculus/findmin.c
    ../src/numerical_calculus/findmin_common.c
    ../src/numerical_calculus/findmin_nm_common.c
    ../src/numerical_calculus/findmin_bfgs.c
    ../src/numerical_calculus/findmin_cg.c
    ../src/numerical_calculus/findmin_newton.c
    ../src/numerical_calculus/findmin_lbfgsb.c
    ../src/numerical_calculus/findmin_tnc.c
    ../src/numerical_calculus/findmin_trust.c
    ../src/numerical_calculus/findmin_slsqp.c
    ../src/numerical_calculus/findmin_minimax.c
    ../src/numerical_calculus/findmin_powell.c
    ../src/numerical_calculus/findmin_neldermead.c
    ../src/numerical_calculus/findmin_cobyla.c
    ../src/numerical_calculus/findmin_cobyqa.c
    ../src/numerical_calculus/findmin_penalty.c
    ../src/numerical_calculus/findmin_driver.c
    ../src/numerical_calculus/findmin_argvalue.c
    ../src/numerical_calculus/nm_de.c
    ../src/numerical_calculus/nm_neldermead.c
    ../src/numerical_calculus/nm_randomsearch.c
    ../src/numerical_calculus/nm_sa.c
    ../src/numerical_calculus/nm_dual_annealing.c
    ../src/numerical_calculus/nm_shgo.c
    ../src/numerical_calculus/nm_direct.c
    ../src/numerical_calculus/nm_basin_hopping.c
    ../src/numerical_calculus/nm_driver.c
    ../src/poly/solvepoly.c
    ../src/solve/solvelinsys.c
    ../src/solve/solvenlsys.c
    ../src/solve/solverad.c
    ../src/solve/solveinv.c
    ../src/solve/solve_explog.c
    ../src/solve/solve_canon.c
    ../src/solve/solve_surd.c
    ../src/solve/solve_intfam.c
    ../src/solve/solvetrig.c
    ../src/solve/solvetrigpair.c
    ../src/solve/solvemod.c
    ../src/solve/solveint.c
    ../src/solve/solve_common.c
    ../src/solve/solveint_leaf.c
    ../src/solve/solveint_mitm.c
    ../src/solve/solveint_reciprocal.c
    ../src/solve/solveint_bilinear.c
    ../src/solve/solveint_pell.c
    ../src/solve/solveint_genpell.c
    ../src/solve/solveint_linear.c
    ../src/solve/solveint_pte.c
    ../src/solve/solveint_mordell.c
    ../src/solve/solveint_powersum_div.c
    ../src/solve/solveint_conic.c
    ../src/solve/solveint_ternary.c
    ../src/solve/solveint_ternary_general.c
    ../src/solve/solveint_pythag.c
    ../src/solve/solveint_bqf_parametric.c
    ../src/solve/solveint_rn.c
    ../src/solve/solveint_cubes.c
    ../src/solve/solveint_frye.c
    ../src/solve/solveint_exp.c
    ../src/solve/solveint_powerleaf.c
    ../src/solve/solvethue.c
    ../src/solve/solveint_thue.c
    ../src/zero_test.c
    ../src/zero_test_generic.c
    ../src/zero_test_distrib.c
    ../src/numeric_complex.c
    ../src/flint_num_bridge.c
    ../src/nc_accuracy.c
    ../src/numerical_calculus/quadrature.c
    ../src/numerical_calculus/seqaccel.c
    ../src/numerical_calculus/dequad.c
    ../src/numerical_calculus/nresidue.c
    ../src/numerical_calculus/gaussquad.c
    ../src/numerical_calculus/funcinterp.c
    ../src/numerical_calculus/nderiv.c
    ../src/numerical_calculus/nseries.c
    ../src/numerical_calculus/nlimit.c
    ../src/numerical_calculus/nsum.c
    ../src/numerical_calculus/nsum_blocks.c
    ../src/numerical_calculus/nc_phase.c
    ../src/numerical_calculus/nprod.c
    ../src/numerical_calculus/gkadapt.c
    ../src/numerical_calculus/denint.c
    ../src/numerical_calculus/oscint.c
    ../src/numerical_calculus/oscde.c
    ../src/numerical_calculus/mcint.c
    ../src/numerical_calculus/cubature.c
    ../src/numerical_calculus/ncrule.c
    ../src/numerical_calculus/levincoll.c
    ../src/numerical_calculus/nint.c
    ../src/numerical_calculus/nint_contour.c
    ../src/numerical_calculus/nint_finite.c
    ../src/numerical_calculus/nint_finite_mp.c
    ../src/numerical_calculus/nint_infinite.c
    ../src/numerical_calculus/nint_multi.c
    ../src/numerical_calculus/nint_nest.c
    ../src/numerical_calculus/nint_options.c
    ../src/numerical_calculus/nint_preproc.c
    ../src/numerical_calculus/nint_region.c
    ../src/numerical_calculus/nint_result.c
    ../src/numerical_calculus/nint_rules.c
    ../src/numerical_calculus/nrule.c
    ../src/numerical_calculus/nint_sample.c
    ../src/numerical_calculus/ndsolve.c
    ../src/numerical_calculus/ndsolve_common.c
    ../src/numerical_calculus/ndsolve_euler.c
    ../src/numerical_calculus/ndsolve_rk.c
    ../src/numerical_calculus/ndsolve_rk_tableau.c
    ../src/numerical_calculus/ndsolve_rk_extrap.c
    ../src/numerical_calculus/ndsolve_rk_geom.c
    ../src/numerical_calculus/ndsolve_implicit.c
    ../src/numerical_calculus/ndsolve_adams.c
    ../src/numerical_calculus/ndsolve_mpfr.c
    ../src/numerical_calculus/ndsolve_mpfr_ctx.c
    ../src/numerical_calculus/ndsolve_mpfr_adams.c
    ../src/numerical_calculus/ndsolve_mpfr_sprk.c
    ../src/numerical_calculus/ndsolve_mpfr_erk.c
    ../src/numerical_calculus/ndsolve_mpfr_extrap.c
    ../src/numerical_calculus/ndsolve_mpfr_irk.c
    ../src/numerical_calculus/ndsolve_taylor.c
    ../src/numerical_calculus/ndsolve_mol.c
    ../src/numerical_calculus/ndsolve_molvec.c
    ../src/numerical_calculus/fem.c
    ../src/numerical_calculus/fem_mesh.c
    ../src/numerical_calculus/fem_chol.c
    ../src/numerical_calculus/fem1d.c
    ../src/numerical_calculus/fem_time.c
    ../src/numerical_calculus/ndsolve_stencil.c
    ../src/numerical_calculus/ndsolve_operator.c
    ../src/numerical_calculus/ndsolve_compile.c
    ../src/numerical_calculus/ndsolve_events.c
    ../src/numerical_calculus/ndsolve_discont.c
    ../src/numerical_calculus/ndsolve_dae.c
    ../src/numerical_calculus/ndsolve_delay.c
    ../src/numerical_calculus/ndsolve_bvp.c
    ../src/numerical_calculus/ndsolve_stiff_la.c
    ../src/numerical_calculus/ndsolve_stiff_driver.c
    ../src/numerical_calculus/ndsolve_irk.c
    ../src/numerical_calculus/ndsolve_irk_coeffs.c
    ../src/numerical_calculus/ndsolve_bdf.c
    ../src/numerical_calculus/ndsolve_linimp.c
    ../src/numerical_calculus/ndsolve_cvode.c
    ../src/compile/compile.c
    ../src/compile/compile_ndtables.c
    ../src/compile/compile_ndfnv.c
    ../src/compile/compile_mgd.c
    ../src/compile/compile_mgd_special.c
    ../src/compile/compile_assoc.c
    ../src/compile/compile_interp.c
    ../src/compile/compile_llist.c
    ../src/compile/compile_llist_vm.c
    ../src/compile/compile_pvec.c
    ../src/compile/compile_pvec_vm.c
    ../src/compile/handle_ops.c
    ../src/compile/compile_vm.c
    ../src/compile/compile_infer.c
    ../src/compile/compile_emit_arith.c
    ../src/compile/compile_emit_mathfn.c
    ../src/compile/compile_emit_int.c
    ../src/compile/compile_emit_array.c
    ../src/compile/compile_emit_logic.c
    ../src/compile/compile_emit_ctrl.c
    ../src/compile/compile_locals.c
    ../src/compile/jit.c
    ../src/compile/compile_emit_iter.c
    ../src/compile/optimize.c
    ../src/compile/disasm.c
    ../src/compile/compiled_function.c
    ../src/compile/autocompile.c
    ../src/numerical_roots/nroots.c
    ../src/numerical_roots/nroots_aberth.c
    ../src/numerical_roots/nroots_jt.c
    ../src/numerical_roots/nroots_adaptive.c
    ../src/numerical_roots/nsolve.c
    ../src/numerical_roots/nsolve_system.c
    ../src/numerical_roots/nsolve_polyhedral.c
    ../src/numerical_roots/nsolve_bnp.c
    ../src/numerical_roots/nsolve_constraints.c
    ../src/numerical_roots/nsolve_trans.c
    ../src/graphics/graphics_init.c
    ../src/graphics/graphics_json.c
    ../src/graphics/graphics_export.c
    ../src/graphics/sampling.c
    ../src/graphics/plot_common.c
    ../src/graphics/graphics_options.c
    ../src/graphics/graphics_layout.c
    ../src/graphics/plot.c
    ../src/graphics/plot3d.c
    ../src/graphics/plotrange.c
    ../src/graphics/plotrange_features.c
    ../src/graphics/plotrange_features2d.c
    ../src/graphics/plotrange_asymptotic.c
    ../src/graphics/plotrange_curves.c
    ../src/graphics/plotrange_fields.c
    ../src/graphics/plotrange_discrete.c
    ../src/graphics/plotrange_complex.c
    ../src/graphics/plotrange_3d.c
    ../src/graphics/implicit3d.c
    ../src/graphics/parametricplot.c
    ../src/graphics/parametricplot3d.c
    ../src/graphics/contourplot.c
    ../src/graphics/densityplot.c
    ../src/graphics/arrayplot.c
    ../src/graphics/complexplot.c
    ../src/graphics/streamplot.c
    ../src/graphics/vectorplot.c
    ../src/graphics/polarplot.c
    ../src/graphics/barchart.c
    ../src/graphics/animate.c
    ../src/graphics/manipulate.c
    ../src/graphics/listplot.c
    ../src/graphics/show.c
    ../src/graph/graph.c
    ../src/graph/graph_util.c
    ../src/graph/graph_edgearg.c
    ../src/graph/construct.c
    ../src/graph/graphq.c
    ../src/graph/vertexlist.c
    ../src/graph/edgelist.c
    ../src/graph/counts.c
    ../src/graph/adjlist.c
    ../src/graph/degree.c
    ../src/graph/directedq.c
    ../src/graph/adjmat.c
    ../src/graph/incmat.c
    ../src/graph/adjgraph.c
    ../src/graph/generators.c
    ../src/graph/shortestpath.c
    ../src/graph/components.c
    ../src/graph/spanningtree.c
    ../src/graph/connectivity.c
    ../src/graph/graphplot.c
    ../src/graph/glayout.c
    ../src/graph/vertexcoloring.c
    ../src/graph/edgeweight.c
    ../src/graph/wtadjmat.c
    ../src/graph/graphprops.c
    ../src/graph/membership.c
    ../src/graph/acyclic.c
    ../src/graph/gops_common.c
    ../src/graph/gops_edit.c
    ../src/graph/gops_transform.c
    ../src/graph/gops_setops.c
    ../src/graph/gops_preds.c
    ../src/graph/gops_cycles.c
    ../src/graph/gops_init.c
    ../src/graph/gmet_core.c
    ../src/graph/gmet_distance.c
    ../src/graph/gmet_centrality.c
    ../src/graph/gmet_spectral.c
    ../src/graph/gmet_cluster.c
    ../src/graph/gmet_generators.c
    ../src/graph/gmet_init.c
    ../src/graph/hyp_util.c
    ../src/graph/hyp_ops.c
    ../src/graph/hyp_random.c
    ../src/graph/hyp_transversal.c
    ../src/graph/hyp_init.c
    ../src/graph/hyp_plot.c
    ../src/graph/galg_common.c
    ../src/graph/galg_init.c
    ../src/graph/galg_flow.c
    ../src/graph/galg_matching.c
    ../src/graph/galg_mis.c
    ../src/graph/galg_clique.c
    ../src/graph/galg_hamilton.c
    ../src/graph/galg_planar.c
    ../src/graph/galg_iso.c
    ../src/graph/galg_isoheads.c
)

# render.c / render3d.c / label_font.c need a live Raylib + display; only
# compiled into COMMON_SRC when USE_GRAPHICS actually resolved to ON above.
if(USE_GRAPHICS)
    list(APPEND COMMON_SRC
        ../src/graphics/render.c
        ../src/graphics/render3d.c
        ../src/graphics/label_font.c
        ../src/graphics/gl_probe.c
    )
endif()

# Compile the shared kernel sources ONCE into an OBJECT library, then splice the
# same objects into every test executable via $<TARGET_OBJECTS:mathilda_common>.
# This replaces the previous pattern of recompiling all of COMMON_SRC (450+
# files) separately for each of the ~390 test targets — which duplicated the
# entire compiled codebase per target (multiple GB of build output, and a full
# recompile of the world on every edit).  An OBJECT library keeps the exact link
# semantics of the old `${COMMON_SRC}` inlining (objects are placed on each
# executable's link line ahead of the global libraries), so there is no
# link-order change on any platform; it inherits all the directory-scope
# include_directories() and add_compile_definitions() set above.
# src/signal/ (signal processing) is globbed rather than listed: the subsystem
# grows one translation unit per head, and a file left off a hand list links
# in the binary (the makefile globs) but not in the suites.
file(GLOB _mathilda_signal_src ${CMAKE_CURRENT_SOURCE_DIR}/../src/signal/*.c)
list(APPEND COMMON_SRC ${_mathilda_signal_src})
# src/sciio/ (scientific array formats for Import/Export) is globbed too.
file(GLOB _mathilda_sciio_src ${CMAKE_CURRENT_SOURCE_DIR}/../src/sciio/*.c)
list(APPEND COMMON_SRC ${_mathilda_sciio_src})
add_library(mathilda_common OBJECT ${COMMON_SRC})

# ...and link those objects ONCE, into a shared library the suites load,
# instead of splicing all of them into every executable.  Spliced, each of the
# ~730 test binaries carried the whole kernel (~19 MB apiece): ~14 GB per build
# tree, which is what filled the disk once a few agent worktrees each had one.
# The swap is made centrally at the end of this file (see "Link the suites
# against mathilda_testlib"), so the add_executable() calls below still name
# $<TARGET_OBJECTS:mathilda_common> and nothing about their sources changes.
# PIC is required for a shared object on Linux; -fno-semantic-interposition
# lets GCC keep calls inside the library direct (no PLT/GOT detour), so the
# interpreter's hot paths pay essentially nothing for it.
set_target_properties(mathilda_common PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(CMAKE_C_COMPILER_ID STREQUAL "GNU")
    target_compile_options(mathilda_common PRIVATE -fno-semantic-interposition)
endif()
add_library(mathilda_testlib SHARED $<TARGET_OBJECTS:mathilda_common>)

add_executable(expr_tests test_expr.c test_part.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expr_tests PRIVATE ../src)

add_executable(parse_tests test_parse.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parse_tests PRIVATE ../src)

add_executable(eval_tests test_eval.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eval_tests PRIVATE ../src)

add_executable(core_algebra_tests test_core_algebra.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(core_algebra_tests PRIVATE ../src)
add_test(NAME core_algebra_tests COMMAND core_algebra_tests)

add_executable(trace_tests test_trace.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trace_tests PRIVATE ../src)

add_executable(match_tests test_match.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(match_tests PRIVATE ../src)

add_executable(match_extensive_tests test_match_extensive.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(match_extensive_tests PRIVATE ../src)

add_executable(repeated_tests test_repeated.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(repeated_tests PRIVATE ../src)

add_executable(symtab_tests test_symtab.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(symtab_tests PRIVATE ../src)

if(UP_VALUES)
    add_executable(upvalues_tests test_upvalues.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(upvalues_tests PRIVATE ../src)
    add_test(NAME upvalues_tests COMMAND upvalues_tests)
endif()

add_executable(regression_tests test_regression.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(regression_tests PRIVATE ../src)

add_executable(comparisons_tests test_comparisons.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(comparisons_tests PRIVATE ../src)

add_executable(alg_curves_local_tests test_alg_curves_local.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_local_tests m)
target_include_directories(alg_curves_local_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_local_tests COMMAND alg_curves_local_tests)

add_executable(alg_curves_ff_tests test_alg_curves_ff.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_ff_tests m)
target_include_directories(alg_curves_ff_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_ff_tests COMMAND alg_curves_ff_tests)
add_executable(alg_curves_modp_tests test_alg_curves_modp.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_modp_tests m)
target_include_directories(alg_curves_modp_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_modp_tests COMMAND alg_curves_modp_tests)
add_executable(alg_curves_tuitman_tests test_alg_curves_tuitman.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_tuitman_tests m)
target_include_directories(alg_curves_tuitman_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_tuitman_tests COMMAND alg_curves_tuitman_tests)
add_executable(alg_curves_nf_tests test_alg_curves_nf.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_nf_tests m)
target_include_directories(alg_curves_nf_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_nf_tests COMMAND alg_curves_nf_tests)

add_executable(alg_curves_forms_tests test_alg_curves_forms.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_forms_tests m)
target_include_directories(alg_curves_forms_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_forms_tests COMMAND alg_curves_forms_tests)

add_executable(alg_curves_riemann_tests test_alg_curves_riemann.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_riemann_tests m)
target_include_directories(alg_curves_riemann_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_riemann_tests COMMAND alg_curves_riemann_tests)

add_executable(alg_curves_object_tests test_alg_curves_object.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(alg_curves_object_tests m)
target_include_directories(alg_curves_object_tests PRIVATE ../src ../src/alg_curves)
add_test(NAME alg_curves_object_tests COMMAND alg_curves_object_tests)

add_executable(graph_tests test_graph.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graph_tests m)
target_include_directories(graph_tests PRIVATE ../src ../src/graph)
add_test(NAME graph_tests COMMAND graph_tests)

add_executable(graph_ops_tests test_graph_ops.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graph_ops_tests m)
target_include_directories(graph_ops_tests PRIVATE ../src ../src/graph)
add_test(NAME graph_ops_tests COMMAND graph_ops_tests)
add_executable(graph_metrics_tests test_graph_metrics.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graph_metrics_tests m)
target_include_directories(graph_metrics_tests PRIVATE ../src ../src/graph)
add_test(NAME graph_metrics_tests COMMAND graph_metrics_tests)
add_executable(graphplot_tests test_graphplot.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graphplot_tests m)
target_include_directories(graphplot_tests PRIVATE ../src ../src/graph ../src/graphics)
add_test(NAME graphplot_tests COMMAND graphplot_tests)
add_executable(hypergraph_tests test_hypergraph.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(hypergraph_tests m)
target_include_directories(hypergraph_tests PRIVATE ../src ../src/graph)
add_test(NAME hypergraph_tests COMMAND hypergraph_tests)
add_executable(graph_algos_tests test_graph_algos.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graph_algos_tests m)
target_include_directories(graph_algos_tests PRIVATE ../src ../src/graph)
add_test(NAME graph_algos_tests COMMAND graph_algos_tests)

# RG-2: the vertex-colouring guard rows take 1-2 minutes by design (they have to
# actually spend FVC_MAX_STEPS to prove the head refuses instead of guessing).
# EXCLUDE_FROM_ALL and no add_test(): `make` skips it, ctest skips it, and it is
# run deliberately with `make graph_slow_tests && ./graph_slow_tests`.
add_executable(graph_slow_tests EXCLUDE_FROM_ALL
               test_graph_slow.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graph_slow_tests m)
target_include_directories(graph_slow_tests PRIVATE ../src ../src/graph)

add_executable(zero_test_tests test_zero_test.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(zero_test_tests m)
target_include_directories(zero_test_tests PRIVATE ../src)
target_compile_definitions(zero_test_tests PRIVATE
    MATHILDA_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")
add_test(NAME zero_test_tests COMMAND zero_test_tests)

add_executable(geometry_tests test_geometry.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(geometry_tests m)
target_include_directories(geometry_tests PRIVATE ../src)
add_test(NAME geometry_tests COMMAND geometry_tests)

add_executable(trigexp_zero_tests test_trigexp_zero.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(trigexp_zero_tests m)
target_include_directories(trigexp_zero_tests PRIVATE ../src)
add_test(NAME trigexp_zero_tests COMMAND trigexp_zero_tests)

add_executable(trig_multiangle_tests test_trig_multiangle.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(trig_multiangle_tests m)
target_include_directories(trig_multiangle_tests PRIVATE ../src)
add_test(NAME trig_multiangle_tests COMMAND trig_multiangle_tests)

add_executable(rootreduce_tests test_rootreduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rootreduce_tests PRIVATE ../src)
add_test(NAME rootreduce_tests COMMAND rootreduce_tests)

add_executable(rootapproximant_tests test_rootapproximant.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rootapproximant_tests PRIVATE ../src)
add_test(NAME rootapproximant_tests COMMAND rootapproximant_tests)

add_executable(refine_tests test_refine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(refine_tests PRIVATE ../src)
add_test(NAME refine_tests COMMAND refine_tests)

# MemoryInUse / MaxMemoryUsed. Values are machine-dependent, so the suite asserts
# relations (positive, peak >= current, responds to allocation) rather than numbers.
add_executable(meminfo_tests test_meminfo.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(meminfo_tests PRIVATE ../src)
add_test(NAME meminfo_tests COMMAND meminfo_tests)
# The Image representation and its accessors. Every row that touches dimensions uses a
# NON-SQUARE image, because ImageDimensions is {width, height} while ImageData is
# height x width and a square image cannot tell the two apart.
add_executable(image_tests test_image.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(image_tests PRIVATE ../src)
add_test(NAME image_tests COMMAND image_tests)

# ONLY WHEN FLINT IS ON. The comment above says this binary "skips itself at runtime", but it cannot
# get that far: flint_cyclotomic_gcd and its neighbours are defined inside `#ifdef USE_FLINT`, so in a
# no-FLINT configuration the target fails to LINK and takes `make` in this directory down with it --
# a suite that cannot be built is worse than a test that is skipped.
if(USE_FLINT)
    add_executable(flint_bridge_tests test_flint_bridge.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(flint_bridge_tests PRIVATE ../src)
    add_test(NAME flint_bridge_tests COMMAND flint_bridge_tests)
endif()

add_executable(list_tests test_list.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(list_tests PRIVATE ../src)

# Regression pins for FindClusters' one-dimensional answers, held separately from
# test_list.c because they exist to guard a specific refactor: eight of the ten
# methods are 1-D by algorithm, and giving them n dimensions means changing the
# distance, the length scale and the assignment contract that the working 1-D
# paths share.
add_executable(findclusters_scalar_pin_tests test_findclusters_scalar_pin.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findclusters_scalar_pin_tests PRIVATE ../src)
add_test(NAME findclusters_scalar_pin_tests COMMAND findclusters_scalar_pin_tests)

# DistanceFunction selects a metric rather than being validated and discarded.
add_executable(findclusters_distance_tests test_findclusters_distance.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findclusters_distance_tests PRIVATE ../src)
add_test(NAME findclusters_distance_tests COMMAND findclusters_distance_tests)

# Methods ported to work on vectors. Grows one method at a time; also asserts that
# the unported ones still decline, so progress is visible in the diff.
add_executable(findclusters_ndim_tests test_findclusters_ndim.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findclusters_ndim_tests PRIVATE ../src)
add_test(NAME findclusters_ndim_tests COMMAND findclusters_ndim_tests)

add_executable(ml_pca_tests test_ml_pca.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ml_pca_tests PRIVATE ../src)
add_test(NAME ml_pca_tests COMMAND ml_pca_tests)

add_executable(ml_predict_tests test_ml_predict.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ml_predict_tests PRIVATE ../src)
add_test(NAME ml_predict_tests COMMAND ml_predict_tests)

add_executable(ml_dist_tests test_ml_dist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ml_dist_tests PRIVATE ../src)
add_test(NAME ml_dist_tests COMMAND ml_dist_tests)

add_executable(ml_classify_tests test_ml_classify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ml_classify_tests PRIVATE ../src)
add_test(NAME ml_classify_tests COMMAND ml_classify_tests)

add_executable(intersection_tests test_intersection.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(intersection_tests PRIVATE ../src)
add_test(NAME intersection_tests COMMAND intersection_tests)

add_executable(fourier_tests test_fourier.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fourier_tests PRIVATE ../src)
add_test(NAME fourier_tests COMMAND fourier_tests)

add_executable(convolutions_tests test_convolutions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(convolutions_tests PRIVATE ../src)
add_test(NAME convolutions_tests COMMAND convolutions_tests)

# Scientific array I/O (src/sciio/): HDF5, netCDF, GRIB, Parquet, Matrix
# Market round trips, interop-independent; checks for a library not built are
# skipped inside the suite.
add_executable(sciio_tests test_sciio.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sciio_tests PRIVATE ../src)
add_test(NAME sciio_tests COMMAND sciio_tests)
# Hostile and edge-case input for the same formats: corrupt and lying files,
# decompression bombs, narrowing exports that cannot be exact. Library-backed
# cases are skipped inside the suite when the library was not built.
add_executable(sciio_adversarial_tests test_sciio_adversarial.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sciio_adversarial_tests PRIVATE ../src)
add_test(NAME sciio_adversarial_tests COMMAND sciio_adversarial_tests)

# The MX binary expression format (src/sciio/mx_*.c): round trips, golden
# files, DumpSave / Get; and damaged or hostile input.
add_executable(mx_tests test_mx.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mx_tests PRIVATE ../src)
target_compile_definitions(mx_tests PRIVATE MX_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data/mx")
add_test(NAME mx_tests COMMAND mx_tests)
add_executable(mx_adversarial_tests test_mx_adversarial.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mx_adversarial_tests PRIVATE ../src)
add_test(NAME mx_adversarial_tests COMMAND mx_adversarial_tests)

# Signal processing (src/signal/): one suite per phase; values from scipy.
add_executable(signal_core_tests test_signal_core.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_core_tests PRIVATE ../src)
add_test(NAME signal_core_tests COMMAND signal_core_tests)
add_executable(signal_filter_tests test_signal_filter.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_filter_tests PRIVATE ../src)
add_test(NAME signal_filter_tests COMMAND signal_filter_tests)
add_executable(signal_resample_tests test_signal_resample.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_resample_tests PRIVATE ../src)
add_test(NAME signal_resample_tests COMMAND signal_resample_tests)
add_executable(signal_spectral_tests test_signal_spectral.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_spectral_tests PRIVATE ../src)
add_test(NAME signal_spectral_tests COMMAND signal_spectral_tests)
add_executable(signal_windows_tests test_signal_windows.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_windows_tests PRIVATE ../src)
add_test(NAME signal_windows_tests COMMAND signal_windows_tests)
add_executable(signal_psd_tests test_signal_psd.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_psd_tests PRIVATE ../src)
add_test(NAME signal_psd_tests COMMAND signal_psd_tests)
add_executable(signal_peaks_tests test_signal_peaks.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_peaks_tests PRIVATE ../src)
add_test(NAME signal_peaks_tests COMMAND signal_peaks_tests)
add_executable(signal_lti_tests test_signal_lti.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_lti_tests PRIVATE ../src)
add_test(NAME signal_lti_tests COMMAND signal_lti_tests)
add_executable(signal_iirdesign_tests test_signal_iirdesign.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_iirdesign_tests PRIVATE ../src)
add_test(NAME signal_iirdesign_tests COMMAND signal_iirdesign_tests)
add_executable(signal_firdesign_tests test_signal_firdesign.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_firdesign_tests PRIVATE ../src)
add_test(NAME signal_firdesign_tests COMMAND signal_firdesign_tests)
add_executable(signal_spectral2_tests test_signal_spectral2.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_spectral2_tests PRIVATE ../src)
add_test(NAME signal_spectral2_tests COMMAND signal_spectral2_tests)
add_executable(signal_sysid_tests test_signal_sysid.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_sysid_tests PRIVATE ../src)
add_test(NAME signal_sysid_tests COMMAND signal_sysid_tests)
add_executable(signal_spline_tests test_signal_spline.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(signal_spline_tests PRIVATE ../src)
add_test(NAME signal_spline_tests COMMAND signal_spline_tests)

add_executable(correlations_tests test_correlations.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(correlations_tests PRIVATE ../src)
add_test(NAME correlations_tests COMMAND correlations_tests)

add_executable(complement_tests test_complement.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(complement_tests PRIVATE ../src)
add_test(NAME complement_tests COMMAND complement_tests)

add_executable(constant_array_tests test_constant_array.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(constant_array_tests PRIVATE ../src)
add_test(NAME constant_array_tests COMMAND constant_array_tests)

add_executable(array_reshape_tests test_array_reshape.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(array_reshape_tests PRIVATE ../src)
add_test(NAME array_reshape_tests COMMAND array_reshape_tests)

add_executable(array_pad_tests test_array_pad.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(array_pad_tests PRIVATE ../src)
add_test(NAME array_pad_tests COMMAND array_pad_tests)

add_executable(unit_vector_tests test_unit_vector.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(unit_vector_tests PRIVATE ../src)
add_test(NAME unit_vector_tests COMMAND unit_vector_tests)

add_executable(vectoranal_tests test_vectoranal.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(vectoranal_tests PRIVATE ../src)
add_test(NAME vectoranal_tests COMMAND vectoranal_tests)

add_executable(array_flatten_tests test_array_flatten.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(array_flatten_tests PRIVATE ../src)
add_test(NAME array_flatten_tests COMMAND array_flatten_tests)

add_executable(flatten_at_tests test_flatten_at.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(flatten_at_tests PRIVATE ../src)
add_test(NAME flatten_at_tests COMMAND flatten_at_tests)

add_executable(firstposition_tests test_firstposition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(firstposition_tests PRIVATE ../src)
add_test(NAME firstposition_tests COMMAND firstposition_tests)

add_executable(rescale_tests test_rescale.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rescale_tests PRIVATE ../src)
add_test(NAME rescale_tests COMMAND rescale_tests)

add_executable(padright_tests test_padright.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(padright_tests PRIVATE ../src)
add_test(NAME padright_tests COMMAND padright_tests)

add_executable(padleft_tests test_padleft.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(padleft_tests PRIVATE ../src)
add_test(NAME padleft_tests COMMAND padleft_tests)

add_executable(divisible_tests test_divisible.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(divisible_tests PRIVATE ../src)
add_test(NAME divisible_tests COMMAND divisible_tests)

add_executable(coprimeq_tests test_coprimeq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(coprimeq_tests PRIVATE ../src)
add_test(NAME coprimeq_tests COMMAND coprimeq_tests)

add_executable(hash_tests test_hash.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hash_tests PRIVATE ../src)
add_test(NAME hash_tests COMMAND hash_tests)

add_executable(exponent_tests test_exponent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(exponent_tests PRIVATE ../src)
add_test(NAME exponent_tests COMMAND exponent_tests)

add_executable(factorlist_tests test_factorlist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factorlist_tests PRIVATE ../src)
add_test(NAME factorlist_tests COMMAND factorlist_tests)

add_executable(factorsquarefreelist_tests test_factorsquarefreelist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factorsquarefreelist_tests PRIVATE ../src)
add_test(NAME factorsquarefreelist_tests COMMAND factorsquarefreelist_tests)

add_executable(divisors_tests test_divisors.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(divisors_tests PRIVATE ../src)
add_test(NAME divisors_tests COMMAND divisors_tests)

add_executable(divisorsigma_tests test_divisorsigma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(divisorsigma_tests PRIVATE ../src)
add_test(NAME divisorsigma_tests COMMAND divisorsigma_tests)

add_executable(divisibility_review_tests test_divisibility_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(divisibility_review_tests PRIVATE ../src)
add_test(NAME divisibility_review_tests COMMAND divisibility_review_tests)

add_executable(congruence_review_tests test_congruence_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(congruence_review_tests PRIVATE ../src)
add_test(NAME congruence_review_tests COMMAND congruence_review_tests)

add_executable(primes_review_tests test_primes_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(primes_review_tests PRIVATE ../src)
add_test(NAME primes_review_tests COMMAND primes_review_tests)

add_executable(factor_digits_review_tests test_factor_digits_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_digits_review_tests PRIVATE ../src)
add_test(NAME factor_digits_review_tests COMMAND factor_digits_review_tests)

add_executable(partitions_review_tests test_partitions_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(partitions_review_tests PRIVATE ../src)
add_test(NAME partitions_review_tests COMMAND partitions_review_tests)

add_executable(analytic_review_tests test_analytic_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(analytic_review_tests PRIVATE ../src)
add_test(NAME analytic_review_tests COMMAND analytic_review_tests)

add_executable(mixed_numericalize_tests test_mixed_numericalize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mixed_numericalize_tests PRIVATE ../src)
add_test(NAME mixed_numericalize_tests COMMAND mixed_numericalize_tests)

add_executable(moebiusmu_tests test_moebiusmu.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(moebiusmu_tests PRIVATE ../src)
add_test(NAME moebiusmu_tests COMMAND moebiusmu_tests)

add_executable(cyclotomic_tests test_cyclotomic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cyclotomic_tests PRIVATE ../src)
add_test(NAME cyclotomic_tests COMMAND cyclotomic_tests)

add_executable(factorinteger_tests test_factorinteger.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factorinteger_tests PRIVATE ../src ../src/numbertheory/factorinteger)
add_test(NAME factorinteger_tests COMMAND factorinteger_tests)

add_executable(liouvillelambda_tests test_liouvillelambda.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(liouvillelambda_tests PRIVATE ../src)
add_test(NAME liouvillelambda_tests COMMAND liouvillelambda_tests)

add_executable(mangoldtlambda_tests test_mangoldtlambda.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mangoldtlambda_tests PRIVATE ../src)
add_test(NAME mangoldtlambda_tests COMMAND mangoldtlambda_tests)

add_executable(primeomega_tests test_primeomega.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(primeomega_tests PRIVATE ../src)
add_test(NAME primeomega_tests COMMAND primeomega_tests)

add_executable(primenu_tests test_primenu.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(primenu_tests PRIVATE ../src ../src/numbertheory)
add_test(NAME primenu_tests COMMAND primenu_tests)

# review_2 section 7: builtins that were missing (RightComposition, the
# combinatorial / logic heads, Minimize of transcendental objectives, ...).
add_executable(review2_builtins_tests test_review2_builtins.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(review2_builtins_tests PRIVATE ../src ../src/numbertheory)
add_test(NAME review2_builtins_tests COMMAND review2_builtins_tests)

# RSolve / RSolveValue (issue #166): src/calculus/rsolve.c, src/internal/RSolve.m
add_executable(rsolve_tests test_rsolve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rsolve_tests PRIVATE ../src)
add_test(NAME rsolve_tests COMMAND rsolve_tests)

add_executable(prime_tests test_prime.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(prime_tests PRIVATE ../src)
add_test(NAME prime_tests COMMAND prime_tests)

add_executable(primepowerq_tests test_primepowerq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(primepowerq_tests PRIVATE ../src)
add_test(NAME primepowerq_tests COMMAND primepowerq_tests)

add_executable(iter_tests test_iter.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(iter_tests m)
target_include_directories(iter_tests PRIVATE ../src)

# gmp_compat: pure-GMP test of the mpz_prevprime fallback for GMP < 6.3.0.
# No mathilda_common dependency -- it links only against GMP.
add_executable(gmp_compat_tests test_gmp_compat.c)
target_link_libraries(gmp_compat_tests gmp)
target_include_directories(gmp_compat_tests PRIVATE ../src)
add_test(NAME gmp_compat_tests COMMAND gmp_compat_tests)

add_executable(sum_tests test_sum.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_tests m)
target_include_directories(sum_tests PRIVATE ../src)

add_executable(sum_rational_tests test_sum_rational.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_rational_tests m)
target_include_directories(sum_rational_tests PRIVATE ../src)

add_executable(sum_product_families_tests test_sum_product_families.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_product_families_tests m)
target_include_directories(sum_product_families_tests PRIVATE ../src)

add_executable(sum_euler_tests test_sum_euler.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_euler_tests m)
target_include_directories(sum_euler_tests PRIVATE ../src)
add_test(NAME sum_euler_tests COMMAND sum_euler_tests)

add_executable(sum_alternating_tests test_sum_alternating.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_alternating_tests m)
target_include_directories(sum_alternating_tests PRIVATE ../src)
add_test(NAME sum_alternating_tests COMMAND sum_alternating_tests)

add_executable(sum_trigonometric_tests test_sum_trigonometric.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_trigonometric_tests m)
target_include_directories(sum_trigonometric_tests PRIVATE ../src)
add_test(NAME sum_trigonometric_tests COMMAND sum_trigonometric_tests)

add_executable(product_tests test_product.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(product_tests m)
target_include_directories(product_tests PRIVATE ../src ../src/product)

add_executable(product_stress_tests test_product_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(product_stress_tests m)
target_include_directories(product_stress_tests PRIVATE ../src ../src/product)

add_executable(product_special_tests test_product_special.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(product_special_tests m)
target_include_directories(product_special_tests PRIVATE ../src ../src/special_functions)

add_executable(product_infinite_families_tests test_product_infinite_families.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(product_infinite_families_tests m)
target_include_directories(product_infinite_families_tests PRIVATE ../src ../src/product)

add_executable(sum_log_tests test_sum_log.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_log_tests m)
target_include_directories(sum_log_tests PRIVATE ../src ../src/sum)

add_executable(sum_convergence_tests test_sum_convergence.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_convergence_tests m)
target_include_directories(sum_convergence_tests PRIVATE ../src ../src/sum)
add_test(NAME sum_convergence_tests COMMAND sum_convergence_tests)

add_executable(sum_convergence_methods_tests test_sum_convergence_methods.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sum_convergence_methods_tests m)
target_include_directories(sum_convergence_methods_tests PRIVATE ../src ../src/sum)
add_test(NAME sum_convergence_methods_tests COMMAND sum_convergence_methods_tests)

add_executable(gamma_transforms_tests test_gamma_transforms.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(gamma_transforms_tests m)
target_include_directories(gamma_transforms_tests PRIVATE ../src)

add_executable(hypergeopfq_tests test_hypergeopfq.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(hypergeopfq_tests m)
target_include_directories(hypergeopfq_tests PRIVATE ../src)

# The hypergeometric accuracy suite (issue #195): ~1300 arb-referenced points
# x {machine, all-machine, 30-digit MPFR, exact -> N[.., 30]} for 0F1, 1F1, U,
# 2F1, pFq and the regularized heads (data: data/hypergeometric_accuracy/).
# Push tier: the name carries no corpus/stress marker on purpose (~10 s).
add_executable(hypergeometric_accuracy_tests test_hypergeometric_accuracy.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(hypergeometric_accuracy_tests m)
target_include_directories(hypergeometric_accuracy_tests PRIVATE ../src)
add_test(NAME hypergeometric_accuracy_tests COMMAND hypergeometric_accuracy_tests
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
set_tests_properties(hypergeometric_accuracy_tests PROPERTIES TIMEOUT 600)

add_executable(cond_tests test_cond.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(cond_tests m)
target_include_directories(cond_tests PRIVATE ../src)

add_executable(catch_throw_tests test_catch_throw.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(catch_throw_tests m)
target_include_directories(catch_throw_tests PRIVATE ../src)

add_executable(goto_label_tests test_goto_label.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(goto_label_tests m)
target_include_directories(goto_label_tests PRIVATE ../src)
add_test(NAME goto_label_tests COMMAND goto_label_tests)

add_executable(linkedlist_tests test_linkedlist.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(linkedlist_tests m)
target_include_directories(linkedlist_tests PRIVATE ../src)
add_test(NAME linkedlist_tests COMMAND linkedlist_tests)

add_executable(radical_canon_tests test_radical_canon.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(radical_canon_tests m)
target_include_directories(radical_canon_tests PRIVATE ../src)
add_test(NAME radical_canon_tests COMMAND radical_canon_tests)

add_executable(container_semantics_tests test_container_semantics.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(container_semantics_tests m)
target_include_directories(container_semantics_tests PRIVATE ../src)
add_test(NAME container_semantics_tests COMMAND container_semantics_tests)
add_executable(linkedlist_sets_tests test_linkedlist_sets.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(linkedlist_sets_tests m)
target_include_directories(linkedlist_sets_tests PRIVATE ../src)
add_test(NAME linkedlist_sets_tests COMMAND linkedlist_sets_tests)

# LinkedList strings, statistics, distances and dates (on the chunks, never converted).
add_executable(linkedlist_strings_stats_tests test_linkedlist_strings_stats.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(linkedlist_strings_stats_tests m)
target_include_directories(linkedlist_strings_stats_tests PRIVATE ../src)
add_test(NAME linkedlist_strings_stats_tests COMMAND linkedlist_strings_stats_tests)

# LinkedList arguments to the vector-numeric, structural and symbolic heads.
add_executable(linkedlist_numeric_tests test_linkedlist_numeric.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(linkedlist_numeric_tests m)
target_include_directories(linkedlist_numeric_tests PRIVATE ../src)
add_test(NAME linkedlist_numeric_tests COMMAND linkedlist_numeric_tests)
# Randomised differential stress of the storage core (nightly, by name).
add_executable(linkedlist_stress_tests test_linkedlist_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(linkedlist_stress_tests m)
target_include_directories(linkedlist_stress_tests PRIVATE ../src)

add_executable(sow_reap_tests test_sow_reap.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(sow_reap_tests m)
target_include_directories(sow_reap_tests PRIVATE ../src)
add_test(NAME sow_reap_tests COMMAND sow_reap_tests)

add_executable(boolean_tests test_boolean.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(boolean_tests m)
target_include_directories(boolean_tests PRIVATE ../src)

add_executable(names_tests test_names.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(names_tests m)
target_include_directories(names_tests PRIVATE ../src)

add_executable(association_tests test_association.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(association_tests m)
target_include_directories(association_tests PRIVATE ../src)
add_test(NAME association_tests COMMAND association_tests)

# Named slots (#name), Minus, generic operator forms h[o][x], Lookup's lazy
# default and KeyMemberQ/KeyFreeQ key patterns.
add_executable(assoc_forms_tests test_assoc_forms.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(assoc_forms_tests m)
target_include_directories(assoc_forms_tests PRIVATE ../src)
add_test(NAME assoc_forms_tests COMMAND assoc_forms_tests)
# Association atomicity: Level/Depth/Map/Replace see values only (assoc_struct.h).
add_executable(assoc_atomicity_tests test_assoc_atomicity.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(assoc_atomicity_tests m)
target_include_directories(assoc_atomicity_tests PRIVATE ../src)
add_test(NAME assoc_atomicity_tests COMMAND assoc_atomicity_tests)

add_executable(number_atomicity_tests test_number_atomicity.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(number_atomicity_tests m)
target_include_directories(number_atomicity_tests PRIVATE ../src)
add_test(NAME number_atomicity_tests COMMAND number_atomicity_tests)
add_executable(assoc_read_tests test_assoc_read.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(assoc_read_tests m)
target_include_directories(assoc_read_tests PRIVATE ../src)
add_test(NAME assoc_read_tests COMMAND assoc_read_tests)
# Second-tier Association heads, extended forms, Splice, Listable threading.
add_executable(assoc_ops_tests test_assoc_ops.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(assoc_ops_tests m)
target_include_directories(assoc_ops_tests PRIVATE ../src)
add_test(NAME assoc_ops_tests COMMAND assoc_ops_tests)

# Association performance regression gate: fails if a hash-backed op scales
# worse than O(n) (doubling-ratio check; machine-independent).
add_executable(bench_assoc bench_assoc.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_assoc m)
target_include_directories(bench_assoc PRIVATE ../src)
add_test(NAME bench_assoc COMMAND bench_assoc)

# Update-loop baseline matrix (data-structure program). Reports by default;
# DS_BENCH_STRICT=1 gates rows that must be O(1) amortised per update.
add_executable(bench_ds_updates bench_ds_updates.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_ds_updates m)
target_include_directories(bench_ds_updates PRIVATE ../src)
add_test(NAME bench_ds_updates COMMAND bench_ds_updates)

# Evaluator baseline benchmark: Phase 0 of EVAL_SYMTAB_IMPROVEMENTS.md. Measures
# per-node dispatch cost so the symbol-object rework can be validated against a
# committed baseline. Machine-normalized "much slower" gate like bench_assoc.
# SeparablePolynomialDecomposition: normalised cost + doubling-ratio gates.
add_executable(bench_separable_decomposition bench_separable_decomposition.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_separable_decomposition m)
target_include_directories(bench_separable_decomposition PRIVATE ../src)
add_test(NAME bench_separable_decomposition COMMAND bench_separable_decomposition)

add_executable(bench_eval bench_eval.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_eval m)
target_include_directories(bench_eval PRIVATE ../src)
add_test(NAME bench_eval COMMAND bench_eval)

add_executable(bench_pack bench_pack.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_pack m)
target_include_directories(bench_pack PRIVATE ../src)
add_test(NAME bench_pack COMMAND bench_pack)

# Stress + scaling gate for flint_field_gcd.  Guards the two failure modes a
# timing bench cannot see: a silent DECLINE (which makes the caller answer 1) and
# a return to O(L^2) image construction.  flint_field_gcd always links -- there is
# a no-FLINT stub -- so no if(USE_FLINT) wrapper is needed; it skips at runtime
# via flint_bridge_available().
add_executable(bench_field_gcd bench_field_gcd.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_field_gcd m)
target_include_directories(bench_field_gcd PRIVATE ../src)
add_test(NAME bench_field_gcd COMMAND bench_field_gcd)

# Pattern-matcher scaling gate: fails if a per-element matcher path (Cases,
# Count, Position, ReplaceAll, DownValue dispatch) scales worse than O(n)
# (doubling-ratio check; machine-independent).
add_executable(bench_match bench_match.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_match m)
target_include_directories(bench_match PRIVATE ../src)
add_test(NAME bench_match COMMAND bench_match)

# Compile[] engine gate: asserts every benchmarked body actually COMPILES (a
# silent bail costs 10-40x and looks exactly like success), and that the
# optimiser never makes a body slower than the code it started from.
# Coverage audit: every NumericFunction head must either compile or be a listed,
# justified gap. A silent bail costs an order of magnitude and looks like success.
add_executable(compile_coverage_tests test_compile_coverage.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(compile_coverage_tests m)
target_include_directories(compile_coverage_tests PRIVATE ../src)
add_test(NAME compile_coverage_tests COMMAND compile_coverage_tests)

add_executable(bench_compile bench_compile.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_compile m)
target_include_directories(bench_compile PRIVATE ../src)
add_test(NAME bench_compile COMMAND bench_compile)

add_executable(bench_ndarray_linalg bench_ndarray_linalg.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(bench_ndarray_linalg m)
target_include_directories(bench_ndarray_linalg PRIVATE ../src)
add_test(NAME bench_ndarray_linalg COMMAND bench_ndarray_linalg)

add_executable(ndarray_tests test_ndarray.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(ndarray_tests m)
target_include_directories(ndarray_tests PRIVATE ../src)
add_test(NAME ndarray_tests COMMAND ndarray_tests)

add_executable(packed_list_tests test_packed_list.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(packed_list_tests m)
target_include_directories(packed_list_tests PRIVATE ../src)
add_test(NAME packed_list_tests COMMAND packed_list_tests)

add_executable(ndarray_functions_tests test_ndarray_functions.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(ndarray_functions_tests m)
target_include_directories(ndarray_functions_tests PRIVATE ../src)
add_test(NAME ndarray_functions_tests COMMAND ndarray_functions_tests)

add_executable(ndarray_reduce_tests test_ndarray_reduce.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(ndarray_reduce_tests m)
target_include_directories(ndarray_reduce_tests PRIVATE ../src)
add_test(NAME ndarray_reduce_tests COMMAND ndarray_reduce_tests)

add_executable(ndarray_linalg_tests test_ndarray_linalg.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(ndarray_linalg_tests m)
target_include_directories(ndarray_linalg_tests PRIVATE ../src)
add_test(NAME ndarray_linalg_tests COMMAND ndarray_linalg_tests)

add_executable(patterns_tests test_patterns.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(patterns_tests m)
target_include_directories(patterns_tests PRIVATE ../src)

add_executable(replace_tests test_replace.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(replace_tests PRIVATE ../src)

add_executable(sequence_tests test_sequence.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sequence_tests PRIVATE ../src)
add_test(NAME sequence_tests COMMAND sequence_tests)

add_executable(options_tests test_options.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(options_tests PRIVATE ../src)

add_executable(setoptions_dispatch_tests test_setoptions_dispatch.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(setoptions_dispatch_tests PRIVATE ../src)
add_test(NAME setoptions_dispatch_tests COMMAND setoptions_dispatch_tests)

# SetOptions on one head changes nothing but that head's user-level calls: not
# the library's own Factor / Map / ReplaceRepeated (src/eval.c g_eval_library,
# src/options_builtin.c options_effective).
add_executable(setoptions_isolation_tests test_setoptions_isolation.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(setoptions_isolation_tests PRIVATE ../src)
add_test(NAME setoptions_isolation_tests COMMAND setoptions_isolation_tests)

# After a $RecursionLimit overflow the rest of the statement evaluates normally
# (src/eval.c, "the recursion limit's unwind").
add_executable(recursion_limit_recovery_tests test_recursion_limit_recovery.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(recursion_limit_recovery_tests PRIVATE ../src)
add_test(NAME recursion_limit_recovery_tests COMMAND recursion_limit_recovery_tests)

add_executable(option_defaults_tests test_option_defaults.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(option_defaults_tests PRIVATE ../src)
add_test(NAME option_defaults_tests COMMAND option_defaults_tests)

add_executable(interval_tests test_interval.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(interval_tests PRIVATE ../src)
add_test(NAME interval_tests COMMAND interval_tests)

add_executable(core_tests test_core.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(core_tests PRIVATE ../src)

add_executable(chop_tests test_chop.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(chop_tests PRIVATE ../src)

add_executable(nresidue_tests test_nresidue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nresidue_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(gaussquad_tests test_gaussquad.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(gaussquad_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(funcinterp_tests test_funcinterp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(funcinterp_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nderiv_tests test_nderiv.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nderiv_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nseries_tests test_nseries.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nseries_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nlimit_tests test_nlimit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nlimit_tests PRIVATE ../src ../src/numerical_calculus)
add_test(NAME nlimit_tests COMMAND nlimit_tests)

add_executable(nsum_tests test_nsum.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nsum_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(accuracygoal_tests test_accuracygoal.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(accuracygoal_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nprod_tests test_nprod.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nprod_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nint_tests test_nint.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_tests PRIVATE ../src ../src/numerical_calculus)

# Multidimensional NIntegrate: cubature exactness, separable integrands,
# Boole regions, the nested rule over dependent/infinite bounds, randomised
# QMC error honesty, the multidimensional Method names.
add_executable(nint_multi_tests test_nint_multi.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_multi_tests PRIVATE ../src ../src/numerical_calculus)

# The NIntegrate correctness battery (docs/design/nintegrate_review.md, Phase 0):
# ~350 cases against mpmath references, forked and TimeConstrained per case,
# ratcheted against tests/NIntegrateBattery.known. Push tier: ~20 s with 4 jobs
# (the three TIMEOUT cases cost 40 s of child time), well under a minute.
# The named one-dimensional rules and strategies, the oscillatory methods,
# and WorkingPrecision on contours, rays and principal values (nrule.c,
# nint_rules.c, nint_contour.c).
add_executable(nint_methods_tests test_nint_methods.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_methods_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nint_battery_tests test_nint_battery.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_battery_tests PRIVATE ../src ../src/numerical_calculus)
add_test(NAME nint_battery_tests
         COMMAND nint_battery_tests ${CMAKE_CURRENT_SOURCE_DIR}/NIntegrateBatteryCorpus.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/NIntegrateBattery.known)
set_tests_properties(nint_battery_tests PROPERTIES TIMEOUT 900)
add_executable(nint_options_tests test_nint_options.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_options_tests PRIVATE ../src ../src/numerical_calculus)
# NIntegrate over regions ({x, y} \[Element] reg), nint_region.c
add_executable(nint_region_tests test_nint_region.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_region_tests PRIVATE ../src ../src/numerical_calculus)
add_executable(nint_overhead_tests test_nint_overhead.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_overhead_tests PRIVATE ../src ../src/numerical_calculus)
# One-dimensional engines and preprocessing (MinRecursion, izero, peaks,
# endpoint singularities, phase substitution, lattice-head jumps).
add_executable(nint_1d_tests test_nint_1d.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_1d_tests PRIVATE ../src ../src/numerical_calculus)
# Oscillatory divergence screen, oscillatory whole lines at WorkingPrecision,
# exact far ends of the offset substitution, FEM regions, preprocessing methods.
add_executable(nint_osc_tests test_nint_osc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nint_osc_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_tests test_ndsolve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_classical_tests test_ndsolve_classical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_classical_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_pde_tests test_ndsolve_pde.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_pde_tests PRIVATE ../src ../src/numerical_calculus)
add_executable(ndsolve_molvec_tests test_ndsolve_molvec.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_molvec_tests PRIVATE ../src ../src/numerical_calculus)
add_executable(fem_evolution_tests test_fem_evolution.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fem_evolution_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(fem_tests test_fem.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fem_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_core_tests test_ndsolve_core.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_core_tests PRIVATE ../src ../src/numerical_calculus)
# Stiff and multistep solvers: ImplicitRungeKutta families, BDF/NDF, LSODA,
# VODE, linearly implicit extrapolation, StiffnessSwitching, Automatic.
add_executable(ndsolve_stiff_tests test_ndsolve_stiff.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_stiff_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_compile_tests test_ndsolve_compile.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_compile_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_taylor_tests test_ndsolve_taylor.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_taylor_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_mpfr_tests test_ndsolve_mpfr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_mpfr_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_rk_tests test_ndsolve_rk.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_rk_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(ndsolve_discont_tests test_ndsolve_discont.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndsolve_discont_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(compile_tests test_compile.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_tests PRIVATE ../src ../src/compile)

add_executable(compiledfunction_tests test_compiledfunction.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compiledfunction_tests PRIVATE ../src ../src/compile)

add_executable(autocompile_tests test_autocompile.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(autocompile_tests PRIVATE ../src ../src/compile)

add_executable(compile_arbprec_tests test_compile_arbprec.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_arbprec_tests PRIVATE ../src ../src/compile)
add_executable(compile_mpfr_special_tests test_compile_mpfr_special.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_mpfr_special_tests PRIVATE ../src ../src/compile)

add_executable(levincoll_tests test_levincoll.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(levincoll_tests PRIVATE ../src ../src/numerical_calculus)

add_executable(nroots_tests test_nroots.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nroots_tests PRIVATE ../src ../src/numerical_roots)

add_executable(nsolve_tests test_nsolve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nsolve_tests PRIVATE ../src ../src/numerical_roots)

add_executable(nsolve_bnp_tests test_nsolve_bnp.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(nsolve_bnp_tests m)
target_include_directories(nsolve_bnp_tests PRIVATE ../src)
add_test(NAME nsolve_bnp_tests COMMAND nsolve_bnp_tests)

# NSolve with no domain on transcendental systems (issue #318): every real root
# by the certified search, a certified sample of complex ones; the corpus of
# systems with independent ground truth is tests/nsolve_trans_systems.m.
add_executable(nsolve_trans_tests test_nsolve_trans.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(nsolve_trans_tests m)
target_include_directories(nsolve_trans_tests PRIVATE ../src)
add_test(NAME nsolve_trans_tests
         COMMAND nsolve_trans_tests ${CMAKE_CURRENT_SOURCE_DIR}/nsolve_trans_systems.m)

add_executable(nsolve_stress_tests test_nsolve_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nsolve_stress_tests PRIVATE ../src ../src/numerical_roots)

add_executable(nsolve_system_scale_tests test_nsolve_system_scale.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nsolve_system_scale_tests PRIVATE ../src ../src/numerical_roots)

add_executable(nsolve_system_stress_tests test_nsolve_system_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nsolve_system_stress_tests PRIVATE ../src ../src/numerical_roots)

add_executable(clearall_remove_protect_tests test_clearall_remove_protect.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(clearall_remove_protect_tests PRIVATE ../src)

add_executable(unset_tests test_unset.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(unset_tests PRIVATE ../src)

add_executable(clip_tests test_clip.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(clip_tests PRIVATE ../src)

add_executable(unitbox_tests test_unitbox.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(unitbox_tests PRIVATE ../src)
add_test(NAME unitbox_tests COMMAND unitbox_tests)

add_executable(unitize_tests test_unitize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(unitize_tests PRIVATE ../src)
add_test(NAME unitize_tests COMMAND unitize_tests)

add_executable(symbol_tests test_symbol.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(symbol_tests PRIVATE ../src)

add_executable(boxes_tests test_boxes.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(boxes_tests PRIVATE ../src)

add_executable(tostring_toexpression_tests test_tostring_toexpression.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(tostring_toexpression_tests PRIVATE ../src)

add_executable(trig_tests test_trig.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trig_tests PRIVATE ../src)
add_test(NAME trig_tests COMMAND trig_tests)

add_executable(trig_canon_tests test_trig_canon.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trig_canon_tests PRIVATE ../src)

add_executable(hyperbolic_tests test_hyperbolic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hyperbolic_tests PRIVATE ../src)

add_executable(logexp_tests test_logexp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(logexp_tests PRIVATE ../src)

add_executable(sparsearray_tests test_sparsearray.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparsearray_tests PRIVATE ../src)
add_test(NAME sparsearray_tests COMMAND sparsearray_tests)
add_executable(sparse_struct_tests test_sparse_struct.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparse_struct_tests PRIVATE ../src)
add_test(NAME sparse_struct_tests COMMAND sparse_struct_tests)

add_executable(dense_struct_fixes_tests test_dense_struct_fixes.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dense_struct_fixes_tests PRIVATE ../src)
add_test(NAME dense_struct_fixes_tests COMMAND dense_struct_fixes_tests)

add_executable(sparse_reduce_tests test_sparse_reduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparse_reduce_tests PRIVATE ../src)
add_test(NAME sparse_reduce_tests COMMAND sparse_reduce_tests)

add_executable(sparse_dot_tests test_sparse_dot.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparse_dot_tests PRIVATE ../src)
add_executable(sparse_la_solve_tests test_sparse_la_solve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparse_la_solve_tests PRIVATE ../src)
add_executable(projection_tensorproduct_tests test_projection_tensorproduct.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(projection_tensorproduct_tests PRIVATE ../src)

add_executable(sparse_la_eigen_tests test_sparse_la_eigen.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparse_la_eigen_tests PRIVATE ../src ../src/linalg)
add_executable(linalg_conformance_tests test_linalg_conformance.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(linalg_conformance_tests PRIVATE ../src)
add_test(NAME sparse_dot_tests COMMAND sparse_dot_tests)

add_executable(sparse_func_tests test_sparse_func.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sparse_func_tests PRIVATE ../src)
add_test(NAME sparse_func_tests COMMAND sparse_func_tests)

add_executable(piecewise_tests test_piecewise.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(piecewise_tests PRIVATE ../src)

add_executable(purefunc_tests test_purefunc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(purefunc_tests PRIVATE ../src)

add_executable(modular_tests test_modular.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(modular_tests PRIVATE ../src)

add_executable(scoping_semantics_tests test_scoping_semantics.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(scoping_semantics_tests PRIVATE ../src)

add_executable(symsum_tests test_symsum.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(symsum_tests PRIVATE ../src)

add_executable(primitive_root_tests test_primitive_root.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(primitive_root_tests PRIVATE ../src)

add_executable(multiplicative_order_tests test_multiplicative_order.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(multiplicative_order_tests PRIVATE ../src)

add_executable(findroot_tests test_findroot.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findroot_tests PRIVATE ../src ../src/numerical_roots)

add_executable(root_numeric_tests test_root_numeric.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(root_numeric_tests PRIVATE ../src)

add_executable(radicals_tests test_radicals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(radicals_tests PRIVATE ../src)

# Integer radical extraction: correct forms, and a guard that the radicand
# factorisation has not regressed to O(sqrt(n)) trial division.
add_executable(power_integer_radical_tests test_power_integer_radical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(power_integer_radical_tests PRIVATE ../src)
add_test(NAME power_integer_radical_tests COMMAND power_integer_radical_tests)

add_executable(groebner_tests test_groebner.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_tests PRIVATE ../src)

add_executable(groebner_methods_tests test_groebner_methods.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_methods_tests PRIVATE ../src)

# CoefficientDomain -> RationalFunctions by evaluation and interpolation
# (src/poly/gb_ratfun.c): the modular route against the ring route, its
# declines, forced unlucky specialisations, TimeConstrained.
add_executable(groebner_ratfun_tests test_groebner_ratfun.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_ratfun_tests PRIVATE ../src ../src/poly)

# G3.6: the GF(2) engine (src/poly/gb_gf2.c) -- the bit-matrix kernel against a
# plain elimination, the boolean engine against the word kernels and Buchberger.
add_executable(groebner_gf2_tests test_groebner_gf2.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_gf2_tests PRIVATE ../src ../src/poly ../src/linalg)
add_test(NAME groebner_gf2_tests COMMAND groebner_gf2_tests)

# Method -> {..., "Certify" -> False}: the unproven lift over Q equals the
# certified basis, survives unlucky primes, and is scoped to one user call.
# The larger benchmark cases are the nightly *stress* suite.
add_executable(groebner_unproven_tests test_groebner_unproven.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_unproven_tests PRIVATE ../src ../src/poly)
add_executable(groebner_unproven_stress_tests test_groebner_unproven_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_unproven_stress_tests PRIVATE ../src ../src/poly)

# G3.7: sparse FGLM in shape position (src/poly/gb_fglm_sparse.c) gives the
# dense FGLM's Lex basis, declines what is not in shape position, and stops
# at a TimeConstrained deadline.
add_executable(groebner_fglm_tests test_groebner_fglm.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_fglm_tests PRIVATE ../src ../src/poly)

add_executable(eliminate_tests test_eliminate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eliminate_tests PRIVATE ../src)

add_executable(findmin_tests test_findmin.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findmin_tests PRIVATE ../src)

add_executable(nminimize_tests test_nminimize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nminimize_tests PRIVATE ../src)

# FindArgMin / FindMinValue / FindArgMax / FindMaxValue / NArgMin / NMinValue /
# NArgMax / NMaxValue -- wrappers over the FindMinimum and NMinimize drivers.
add_executable(findmin_argvalue_tests test_findmin_argvalue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findmin_argvalue_tests PRIVATE ../src)

# Minimize / Maximize — exact (symbolic) global optimization (run the binary
# directly, matching the findmin_tests / nminimize_tests convention — no
# add_test registration).
add_executable(minimize_tests test_minimize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(minimize_tests PRIVATE ../src)

# SHGO (Simplicial Homology Global Optimization) method of NMinimize (same
# convention — run the binary directly, no add_test registration).
add_executable(shgo_tests test_shgo.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(shgo_tests PRIVATE ../src)

# DualAnnealing (Generalized Simulated Annealing) method of NMinimize (same
# convention — run the binary directly, no add_test registration).
add_executable(dual_annealing_tests test_dual_annealing.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dual_annealing_tests PRIVATE ../src)

# DIRECT (DIviding RECTangles) method of NMinimize (same convention — run the
# binary directly, no add_test registration).
add_executable(direct_tests test_direct.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(direct_tests PRIVATE ../src)

# BasinHopping (Monte-Carlo minimization) method of NMinimize (same convention —
# run the binary directly, no add_test registration).
add_executable(basin_hopping_tests test_basin_hopping.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(basin_hopping_tests PRIVATE ../src)

# L-BFGS-B method of FindMinimum (run the binary directly, matching the
# findmin_tests / nminimize_tests convention — no add_test registration).
add_executable(lbfgsb_tests test_lbfgsb.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(lbfgsb_tests PRIVATE ../src)

# Powell / PrincipalAxis derivative-free method of FindMinimum (same convention).
add_executable(powell_tests test_findmin_powell.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(powell_tests PRIVATE ../src)

# Nelder-Mead derivative-free method of FindMinimum (same convention).
add_executable(neldermead_tests test_findmin_neldermead.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(neldermead_tests PRIVATE ../src)

# TNC (truncated Newton) method of FindMinimum (same convention).
add_executable(tnc_tests test_findmin_tnc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(tnc_tests PRIVATE ../src)

# SLSQP (sequential least-squares QP, constrained SQP) of FindMinimum.
add_executable(slsqp_tests test_findmin_slsqp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(slsqp_tests PRIVATE ../src)

# COBYLA (derivative-free linear-approximation, constrained) of FindMinimum.
add_executable(cobyla_tests test_findmin_cobyla.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cobyla_tests PRIVATE ../src)

# COBYQA (derivative-free quadratic-approximation, constrained) of FindMinimum.
add_executable(cobyqa_tests test_findmin_cobyqa.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cobyqa_tests PRIVATE ../src)

# Newton-CG (line-search truncated Newton, Hessian-free) of FindMinimum.
add_executable(newtoncg_tests test_findmin_newtoncg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(newtoncg_tests PRIVATE ../src)

# dogleg (trust-region Powell dogleg) of FindMinimum.
add_executable(dogleg_tests test_findmin_dogleg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dogleg_tests PRIVATE ../src)

# trust-ncg (trust-region Steihaug-Toint CG, Hessian-free) of FindMinimum.
add_executable(trustncg_tests test_findmin_trustncg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trustncg_tests PRIVATE ../src)

# trust-exact (trust-region Moré-Sorensen near-exact subproblem) of FindMinimum.
add_executable(trustexact_tests test_findmin_trustexact.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trustexact_tests PRIVATE ../src)

# trust-krylov (trust-region GLTR/Lanczos, Hessian-free) of FindMinimum.
add_executable(trustkrylov_tests test_findmin_trustkrylov.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trustkrylov_tests PRIVATE ../src)

# Cross-method battery: every FindMinimum method over a shared function set.
add_executable(findmin_methods_tests test_findmin_methods.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findmin_methods_tests PRIVATE ../src)

add_executable(fit_tests test_fit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fit_tests PRIVATE ../src)
add_test(NAME fit_tests COMMAND fit_tests)

add_executable(find_fit_tests test_find_fit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(find_fit_tests PRIVATE ../src)
add_test(NAME find_fit_tests COMMAND find_fit_tests)

# FindFit under load: ~200 random fits, 10^6 points, degenerate problems (nightly, by name).
add_executable(find_fit_stress_tests test_find_fit_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(find_fit_stress_tests PRIVATE ../src)
add_test(NAME find_fit_stress_tests COMMAND find_fit_stress_tests)

add_executable(funcprog_through_tests test_funcprog_through.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(funcprog_through_tests PRIVATE ../src)
add_executable(freeq_memberq_tests test_freeq_memberq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(freeq_memberq_tests PRIVATE ../src)

add_executable(numloop_tests test_numloop.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numloop_tests PRIVATE ../src)

add_executable(pred_compile_tests test_pred_compile.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(pred_compile_tests PRIVATE ../src)

add_executable(mapat_tests test_mapat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mapat_tests PRIVATE ../src)

add_executable(scan_tests test_scan.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(scan_tests PRIVATE ../src)
add_test(NAME scan_tests COMMAND scan_tests)

add_executable(map_ndarray_tests test_map_ndarray.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(map_ndarray_tests PRIVATE ../src)
add_test(NAME map_ndarray_tests COMMAND map_ndarray_tests)

add_executable(ndarray_selection_tests test_ndarray_selection.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ndarray_selection_tests PRIVATE ../src)
add_test(NAME ndarray_selection_tests COMMAND ndarray_selection_tests)

add_executable(mapindexed_tests test_mapindexed.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mapindexed_tests PRIVATE ../src)
add_test(NAME mapindexed_tests COMMAND mapindexed_tests)

add_executable(replaceat_tests test_replaceat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(replaceat_tests PRIVATE ../src)

add_executable(nest_tests test_nest.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nest_tests PRIVATE ../src)

add_executable(nestlist_tests test_nestlist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nestlist_tests PRIVATE ../src)

add_executable(nestwhile_tests test_nestwhile.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nestwhile_tests PRIVATE ../src)

add_executable(nestwhilelist_tests test_nestwhilelist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nestwhilelist_tests PRIVATE ../src)

add_executable(fixedpointlist_tests test_fixedpointlist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fixedpointlist_tests PRIVATE ../src)

add_executable(fixedpoint_tests test_fixedpoint.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fixedpoint_tests PRIVATE ../src)

add_executable(fold_tests test_fold.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fold_tests PRIVATE ../src)

add_executable(foldlist_tests test_foldlist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(foldlist_tests PRIVATE ../src)

add_executable(split_tests test_split.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(split_tests PRIVATE ../src)

add_executable(differences_tests test_differences.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(differences_tests PRIVATE ../src)

add_executable(list_gradient_tests test_list_gradient.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(list_gradient_tests PRIVATE ../src)
add_test(NAME list_gradient_tests COMMAND list_gradient_tests)

add_executable(ratios_tests test_ratios.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ratios_tests PRIVATE ../src)

add_executable(sort_tests test_sort.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sort_tests PRIVATE ../src)

add_executable(bignum_rational_numeric_tests test_bignum_rational_numeric.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bignum_rational_numeric_tests PRIVATE ../src)
add_test(NAME bignum_rational_numeric_tests COMMAND bignum_rational_numeric_tests)

# src/checked_int.h against exact GMP arithmetic, once per implementation:
# the compiler builtins and the strict-C99 fallback (-DCOMPILE_NO_OVERFLOW_BUILTIN).
add_executable(compile_overflow_tests test_compile_overflow.c)
target_include_directories(compile_overflow_tests PRIVATE ../src)
add_test(NAME compile_overflow_tests COMMAND compile_overflow_tests)
add_executable(compile_overflow_fallback_tests test_compile_overflow.c)
target_include_directories(compile_overflow_fallback_tests PRIVATE ../src)
target_compile_definitions(compile_overflow_fallback_tests PRIVATE COMPILE_NO_OVERFLOW_BUILTIN)
add_test(NAME compile_overflow_fallback_tests COMMAND compile_overflow_fallback_tests)

# src/expr_gmp64.c (the int64/uint64 siblings of GMP/MPFR `_si`/`_ui` calls) on
# its LLP64 branch -- forced on this LP64 host by MTH_TEST_LLP64_PATH -- against
# exact GMP.  Standalone: the helper source is #included, no kernel objects.
add_executable(gmp64_llp64_tests test_gmp64_llp64.c)
target_include_directories(gmp64_llp64_tests PRIVATE ../src)
add_test(NAME gmp64_llp64_tests COMMAND gmp64_llp64_tests)

# 2026-11 numeric-tower review corpus (docs/design/numeric_tower_review.md):
# int64/BigInt and machine/MPFR boundary edge cases.
add_executable(numeric_tower_review_tests test_numeric_tower_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_tower_review_tests PRIVATE ../src)
add_test(NAME numeric_tower_review_tests COMMAND numeric_tower_review_tests)

# The arithmetic model of the tutorial (site/docs/tutorials/21-arithmetic-model.md)
add_executable(arithmetic_model_tests test_arithmetic_model.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(arithmetic_model_tests PRIVATE ../src)
add_test(NAME arithmetic_model_tests COMMAND arithmetic_model_tests)

# Kahan's PARANOIA, ported (numeric-tower review phase 9): every number mode
# (machine, MPFR 30/50/100 digits, mixed contagion); fails on a FAILURE or
# SERIOUS DEFECT not on the ratcheted known list in paranoia/paranoia.m.
add_executable(paranoia_tests test_paranoia.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(paranoia_tests PRIVATE ../src)
add_test(NAME paranoia_tests
         COMMAND paranoia_tests ${CMAKE_CURRENT_SOURCE_DIR}/paranoia/paranoia.m)

# Numeric-tower STRESS corpus: 318 exact-truth cases, XFAIL-ratcheted by id
# (docs/design/numeric_tower_review.md, section S).
add_executable(numeric_tower_stress_tests test_numeric_tower_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_tower_stress_tests PRIVATE ../src)
add_test(NAME numeric_tower_stress_tests COMMAND numeric_tower_stress_tests)

# Kahan-style numerics corpus: 307 exact-truth cases (Paranoia-style properties,
# correct rounding, libm accuracy, conversions, cancellation classics, branch
# cuts), XFAIL-ratcheted by id (docs/design/numeric_tower_review.md, section K).
add_executable(numeric_kahan_tests test_numeric_kahan.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_kahan_tests PRIVATE ../src)
add_test(NAME numeric_kahan_tests COMMAND numeric_kahan_tests)

add_executable(ranked_tests test_ranked.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ranked_tests PRIVATE ../src)

add_executable(backtrack_tests test_backtrack.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(backtrack_tests PRIVATE ../src)

add_executable(poly_tests test_poly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(poly_tests PRIVATE ../src)

add_executable(coefficient_rules_tests test_coefficient_rules.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(coefficient_rules_tests PRIVATE ../src)
add_test(NAME coefficient_rules_tests COMMAND coefficient_rules_tests)

add_executable(field_together_cancel_tests test_field_together_cancel.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(field_together_cancel_tests PRIVATE ../src)
add_test(NAME field_together_cancel_tests COMMAND field_together_cancel_tests ${CMAKE_CURRENT_SOURCE_DIR}/together_nested_radical_d2.m)

add_executable(radical_field_simplify_tests test_radical_field_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(radical_field_simplify_tests PRIVATE ../src)
add_test(NAME radical_field_simplify_tests COMMAND radical_field_simplify_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/radical_field/goursat_cbrt_repro_derivative.m)

add_executable(simplify_numberfield_radicals_tests test_simplify_numberfield_radicals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simplify_numberfield_radicals_tests PRIVATE ../src)
add_test(NAME simplify_numberfield_radicals_tests COMMAND simplify_numberfield_radicals_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/simplify_numberfield)
add_executable(rootsum_numberfield_tests test_rootsum_numberfield.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rootsum_numberfield_tests PRIVATE ../src)
add_test(NAME rootsum_numberfield_tests COMMAND rootsum_numberfield_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/rootsum_numberfield)
# Simplify[D[F, x] - f] residual classes from benchmark 267
add_executable(simplify_integrand_residuals_tests test_simplify_integrand_residuals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simplify_integrand_residuals_tests PRIVATE ../src)

add_executable(expand_internal_overflow_tests test_expand_internal_overflow.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expand_internal_overflow_tests PRIVATE ../src)
add_test(NAME expand_internal_overflow_tests COMMAND expand_internal_overflow_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/radical_field/goursat_cbrt_overflow_derivative.m)

add_executable(polynomialreduce_tests test_polynomialreduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(polynomialreduce_tests PRIVATE ../src)
add_test(NAME polynomialreduce_tests COMMAND polynomialreduce_tests)

add_executable(risch_field_tests test_risch_field.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_field_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_field_tests COMMAND risch_field_tests)

add_executable(risch_canonical_tests test_risch_canonical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_canonical_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_canonical_tests COMMAND risch_canonical_tests)

add_executable(risch_canonical_wiring_tests test_risch_canonical_wiring.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_canonical_wiring_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_canonical_wiring_tests COMMAND risch_canonical_wiring_tests)

add_executable(risch_residue_split_tests test_risch_residue_split.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_residue_split_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_residue_split_tests COMMAND risch_residue_split_tests)

add_executable(risch_elementaryq_tests test_risch_elementaryq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_elementaryq_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_elementaryq_tests COMMAND risch_elementaryq_tests)

# Trager` / Bronstein` / GeneralisedGoursat` ElementaryIntegralQ: the
# per-method siblings of Risch`ElementaryIntegralQ.
add_executable(method_elementaryq_tests test_method_elementaryq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(method_elementaryq_tests PRIVATE ../src ../src/calculus)
add_test(NAME method_elementaryq_tests COMMAND method_elementaryq_tests)

add_executable(risch_param_tests test_risch_param.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_param_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_param_tests COMMAND risch_param_tests)
add_executable(risch_rde_tower_tests test_risch_rde_tower.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_rde_tower_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_rde_tower_tests COMMAND risch_rde_tower_tests)

add_executable(risch_structure_tests test_risch_structure.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_structure_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_structure_tests COMMAND risch_structure_tests)

add_executable(risch_structure_real_tests test_risch_structure_real.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_structure_real_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_structure_real_tests COMMAND risch_structure_real_tests)

add_executable(risch_logderiv_radical_tests test_risch_logderiv_radical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_logderiv_radical_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_logderiv_radical_tests COMMAND risch_logderiv_radical_tests)

add_executable(risch_hypertangent_tests test_risch_hypertangent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_hypertangent_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_hypertangent_tests COMMAND risch_hypertangent_tests)

add_executable(risch_coupled_tests test_risch_coupled.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_coupled_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_coupled_tests COMMAND risch_coupled_tests)

add_executable(risch_hermite_tests test_risch_hermite.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_hermite_tests PRIVATE ../src ../src/calculus)
add_test(NAME risch_hermite_tests COMMAND risch_hermite_tests)

add_executable(subresultants_tests test_subresultants.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(subresultants_tests PRIVATE ../src)

add_executable(subresultantpolynomials_tests test_subresultantpolynomials.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(subresultantpolynomials_tests PRIVATE ../src)

add_executable(expand_tests test_expand.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expand_tests PRIVATE ../src)

add_executable(expandfrac_tests test_expandfrac.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expandfrac_tests PRIVATE ../src)

add_executable(stats_tests test_stats.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stats_tests PRIVATE ../src)
# Pre-existing gap closed by STATS-1: stats_tests was built but never registered,
# so ctest silently skipped the whole statistics suite (README's shell loop was
# the only thing running it).
add_test(NAME stats_tests COMMAND stats_tests)

add_executable(quantile_family_tests test_quantile_family.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(quantile_family_tests PRIVATE ../src)
add_test(NAME quantile_family_tests COMMAND quantile_family_tests)

add_executable(datetime_tests test_datetime.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(datetime_tests PRIVATE ../src)
add_test(NAME datetime_tests COMMAND datetime_tests)

add_executable(facpoly_tests test_facpoly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(facpoly_tests PRIVATE ../src)

add_executable(squarefreeq_tests test_squarefreeq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(squarefreeq_tests PRIVATE ../src)

add_executable(polynomialsqrt_tests test_polynomialsqrt.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(polynomialsqrt_tests PRIVATE ../src)
add_test(NAME polynomialsqrt_tests COMMAND polynomialsqrt_tests)

add_executable(rt_resultant_tests test_rt_resultant.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rt_resultant_tests PRIVATE ../src ../src/calculus)
add_test(NAME rt_resultant_tests COMMAND rt_resultant_tests)

add_executable(cherry_ei_tests test_cherry_ei.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_ei_tests PRIVATE ../src ../src/calculus)
add_test(NAME cherry_ei_tests COMMAND cherry_ei_tests)

add_executable(cherry_stress_tests test_cherry_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME cherry_stress_tests COMMAND cherry_stress_tests)

add_executable(cherry_li_tests test_cherry_li.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_li_tests PRIVATE ../src ../src/calculus)
add_test(NAME cherry_li_tests COMMAND cherry_li_tests)

add_executable(cherry_sigma_tests test_cherry_sigma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_sigma_tests PRIVATE ../src)
add_test(NAME cherry_sigma_tests COMMAND cherry_sigma_tests)

add_executable(cherry_dilog_tests test_cherry_dilog.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_dilog_tests PRIVATE ../src ../src/calculus)
add_test(NAME cherry_dilog_tests COMMAND cherry_dilog_tests)

add_executable(cherry_dilog_exp_tests test_cherry_dilog_exp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_dilog_exp_tests PRIVATE ../src ../src/calculus)
add_test(NAME cherry_dilog_exp_tests COMMAND cherry_dilog_exp_tests)

add_executable(cherry_polylog_exp_tests test_cherry_polylog_exp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cherry_polylog_exp_tests PRIVATE ../src ../src/calculus)
add_test(NAME cherry_polylog_exp_tests COMMAND cherry_polylog_exp_tests)

add_executable(integrate_fresnel_tests test_integrate_fresnel.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_fresnel_tests PRIVATE ../src ../src/calculus)
add_test(NAME integrate_fresnel_tests COMMAND integrate_fresnel_tests)
add_executable(integrate_gaussian_tests test_integrate_gaussian.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_gaussian_tests PRIVATE ../src ../src/calculus)
add_test(NAME integrate_gaussian_tests COMMAND integrate_gaussian_tests)
add_executable(integrate_gammapower_tests test_integrate_gammapower.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_gammapower_tests PRIVATE ../src ../src/calculus)
add_test(NAME integrate_gammapower_tests COMMAND integrate_gammapower_tests)

# Knowles Liouvillian integration (KNOWLES_DESIGN.md)
add_executable(knowles_tower_tests test_knowles_tower.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(knowles_tower_tests PRIVATE ../src ../src/calculus)
add_test(NAME knowles_tower_tests COMMAND knowles_tower_tests)

add_executable(knowles_erf_tests test_knowles_erf.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(knowles_erf_tests PRIVATE ../src ../src/calculus)
add_test(NAME knowles_erf_tests COMMAND knowles_erf_tests)

add_executable(irreduciblepolynomialq_tests test_irreduciblepolynomialq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(irreduciblepolynomialq_tests PRIVATE ../src)

add_executable(solve_tests test_solve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solve_tests PRIVATE ../src)

add_executable(reduce_tests test_reduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(reduce_tests PRIVATE ../src ../src/solve)
add_test(NAME reduce_tests COMMAND reduce_tests)

# Inequations in Solve / Reduce / NSolve / FindInstance (issue #319): a corpus
# of 173 cases with independently checked answers.
add_executable(solve_inequations_tests test_solve_inequations.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solve_inequations_tests PRIVATE ../src)
add_test(NAME solve_inequations_tests COMMAND solve_inequations_tests)

add_executable(solvealways_tests test_solvealways.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solvealways_tests PRIVATE ../src)

add_executable(solveradicals_tests test_solveradicals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solveradicals_tests PRIVATE ../src)

add_executable(solvenlsys_tests test_solvenlsys.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solvenlsys_tests PRIVATE ../src)

add_executable(solve_integers_tests test_solve_integers.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solve_integers_tests PRIVATE ../src)
add_test(NAME solve_integers_tests COMMAND solve_integers_tests)

add_executable(solve_exponential_tests test_solve_exponential.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solve_exponential_tests PRIVATE ../src)
add_test(NAME solve_exponential_tests COMMAND solve_exponential_tests)

add_executable(numberfield_tests test_numberfield.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numberfield_tests PRIVATE ../src ../src/numbertheory)
add_test(NAME numberfield_tests COMMAND numberfield_tests)

add_executable(algebraicnumber_tests test_algebraicnumber.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(algebraicnumber_tests PRIVATE ../src ../src/poly)
add_test(NAME algebraicnumber_tests COMMAND algebraicnumber_tests)

add_executable(algebraicnumberpolynomial_tests test_algebraicnumberpolynomial.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(algebraicnumberpolynomial_tests PRIVATE ../src ../src/poly)
add_test(NAME algebraicnumberpolynomial_tests COMMAND algebraicnumberpolynomial_tests)

add_executable(numberfieldintegralbasis_tests test_numberfieldintegralbasis.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numberfieldintegralbasis_tests PRIVATE ../src ../src/poly)
add_test(NAME numberfieldintegralbasis_tests COMMAND numberfieldintegralbasis_tests)

add_executable(algebraicnumberdenominator_tests test_algebraicnumberdenominator.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(algebraicnumberdenominator_tests PRIVATE ../src ../src/poly)
add_test(NAME algebraicnumberdenominator_tests COMMAND algebraicnumberdenominator_tests)

add_executable(algebraicnumbernorm_tests test_algebraicnumbernorm.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(algebraicnumbernorm_tests PRIVATE ../src ../src/poly)
add_test(NAME algebraicnumbernorm_tests COMMAND algebraicnumbernorm_tests)

add_executable(algebraicnumbertrace_tests test_algebraicnumbertrace.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(algebraicnumbertrace_tests PRIVATE ../src ../src/poly)
add_test(NAME algebraicnumbertrace_tests COMMAND algebraicnumbertrace_tests)

add_executable(thue_tests test_thue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(thue_tests PRIVATE ../src ../src/numbertheory)
add_test(NAME thue_tests COMMAND thue_tests)

# Pinned-FullForm regression for extraneous / non-real Root filtering in Solve.
# Registered with an add_test() line (below) so ctest actually runs it -- the
# older solve_* targets above lack one and are invisible to ctest.
add_executable(solve_radicals_reals_tests test_solve_radicals_reals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solve_radicals_reals_tests PRIVATE ../src)
add_test(NAME solve_radicals_reals_tests COMMAND solve_radicals_reals_tests)

add_executable(factor_phase0_tests test_factor_phase0.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_phase0_tests PRIVATE ../src)

add_executable(factor_baseline_tests test_factor_baseline.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_baseline_tests PRIVATE ../src)

add_executable(factor_recombine_tests test_factor_recombine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_recombine_tests PRIVATE ../src)

add_executable(factor_regressions_tests test_factor_regressions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_regressions_tests PRIVATE ../src)

add_executable(factor_options_tests test_factor_options.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_options_tests PRIVATE ../src)

# Classical univariate factoriser over Z (facpoly_bz_uni.inc) and the
# primitive classical GCD; runs in both the FLINT and the no-FLINT build.
add_executable(factor_bz_classical_tests test_factor_bz_classical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_bz_classical_tests PRIVATE ../src)
add_test(NAME factor_bz_classical_tests COMMAND factor_bz_classical_tests)

add_executable(factor_extension_tests test_factor_extension.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_extension_tests PRIVATE ../src)

add_executable(zupoly_tests test_zupoly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(zupoly_tests PRIVATE ../src /usr/local/include)
target_link_directories(zupoly_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(zupoly_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(zupoly_tests gmp m)
endif()

# Phase G1: Q(α) algebraic-number type (Trager's algebraic factoring).
add_executable(qa_tests test_qa.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(qa_tests PRIVATE ../src /usr/local/include)
target_link_directories(qa_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(qa_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(qa_tests gmp m)
endif()

# Phase G2: Q(α)[x] univariate polynomial type.
add_executable(qaupoly_tests test_qaupoly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(qaupoly_tests PRIVATE ../src /usr/local/include)
target_link_directories(qaupoly_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(qaupoly_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(qaupoly_tests gmp m)
endif()

# Phase G3: Norm via resultant (qaupoly_norm).
add_executable(qafactor_tests test_qafactor.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(qafactor_tests PRIVATE ../src /usr/local/include)
target_link_directories(qafactor_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(qafactor_tests gmp m ${ECM_LIB})
    add_dependencies(qafactor_tests build_ecm)
else()
    target_link_libraries(qafactor_tests gmp m)
endif()

# Phase 1 (SIMPLIFY_IMPROVEMENT_PLAN): cyclotomic-extension primitives.
add_executable(rootofunity_tests test_rootofunity.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rootofunity_tests PRIVATE ../src /usr/local/include)
target_link_directories(rootofunity_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(rootofunity_tests gmp m ${ECM_LIB})
    add_dependencies(rootofunity_tests build_ecm)
else()
    target_link_libraries(rootofunity_tests gmp m)
endif()

# Phase G9: extension_autodetect — walk an expression and build its
# algebraic-extension compositum automatically.
add_executable(extension_autodetect_tests test_extension_autodetect.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(extension_autodetect_tests PRIVATE ../src /usr/local/include)
target_link_directories(extension_autodetect_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(extension_autodetect_tests gmp m ${ECM_LIB})
    add_dependencies(extension_autodetect_tests build_ecm)
else()
    target_link_libraries(extension_autodetect_tests gmp m)
endif()

# Phase G9: builtin integration tests for Extension -> Automatic on
# Cancel, Together, Apart, Factor, PolynomialGCD/LCM/Quotient/Remainder.
add_executable(extension_auto_builtins_tests test_extension_auto_builtins.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(extension_auto_builtins_tests PRIVATE ../src /usr/local/include)
target_link_directories(extension_auto_builtins_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(extension_auto_builtins_tests gmp m ${ECM_LIB})
    add_dependencies(extension_auto_builtins_tests build_ecm)
else()
    target_link_libraries(extension_auto_builtins_tests gmp m)
endif()

# Phase G9 / Phase C: Simplify with cube-root and higher-order
# algebraic generators (q > 2 inside simp_algebraic).
add_executable(simp_algebraic_cuberoot_tests test_simp_algebraic_cuberoot.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simp_algebraic_cuberoot_tests PRIVATE ../src /usr/local/include)
target_link_directories(simp_algebraic_cuberoot_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(simp_algebraic_cuberoot_tests gmp m ${ECM_LIB})
    add_dependencies(simp_algebraic_cuberoot_tests build_ecm)
else()
    target_link_libraries(simp_algebraic_cuberoot_tests gmp m)
endif()

add_executable(bpoly_tests test_bpoly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bpoly_tests PRIVATE ../src /usr/local/include)
target_link_directories(bpoly_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(bpoly_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(bpoly_tests gmp m)
endif()

add_executable(mpoly_tests test_mpoly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mpoly_tests PRIVATE ../src /usr/local/include)
target_link_directories(mpoly_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(mpoly_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(mpoly_tests gmp m)
endif()

add_executable(mvfactor3_tests test_mvfactor3.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mvfactor3_tests PRIVATE ../src /usr/local/include)
target_link_directories(mvfactor3_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(mvfactor3_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(mvfactor3_tests gmp m)
endif()

add_executable(mvfactor_tests test_mvfactor.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mvfactor_tests PRIVATE ../src /usr/local/include)
target_link_directories(mvfactor_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(mvfactor_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(mvfactor_tests gmp m)
endif()

add_executable(factor_terms_tests test_factor_terms.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_terms_tests PRIVATE ../src)

add_executable(rat_tests test_rat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rat_tests PRIVATE ../src)

add_executable(matfunc_tests test_matfunc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(matfunc_tests PRIVATE ../src)

add_executable(linalg_tests test_linalg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(linalg_tests PRIVATE ../src)

add_executable(permanent_tests test_permanent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(permanent_tests PRIVATE ../src)
if(USE_ECM)
    add_dependencies(permanent_tests build_ecm)
endif()

add_executable(hilbertmatrix_tests test_hilbertmatrix.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hilbertmatrix_tests PRIVATE ../src)
if(USE_ECM)
    add_dependencies(hilbertmatrix_tests build_ecm)
endif()
add_test(NAME hilbertmatrix_tests COMMAND hilbertmatrix_tests)

add_executable(hankelmatrix_tests test_hankelmatrix.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hankelmatrix_tests PRIVATE ../src)
if(USE_ECM)
    add_dependencies(hankelmatrix_tests build_ecm)
endif()
add_test(NAME hankelmatrix_tests COMMAND hankelmatrix_tests)

add_executable(diagonal_tests test_diagonal.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(diagonal_tests PRIVATE ../src)
if(USE_ECM)
    add_dependencies(diagonal_tests build_ecm)
endif()
add_test(NAME diagonal_tests COMMAND diagonal_tests)

add_executable(compile_linalg_tests test_compile_linalg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_linalg_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(compile_linalg_tests build_ecm)
endif()
add_test(NAME compile_linalg_tests COMMAND compile_linalg_tests)

add_executable(compile_transforms_tests test_compile_transforms.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_transforms_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(compile_transforms_tests build_ecm)
endif()
add_test(NAME compile_transforms_tests COMMAND compile_transforms_tests)

add_executable(compile_assoc_tests test_compile_assoc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_assoc_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(compile_assoc_tests build_ecm)
endif()
add_test(NAME compile_assoc_tests COMMAND compile_assoc_tests)

# In-place update paths (data-structure program): value semantics must survive
# aliasing, Block, and cached derived values.
add_executable(inplace_updates_tests test_inplace_updates.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(inplace_updates_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(inplace_updates_tests build_ecm)
endif()
add_test(NAME inplace_updates_tests COMMAND inplace_updates_tests)

# ds_ops registry: Length/Dimensions/Head/blank-head match answer as before.
add_executable(ds_ops_tests test_ds_ops.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ds_ops_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(ds_ops_tests build_ecm)
endif()
add_test(NAME ds_ops_tests COMMAND ds_ops_tests)

add_executable(toeplitzmatrix_tests test_toeplitzmatrix.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(toeplitzmatrix_tests PRIVATE ../src)
if(USE_ECM)
    add_dependencies(toeplitzmatrix_tests build_ecm)
endif()
add_test(NAME toeplitzmatrix_tests COMMAND toeplitzmatrix_tests)

add_executable(vandermondematrix_tests test_vandermondematrix.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(vandermondematrix_tests PRIVATE ../src)
if(USE_ECM)
    add_dependencies(vandermondematrix_tests build_ecm)
endif()
add_test(NAME vandermondematrix_tests COMMAND vandermondematrix_tests)

add_executable(nullspace_tests test_nullspace.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nullspace_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(nullspace_tests gmp m ${ECM_LIB})
    add_dependencies(nullspace_tests build_ecm)
else()
    target_link_libraries(nullspace_tests gmp m)
endif()
add_test(NAME nullspace_tests COMMAND nullspace_tests)

add_executable(nf_rowreduce_tests test_nf_rowreduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nf_rowreduce_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(nf_rowreduce_tests gmp m ${ECM_LIB})
    add_dependencies(nf_rowreduce_tests build_ecm)
else()
    target_link_libraries(nf_rowreduce_tests gmp m)
endif()
add_test(NAME nf_rowreduce_tests COMMAND nf_rowreduce_tests)

add_executable(matrank_tests test_matrank.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(matrank_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(matrank_tests gmp m ${ECM_LIB})
    add_dependencies(matrank_tests build_ecm)
else()
    target_link_libraries(matrank_tests gmp m)
endif()
add_test(NAME matrank_tests COMMAND matrank_tests)

add_executable(latticereduce_tests test_latticereduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(latticereduce_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(latticereduce_tests gmp m ${ECM_LIB})
    add_dependencies(latticereduce_tests build_ecm)
else()
    target_link_libraries(latticereduce_tests gmp m)
endif()
add_test(NAME latticereduce_tests COMMAND latticereduce_tests)

add_executable(minimalpolynomial_tests test_minimalpolynomial.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(minimalpolynomial_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(minimalpolynomial_tests gmp m ${ECM_LIB})
    add_dependencies(minimalpolynomial_tests build_ecm)
else()
    target_link_libraries(minimalpolynomial_tests gmp m)
endif()
add_test(NAME minimalpolynomial_tests COMMAND minimalpolynomial_tests)

add_executable(characteristicpolynomial_tests test_characteristicpolynomial.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(characteristicpolynomial_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(characteristicpolynomial_tests gmp m ${ECM_LIB})
    add_dependencies(characteristicpolynomial_tests build_ecm)
else()
    target_link_libraries(characteristicpolynomial_tests gmp m)
endif()
add_test(NAME characteristicpolynomial_tests COMMAND characteristicpolynomial_tests)

add_executable(interp_tests test_interp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(interp_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(interp_tests gmp m ${ECM_LIB})
    add_dependencies(interp_tests build_ecm)
else()
    target_link_libraries(interp_tests gmp m)
endif()
add_test(NAME interp_tests COMMAND interp_tests)

# InterpolatingFunction machine fast path (issue #205): per-table cache, packed
# NDSolve tables, scalar/packed/NDArray/Compile bit-equality, previous outputs.
add_executable(interp_fastpath_tests test_interp_fastpath.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(interp_fastpath_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(interp_fastpath_tests gmp m ${ECM_LIB})
    add_dependencies(interp_fastpath_tests build_ecm)
else()
    target_link_libraries(interp_fastpath_tests gmp m)
endif()
add_test(NAME interp_fastpath_tests COMMAND interp_fastpath_tests)

add_executable(interp_poly_tests test_interp_poly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(interp_poly_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(interp_poly_tests gmp m ${ECM_LIB})
    add_dependencies(interp_poly_tests build_ecm)
else()
    target_link_libraries(interp_poly_tests gmp m)
endif()
add_test(NAME interp_poly_tests COMMAND interp_poly_tests)

add_executable(findintegernullvector_tests test_findintegernullvector.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(findintegernullvector_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(findintegernullvector_tests gmp m ${ECM_LIB})
    add_dependencies(findintegernullvector_tests build_ecm)
else()
    target_link_libraries(findintegernullvector_tests gmp m)
endif()
add_test(NAME findintegernullvector_tests COMMAND findintegernullvector_tests)

add_executable(qrdecomposition_tests test_qrdecomposition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(qrdecomposition_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(qrdecomposition_tests gmp m ${ECM_LIB})
    add_dependencies(qrdecomposition_tests build_ecm)
else()
    target_link_libraries(qrdecomposition_tests gmp m)
endif()
add_test(NAME qrdecomposition_tests COMMAND qrdecomposition_tests)

# Phase-3 LAPACK machine-precision QR kernel coverage.  The shape /
# aspect-ratio / pivoting / fuzz matrix from tasks/qr_perf_plan.md §5.2.
# Same source set as qrdecomposition_tests; routed through qr_dispatch
# which picks the LAPACK kernel when USE_LAPACK is on.
add_executable(qrdecomposition_machine_tests test_qrdecomposition_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(qrdecomposition_machine_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(qrdecomposition_machine_tests gmp m ${ECM_LIB})
    add_dependencies(qrdecomposition_machine_tests build_ecm)
else()
    target_link_libraries(qrdecomposition_machine_tests gmp m)
endif()
add_test(NAME qrdecomposition_machine_tests COMMAND qrdecomposition_machine_tests)

# Phase-4 MPFR Householder kernel tests.  Cover the > 53-bit precision
# axis from tasks/qr_perf_plan.md §5.3.  Skip-cleanly under USE_MPFR=OFF.
add_executable(qrdecomposition_mpfr_tests test_qrdecomposition_mpfr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(qrdecomposition_mpfr_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(qrdecomposition_mpfr_tests gmp m ${ECM_LIB})
    add_dependencies(qrdecomposition_mpfr_tests build_ecm)
else()
    target_link_libraries(qrdecomposition_mpfr_tests gmp m)
endif()
add_test(NAME qrdecomposition_mpfr_tests COMMAND qrdecomposition_mpfr_tests)

# LUDecomposition unit tests -- symbolic core + the public {lu, p, c}
# contract.  Covers integer / rational / complex / symbolic / singular
# inputs through the symbolic Doolittle kernel.
add_executable(ludecomposition_tests test_ludecomposition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ludecomposition_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(ludecomposition_tests gmp m ${ECM_LIB})
    add_dependencies(ludecomposition_tests build_ecm)
else()
    target_link_libraries(ludecomposition_tests gmp m)
endif()
add_test(NAME ludecomposition_tests COMMAND ludecomposition_tests)

# LUDecomposition LAPACK machine-precision kernel coverage.
add_executable(ludecomposition_machine_tests test_ludecomposition_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ludecomposition_machine_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(ludecomposition_machine_tests gmp m ${ECM_LIB})
    add_dependencies(ludecomposition_machine_tests build_ecm)
else()
    target_link_libraries(ludecomposition_machine_tests gmp m)
endif()
add_test(NAME ludecomposition_machine_tests COMMAND ludecomposition_machine_tests)

# LUDecomposition MPFR kernel tests.  Skip-cleanly under USE_MPFR=OFF.
add_executable(ludecomposition_mpfr_tests test_ludecomposition_mpfr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ludecomposition_mpfr_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(ludecomposition_mpfr_tests gmp m ${ECM_LIB})
    add_dependencies(ludecomposition_mpfr_tests build_ecm)
else()
    target_link_libraries(ludecomposition_mpfr_tests gmp m)
endif()
add_test(NAME ludecomposition_mpfr_tests COMMAND ludecomposition_mpfr_tests)

# SingularValueDecomposition symbolic-path tests.
add_executable(singularvaluedecomposition_tests test_singularvaluedecomposition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(singularvaluedecomposition_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(singularvaluedecomposition_tests gmp m ${ECM_LIB})
    add_dependencies(singularvaluedecomposition_tests build_ecm)
else()
    target_link_libraries(singularvaluedecomposition_tests gmp m)
endif()
add_test(NAME singularvaluedecomposition_tests COMMAND singularvaluedecomposition_tests)

# SingularValueDecomposition LAPACK (machine-precision) tests.
add_executable(singularvaluedecomposition_machine_tests test_singularvaluedecomposition_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(singularvaluedecomposition_machine_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(singularvaluedecomposition_machine_tests gmp m ${ECM_LIB})
    add_dependencies(singularvaluedecomposition_machine_tests build_ecm)
else()
    target_link_libraries(singularvaluedecomposition_machine_tests gmp m)
endif()
add_test(NAME singularvaluedecomposition_machine_tests COMMAND singularvaluedecomposition_machine_tests)

# SingularValueDecomposition MPFR Jacobi tests.  Skip-cleanly under USE_MPFR=OFF.
add_executable(singularvaluedecomposition_mpfr_tests test_singularvaluedecomposition_mpfr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(singularvaluedecomposition_mpfr_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(singularvaluedecomposition_mpfr_tests gmp m ${ECM_LIB})
    add_dependencies(singularvaluedecomposition_mpfr_tests build_ecm)
else()
    target_link_libraries(singularvaluedecomposition_mpfr_tests gmp m)
endif()
add_test(NAME singularvaluedecomposition_mpfr_tests COMMAND singularvaluedecomposition_mpfr_tests)

# Phase-5 QR microbench.  NOT wired into add_test -- this is a spot-check
# tool that prints per-shape x precision wall time, not a CI gate.  Build
# it with `make bench_qr` then run `./bench_qr` after a perf-relevant
# change.
add_executable(bench_qr EXCLUDE_FROM_ALL bench_qr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bench_qr PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(bench_qr gmp m ${ECM_LIB})
    add_dependencies(bench_qr build_ecm)
else()
    target_link_libraries(bench_qr gmp m)
endif()

# LAPACK linkage smoke test (Phase 1 of QR perf plan).  Confirms that
# the configured BLAS/LAPACK distribution is callable from C and that
# mathilda_lapack_probe() returns the expected value under both
# USE_LAPACK=ON and OFF.
add_executable(lapack_tests test_lapack.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(lapack_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(lapack_tests gmp m ${ECM_LIB})
    add_dependencies(lapack_tests build_ecm)
else()
    target_link_libraries(lapack_tests gmp m)
endif()
add_test(NAME lapack_tests COMMAND lapack_tests)

# BLAS` / LAPACK` context builtins (blas_bridge.c / lapack_bridge.c).
add_executable(blas_tests test_blas.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(blas_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(blas_tests gmp m ${ECM_LIB})
    add_dependencies(blas_tests build_ecm)
else()
    target_link_libraries(blas_tests gmp m)
endif()
add_test(NAME blas_tests COMMAND blas_tests)

add_executable(lapack_builtin_tests test_lapack_builtin.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(lapack_builtin_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(lapack_builtin_tests gmp m ${ECM_LIB})
    add_dependencies(lapack_builtin_tests build_ecm)
else()
    target_link_libraries(lapack_builtin_tests gmp m)
endif()
add_test(NAME lapack_builtin_tests COMMAND lapack_builtin_tests)

add_executable(conjugate_transpose_tests test_conjugate_transpose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(conjugate_transpose_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(conjugate_transpose_tests gmp m ${ECM_LIB})
    add_dependencies(conjugate_transpose_tests build_ecm)
else()
    target_link_libraries(conjugate_transpose_tests gmp m)
endif()
add_test(NAME conjugate_transpose_tests COMMAND conjugate_transpose_tests)

add_executable(hermitian_matrix_q_tests test_hermitian_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hermitian_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(hermitian_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(hermitian_matrix_q_tests build_ecm)
else()
    target_link_libraries(hermitian_matrix_q_tests gmp m)
endif()
add_test(NAME hermitian_matrix_q_tests COMMAND hermitian_matrix_q_tests)

add_executable(symmetric_matrix_q_tests test_symmetric_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(symmetric_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(symmetric_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(symmetric_matrix_q_tests build_ecm)
else()
    target_link_libraries(symmetric_matrix_q_tests gmp m)
endif()
add_test(NAME symmetric_matrix_q_tests COMMAND symmetric_matrix_q_tests)

add_executable(square_matrix_q_tests test_square_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(square_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(square_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(square_matrix_q_tests build_ecm)
else()
    target_link_libraries(square_matrix_q_tests gmp m)
endif()
add_test(NAME square_matrix_q_tests COMMAND square_matrix_q_tests)

add_executable(diagonal_matrix_q_tests test_diagonal_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(diagonal_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(diagonal_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(diagonal_matrix_q_tests build_ecm)
else()
    target_link_libraries(diagonal_matrix_q_tests gmp m)
endif()
add_test(NAME diagonal_matrix_q_tests COMMAND diagonal_matrix_q_tests)

add_executable(upper_triangular_matrix_q_tests test_upper_triangular_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(upper_triangular_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(upper_triangular_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(upper_triangular_matrix_q_tests build_ecm)
else()
    target_link_libraries(upper_triangular_matrix_q_tests gmp m)
endif()
add_test(NAME upper_triangular_matrix_q_tests COMMAND upper_triangular_matrix_q_tests)

add_executable(positive_definite_matrix_q_tests test_positive_definite_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(positive_definite_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(positive_definite_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(positive_definite_matrix_q_tests build_ecm)
else()
    target_link_libraries(positive_definite_matrix_q_tests gmp m)
endif()
add_test(NAME positive_definite_matrix_q_tests COMMAND positive_definite_matrix_q_tests)

add_executable(negative_definite_matrix_q_tests test_negative_definite_matrix_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(negative_definite_matrix_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(negative_definite_matrix_q_tests gmp m ${ECM_LIB})
    add_dependencies(negative_definite_matrix_q_tests build_ecm)
else()
    target_link_libraries(negative_definite_matrix_q_tests gmp m)
endif()
add_test(NAME negative_definite_matrix_q_tests COMMAND negative_definite_matrix_q_tests)

add_executable(normalize_tests test_normalize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(normalize_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(normalize_tests gmp m ${ECM_LIB})
    add_dependencies(normalize_tests build_ecm)
else()
    target_link_libraries(normalize_tests gmp m)
endif()
add_test(NAME normalize_tests COMMAND normalize_tests)

add_executable(integer_digits_tests test_integer_digits.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integer_digits_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integer_digits_tests gmp m ${ECM_LIB})
    add_dependencies(integer_digits_tests build_ecm)
else()
    target_link_libraries(integer_digits_tests gmp m)
endif()
add_test(NAME integer_digits_tests COMMAND integer_digits_tests)

add_executable(real_digits_tests test_real_digits.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(real_digits_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(real_digits_tests gmp m ${ECM_LIB})
    add_dependencies(real_digits_tests build_ecm)
else()
    target_link_libraries(real_digits_tests gmp m)
endif()
add_test(NAME real_digits_tests COMMAND real_digits_tests)

add_executable(mantissa_exponent_tests test_mantissa_exponent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mantissa_exponent_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mantissa_exponent_tests gmp m ${ECM_LIB})
    add_dependencies(mantissa_exponent_tests build_ecm)
else()
    target_link_libraries(mantissa_exponent_tests gmp m)
endif()
add_test(NAME mantissa_exponent_tests COMMAND mantissa_exponent_tests)

add_executable(real_exponent_tests test_real_exponent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(real_exponent_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(real_exponent_tests gmp m ${ECM_LIB})
    add_dependencies(real_exponent_tests build_ecm)
else()
    target_link_libraries(real_exponent_tests gmp m)
endif()
add_test(NAME real_exponent_tests COMMAND real_exponent_tests)

add_executable(numberform_tests test_numberform.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numberform_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(numberform_tests gmp m ${ECM_LIB})
    add_dependencies(numberform_tests build_ecm)
else()
    target_link_libraries(numberform_tests gmp m)
endif()
add_test(NAME numberform_tests COMMAND numberform_tests)

add_executable(parser_precision_tests test_parser_precision.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parser_precision_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parser_precision_tests gmp m ${ECM_LIB})
    add_dependencies(parser_precision_tests build_ecm)
else()
    target_link_libraries(parser_precision_tests gmp m)
endif()
add_test(NAME parser_precision_tests COMMAND parser_precision_tests)

add_executable(integer_length_tests test_integer_length.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integer_length_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integer_length_tests gmp m ${ECM_LIB})
    add_dependencies(integer_length_tests build_ecm)
else()
    target_link_libraries(integer_length_tests gmp m)
endif()
add_test(NAME integer_length_tests COMMAND integer_length_tests)

add_executable(bitwise_tests test_bitwise.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bitwise_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(bitwise_tests gmp m ${ECM_LIB})
    add_dependencies(bitwise_tests build_ecm)
else()
    target_link_libraries(bitwise_tests gmp m)
endif()
add_test(NAME bitwise_tests COMMAND bitwise_tests)

add_executable(digit_count_tests test_digit_count.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(digit_count_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(digit_count_tests gmp m ${ECM_LIB})
    add_dependencies(digit_count_tests build_ecm)
else()
    target_link_libraries(digit_count_tests gmp m)
endif()
add_test(NAME digit_count_tests COMMAND digit_count_tests)

add_executable(digit_sum_tests test_digit_sum.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(digit_sum_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(digit_sum_tests gmp m ${ECM_LIB})
    add_dependencies(digit_sum_tests build_ecm)
else()
    target_link_libraries(digit_sum_tests gmp m)
endif()
add_test(NAME digit_sum_tests COMMAND digit_sum_tests)

add_executable(from_digits_tests test_from_digits.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(from_digits_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(from_digits_tests gmp m ${ECM_LIB})
    add_dependencies(from_digits_tests build_ecm)
else()
    target_link_libraries(from_digits_tests gmp m)
endif()
add_test(NAME from_digits_tests COMMAND from_digits_tests)

add_executable(integer_exponent_tests test_integer_exponent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integer_exponent_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integer_exponent_tests gmp m ${ECM_LIB})
    add_dependencies(integer_exponent_tests build_ecm)
else()
    target_link_libraries(integer_exponent_tests gmp m)
endif()
add_test(NAME integer_exponent_tests COMMAND integer_exponent_tests)

add_executable(extended_gcd_tests test_extended_gcd.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(extended_gcd_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(extended_gcd_tests gmp m ${ECM_LIB})
    add_dependencies(extended_gcd_tests build_ecm)
else()
    target_link_libraries(extended_gcd_tests gmp m)
endif()
add_test(NAME extended_gcd_tests COMMAND extended_gcd_tests)

add_executable(chinese_remainder_tests test_chinese_remainder.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(chinese_remainder_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(chinese_remainder_tests gmp m ${ECM_LIB})
    add_dependencies(chinese_remainder_tests build_ecm)
else()
    target_link_libraries(chinese_remainder_tests gmp m)
endif()
add_test(NAME chinese_remainder_tests COMMAND chinese_remainder_tests)

add_executable(crypto_heads_tests test_crypto_heads.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(crypto_heads_tests PRIVATE ../src)
target_link_libraries(crypto_heads_tests gmp m)
add_test(NAME crypto_heads_tests COMMAND crypto_heads_tests)
add_executable(jit_tests test_jit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(jit_tests PRIVATE ../src)
target_link_libraries(jit_tests gmp m)
add_test(NAME jit_tests COMMAND jit_tests)
add_executable(eval_fused_tests test_eval_fused.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eval_fused_tests PRIVATE ../src)
target_link_libraries(eval_fused_tests gmp m)
add_test(NAME eval_fused_tests COMMAND eval_fused_tests)

add_executable(jacobisymbol_tests test_jacobisymbol.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(jacobisymbol_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(jacobisymbol_tests gmp m ${ECM_LIB})
    add_dependencies(jacobisymbol_tests build_ecm)
else()
    target_link_libraries(jacobisymbol_tests gmp m)
endif()
add_test(NAME jacobisymbol_tests COMMAND jacobisymbol_tests)

add_executable(integer_partitions_tests test_integer_partitions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integer_partitions_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integer_partitions_tests gmp m ${ECM_LIB})
    add_dependencies(integer_partitions_tests build_ecm)
else()
    target_link_libraries(integer_partitions_tests gmp m)
endif()
add_test(NAME integer_partitions_tests COMMAND integer_partitions_tests)

add_executable(partitionsp_tests test_partitionsp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(partitionsp_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(partitionsp_tests gmp m ${ECM_LIB})
    add_dependencies(partitionsp_tests build_ecm)
else()
    target_link_libraries(partitionsp_tests gmp m)
endif()
add_test(NAME partitionsp_tests COMMAND partitionsp_tests)

add_executable(partitionsq_tests test_partitionsq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(partitionsq_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(partitionsq_tests gmp m ${ECM_LIB})
    add_dependencies(partitionsq_tests build_ecm)
else()
    target_link_libraries(partitionsq_tests gmp m)
endif()
add_test(NAME partitionsq_tests COMMAND partitionsq_tests)

add_executable(integer_string_tests test_integer_string.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integer_string_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integer_string_tests gmp m ${ECM_LIB})
    add_dependencies(integer_string_tests build_ecm)
else()
    target_link_libraries(integer_string_tests gmp m)
endif()
add_test(NAME integer_string_tests COMMAND integer_string_tests)

add_executable(machine_number_q_tests test_machine_number_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(machine_number_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(machine_number_q_tests gmp m ${ECM_LIB})
    add_dependencies(machine_number_q_tests build_ecm)
else()
    target_link_libraries(machine_number_q_tests gmp m)
endif()
add_test(NAME machine_number_q_tests COMMAND machine_number_q_tests)

add_executable(eigen_tests test_eigen.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eigen_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(eigen_tests gmp m ${ECM_LIB})
    add_dependencies(eigen_tests build_ecm)
else()
    target_link_libraries(eigen_tests gmp m)
endif()
add_test(NAME eigen_tests COMMAND eigen_tests)

add_executable(jordandecomp_tests test_jordandecomp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(jordandecomp_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(jordandecomp_tests gmp m ${ECM_LIB})
    add_dependencies(jordandecomp_tests build_ecm)
else()
    target_link_libraries(jordandecomp_tests gmp m)
endif()
add_test(NAME jordandecomp_tests COMMAND jordandecomp_tests)

add_executable(schurdecomp_tests test_schurdecomp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(schurdecomp_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(schurdecomp_tests gmp m ${ECM_LIB})
    add_dependencies(schurdecomp_tests build_ecm)
else()
    target_link_libraries(schurdecomp_tests gmp m)
endif()
add_test(NAME schurdecomp_tests COMMAND schurdecomp_tests)

add_executable(eigensystem_tests test_eigensystem.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eigensystem_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(eigensystem_tests gmp m ${ECM_LIB})
    add_dependencies(eigensystem_tests build_ecm)
else()
    target_link_libraries(eigensystem_tests gmp m)
endif()

add_executable(hessenberg_tests test_hessenberg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hessenberg_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(hessenberg_tests gmp m ${ECM_LIB})
    add_dependencies(hessenberg_tests build_ecm)
else()
    target_link_libraries(hessenberg_tests gmp m)
endif()

add_executable(orthogonalize_tests test_orthogonalize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(orthogonalize_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(orthogonalize_tests gmp m ${ECM_LIB})
    add_dependencies(orthogonalize_tests build_ecm)
else()
    target_link_libraries(orthogonalize_tests gmp m)
endif()

add_executable(minors_adjugate_tests test_minors_adjugate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(minors_adjugate_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(minors_adjugate_tests gmp m ${ECM_LIB})
    add_dependencies(minors_adjugate_tests build_ecm)
else()
    target_link_libraries(minors_adjugate_tests gmp m)
endif()

add_executable(singularvaluelist_tests test_singularvaluelist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(singularvaluelist_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(singularvaluelist_tests gmp m ${ECM_LIB})
    add_dependencies(singularvaluelist_tests build_ecm)
else()
    target_link_libraries(singularvaluelist_tests gmp m)
endif()

add_executable(cholesky_tests test_cholesky.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cholesky_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(cholesky_tests gmp m ${ECM_LIB})
    add_dependencies(cholesky_tests build_ecm)
else()
    target_link_libraries(cholesky_tests gmp m)
endif()

add_executable(mateigen_direct_tests test_mateigen_direct.c eigen_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mateigen_direct_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mateigen_direct_tests gmp m ${ECM_LIB})
    add_dependencies(mateigen_direct_tests build_ecm)
else()
    target_link_libraries(mateigen_direct_tests gmp m)
endif()
add_test(NAME mateigen_direct_tests COMMAND mateigen_direct_tests)

add_executable(mateigen_arnoldi_tests test_mateigen_arnoldi.c eigen_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mateigen_arnoldi_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mateigen_arnoldi_tests gmp m ${ECM_LIB})
    add_dependencies(mateigen_arnoldi_tests build_ecm)
else()
    target_link_libraries(mateigen_arnoldi_tests gmp m)
endif()
add_test(NAME mateigen_arnoldi_tests COMMAND mateigen_arnoldi_tests)

add_executable(mateigen_banded_tests test_mateigen_banded.c eigen_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mateigen_banded_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mateigen_banded_tests gmp m ${ECM_LIB})
    add_dependencies(mateigen_banded_tests build_ecm)
else()
    target_link_libraries(mateigen_banded_tests gmp m)
endif()
add_test(NAME mateigen_banded_tests COMMAND mateigen_banded_tests)

add_executable(mateigen_feast_tests test_mateigen_feast.c eigen_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mateigen_feast_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mateigen_feast_tests gmp m ${ECM_LIB})
    add_dependencies(mateigen_feast_tests build_ecm)
else()
    target_link_libraries(mateigen_feast_tests gmp m)
endif()
add_test(NAME mateigen_feast_tests COMMAND mateigen_feast_tests)

add_executable(mp_linalg_tests test_mp_linalg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mp_linalg_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mp_linalg_tests gmp m ${ECM_LIB})
    add_dependencies(mp_linalg_tests build_ecm)
else()
    target_link_libraries(mp_linalg_tests gmp m)
endif()
add_test(NAME mp_linalg_tests COMMAND mp_linalg_tests)

add_executable(linearsolve_tests test_linearsolve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(linearsolve_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(linearsolve_tests gmp m ${ECM_LIB})
    add_dependencies(linearsolve_tests build_ecm)
else()
    target_link_libraries(linearsolve_tests gmp m)
endif()
add_test(NAME linearsolve_tests COMMAND linearsolve_tests)

add_executable(matsol_methods_tests test_matsol_methods.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(matsol_methods_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(matsol_methods_tests gmp m ${ECM_LIB})
    add_dependencies(matsol_methods_tests build_ecm)
else()
    target_link_libraries(matsol_methods_tests gmp m)
endif()
add_test(NAME matsol_methods_tests COMMAND matsol_methods_tests)

add_executable(matinv_tests test_matinv.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(matinv_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(matinv_tests gmp m ${ECM_LIB})
    add_dependencies(matinv_tests build_ecm)
else()
    target_link_libraries(matinv_tests gmp m)
endif()
add_test(NAME matinv_tests COMMAND matinv_tests)

add_executable(matinv_methods_tests test_matinv_methods.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(matinv_methods_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(matinv_methods_tests gmp m ${ECM_LIB})
    add_dependencies(matinv_methods_tests build_ecm)
else()
    target_link_libraries(matinv_methods_tests gmp m)
endif()
add_test(NAME matinv_methods_tests COMMAND matinv_methods_tests)

add_executable(matlstsq_tests test_matlstsq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(matlstsq_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(matlstsq_tests gmp m ${ECM_LIB})
    add_dependencies(matlstsq_tests build_ecm)
else()
    target_link_libraries(matlstsq_tests gmp m)
endif()
add_test(NAME matlstsq_tests COMMAND matlstsq_tests)

add_executable(parfrac_tests test_parfrac.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parfrac_tests PRIVATE ../src)

add_executable(ratfun_tests test_ratfun.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ratfun_tests PRIVATE ../src)

add_executable(contfrac_tests test_contfrac.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(contfrac_tests PRIVATE ../src)

add_executable(polymod_tests test_polymod.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(polymod_tests PRIVATE ../src)

add_executable(bigint_tests test_bigint.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bigint_tests PRIVATE ../src /usr/local/include)
target_link_directories(bigint_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(bigint_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(bigint_tests gmp m)
endif()

add_executable(expr_sharing_tests test_expr_sharing.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expr_sharing_tests PRIVATE ../src /usr/local/include)
target_link_directories(expr_sharing_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(expr_sharing_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(expr_sharing_tests gmp m)
endif()

add_executable(expr_pool_tests test_expr_pool.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expr_pool_tests PRIVATE ../src /usr/local/include)
target_link_directories(expr_pool_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(expr_pool_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(expr_pool_tests gmp m)
endif()

add_executable(eval_timestamps_tests test_eval_timestamps.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eval_timestamps_tests PRIVATE ../src /usr/local/include)
target_link_directories(eval_timestamps_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(eval_timestamps_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(eval_timestamps_tests gmp m)
endif()

add_executable(eval_eager_exit_tests test_eval_eager_exit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eval_eager_exit_tests PRIVATE ../src /usr/local/include)
target_link_directories(eval_eager_exit_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(eval_eager_exit_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(eval_eager_exit_tests gmp m)
endif()

add_executable(rule_dispatch_tests test_rule_dispatch.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rule_dispatch_tests PRIVATE ../src /usr/local/include)
target_link_directories(rule_dispatch_tests PRIVATE /usr/local/lib)
if(USE_ECM)
    target_link_libraries(rule_dispatch_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(rule_dispatch_tests gmp m)
endif()

add_executable(integrals_tests test_integrals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrals_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrals_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrals_tests gmp m)
endif()

add_executable(integrate_dispatch_tests test_integrate_dispatch.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_dispatch_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_dispatch_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_dispatch_tests gmp m)
endif()

add_executable(integrate_derivdivides_tests test_integrate_derivdivides.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_derivdivides_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_derivdivides_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_derivdivides_tests gmp m)
endif()
add_test(NAME integrate_derivdivides_tests COMMAND integrate_derivdivides_tests)

add_executable(parallelmixedspecial_tests test_parallelmixedspecial.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixedspecial_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parallelmixedspecial_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(parallelmixedspecial_tests gmp m)
endif()
add_test(NAME parallelmixedspecial_tests COMMAND parallelmixedspecial_tests)

# The public entry ParallelMixed`ParallelIntegrateSpecial (cold-session load,
# "Details", the G4 declines, EllipticPi); label integrate-family by its prefix.
add_executable(parallelmixed_special_entry_tests test_parallelmixed_special_entry.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixed_special_entry_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parallelmixed_special_entry_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(parallelmixed_special_entry_tests gmp m)
endif()
add_test(NAME parallelmixed_special_entry_tests COMMAND parallelmixed_special_entry_tests)

add_executable(parallelmixedtower_tests test_parallelmixedtower.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixedtower_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parallelmixedtower_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(parallelmixedtower_tests gmp m)
endif()
add_test(NAME parallelmixedtower_tests COMMAND parallelmixedtower_tests)

# The presentation of the parallel integrator's answers: a real elliptic
# modulus for a cubic with one real root, answers in x and Sqrt[q], logs merged.
add_executable(parallelmixed_presentation_tests test_parallelmixed_presentation.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixed_presentation_tests PRIVATE ../src)
add_test(NAME parallelmixed_presentation_tests COMMAND parallelmixed_presentation_tests)
add_executable(parallelmixed_data_tests test_parallelmixed_data.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixed_data_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parallelmixed_data_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(parallelmixed_data_tests gmp m)
endif()
add_test(NAME parallelmixed_data_tests COMMAND parallelmixed_data_tests)
# Trager consulted first on one radical (report G8): index >= 3 certificates at
# once, no certificate search on an integral Trager proves elementary.
add_executable(parallelmixed_declines_tests test_parallelmixed_declines.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixed_declines_tests PRIVATE ../src)
add_test(NAME parallelmixed_declines_tests COMMAND parallelmixed_declines_tests)

add_executable(integrate_risch_transcendental_tests test_integrate_risch_transcendental.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_risch_transcendental_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_risch_transcendental_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_risch_transcendental_tests gmp m)
endif()
add_test(NAME integrate_risch_transcendental_tests COMMAND integrate_risch_transcendental_tests)

add_executable(integrate_linrad_tests test_integrate_linrad.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_linrad_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_linrad_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_linrad_tests gmp m)
endif()
add_test(NAME integrate_linrad_tests COMMAND integrate_linrad_tests)

add_executable(integrate_quadrad_tests test_integrate_quadrad.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_quadrad_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_quadrad_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_quadrad_tests gmp m)
endif()
add_test(NAME integrate_quadrad_tests COMMAND integrate_quadrad_tests)

add_executable(integrate_linratiorad_tests test_integrate_linratiorad.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_linratiorad_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_linratiorad_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_linratiorad_tests gmp m)
endif()
add_test(NAME integrate_linratiorad_tests COMMAND integrate_linratiorad_tests)

add_executable(integrate_chebychev_tests test_integrate_chebychev.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_chebychev_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_chebychev_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_chebychev_tests gmp m)
endif()
add_test(NAME integrate_chebychev_tests COMMAND integrate_chebychev_tests)

add_executable(integrate_goursat_tests test_integrate_goursat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_goursat_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_goursat_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_goursat_tests gmp m)
endif()
add_test(NAME integrate_goursat_tests COMMAND integrate_goursat_tests)

# One source, three topic suites (GG_SUITE; see the comment above main in the
# source): the single executable ran 80-110 s, past test_utils.h's alarm(120)
# under load.
set(_gg_suites integrate_generalised_goursat integrate_generalised_goursat_fields
    integrate_generalised_goursat_bench265)
foreach(_gg_idx 1 2 3)
    math(EXPR _gg_pos "${_gg_idx} - 1")
    list(GET _gg_suites ${_gg_pos} _gg)
    add_executable(${_gg}_tests test_integrate_generalised_goursat.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(${_gg}_tests PRIVATE ../src)
    target_compile_definitions(${_gg}_tests PRIVATE GG_SUITE=${_gg_idx})
    if(USE_ECM)
        target_link_libraries(${_gg}_tests gmp m ${ECM_LIB})
    else()
        target_link_libraries(${_gg}_tests gmp m)
    endif()
    add_test(NAME ${_gg}_tests COMMAND ${_gg}_tests)
endforeach()

# GeneralisedGunther (src/internal/gunther): one source, two topic suites
# (GU_SUITE; see the comment at the top of the source), each well under 60 s.
set(_gu_suites integrate_generalised_gunther integrate_generalised_gunther_fields)
foreach(_gu_idx 1 2)
    math(EXPR _gu_pos "${_gu_idx} - 1")
    list(GET _gu_suites ${_gu_pos} _gu)
    add_executable(${_gu}_tests test_integrate_generalised_gunther.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(${_gu}_tests PRIVATE ../src)
    target_compile_definitions(${_gu}_tests PRIVATE GU_SUITE=${_gu_idx})
    if(USE_ECM)
        target_link_libraries(${_gu}_tests gmp m ${ECM_LIB})
    else()
        target_link_libraries(${_gu}_tests gmp m)
    endif()
    add_test(NAME ${_gu}_tests COMMAND ${_gu}_tests)
endforeach()

# LaurentPolynomialReduction (src/internal/laurent): the unit tests and the two
# suites of arXiv:2004.04910 (tests/data/laurent), about 10 s.
add_executable(integrate_laurent_tests test_integrate_laurent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_laurent_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_laurent_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_laurent_tests gmp m)
endif()
add_test(NAME integrate_laurent_tests COMMAND integrate_laurent_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/laurent)

add_executable(generalised_goursat_stress_tests test_generalised_goursat_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(generalised_goursat_stress_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(generalised_goursat_stress_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(generalised_goursat_stress_tests gmp m)
endif()
add_test(NAME generalised_goursat_stress_tests COMMAND generalised_goursat_stress_tests
         WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_executable(integrate_newton_leibniz_tests test_integrate_newton_leibniz.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_newton_leibniz_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_newton_leibniz_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_newton_leibniz_tests gmp m)
endif()
add_test(NAME integrate_newton_leibniz_tests COMMAND integrate_newton_leibniz_tests)

add_executable(integrate_decimal_piecewise_tests test_integrate_decimal_piecewise.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_decimal_piecewise_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_decimal_piecewise_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_decimal_piecewise_tests gmp m)
endif()
add_test(NAME integrate_decimal_piecewise_tests COMMAND integrate_decimal_piecewise_tests)

add_executable(integrate_piecewise_tests test_integrate_piecewise.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_piecewise_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_piecewise_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_piecewise_tests gmp m)
endif()

add_executable(integrate_line_tests test_integrate_line.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_line_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_line_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_line_tests gmp m)
endif()
add_test(NAME integrate_line_tests COMMAND integrate_line_tests)

add_executable(integrate_residue_tests test_integrate_residue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_residue_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_residue_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_residue_tests gmp m)
endif()
add_test(NAME integrate_residue_tests COMMAND integrate_residue_tests)

add_executable(integrate_symmetry_tests test_integrate_symmetry.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_symmetry_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_symmetry_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_symmetry_tests gmp m)
endif()
add_test(NAME integrate_symmetry_tests COMMAND integrate_symmetry_tests)

add_executable(integrate_logsubst_tests test_integrate_logsubst.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_logsubst_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_logsubst_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_logsubst_tests gmp m)
endif()
add_test(NAME integrate_logsubst_tests COMMAND integrate_logsubst_tests)

add_executable(integrate_glasser_tests test_integrate_glasser.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_glasser_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_glasser_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_glasser_tests gmp m)
endif()
add_test(NAME integrate_glasser_tests COMMAND integrate_glasser_tests)

add_executable(integrate_residue_critical_tests test_integrate_residue_critical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_residue_critical_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_residue_critical_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_residue_critical_tests gmp m)
endif()
add_test(NAME integrate_residue_critical_tests COMMAND integrate_residue_critical_tests)

# One executable, one ctest group per argument (as the trager_param_round3
# suites), each well under the 120 s alarm: the former part 1 took 95 s alone.
add_executable(integrate_gr132_tests test_integrate_gr132.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_gr132_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_gr132_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_gr132_tests gmp m)
endif()
# (the first group carries the executable's name, so the auto-registration at
# the end of this file does not add a whole-suite run as well)
add_test(NAME integrate_gr132_tests COMMAND integrate_gr132_tests ei)
foreach(grp branch poles structure)
    add_test(NAME integrate_gr132_${grp}_tests COMMAND integrate_gr132_tests ${grp})
endforeach()

add_executable(integrate_principalvalue_tests test_integrate_principalvalue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_principalvalue_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_principalvalue_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_principalvalue_tests gmp m)
endif()
add_test(NAME integrate_principalvalue_tests COMMAND integrate_principalvalue_tests)

add_executable(integrate_divergent_tests test_integrate_divergent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_divergent_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_divergent_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_divergent_tests gmp m)
endif()
add_test(NAME integrate_divergent_tests COMMAND integrate_divergent_tests)

add_executable(integrate_osclog_tests test_integrate_osclog.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_osclog_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_osclog_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_osclog_tests gmp m)
endif()
add_test(NAME integrate_osclog_tests COMMAND integrate_osclog_tests)

add_executable(integrate_beta_tests test_integrate_beta.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_beta_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_beta_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_beta_tests gmp m)
endif()
add_test(NAME integrate_beta_tests COMMAND integrate_beta_tests)

add_executable(integrate_intrep_tests test_integrate_intrep.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_intrep_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_intrep_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_intrep_tests gmp m)
endif()
add_test(NAME integrate_intrep_tests COMMAND integrate_intrep_tests)

add_executable(integrate_diffunderint_tests test_integrate_diffunderint.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_diffunderint_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_diffunderint_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_diffunderint_tests gmp m)
endif()
add_test(NAME integrate_diffunderint_tests COMMAND integrate_diffunderint_tests)

add_executable(integrate_ramanujan_tests test_integrate_ramanujan.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_ramanujan_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_ramanujan_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_ramanujan_tests gmp m)
endif()
add_test(NAME integrate_ramanujan_tests COMMAND integrate_ramanujan_tests)

add_executable(residue_tests test_residue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(residue_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(residue_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(residue_tests gmp m)
endif()
add_test(NAME residue_tests COMMAND residue_tests)

add_executable(integrate_jeffrey_tests test_integrate_jeffrey.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_jeffrey_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_jeffrey_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(integrate_jeffrey_tests gmp m)
endif()
add_test(NAME integrate_jeffrey_tests COMMAND integrate_jeffrey_tests)

add_executable(condition_downvalue_tests test_condition_downvalue.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(condition_downvalue_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(condition_downvalue_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(condition_downvalue_tests gmp m)
endif()

add_executable(dispatch_slot_keys_tests test_dispatch_slot_keys.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dispatch_slot_keys_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(dispatch_slot_keys_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(dispatch_slot_keys_tests gmp m)
endif()

add_executable(exponent_generators_tests test_exponent_generators.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(exponent_generators_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(exponent_generators_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(exponent_generators_tests gmp m)
endif()

add_executable(parametric_solve_tests test_parametric_solve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parametric_solve_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parametric_solve_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(parametric_solve_tests gmp m)
endif()

add_executable(patterned_head_backtrack_tests test_patterned_head_backtrack.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(patterned_head_backtrack_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(patterned_head_backtrack_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(patterned_head_backtrack_tests gmp m)
endif()

add_executable(equal_symbolic_sides_tests test_equal_symbolic_sides.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(equal_symbolic_sides_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(equal_symbolic_sides_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(equal_symbolic_sides_tests gmp m)
endif()

add_executable(compound_variables_tests test_compound_variables.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compound_variables_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(compound_variables_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(compound_variables_tests gmp m)
endif()

add_executable(powerexpand_polygamma_tests test_powerexpand_polygamma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(powerexpand_polygamma_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(powerexpand_polygamma_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(powerexpand_polygamma_tests gmp m)
endif()

add_executable(factor_sign_convention_tests test_factor_sign_convention.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factor_sign_convention_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(factor_sign_convention_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(factor_sign_convention_tests gmp m)
endif()

add_executable(inputform_layout_tests test_inputform_layout.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(inputform_layout_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(inputform_layout_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(inputform_layout_tests gmp m)
endif()

add_executable(grtable_tests test_grtable.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(grtable_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(grtable_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(grtable_tests gmp m)
endif()

add_executable(d_multilinear_tests test_d_multilinear.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(d_multilinear_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(d_multilinear_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(d_multilinear_tests gmp m)
endif()

add_executable(times_power_base_tests test_times_power_base.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(times_power_base_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(times_power_base_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(times_power_base_tests gmp m)
endif()

add_executable(numeric_literals_log_tests test_numeric_literals_log.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_literals_log_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(numeric_literals_log_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(numeric_literals_log_tests gmp m)
endif()

add_executable(roots_apart_extension_tests test_roots_apart_extension.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(roots_apart_extension_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(roots_apart_extension_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(roots_apart_extension_tests gmp m)
endif()

add_executable(det_expand_simplify_eqs_tests test_det_expand_simplify_eqs.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(det_expand_simplify_eqs_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(det_expand_simplify_eqs_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(det_expand_simplify_eqs_tests gmp m)
endif()

add_executable(rational_function_q_tests test_rational_function_q.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rational_function_q_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(rational_function_q_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(rational_function_q_tests gmp m)
endif()

add_executable(thread_not_refine_tests test_thread_not_refine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(thread_not_refine_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(thread_not_refine_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(thread_not_refine_tests gmp m)
endif()

add_executable(diracdelta_normal_tests test_diracdelta_normal.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(diracdelta_normal_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(diracdelta_normal_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(diracdelta_normal_tests gmp m)
endif()

add_executable(feyncalc_round12_tests test_feyncalc_round12.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(feyncalc_round12_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(feyncalc_round12_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(feyncalc_round12_tests gmp m)
endif()
add_executable(feyncalc_round13_tests test_feyncalc_round13.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(feyncalc_round13_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(feyncalc_round13_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(feyncalc_round13_tests gmp m)
endif()

add_executable(experimental_ec_tests test_experimental_ec.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(experimental_ec_tests PRIVATE ../src)
target_link_libraries(experimental_ec_tests gmp m)
add_test(NAME experimental_ec_tests COMMAND experimental_ec_tests)
add_executable(experimental_diractr_tests test_experimental_diractr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(experimental_diractr_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(experimental_diractr_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(experimental_diractr_tests gmp m)
endif()

add_executable(feyncalc_round14_tests test_feyncalc_round14.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(feyncalc_round14_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(feyncalc_round14_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(feyncalc_round14_tests gmp m)
endif()

add_executable(separable_decomposition_tests test_separable_decomposition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(separable_decomposition_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(separable_decomposition_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(separable_decomposition_tests gmp m)
endif()

add_executable(match_order_tests test_match_order.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(match_order_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(match_order_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(match_order_tests gmp m)
endif()

add_executable(match_descriptor_tests test_match_descriptor.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(match_descriptor_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(match_descriptor_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(match_descriptor_tests gmp m)
endif()

add_executable(issues_120_121_tests test_issues_120_121.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(issues_120_121_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(issues_120_121_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(issues_120_121_tests gmp m)
endif()

add_executable(issues_122_124_tests test_issues_122_124.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(issues_122_124_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(issues_122_124_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(issues_122_124_tests gmp m)
endif()

add_executable(issue_146_tests test_issue_146.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(issue_146_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(issue_146_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(issue_146_tests gmp m)
endif()

add_executable(nasser_2026_11_tests test_nasser_2026_11.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nasser_2026_11_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(nasser_2026_11_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(nasser_2026_11_tests gmp m)
endif()

add_executable(print_tests test_print.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(print_tests PRIVATE ../src)

add_executable(graphics_sampling_tests test_graphics_sampling.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(graphics_sampling_tests m)
target_include_directories(graphics_sampling_tests PRIVATE ../src ../src/graphics)
add_test(NAME graphics_sampling_tests COMMAND graphics_sampling_tests)

add_executable(graphics_tests test_graphics.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(graphics_tests PRIVATE ../src ../src/graphics)
add_test(NAME graphics_tests COMMAND graphics_tests)

add_executable(plot_range_tests test_plot_range.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot_range_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot_range_tests COMMAND plot_range_tests)
add_executable(plot_range_discrete_tests test_plot_range_discrete.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot_range_discrete_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot_range_discrete_tests COMMAND plot_range_discrete_tests)

add_executable(plot_range_fields_tests test_plot_range_fields.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot_range_fields_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot_range_fields_tests COMMAND plot_range_fields_tests)
add_executable(plot_range_complex_tests test_plot_range_complex.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot_range_complex_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot_range_complex_tests COMMAND plot_range_complex_tests)

add_executable(plot_range_3d_tests test_plot_range_3d.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot_range_3d_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot_range_3d_tests COMMAND plot_range_3d_tests)

add_executable(plot3d_tests test_plot3d.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot3d_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot3d_tests COMMAND plot3d_tests)

add_executable(plot3d_styles_tests test_plot3d_styles.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(plot3d_styles_tests PRIVATE ../src ../src/graphics)
add_test(NAME plot3d_styles_tests COMMAND plot3d_styles_tests)

add_executable(implicit3d_tests test_implicit3d.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(implicit3d_tests PRIVATE ../src ../src/graphics)
add_test(NAME implicit3d_tests COMMAND implicit3d_tests)

add_executable(graphics_options_tests test_graphics_options.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(graphics_options_tests PRIVATE ../src ../src/graphics)
add_test(NAME graphics_options_tests COMMAND graphics_options_tests)

add_executable(discrete_region_plot_tests test_discrete_region_plot.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(discrete_region_plot_tests PRIVATE ../src ../src/graphics)
add_test(NAME discrete_region_plot_tests COMMAND discrete_region_plot_tests)

add_executable(manipulate_tests test_manipulate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(manipulate_tests PRIVATE ../src ../src/graphics)
add_test(NAME manipulate_tests COMMAND manipulate_tests)

add_executable(streamplot_tests test_streamplot.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(streamplot_tests PRIVATE ../src ../src/graphics)
add_test(NAME streamplot_tests COMMAND streamplot_tests)

add_executable(parametricplot_tests test_parametricplot.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(parametricplot_tests m)
target_include_directories(parametricplot_tests PRIVATE ../src ../src/graphics)
add_test(NAME parametricplot_tests COMMAND parametricplot_tests)

add_executable(context_tests test_context.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(context_tests PRIVATE ../src)

# Legacy-package compatibility (issue #125, DifferentialForms): Literal,
# positional ReplacePart, Dt with Constant, Attributes[{...}], operator heads
# as System`, Context["name"], SequenceForm / Format[..., InputForm|TeXForm].
add_executable(package_compat_tests test_package_compat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(package_compat_tests PRIVATE ../src)

add_executable(needs_tests test_needs.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(needs_tests PRIVATE ../src)
add_test(NAME needs_tests COMMAND needs_tests)

add_executable(list_set_tests test_list_set.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(list_set_tests PRIVATE ../src)

add_executable(random_tests test_random.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(random_tests PRIVATE ../src)

add_executable(evaluate_tests test_evaluate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(evaluate_tests PRIVATE ../src)

add_executable(noncommutativemultiply_tests test_noncommutativemultiply.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(noncommutativemultiply_tests PRIVATE ../src)
add_test(NAME noncommutativemultiply_tests COMMAND noncommutativemultiply_tests)

add_executable(releasehold_tests test_releasehold.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(releasehold_tests PRIVATE ../src)

add_executable(unevaluated_tests test_unevaluated.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(unevaluated_tests PRIVATE ../src)

add_executable(strings_tests test_strings.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(strings_tests PRIVATE ../src)

add_executable(regex_tests test_regex.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(regex_tests PRIVATE ../src ../src/strings ../src/strings/regex)

add_executable(stringfns_tests test_stringfns.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringfns_tests PRIVATE ../src ../src/strings ../src/strings/regex)
add_executable(string_review_tests test_string_review.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(string_review_tests PRIVATE ../src ../src/strings ../src/strings/regex)

add_executable(stringpartition_tests test_stringpartition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringpartition_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringpartition_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringpartition_tests gmp m)
endif()
add_test(NAME stringpartition_tests COMMAND stringpartition_tests)

add_executable(stringposition_tests test_stringposition.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringposition_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringposition_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringposition_tests gmp m)
endif()
add_test(NAME stringposition_tests COMMAND stringposition_tests)

add_executable(stringcount_tests test_stringcount.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringcount_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringcount_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringcount_tests gmp m)
endif()
add_test(NAME stringcount_tests COMMAND stringcount_tests)

add_executable(stringcontainsq_tests test_stringcontainsq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringcontainsq_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringcontainsq_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringcontainsq_tests gmp m)
endif()
add_test(NAME stringcontainsq_tests COMMAND stringcontainsq_tests)

add_executable(stringrepeat_tests test_stringrepeat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringrepeat_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringrepeat_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringrepeat_tests gmp m)
endif()
add_test(NAME stringrepeat_tests COMMAND stringrepeat_tests)

add_executable(stringpad_tests test_stringpad.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringpad_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringpad_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringpad_tests gmp m)
endif()
add_test(NAME stringpad_tests COMMAND stringpad_tests)

add_executable(stringriffle_tests test_stringriffle.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stringriffle_tests PRIVATE ../src ../src/strings ../src/strings/regex)
if(USE_ECM)
    target_link_libraries(stringriffle_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(stringriffle_tests gmp m)
endif()
add_test(NAME stringriffle_tests COMMAND stringriffle_tests)

add_executable(series_tests test_series.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_tests PRIVATE ../src)

add_executable(series_twoterm_tests test_series_twoterm.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_twoterm_tests PRIVATE ../src)

add_executable(series_assumptions_tests test_series_assumptions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_assumptions_tests PRIVATE ../src)
add_executable(series_branches_tests test_series_branches.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_branches_tests PRIVATE ../src)
add_executable(series_driver_tests test_series_driver.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_driver_tests PRIVATE ../src)
add_executable(series_dispatch_tests test_series_dispatch.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_dispatch_tests PRIVATE ../src)
add_executable(series_asymptotic_tests test_series_asymptotic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_asymptotic_tests PRIVATE ../src)
add_executable(seriesdata_calculus_tests test_seriesdata_calculus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(seriesdata_calculus_tests PRIVATE ../src)
add_executable(series_unbounded_tests test_series_unbounded.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(series_unbounded_tests PRIVATE ../src)

add_executable(deriv_tests test_deriv.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(deriv_tests PRIVATE ../src)

add_executable(dsolve_tests test_dsolve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_tests COMMAND dsolve_tests)

add_executable(dsolve_m5_stress_tests test_dsolve_m5_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m5_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m5_stress_tests COMMAND dsolve_m5_stress_tests)

add_executable(dsolve_stress_tests test_dsolve_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_stress_tests COMMAND dsolve_stress_tests)

add_executable(dsolve_m12_stress_tests test_dsolve_m12_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m12_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m12_stress_tests COMMAND dsolve_m12_stress_tests)

add_executable(dsolve_m14_stress_tests test_dsolve_m14_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m14_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m14_stress_tests COMMAND dsolve_m14_stress_tests)

add_executable(dsolve_m17_stress_tests test_dsolve_m17_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m17_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m17_stress_tests COMMAND dsolve_m17_stress_tests)

add_executable(dsolve_m34_stress_tests test_dsolve_m34_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m34_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m34_stress_tests COMMAND dsolve_m34_stress_tests)

add_executable(dsolve_m18_stress_tests test_dsolve_m18_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m18_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m18_stress_tests COMMAND dsolve_m18_stress_tests)

add_executable(dsolve_m19_stress_tests test_dsolve_m19_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m19_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m19_stress_tests COMMAND dsolve_m19_stress_tests)

add_executable(dsolve_m20_stress_tests test_dsolve_m20_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m20_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m20_stress_tests COMMAND dsolve_m20_stress_tests)

add_executable(dsolve_m55_stress_tests test_dsolve_m55_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m55_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m55_stress_tests COMMAND dsolve_m55_stress_tests)

add_executable(dsolve_m56_stress_tests test_dsolve_m56_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m56_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m56_stress_tests COMMAND dsolve_m56_stress_tests)

add_executable(dsolve_m57_stress_tests test_dsolve_m57_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m57_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m57_stress_tests COMMAND dsolve_m57_stress_tests)

add_executable(dsolve_m58_stress_tests test_dsolve_m58_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m58_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m58_stress_tests COMMAND dsolve_m58_stress_tests)

add_executable(dsolve_m60_stress_tests test_dsolve_m60_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m60_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m60_stress_tests COMMAND dsolve_m60_stress_tests)

add_executable(dsolve_m61_stress_tests test_dsolve_m61_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m61_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m61_stress_tests COMMAND dsolve_m61_stress_tests)

add_executable(dsolve_m62_stress_tests test_dsolve_m62_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m62_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m62_stress_tests COMMAND dsolve_m62_stress_tests)

add_executable(dsolve_m63_stress_tests test_dsolve_m63_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m63_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m63_stress_tests COMMAND dsolve_m63_stress_tests)

# M84 (§2.2.58–59): ChangeOfVariable over exponential / scaled-trig / hyperbolic
# coefficients, and the IVP branch that holds at its initial point.
add_executable(dsolve_m84_stress_tests test_dsolve_m84_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_m84_stress_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_m84_stress_tests COMMAND dsolve_m84_stress_tests)

add_executable(inactive_tests test_inactive.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(inactive_tests PRIVATE ../src ../src/calculus)
add_test(NAME inactive_tests COMMAND inactive_tests)

add_executable(deriv_symbolic_order_tests test_deriv_symbolic_order.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(deriv_symbolic_order_tests PRIVATE ../src)

add_executable(deriv_array_tests test_deriv_array.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(deriv_array_tests PRIVATE ../src)

add_executable(limit_tests test_limit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(limit_tests PRIVATE ../src)

add_executable(limit_assumptions_tests test_limit_assumptions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(limit_assumptions_tests PRIVATE ../src)

add_executable(limit_oscillatory_tests test_limit_oscillatory.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(limit_oscillatory_tests PRIVATE ../src ../src/calculus)
if(USE_ECM)
    target_link_libraries(limit_oscillatory_tests gmp m ${ECM_LIB})
    add_dependencies(limit_oscillatory_tests build_ecm)
else()
    target_link_libraries(limit_oscillatory_tests gmp m)
endif()
add_test(NAME limit_oscillatory_tests COMMAND limit_oscillatory_tests)

add_executable(limit_expoly_tests test_limit_expoly.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(limit_expoly_tests PRIVATE ../src ../src/calculus)
if(USE_ECM)
    target_link_libraries(limit_expoly_tests gmp m ${ECM_LIB})
    add_dependencies(limit_expoly_tests build_ecm)
else()
    target_link_libraries(limit_expoly_tests gmp m)
endif()
add_test(NAME limit_expoly_tests COMMAND limit_expoly_tests)

add_executable(gruntz_tests test_gruntz.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(gruntz_tests PRIVATE ../src)

add_executable(gruntz_stress_tests test_gruntz_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(gruntz_stress_tests PRIVATE ../src)

add_executable(collect_corpus_tests test_collect_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(collect_corpus_tests PRIVATE ../src)

add_executable(power_corpus_tests test_power_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(power_corpus_tests PRIVATE ../src)

add_executable(radical_fusion_tests test_radical_fusion.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(radical_fusion_tests PRIVATE ../src)

add_executable(radical_polyops_tests test_radical_polyops.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(radical_polyops_tests PRIVATE ../src)

add_executable(radical_canonical_tests test_radical_canonical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(radical_canonical_tests PRIVATE ../src)

add_executable(infinity_tests test_infinity.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(infinity_tests PRIVATE ../src)

add_executable(increment_tests test_increment.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(increment_tests PRIVATE ../src)

add_executable(numeric_tests test_numeric.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_tests PRIVATE ../src)
add_test(NAME numeric_tests COMMAND numeric_tests)

# N[] on exact arguments a double cannot hold, plus the machine-number
# exponent range and the Factorial magnitude guard.
add_executable(numeric_largearg_tests test_numeric_largearg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_largearg_tests PRIVATE ../src)
add_test(NAME numeric_largearg_tests COMMAND numeric_largearg_tests)

# The same failure mode swept across every elementary and special function.
add_executable(numeric_stress_tests test_numeric_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_stress_tests PRIVATE ../src)
add_test(NAME numeric_stress_tests COMMAND numeric_stress_tests)

add_executable(gamma_tests test_gamma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(gamma_tests PRIVATE ../src)

add_executable(beta_tests test_beta.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(beta_tests PRIVATE ../src)

# The Gamma-family machine kernels (sf_machine_gamma.c): spot values vs mpmath,
# regime boundaries, declines, and the scalar == List == packed == NDArray ==
# Compile bit-match for Gamma / LogGamma / PolyGamma / Beta / Pochhammer.
# FactorialPower's machine helper on every numeric surface.
add_executable(factorialpower_tests test_factorialpower.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factorialpower_tests PRIVATE ../src ../src/special_functions)
add_test(NAME factorialpower_tests COMMAND factorialpower_tests)
# JacobiZeta and CarlsonRF: values, attributes, the machine surfaces.
add_executable(jacobizeta_carlsonrf_tests test_jacobizeta_carlsonrf.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(jacobizeta_carlsonrf_tests PRIVATE ../src ../src/special_functions)
add_test(NAME jacobizeta_carlsonrf_tests COMMAND jacobizeta_carlsonrf_tests)
add_executable(gamma_machine_tests test_gamma_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(gamma_machine_tests PRIVATE ../src ../src/special_functions)
add_test(NAME gamma_machine_tests COMMAND gamma_machine_tests)

add_executable(erf_tests test_erf.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(erf_tests PRIVATE ../src)

add_executable(erfc_tests test_erfc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(erfc_tests PRIVATE ../src)

add_executable(erfi_tests test_erfi.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(erfi_tests PRIVATE ../src)

add_executable(expintegralei_tests test_expintegralei.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expintegralei_tests PRIVATE ../src)

add_executable(logintegral_tests test_logintegral.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(logintegral_tests PRIVATE ../src)

add_executable(riemannr_tests test_riemannr.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(riemannr_tests PRIVATE ../src)

add_executable(cuberoot_tests test_cuberoot.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cuberoot_tests PRIVATE ../src)

add_executable(rotationmatrix_tests test_rotationmatrix.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rotationmatrix_tests PRIVATE ../src)

add_executable(wavelets_tests test_wavelets.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(wavelets_tests PRIVATE ../src)

add_executable(elliptic_tests test_elliptic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(elliptic_tests PRIVATE ../src)
add_test(NAME elliptic_tests COMMAND elliptic_tests)

add_executable(sinintegral_tests test_sinintegral.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sinintegral_tests PRIVATE ../src)

add_executable(cosintegral_tests test_cosintegral.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(cosintegral_tests PRIVATE ../src)

add_executable(sinhintegral_tests test_sinhintegral.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sinhintegral_tests PRIVATE ../src)

add_executable(coshintegral_tests test_coshintegral.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(coshintegral_tests PRIVATE ../src)

add_executable(fresnelc_tests test_fresnelc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fresnelc_tests PRIVATE ../src)

add_executable(numeric_domain_tests test_numeric_domain.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_domain_tests PRIVATE ../src)

add_executable(fresnels_tests test_fresnels.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fresnels_tests PRIVATE ../src)

add_executable(sinc_tests test_sinc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sinc_tests PRIVATE ../src)

# Machine kernels of the error-function family (sf_machine_error.c): spot
# values vs mpmath across every regime boundary, declines, and the five-surface
# bit match (scalar / List / packed / NDArray / Compile).
add_executable(sf_machine_error_tests test_sf_machine_error.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sf_machine_error_tests PRIVATE ../src)
add_test(NAME sf_machine_error_tests COMMAND sf_machine_error_tests)

add_executable(positive_tests test_positive.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(positive_tests PRIVATE ../src)

add_executable(negative_tests test_negative.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(negative_tests PRIVATE ../src)

add_executable(nonnegative_tests test_nonnegative.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nonnegative_tests PRIVATE ../src)

add_executable(nonpositive_tests test_nonpositive.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(nonpositive_tests PRIVATE ../src)

add_executable(inverf_tests test_inverf.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(inverf_tests PRIVATE ../src)

add_executable(inverfc_tests test_inverfc.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(inverfc_tests PRIVATE ../src)

add_executable(polygamma_tests test_polygamma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(polygamma_tests PRIVATE ../src)

add_executable(harmonicnumber_tests test_harmonicnumber.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(harmonicnumber_tests PRIVATE ../src)

add_executable(pochhammer_tests test_pochhammer.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(pochhammer_tests PRIVATE ../src)

add_executable(zeta_tests test_zeta.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(zeta_tests PRIVATE ../src)

add_executable(hurwitzzeta_tests test_hurwitzzeta.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hurwitzzeta_tests PRIVATE ../src)

add_executable(stieltjesgamma_tests test_stieltjesgamma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(stieltjesgamma_tests PRIVATE ../src)

add_executable(bernoullib_tests test_bernoullib.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bernoullib_tests PRIVATE ../src)

add_executable(eulere_tests test_eulere.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(eulere_tests PRIVATE ../src)

add_executable(polylog_tests test_polylog.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(polylog_tests PRIVATE ../src)

add_executable(lerchphi_tests test_lerchphi.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(lerchphi_tests PRIVATE ../src)

add_executable(dirichletcharacter_tests test_dirichletcharacter.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dirichletcharacter_tests PRIVATE ../src)
add_test(NAME dirichletcharacter_tests COMMAND dirichletcharacter_tests)

add_executable(dirichletl_tests test_dirichletl.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dirichletl_tests PRIVATE ../src)
add_test(NAME dirichletl_tests COMMAND dirichletl_tests)

add_executable(zeta_machine_tests test_zeta_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(zeta_machine_tests PRIVATE ../src)
add_test(NAME zeta_machine_tests COMMAND zeta_machine_tests)

add_executable(productlog_tests test_productlog.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(productlog_tests PRIVATE ../src)

add_executable(legendre_tests test_legendre.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(legendre_tests PRIVATE ../src)

add_executable(legendreq_tests test_legendreq.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(legendreq_tests PRIVATE ../src)
add_test(NAME legendreq_tests COMMAND legendreq_tests)

add_executable(chebyshev_t_tests test_chebyshev_t.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(chebyshev_t_tests PRIVATE ../src)
add_test(NAME chebyshev_t_tests COMMAND chebyshev_t_tests)

add_executable(chebyshev_u_tests test_chebyshev_u.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(chebyshev_u_tests PRIVATE ../src)
add_test(NAME chebyshev_u_tests COMMAND chebyshev_u_tests)

add_executable(laguerre_l_tests test_laguerre_l.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(laguerre_l_tests PRIVATE ../src)
add_test(NAME laguerre_l_tests COMMAND laguerre_l_tests)

add_executable(hermite_h_tests test_hermite_h.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hermite_h_tests PRIVATE ../src)
add_test(NAME hermite_h_tests COMMAND hermite_h_tests)

add_executable(whittaker_tests test_whittaker.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(whittaker_tests PRIVATE ../src)
add_test(NAME whittaker_tests COMMAND whittaker_tests)

add_executable(parabolic_cylinder_tests test_parabolic_cylinder.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parabolic_cylinder_tests PRIVATE ../src)
add_test(NAME parabolic_cylinder_tests COMMAND parabolic_cylinder_tests)

add_executable(gegenbauer_tests test_gegenbauer.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(gegenbauer_tests PRIVATE ../src)
add_test(NAME gegenbauer_tests COMMAND gegenbauer_tests)

add_executable(jacobi_elliptic_tests test_jacobi_elliptic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(jacobi_elliptic_tests PRIVATE ../src)
add_test(NAME jacobi_elliptic_tests COMMAND jacobi_elliptic_tests)

add_executable(hankel_spherical_tests test_hankel_spherical.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hankel_spherical_tests PRIVATE ../src)
add_test(NAME hankel_spherical_tests COMMAND hankel_spherical_tests)

add_executable(elliptic_theta_tests test_elliptic_theta.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(elliptic_theta_tests PRIVATE ../src)
add_test(NAME elliptic_theta_tests COMMAND elliptic_theta_tests)

add_executable(invgammareg_tests test_invgammareg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(invgammareg_tests PRIVATE ../src)
add_test(NAME invgammareg_tests COMMAND invgammareg_tests)

add_executable(incgamma_beta_family_tests test_incgamma_beta_family.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(incgamma_beta_family_tests PRIVATE ../src)
add_test(NAME incgamma_beta_family_tests COMMAND incgamma_beta_family_tests)

add_executable(betaregularized_tests test_betaregularized.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(betaregularized_tests PRIVATE ../src)
add_test(NAME betaregularized_tests COMMAND betaregularized_tests)

add_executable(appell_tests test_appell.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(appell_tests PRIVATE ../src)
add_test(NAME appell_tests COMMAND appell_tests)

add_executable(weierstrass_tests test_weierstrass.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(weierstrass_tests PRIVATE ../src)
add_test(NAME weierstrass_tests COMMAND weierstrass_tests)

add_executable(mathieu_tests test_mathieu.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mathieu_tests PRIVATE ../src)
add_test(NAME mathieu_tests COMMAND mathieu_tests)

add_executable(mathieu_exponent_tests test_mathieu_exponent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mathieu_exponent_tests PRIVATE ../src)
add_test(NAME mathieu_exponent_tests COMMAND mathieu_exponent_tests)

add_executable(special_zeros_tests test_special_zeros.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(special_zeros_tests PRIVATE ../src)
add_test(NAME special_zeros_tests COMMAND special_zeros_tests)

add_executable(countroots_tests test_countroots.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(countroots_tests PRIVATE ../src)
add_test(NAME countroots_tests COMMAND countroots_tests)

add_executable(hypergeometricu_tests test_hypergeometricu.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hypergeometricu_tests PRIVATE ../src)
add_test(NAME hypergeometricu_tests COMMAND hypergeometricu_tests)

add_executable(airyai_tests test_airyai.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(airyai_tests PRIVATE ../src)

add_executable(airybi_tests test_airybi.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(airybi_tests PRIVATE ../src)

add_executable(besselj_tests test_besselj.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(besselj_tests PRIVATE ../src)

add_executable(besselk_tests test_besselk.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(besselk_tests PRIVATE ../src)

add_executable(besseli_tests test_besseli.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(besseli_tests PRIVATE ../src)

add_executable(bessely_tests test_bessely.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bessely_tests PRIVATE ../src)

add_executable(meijerg_tests test_meijerg.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(meijerg_tests PRIVATE ../src)
add_test(NAME meijerg_tests COMMAND meijerg_tests)
add_executable(hrep_tests test_hrep.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hrep_tests PRIVATE ../src)
add_test(NAME hrep_tests COMMAND hrep_tests)
add_executable(integrate_roach_tests test_integrate_roach.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_roach_tests PRIVATE ../src)
add_test(NAME integrate_roach_tests COMMAND integrate_roach_tests)

# MeijerGReduce: Activate of the rewrite equals the input, numerically.
add_executable(meijergreduce_tests test_meijergreduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(meijergreduce_tests PRIVATE ../src)

# Roach's three test suites (2008 integrals + pFq values, ISSAC '96 and '97
# galleries) against mpmath references: forked, timeout-scored; WRONG is
# assert-empty and CORRECT ratchets against tests/RoachCorpus.baseline.
# Nightly by name (*corpus*).
add_executable(roach_corpus_tests test_roach_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(roach_corpus_tests PRIVATE ../src)
add_test(NAME roach_corpus_tests
         COMMAND roach_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/RoachCorpus.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/RoachCorpus.baseline)

add_executable(sf_machine_hyper_tests test_sf_machine_hyper.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sf_machine_hyper_tests PRIVATE ../src)
add_test(NAME sf_machine_hyper_tests COMMAND sf_machine_hyper_tests)
add_executable(sf_machine_bessel_tests test_sf_machine_bessel.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sf_machine_bessel_tests PRIVATE ../src)
add_test(NAME sf_machine_bessel_tests COMMAND sf_machine_bessel_tests)

add_executable(struveh_tests test_struveh.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(struveh_tests PRIVATE ../src)
add_test(NAME struveh_tests COMMAND struveh_tests)
add_executable(struvel_anger_kelvin_tests test_struvel_anger_kelvin.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(struvel_anger_kelvin_tests PRIVATE ../src)
add_test(NAME struvel_anger_kelvin_tests COMMAND struvel_anger_kelvin_tests)
add_executable(special_roots_tests test_special_roots.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(special_roots_tests PRIVATE ../src)
add_test(NAME special_roots_tests COMMAND special_roots_tests)

add_executable(elliptic_machine_tests test_elliptic_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(elliptic_machine_tests PRIVATE ../src)
add_test(NAME elliptic_machine_tests COMMAND elliptic_machine_tests)

add_executable(expint_machine_tests test_expint_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(expint_machine_tests PRIVATE ../src)
add_test(NAME expint_machine_tests COMMAND expint_machine_tests)

add_executable(loggamma_tests test_loggamma.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(loggamma_tests PRIVATE ../src)

add_executable(simplify_tests test_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simplify_tests PRIVATE ../src)

add_executable(trigrat_tests test_trigrat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trigrat_tests PRIVATE ../src)

add_executable(factorial_simplify_tests test_factorial_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(factorial_simplify_tests PRIVATE ../src)

add_executable(assuming_tests test_assuming.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(assuming_tests PRIVATE ../src)

add_executable(possiblezeroq_assumptions_tests test_possiblezeroq_assumptions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(possiblezeroq_assumptions_tests PRIVATE ../src)

add_executable(possiblezeroq_stress_tests test_possiblezeroq_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(possiblezeroq_stress_tests PRIVATE ../src)

# Exponential-combining normalisation stress corpus (Stage 0.5; hard asserts,
# so it IS ctest-registered, unlike the soft-assert possiblezeroq_* files above).
add_executable(possiblezeroq_expcombine_stress_tests test_possiblezeroq_expcombine_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_link_libraries(possiblezeroq_expcombine_stress_tests m)
target_include_directories(possiblezeroq_expcombine_stress_tests PRIVATE ../src)
add_test(NAME possiblezeroq_expcombine_stress_tests COMMAND possiblezeroq_expcombine_stress_tests)

add_executable(limit_stress_tests test_limit_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(limit_stress_tests PRIVATE ../src)

add_executable(element_tests test_element.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(element_tests PRIVATE ../src)

add_executable(logexp_simplify_tests test_logexp_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(logexp_simplify_tests PRIVATE ../src)

add_executable(simp_log_tests test_simp_log.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simp_log_tests PRIVATE ../src)

add_executable(invtrig_simplify_tests test_invtrig_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(invtrig_simplify_tests PRIVATE ../src)
add_executable(simp_bessel_tests test_simp_bessel.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simp_bessel_tests PRIVATE ../src)
add_test(NAME simp_bessel_tests COMMAND simp_bessel_tests)

# Special-function Simplify engine suites (src/simp/simp_sf_engine.c): one
# test_simp_sf_<module>.c per descriptor module, each registered with ctest.
set(SIMP_SF_SUITES bessel gamma zeta errexp orthopoly airy hyper misc)
foreach(sf ${SIMP_SF_SUITES})
    add_executable(simp_sf_${sf}_tests test_simp_sf_${sf}.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(simp_sf_${sf}_tests PRIVATE ../src)
    add_test(NAME simp_sf_${sf}_tests COMMAND simp_sf_${sf}_tests)
endforeach()

add_executable(hyp_assume_simplify_tests test_hyp_assume_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(hyp_assume_simplify_tests PRIVATE ../src)

add_executable(integer_assume_simplify_tests test_integer_assume_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integer_assume_simplify_tests PRIVATE ../src)
add_test(NAME integer_assume_simplify_tests COMMAND integer_assume_simplify_tests)

add_executable(radical_simplify_tests test_radical_simplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(radical_simplify_tests PRIVATE ../src)

add_executable(simp_denest_inv_sqrt_tests test_simp_denest_inv_sqrt.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simp_denest_inv_sqrt_tests PRIVATE ../src)

add_executable(simp_denest_phase2_tests test_simp_denest_phase2.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simp_denest_phase2_tests PRIVATE ../src)

add_executable(rationalize_tests test_rationalize.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(rationalize_tests PRIVATE ../src)

add_executable(inexact_dispatch_tests test_inexact_dispatch.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(inexact_dispatch_tests PRIVATE ../src)

add_executable(numeric_complex_tests test_numeric_complex.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(numeric_complex_tests PRIVATE ../src)

if(USE_ECM)
    add_dependencies(expr_tests build_ecm)
    add_dependencies(parse_tests build_ecm)
    add_dependencies(eval_tests build_ecm)
    add_dependencies(match_tests build_ecm)
    add_dependencies(match_extensive_tests build_ecm)
    add_dependencies(repeated_tests build_ecm)
    add_dependencies(symtab_tests build_ecm)
    add_dependencies(regression_tests build_ecm)
    add_dependencies(comparisons_tests build_ecm)
    add_dependencies(list_tests build_ecm)
    add_dependencies(iter_tests build_ecm)
    add_dependencies(cond_tests build_ecm)
    add_dependencies(catch_throw_tests build_ecm)
    add_dependencies(boolean_tests build_ecm)
    add_dependencies(names_tests build_ecm)
    add_dependencies(association_tests build_ecm)
    add_dependencies(assoc_forms_tests build_ecm)
    add_dependencies(assoc_atomicity_tests build_ecm)
    add_dependencies(number_atomicity_tests build_ecm)
    add_dependencies(assoc_read_tests build_ecm)
    add_dependencies(assoc_ops_tests build_ecm)
    add_dependencies(bench_assoc build_ecm)
    add_dependencies(bench_ndarray_linalg build_ecm)
    add_dependencies(bench_compile build_ecm)
    add_dependencies(compile_coverage_tests build_ecm)
    add_dependencies(ndarray_tests build_ecm)
    add_dependencies(ndarray_linalg_tests build_ecm)
    add_dependencies(patterns_tests build_ecm)
    add_dependencies(replace_tests build_ecm)
    add_dependencies(sequence_tests build_ecm)
    add_dependencies(core_tests build_ecm)
    add_dependencies(trig_tests build_ecm)
    add_dependencies(trig_canon_tests build_ecm)
    add_dependencies(hyperbolic_tests build_ecm)
    add_dependencies(logexp_tests build_ecm)
    add_dependencies(sparsearray_tests build_ecm)
    add_dependencies(sparse_reduce_tests build_ecm)
    add_dependencies(sparse_struct_tests build_ecm)
    add_dependencies(dense_struct_fixes_tests build_ecm)
    add_dependencies(sparse_dot_tests build_ecm)
    add_dependencies(sparse_func_tests build_ecm)
    add_dependencies(piecewise_tests build_ecm)
    add_dependencies(purefunc_tests build_ecm)
    add_dependencies(modular_tests build_ecm)
    add_dependencies(funcprog_through_tests build_ecm)
    add_dependencies(freeq_memberq_tests build_ecm)
    add_dependencies(mapat_tests build_ecm)
    add_dependencies(scan_tests build_ecm)
    add_dependencies(map_ndarray_tests build_ecm)
    add_dependencies(ndarray_selection_tests build_ecm)
    add_dependencies(mapindexed_tests build_ecm)
    add_dependencies(replaceat_tests build_ecm)
    add_dependencies(nest_tests build_ecm)
    add_dependencies(nestlist_tests build_ecm)
    add_dependencies(nestwhile_tests build_ecm)
    add_dependencies(nestwhilelist_tests build_ecm)
    add_dependencies(fixedpointlist_tests build_ecm)
    add_dependencies(fixedpoint_tests build_ecm)
    add_dependencies(fold_tests build_ecm)
    add_dependencies(foldlist_tests build_ecm)
    add_dependencies(split_tests build_ecm)
    add_dependencies(sort_tests build_ecm)
    add_dependencies(ranked_tests build_ecm)
    add_dependencies(backtrack_tests build_ecm)
    add_dependencies(poly_tests build_ecm)
    add_dependencies(subresultants_tests build_ecm)
    add_dependencies(subresultantpolynomials_tests build_ecm)
    add_dependencies(expand_tests build_ecm)
    add_dependencies(expandfrac_tests build_ecm)
    add_dependencies(stats_tests build_ecm)
    add_dependencies(fit_tests build_ecm)
    add_dependencies(datetime_tests build_ecm)
    add_dependencies(facpoly_tests build_ecm)
    add_dependencies(factor_terms_tests build_ecm)
    add_dependencies(rat_tests build_ecm)
    add_dependencies(linalg_tests build_ecm)
    add_dependencies(parfrac_tests build_ecm)
    add_dependencies(contfrac_tests build_ecm)
    add_dependencies(polymod_tests build_ecm)
    add_dependencies(bigint_tests build_ecm)
    add_dependencies(expr_sharing_tests build_ecm)
    add_dependencies(eval_timestamps_tests build_ecm)
    add_dependencies(eval_eager_exit_tests build_ecm)
    add_dependencies(rule_dispatch_tests build_ecm)
    add_dependencies(integrals_tests build_ecm)
    add_dependencies(print_tests build_ecm)
    add_dependencies(random_tests build_ecm)
    add_dependencies(evaluate_tests build_ecm)
    add_dependencies(noncommutativemultiply_tests build_ecm)
    add_dependencies(releasehold_tests build_ecm)
    add_dependencies(unevaluated_tests build_ecm)
    add_dependencies(strings_tests build_ecm)
    add_dependencies(regex_tests build_ecm)
    add_dependencies(stringfns_tests build_ecm)
    add_dependencies(string_review_tests build_ecm)
    add_dependencies(stringpartition_tests build_ecm)
    add_dependencies(stringposition_tests build_ecm)
    add_dependencies(stringcount_tests build_ecm)
    add_dependencies(stringcontainsq_tests build_ecm)
    add_dependencies(stringrepeat_tests build_ecm)
    add_dependencies(stringpad_tests build_ecm)
    add_dependencies(stringriffle_tests build_ecm)
    add_dependencies(series_tests build_ecm)
    add_dependencies(series_twoterm_tests build_ecm)
    add_dependencies(series_assumptions_tests build_ecm)
    add_dependencies(series_branches_tests build_ecm)
    add_dependencies(series_driver_tests build_ecm)
    add_dependencies(series_dispatch_tests build_ecm)
    add_dependencies(series_asymptotic_tests build_ecm)
    add_dependencies(seriesdata_calculus_tests build_ecm)
    add_dependencies(series_unbounded_tests build_ecm)
    add_dependencies(deriv_tests build_ecm)
    add_dependencies(limit_tests build_ecm)
    add_dependencies(radical_fusion_tests build_ecm)
    add_dependencies(radical_polyops_tests build_ecm)
    add_dependencies(radical_canonical_tests build_ecm)
    add_dependencies(infinity_tests build_ecm)
    add_dependencies(increment_tests build_ecm)
    add_dependencies(numeric_tests build_ecm)
    add_dependencies(simplify_tests build_ecm)
    add_dependencies(factorial_simplify_tests build_ecm)
    add_dependencies(assuming_tests build_ecm)
    add_dependencies(possiblezeroq_assumptions_tests build_ecm)
    add_dependencies(possiblezeroq_stress_tests build_ecm)
    add_dependencies(element_tests build_ecm)
    add_dependencies(logexp_simplify_tests build_ecm)
    add_dependencies(simp_log_tests build_ecm)
    add_dependencies(invtrig_simplify_tests build_ecm)
    add_dependencies(simp_bessel_tests build_ecm)
    foreach(sf ${SIMP_SF_SUITES})
        add_dependencies(simp_sf_${sf}_tests build_ecm)
    endforeach()
    add_dependencies(hyp_assume_simplify_tests build_ecm)
    add_dependencies(integer_assume_simplify_tests build_ecm)
    add_dependencies(radical_simplify_tests build_ecm)
    add_dependencies(rationalize_tests build_ecm)
    add_dependencies(inexact_dispatch_tests build_ecm)
    add_dependencies(numeric_complex_tests build_ecm)
endif()

add_executable(simp_tests test_simp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simp_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(simp_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(simp_tests gmp m)
endif()
add_test(NAME simp_tests COMMAND simp_tests)

add_executable(fibonacci_tests test_fibonacci.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fibonacci_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(fibonacci_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(fibonacci_tests gmp m)
endif()
add_test(NAME fibonacci_tests COMMAND fibonacci_tests)

add_executable(lucas_tests test_lucas.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(lucas_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(lucas_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(lucas_tests gmp m)
endif()
add_test(NAME lucas_tests COMMAND lucas_tests)

add_executable(distribute_tests test_distribute.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(distribute_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(distribute_tests gmp m ${ECM_LIB})
else()
    target_link_libraries(distribute_tests gmp m)
endif()
add_test(NAME distribute_tests COMMAND distribute_tests)

add_executable(thread_tests test_thread.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(thread_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(thread_tests gmp m ${ECM_LIB})
    add_dependencies(thread_tests build_ecm)
else()
    target_link_libraries(thread_tests gmp m)
endif()
add_test(NAME thread_tests COMMAND thread_tests)

add_executable(mapthread_tests test_mapthread.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mapthread_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mapthread_tests gmp m ${ECM_LIB})
    add_dependencies(mapthread_tests build_ecm)
else()
    target_link_libraries(mapthread_tests gmp m)
endif()
add_test(NAME mapthread_tests COMMAND mapthread_tests)

add_executable(trigexpand_tests test_trigexpand.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trigexpand_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(trigexpand_tests gmp m ${ECM_LIB})
    add_dependencies(trigexpand_tests build_ecm)
else()
    target_link_libraries(trigexpand_tests gmp m)
endif()
add_test(NAME trigexpand_tests COMMAND trigexpand_tests)

add_executable(complexexpand_tests test_complexexpand.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(complexexpand_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(complexexpand_tests gmp m ${ECM_LIB})
    add_dependencies(complexexpand_tests build_ecm)
else()
    target_link_libraries(complexexpand_tests gmp m)
endif()
add_test(NAME complexexpand_tests COMMAND complexexpand_tests)

add_executable(trigfactor_tests test_trigfactor.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trigfactor_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(trigfactor_tests gmp m ${ECM_LIB})
    add_dependencies(trigfactor_tests build_ecm)
else()
    target_link_libraries(trigfactor_tests gmp m)
endif()
add_test(NAME trigfactor_tests COMMAND trigfactor_tests)

add_executable(trigreduce_tests test_trigreduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trigreduce_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(trigreduce_tests gmp m ${ECM_LIB})
    add_dependencies(trigreduce_tests build_ecm)
else()
    target_link_libraries(trigreduce_tests gmp m)
endif()
add_test(NAME trigreduce_tests COMMAND trigreduce_tests)

add_executable(recursion_limit_tests test_recursion_limit.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(recursion_limit_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(recursion_limit_tests gmp m ${ECM_LIB})
    add_dependencies(recursion_limit_tests build_ecm)
else()
    target_link_libraries(recursion_limit_tests gmp m)
endif()
add_test(NAME recursion_limit_tests COMMAND recursion_limit_tests)

add_executable(return_tests test_return.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(return_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(return_tests gmp m ${ECM_LIB})
    add_dependencies(return_tests build_ecm)
else()
    target_link_libraries(return_tests gmp m)
endif()
add_test(NAME return_tests COMMAND return_tests)

add_executable(dialog_tests test_dialog.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dialog_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(dialog_tests gmp m ${ECM_LIB})
    add_dependencies(dialog_tests build_ecm)
else()
    target_link_libraries(dialog_tests gmp m)
endif()
add_test(NAME dialog_tests COMMAND dialog_tests)

add_executable(repl_hooks_tests test_repl_hooks.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(repl_hooks_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(repl_hooks_tests gmp m ${ECM_LIB})
    add_dependencies(repl_hooks_tests build_ecm)
else()
    target_link_libraries(repl_hooks_tests gmp m)
endif()
add_test(NAME repl_hooks_tests COMMAND repl_hooks_tests)

add_executable(extension_options_tests test_extension_options.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(extension_options_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(extension_options_tests gmp m ${ECM_LIB})
    add_dependencies(extension_options_tests build_ecm)
else()
    target_link_libraries(extension_options_tests gmp m)
endif()
add_test(NAME extension_options_tests COMMAND extension_options_tests)

add_executable(intrat_tests test_intrat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(intrat_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(intrat_tests gmp m ${ECM_LIB})
    add_dependencies(intrat_tests build_ecm)
else()
    target_link_libraries(intrat_tests gmp m)
endif()
add_test(NAME intrat_tests COMMAND intrat_tests)

add_executable(czichowski_logpart_tests test_czichowski_logpart.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(czichowski_logpart_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(czichowski_logpart_tests gmp m ${ECM_LIB})
    add_dependencies(czichowski_logpart_tests build_ecm)
else()
    target_link_libraries(czichowski_logpart_tests gmp m)
endif()
add_test(NAME czichowski_logpart_tests COMMAND czichowski_logpart_tests)

add_executable(integrate_unknown_tests test_integrate_unknown.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_unknown_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_unknown_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_unknown_tests build_ecm)
else()
    target_link_libraries(integrate_unknown_tests gmp m)
endif()
add_test(NAME integrate_unknown_tests COMMAND integrate_unknown_tests)

# Comprehensive corpus runner for IntegrateRationalTests.m and
# IntegrateRationalInlineCases.m.  Loads the .m file at runtime and
# runs every {integrand, var, ...} entry through the rational
# integrator with a differential check; uses fork-per-case to
# isolate hangs and crashes from later cases.
add_executable(intrat_corpus_tests test_intrat_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(intrat_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(intrat_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(intrat_corpus_tests build_ecm)
else()
    target_link_libraries(intrat_corpus_tests gmp m)
endif()
add_test(NAME intrat_corpus_tests
         COMMAND intrat_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/IntegrateRationalTests.m)
add_test(NAME intrat_inline_corpus_tests
         COMMAND intrat_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/IntegrateRationalInlineCases.m)

# Form-invariant stress corpus for Solve[].  Loads solve_corpus.m (a
# List of {label, eqn, vars, dom, expectedCount, note} records) held,
# forks per case, and verifies each returned solution by
# back-substitution via the solve_check_prelude.m verifier.  Fails only
# above SOLVE_FAIL_BASELINE (see the runner) so it doubles as the
# progress dashboard for the Solve capability gaps.
add_executable(solve_corpus_tests test_solve_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(solve_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(solve_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(solve_corpus_tests build_ecm)
else()
    target_link_libraries(solve_corpus_tests gmp m)
endif()
add_test(NAME solve_corpus_tests
         COMMAND solve_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/solve_corpus.m ${CMAKE_CURRENT_SOURCE_DIR}/solve_check_prelude.m)

# Sum / Product oracle (tests/sum_product_oracle/): every record is verified
# independently of the closed-form stages -- symbolic-n answers against the
# same input enumerated at concrete bounds, infinite ones against
# mpmath-checked references -- and the run ratchets against baseline.txt
# (labels known not to pass).  Push tier on purpose (no "corpus" in the name):
# it is the guard for the Sum/Product soundness campaign.
add_executable(sum_product_oracle_tests test_sum_product_oracle.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sum_product_oracle_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(sum_product_oracle_tests gmp m ${ECM_LIB})
    add_dependencies(sum_product_oracle_tests build_ecm)
else()
    target_link_libraries(sum_product_oracle_tests gmp m)
endif()
add_test(NAME sum_product_oracle_tests
         COMMAND sum_product_oracle_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/sum_product_oracle/prelude.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/sum_product_oracle/corpus.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/sum_product_oracle/baseline.txt)

# SumConvergence stress corpus (tests/sum_convergence_stress/): every record
# carries the TRUE convergence condition, derived by hand, and whether the
# named Method applies; the driver grades PASS / WRONG / GAP / OVERREACH and
# ratchets against baseline.txt.  Nightly tier ("stress" in the name).
file(GLOB _scc_corpora CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/sum_convergence_stress/corpus_*.m)
add_executable(sum_convergence_stress_tests test_sum_convergence_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(sum_convergence_stress_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(sum_convergence_stress_tests gmp m ${ECM_LIB})
    add_dependencies(sum_convergence_stress_tests build_ecm)
else()
    target_link_libraries(sum_convergence_stress_tests gmp m)
endif()
add_test(NAME sum_convergence_stress_tests
         COMMAND sum_convergence_stress_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/sum_convergence_stress/prelude.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/sum_convergence_stress/baseline.txt
                 ${_scc_corpora})

# Self-verifying stress corpus for DSolve[].  The whole subsystem lives in
# ../DSolve_test_status/ (corpora DE_examples_N.m, the harness, the verifier
# prelude, and STATUS.md -- the cross-session dashboard).  Each corpus is a List
# of {label, eqn, fn, iv, classif, sympy} records read HELD; the runner forks
# per case, runs DSolve under TimeConstrained, and numerically back-substitutes
# each explicit branch (systems skipped -- scalar-first campaign).  It is a
# PROGRESS DASHBOARD: a per-section test fails only when non-PASS scalar cases
# exceed the baseline passed as argv[3] (each method-wave lowers it, tracked in
# DSolve_test_status/STATUS.md).  See docs/notes/DSOLVE_PLAN.md and tasks/todo.md.
add_executable(dsolve_corpus_tests ../DSolve_test_status/test_dsolve_corpus.c
               $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_corpus_tests PRIVATE
                           ${CMAKE_CURRENT_SOURCE_DIR} ../src ../src/calculus)
if(USE_ECM)
    target_link_libraries(dsolve_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(dsolve_corpus_tests build_ecm)
else()
    target_link_libraries(dsolve_corpus_tests gmp m)
endif()
# PDE corpus (DSolve_test_status/pde/): N. Abbasi's "PDE in CAS", 2011 problems in
# 14 chapter files, verified by back-substitution (dsolve_pde_corpus_prelude.m).
# argv = <corpus> <prelude> <nonpass-baseline> <FAIL-baseline>; the two gates are
# separate, so a new wrong answer cannot hide behind a new solve.  Per-chapter
# tests (dsolve_pde_corpus_<chap>_tests) are registered after the ODE sections.
add_executable(dsolve_pde_corpus_tests ../DSolve_test_status/pde/test_dsolve_pde_corpus.c
               $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_pde_corpus_tests PRIVATE
                           ${CMAKE_CURRENT_SOURCE_DIR} ../src ../src/calculus)
if(USE_ECM)
    target_link_libraries(dsolve_pde_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(dsolve_pde_corpus_tests build_ecm)
else()
    target_link_libraries(dsolve_pde_corpus_tests gmp m)
endif()
# Per-section dashboards.  argv = <corpus> <prelude> <baseline>.  Baselines are
# the checked-in high-water marks recorded in DSolve_test_status/STATUS.md.
# Baseline 580 (M60 generalised Airy + operator-factor reducibility).  Measured 634 PASS /
# 570 non-PASS / 0 FAIL, against a fresh same-day baseline of 605/599 taken on the SAME tree
# before the change (the previously checked-in 595 had drifted +10 on intervening non-DSolve
# work, so it is not a valid comparator).  +30 gained, 1 lost, net +29, and the measurement is
# deterministic across two full runs.  Bucket attribution: 3rd_high_linear 42 -> 64 (+22) --
# the targeted bucket -- 2nd_linear 243 -> 249 (+6), 1st_solvable_for_yx +1, Emden_Fowler +1.
# The single loss (342) is a first-order NONLINEAR ODE that OperatorFactor declines in 0.4 ms
# and that solves in 5.25 s standalone: the documented 8 s timing cluster, not a regression.
# Baseline = 570 measured + 10 margin for that cluster.
# (M59 was baseline 619: 595 PASS / 609 non-PASS, the order-3 autonomous residue returning
# verified inert first integrals.)
add_test(NAME dsolve_corpus_2_1_2_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 749)
# Section 2.2.1 "Problems 1 to 100" (Table 2.19): 100 elementary ODEs, 63 IVPs.
# The equation slot is the DSolve-native list {ode, ic...} for an IVP; the harness
# verifies the ODE residual AND every initial condition (M21).  Baseline 0
# (was 2; v0.6582's DSolve`TangentLine solves 28/32/35, the equilibrium IVPs
# whose v0.6143 "passes" were implicit relations fitted to -Infinity).
add_test(NAME dsolve_corpus_2_2_1_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_221.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 0)
# Section 2.2.2 "Problems 101 to 200" (Table 2.19): 100 elementary ODEs, 9 IVPs.
# Continuation of §2.2.1; same IVP handling (equation slot {ode, ic...}).  M22.
# Baseline is the checked-in non-PASS high-water mark; each wave lowers it.
add_test(NAME dsolve_corpus_2_2_2_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_222.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 6)
# Section 2.2.3 "Problems 201 to 300" (Table 2.19): 100 elementary ODEs, 35 IVPs.
# Continuation of §2.2.2 (constant-coeff any-order, Euler/Emden-Fowler, elementary
# first-order); same IVP handling (equation slot {ode, ic...}).  M23.  Baseline 1
# (the sole residue 2.2.3-232, a nonlinear Emden-Fowler whose symmetry reduction
# lands on an Abel equation of the 2nd kind).
add_test(NAME dsolve_corpus_2_2_3_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_223.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 1)
# Section 2.2.4 "Problems 301 to 400" (Table 2.19): 100 elementary ODEs, 24 IVPs.
# Continuation of §2.2.3, skewed toward higher-order constant-coefficient linear
# (2nd/3rd/5th order, homogeneous + forced) and nonlinear _with_linear_symmetries;
# same IVP handling (equation slot {ode, ic...}).  M24.  Baseline 1 (the sole
# residue 2.2.4-381, (x^2-1)y''-2xy'+2y==x^2-1, a variable-coefficient Legendre-type
# whose homogeneous is Kovacic but the nonhomogeneous var-params is not wired).
add_test(NAME dsolve_corpus_2_2_4_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_224.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 3)
# Section 2.2.5 "Problems 401 to 500" (Table 2.19): 100 elementary ODEs, 15 IVPs.
# Continuation of §2.2.4; a series-solution-heavy chunk (Edwards & Penney): 2nd-order
# linear (const + variable coeff), Airy/Emden-Fowler, Gegenbauer, Bessel, Jacobi/2F1,
# one Lienard.  Same IVP handling (equation slot {ode, ic...}).  M25.  Baseline 1 (the
# sole residue 2.2.5-459, x^2 y''+Cos[x] y'+x y==0, an IRREGULAR singular point at x=0
# whose only analytic solution is a one-parameter formal series -- a transcendental-
# coefficient equation Mathilda leaves unevaluated, matching Mathematica).
add_test(NAME dsolve_corpus_2_2_5_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_225.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 21)

# Section 2.2.6 "Problems 501 to 600" (Table 2.29, Edwards & Penney 6th ed.): 100
# ODEs -- 74 scalar (47 IVP) + 26 systems.  Dominated by forced linear
# constant-coefficient IVPs, including general forcing f(t) and DiracDelta impulses
# (M26 added the definite-integral / Green's-function variation of parameters, the
# DiracDelta sifting property under Integrate, and the HeavisideTheta/DiracDelta
# value rules).  Baseline 5 (M27 re-baseline: the harness now VERIFIES systems by
# back-substitution instead of skipping them, so all 100 are scored): 95 PASS =
# 72/74 scalar + 23/26 systems.  The 5 residues are the two scalar ones (2.2.6-524
# y''+x^4 y==0, an Emden-Fowler whose Bessel closed form exceeds the 8 s budget;
# 2.2.6-555 t x''+(t-2)x'+x==0, a non-elementary regular-singular reduction) plus
# three systems whose closed form exceeds the 8 s per-case budget.
add_test(NAME dsolve_corpus_2_2_6_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_226.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 9)

# Section 2.2.7 "Problems 601 to 700" (Table 2.31): 100 ODEs -- 50 scalar (23 IVP;
# elementary first-order: separable / quadrature / linear / homogeneous / Riccati) +
# 50 systems (25 2-D, 18 3-D, 7 4-D; 47 constant-coefficient, 3 variable-coefficient).
# The first section that is HALF systems, and the wave (M27) that made the corpus
# harness verify systems by back-substituting the multi-function solution.  Baseline
# 7: 93 PASS = 48/50 scalar + 45/50 systems.  Residues: 3 constant-coefficient
# systems whose closed form (irrational/complex eigenvalues + polynomial/exponential
# forcing) exceeds the 8 s budget (603/606/607); the 2 genuinely variable-coefficient
# non-triangular systems, an honest engine gap (604/608); the non-elementary
# y'=Log[1+y^2] (675); and the slow homogeneous-class-G y'=4(x y)^(1/3) (683).
add_test(NAME dsolve_corpus_2_2_7_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_227.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 6)

# Section 2.2.8 "Problems 701 to 800" (Table 2.33, Edwards & Penney): 100 scalar
# first-order ODEs (20 IVP), 0 systems.  Elementary families -- separable, linear,
# homogeneous (class A/G/C), exact (incl. fractional-power), Bernoulli (incl.
# fractional exponent), quadrature, plus a few y'=F(ax+by+c) substitution / Riccati
# forms.  Same territory as 2.2.1-2.2.4.  M28.  Baseline 1: 99 PASS.  The M28 wave
# fixed a Bernoulli cascade hang -- 757 (2 x Sin[y]Cos[y] y'==4x^2+Sin[y]^2) drove
# the Bernoulli exponent detector, which needs F algebraic in y, into a multi-second
# spin on a trig-in-y F, timing out the whole cascade before Linearizable could solve
# it; dsolve_bernoulli.c now declines fast when y appears non-algebraically.  Sole
# residue 2.2.8-783 (y'==1+x^2+y^2+x^2 y^4), a quartic-in-y equation solved by
# Maple/Mma/SymPy only via the general "solve-for-y then differentiate" (Maple's
# y=_G(x,y')) method Mathilda lacks -- declines cleanly, no wrong answer.
# Baseline 1 -> 2 (2026-10-26): 2.2.8-753 (Bernoulli) now takes 10.6 s against the prelude's 8 s: the Exact method's potential integral pays
#   ParallelMixedSpecial's 10 s cascade budget to decline (equally slow at v0.461; tasks/todo.md).
add_test(NAME dsolve_corpus_2_2_8_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_228.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 2)

# Section 2.2.9 "Problems 801 to 900" (Edwards & Penney): 100 scalar ODEs
# (35 IVP), 0 systems.  Dominated by second-order linear: 38 const-coeff
# homogeneous, 35 const-coeff nonhomogeneous (undetermined coefficients /
# variation of parameters), 11 Euler/Emden-Fowler, plus 7 with x(t) as the
# dependent variable (862-868), 3 complex-coefficient (857/858/859), and 6
# first-order (separable / homogeneous / Bernoulli / Abel).  M29.  Baseline 0:
# 100 PASS -- the section is fully covered out of the box by the existing
# const-coeff (any order), Euler, variation-of-parameters/Green's-function and
# first-order specialists.  No ODE-solver fix was needed; the M29 wave added
# piecewise derivatives for Floor/Ceiling/Round/IntegerPart/FractionalPart
# (src/calculus/deriv.c) so 898 (y''+9y==2 Sec[3x]), whose variation-of-
# parameters solution carries a Floor branch-tracking term, verifies numerically
# instead of relying on the non-numericizable "trust DSolve" path.
add_test(NAME dsolve_corpus_2_2_9_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_229.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 0)

# Section 2.2.10 "Problems 901 to 1000" (Edwards & Penney): 100 records --
# 56 scalar (15 IVP) + 44 systems.  Constant-coefficient linear (2nd/3rd/4th
# order, homogeneous + forced, real/repeated/complex roots), Euler-Cauchy (2nd &
# 3rd order, incl. Bessel), and 44 first-order LINEAR SYSTEMS (2x2/3x3/4x4 const
# matrices, mostly homogeneous, 2 forced).  M30.  Baseline 0: 100 PASS.  Two
# root-cause fixes the section surfaced (both in the linear-ODE machinery):
#  - 924 (2x2 forced system, Sqrt[89] irrational eigenvalues) ran >90s because
#    Integrate rationalised the 1/lambda^k VoP coefficient into a hundreds-of-
#    digit integer; dsolve_linsys.c now abstracts a REAL-irrational eigenvalue to
#    a fresh symbol before the integral (Simplifying the algebraic coefficients,
#    safe once exponents are symbolic) and substitutes it back -- 0.6s.  Complex
#    eigenvalues stay concrete (927's e^{a t}Cos/Sin path is unaffected).
#  - 907 ((x^2-1)y''-2x y'+2y == x^2-1, a Legendre-type inhomogeneous var-coeff
#    ODE) declined: Kovacic solved only the homogeneous equation.  It now accepts
#    a forcing (dsolve_second_order_PQ_forced), de-obfuscates the fundamental set
#    (Exp[c Log u]->u^c, split radicands, PowerExpand -> the clean {x,(x-1)^2}),
#    and closes with variation of parameters (dsolve_kovacic.c).
add_test(NAME dsolve_corpus_2_2_10_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2210.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 0)

# Section 2.2.11 "Problems 1001 to 1100" (Edwards & Penney): 100 records --
# 59 scalar (13 IVP) + 41 systems.  A large leading block of FIRST-ORDER CONSTANT-
# COEFFICIENT LINEAR SYSTEMS (1001-1041, 2x2..6x6, defective/repeated/complex
# spectra), then scalar quadrature/separable/first-order-linear and second-order
# linear (const-coeff missing_x, exact, Euler, Gegenbauer, Emden-Fowler, Lienard,
# Airy).  M31.  Baseline 0: 100 PASS.  Two root-cause fixes the section surfaced:
#  - 1014 ({x1'=2x1, x2'=-7x1+9x2+7x3, x3'=2x3}, a DAG solved by TriangularSystem):
#    the integrating-factor solve of the peeled x2 equation asked Integrate for
#    Integrate[E^{-9x}(7 C[j]E^{2x}-7 C[k]E^{2x}), x] -- a product of an exponential
#    with a SUM of exponentials, Times[c, Plus[...]], with the exponents uncombined.
#    Integrate took the exponential-substitution path and returned, in 55s, a branch-
#    WRONG antiderivative (a spurious (-1)^(1/9) factor; accepted here because its
#    residual is zero-test-undecidable).  ROOT FIX in src/calculus/integrate.c:
#    try_linearity now distributes a product over a sum factor (Integrate is linear:
#    c(g+h) -> cg+ch, committing only if every term closes elementary), so the
#    exponentials collapse (E^{-9x}E^{2x}->E^{-7x}) -- fast and correct, and it fixes
#    the reported direct-Integrate bug too (test_integrate_dispatch.c).
#  - 1001 (4x4 constant system, eigenvalues {16,32,48,64}): the solution is CORRECT
#    but back-substitutes to a difference of E^{64x}-scale terms that, under the
#    prelude's 20-digit numeric sweep at x~1.1..3, looks large (catastrophic
#    cancellation) -> falsely "BAD" -> UNEVAL.  dsolve_corpus_prelude.m now re-
#    evaluates a not-small residual sample at 200-digit precision: a true zero
#    collapses to ~0, a genuine nonzero stays nonzero.  Monotone: can only lower a
#    section's non-PASS count, never raise it, never introduces a FAIL.
add_test(NAME dsolve_corpus_2_2_11_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2211.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# Section 2.2.12 "Problems 1101 to 1200" (Edwards & Penney): 100 records --
# 100 scalar first-order ODEs (38 IVP), 0 systems.  Elementary first-order
# territory (separable/linear/quadrature/homogeneous/Bernoulli/exact) plus a few
# Abel/Riccati (mostly homogeneous class A) and two solvable-for-y/x forms.  M32.
# Baseline 3 (97/100): went 80/19/1 -> 97/3/0 via three root-cause fixes the
# section surfaced -- crucially it repaired a WRONG ANSWER (the section's sole FAIL):
#  - IVP constant-fitting (dsolve_common.c): drop a fitted branch that still carries
#    a generated C[k] or an Undefined value (an unsatisfiable +/- or Root branch is
#    not a solution), and Bernoulli emits both real signs for an even 1-n root so the
#    IVP fitter selects the branch through the initial point.  Fixed FAIL 1147 plus 11
#    UNEVAL IVPs (1138,1140,1141,1143,1144,1145,1146,1149,1150,1152,1153).
#  - Separable recognizer (dsolve_separable.c): accept generic-parameter splits, and a
#    new implicit twin-try (dsolve_separable_implicit_try, mirroring Exact/ExactImplicit)
#    returns the first integral Integrate[1/h,y] == Integrate[g,x] + C[1] -- keeping a
#    non-elementary integral unevaluated -- when the relation does not invert for y
#    (1133,1157?no,1173,1186; Root-form cubic IVPs 1149/1150).
#  - Integrate Gaussian->Erf/Ei/PolyLog recognizer (risch_special.c): emitted the
#    antiderivative in a literal x for EVERY integration variable; now threads the real
#    variable (Integrate[E^(a^2/2),a] was ...Erf[.. x ..]).  Fixed 1182/1190.
# Residue (3, research-grade, NOT wrong answers): 1135 (y=_G(x,y'), transcendental
# d'Alembert -- induced p-ODE non-cascade-solvable), 1200 (x=_G(y,y'), cannot even be
# solved-for-x: E^x plus linear x), 1157 (Abel 2nd kind (a y+b)/(c y+d), the M13 gap).
add_test(NAME dsolve_corpus_2_2_12_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2212.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 4)

# Section 2.2.13 (Problems 1201-1300, Edwards & Penney): 100 records, 32 IVP,
# 0 systems.  52 second-order (incl. 6 Euler-Cauchy "Emden-Fowler") + 48
# first-order (separable/linear/homogeneous/exact/Abel/symmetry).  Baseline set
# after the M33 wave; research-grade Abel-2nd-type residue declines (bounded).
add_test(NAME dsolve_corpus_2_2_13_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2213.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 3)

# Section 2.2.14 (Problems 1301-1400, Boyce & DiPrima): 100 records, 25 IVP,
# 1 system.  2nd-order-linear dominated -- 38 _with_linear_symmetries, 19
# _missing_x (const-coeff), 13 nonhomogeneous, 12 Emden-Fowler, 11 exact.
# Baseline 90/100 (0 FAIL) -> 99/100 via three M34 root-cause fixes:
#  - Robust variation of parameters (dsolve_common.c): the symbolic-limit definite
#    convolution (Integrate[..,{vpS,0,x}]) is reserved for DiracDelta/causal forcing
#    and bounded; elementary/arbitrary forcing keeps an inert indefinite Wronskian
#    integral instead of the escalating parametric integral (1337,1341,1350,1354).
#  - Bounded cascade hangs (dsolve_kovacic.c, dsolve_exactode.c): TimeConstrained
#    heavy sub-solves so a Heun-class Kovacic (1392/1393) and an exact-ODE whose
#    reduction has a non-elementary quadrature (1384) decline promptly and fall
#    through to the Frobenius ordinary-point series.
#  - 2nd-order IVP fit fall-through (dsolve_common.c): a general solution that
#    cannot be fitted at a singular IC point (Bessel basis at x=0, 1381) declines so
#    the cascade continues to the origin-centered series; and an ordinary-point
#    series about the IC point x0!=0 with transcendental coefficients (1385).
# Residue (1, NOT a wrong answer): 1360 forced Duffing u''+u'+u^3/5==Cos[t] --
# genuinely nonlinear, no closed form in Maple/Mathematica/Sympy.
add_test(NAME dsolve_corpus_2_2_14_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2214.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 12)

# Section 2.2.15 (Problems 1401-1500, Boyce & DiPrima): 100 records, 18 IVP,
# 61 systems (53 2x2 + 8 3x3 constant-coefficient linear).  Scalars: high-order
# constant-coefficient linear (1462-1489) + step/piecewise-forced 2nd-order IVPs
# (1492-1500).  Baseline (pre-M35) 98/100 counted the 1492-1500 family PASS, but
# they were FALSE passes: DSolve returned an inert Integrate[UnitStep[...]*Cos,t]
# the prelude could not numericize (UNK -> trusted).  M35 adds DSolve`PiecewiseForcing
# (interval continuation -> verified Piecewise closed form) so they now genuinely
# solve; residue 2 (1463 4th-order transcendental, 1469 3rd-order variable-coeff --
# both also unsolved by SymPy).
add_test(NAME dsolve_corpus_2_2_15_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2215.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 3)

# Section 2.2.16 (Problems 1501-1600, Boyce & DiPrima): 100 records, 56 IVP,
# 0 systems.  Buckets: 77 elementary first-order (39 separable, 25 linear, 13
# quadrature) + 18 step/impulse-forced linear IVPs (1501-1518, 16 2nd-order + 2
# high-order nonhomogeneous: UnitStep/Heaviside -> PiecewiseForcing, DiracDelta
# -> variation-of-parameters, one mixed DiracDelta+UnitStep 1508) + 5 specials
# (Clairaut 1536, Riccati 1577, first-order symmetry 1575/1576, class-A 1561).
# M36: 97/100, 0 FAIL.  1590 (cubic-log separable, SymPy-unsolved) fixed via the
# >=3-log non-invertible gate -> implicit first integral.  Residue 3: 1508
# (mixed DiracDelta+UnitStep) and 1509 (Sin+DiracDelta, irrational roots) both
# churn the impulse convolution; 1534 (converter picks the parameter `a` as the
# independent variable of y'==a y^((a-1)/a)).
add_test(NAME dsolve_corpus_2_2_16_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2216.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 4)

# Section 2.2.17 (Problems 1601-1700, Nasser Abbasi): 100 records, 28 IVP, 0
# systems.  First-order-dominated: 27 homogeneous, 23 Abel-tagged (most overlap
# _homogeneous/_exact and already solve), 14 separable, 8 Bernoulli, 8 exact, 6
# quadrature, 4 linear, 2 Riccati, plus 8 Nasser tags `y=_G(x,y')` (no standard
# method).  M37: baseline 79/100 with 5 FAIL (wrong fractional-power branches) ->
# 87/100, 0 FAIL.  Fixed the 5 FAILs via the numeric branch filters / verifying-root
# fitter / prelude-matching post-fit gate (dsolve_common.c), and added DSolve`AbelAIR
# (scaling reduction u=y/s -> separable) closing 1604/1606/1607/1676.  Residue 13
# (bounded declines, no wrong answers): the y=_G nonelementary set (1609-1618),
# 1601 (ds_solve garbled inversion), 1624 (cube-root real-branch), 1673 (Riccati),
# 1681/1689 (nonelementary integrating factor), 1691.
add_test(NAME dsolve_corpus_2_2_17_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2217.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 15)

# Section 2.2.18 (Problems 1701-1800, Nasser Abbasi): 100 records, 14 IVP, 0
# systems.  45 first-order / 55 second-order (no order >= 3).  Mixed: 25 2nd-order
# _with_linear_symmetries, 17 2nd-order linear (exact/(non)homog), 10 separable, 8
# 2nd-order _missing_x, 11 Abel-2nd-kind, 8 quadrature, 5 Emden-Fowler (linear/Euler
# subtype), plus Bernoulli/Riccati/linear/homogeneous.  M38: baseline 95/100, 0 FAIL
# -> 96/100, 0 FAIL.  Fixed the zero_test decay false-positive that made Kovacic drop
# an inhomogeneous forcing (ds_is_structural_zero gates the Wronskian in
# dsolve_variation_of_parameters and Kovacic's forcing detection); 1763 now solves
# with its particular.  Residue 4 (bounded declines, all sympy=False): 1708/1709
# (Abel-2nd-kind class B, M13), 1729 (non-elementary integrating factor), 1769 (needs
# Int[E^x/Sqrt[x]] -> Erfi, a deep-Risch Erf-tower extension).
add_test(NAME dsolve_corpus_2_2_18_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2218.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# Section 2.2.19 (Problems 1801-1900, Nasser Abbasi): 100 records, 27 IVP, 0
# systems.  Second-order-linear dominated: 3 Riccati, ~30 nonhomogeneous 2nd-order
# linear (many sympy=False, transcendental forcing Tan[3x]/Sec^2/E^x Sec x/logistic),
# many _with_linear_symmetries variable-coefficient homogeneous, Emden-Fowler,
# Gegenbauer.  M39: baseline 94/100, 0 FAIL.  Gaps attacked by cluster --
# change-of-variable + VoP (power sub t=x^k -> Bessel, forcing through changevar,
# bounded VoP), IVP fit + log-power normalization, exact 2nd-order first integral.
# Baseline 25 -> 27 (2026-10-26): every non-PASS case of this section was non-PASS at 6ef80ba5 itself (re-run 2026-10-26 with that
#   commit's prelude); the 25 there was not reproducible.
add_test(NAME dsolve_corpus_2_2_19_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2219.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 27)

# Section 2.2.20 (Problems 1901-2000, Nasser Abbasi): 100 records, 34 IVP, 0
# systems.  ALL homogeneous 2nd-order linear with a regular singular point
# ("Series expansion around x0"); 86 _with_linear_symmetries, 12 _exact _linear.
# First section converted from the site's new LaTeXML pages (the old tex4ht
# indexsubsectionN.htm URLs are now redirect stubs; latex_ode_to_mathilda.py
# gained a LaTeXML branch).  Baseline 96/100, 0 FAIL.  The 4 non-PASS
# (1916 symbolic-parameter Heun; 1941/1964/1976 Kovacic Case-1 Riccati churn on a
# regular-singular series ODE that times out before the Frobenius fallback) are
# bounded declines, not wrong answers -- see STATUS.md.
add_test(NAME dsolve_corpus_2_2_20_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2220.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 42)

# Section 2.2.21 (Problems 2001-2100, Nasser Abbasi): 100 records, 0 IVP, 0
# systems.  ALL homogeneous 2nd-order linear regular-singular ("Series expansion
# around x=0"); 86 _with_linear_symmetries, 9 _exact _linear, 1 Emden-Fowler.
# Baseline 96/100, 0 FAIL.  The 4 non-PASS (2003/2005/2006/2080) are the same
# Kovacic Case-1 churn class as 2.2.20 -- bounded declines, no wrong answers.
# Baseline 28 -> 31 (2026-10-26): as 2.2.19: every non-PASS case was non-PASS at 6ef80ba5 itself.
add_test(NAME dsolve_corpus_2_2_21_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2221.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 31)

# Section 2.2.22 (Problems 2101-2200, Nasser Abbasi): 100 records, 19 IVP, 0
# systems.  Dominated by higher-order (3rd-6th) constant-coefficient linear ODEs
# (36 homogeneous _missing_x, 49 nonhomogeneous with E^x*poly / E^x*(poly Cos +
# poly Sin) / mixed forcing), a 3rd-order Euler-Cauchy IVP family (2106-2111,
# incl. a fully symbolic-IC problem), and 5 2nd-order variable-coefficient
# regular-singular series ODEs (2101-2105).  Baseline 100/100, 0 FAIL, 0 crash
# (M41): the converter learned <var>\cos( juxtaposition (2185), and the Frobenius
# method gained the positive-integer indicial-root-difference / logarithmic
# second-solution case (2101/2103/2104) -- plus a general series.c fix for
# scalar * Laurent-SeriesData order truncation.
add_test(NAME dsolve_corpus_2_2_22_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2222.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 1)

# Section 2.2.23 (Problems 2201-2300, Nasser Abbasi): 100 records, 17 IVP, 55
# systems.  The first SYSTEMS-heavy section since 2.2.15: 45 scalar (higher-order
# 3rd-6th constant-coefficient linear nonhomogeneous 2201-2220, 3rd/4th-order
# Euler-Cauchy IVPs 2221-2233, general F(x)-forcing 2234-2237, elementary
# first-order 2293-2300) + 55 constant-coefficient homogeneous 2x2/3x3 linear
# systems (2238-2292; real / complex / repeated-defective / irrational-Root
# spectra).  Solved by LinearConstantCoefficients / UndeterminedCoefficients /
# EulerCauchy / ExactODE (scalars) and LinearFirstOrderSystem (Jordan matrix
# exponential; systems).  Baseline argv3 = the STATUS.md non-PASS count.
add_test(NAME dsolve_corpus_2_2_23_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2223.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 2)

# Section 2.2.24 (Problems 2301-2400, Nasser Abbasi): 100 records, 51 IVP, 0
# systems.  Mixed first-order (separable / linear / homogeneous class A/C / exact
# / Bernoulli / Riccati / Abel / Lagrange-d'Alembert) + second-order (missing_x,
# with_linear_symmetries, Emden-Fowler, Gegenbauer/Legendre).  Solved across the
# scalar cascade (Separable / LinearFirstOrder / Exact / Riccati->specialform
# Airy/Bessel / Kovacic / EulerCauchy / reduction).  Baseline argv3 = the
# STATUS.md non-PASS count (lowered by each landed wave).
# M44: regenerated with the fixed converter (independent-variable juxtaposition +
# autonomous-parameter fixes), which corrected 7 latent wrong-equation records.
# 2327 (y'=k(a-y)(b-y)) now solves (was mistranscribed to indvar `a`, ABORT); the
# corrected (correct-equation) 2353 (Abel) and 2357 (Bernoulli, nonelementary
# integrating factor) are now honest UNEVAL where the buggy corpus had them PASSing
# a DIFFERENT (t-as-constant) equation -- so the honest non-PASS is 9, not 8.
# M48 corrected the EQUATION of 2360 (y'=t*sqrt(1-y^2), y(0)=1) -- mis-transcribed
# `tSqrt[...]` (a bogus glued head from `t\sqrt{...}`; fixed by the general converter
# \sqrt letter-juxtaposition rule in latex_ode_to_mathilda.py, which also fixed
# 2.2.26-2536 and 2.2.29-2890).  The verdict is unchanged (it was already PASS as an
# implicit separable solution -- formal even on the garbled head -- and is now the
# faithful ArcSin[y]=t^2/2+Pi/2), so the baseline stays 9 (measured non-PASS 8 + the
# standing 1-margin for the flaky fork-timeout cluster).
add_test(NAME dsolve_corpus_2_2_24_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2224.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 14)

# Section 2.2.25 (Problems 2401-2500, Nasser Abbasi): 100 records, 32 IVP, 0
# systems.  Second-order-linear-heavy: constant-coefficient nonhomogeneous (incl.
# sec forcing + resonant fractional-power forcing), Airy / Hermite / Legendre /
# Chebyshev / Laguerre / Gegenbauer / Bessel (symbolic order), Euler-Cauchy,
# regular-singular (Frobenius), Emden-Fowler nonlinear, and first-order separable /
# linear / exact / homogeneous.  Solved across the 2nd-order stack (Kovacic /
# SpecialFunctionForm hypergeometric+Bessel+Airy recognizers / Frobenius fallback /
# UndeterminedCoefficients / VariationOfParameters / EulerCauchy).  Baseline argv3 =
# the STATUS.md non-PASS count.  M45 lowered this 4 -> 3: 2410 (polynomial-solution
# variable-coefficient nonhomogeneous) now solves via the new PolynomialSolution
# method (clean-basis VoP; see dsolve_ratsol2.c).  Residue 3 (all sympySolved=False --
# SymPy fails them too): 2409 (parabolic-cylinder + forcing), 2444 (transcendental-
# coefficient power series, slower than the 8 s harness bound), 2477 (non-elementary
# integrating factor).
add_test(NAME dsolve_corpus_2_2_25_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2225.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 19)

# Section 2.2.26 (Problems 2501-2600, Nasser Abbasi): 100 records, 50 IVP, 0
# systems.  A Braun-textbook section: a first-order-nonlinear-heavy front half
# (homogeneous class A/C, dAlembert, Bernoulli, Abel, exact, separable, Riccati)
# and a second-order block (constant-coefficient "missing x", Euler-Cauchy,
# Emden-Fowler, Gegenbauer, with-symmetry).  Baseline 87 -> 89 with two general
# root-cause fixes (0 FAIL, 0 regression): the Bernoulli DSolve`Y integrating-factor
# leak (dsolve_bernoulli.c, 2532) and the polynomial-solution 2nd-order path
# (dsolve_ratsol2.c, 2592 -- also 2.2.25-2410).  Baseline argv3 = the STATUS.md
# non-PASS count.  Residue 11 (all sympySolved=False -- SymPy/Mathematica fail them
# too): non-integrable Riccati y'=e^{-t^2}+y^2 (2524/2525/2526), Abel y'=y^3+e^{-5t}
# (2528), implicit y=G(x,y')/x=G(y,y') forms (2514/2527/2530/2531/2537), rational
# (2539), abstract-coefficient y''+p(t)y'+q(t)y (2591).  M48 corrected the EQUATION
# of 2536 (y'=t*sqrt(1-y^2), y(0)=1; same `tSqrt[...]` glue bug as 2.2.24-2360, fixed
# by the general converter \sqrt rule) -- verdict unchanged (already PASS), baseline
# stays 11.
# Baseline 14 -> 15 (2026-10-26): 2.2.26-2524..2526 used to return implicit Riccati answers that are WRONG (residual 0.26 / -3.05 by
#   the implicit-function rule); they now decline.
add_test(NAME dsolve_corpus_2_2_26_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2226.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 15)

# Section 2.2.27 (Problems 2601-2700, Nasser Abbasi): 100 records, 96 scalar
# (39 IVP), 4 systems.  A 2nd-order-linear-heavy section: constant-coefficient
# nonhomogeneous (UndeterminedCoefficients/VariationOfParameters), missing-y
# reduction, Emden-Fowler (Airy/Bessel-reducible), 2nd-order exact linear,
# Gegenbauer/Jacobi/Laguerre/Bessel/Lienard special forms, with-linear-symmetries,
# and 4 constant-coefficient 2x2 linear systems (two forced).  Baseline argv3 =
# the STATUS.md non-PASS count.
add_test(NAME dsolve_corpus_2_2_27_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2227.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 17)

# Section 2.2.28 (Problems 2701-2800, Nasser Abbasi): 100 records, 18 scalar
# (3 IVP), 82 systems -- a systems-heavy section: constant-coefficient linear
# systems (2x2/3x3/4x4, homogeneous + E^t/trig/impulse/step-forced) plus 18
# higher-order (3rd-6th) constant-coefficient scalar linear ODEs (homogeneous +
# arbitrary-forcing VoP).  Baseline argv3 = the STATUS.md non-PASS count.
# Residue 14 (all systems): 8 nonlinear systems (2788-2795, sympy=False, no
# closed form) + 3x3 E^t (2785, sympy=False) + system arbitrary forcing f1[t]/
# f2[t] (2708/2762/2780) + system DiracDelta/UnitStep forcing (2781/2782).
add_test(NAME dsolve_corpus_2_2_28_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2228.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 15)

# Section 2.2.29 (Problems 2801-2900, Nasser Abbasi): 100 records, 75 scalar
# (21 IVP), 25 systems.  A first-order-nonlinear + linear-systems section: 2x2/3x3/
# 4x4 constant-coefficient linear systems (incl. the subscripted x1/x2 family),
# autonomous 2nd-order "missing x" reducibles, Sturm-Liouville eigenvalue BVPs
# (y''+lam y=0), and a large first-order block (separable, linear, homogeneous
# class A/C, dAlembert, Abel, Bernoulli, exact).  Solved across the first-order
# stack + constant-coefficient linear-system solver.  Baseline argv3 = the
# STATUS.md non-PASS count.  Three general converter fixes landed with this section
# (latex_ode_to_mathilda.py): the \sqrt letter-juxtaposition glue (2890, also prior
# 2.2.24-2360 / 2.2.26-2536), the `\textit{x\_}N` italic-glued subscript (2824), and
# system dependent-variable `h` wrongly read as an arbitrary function (2806/2807).
# Residue 12 (11 sympySolved=False, no elementary closed form): 7 nonlinear systems
# (2811/2813-2818), 4 autonomous 2nd-order needing elliptic/hyperelliptic forms
# (2820/2821/2822/2823 Duffing), + 2819 (z''+z^3=0; elliptic-integral solution,
# DSolve times out at the 8 s harness bound -- deferred).
add_test(NAME dsolve_corpus_2_2_29_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2229.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 12)

# DSolve corpus regression gate: Nasser Abbasi's ODE collection, section 2.2.30
# (Problems 2901-3000, 12000.org).  100 scalar first-order ODEs (24 IVPs, 0 systems):
# a large homogeneous class A/C/G + Abel + rational + Bernoulli + linear + exact +
# separable block, plus symmetry/dAlembert cases.  Solved across the first-order
# stack.  Baseline argv3 = the STATUS.md non-PASS count (7).  Two general fixes
# landed with this section: (1) latex_ode_to_mathilda.py now treats a Greek-letter
# macro (\theta) as a first-class VARIABLE -- the independent variable of a
# dr/d\theta ODE (2972/2973/2992) or a dependent function \theta'(t) (2984) -- gated
# to first-order for the indvar case so 2nd-order eigenvalue \lambda parameters
# (2.2.29-2834ff) are byte-identical; (2) dsolve_linear_factor_solve rationalises an
# inverse-hyperbolic integrating factor Exp[c ArcTanh[x]] via TrigToExp before the
# mu*q integral (2980 linear ODE previously spun to the 8 s bound).  Residue 7:
# 4 sympySolved=False (2923/2944/2948/2955, no elementary closed form) + 3 deferred
# sympy=True gaps (2933 dAlembert non-elementary intermediate integral, 2970 Lie
# symmetry, 2979 IVP fit over 4 nested-radical branches).
add_test(NAME dsolve_corpus_2_2_30_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2230.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# DSolve corpus regression gate: Nasser Abbasi's ODE collection, section 2.2.31
# (Problems 3001-3100, 12000.org).  100 scalar ODEs (20 IVPs, 0 systems): a
# first-order block (3001-3056: homogeneous class A/C/G + Abel-2nd-type + rational
# + Bernoulli + linear + exact + separable) followed by a constant-coefficient
# linear block (3057-3100: 2nd/3rd/high-order missing-x + quadrature), all solved
# across the first-order stack and LinearConstantCoefficients.  Baseline argv3 = the
# STATUS.md non-PASS count (1).  One general fix landed with this section:
# dsolve_corpus_prelude.m::dsResidVerdict now substitutes a high-precision REAL for
# the independent variable (never an exact rational) during numeric back-
# substitution -- an exact iv formed (hugeRational)^(3/2) in a radical residual whose
# square-factor extraction hung Power for minutes (3043: y'x=2y+2x^4 y^3, y[1]=1,
# solved instantly by DSolve but scored a spurious UNEVAL).  Residue 1: 3049
# (homogeneous IVP y[0]=1 whose explicit radical branches factor x, forcing y(0)=0,
# so the y(0)=1 condition cannot be fitted -- same deferred class as 2.2.30-2979).
# v0.6162: gate 1 -> 2, an EXPOSED wrong answer, not a regression.  3049's answer
# x Sqrt[(-6x^4 + Sqrt[4x^4 + 36x^8])/(2x^4)] is Sign[x] Sqrt[-3x^2 + Sqrt[1 + 9x^4]]
# -- the true solution only for x > 0 -- and passed only because the verifier's
# two-sided Limit at x = 0 wrongly returned 1; it is now (correctly) Indeterminate.
# 3056 is the pre-existing residue.
add_test(NAME dsolve_corpus_2_2_31_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2231.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 2)

# DSolve corpus regression gate: Nasser Abbasi's ODE collection, section 2.2.32
# (Problems 3101-3200, 12000.org).  100 scalar ODEs (8 IVPs, 0 systems): entirely
# constant-coefficient LINEAR ODEs (2nd/3rd/high-order nonhomogeneous) with
# polynomial / exponential / sinusoid forcing + resonance, plus variation-of-
# parameters-only forcing (Sec, Tan, Csc, Log).  Solved by UndeterminedCoefficients
# + LinearConstantCoefficients (VoP).  Baseline argv3 = the STATUS.md non-PASS count.
# M52 ratcheted this 4 -> 3: 3155 (y''+a^2 y==Sec[a x]) was a masked WRONG answer for a
# symbolic coefficient (Sec[a x]/a^2 + Re/Im mush) and is now DETERMINISTICALLY fixed
# (dsolve_homog_basis field-arithmetic beta = Sqrt[-r^2] for the pure-imaginary pair, +
# UndeterminedCoefficients Simplify-before-zero-test so Sec forcing declines to VoP; see
# the M52 changelog).  The remaining 3 are TIMING-sensitive (not solver bugs), so the
# baseline keeps headroom for them: 3165 (y''+y==Tan[x/3]^2, cold DSolve > 8 s -- still
# UNEVAL as measured) and 3161/3164 (y''+4y==Sec[x]Tan[x], y''+9y==Csc[2x], correct VoP
# whose cold solve sits right at the 8 s bound -- PASS when the machine is unloaded).
# 0 FAIL.
add_test(NAME dsolve_corpus_2_2_32_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2232.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 3)

# 12000.org "Solving ODEs" section 2.2.33 (Problems 3201-3300).  M53: 100 records
# (93 scalar [14 IVP], 7 systems).  Measured 77/100 scalar PASS, 0 FAIL, 23 UNEVAL
# (systems verified too).  Baseline argv3 = the non-PASS count (23), all UNEVAL and
# mostly the reducible-mu class (_mu_x_y1 / _mu_y_y1 / _mu_xy -- the M18 Stage-2
# target) plus quadrature / dAlembert / rational gaps and one converter miss (3296,
# a multi-line array ODE row the tex4ht->Mathilda converter cannot extract).  0 FAIL:
# case 3279 (y''==(y')^2 Sin[x], y[0]==0, y'[0]==1/2) initially shipped a WRONG y==0
# (a degenerate Solve fit at a removable singularity that meets y[0] but not y'[0]);
# the M52-adjacent ds_fit_meets_conditions gate (dsolve_common.c) now rejects a fit
# violating any point condition at ANY order, so it declines honestly instead.  M54
# lowered the baseline 23 -> 22: 3256 ((1-x^2)y''+x y'==1) flipped UNEVAL -> PASS after
# the Kovacic Q==0 early-decline gate (Kovacic churned to its 5 s budget on this y-free
# equation ahead of ReductionOfOrder, which now solves it in ~0.05 s).
# Baseline 10 -> 11 (2026-10-26): 2.2.33-3275/-3277 regressed at b3c5eb34 (v0.267): the general solution's Tanh family meets these IVP
#   conditions only at complex constants (tasks/todo.md).
add_test(NAME dsolve_corpus_2_2_33_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2233.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 11)

# 12000.org "Solving ODEs" section 2.2.34 (Problems 3301-3400).  M61: 100 records, all
# scalar (16 IVP), 0 systems.  Three sub-blocks: first-order nonlinear solvable-for-y'
# (dAlembert / Clairaut / homogeneous class A,C,G), genuine IVPs whose reference answer
# is a Taylor series, and second-order linear at a regular singular point (homogeneous
# and nonhomogeneous).  Baseline argv3 = the measured non-PASS count (9), 0 FAIL, 0
# crash, measured twice per-case identical.  Went 80 -> 91 on five root-cause fixes:
# an inert Inactive[Integrate] variation-of-parameters particular in a new LAST cascade
# slot (3387/3388/3389/3392/3395), the autonomous stage-1 constant fitted from the
# point conditions (3345/3347), the separable singular solution for an IVP the regular
# family provably cannot reach (3336), two latency root causes with reach well beyond
# this corpus (3312/3331 -- an uncancelled dY/dX in the parametric verify, and
# NthAlgebraic's unbounded per-root recursion), a Clairaut equation written nonlinearly
# in y (3331), and one converter fix (3313, a whole-LHS product misread as a point
# condition -- which also repaired the standing 2.2.33-3296 and 2.2.16-1593 misses).
# The residue 9 is honest: six have no closed form at all (3319/3338/3341/3342/3348/
# 3349 -- Maple and Mathematica answer them with a Taylor series, which is a separate
# capability and deliberately NOT bolted on here, since a truncated series would score
# as a pass-on-trust), 3393/3394 need a series PARTICULAR (FrobeniusSeries/PowerSeries
# decline all forcing -- the named next step), and 3346's stage-2 quadrature is elliptic.
add_test(NAME dsolve_corpus_2_2_34_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2234.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 18)

# 12000.org "Solving ODEs" section 2.2.35 (Problems 3401-3500).  M62: 100 records, all
# scalar (31 IVP), 0 systems; Riley-Hobson-Bence, Robert H Martin 1983, Martin-Reissner
# 1961.  Three sub-blocks: elementary first order (30 quadrature / 16 separable / ~20
# linear, 3402-3458), first-order exact / homogeneous class A,C,G / symmetry [F(x),G(y)]
# / Bernoulli (3459-3481), and a higher-order block (3401, 3482-3500): 2nd-order linear
# homogeneous and nonhomogeneous, missing-x, shifted Euler, 3rd-order constant
# coefficient, 3rd-order exact nonlinear, 3rd-order missing-y, Gegenbauer at symbolic
# eigenvalue.  Baseline argv3 = the measured non-PASS count (2), 0 FAIL, 0 crash, 0
# timeout, measured twice per-case identical.  Went 95 -> 98 on four root-cause fixes:
# TimeConstrained now CLAMPS a nested budget instead of refunding it (3401's Kovacic
# closure went 375 s -> 9.85 s and every corpus budget became an actual bound); a
# symbolic-exponent x^p E^(a x^m) -> incomplete-Gamma recogniser in Integrate (3495,
# 12.9 s-to-fail per integral -> 0.03 s and a closed form); the sequential scalar
# constant fit for a constant nested inside a Log, which Solve's list form cannot
# invert (3482); and ExactODE generalised to a NONLINEAR total derivative by a jet
# peel, plus the per-nesting-level first-integral constant that repairs an incomplete
# general solution (3497; the aliasing also hit 3498, which PASSed with two constants
# for a third-order ODE).  The residue 1 is honest: 3481 is the IVP whose explicit
# branches all degenerate at the initial point (the deferred class shared with
# 2.2.30-2979 and 2.2.31-3049).  3401, a forced regular-singular equation, PASSes in
# ~4.2 s of CPU; it read UNEVAL under a loaded parallel run while the prelude's
# budgets were wall time (they are CPU time now).
add_test(NAME dsolve_corpus_2_2_35_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2235.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 1)

# 12000.org "Solving ODEs" section 2.2.36 (Problems 3501-3600).  M63: 100 records, all
# scalar (9 IVP), 0 systems; Goode & Annin 4th ed 2015 (44), Goode 2nd ed 2000 (43),
# Riley-Hobson-Bence 2nd ed 2002 (13).  Three blocks: 3501-3513 second-order linear with
# z as the independent variable (series / special-function -- Jacobi, Laguerre and
# Gegenbauer at a symbolic eigenvalue, Lienard, Emden-Fowler); 3514-3556 elementary first
# order (24 separable / 22 linear / 17 homogeneous class A / 9 dAlembert / 10 rational);
# 3557-3600 second-order missing-x constant-coefficient + Euler-Cauchy + quadrature
# (incl. a symbolic-exponent y'' == x^n and a 3rd-order quadrature IVP), with 3592-3600
# repeating 3514-3522 so a fix there scores twice.  Baseline argv3 = the measured
# non-PASS count (1), 0 FAIL, 0 crash, 0 timeout, measured twice per-case identical on
# both sides.  Went 96 -> 99 on ONE root-cause fix, whose diagnosis was not the one the
# symptom suggested: 3521/3527/3599 are upstream _separable with sympy=True and each spun
# to the 8 s wall, but DSolve`Linearizable already answered all three from the ORIGINAL
# equation in 0.06-0.11 s, three cascade slots later.  DSolve`Separable -- slot 7 of 52,
# with no bound on its own antiderivatives -- was spending the whole solve first, and not
# in its split search (the separability zero test is 2.4 ms) but in Integrate on its own
# SAMPLED integrands: sampling at integer points turns a mixed-angle kernel into a
# shifted one (Csc[2] Csc[x] Cos[x-2]), each ~20 s to come back unevaluated.  Separable
# now attempts both integrals under a 6 s wall-clock deadline SHARED by its explicit
# entry and its implicit twin, so a hopeless integrand costs the cascade one budget
# rather than one per path.  Both a TrigExpand-before-sampling rewrite (faster, but it
# claims the records for the implicit twin, whose relation carries the sampling artefact
# Cot[2] where the cascade returns the explicit ArcCos Mathematica gives) and a
# per-integral bound (1 s loses 2.1.2-1134, whose answer legitimately carries an
# unevaluated Integrate needing ~5 s to be DECIDED; 2 s leaves it on the boundary) were
# built, measured and discarded.  The budget bounds any integrand, not one trig shape:
# the autonomous non-elementary y' == -2 ArcTan[y]/(1+y^2) goes 7.76 s -> 1.39 s and
# y' == Cos[x]^2 Cos[2y]^2 14.2 -> 8.0 s.  Residue 1 is honest: 3579 is y=_G(x,y') with
# sympy=False, the documented non-elementary class whose sibling 3576 solves.
add_test(NAME dsolve_corpus_2_2_36_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2236.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 5)

# M64 (Problems 3601-3700, our section 2.2.37 = upstream 2.1.37).  Heavily
# first-order (20 linear / 10 separable / 8 Bernoulli / the homogeneous-classA/
# dAlembert/Abel-2nd-type/Riccati families) with a tail of missing-x constant-
# coefficient 2nd/3rd order and a few exact/quadrature -- Mathilda's strong suit.
# Landed 96 -> 98/100 on one general fix: DSolve`Bernoulli now recognises an
# IRRATIONAL/transcendental constant exponent (n = Pi for 3666, Sqrt[3] for 3668)
# -- its exponent detector read n off the whole-Q ratio Y Q_Y/Q, which Cancel
# cannot reduce for Y^Pi, so it declined and a later cascade method burned the
# budget.  Now n is read off one term of Expand[Q] (per-monomial log-derivative)
# and A,B via Y^n->W abstraction + Coefficient.  Baseline argv3 = non-PASS count.
# Residue 2 honest: 3650 is a Root-object homogeneous IVP whose C[k] does not fit
# (y=x*Root[..] forces y(0)=0 against y(0)=2); 3662 solves but its Sqrt-branch
# general solution is not confirmable by the prelude's numeric sampler.
# Baseline 2 -> 3 (2026-10-26): 2.2.37-3683's old answer was WRONG (implicit-function residual 1.14) yet passed the prelude's
#   implicit check; it now declines.
add_test(NAME dsolve_corpus_2_2_37_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2237.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 3)

# M65 (Problems 3701-3800, our section 2.2.38 = upstream 2.1.38).  Goode & Annin
# 4th ed., second-order-LINEAR dominated: 67 _linear, 18 _with_linear_symmetries,
# 7 _missing_x, 6 _missing_y, 5 _Emden, 4 _exact, 2 _homogeneous, 1 _Gegenbauer --
# higher-order constant-coefficient (UndeterminedCoefficients / VariationOfParameters),
# Euler-Cauchy, abstract F(x) forcing, and a few Bessel/Legendre/Gegenbauer specials.
# Landed 98 -> 99/100 on one general Integrate fix: a linear-argument substitution
# stage (src/calculus/integrate_linarg.c) run just before Weierstrass -- a rational
# trig integrand whose kernels share one non-trivial linear argument a*x+b is reduced
# via u=a*x+b to the bare-argument integral the cascade closes cleanly, instead of
# Weierstrass exploding Sec[3x]^2 into a degree-12 Tan[x/2] rational.  This made 3746
# (y''+9y==18 Sec[3x]^3) solve in 0.4 s (was a >25 s timeout -> UNEVAL).  Baseline
# argv3 = non-PASS count.  Residue 1 honest: 3764 (y'''+3y''+3y'+y==2 E^-x/(x^2+1),
# sympy=False) solves correctly but cold DSolve is ~12.6 s, over the prelude's 8 s
# wall -- a latency residue, same class as 2.2.32's 3161/3164/3165.
add_test(NAME dsolve_corpus_2_2_38_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2238.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 1)

# M66 (Problems 3801-3900, our section 2.2.39 = upstream 2.1.39).  Systems-heavy:
# 92 constant-coefficient linear systems (53 2x2, 32 3x3, 7 4x4; a forced block
# 3822/3870-3876, a few variable-coefficient) + 8 scalar 2nd-order linear
# nonhomogeneous (VoP forcings Tan/Log, one variable-coefficient y''+x y).  Landed
# 95 -> 96/100 on one general Integrate fix: a new LogByParts stage
# (src/calculus/integrate_logbyparts.c) that recognises c Log[g] K with a
# trig/hyperbolic cofactor and does one integration by parts, so the Log*trig
# family closes to a Log*trig + SinIntegral/CosIntegral form instead of the
# ~4.7-12 s ParallelMixedSpecial search.  This made 3805 (y''+4y==Log[x]) solve in
# 0.35 s (was 9.4 s -> UNEVAL over the 8 s wall).  Baseline argv3 = non-PASS count.
# Residue 4, all honest: 3804 (variable-coeff Airy-inhomogeneous), 3832/3891
# (variable-coeff 2x2/3x3 systems), 3886 (cubic-Root 3x3 spectrum churn).
add_test(NAME dsolve_corpus_2_2_39_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2239.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 4)

# M67 (Problems 3901-4000, our section 2.2.40 = upstream 2.1.40).  A Laplace-
# transform-style chapter: 26 constant-coefficient linear systems + first/second-
# order linear IVPs with E/trig forcing, step/Piecewise/DiracDelta-forced IVPs
# (3955-3984), and a variable-coefficient series/special-function tail (3985-4000).
# Solves 100/100 out of the box, but the forced FIRST-ORDER family (3955-3961,
# 3970-3975) passed on a malformed inert integrating-factor form that is WRONG past
# the step/impulse (the IC-fit substitutes x->0 into an inert Integrate).  M67
# routes them to the correct method: numeric-breakpoint step -> PiecewiseForcing,
# impulse/symbolic-breakpoint -> causal definite convolution (dsolve_linear1.c +
# dsolve_common.c).  Now genuinely correct; 0 non-PASS.  Baseline argv3 = 0.
add_test(NAME dsolve_corpus_2_2_40_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2240.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 0)

# Section 2.2.41 "Problems 4001 to 4100" (Nasser Abbasi; upstream Ch2.S1.SS41.htm).
# 100 scalar (6 IVP), 0 systems; 2nd-order-linear dominated (59 _2nd_linear, incl.
# 56 regular-singular _with_linear_symmetries), + Emden-Fowler / Abel / Lienard /
# first-order tail.  Baseline 71/100 -> 75/100 (M69): the confluent (Whittaker /
# Kummer 1F1) finite-pole normal form is now recognised on a y'-carrying (P != 0)
# equation too -- the recovery-factor radical stacking that disabled it in the
# normal-form pre-pass is merged by PowerExpand, and the Frobenius-series fallback
# it used to starve is no longer an accepted automatic answer (M68).  Closes 4009 /
# 4018 / 4019 / 4067 (2 mu not an integer -> two independent 1F1 solutions, back-
# substitution verified).  Residue 25: 22 _2nd_linear (degenerate-2mu confluent,
# multi-pole Heun, growth-at-infinity), + Emden-Fowler 4010, Abel 4078, 4077.
# Baseline argv3 = 25.
add_test(NAME dsolve_corpus_2_2_41_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2241.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 25)

# Section 2.2.42 "Problems 4101 to 4200" (Nasser Abbasi; upstream Ch2.S1.SS42.htm).
# 88 scalar (20 IVP) + 12 systems; mixed higher-order constant-coefficient linear,
# first-order linear, regular-singular 2nd-order, and small linear systems.
# Baseline 98/100 -> 99/100 (M70): a first-order linear system in COUPLED leading
# form (two y' in one equation, 4175) now solves -- dsolve_linsys_extract_Ab gained
# a leading-matrix LinearSolve fallback (dsolve_linsys.c) reached only when the
# per-equation solve declines, so passing systems are untouched.  Residue 1: 4183
# (Jacobi / Gauss 2F1 with integer c = -3, a degenerate dependent second solution).
# Baseline argv3 = 1.
add_test(NAME dsolve_corpus_2_2_42_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2242.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 1)

# Section 2.2.43 "Problems 4201 to 4300" (Nasser Abbasi; upstream Ch2.S1.SS43.htm).
# 100 scalar (15 IVP), 0 systems; first-order dominated (30 separable, 18 linear,
# 6 exact, Abel/Bernoulli/Riccati/homogeneous).  Baseline 92/100 -> 93/100 (M71):
# a trig-rational integrating-factor integral (4201, mu q = Sec[x] Tan[x]^2 ==
# Sin^2/Cos^3) timed out ~12 s COLD in the Integrate Linearity stage, which
# Expand[TrigReduce]-expands and recurses on a form TrigReduce cannot clear; the
# Linearity trig branch now declines a pure Sin^a Cos^b monomial carrying a trig
# denominator (Sec/Csc/Cot/Tan or negative Sin/Cos power), so the Weierstrass stage
# closes it directly in ~0.03 s (integrate.c:try_linearity + is_trig_power_monomial
# + trig_in_denominator; the monomial gate keeps an Exp/Log integrating-factor body
# that only Linearity closes untouched).  Residue
# 7: 4205/4207 (Cos/Sin-leading linear -> mixed-argument Tan[x/2] Cos[x] integral
# that reaches ParallelMixedTower, >8 s), 4210 (radical integrating factor), 4211,
# 4244 (homogeneous class D), 4252 (Abel 2nd type class B), 4298 (exact, cold
# latency).  Baseline argv3 = 7.
add_test(NAME dsolve_corpus_2_2_43_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2243.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# Section 2.2.44 "Problems 4301 to 4400" (Nasser Abbasi; upstream Ch2.S1.SS44.htm).
# 100 scalar (2 IVP), 0 systems; first-order NONLINEAR dominated (separable,
# homogeneous class A/C/G, Abel 2nd-type, dAlembert, 1st-order linear symmetries;
# 29 sympy=False -- the hardest section).  Baseline 91/100 -> 92/100 (M72):
# a first-order LINEAR ODE (4369, (1+Cos[x]) y' == Sin[x](...)) HUNG past the 8 s
# wall (non-interruptibly) -- its integrating-factor particular needs
# Integrate[Sin^2/(1+Cos), x], a rational-trig integrand that thrashed in the
# Integrate Linearity stage (TrigReduce can't clear the 1+Cos denominator) while
# Weierstrass closes it in ~0.001 s.  M71's monomial-only guard did not catch this
# NON-monomial rational trig; M72 generalises it (is_rational_trig_in_x: any
# rational function of trig kernels of x -- Weierstrass's exact domain -- while an
# Exp/Log/parameter body is still left to Linearity, so §2.2.35-3461 stays PASS).
# Residue 8: 4388-4391 (nonlinear parametric 1st-order, sympy=False, no method),
# 4333 (solvable-for-x), 4353 (rational), 4386 (quadrature), 4392 (homog class G).
# Baseline argv3 = 8.
add_test(NAME dsolve_corpus_2_2_44_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2244.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 8)

# Section 2.2.45 "Problems 4401 to 4500" (Nasser Abbasi; upstream Ch2.S1.SS45.htm).
# 100 scalar (0 IVP), 0 systems; first-order nonlinear + a few 2nd-order, 17
# sympy=False.  Baseline 93/100 -> 94/100 (M73): a new INVERSE-ORIENTATION method
# (DSolve`InverseOrientation, dsolve_inverse.c) solves the reciprocal ODE
# dx/dy == 1/F for x(y) and maps the implicit first integral back -- 4408
# (y'==1/(x y + x^3 y^3)) inverts to a Bernoulli in x(y).  Top-level-only +
# verify-gated + re-entry guarded; MATHILDA_NO_INVERSE disables it for A/B.
# Residue 6: 4401/4405/4417 (nonlinear 1st-order with symmetries), 4432 (Chini),
# 4435 (2nd-order missing-x, non-elementary quadrature -- protected spin guard),
# 4438 (SolvableForX, pinned-only by the slow-verify policy).  Baseline argv3 = 6.
add_test(NAME dsolve_corpus_2_2_45_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2245.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 6)

# Section 2.2.46 "Problems 4501 to 4600" (Nasser Abbasi; upstream Ch2.S1.SS46.htm).
# 45 scalar (19 IVP) + 55 linear systems.  Baseline 89/100 -> 94/100 (M74-M78 batch): shared fixes -- Riccati
# particular-solution route, inert non-elementary integrating factor (linear /
# Bernoulli), ExactODE inert first integrals, scaled/degenerate Kummer with
# HypergeometricU, structural separable split + branch-validity check, UC screen,
# Sec/Csc reduction in Integrate, system VoP trig second pass, and the Together /
# Cancel kernel-substitution + Log-expansion wrong-answer fixes.
# Residue 6: 4590 (Gegenbauer, degenerate 2F1), 4594 (Mathieu --
# no MathieuC head), 4558/4559/4560 (UnitStep-forced systems), 4581 (3x3 forced system,
# >8 s).  Baseline argv3 = 6.
add_test(NAME dsolve_corpus_2_2_46_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2246.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 6)

# Section 2.2.47 "Problems 4601 to 4700" (Nasser Abbasi; upstream Ch2.S1.SS47.htm).
# 100 scalar, first-order linear/Riccati/Abel dominated.  Baseline 83/100 -> 89/100: shared fixes -- Riccati
# particular-solution route, inert non-elementary integrating factor (linear /
# Bernoulli), ExactODE inert first integrals, scaled/degenerate Kummer with
# HypergeometricU, structural separable split + branch-validity check, UC screen,
# Sec/Csc reduction in Integrate, system VoP trig second pass, and the Together /
# Cancel kernel-substitution + Log-expansion wrong-answer fixes.
# Residue 11: 4662/4673/4675/4682/4688 (Riccati, no particular in the candidate
# family / arbitrary coefficients), 4686 (Integrate[Sec] radical integrating factor),
# 4690-4692 (Abel), 4622/4623 (non-elementary quadrature, latency).  Baseline argv3 = 11.
add_test(NAME dsolve_corpus_2_2_47_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2247.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 11)

# Section 2.2.48 "Problems 4701 to 4800" (Nasser Abbasi; upstream Ch2.S1.SS48.htm).
# 100 scalar, first-order nonlinear.  Baseline 76/100 -> 85/100: shared fixes -- Riccati
# particular-solution route, inert non-elementary integrating factor (linear /
# Bernoulli), ExactODE inert first integrals, scaled/degenerate Kummer with
# HypergeometricU, structural separable split + branch-validity check, UC screen,
# Sec/Csc reduction in Integrate, system VoP trig second pass, and the Together /
# Cancel kernel-substitution + Log-expansion wrong-answer fixes.
# Residue 15: Riccati with symbolic exponents (4778/4788/4789/4790), Chini
# (4703/4705/4709), dAlembert/class-C/G radical (4730/4745-4748), 4733, 4738, 4784.
# +1 headroom for 4744 (PASS alone, ~11.5 s end-to-end -- faster than HEAD's 14.3 s --
# but load-sensitive under ctest -j).  Baseline argv3 = 16.
# v0.451 (M79-M83 batch): 18.  4777/4779/4792 were WRONG answers scored PASS
# (residuals 36 / 12 / 0.9 at a sample point; a sampled constant leaked into the
# family) that the batch now declines; 4709/4716/4727/4774 newly solve.  Gate 18 + 2 for
# 4774 / 4727 (8 s / 5 s solves, load-sensitive; 4727 is the separable
# y' == Cos[x] Sec[y]^2, slow for its class -- open).
add_test(NAME dsolve_corpus_2_2_48_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2248.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 20)

# Section 2.2.49 "Problems 4801 to 4900" (Nasser Abbasi; upstream Ch2.S1.SS49.htm).
# 100 scalar, first-order nonlinear.  Baseline 85/100 -> 88/100: shared fixes -- Riccati
# particular-solution route, inert non-elementary integrating factor (linear /
# Bernoulli), ExactODE inert first integrals, scaled/degenerate Kummer with
# HypergeometricU, structural separable split + branch-validity check, UC screen,
# Sec/Csc reduction in Integrate, system VoP trig second pass, and the Together /
# Cancel kernel-substitution + Log-expansion wrong-answer fixes.
# Residue 12: first-order with symmetries (4808/4809/4817/4832), 4820 (y=G(x,y')),
# Riccati (4851/4861/4884), Abel (4887/4888), 4802 (Bernoulli, symbolic exponent k),
# 4892 (linear, ArcTanh integrating factor).  Baseline argv3 = 12.
add_test(NAME dsolve_corpus_2_2_49_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2249.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 12)

# Section 2.2.50 "Problems 4901 to 5000" (Nasser Abbasi; upstream Ch2.S1.SS50.htm).
# 100 scalar, rational first-order.  Baseline 90/100 -> 92/100 (4929 a 5 s latency flutterer): shared fixes -- Riccati
# particular-solution route, inert non-elementary integrating factor (linear /
# Bernoulli), ExactODE inert first integrals, scaled/degenerate Kummer with
# HypergeometricU, structural separable split + branch-validity check, UC screen,
# Sec/Csc reduction in Integrate, system VoP trig second pass, and the Together /
# Cancel kernel-substitution + Log-expansion wrong-answer fixes.
# Residue 8: Riccati (4919/4958/4986/5000), Abel (4922/4966), 4994 (symmetry),
# 4929.  Baseline argv3 = 8.
add_test(NAME dsolve_corpus_2_2_50_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2250.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 8)

# --- M79-M83 batch (v0.451): sections 2.2.51-2.2.55, Problems 5001-5500 ---------
# Shared fixes: NthAlgebraic / SolvableForY implicit second passes, HomogeneousG
# (class G, y = x^k u, t = Log x), late BernoulliExpanded / ExactMuU passes, the
# Separable parameter pre-screen and log-radical guard, quadratic-root radical
# normalisation, the TimeConstrained unwind-counter registry and the matcher's
# nested-pattern backtracking.  Baselines 431/500 -> 462/500, 0 FAIL.

# Section 2.2.51 "Problems 5001 to 5100" (Nasser Abbasi; upstream Ch2.S1.SS51.htm).
# 100 scalar, 0 IVP.  Riccati / Abel / Chini with symbolic exponents and elliptic separables.  Baseline 86/100 -> 83/100:
# HEAD's 5005/5007/5008 were WRONG answers scored PASS, now declined.
# Residue 17: Abel 5003/5037/5040/5077/5092, Riccati 5005/5007/5008, Chini 5009,
# elliptic separable 5020/5024/5025/5027, 5028, 5032 (linear, Weierstrass choice),
# 5049, 5058.  Gate 17 + 1 for the load-sensitive 5026/5029.  Baseline argv3 = 18.
add_test(NAME dsolve_corpus_2_2_51_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2251.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 18)

# Section 2.2.52 "Problems 5101 to 5200" (Nasser Abbasi; upstream Ch2.S1.SS52.htm).
# 100 scalar, 0 IVP.  Rational first-order: Abel 2nd type, homogeneous classes.  Baseline 93/100 -> 96/100.
# Residue 4: 5122 (lincoeff F(L1/L2)), 5133 (dAlembert, homogeneous implicit), Abel
# 5142/5149.  Baseline argv3 = 4.
add_test(NAME dsolve_corpus_2_2_52_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2252.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 4)

# Section 2.2.53 "Problems 5201 to 5300" (Nasser Abbasi; upstream Ch2.S1.SS53.htm).
# 100 scalar, 0 IVP.  Rational first-order.  Baseline 91/100 -> 96/100.
# Residue 4: Abel 5205, 5224, 5231 (lincoeff F(L1/L2)), 5264 (dAlembert).  Gate 4 + 1
# for the load-sensitive 5227/5234/5238.  Baseline argv3 = 5.
add_test(NAME dsolve_corpus_2_2_53_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2253.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 5)

# Section 2.2.54 "Problems 5301 to 5400" (Nasser Abbasi; upstream Ch2.S1.SS54.htm).
# 100 scalar, 0 IVP.  Bernoulli / class-G / exact and implicit first-order.  Baseline 80/100 -> 92/100.
# Residue 8: 5341/5376 (y = G(x, y')), 5347, symmetry [F(x), G(x) y + H(x)]
# 5371-5374, 5375 (separable).  Gate 8 + 1 for 5345 (a 4-5 s solve, load-sensitive).  Baseline argv3 = 9.
add_test(NAME dsolve_corpus_2_2_54_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2254.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 10)

# Section 2.2.55 "Problems 5401 to 5500" (Nasser Abbasi; upstream Ch2.S1.SS55.htm).
# 100 scalar, 0 IVP.  Class G / dAlembert / linear-symmetry first-order.  Baseline 81/100 -> 95/100.
# Residue 5: 5405 (class G sub-solve), 5433/5442 (linear symmetries), 5434/5443
# (u = E^(2y), t = E^(2x) substitution).  Gate 5 + 2 for 5413/5486 (5-7 s solves,
# load-sensitive).  Baseline argv3 = 7.
add_test(NAME dsolve_corpus_2_2_55_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2255.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# Section 2.2.56 "Problems 5501 to 5600" (Nasser Abbasi; upstream Ch2.S1.SS56.htm).
# 100 scalar, 0 IVP.  1st-order rational / homogeneous class A,G / dAlembert.  v0.6147 86/100 -> v0.6158 89/100 (M84-M93).
# Residue 11: rational and class-G first order needing Lie symmetries (5507 5509 5513 5565 5566 5580 5596-5598 5600), 5533 (elliptic quadrature).
# Gate 11 + 1 load margin (two final runs identical).  Baseline argv3 = 12.
add_test(NAME dsolve_corpus_2_2_56_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2256.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 12)

# Section 2.2.57 "Problems 5601 to 5700" (Nasser Abbasi; upstream Ch2.S1.SS57.htm).
# 100 scalar, 0 IVP.  1st-order F(x,y')/F(y,y') quadrature, Clairaut, dAlembert.  v0.6147 56/100 -> v0.6158 91/100 (M84-M93).
# Residue 9: 5606, 5627/5628/5664/5665 (class C / y = G(x,y')), 5654/5672 (class G), 5655 (u = x y), 5681.
# Gate 9 + 1 load margin (two final runs identical).  Baseline argv3 = 10.
add_test(NAME dsolve_corpus_2_2_57_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2257.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 10)

# Section 2.2.58 "Problems 5701 to 5800" (Nasser Abbasi; upstream Ch2.S1.SS58.htm).
# 100 scalar, 0 IVP.  2nd-order linear with exponential / trig coefficients.  v0.6147 86/100 -> v0.6158 91/100 (M84-M93).
# Residue 9: Mathieu / modified Mathieu (5751 5752 5757 5763-5765), 5755 (confluent Heun), 5749 (triconfluent Heun), 5706.
# Gate 9 + 1 load margin (two final runs identical).  Baseline argv3 = 10.
add_test(NAME dsolve_corpus_2_2_58_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2258.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 10)

# Section 2.2.59 "Problems 5801 to 5900" (Nasser Abbasi; upstream Ch2.S1.SS59.htm).
# 100 scalar, 0 IVP.  2nd-order linear, trig/hyperbolic coefficients.  v0.6147 69/100 -> v0.6158 89/100 (M84-M93).
# Residue 11: Riemann-P over trig not reached (5853 5856 5858 5863), confluent Heun / spheroidal (5847 5850 5876 5877), 5833, 5869 (forced, Log-form basis), 5894.
# Gate 11 + 1 load margin (two final runs identical).  Baseline argv3 = 12.
add_test(NAME dsolve_corpus_2_2_59_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2259.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 15)

# Section 2.2.60 "Problems 5901 to 6000" (Nasser Abbasi; upstream Ch2.S1.SS60.htm).
# 100 scalar, 0 IVP.  2nd-order linear, Kummer/Whittaker/Emden.  v0.6147 91/100 -> v0.6158 98/100 (M84-M93).
# Residue 2: 5908 (reference returns DifferentialRoot), 5948.
# Gate 2 + 1 load margin (two final runs identical).  Baseline argv3 = 3.
add_test(NAME dsolve_corpus_2_2_60_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2260.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 4)

# Section 2.2.61 "Problems 6001 to 6100" (Nasser Abbasi; upstream Ch2.S1.SS61.htm).
# 100 scalar, 0 IVP.  2nd-order linear Euler / Gegenbauer / exact.  v0.6149 84/100 -> v0.6158 94/100 (M84-M93).
# Residue 6: spheroidal (6065 6088 6090), forced over a hypergeometric basis (6058 6072), 6050 (arbitrary f).
# Gate 6 + 1 load margin (two final runs identical).  Baseline argv3 = 7.
add_test(NAME dsolve_corpus_2_2_61_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2261.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# Section 2.2.62 "Problems 6101 to 6200" (Nasser Abbasi; upstream Ch2.S1.SS62.htm).
# 100 scalar, 0 IVP.  2nd-order linear Gauss / Jacobi.  v0.6149 80/100 -> v0.6158 94/100 (M84-M93).
# Residue 6: spheroidal (6146 6171 6172 6174), 6192 (doubly confluent), 6186 (a1[b x + a] corpus head).
# Gate 6 + 1 load margin (two final runs identical).  Baseline argv3 = 7.
add_test(NAME dsolve_corpus_2_2_62_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2262.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 7)

# Section 2.2.63 "Problems 6201 to 6300" (Nasser Abbasi; upstream Ch2.S1.SS63.htm).
# 100 scalar, 0 IVP.  2nd-order linear Riemann / Heun.  v0.6149 55/100 -> v0.6158 81/100 (M84-M93).
# Residue 19: HeunG (6224 6226 6227 6280 6288), spheroidal (6234 6235 6244 6260 6264-6267), irregular +-I (6256 6261 6263), 6239, 6295 (trig), 6300 (Painleve I).
# Gate 19 + 1 load margin (two final runs identical).  Baseline argv3 = 20.
add_test(NAME dsolve_corpus_2_2_63_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2263.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 21)

# Section 2.2.64 "Problems 6301 to 6400" (Nasser Abbasi; upstream Ch2.S1.SS64.htm).
# 100 scalar, 0 IVP.  nonlinear 2nd order (Kamke 6.x).  v0.6149 34/100 -> v0.6158 49/100 (M84-M93).
# Residue 51: Abel 2nd kind after reduction, general Emden-Fowler, Painleve, arbitrary functions in the reduced equation, missing-y Riccati/Bernoulli forms.
# Gate 51 + 1 load margin (two final runs identical).  Baseline argv3 = 52.
add_test(NAME dsolve_corpus_2_2_64_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2264.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 52)

# Section 2.2.65 "Problems 6401 to 6500" (Nasser Abbasi; upstream Ch2.S1.SS65.htm).
# 100 scalar, 0 IVP.  nonlinear 2nd order, reducible mu.  v0.6149 58/100 -> v0.6158 67/100 (M84-M93).
# Residue 33: as 2.2.64 (Abel after reduction, Emden-Fowler, arbitrary-function reductions).
# Gate 33 + 1 load margin (two final runs identical).  Baseline argv3 = 34.
add_test(NAME dsolve_corpus_2_2_65_tests
         COMMAND dsolve_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/DE_examples_2265.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/dsolve_corpus_prelude.m 34)
# PDE corpus gates (DSolve_test_status/pde/, N. Abbasi "PDE in CAS"; see README.md and
# DSOLVE_PDE_PLAN.md).  argv = <corpus> <prelude> <nonpass-baseline> <FAIL-baseline>.  Baselines
# measured 2026-11-11 on v0.6499 (after the day-one wrong-answer fixes): non-PASS = measured
# + max(2, timeouts) load margin; FAIL = 0 everywhere, asserted empty -- a wrong answer fails the
# gate on its own, it cannot hide behind a new solve.  Each method wave LOWERS the first number.
# chapter 2: 69/149 PASS, 80 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_2_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_2.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 82 0)
# chapter 3: 7/130 PASS, 123 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_3_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_3.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 125 0)
# chapter 4: 0/53 PASS, 53 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_4_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_4.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 55 0)
# chapter 5: 11/82 PASS, 71 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_5_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_5.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 73 0)
# chapter 6.1: 6/6 PASS, 0 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_1_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_1.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 2 0)
# chapter 6.2: 173/420 PASS, 247 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_2_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_2.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 249 0)
# chapter 6.3: 140/178 PASS, 38 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_3_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_3.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 40 0)
# chapter 6.4: 136/176 PASS, 40 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_4_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_4.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 42 0)
# chapter 6.5: 119/171 PASS, 52 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_5_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_5.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 54 0)
# chapter 6.6: 149/212 PASS, 63 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_6_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_6.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 65 0)
# chapter 6.7: 122/171 PASS, 49 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_7_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_7.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 51 0)
# chapter 6.8: 114/169 PASS, 55 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_8_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_8.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 57 0)
# chapter 6.9: 66/82 PASS, 16 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_6_9_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_6_9.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 18 0)
# chapter 7: 0/12 PASS, 12 non-PASS (0 timed out under load).
add_test(NAME dsolve_pde_corpus_7_tests
         COMMAND dsolve_pde_corpus_tests
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/DE_PDE_7.m
                 ${CMAKE_CURRENT_SOURCE_DIR}/../DSolve_test_status/pde/dsolve_pde_corpus_prelude.m 14 0)

# Semantic stress corpus for Reduce[].  Loads reduce_corpus.m (a List of
# {label, expr, vars, dom, expected} records) held, forks per case, and verifies
# each output by SAMPLING (grid equivalence + witness) via the
# reduce_check_prelude.m oracle.  The corpus ships fully green (baseline 0) so
# any non-PASS is a real regression; a genuine equivalence failure is a Reduce
# soundness bug.
add_executable(reduce_corpus_tests test_reduce_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(reduce_corpus_tests PRIVATE ../src ../src/solve)
if(USE_ECM)
    target_link_libraries(reduce_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(reduce_corpus_tests build_ecm)
else()
    target_link_libraries(reduce_corpus_tests gmp m)
endif()
add_test(NAME reduce_corpus_tests
         COMMAND reduce_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/reduce_corpus.m ${CMAKE_CURRENT_SOURCE_DIR}/reduce_check_prelude.m)

# Comprehensive corpus runner for the CRC integral table.  Loads
# CRCIntegralsCorpus.m (a flat List of {integrand, var} pairs, ~3 per
# rule in src/internal/CRCMathTablesIntegrals.m) and validates each via
# Integrate[..., Method -> "CRCTable"] + differential check.
add_executable(crc_corpus_tests test_crc_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(crc_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(crc_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(crc_corpus_tests build_ecm)
else()
    target_link_libraries(crc_corpus_tests gmp m)
endif()
add_test(NAME crc_corpus_tests
         COMMAND crc_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/CRCIntegralsCorpus.m)

# Singular / FTC-boundary definite-integral stress corpus.  Loads
# SingularDefiniteIntegralsCorpus.m (50 {Hold[integral], Hold[expected],
# {param->val}} records) held, forks per case, and verifies each by
# N[(result - expected) /. instantiation] ~ 0.  Fails only above
# SINGULAR_DEFINITE WRONG baseline (see the runner), so it doubles as the
# progress dashboard for the singular definite-integral campaign.
add_executable(singular_definite_corpus_tests test_singular_definite_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(singular_definite_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(singular_definite_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(singular_definite_corpus_tests build_ecm)
else()
    target_link_libraries(singular_definite_corpus_tests gmp m)
endif()
add_test(NAME singular_definite_corpus_tests
         COMMAND singular_definite_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/SingularDefiniteIntegralsCorpus.m)

# Second, harder definite-integral stress battery (Frullani, Mellin, hyperbolic,
# Cauchy PV, polylog / Gamma-Zeta).  Same fork + per-case-timeout harness.
add_executable(extreme_definite_corpus_tests test_extreme_definite_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(extreme_definite_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(extreme_definite_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(extreme_definite_corpus_tests build_ecm)
else()
    target_link_libraries(extreme_definite_corpus_tests gmp m)
endif()
add_test(NAME extreme_definite_corpus_tests
         COMMAND extreme_definite_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/ExtremeDefiniteIntegralsCorpus.m)

# MSE "simple techniques" definite-integral campaign (General King reflection;
# series term-by-term on [0,1]; Feynman on a present parameter).  Same fork +
# per-case-timeout harness; gates WRONG == 0 and a ratcheting CORRECT floor.
add_executable(mse_trick_corpus_tests test_mse_trick_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mse_trick_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mse_trick_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(mse_trick_corpus_tests build_ecm)
else()
    target_link_libraries(mse_trick_corpus_tests gmp m)
endif()
add_test(NAME mse_trick_corpus_tests
         COMMAND mse_trick_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/MseTrickIntegralsCorpus.m)

# Integrals mined from R. J. Mathar, "Yet Another Table of Integrals"
# (arXiv:1207.5845) by tools/mathar/ -- every reference value checked by a
# Mathematica NIntegrate oracle.  One runner, two corpora; each record runs as a
# symbolic integral and as a numeric instance (parallel fork pool, MATHAR_JOBS).
# The trailing arguments are the ratcheting CORRECT floors (symbolic, instance),
# set 1-3 below the measured counts (v0.459: 93/191 definite, 66/82 indefinite)
# to absorb timeout jitter at the 30 s per-case limit;
# WRONG and CRASH must be 0.  See docs/design/mathar_integrate_triage.md.
add_executable(mathar_corpus_tests test_mathar_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mathar_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mathar_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(mathar_corpus_tests build_ecm)
else()
    target_link_libraries(mathar_corpus_tests gmp m)
endif()
add_test(NAME mathar_definite_corpus_tests
         COMMAND mathar_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/MatharDefiniteIntegralsCorpus.m 100 194)
add_test(NAME mathar_indefinite_corpus_tests
         COMMAND mathar_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/MatharIndefiniteIntegralsCorpus.m 80 97)

# Root-cause regression tests for the bugs the Mathar corpus exposed (series
# ArcTan sign, bigint FactorSquareFree, unverified squarefree factorization,
# symbolic-residue region classification).
add_executable(mathar_regression_tests test_mathar_regressions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(mathar_regression_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(mathar_regression_tests gmp m ${ECM_LIB})
    add_dependencies(mathar_regression_tests build_ecm)
else()
    target_link_libraries(mathar_regression_tests gmp m)
endif()
add_test(NAME mathar_regression_tests COMMAND mathar_regression_tests)

# PolyLogLadder Integrate stage (src/internal/PolyLogLadder.m).
add_executable(integrate_polylog_tests test_integrate_polylog.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_polylog_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_polylog_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_polylog_tests build_ecm)
else()
    target_link_libraries(integrate_polylog_tests gmp m)
endif()
add_test(NAME integrate_polylog_tests COMMAND integrate_polylog_tests)

# MeijerConvolution definite-integration stage (src/internal/MeijerConvolution.m).
add_executable(integrate_meijerconv_tests test_integrate_meijerconv.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_meijerconv_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_meijerconv_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_meijerconv_tests build_ecm)
else()
    target_link_libraries(integrate_meijerconv_tests gmp m)
endif()
add_test(NAME integrate_meijerconv_tests COMMAND integrate_meijerconv_tests)

# KummerLogGamma definite-integration stage (src/internal/KummerLogGamma.m):
# LogGamma times a period-1 trigonometric polynomial over [0, 1].
add_executable(integrate_kummer_tests test_integrate_kummer.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_kummer_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_kummer_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_kummer_tests build_ecm)
else()
    target_link_libraries(integrate_kummer_tests gmp m)
endif()
add_test(NAME integrate_kummer_tests COMMAND integrate_kummer_tests)

# WallisSeries definite-integration stage (src/internal/WallisSeries.m,
# issue #283): trigonometric polynomial times E^/Cos/Sin/Cosh/Sinh of
# a Sin[x] + b Cos[x] over k Pi/2 bounds -> BesselI/J, StruveL/H.
add_executable(integrate_wallis_tests test_integrate_wallis.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_wallis_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_wallis_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_wallis_tests build_ecm)
else()
    target_link_libraries(integrate_wallis_tests gmp m)
endif()
add_test(NAME integrate_wallis_tests COMMAND integrate_wallis_tests)

# Elliptic definite-integration stage (src/calculus/integrate_elliptic.c):
# R(x, Sqrt[P]) with P cubic/quartic via Carlson -> Legendre.
add_executable(integrate_elliptic_tests test_integrate_elliptic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_elliptic_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_elliptic_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_elliptic_tests build_ecm)
else()
    target_link_libraries(integrate_elliptic_tests gmp m)
endif()
add_test(NAME integrate_elliptic_tests COMMAND integrate_elliptic_tests)

# Holonomic indefinite-integration stage (src/internal/Holonomic.m).
add_executable(integrate_holonomic_tests test_integrate_holonomic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_holonomic_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_holonomic_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_holonomic_tests build_ecm)
else()
    target_link_libraries(integrate_holonomic_tests gmp m)
endif()
add_test(NAME integrate_holonomic_tests COMMAND integrate_holonomic_tests)

# BesselHypergeometric indefinite-integration stage (src/internal/BesselHyper.m).
add_executable(integrate_bessel_hyper_tests test_integrate_bessel_hyper.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_bessel_hyper_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(integrate_bessel_hyper_tests gmp m ${ECM_LIB})
    add_dependencies(integrate_bessel_hyper_tests build_ecm)
else()
    target_link_libraries(integrate_bessel_hyper_tests gmp m)
endif()
add_test(NAME integrate_bessel_hyper_tests COMMAND integrate_bessel_hyper_tests)

# Cauchy principal-value definite-integral stress battery (fractional branch cuts
# over real poles, log branch cuts, trig/oscillatory poles, higher-order poles).
# Same fork + per-case-timeout harness; WRONG baseline ratchets 4 -> 0.
add_executable(principal_value_corpus_tests test_principal_value_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(principal_value_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(principal_value_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(principal_value_corpus_tests build_ecm)
else()
    target_link_libraries(principal_value_corpus_tests gmp m)
endif()
add_test(NAME principal_value_corpus_tests
         COMMAND principal_value_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/PrincipalValueIntegralsCorpus.m)

add_executable(readwrite_tests test_readwrite.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(readwrite_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(readwrite_tests gmp m ${ECM_LIB})
    add_dependencies(readwrite_tests build_ecm)
else()
    target_link_libraries(readwrite_tests gmp m)
endif()
add_test(NAME readwrite_tests COMMAND readwrite_tests)

add_executable(files_tests test_files.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(files_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(files_tests gmp m ${ECM_LIB})
    add_dependencies(files_tests build_ecm)
else()
    target_link_libraries(files_tests gmp m)
endif()
add_test(NAME files_tests COMMAND files_tests)

add_executable(process_tests test_process.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(process_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(process_tests gmp m ${ECM_LIB})
    add_dependencies(process_tests build_ecm)
else()
    target_link_libraries(process_tests gmp m)
endif()
add_test(NAME process_tests COMMAND process_tests)

add_executable(settings_tests test_settings.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(settings_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(settings_tests gmp m ${ECM_LIB})
    add_dependencies(settings_tests build_ecm)
else()
    target_link_libraries(settings_tests gmp m)
endif()
add_test(NAME settings_tests COMMAND settings_tests)

add_executable(import_url_tests test_import_url.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(import_url_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(import_url_tests gmp m ${ECM_LIB})
    add_dependencies(import_url_tests build_ecm)
else()
    target_link_libraries(import_url_tests gmp m)
endif()
add_test(NAME import_url_tests COMMAND import_url_tests)

add_executable(setpredicates_tests test_setpredicates.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(setpredicates_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(setpredicates_tests gmp m ${ECM_LIB})
    add_dependencies(setpredicates_tests build_ecm)
else()
    target_link_libraries(setpredicates_tests gmp m)
endif()
add_test(NAME setpredicates_tests COMMAND setpredicates_tests)

add_executable(message_tests test_message.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(message_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(message_tests gmp m ${ECM_LIB})
    add_dependencies(message_tests build_ecm)
else()
    target_link_libraries(message_tests gmp m)
endif()
add_test(NAME message_tests COMMAND message_tests)

add_executable(parallel_tests test_parallel.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallel_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(parallel_tests gmp m ${ECM_LIB})
    add_dependencies(parallel_tests build_ecm)
else()
    target_link_libraries(parallel_tests gmp m)
endif()
add_test(NAME parallel_tests COMMAND parallel_tests)

add_executable(abort_tests test_abort.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(abort_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(abort_tests gmp m ${ECM_LIB})
    add_dependencies(abort_tests build_ecm)
else()
    target_link_libraries(abort_tests gmp m)
endif()
add_test(NAME abort_tests COMMAND abort_tests)

# An aborted computation must not leave Abort[] behind as data: the memo a
# timeout jumped out of, memo stores while an abort is due, a sentinel head,
# an aborting Module/With/Block initializer (EVAL-abort-1).
add_executable(abort_poison_tests test_abort_poison.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(abort_poison_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(abort_poison_tests gmp m ${ECM_LIB})
    add_dependencies(abort_poison_tests build_ecm)
else()
    target_link_libraries(abort_poison_tests gmp m)
endif()
add_test(NAME abort_poison_tests COMMAND abort_poison_tests)

add_executable(memory_constrained_tests test_memory_constrained.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(memory_constrained_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(memory_constrained_tests gmp m ${ECM_LIB})
    add_dependencies(memory_constrained_tests build_ecm)
else()
    target_link_libraries(memory_constrained_tests gmp m)
endif()
add_test(NAME memory_constrained_tests COMMAND memory_constrained_tests)

# A TimeConstrained timeout must put back the variable of an interrupted
# Table / Do / Sum / NIntegrate / FindRoot / ... (binding frames, modular.c).
add_executable(tc_binding_unwind_tests test_tc_binding_unwind.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(tc_binding_unwind_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(tc_binding_unwind_tests gmp m ${ECM_LIB})
    add_dependencies(tc_binding_unwind_tests build_ecm)
else()
    target_link_libraries(tc_binding_unwind_tests gmp m)
endif()
add_test(NAME tc_binding_unwind_tests COMMAND tc_binding_unwind_tests)

add_executable(subvalues_tests test_subvalues.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(subvalues_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(subvalues_tests gmp m ${ECM_LIB})
    add_dependencies(subvalues_tests build_ecm)
else()
    target_link_libraries(subvalues_tests gmp m)
endif()
add_test(NAME subvalues_tests COMMAND subvalues_tests)

add_executable(readlist_tests test_readlist.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(readlist_tests PRIVATE ../src ../src/io)
if(USE_ECM)
    target_link_libraries(readlist_tests gmp m ${ECM_LIB})
    add_dependencies(readlist_tests build_ecm)
else()
    target_link_libraries(readlist_tests gmp m)
endif()
add_test(NAME readlist_tests COMMAND readlist_tests)

add_executable(streams_tests test_streams.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(streams_tests PRIVATE ../src ../src/io)
if(USE_ECM)
    target_link_libraries(streams_tests gmp m ${ECM_LIB})
    add_dependencies(streams_tests build_ecm)
else()
    target_link_libraries(streams_tests gmp m)
endif()
add_test(NAME streams_tests COMMAND streams_tests)

add_executable(fortran_form_tests test_fortran_form.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fortran_form_tests PRIVATE ../src ../src/io)
if(USE_ECM)
    target_link_libraries(fortran_form_tests gmp m ${ECM_LIB})
    add_dependencies(fortran_form_tests build_ecm)
else()
    target_link_libraries(fortran_form_tests gmp m)
endif()
add_test(NAME fortran_form_tests COMMAND fortran_form_tests)

# Lean 4 integration (src/print_lean.c, src/lean_run.c, src/internal/lean/Lean.m).
# lean_form_tests and lean_certify_tests need no Lean; lean_verify_tests runs the
# real Lean kernel and exits 77 (Skipped) when no Lean 4 >= 4.35 is found;
# lean_mathlib_tests (Tier 1) also exits 77 unless MATHILDA_LEAN_PROJECT is set.
# lean_golden_tests needs no Lean: byte identity of every generated certificate
# against tests/lean_golden/golden.txt (LEAN_GOLDEN_UPDATE=1 rewrites it).
# lean_exact_tests needs no Lean: the Exact backend and multi-engine consensus.
# lean_refute_tests needs no Lean: counterexample search, refutations, Refute.
# lean_conjecture_tests needs no Lean: the guessers, statuses, Fibonacci sums.
foreach(_lean_t lean_form lean_certify lean_verify lean_mathlib lean_golden lean_exact lean_refute
        lean_conjecture)
    add_executable(${_lean_t}_tests test_${_lean_t}.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(${_lean_t}_tests PRIVATE ../src)
    if(USE_ECM)
        target_link_libraries(${_lean_t}_tests gmp m ${ECM_LIB})
        add_dependencies(${_lean_t}_tests build_ecm)
    else()
        target_link_libraries(${_lean_t}_tests gmp m)
    endif()
    add_test(NAME ${_lean_t}_tests COMMAND ${_lean_t}_tests)
endforeach()
set_tests_properties(lean_verify_tests lean_mathlib_tests PROPERTIES SKIP_RETURN_CODE 77)
target_compile_definitions(lean_golden_tests PRIVATE
    LEAN_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/lean_golden/")
# Lean -> Mathilda: the core-only Lake package lean/ (tactics shelling out to the
# built ../Mathilda binary).  Exits 77 (Skipped) when no lake or no binary is found.
# RUN_SERIAL: it builds into lean/.lake.
if(NOT WIN32)
    add_test(NAME lean_tactics_tests
             COMMAND sh ${CMAKE_SOURCE_DIR}/scripts/lean_tactics.sh ${CMAKE_SOURCE_DIR}/../Mathilda)
    set_tests_properties(lean_tactics_tests PROPERTIES SKIP_RETURN_CODE 77 RUN_SERIAL TRUE)
endif()
# LeanVerify's command-keyword list (src/lean_check_tokens.h) against Lean's own parser
# tables (tools/lean_command_tokens.lean): core Lean (Skipped without Lean) and, with
# MATHILDA_LEAN_PROJECT set to a Lake project with Mathlib, `import Mathlib` (read only).
if(NOT WIN32)
    add_test(NAME lean_check_tokens_sync
             COMMAND sh ${CMAKE_SOURCE_DIR}/scripts/lean_check_tokens.sh ${CMAKE_SOURCE_DIR}/../Mathilda)
    add_test(NAME lean_check_tokens_mathlib
             COMMAND sh ${CMAKE_SOURCE_DIR}/scripts/lean_check_tokens.sh --mathlib
                     ${CMAKE_SOURCE_DIR}/../Mathilda)
    set_tests_properties(lean_check_tokens_sync lean_check_tokens_mathlib
                         PROPERTIES SKIP_RETURN_CODE 77)
endif()
# The Lean-side prelude is a byte-for-byte mirror of the one inlined into Certify files.
add_test(NAME lean_prelude_sync
         COMMAND ${CMAKE_COMMAND} -E compare_files
                 ${CMAKE_SOURCE_DIR}/../src/internal/lean/Prelude.lean
                 ${CMAKE_SOURCE_DIR}/../lean/Mathilda/Prelude.lean)

add_executable(time_constrained_tests test_time_constrained.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(time_constrained_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(time_constrained_tests gmp m ${ECM_LIB})
    add_dependencies(time_constrained_tests build_ecm)
else()
    target_link_libraries(time_constrained_tests gmp m)
endif()
add_test(NAME time_constrained_tests COMMAND time_constrained_tests)

add_executable(powerexpand_tests test_powerexpand.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(powerexpand_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(powerexpand_tests gmp m ${ECM_LIB})
    add_dependencies(powerexpand_tests build_ecm)
else()
    target_link_libraries(powerexpand_tests gmp m)
endif()
add_test(NAME powerexpand_tests COMMAND powerexpand_tests)

add_executable(fullsimplify_tests test_fullsimplify.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fullsimplify_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(fullsimplify_tests gmp m ${ECM_LIB})
    add_dependencies(fullsimplify_tests build_ecm)
else()
    target_link_libraries(fullsimplify_tests gmp m)
endif()
add_test(NAME fullsimplify_tests COMMAND fullsimplify_tests)

# Regression: Simplify hang (Factor/pseudo_rem over radical generators) +
# the Simplify TimeConstraint option. Forks per case, so a real hang fails
# the specific input rather than freezing the suite.
add_executable(simplify_hang_tests test_simplify_hang.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simplify_hang_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(simplify_hang_tests gmp m ${ECM_LIB})
    add_dependencies(simplify_hang_tests build_ecm)
else()
    target_link_libraries(simplify_hang_tests gmp m)
endif()
add_test(NAME simplify_hang_tests COMMAND simplify_hang_tests)

# Per-rule corpus: loads tests/fullsimplify_corpus.m and checks
# FullSimplify[input] == expected for each {input, expected} pair.
add_executable(fullsimplify_corpus_tests test_fullsimplify_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(fullsimplify_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(fullsimplify_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(fullsimplify_corpus_tests build_ecm)
else()
    target_link_libraries(fullsimplify_corpus_tests gmp m)
endif()
add_test(NAME fullsimplify_corpus_tests
         COMMAND fullsimplify_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/fullsimplify_corpus.m)

# Pattern-matcher conformance + robustness stress corpus. Loads
# tests/match_stress_corpus.m ({inputString, expected} pairs) and checks each
# evaluated result is structurally equal to the documented Wolfram-Language
# value. Fork-per-case isolation (like test_crc_corpus.c) so a pattern that
# hangs or overflows the C stack is reported, not fatal to the run. The
# observations corpus holds the ordering-sensitive / genuinely-subtle cases
# and runs report-only (--observe: prints MATCH/DIVERGE, always exits 0).
add_executable(match_stress_corpus_tests test_match_stress_corpus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(match_stress_corpus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(match_stress_corpus_tests gmp m ${ECM_LIB})
    add_dependencies(match_stress_corpus_tests build_ecm)
else()
    target_link_libraries(match_stress_corpus_tests gmp m)
endif()
add_test(NAME match_stress_corpus_tests
         COMMAND match_stress_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/match_stress_corpus.m)
# Exhaustive corpus: every pattern construct crossed with a shared subject set,
# expected values computed by the reference kernel (regenerate with
# tools/gen_match_exhaustive_corpus.py). The gate must pass in full; the
# observe corpus holds the known, annotated divergences and is report-only.
add_test(NAME match_exhaustive_corpus_tests
         COMMAND match_stress_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/match_exhaustive_corpus.m)
add_test(NAME match_exhaustive_observe
         COMMAND match_stress_corpus_tests ${CMAKE_CURRENT_SOURCE_DIR}/match_exhaustive_observe.m --observe)

# ratcanon SPEC: canonical output-form contract for the Together/Cancel rewrite
# (RATCANON_REWRITE_PLAN.md). Pins the WL-faithful forms + prototype correctness.
add_executable(ratcanon_spec_tests test_ratcanon_spec.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ratcanon_spec_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(ratcanon_spec_tests gmp m ${ECM_LIB})
    add_dependencies(ratcanon_spec_tests build_ecm)
else()
    target_link_libraries(ratcanon_spec_tests gmp m)
endif()
add_test(NAME ratcanon_spec_tests COMMAND ratcanon_spec_tests)

# ratcanon build (Phase 2): the tower IR + builder (rat_canon_build).
add_executable(ratcanon_build_tests test_ratcanon_build.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ratcanon_build_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(ratcanon_build_tests gmp m ${ECM_LIB})
    add_dependencies(ratcanon_build_tests build_ecm)
else()
    target_link_libraries(ratcanon_build_tests gmp m)
endif()
add_test(NAME ratcanon_build_tests COMMAND ratcanon_build_tests)

# ratcanon reduce (Phase 3): the reduction engine (rat_canon_reduce/_normalize).
add_executable(ratcanon_reduce_tests test_ratcanon_reduce.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ratcanon_reduce_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(ratcanon_reduce_tests gmp m ${ECM_LIB})
    add_dependencies(ratcanon_reduce_tests build_ecm)
else()
    target_link_libraries(ratcanon_reduce_tests gmp m)
endif()
add_test(NAME ratcanon_reduce_tests COMMAND ratcanon_reduce_tests)

add_executable(productlog_machine_tests test_productlog_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(productlog_machine_tests PRIVATE ../src)
add_test(NAME productlog_machine_tests COMMAND productlog_machine_tests)

add_executable(legendre_machine_tests test_legendre_machine.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(legendre_machine_tests PRIVATE ../src)
add_test(NAME legendre_machine_tests COMMAND legendre_machine_tests)

# FLINT` polynomial-matrix kernels (src/poly/flint_polymat.c), checked against
# the Trager package's own routines and against their defining invariants.
add_executable(flint_polymat_tests test_flint_polymat.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(flint_polymat_tests PRIVATE ../src)
add_test(NAME flint_polymat_tests COMMAND flint_polymat_tests)

# the ffield library (src/poly/ffield/, Phase 4.5): the ring Q(p)[t]/(mu) in C,
# its Expr conversions, and the polynomial-matrix kernels over it.
add_executable(ffield_tests test_ffield.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ffield_tests PRIVATE ../src)
add_test(NAME ffield_tests COMMAND ffield_tests)

# Trager integration (src/internal/trager/): one suite per stage, all on the
# push tier; the FriCAS comparison is the nightly trager_fricas_stress below.
add_executable(trager_field_tests test_trager_field.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_field_tests PRIVATE ../src)
add_test(NAME trager_field_tests COMMAND trager_field_tests)

add_executable(trager_phase0_tests test_trager_phase0.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_phase0_tests PRIVATE ../src)
add_test(NAME trager_phase0_tests COMMAND trager_phase0_tests)

add_executable(trager_basis_arith_tests test_trager_basis_arith.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_basis_arith_tests PRIVATE ../src)
add_test(NAME trager_basis_arith_tests COMMAND trager_basis_arith_tests)

add_executable(trager_shift_hermite_tests test_trager_shift_hermite.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_shift_hermite_tests PRIVATE ../src)
add_test(NAME trager_shift_hermite_tests COMMAND trager_shift_hermite_tests)

add_executable(trager_residues_tests test_trager_residues.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_residues_tests PRIVATE ../src)
add_test(NAME trager_residues_tests COMMAND trager_residues_tests)

add_executable(trager_normalize_ideal_tests test_trager_normalize_ideal.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_normalize_ideal_tests PRIVATE ../src)
add_test(NAME trager_normalize_ideal_tests COMMAND trager_normalize_ideal_tests)

add_executable(trager_torsion_tests test_trager_torsion.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_torsion_tests PRIVATE ../src)
add_test(NAME trager_torsion_tests COMMAND trager_torsion_tests)

add_executable(trager_jacobian_tests test_trager_jacobian.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_jacobian_tests PRIVATE ../src)
add_test(NAME trager_jacobian_tests COMMAND trager_jacobian_tests)

# General curves F(x, y) = 0 (CurveGeneral.m, GeneralPipeline.m): the record,
# coupled Hermite, residues and residue divisors, end-to-end integration.
add_executable(trager_general_curve_tests test_trager_general_curve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_general_curve_tests PRIVATE ../src)
add_test(NAME trager_general_curve_tests COMMAND trager_general_curve_tests)

# Bronstein's lazy Hermite reduction (LazyHermite.m, RR-3562): suitable bases,
# the reduction with module extensions, the "AlgebraicPart" -> "BronsteinLazy"
# route of the general engine and Integrate's Method sub-option.
add_executable(trager_lazy_hermite_tests test_trager_lazy_hermite.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_lazy_hermite_tests PRIVATE ../src)
add_test(NAME trager_lazy_hermite_tests COMMAND trager_lazy_hermite_tests)

# The radical-through-general differential suite: classical simple-radical
# integrands by the radical engine and, as y^n - g = 0, by the general one.
add_executable(trager_general_differential_tests test_trager_general_differential.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_general_differential_tests PRIVATE ../src)
add_test(NAME trager_general_differential_tests COMMAND trager_general_differential_tests)

add_executable(trager_logterms_tests test_trager_logterms.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_logterms_tests PRIVATE ../src)
add_test(NAME trager_logterms_tests COMMAND trager_logterms_tests)

add_executable(trager_integrate_tests test_trager_integrate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_integrate_tests PRIVATE ../src)
# Several ctest groups of one executable (as integrate_cascade_trager_bronstein):
# the whole suite took 108-113 s alone at load 17 against the 120 s alarm.
# (the first group carries the executable's name: no whole-suite auto-registration)
add_test(NAME trager_integrate_tests COMMAND trager_integrate_tests core)
foreach(grp endtoend slowdowns logargs)
    add_test(NAME trager_integrate_${grp}_tests COMMAND trager_integrate_tests ${grp})
endforeach()

# A general number field of constants (nested radicals, Root, AlgebraicNumber;
# src/internal/trager/Constants.m).
add_executable(trager_numberfield_tests test_trager_numberfield.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_numberfield_tests PRIVATE ../src)
add_test(NAME trager_numberfield_tests COMMAND trager_numberfield_tests)

# The first-kind certificate on an elliptic curve with 3-torsion residue
# divisors, over Q and Q(Sqrt[6]), pinned by an exact decomposition.
add_executable(trager_flex_certificate_tests test_trager_flex_certificate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_flex_certificate_tests PRIVATE ../src)
add_test(NAME trager_flex_certificate_tests COMMAND trager_flex_certificate_tests)

# Nightly (by name): the hard cases -- the former slow FriCAS-stress cases with
# verdicts and time budgets, seeded elementary d/dx Log[p + q g^(1/m)], and a
# degree-36 residue field built by the algebraic tower.
add_executable(trager_torsion_stress_tests test_trager_torsion_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_torsion_stress_tests PRIVATE ../src)
add_test(NAME trager_torsion_stress_tests COMMAND trager_torsion_stress_tests)
# ~27 min on the Linux CI, ~75 min on an Intel Mac: past ctest's 3600 s default.
set_tests_properties(trager_torsion_stress_tests PROPERTIES TIMEOUT 7200)

# The Trager completeness audit (TRAGER_PLAN.md, "Completeness audit"): one
# witness per remaining incomplete site (asserting today's verdict), and the
# general torsion without an inert fibre -- split frames, residue fields over
# GF(p^f), class numbers over GF(p^f) from the L-polynomial.
add_executable(trager_completeness_tests test_trager_completeness.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_completeness_tests PRIVATE ../src)
add_test(NAME trager_completeness_tests COMMAND trager_completeness_tests)
add_executable(trager_completeness_torsion_tests test_trager_completeness_torsion.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_completeness_torsion_tests PRIVATE ../src)
add_test(NAME trager_completeness_torsion_tests COMMAND trager_completeness_torsion_tests)
add_executable(trager_high_genus_tests test_trager_high_genus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_high_genus_tests PRIVATE ../src)
add_test(NAME trager_high_genus_tests COMMAND trager_high_genus_tests)
add_executable(trager_tuitman_k_tests test_trager_tuitman_k.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_tuitman_k_tests PRIVATE ../src)
add_test(NAME trager_tuitman_k_tests COMMAND trager_tuitman_k_tests)
# C03: a single radical of large index (unit), and its full n = 2 .. 30 sweep
# (nightly by the *stress* name)
add_executable(trager_high_index_tests test_trager_high_index.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_high_index_tests PRIVATE ../src)
add_test(NAME trager_high_index_tests COMMAND trager_high_index_tests)
add_executable(trager_high_index_stress test_trager_high_index_stress.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_high_index_stress PRIVATE ../src)
add_test(NAME trager_high_index_stress COMMAND trager_high_index_stress)
add_executable(trager_prime_bound_tests test_trager_prime_bound.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_prime_bound_tests PRIVATE ../src)
add_test(NAME trager_prime_bound_tests COMMAND trager_prime_bound_tests)
add_executable(trager_public_scoping_tests test_trager_public_scoping.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_public_scoping_tests PRIVATE ../src)
add_test(NAME trager_public_scoping_tests COMMAND trager_public_scoping_tests)
add_executable(trager_kedlaya_mixed_tests test_trager_kedlaya_mixed.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_kedlaya_mixed_tests PRIVATE ../src)
add_test(NAME trager_kedlaya_mixed_tests COMMAND trager_kedlaya_mixed_tests)
add_executable(trager_constants_form_tests test_trager_constants_form.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_constants_form_tests PRIVATE ../src)
add_test(NAME trager_constants_form_tests COMMAND trager_constants_form_tests)

# Trager with algebraic constants, the adversarial-review group C01/C02/C11/C16:
# canonical constant generators, a bounded good-prime search, arithmetic over
# Q(constants) in the number field, Integrate::tragerfail, degenerate curves.
add_executable(trager_constants_fix_tests test_trager_constants_fix.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_constants_fix_tests PRIVATE ../src)
add_test(NAME trager_constants_fix_tests COMMAND trager_constants_fix_tests fields)
add_test(NAME trager_constants_fix_curves_tests COMMAND trager_constants_fix_tests curves)

# Root constants without a ToNumberField primitive element (Trager
# completeness item 3): the coefficient field, Trager's primitive element, the
# orbit-field Q-basis construction for residues +-gamma.
add_executable(trager_primitive_element_tests test_trager_primitive_element.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_primitive_element_tests PRIVATE ../src)
add_test(NAME trager_primitive_element_tests COMMAND trager_primitive_element_tests)
add_executable(trager_minimal_field_tests test_trager_minimal_field.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_minimal_field_tests PRIVATE ../src)
add_test(NAME trager_minimal_field_tests COMMAND trager_minimal_field_tests)
add_executable(trager_logderivative_tests test_trager_logderivative.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_logderivative_tests PRIVATE ../src)
add_test(NAME trager_logderivative_tests COMMAND trager_logderivative_tests)

# fast ideal and divisor arithmetic (TRAGER_PLAN.md, "Fast ideal and divisor
# arithmetic: literature and design"): direct scalar reduction, reduced classes
# of large-coefficient divisors, the parameter split, the 3-torsion fixtures
add_executable(trager_fast_ideals_tests test_trager_fast_ideals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_fast_ideals_tests PRIVATE ../src)
add_test(NAME trager_fast_ideals_tests COMMAND trager_fast_ideals_tests)

# Trager over Q(params): the parameters audit (docs/notes/TRAGER_PARAMETERS.md)
add_executable(trager_parameters_tests test_trager_parameters.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_parameters_tests PRIVATE ../src)
add_test(NAME trager_parameters_tests COMMAND trager_parameters_tests)

# the nested-radical family s (c x - s), s = Sqrt[a x^2 - b], over Q(a, b, c)
add_executable(trager_param_nested_tests test_trager_param_nested.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_param_nested_tests PRIVATE ../src)
add_test(NAME trager_param_nested_tests COMMAND trager_param_nested_tests)

# Trager over Q(params), round 2: residue fields with parametric minimal
# polynomials in the ffield ring, composita by the Kummer ring, the kappa back
# map through RootSums, GenerateConditions -> True (Trager`GenericConditions)
add_executable(trager_param_fields_tests test_trager_param_fields.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_param_fields_tests PRIVATE ../src)
add_test(NAME trager_param_fields_tests COMMAND trager_param_fields_tests)
# Trager over Q(params), round 3: general curves (Round 2 integral bases,
# residues by specialisation, trace certificates at a good point), RootSum
# bodies in lowest form, even quartics over Q(params), d-10/ab
add_executable(trager_param_round3_tests test_trager_param_round3.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_param_round3_tests PRIVATE ../src)
add_test(NAME trager_param_round3_tests COMMAND trager_param_round3_tests general)
add_test(NAME trager_param_round3_switches_tests COMMAND trager_param_round3_tests switches)
add_test(NAME trager_param_round3_present_tests COMMAND trager_param_round3_tests present)
# Trager over Q(params), round 4: torsion on general curves at a good
# specialisation, the speed fixes, residues by Lemma R'', denested even
# quartics, radical constants and products of parameters, Kauers over Q(params)
add_executable(trager_param_round4_tests test_trager_param_round4.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_param_round4_tests PRIVATE ../src)
add_test(NAME trager_param_round4_tests COMMAND trager_param_round4_tests torsion)
add_test(NAME trager_param_round4_speed_tests COMMAND trager_param_round4_tests speed)
add_test(NAME trager_param_round4_residues_tests COMMAND trager_param_round4_tests residues)
add_test(NAME trager_param_round4_present_tests COMMAND trager_param_round4_tests present)
add_test(NAME trager_param_round4_kauers_tests COMMAND trager_param_round4_tests kauers)
# Trager over Q(params), round 5: constants beside parameters (Theorem GC),
# the general engine's linear algebra in FLINT, Kauers on general curves over
# Q(params), Lemma R'' in every degree, compact Kummer answers
add_executable(trager_param_round5_tests test_trager_param_round5.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_param_round5_tests PRIVATE ../src)
add_test(NAME trager_param_round5_tests COMMAND trager_param_round5_tests constants)
add_test(NAME trager_param_round5_speed_tests COMMAND trager_param_round5_tests speed)
add_test(NAME trager_param_round5_kauers_tests COMMAND trager_param_round5_tests kauers)
add_test(NAME trager_param_round5_residues_tests COMMAND trager_param_round5_tests residues)
add_test(NAME trager_param_round5_present_tests COMMAND trager_param_round5_tests present)
# Trager over Q(params), round 6 (docs/notes/TRAGER_PARAMETERS.md section 33):
# Theorem GC' on general curves, constants in canonical form, nr/gp speed
add_executable(trager_param_round6_tests test_trager_param_round6.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_param_round6_tests PRIVATE ../src)
add_test(NAME trager_param_round6_tests COMMAND trager_param_round6_tests constants)
add_test(NAME trager_param_round6_constants2_tests COMMAND trager_param_round6_tests constants2)
add_test(NAME trager_param_round6_locus_tests COMMAND trager_param_round6_tests locus)
add_test(NAME trager_param_round6_speed_tests COMMAND trager_param_round6_tests speed)
add_test(NAME trager_param_round6_m9_tests COMMAND trager_param_round6_tests m9)

# docs/notes/TRAGER_ADVERSARIAL_R3.md: one ctest per finding
add_executable(trager_adversarial_r3_tests test_trager_adversarial_r3.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_adversarial_r3_tests PRIVATE ../src)
add_test(NAME trager_adversarial_r3_tests COMMAND trager_adversarial_r3_tests d01)
foreach(r3g d02 d03 d04 d05 d06 d07 d08 d09 d12)
  add_test(NAME trager_adversarial_r3_${r3g}_tests COMMAND trager_adversarial_r3_tests ${r3g})
endforeach()
# docs/notes/TRAGER_ADVERSARIAL_R4.md: one ctest per finding
add_executable(trager_adversarial_r4_tests test_trager_adversarial_r4.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_adversarial_r4_tests PRIVATE ../src)
add_test(NAME trager_adversarial_r4_tests COMMAND trager_adversarial_r4_tests d01)
foreach(r4g hardening c01 c02 c04 d03 d04 a01 d02 nflcm e01 c03 b01 c06 e04 b04 c07 e08 e05 e02 b05 e03 merge b03 cfield)
  add_test(NAME trager_adversarial_r4_${r4g}_tests COMMAND trager_adversarial_r4_tests ${r4g})
endforeach()
add_executable(trager_adversarial_r5_tests test_trager_adversarial_r5.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_adversarial_r5_tests PRIVATE ../src)
add_test(NAME trager_adversarial_r5_tests COMMAND trager_adversarial_r5_tests d01)
foreach(r5g d01 a c b a34 qi d02 d04 b07)
  add_test(NAME trager_adversarial_r5_${r5g}_tests COMMAND trager_adversarial_r5_tests ${r5g})
endforeach()
add_executable(trager_adversarial_r6_tests test_trager_adversarial_r6.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_adversarial_r6_tests PRIVATE ../src)
# one group under the bare name (as r5): the end-of-file loop would otherwise run
# "all" groups (~2 min) under the 120 s alarm of tests/test_utils.h
add_test(NAME trager_adversarial_r6_tests COMMAND trager_adversarial_r6_tests d01)
foreach(r6g d01 d02 root a01 d03 d05 b06 b05 b01 b02 b03 c02 c04a c04b c04c c03 c05 c01 d04a d04b b04)
  add_test(NAME trager_adversarial_r6_${r6g}_tests COMMAND trager_adversarial_r6_tests ${r6g})
endforeach()
add_executable(trager_schultz2015_tests test_trager_schultz2015.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_schultz2015_tests PRIVATE ../src)
# fixtures of Schultz (manuscript, c. 2015) and Combot (ISSAC 2021); one group
# per test, under the 120 s alarm of tests/test_utils.h
add_test(NAME trager_schultz2015_tests COMMAND trager_schultz2015_tests ex61)
foreach(sg ex62 ex63 order29 eq35 p7 eq72 combot combot_i5)
  add_test(NAME trager_schultz2015_${sg}_tests COMMAND trager_schultz2015_tests ${sg})
endforeach()
# the log part from the trace integrals (TraceIntegrals.m, Combot 2021 Thm 1);
# one group per test, under the 120 s alarm of tests/test_utils.h
add_executable(trager_trace_integrals_tests test_trager_trace_integrals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_trace_integrals_tests PRIVATE ../src)
add_test(NAME trager_trace_integrals_tests COMMAND trager_trace_integrals_tests units)
foreach(tg quartic quintic genus2 option cubic nonelem scaled orbit e02)
  add_test(NAME trager_trace_integrals_${tg}_tests COMMAND trager_trace_integrals_tests ${tg})
endforeach()
add_executable(trager_presentation_tests test_trager_presentation.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_presentation_tests PRIVATE ../src)
add_test(NAME trager_presentation_tests COMMAND trager_presentation_tests)

# The real root Surd[u, n] under Method -> "Trager" (fix C12): mapped to the
# principal radical, integrated, mapped back, checked on the real line.
add_executable(trager_surd_tests test_trager_surd.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_surd_tests PRIVATE ../src)
add_test(NAME trager_surd_tests COMMAND trager_surd_tests)
# Definite integrals through a pinned Trager method (fix C17): the jumps of
# the antiderivative on the real line taken out exactly.
add_executable(trager_definite_tests test_trager_definite.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_definite_tests PRIVATE ../src)
add_test(NAME trager_definite_tests COMMAND trager_definite_tests)

# Definite integrals across branch points of the integrand (R4-B04): the jumps
# of the antiderivative at the branch points, exact one-sided values.
add_executable(integrate_branch_jumps_tests test_integrate_branch_jumps.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_branch_jumps_tests PRIVATE ../src)
add_test(NAME integrate_branch_jumps_tests COMMAND integrate_branch_jumps_tests)
add_executable(integrate_real_arctanh_tests test_integrate_real_arctanh.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_real_arctanh_tests PRIVATE ../src)
add_test(NAME integrate_real_arctanh_tests COMMAND integrate_real_arctanh_tests)

# The trace of the algorithm (Trager`$VerboseLevel): stage headers on stdout,
# nothing when off, the same answer at every level.
add_executable(trager_verbose_tests test_trager_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_verbose_tests PRIVATE ../src)
add_test(NAME trager_verbose_tests COMMAND trager_verbose_tests)
# The same trace for four more methods (the shared src/internal/algebraic/
# MethodVerbose.m): Bertrand`, GeneralisedGoursat`, GeneralisedGunther`,
# ParallelMixed`$VerboseLevel.
add_executable(bertrand_verbose_tests test_bertrand_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bertrand_verbose_tests PRIVATE ../src)
add_test(NAME bertrand_verbose_tests COMMAND bertrand_verbose_tests)
add_executable(goursat_verbose_tests test_goursat_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(goursat_verbose_tests PRIVATE ../src)
add_test(NAME goursat_verbose_tests COMMAND goursat_verbose_tests)
add_executable(integrate_gunther_verbose_tests test_integrate_gunther_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_gunther_verbose_tests PRIVATE ../src)
add_test(NAME integrate_gunther_verbose_tests COMMAND integrate_gunther_verbose_tests)
add_executable(parallelmixedtower_verbose_tests test_parallelmixedtower_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(parallelmixedtower_verbose_tests PRIVATE ../src)
add_test(NAME parallelmixedtower_verbose_tests COMMAND parallelmixedtower_verbose_tests)

# The traces of Bronstein's algorithm (Bronstein`$VerboseLevel,
# src/internal/bronstein/Common.m) and of the transcendental Risch algorithm
# (Risch`$VerboseLevel, src/calculus/risch_verbose.c): stage headers, the
# certificates, each line once, answers unchanged.  Integrate-family by prefix.
add_executable(bronstein_verbose_tests test_bronstein_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_verbose_tests PRIVATE ../src)
add_test(NAME bronstein_verbose_tests COMMAND bronstein_verbose_tests)
add_executable(risch_verbose_tests test_risch_verbose.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(risch_verbose_tests PRIVATE ../src)
add_test(NAME risch_verbose_tests COMMAND risch_verbose_tests)
# GeneralisedGoursat's verified presentation pass (src/internal/goursat/Present.m)
add_executable(goursat_presentation_tests test_goursat_presentation.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(goursat_presentation_tests PRIVATE ../src)
add_test(NAME goursat_presentation_tests COMMAND goursat_presentation_tests)

add_executable(trager_continuity_tests test_trager_continuity.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_continuity_tests PRIVATE ../src)
# Several ctest groups of one executable: the whole suite took 86-98 s against
# the 120 s alarm (the first group carries the executable's name)
add_test(NAME trager_continuity_tests COMMAND trager_continuity_tests core)
foreach(grp endpoints companion)
    add_test(NAME trager_continuity_${grp}_tests COMMAND trager_continuity_tests ${grp})
endforeach()

# Orbit logands as products of small factors (src/internal/trager/FactoredLogands.m):
# the SI II Chapter 15 answer evaluated in machine arithmetic near its real poles.
add_executable(trager_factored_logands_tests test_trager_factored_logands.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_factored_logands_tests PRIVATE ../src)
add_test(NAME trager_factored_logands_tests COMMAND trager_factored_logands_tests)

# ?Trager`* / ?Bronstein`* in a fresh kernel: Names loads a lazily loaded
# package whose context the pattern names (src/loadmodule.c).
add_executable(trager_lazy_context_tests test_trager_lazy_context.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(trager_lazy_context_tests PRIVATE ../src)
add_test(NAME trager_lazy_context_tests COMMAND trager_lazy_context_tests)

# Bronstein integration (src/internal/bronstein/, BRONSTEIN_PLAN.md): one suite
# per module, all on the push tier.
add_executable(bronstein_field_fn_tests test_bronstein_field_fn.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_field_fn_tests PRIVATE ../src)
add_test(NAME bronstein_field_fn_tests COMMAND bronstein_field_fn_tests)

add_executable(bronstein_rde_tests test_bronstein_rde.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_rde_tests PRIVATE ../src)
add_test(NAME bronstein_rde_tests COMMAND bronstein_rde_tests)

add_executable(bronstein_tower_tests test_bronstein_tower.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_tower_tests PRIVATE ../src)
add_test(NAME bronstein_tower_tests COMMAND bronstein_tower_tests)

add_executable(bronstein_curve_tests test_bronstein_curve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_curve_tests PRIVATE ../src)
add_test(NAME bronstein_curve_tests COMMAND bronstein_curve_tests)
add_executable(bronstein_shapeb_tests test_bronstein_shapeb.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_shapeb_tests PRIVATE ../src)
add_test(NAME bronstein_shapeb_tests COMMAND bronstein_shapeb_tests)
add_executable(bronstein_rde_algebraic_tests test_bronstein_rde_algebraic.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_rde_algebraic_tests PRIVATE ../src)
add_test(NAME bronstein_rde_algebraic_tests COMMAND bronstein_rde_algebraic_tests)
add_executable(bronstein_shapeb_curve_tests test_bronstein_shapeb_curve.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_shapeb_curve_tests PRIVATE ../src)
add_test(NAME bronstein_shapeb_curve_tests COMMAND bronstein_shapeb_curve_tests)

# the general engine: algebraic functions at any level of the tower
add_executable(bronstein_general_field_tests test_bronstein_general_field.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_general_field_tests PRIVATE ../src)
add_test(NAME bronstein_general_field_tests COMMAND bronstein_general_field_tests)
add_executable(bronstein_general_places_tests test_bronstein_general_places.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_general_places_tests PRIVATE ../src)
add_test(NAME bronstein_general_places_tests COMMAND bronstein_general_places_tests)
add_executable(bronstein_general_integrate_tests test_bronstein_general_integrate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_general_integrate_tests PRIVATE ../src)
add_test(NAME bronstein_general_integrate_tests COMMAND bronstein_general_integrate_tests)

add_executable(bronstein_hermite_special_tests test_bronstein_hermite_special.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_hermite_special_tests PRIVATE ../src)
add_test(NAME bronstein_hermite_special_tests COMMAND bronstein_hermite_special_tests)

add_executable(bronstein_residues_tests test_bronstein_residues.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_residues_tests PRIVATE ../src)
add_test(NAME bronstein_residues_tests COMMAND bronstein_residues_tests)

add_executable(bronstein_divisors_torsion_tests test_bronstein_divisors_torsion.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_divisors_torsion_tests PRIVATE ../src)
add_test(NAME bronstein_divisors_torsion_tests COMMAND bronstein_divisors_torsion_tests)

add_executable(bronstein_integrate_tests test_bronstein_integrate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_integrate_tests PRIVATE ../src)
add_test(NAME bronstein_integrate_tests COMMAND bronstein_integrate_tests)
add_executable(bronstein_witness_tests test_bronstein_witness.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_witness_tests PRIVATE ../src)
add_test(NAME bronstein_witness_tests COMMAND bronstein_witness_tests)
add_executable(bronstein_completeness_tests test_bronstein_completeness.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_completeness_tests PRIVATE ../src)
add_test(NAME bronstein_completeness_tests COMMAND bronstein_completeness_tests)
add_executable(bronstein_phase3_tests test_bronstein_phase3.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_phase3_tests PRIVATE ../src)
add_test(NAME bronstein_phase3_tests COMMAND bronstein_phase3_tests)
add_executable(bronstein_phase4_tests test_bronstein_phase4.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_phase4_tests PRIVATE ../src)
add_test(NAME bronstein_phase4_tests COMMAND bronstein_phase4_tests)
add_executable(bronstein_phase5_tests test_bronstein_phase5.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_phase5_tests PRIVATE ../src)
add_test(NAME bronstein_phase5_tests COMMAND bronstein_phase5_tests)
add_executable(bronstein_trig_tests test_bronstein_trig.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_trig_tests PRIVATE ../src)
add_test(NAME bronstein_trig_tests COMMAND bronstein_trig_tests)
# Tan/Tanh as hypertangent monomials in Method -> "Bronstein" (Hypertangent.m)
add_executable(bronstein_hypertangent_tests test_bronstein_hypertangent.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_hypertangent_tests PRIVATE ../src)
add_executable(adversarial_regressions_tests test_adversarial_regressions.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(adversarial_regressions_tests PRIVATE ../src)
add_test(NAME adversarial_regressions_tests COMMAND adversarial_regressions_tests)
add_executable(bronstein_nf_tests test_bronstein_nf.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_nf_tests PRIVATE ../src)
add_test(NAME bronstein_nf_tests COMMAND bronstein_nf_tests)
add_executable(bronstein_scope_tests test_bronstein_scope.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_scope_tests PRIVATE ../src)
add_test(NAME bronstein_scope_tests COMMAND bronstein_scope_tests)
# Phase 4.4: symbolic parameters (theory note E4.4)
add_executable(bronstein_params_tests test_bronstein_params.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_params_tests PRIVATE ../src)
add_test(NAME bronstein_params_tests COMMAND bronstein_params_tests)
add_executable(bronstein_params_bronstein_tests test_bronstein_params_bronstein.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_params_bronstein_tests PRIVATE ../src)
add_test(NAME bronstein_params_bronstein_tests COMMAND bronstein_params_bronstein_tests)
add_executable(bronstein_perf_tests test_bronstein_perf.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bronstein_perf_tests PRIVATE ../src)
add_test(NAME bronstein_perf_tests COMMAND bronstein_perf_tests)

add_executable(integrate_cascade_trager_bronstein_tests test_integrate_cascade_trager_bronstein.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_cascade_trager_bronstein_tests PRIVATE ../src)
# Several ctest groups of one executable (as trager_param_round3): the whole
# suite took 110 s alone at load 15 against the 120 s alarm.
# (the first group carries the executable's name: no whole-suite auto-registration)
add_test(NAME integrate_cascade_trager_bronstein_tests COMMAND integrate_cascade_trager_bronstein_tests gates)
foreach(grp stages expiry constants)
    add_test(NAME integrate_cascade_trager_bronstein_${grp}_tests COMMAND integrate_cascade_trager_bronstein_tests ${grp})
endforeach()

# The GeneralisedGunther stage of the Automatic cascade (just before Trager).
add_executable(integrate_cascade_gunther_tests test_integrate_cascade_gunther.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_cascade_gunther_tests PRIVATE ../src)
add_test(NAME integrate_cascade_gunther_tests COMMAND integrate_cascade_gunther_tests)

# Nightly: Integrate[..., Method -> "Trager" / "TragerKauers"] against FriCAS on
# a corpus of simple-radical integrands (tools/trager_fricas_stress.py). Skipped
# (exit 0 with a note) when fricas or python3 is not installed.
find_program(PYTHON3_EXE python3)
if(PYTHON3_EXE)
    add_test(NAME trager_fricas_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/trager_fricas_stress.py --check
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    # The same against FriCAS on general curves (--general): nested radicals
    # that do not unnest, composita and explicit curves F(x, y) = 0, through
    # Trager's general engine (tests/data/trager_general_corpus.m).
    add_test(NAME trager_general_fricas_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/trager_fricas_stress.py --general --check
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    # Bronstein (BRONSTEIN_PLAN.md gap #4).  The coverage gate (every routine
    # of the campaign has a direct unit test) is push tier; the three stress
    # runs are nightly by name.  bronstein_stress: 600 known-elementary cases
    # under Method -> "Bronstein", zero WRONG / FALSE_CERT / CRASH, at most 8
    # open (2 genus-one special-place declines, gap #9; 6 lccontent declines: torsion past the Weil bound, special value or content over a radical extension); the cascade run is
    # the same families through plain Integrate; the FriCAS run cross-checks
    # every certificate of the random (mostly non-elementary) family.
    add_test(NAME bronstein_test_coverage
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/check_bronstein_test_coverage.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    # The completeness ratchet (completion campaign, 2026-11-14): in-scope
    # unimplemented branches and uncertain Risch DE steps only go down.
    add_test(NAME bronstein_completeness
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/check_bronstein_completeness.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    # The certificate-witness ratchet (campaign II, 2027-01-02): every
    # certificate site without a replayable proof witness, only going down.
    add_test(NAME bronstein_certificate_witnesses
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/check_certificate_witnesses.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    # The gap log of the completion campaign (the JSC paper's corpus): every
    # closed gap's examples must keep their verdict (tests/bronstein_paper/).
    add_test(NAME bronstein_paper_examples
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bronstein_paper_table.py --check
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(bronstein_paper_examples PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 3600)
    # The register of KNOWN OPEN GAPS: each entry must still behave as recorded;
    # a CHANGED one (a gap closed or moved) fails until the record is updated.
    # Nightly: several entries are timeouts by design.
    add_test(NAME bronstein_open_gaps_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bronstein_paper_table.py --open-gaps --check
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(bronstein_open_gaps_stress PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 7200 LABELS nightly)
    add_test(NAME bronstein_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bronstein_stress/stress.py
                     --seeds 10-39 --count 20 --budget 30 --max-open 8
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    add_test(NAME bronstein_cascade_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bronstein_stress/stress.py
                     --seeds 200-205 --count 20 --budget 60 --method Automatic --max-open 0
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    add_test(NAME bronstein_fricas_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bronstein_stress/stress.py
                     --family random --seeds 1-8 --count 20 --budget 30 --fricas
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(bronstein_stress bronstein_cascade_stress bronstein_fricas_stress
                         PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 7200)
    # The integration shootout (benchmarks/256-integration-shootout): every
    # applicable Mathilda Integrate method and FriCAS/Maxima/sympy/Wolfram on one
    # corpus, each system verifying its own answers.  The harness unit tests
    # (parser, emitters, translation round trips, verdict truth tables) are push
    # tier; the nightly runs the quick subset (every 8th case) through Mathilda's
    # methods and FriCAS, failing on a WRONG / FALSE_CERT / DISAGREE or a closed
    # count below baseline.json.
    add_test(NAME integration_shootout_harness_tests
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/integration_shootout/test_shootout.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    add_test(NAME integration_shootout_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/integration_shootout/shootout.py
                     --quick --systems mathilda,fricas --check
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(integration_shootout_stress PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 7200)
    # benchmark 257 (compact integrands, integrals >= 2x their leaf count): the
    # same quick subset and gate, against its own baseline.json
    add_test(NAME integration_compact_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/integration_shootout/shootout.py
                     --bench benchmarks/257-compact-integrals --quick --systems mathilda,fricas --check
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(integration_compact_stress PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 7200)
    # Linear algebra on SparseArray against recorded reference / scipy /
    # maxima answers (tools/sparse_linalg_oracle.py): --quick replays 150
    # recorded cases with no oracle installed (per push); the stress run
    # (nightly, by the *stress* name) queries the live oracles it finds. Both
    # drive the top-level ./Mathilda and skip (77) when it has not been built.
    add_test(NAME sparse_linalg_oracle_quick
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/sparse_linalg_oracle.py --quick
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(sparse_linalg_oracle_quick PROPERTIES SKIP_RETURN_CODE 77)
    # TimeConstrained timeouts at random points of PossibleZeroQ's sampler, in
    # parallel copies (the async-unwind crash class); nightly by its name.
    add_test(NAME tc_unwind_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/tc_unwind_stress.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(tc_unwind_stress PROPERTIES SKIP_RETURN_CODE 77)
    add_test(NAME sparse_linalg_oracle_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/sparse_linalg_oracle.py -n 1000 --seed 1 --large 6
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(sparse_linalg_oracle_stress PROPERTIES SKIP_RETURN_CODE 77)
endif()

# Builtin-audit regression suites (review/issues/, tests/test_audit.h): one
# test_audit_<category>.c per audit category, each check keyed by its finding
# id.  Globbed so a new category suite needs no edit here; the target is
# audit_<category>_tests (test_audit_graphs.c -> audit_graphs_tests).
file(GLOB _mathilda_audit_suites ${CMAKE_CURRENT_SOURCE_DIR}/test_audit_*.c)
foreach(_src IN LISTS _mathilda_audit_suites)
    get_filename_component(_stem ${_src} NAME_WE)
    string(REGEX REPLACE "^test_" "" _stem ${_stem})
    add_executable(${_stem}_tests ${_src} $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(${_stem}_tests PRIVATE ../src)
endforeach()

# Every *_tests executable is a ctest test.  175 suites were built by every
# `make` but had no add_test(), so neither ctest nor CI ever ran them -- and
# they drifted unseen (Sum[Binomial[3, k] x^k, {k, 0, 3}] was 0, Limit[-E^x] was
# Infinity).  Rather than list them, register every executable target named
# *_tests that has no test yet; a new suite is then covered automatically.
# Excluded: the corpus DRIVERS (invoked with arguments by the per-section tests
# above) and EXCLUDE_FROM_ALL targets (deliberately not built by default).
get_property(_mathilda_targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
foreach(_t IN LISTS _mathilda_targets)
    if(_t MATCHES "_tests$" AND NOT TEST ${_t}
       AND NOT _t STREQUAL "dsolve_corpus_tests"
       AND NOT _t STREQUAL "dsolve_pde_corpus_tests"
       AND NOT _t STREQUAL "mathar_corpus_tests")
        get_target_property(_type ${_t} TYPE)
        get_target_property(_exclude ${_t} EXCLUDE_FROM_ALL)
        if(_type STREQUAL "EXECUTABLE" AND NOT _exclude)
            add_test(NAME ${_t} COMMAND ${_t})
        endif()
    endif()
endforeach()

# CI tiers (.github/workflows/tests.yml).  Every push runs `ctest -LE nightly`;
# the scheduled run takes everything.  A test goes in the nightly tier by NAME,
# so a new suite is on the push tier unless it is named like the slow families:
#   *corpus*, *stress*  -- corpus replays and stress batteries, ~80% of the
#                          suite's serial time (dsolve_corpus_2_1_2 alone ~25 min);
#   bench_*             -- wall-clock regression gates, which a shared runner's
#                          load turns into noise on a per-push run.
# Large unit suites (dsolve_tests, intrat_tests, ...) stay on the push tier on
# purpose: dsolve_tests sat broken for weeks because nothing ran it.
#
# The bench_* gates also run SERIALLY (RUN_SERIAL: ctest starts nothing else
# while one runs).  Under `ctest -j` they shared the runner with corpus suites
# fanning out eight jobs each, and the calibration swung 2x night to night
# (151-331 us), so a 2.5x gate failed on noise: LinearSolve read 0.48-1290 x
# its norm in the parallel pass and 0.65-0.81 in the serial gdb rerun.
get_property(_mathilda_all_tests DIRECTORY PROPERTY TESTS)
foreach(_t IN LISTS _mathilda_all_tests)
    if(_t MATCHES "corpus|stress|^bench_")
        set_tests_properties(${_t} PROPERTIES LABELS nightly)
    endif()
    if(_t MATCHES "^bench_")
        set_tests_properties(${_t} PROPERTIES RUN_SERIAL TRUE)
    endif()
endforeach()

add_executable(osp_famous_tests test_osp_famous.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(osp_famous_tests PRIVATE ../src)
add_test(NAME osp_famous_tests COMMAND osp_famous_tests)

add_executable(dsolve_pde_ivp_tests test_dsolve_pde_ivp.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_pde_ivp_tests PRIVATE ../src)
add_test(NAME dsolve_pde_ivp_tests COMMAND dsolve_pde_ivp_tests)

# The shared PDE substrate (DSOLVE_PDE_PLAN.md wave W0): n variables, conditions,
# multi-argument arbitrary functions, inert quadratures, Method pinning.
add_executable(dsolve_pde_infra_tests test_dsolve_pde_infra.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_pde_infra_tests PRIVATE ../src ../src/calculus)
add_test(NAME dsolve_pde_infra_tests COMMAND dsolve_pde_infra_tests)

# DSolve`PDECharacteristics: first-order linear PDEs in n variables (wave W1).
add_executable(dsolve_pde_char_n_tests test_dsolve_pde_char_n.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_pde_char_n_tests PRIVATE ../src)
add_test(NAME dsolve_pde_char_n_tests COMMAND dsolve_pde_char_n_tests)

# DSolve`PDEQuasilinear: two-variable quasilinear PDEs, Lagrange's method (wave W2).
add_executable(dsolve_pde_quasi_tests test_dsolve_pde_quasi.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_pde_quasi_tests PRIVATE ../src)
add_test(NAME dsolve_pde_quasi_tests COMMAND dsolve_pde_quasi_tests)
add_executable(dsolve_pde_cauchy_tests test_dsolve_pde_cauchy.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(dsolve_pde_cauchy_tests PRIVATE ../src)
add_test(NAME dsolve_pde_cauchy_tests COMMAND dsolve_pde_cauchy_tests)
add_executable(simplify_assumed_radicals_tests test_simplify_assumed_radicals.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(simplify_assumed_radicals_tests PRIVATE ../src)
add_test(NAME simplify_assumed_radicals_tests COMMAND simplify_assumed_radicals_tests)

# ---- Interactive terminal layer (src/term/, REPL PR 1) ----------------------
# Appended as one block so parallel branches never conflict inside COMMON_SRC.
# repl_pty_test drives the interactive REPL through a pseudo-terminal
# (tests/pty/), and pins pipe-mode and -file output to goldens recorded from the
# pre-PR binary. It skips (77) when ./Mathilda has not been built or the host
# has no pty.
if(PYTHON3_EXE)
    add_test(NAME repl_pty_test
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/pty/repl_pty_test.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(repl_pty_test PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300)
endif()
# The readline adapter (term_readline.c) is deliberately absent: tests link no
# readline, exactly as libmathilda.a omits it.
target_sources(mathilda_common PRIVATE
    ../src/term/term_lex.c
    ../src/term/term_interrupt.c
    ../src/term/term_input.c
    ../src/term/term_history.c
    ../src/term/term_complete.c
    ../src/term/term_color.c)
add_executable(term_lex_tests test_term_lex.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(term_lex_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(term_lex_tests gmp m ${ECM_LIB})
    add_dependencies(term_lex_tests build_ecm)
else()
    target_link_libraries(term_lex_tests gmp m)
endif()
add_test(NAME term_lex_tests COMMAND term_lex_tests)
add_executable(interrupt_tests test_interrupt.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(interrupt_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(interrupt_tests gmp m ${ECM_LIB})
    add_dependencies(interrupt_tests build_ecm)
else()
    target_link_libraries(interrupt_tests gmp m)
endif()
add_test(NAME interrupt_tests COMMAND interrupt_tests)
add_executable(term_interrupt_tests test_term_interrupt.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(term_interrupt_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(term_interrupt_tests gmp m ${ECM_LIB})
    add_dependencies(term_interrupt_tests build_ecm)
else()
    target_link_libraries(term_interrupt_tests gmp m)
endif()
add_test(NAME term_interrupt_tests COMMAND term_interrupt_tests)
add_executable(term_history_tests test_term_history.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(term_history_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(term_history_tests gmp m ${ECM_LIB})
    add_dependencies(term_history_tests build_ecm)
else()
    target_link_libraries(term_history_tests gmp m)
endif()
add_test(NAME term_history_tests COMMAND term_history_tests)
add_executable(term_complete_tests test_term_complete.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(term_complete_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(term_complete_tests gmp m ${ECM_LIB})
    add_dependencies(term_complete_tests build_ecm)
else()
    target_link_libraries(term_complete_tests gmp m)
endif()
add_test(NAME term_complete_tests COMMAND term_complete_tests)
add_executable(term_color_tests test_term_color.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(term_color_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(term_color_tests gmp m ${ECM_LIB})
    add_dependencies(term_color_tests build_ecm)
else()
    target_link_libraries(term_color_tests gmp m)
endif()
add_test(NAME term_color_tests COMMAND term_color_tests)

# ---- Interactive terminal layer: the in-tree editor (REPL PR 2) -------------
# Appended as one block, like the PR 1 block above. The editor core is driven
# through an in-memory terminal sink, so none of these needs a tty; the pty
# cases for the editor live in tests/pty/repl_pty_test.py (repl_pty_test).
target_sources(mathilda_common PRIVATE
    ../src/term/term_width.c
    ../src/term/term_highlight.c
    ../src/term/term_render.c
    ../src/term/term_editor.c
    ../src/term/term_editor_tty.c)
foreach(_mth_term_suite term_highlight term_editor term_editor_latency)
    add_executable(${_mth_term_suite}_tests test_${_mth_term_suite}.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(${_mth_term_suite}_tests PRIVATE ../src)
    if(USE_ECM)
        target_link_libraries(${_mth_term_suite}_tests gmp m ${ECM_LIB})
        add_dependencies(${_mth_term_suite}_tests build_ecm)
    else()
        target_link_libraries(${_mth_term_suite}_tests gmp m)
    endif()
    add_test(NAME ${_mth_term_suite}_tests COMMAND ${_mth_term_suite}_tests)
endforeach()

# ---- REPL status line, spinner and loop progress (src/term/, REPL PR 3) ----
# Appended as its own block. term_progress.c is kernel code (the iterators
# write the progress stack), so every suite links it; term_status_tests
# drives the forwarder thread through its test seam, with a pipe standing in
# for the terminal.
target_sources(mathilda_common PRIVATE
    ../src/term/term_progress.c
    ../src/term/term_spinner.c
    ../src/term/term_status.c)
foreach(_pr3_suite term_progress term_spinner term_status)
    add_executable(${_pr3_suite}_tests test_${_pr3_suite}.c $<TARGET_OBJECTS:mathilda_common>)
    target_include_directories(${_pr3_suite}_tests PRIVATE ../src)
    if(USE_ECM)
        target_link_libraries(${_pr3_suite}_tests gmp m ${ECM_LIB})
        add_dependencies(${_pr3_suite}_tests build_ecm)
    else()
        target_link_libraries(${_pr3_suite}_tests gmp m)
    endif()
    add_test(NAME ${_pr3_suite}_tests COMMAND ${_pr3_suite}_tests)
endforeach()

# ---- REPL commands, themes and mods (REPL PR 4) -----------------------------
# term_theme / term_config / term_slash are part of the terminal layer every
# suite links (term_color reads the theme); frontend.c holds the SlashCommand
# and Monitor builtins core_init registers. term_menus_tests drives the
# editor's slash menu and picker through the VT emulator.
target_sources(mathilda_common PRIVATE
    ../src/term/term_theme.c
    ../src/term/term_config.c
    ../src/term/term_slash.c
    ../src/frontend.c)
add_executable(term_menus_tests test_term_menus.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(term_menus_tests PRIVATE ../src)
if(USE_ECM)
    target_link_libraries(term_menus_tests gmp m ${ECM_LIB})
    add_dependencies(term_menus_tests build_ecm)
else()
    target_link_libraries(term_menus_tests gmp m)
endif()
add_test(NAME term_menus_tests COMMAND term_menus_tests)

# PVec: persistent vector core (model check, persistence, sharing, complexity gate).
add_executable(pvec_tests test_pvec.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(pvec_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(pvec_tests build_ecm)
endif()
add_test(NAME pvec_tests COMMAND pvec_tests)

# PVector at the interpreter level: parity with List for every operation,
# persistence, value equality/hash, patterns, printing.
add_executable(pvector_tests test_pvector.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(pvector_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(pvector_tests build_ecm)
endif()
add_test(NAME pvector_tests COMMAND pvector_tests)

# Compile[] lowering of PVector: compiled == interpreted over every lowered op,
# persistence inside a body, declines, call-to-call isolation, optimiser A/B.
add_executable(compile_pvec_tests test_compile_pvec.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_pvec_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(compile_pvec_tests build_ecm)
endif()
add_test(NAME compile_pvec_tests COMMAND compile_pvec_tests)

# Compile[] handle kinds through the CompileHandleOps registry: row facts, and one
# lowered probe shape per Association / LinkedList / PVector op checked against the
# interpreter (the coverage gate for the handle kinds).
add_executable(compile_handles_tests test_compile_handles.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(compile_handles_tests PRIVATE ../src ../src/compile)
if(USE_ECM)
    add_dependencies(compile_handles_tests build_ecm)
endif()
add_test(NAME compile_handles_tests COMMAND compile_handles_tests)

# Link the suites against mathilda_testlib (see the comment at
# add_library(mathilda_testlib ...)).  Every executable whose sources name
# $<TARGET_OBJECTS:mathilda_common> drops those objects and links the shared
# library instead -- found from its SOURCES property, so the four executables
# that never used the kernel are left alone and no add_executable() above had
# to change.  The bench_* gates keep the objects statically linked: their
# recorded baselines (bench_pack.c, bench_eval.c, ...) are for that build.
# Must stay at the END of this file, after the last add_executable().
get_property(_mathilda_link_targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
foreach(_t IN LISTS _mathilda_link_targets)
    get_target_property(_type ${_t} TYPE)
    if(NOT _type STREQUAL "EXECUTABLE" OR _t MATCHES "^bench_")
        continue()
    endif()
    get_target_property(_srcs ${_t} SOURCES)
    list(FIND _srcs "$<TARGET_OBJECTS:mathilda_common>" _at)
    if(_at GREATER -1)
        list(REMOVE_AT _srcs ${_at})
        set_property(TARGET ${_t} PROPERTY SOURCES "${_srcs}")
        target_link_libraries(${_t} mathilda_testlib)
    endif()
endforeach()

# Bertrand's hyperelliptic integration (src/internal/bertrand/).
add_executable(bertrand_mumford_tests test_bertrand_mumford.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bertrand_mumford_tests PRIVATE ../src)
add_test(NAME bertrand_mumford_tests COMMAND bertrand_mumford_tests)
add_executable(groebner_logpart_tests test_groebner_logpart.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(groebner_logpart_tests PRIVATE ../src)
add_test(NAME groebner_logpart_tests COMMAND groebner_logpart_tests)
set_tests_properties(groebner_logpart_tests PROPERTIES TIMEOUT 1800)

add_executable(bertrand_data_tests test_bertrand_data.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bertrand_data_tests PRIVATE ../src)
add_test(NAME bertrand_data_tests COMMAND bertrand_data_tests)
add_executable(integrate_cascade_stage_tests test_integrate_cascade_stage.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_cascade_stage_tests PRIVATE ../src)
add_test(NAME integrate_cascade_stage_tests COMMAND integrate_cascade_stage_tests)
add_executable(goursat_reduce_data_tests test_goursat_reduce_data.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(goursat_reduce_data_tests PRIVATE ../src)
add_test(NAME goursat_reduce_data_tests COMMAND goursat_reduce_data_tests)
add_executable(bertrand_hermite_torsion_tests test_bertrand_hermite_torsion.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bertrand_hermite_torsion_tests PRIVATE ../src)
add_test(NAME bertrand_hermite_torsion_tests COMMAND bertrand_hermite_torsion_tests)
add_executable(bertrand_integrate_tests test_bertrand_integrate.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bertrand_integrate_tests PRIVATE ../src)
add_test(NAME bertrand_integrate_tests COMMAND bertrand_integrate_tests)
# The process-killing integrator bugs of the 2026-12 adversarial test (SIGFPE
# from GMP, C stack overflow), in a suite of their own so that a regression
# fails it alone rather than aborting a larger suite half way.
add_executable(integrate_adversarial_crash_tests test_integrate_adversarial_crash.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(integrate_adversarial_crash_tests PRIVATE ../src)
add_test(NAME integrate_adversarial_crash_tests COMMAND integrate_adversarial_crash_tests)
add_executable(bertrand_vs_trager_tests test_bertrand_vs_trager.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(bertrand_vs_trager_tests PRIVATE ../src)
add_test(NAME bertrand_vs_trager_tests COMMAND bertrand_vs_trager_tests)
# Bertrand: the coverage gate (every ::usage routine of src/internal/bertrand/
# has a direct unit test) is push tier; bertrand_stress (benchmark 269, nightly
# by name) runs the corpus through Bertrand, Trager, GeneralisedGoursat and the
# Automatic cascade and fails on a WRONG answer, a DISAGREE between methods, a
# false certificate, or a B1-B3 elementary case Bertrand does not verify.
if(PYTHON3_EXE)
    add_test(NAME bertrand_test_coverage
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bertrand/check_bertrand_test_coverage.py
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    add_test(NAME bertrand_stress
             COMMAND ${PYTHON3_EXE} ${CMAKE_CURRENT_SOURCE_DIR}/../tools/bertrand/bertrand_stress.py
                     --check --timeout 60 --jobs 4
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/..)
    set_tests_properties(bertrand_stress PROPERTIES TIMEOUT 7200 LABELS nightly)
endif()

# The integration family: `ctest -L integrate-family` (with -LE nightly for the
# push tier) runs every suite an Integrate change can break.  A hand-picked
# release regex left parallelmixedtower_tests unrun from v0.7061 to v0.7068,
# and the regression v0.7067 put in it (a RootSum presentation change broke
# its conic back map) reached CI.
# Matched by name prefix, so a new integrator suite named like its family is
# covered; a suite named otherwise goes in the explicit list.  Last in the
# file, so it sees every test; APPEND keeps the nightly label.
set(_mathilda_integrate_family_re
    "^(integrat|risch_|trager_|bronstein_|bertrand_|cherry_|alg_curves_|parallelmixed|mixed_|generalised_goursat|goursat_|mathar_|crc_corpus|rootsum_|weierstrass|method_elementaryq|numberfieldintegralbasis|integrals_)")
set(_mathilda_integrate_family_extra
    simplify_integrand_residuals_tests intrat_tests czichowski_logpart_tests
    groebner_logpart_tests)
get_property(_mathilda_family_tests DIRECTORY PROPERTY TESTS)
foreach(_t IN LISTS _mathilda_family_tests)
    list(FIND _mathilda_integrate_family_extra ${_t} _extra_idx)
    if(_t MATCHES "${_mathilda_integrate_family_re}" OR NOT _extra_idx EQUAL -1)
        set_property(TEST ${_t} APPEND PROPERTY LABELS integrate-family)
    endif()
endforeach()

add_executable(ml_dist_extra_tests test_ml_dist_extra.c $<TARGET_OBJECTS:mathilda_common>)
target_include_directories(ml_dist_extra_tests PRIVATE ../src)
add_test(NAME ml_dist_extra_tests COMMAND ml_dist_extra_tests)
