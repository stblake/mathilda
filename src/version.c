/*
 * version.c — compile-time assembly of the $Version string.
 *
 * Every component version is available as a preprocessor macro at compile
 * time, so the whole descriptive string is built by concatenating adjacent
 * string literals. Optional components are guarded by the exact build defines
 * the makefile emits (USE_MPFR, USE_FLINT, NO_ECM, USE_GRAPHICS, USE_LAPACK /
 * MATHILDA_USE_ACCELERATE, USE_UMFPACK, USE_ARPACK, USE_FFTW, USE_REGEX,
 * USE_HDF5, USE_NETCDF, USE_ECCODES, USE_SNAPPY, USE_ZSTD, USE_ZLIB,
 * NO_READLINE), so the string only ever names the
 * libraries that were actually linked. No runtime work, no generated files.
 */

#include "version.h"

#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#ifdef USE_FLINT
#include <flint/flint.h>
#endif
#ifndef NO_ECM
#include <ecm.h>
#endif
#ifdef USE_GRAPHICS
#include <raylib.h>
#endif
#ifdef USE_UMFPACK
#include <SuiteSparse_config.h>
#endif
#ifdef USE_REGEX
#include <pcre2.h>
#endif
/* The scientific array formats (src/sciio/): HDF5, netCDF, GRIB, and the
 * Parquet codecs. Each header carries a compile-time version macro except
 * snappy-c, which is named only. */
#ifdef USE_HDF5
#include <H5public.h>
#endif
#ifdef USE_NETCDF
#include <netcdf_meta.h>
#endif
#ifdef USE_ECCODES
#include <eccodes.h>
#endif
#ifdef USE_ZSTD
#include <zstd.h>
#endif
#ifdef USE_ZLIB
#include <zlib.h>
#endif

/* Two-level stringify so macro *values* (not names) get quoted. */
#define MVER_STR2(x) #x
#define MVER_STR(x)  MVER_STR2(x)

/* --- C compiler (leads the list, no separator) ------------------------- */
/* __VERSION__ alone is inconsistent across compilers: clang and Apple clang
 * expand it to a string that already begins with the vendor name ("clang ...",
 * "Apple LLVM ..."), but real GCC expands it to a bare version number like
 * "16.1.0" with no "GCC" prefix. Identify the compiler explicitly so the
 * $Version string always names it. Order matters: clang also defines __GNUC__,
 * so test __clang__ first. */
#if defined(__clang__)
#  define VER_COMPILER __VERSION__      /* already begins with "clang"/"Apple LLVM" */
#elif defined(__GNUC__)
#  define VER_COMPILER "GCC " MVER_STR(__GNUC__) "." \
                              MVER_STR(__GNUC_MINOR__) "." \
                              MVER_STR(__GNUC_PATCHLEVEL__)
#elif defined(__VERSION__)
#  define VER_COMPILER __VERSION__
#else
#  define VER_COMPILER "unknown compiler"
#endif

/* --- GMP (always present; exposes only integer version macros) --------- */
#define VER_GMP ", GMP " MVER_STR(__GNU_MP_VERSION) "." \
                         MVER_STR(__GNU_MP_VERSION_MINOR) "." \
                         MVER_STR(__GNU_MP_VERSION_PATCHLEVEL)

/* --- MPFR -------------------------------------------------------------- */
#ifdef USE_MPFR
#  define VER_MPFR ", MPFR " MPFR_VERSION_STRING
#else
#  define VER_MPFR ""
#endif

/* --- FLINT ------------------------------------------------------------- */
#ifdef USE_FLINT
#  define VER_FLINT ", FLINT " FLINT_VERSION
#else
#  define VER_FLINT ""
#endif

/* --- GMP-ECM (version macro if the header provides one) ---------------- */
#ifndef NO_ECM
#  ifdef ECM_VERSION
#    define VER_ECM ", ECM " ECM_VERSION
#  else
#    define VER_ECM ", ECM"
#  endif
#else
#  define VER_ECM ""
#endif

/* --- Raylib (graphics backend) ----------------------------------------- */
#ifdef USE_GRAPHICS
#  ifdef RAYLIB_VERSION
#    define VER_GRAPHICS ", Raylib " RAYLIB_VERSION
#  else
#    define VER_GRAPHICS ", Raylib"
#  endif
#else
#  define VER_GRAPHICS ""
#endif

/* --- Dense LA backend (no version macro; report the backend name) ------ */
#ifdef MATHILDA_USE_ACCELERATE
#  define VER_LAPACK ", Accelerate"
#elif defined(USE_LAPACK)
#  define VER_LAPACK ", LAPACK"
#else
#  define VER_LAPACK ""
#endif

/* --- SuiteSparse (UMFPACK/CHOLMOD) and ARPACK: sparse linear algebra ---- */
#if defined(USE_UMFPACK) && defined(SUITESPARSE_MAIN_VERSION) && defined(SUITESPARSE_SUB_VERSION)
#  define VER_SUITESPARSE ", SuiteSparse " MVER_STR(SUITESPARSE_MAIN_VERSION) "." MVER_STR(SUITESPARSE_SUB_VERSION)
#elif defined(USE_UMFPACK)
#  define VER_SUITESPARSE ", SuiteSparse"
#else
#  define VER_SUITESPARSE ""
#endif
#ifdef USE_ARPACK
#  define VER_ARPACK ", ARPACK"
#else
#  define VER_ARPACK ""
#endif

/* --- FFTW (fftw3.h has no compile-time version macro; report the name) -- */
#ifdef USE_FFTW
#  define VER_FFTW ", FFTW"
#else
#  define VER_FFTW ""
#endif

/* --- PCRE2 (RegularExpression) ----------------------------------------- */
#if defined(USE_REGEX) && defined(PCRE2_MAJOR) && defined(PCRE2_MINOR)
#  define VER_PCRE2 ", PCRE2 " MVER_STR(PCRE2_MAJOR) "." MVER_STR(PCRE2_MINOR)
#elif defined(USE_REGEX)
#  define VER_PCRE2 ", PCRE2"
#else
#  define VER_PCRE2 ""
#endif

/* --- GNU Readline (no portable compile-time version macro; report name) */
/* --- scientific array formats (src/sciio/) --------------------------- */
#ifdef USE_HDF5
#  define VER_HDF5 ", HDF5 " MVER_STR(H5_VERS_MAJOR) "." MVER_STR(H5_VERS_MINOR) "." MVER_STR(H5_VERS_RELEASE)
#else
#  define VER_HDF5 ""
#endif
#ifdef USE_NETCDF
#  if defined(NC_VERSION)
#    define VER_NETCDF ", netCDF " NC_VERSION
#  else
#    define VER_NETCDF ", netCDF"
#  endif
#else
#  define VER_NETCDF ""
#endif
#ifdef USE_ECCODES
#  if defined(ECCODES_VERSION_STR)
#    define VER_ECCODES ", ecCodes " ECCODES_VERSION_STR
#  else
#    define VER_ECCODES ", ecCodes"
#  endif
#else
#  define VER_ECCODES ""
#endif
#ifdef USE_SNAPPY
#  define VER_SNAPPY ", snappy"
#else
#  define VER_SNAPPY ""
#endif
#ifdef USE_ZSTD
#  define VER_ZSTD ", zstd " ZSTD_VERSION_STRING
#else
#  define VER_ZSTD ""
#endif
#ifdef USE_ZLIB
#  define VER_ZLIB ", zlib " ZLIB_VERSION
#else
#  define VER_ZLIB ""
#endif

#ifndef NO_READLINE
#  define VER_READLINE ", Readline"
#else
#  define VER_READLINE ""
#endif

static const char kVersionString[] =
    "Mathilda " MATHILDA_VERSION_STRING " ("
    VER_COMPILER
    VER_GMP
    VER_MPFR
    VER_FLINT
    VER_ECM
    VER_GRAPHICS
    VER_LAPACK
    VER_SUITESPARSE
    VER_ARPACK
    VER_FFTW
    VER_PCRE2
    VER_HDF5
    VER_NETCDF
    VER_ECCODES
    VER_SNAPPY
    VER_ZSTD
    VER_ZLIB
    VER_READLINE
    ")";

const char* mathilda_version(void) {
    return kVersionString;
}
