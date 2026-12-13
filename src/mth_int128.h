/*
 * mth_int128.h -- the one place Mathilda names a 128-bit integer type.
 *
 * `__int128` is a compiler extension, not C99: GCC and Clang provide it on
 * 64-bit targets (and advertise it with __SIZEOF_INT128__), but a 32-bit
 * target or another compiler does not, and `-pedantic` warns on every bare use.
 * Code that wants a 128-bit intermediate includes this header and uses
 * mth_i128 / mth_u128 only inside `#if MTH_HAVE_INT128`, with a portable path
 * (checked int64 or GMP arithmetic, or a decline to a slower method that does
 * not need the wide type) in the `#else`.  The typedefs carry __extension__ so
 * a -pedantic build stays quiet.
 *
 * Arithmetic that only needs "did this int64 operation overflow?" should not
 * use a 128-bit type at all: checked_int.h's ci_*_i64 helpers are portable.
 * tools/check_c99_portability.py flags a bare __int128 outside this header.
 */
#ifndef MTH_INT128_H
#define MTH_INT128_H

#if defined(__SIZEOF_INT128__)
#define MTH_HAVE_INT128 1
__extension__ typedef __int128 mth_i128;
__extension__ typedef unsigned __int128 mth_u128;
#else
#define MTH_HAVE_INT128 0
#endif

#endif /* MTH_INT128_H */
