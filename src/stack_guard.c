/*
 * stack_guard.c -- the main thread's stack bounds, for mth_stack_low().
 * See stack_guard.h for the discipline this implements.
 */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE   /* pthread_getattr_np */
#endif

#include "stack_guard.h"

#include <stddef.h>

#if defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__) || defined(__linux__)
#include <pthread.h>
#endif

uintptr_t g_mth_stack_lo = 0;
uintptr_t g_mth_stack_margin = 0;

/* The reserve kept free below the last guarded frame.  It must cover the
 * deepest stretch of code that runs between two checks -- a builtin's own
 * non-recursive frames, a libc call (vsnprintf, qsort), the message emitted
 * where a walker degrades -- so it is generous: an eighth of the stack, at
 * least 256 KB and at most 1 MB.  On the default 8 MB main stack that is 1 MB,
 * and the evaluator's default $RecursionLimit of 1024 fits in the remaining
 * 7 MB with room to spare (measured: with the limit raised, f[n_] := f[n-1] + 1
 * reaches n = 4000 before the guard stops it). */
static uintptr_t margin_for(uintptr_t size) {
    uintptr_t m = size / 8;
    if (m < ((uintptr_t)256 << 10)) m = (uintptr_t)256 << 10;
    if (m > ((uintptr_t)1 << 20)) m = (uintptr_t)1 << 20;
    if (m > size / 2) m = size / 2;      /* a tiny stack: keep half usable */
    return m;
}

void mth_stack_guard_init(void) {
    if (g_mth_stack_margin) return;
    uintptr_t lo = 0, size = 0;
#if defined(_WIN32)
    /* The stack is one reservation; its AllocationBase is the lowest address
     * (the guard pages sit just above it, inside the margin). */
    MEMORY_BASIC_INFORMATION mbi;
    char here;
    if (VirtualQuery(&here, &mbi, sizeof mbi) == sizeof mbi) {
        lo = (uintptr_t)mbi.AllocationBase;
        size = (uintptr_t)&here - lo;
    }
#elif defined(__APPLE__)
    pthread_t self = pthread_self();
    uintptr_t top = (uintptr_t)pthread_get_stackaddr_np(self);
    size = (uintptr_t)pthread_get_stacksize_np(self);
    lo = top - size;
#elif defined(__linux__)
    pthread_attr_t a;
    if (pthread_getattr_np(pthread_self(), &a) == 0) {
        void* addr = NULL;
        size_t sz = 0;
        if (pthread_attr_getstack(&a, &addr, &sz) == 0) {
            lo = (uintptr_t)addr;
            size = (uintptr_t)sz;
        }
        pthread_attr_destroy(&a);
    }
#endif
    /* No bounds (another platform, or the query failed): the guard stays off
     * and every walker behaves exactly as it did unguarded. */
    if (lo == 0 || size < ((uintptr_t)64 << 10)) return;
    g_mth_stack_lo = lo;
    g_mth_stack_margin = margin_for(size);
}
