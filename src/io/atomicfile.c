/* atomicfile.c -- see atomicfile.h. */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L          /* stat, chmod, access, realpath */
#endif
#if !defined(_WIN32) && !defined(_XOPEN_SOURCE)
#define _XOPEN_SOURCE 700                /* realpath on glibc */
#endif

#include "atomicfile.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>                          /* _access */
#else
#include <unistd.h>                      /* access */
#endif

#include "mtime.h"                       /* mth_mono_seconds */

static bool target_writable(const char* path)
{
#ifdef _WIN32
    return _access(path, 2) == 0;
#else
    return access(path, W_OK) == 0;
#endif
}

static char* temp_beside(const char* target)
{
    static unsigned long seq = 0;
    const char* base = target;
    const char* s;
    const char* dot;
    size_t stem, n = strlen(target);
    char* t = (char*)malloc(n + 64);
    unsigned long tag = (unsigned long)(mth_mono_seconds() * 1e6) ^ ((unsigned long)(uintptr_t)t >> 4);
    if (!t) return NULL;
    for (s = target; *s; s++) if (*s == '/' || *s == '\\') base = s + 1;
    dot = strrchr(base, '.');
    stem = dot && dot != base ? (size_t)(dot - target) : n;
    /* keep the extension: some writers read it (classic vs netCDF-4, ...) */
    memcpy(t, target, stem);
    snprintf(t + stem, n + 64 - stem, ".~sciio%lx_%lu%s", tag & 0xffffffUL, ++seq, target + stem);
    return t;
}

AtomicStatus atomic_file_begin(AtomicFile* a, const char* path)
{
    struct stat st;
    memset(a, 0, sizeof *a);
#ifndef _WIN32
    a->target = realpath(path, NULL);      /* NULL when it does not exist yet */
#endif
    if (!a->target) {
        size_t n = strlen(path);
        a->target = (char*)malloc(n + 1);
        if (!a->target) return ATOMIC_NOMEM;
        memcpy(a->target, path, n + 1);
    }
    a->existed = stat(a->target, &st) == 0;
    if (a->existed) a->mode = (unsigned)st.st_mode & 07777u;
    if (a->existed && !target_writable(a->target)) {
        free(a->target);
        a->target = NULL;
        return ATOMIC_DENIED;
    }
    a->tmp = temp_beside(a->target);
    if (!a->tmp) {
        free(a->target);
        a->target = NULL;
        return ATOMIC_NOMEM;
    }
    return ATOMIC_OK;
}

bool atomic_file_end(AtomicFile* a, bool commit)
{
    bool ok = commit;
    if (ok) {
#ifndef _WIN32
        if (a->existed) (void)chmod(a->tmp, (mode_t)a->mode);
        ok = rename(a->tmp, a->target) == 0;
#else
        ok = (!a->existed || remove(a->target) == 0) && rename(a->tmp, a->target) == 0;
#endif
    }
    if (!ok) remove(a->tmp);
    free(a->tmp);
    free(a->target);
    memset(a, 0, sizeof *a);
    return ok;
}
