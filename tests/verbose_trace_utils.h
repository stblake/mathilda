/* verbose_trace_utils.h
 *
 * Shared by the suites of the integration methods' stage traces
 * (src/internal/algebraic/MethodVerbose.m: Bertrand`, GeneralisedGoursat`,
 * GeneralisedGunther`, ParallelMixed`$VerboseLevel).  A trace is Print output
 * on stdout, so each check captures fd 1 in a temporary file around one
 * evaluation and looks for (or excludes) substrings of it.  Include after
 * trager_test_utils.h (tr_eval, tr_assertions), and define _POSIX_C_SOURCE
 * before every include of the suite (dup, dup2, fileno).
 */
#ifndef VERBOSE_TRACE_UTILS_H
#define VERBOSE_TRACE_UTILS_H

#include <unistd.h>
#include <time.h>

/* Evaluate `input` with stdout captured; returns the captured text (caller
 * frees).  The printed value of the evaluation itself is discarded. */
static char* vt_capture(const char* input) {
    fflush(stdout);
    int saved = dup(1);
    FILE* tf = tmpfile();
    if (saved < 0 || !tf) {
        fprintf(stderr, "FAIL: cannot capture stdout\n");
        exit(1);
    }
    dup2(fileno(tf), 1);
    char* r = tr_eval(input);
    free(r);
    fflush(stdout);
    dup2(saved, 1);
    close(saved);
    long sz = ftell(tf);
    if (sz < 0) sz = 0;
    rewind(tf);
    char* buf = (char*)malloc((size_t)sz + 1);
    size_t n = fread(buf, 1, (size_t)sz, tf);
    buf[n] = '\0';
    fclose(tf);
    return buf;
}

/* The trace of `input` contains every string of `needles` (NULL-terminated)
 * and none of `absent` (NULL-terminated, may be empty); with no needles and no
 * absent strings it must be empty. */
static void vt_check(const char* input, const char* const* needles, const char* const* absent,
                     const char* file, int line) {
    char* out = vt_capture(input);
    tr_assertions++;
    if (!needles[0] && !absent[0] && out[0] != '\0') {
        fprintf(stderr, "FAIL %s:%d\n  input: %s\n  expected no output, got:\n%s\n", file, line, input, out);
        exit(1);
    }
    for (int i = 0; needles[i]; i++) {
        if (!strstr(out, needles[i])) {
            fprintf(stderr, "FAIL %s:%d\n  input: %s\n  missing in the trace: %s\n  trace:\n%s\n",
                    file, line, input, needles[i], out);
            exit(1);
        }
    }
    for (int i = 0; absent[i]; i++) {
        if (strstr(out, absent[i])) {
            fprintf(stderr, "FAIL %s:%d\n  input: %s\n  unexpected in the trace: %s\n  trace:\n%s\n",
                    file, line, input, absent[i], out);
            exit(1);
        }
    }
    free(out);
}

/* The number of occurrences of `needle` in the trace of `input` is `count`. */
static void vt_count(const char* input, const char* needle, int count, const char* file, int line) {
    char* out = vt_capture(input);
    int k = 0;
    for (const char* p = strstr(out, needle); p; p = strstr(p + 1, needle)) k++;
    tr_assertions++;
    if (k != count) {
        fprintf(stderr, "FAIL %s:%d\n  input: %s\n  \"%s\" occurs %d times, expected %d\n  trace:\n%s\n",
                file, line, input, needle, k, count, out);
        exit(1);
    }
    free(out);
}

#define TRACE_HAS(in, ...) do { static const char* const nd_[] = {__VA_ARGS__, NULL}; \
    static const char* const ab_[] = {NULL}; vt_check((in), nd_, ab_, __FILE__, __LINE__); } while (0)
#define TRACE_LACKS(in, ...) do { static const char* const nd_[] = {NULL}; \
    static const char* const ab_[] = {__VA_ARGS__, NULL}; vt_check((in), nd_, ab_, __FILE__, __LINE__); } while (0)
#define TRACE_EMPTY(in) do { static const char* const nd_[] = {NULL}; \
    static const char* const ab_[] = {NULL}; vt_check((in), nd_, ab_, __FILE__, __LINE__); } while (0)
#define TRACE_COUNT(in, needle, n) vt_count((in), (needle), (n), __FILE__, __LINE__)

#define VT_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-30s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

#endif
