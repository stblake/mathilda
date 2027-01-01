

#pragma once
#include <stdio.h>
#include "ndarray.h"
#include "pack.h"   /* is_packed_list / ndarray_to_nested_list */
#include <assert.h>
#include <string.h>
#include <unistd.h>
#include <signal.h>
#include <stdlib.h>
#include <fcntl.h>

extern struct Expr* parse_expression(const char*);
extern struct Expr* evaluate(struct Expr*);
extern char* expr_to_string(struct Expr*);
extern char* expr_to_string_fullform(struct Expr*);
extern void expr_free(struct Expr*);

/* The reader the input helpers below (assert_eval_eq, assert_eval_leak_free,
 * ...) parse a test's input with. A suite that tests typed-input behaviour --
 * Notation declarations are honoured only by user-facing readers -- defines
 * TEST_PARSE to its own reader before including this header. */
#ifndef TEST_PARSE
#define TEST_PARSE parse_expression
#endif

/* Load the src/internal/init.m bootstrap (deriv.m rules, CRC integral tables) the
 * way the REPL / -file mode does, so DSolve / Integrate tests exercise the same
 * environment as production.  Without it the suite tests a non-production DSolve
 * (which, e.g., took a different, working path where init.m makes it hang — the
 * Lagrange/NthAlgebraic case).  chdir's to the repo root so Get[] resolves. */
static inline void test_load_init_m(void) {
    const char* ups[] = { ".", "..", "../..", "../../..", "../../../..", NULL };
    for (int i = 0; ups[i]; i++) {
        char path[256];
        snprintf(path, sizeof(path), "%s/src/internal/init.m", ups[i]);
        if (access(path, F_OK) == 0) { (void)!chdir(ups[i]); break; }
    }
    struct Expr* c = parse_expression("Get[\"src/internal/init.m\"]");
    if (c) { struct Expr* r = evaluate(c); expr_free(c); if (r) expr_free(r); }
}

/* Mute Mathilda's messages for the rest of the run, the way a Quiet around
 * everything would: for a test whose calls emit expected diagnostics. Stderr
 * itself stays open, so every FAIL line still shows -- pointing stderr at
 * /dev/null, as these tests used to, hid the failures along with the noise.
 * A Check[] inside still sees its messages, and they still count as fired.
 * Idempotent. */
void mth_msg_suppress_push(void);
static inline void test_mute_messages(void) {
    static int muted = 0;
    if (!muted) { mth_msg_suppress_push(); muted = 1; }
}

/* Point stderr (fd 2) at `path`, truncated, until test_stderr_restore; for a
 * test that reads back the messages a call printed. Returns the saved
 * descriptor, or -1 with stderr untouched. The swap is at the descriptor, so
 * the stderr FILE stays valid whatever happens -- and restoring by dup2, not
 * by reopening /dev/tty, keeps stderr working without a terminal: under CI or
 * a pipe that reopen fails, and every later FAIL line was silently lost. */
static inline int test_stderr_redirect(const char* path) {
    fflush(stderr);
    int saved = dup(STDERR_FILENO);
    if (saved < 0) return -1;
    int fd = open(path, O_RDWR | O_CREAT | O_TRUNC, 0644);
    if (fd < 0 || dup2(fd, STDERR_FILENO) < 0) {
        if (fd >= 0) close(fd);
        close(saved);
        return -1;
    }
    close(fd);
    return saved;
}

/* Undo test_stderr_redirect (a no-op for -1). */
static inline void test_stderr_restore(int saved) {
    if (saved < 0) return;
    fflush(stderr);
    dup2(saved, STDERR_FILENO);
    close(saved);
}

static inline void assert_eval_eq(const char* input, const char* expected, int is_fullform) {
    struct Expr* parsed = TEST_PARSE(input);
    if (!parsed) { fprintf(stderr, "FAIL: does not parse: %s\n", input); abort(); }
    struct Expr* evaluated = evaluate(parsed);
    expr_free(parsed);
    char* str = is_fullform ? expr_to_string_fullform(evaluated) : expr_to_string(evaluated);
    if (strcmp(str, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  Expected: %s\n  Actual:   %s\n", input, expected, str);
        abort();   /* not assert(): -DNDEBUG would make a failed check pass */
    }
    free(str);
    expr_free(evaluated);
}

/* Net bytes of heap the evaluator still holds after `reps` evaluations of
 * `input`, each result freed: the leak tripwire.  It reads the allocation
 * ledger MemoryConstrained keeps (src/memacct.h), which counts every Expr node,
 * args array and variable-size block while a memory frame is open, so a leaked
 * node shows up as a nonzero delta in a release build, without valgrind or
 * leaks(1).  One untimed warm-up run first fills the lazy caches (installed
 * helper definitions, memo tables, interned symbols), which are not leaks.
 * Each evaluation is its own input line, as at the REPL: $MessageList, which
 * lists the messages of the current line, is emptied first, or a message the
 * input prints would read as a leak. */
extern int64_t g_mth_mem_live;
#ifdef USE_FLINT
/* FLINT keeps the GMP integers of freed fmpz values in a per-thread pool and
 * hands them out again, so a pooled integer that a later call reallocates to
 * more limbs grows the ledger once (8-16 bytes) and stays there: a cache
 * high-water mark, not a leak (Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}]
 * read 8 bytes through Simplify's Factor over an extension, ff_gcd_modular's
 * CRT).  The pool is emptied before the frame opens and again before the
 * delta is read, so each pooled integer is charged and released inside it. */
void flint_cleanup(void);
#  define TEST_FLINT_POOL_RESET() flint_cleanup()
#else
#  define TEST_FLINT_POOL_RESET() ((void)0)
#endif
int  mc_frame_push(int64_t budget);
void cf_unwind_to(int depth);
void mth_message_list_reset(void);
static inline int64_t test_eval_live_delta(const char* input, int reps) {
    mth_message_list_reset();
    struct Expr* p = TEST_PARSE(input);
    expr_free(evaluate(p));
    expr_free(p);
    mth_message_list_reset();
    TEST_FLINT_POOL_RESET();
    int depth = mc_frame_push((int64_t)1 << 50);   /* a budget no test reaches */
    int64_t before = g_mth_mem_live;
    for (int i = 0; i < reps; i++) {
        mth_message_list_reset();
        p = TEST_PARSE(input);
        expr_free(evaluate(p));
        expr_free(p);
    }
    mth_message_list_reset();
    TEST_FLINT_POOL_RESET();
    int64_t delta = g_mth_mem_live - before;
    cf_unwind_to(depth);
    return delta;
}

/* assert_symbols_stable(input, reps): `reps` evaluations of `input`, each its
 * own statement, intern no symbol that outlives them.  For a method whose
 * bounded caches make the byte count of assert_eval_leak_free churn, this
 * still catches the per-call symbol-table growth that caches cannot explain. */
static inline void assert_symbols_stable(const char* input, int reps) {
    struct Expr* p = TEST_PARSE(input);
    expr_free(evaluate(p));
    expr_free(p);
    struct Expr* q = parse_expression("Length[Names[\"*`*\"]] + Length[Names[\"*\"]]");
    struct Expr* n0 = evaluate(q);
    for (int i = 0; i < reps; i++) {
        p = TEST_PARSE(input);
        expr_free(evaluate(p));
        expr_free(p);
    }
    struct Expr* n1 = evaluate(q);
    expr_free(q);
    if (!expr_eq(n0, n1)) {
        char* a = expr_to_string(n0); char* b = expr_to_string(n1);
        fprintf(stderr, "FAIL: %s interns symbols: %s -> %s over %d evaluations\n", input, a, b, reps);
        abort();
    }
    expr_free(n0); expr_free(n1);
}

/* assert_temporaries_stable(input, reps): like assert_symbols_stable, but
 * counting only Module / Unique temporaries (name$NNN).  For an input whose
 * internal probes run under CPU budgets: how far each call gets varies from run
 * to run, so a later call can reach a stage an earlier one timed out before and
 * install its package lazily (GRTable`*, BuildTower, ...) -- a one-time,
 * bounded set of new symbols, not a leak, which made the plain count fail at
 * random under load (hrep_tests, Linux CI, 2026-12-08).  A leak is per-call
 * temporaries that are never reclaimed; those are what this counts. */
static inline void assert_temporaries_stable(const char* input, int reps) {
    struct Expr* p = TEST_PARSE(input);
    expr_free(evaluate(p));
    expr_free(p);
    struct Expr* q = parse_expression(
        "Length[Select[Join[Names[\"*`*\"], Names[\"*\"]], "
        "StringMatchQ[#, RegularExpression[\".*\\\\$[0-9]+\"]] &]]");
    struct Expr* n0 = evaluate(q);
    for (int i = 0; i < reps; i++) {
        p = TEST_PARSE(input);
        expr_free(evaluate(p));
        expr_free(p);
    }
    struct Expr* n1 = evaluate(q);
    expr_free(q);
    if (!expr_eq(n0, n1)) {
        char* a = expr_to_string(n0); char* b = expr_to_string(n1);
        fprintf(stderr, "FAIL: %s leaks temporaries: %s -> %s over %d evaluations\n", input, a, b, reps);
        abort();
    }
    expr_free(n0); expr_free(n1);
}

/* assert_eval_leak_free(input): repeated evaluation of `input` holds no memory. */
static inline void assert_eval_leak_free(const char* input) {
    int64_t d = test_eval_live_delta(input, 4);
    if (d != 0) {
        /* Still a failure, but say which kind: a second window of 4
         * evaluations tells a per-call leak (nonzero again) from a one-time
         * change of state that landed inside the first window (0 now).  The
         * aborts of integrate_symmetry_tests under heavy load (3 in the week of
         * 2026-12-07, never reproduced at load <= 6 in 160 runs) carried no
         * such detail. */
        int64_t d2 = test_eval_live_delta(input, 4);
        fprintf(stderr, "FAIL: %s leaks %lld bytes over 4 evaluations"
                        " (a second window of 4: %lld bytes -- %s)\n",
                input, (long long)d, (long long)d2,
                d2 != 0 ? "a leak per evaluation" : "a one-time change of state in the first window");
        abort();
    }
}

/* Like assert_eval_eq but only requires that the printed result *starts
 * with* the expected prefix. Useful for arbitrary-precision outputs whose
 * low-order digits depend on exact bit-level rounding. */
static inline void assert_eval_startswith(const char* input, const char* prefix) {
    struct Expr* parsed = TEST_PARSE(input);
    if (!parsed) { fprintf(stderr, "FAIL: does not parse: %s\n", input); abort(); }
    struct Expr* evaluated = evaluate(parsed);
    expr_free(parsed);
    char* str = expr_to_string(evaluated);
    size_t plen = strlen(prefix);
    int ok = (strncmp(str, prefix, plen) == 0);
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n  Expected prefix: %s\n  Actual:          %s\n",
                input, prefix, str);
        abort();
    }
    free(str);
    expr_free(evaluated);
}

#define TEST(name) printf("Running test: %s\n", #name); name()

/* IMPORTANT: do NOT use the libc <assert.h> assert() here.  CMake
 * builds with CMAKE_BUILD_TYPE=Release pass -DNDEBUG, which silently
 * compiles every assert() to (void)0.  We need test failures to abort
 * the binary unconditionally so CTest sees the non-zero exit code. */
/* Normalise a result to an ORDINARY List so a test can walk data.function.args.
 *
 * A packed list is an EXPR_NDARRAY with no args[] array, and it is a List by
 * every language-level measure (`Head` is List, `ListQ` is True) -- so a C test
 * that asserts `type == EXPR_FUNCTION` is asserting a storage decision, not a
 * value. That decision moves: PACK_MIN_ELEMENTS went from 250 to 4 on
 * 2026-08-02 and five test files began failing on results that had simply
 * started packing, none of which had changed value. Consumes `r` and returns a
 * List the caller owns; a non-packed argument is returned unchanged. */
static inline Expr* test_delist(Expr* r) {
    if (!r) return r;
    if (is_packed_list(r)) {
        Expr* out = ndarray_to_nested_list(r);
        expr_free(r);
        return out;
    }
    /* a List (Rule, Association) may hold packed arrays since D3 was lifted
     * (docs/design/packed_arrays.md): {q, r} keeps q and r buffers. A test
     * that walks the raw tree wants them materialised too. */
    if (expr_has_packed_below(r)) {
        Expr* out = pack_materialize_nested(r);
        expr_free(r);
        return out;
    }
    return r;
}

#define ASSERT(cond) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL: assertion failed: %s\n    at %s:%d\n", \
                #cond, __FILE__, __LINE__); \
        exit(1); \
    } \
} while(0)

#define ASSERT_STR_EQ(a, b) do { \
    const char* _a_ = (a); \
    const char* _b_ = (b); \
    if (strcmp(_a_, _b_) != 0) { \
        fprintf(stderr, "FAIL: ASSERT_STR_EQ\n  expected: %s\n  actual:   %s\n" \
                        "    at %s:%d\n", \
                _b_, _a_, __FILE__, __LINE__); \
        exit(1); \
    } \
} while(0)

#define ASSERT_MSG(cond, fmt, ...) do { \
    if (!(cond)) { \
        fprintf(stderr, "Assertion failed: " fmt "\n", ##__VA_ARGS__); \
        fprintf(stderr, "    at %s:%d\n", __FILE__, __LINE__); \
        exit(1); \
    } \
} while(0)

#ifdef __GNUC__
/* The hang guard ends in abort(), not in SIGALRM's default action, which leaves
 * no core: CI prints a backtrace from every core, so a hang too rare to
 * reproduce (trager_adversarial_r6_d03, once in ~3000 runs) names its place.
 * Only in the suite's own process: the corpus drivers fork a child per record,
 * and "killed by SIGALRM" is how they recognise a timeout. */
static pid_t test_hang_guard_pid;
static void test_hang_guard(int sig) {
    static const char msg[] = "\nhang guard: the suite outran its alarm(); aborting for a backtrace\n";
    if (getpid() != test_hang_guard_pid) {
        signal(sig, SIG_DFL);
        raise(sig);          /* delivered when this handler returns */
        return;
    }
    (void)!write(2, msg, sizeof msg - 1);
    abort();
}
__attribute__((constructor))
static void set_timeout() {
    /* Line-buffer stdout: under ctest stdout is a pipe (block-buffered), and a
     * suite killed by SIGALRM loses the buffer -- the log then cannot name the
     * test that was running (dsolve_tests on CI, 2026-11-10). */
    setvbuf(stdout, NULL, _IOLBF, 0);
    test_hang_guard_pid = getpid();
    signal(SIGALRM, test_hang_guard);
    /* 300 s, not 120: on a loaded CI runner two dozen suites took 70-130 s
     * (nint_multi 79 -> 121 s with no code change), so a 120 s guard turned
     * load into failures.  The guard is for hangs, and ctest's own timeout
     * (900 s) sits above it; a suite that wants less sets its own alarm(). */
    alarm(300);
}
/* The double a printed machine real stands for. Mathilda prints exponents in
 * the input syntax, 2.22045*^-16 (numeric-tower review C9a), which strtod
 * stops reading at the '*'; this reads it as 2.22045e-16. */
static inline double test_parse_printed_real(const char* s) {
    char buf[128];
    size_t k = 0;
    for (const char* p = s; *p && k + 1 < sizeof buf; p++) {
        if (p[0] == '*' && p[1] == '^') { buf[k++] = 'e'; p++; continue; }
        buf[k++] = *p;
    }
    buf[k] = '\0';
    return strtod(buf, NULL);
}

#endif

