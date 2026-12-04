/* Unit tests for compiling user definitions on use (src/compile/jit.c) and the
 * compiler features it relies on (List construction, destructuring, local type
 * inference, list-index Part assignment).
 *
 * The JIT must be invisible: every case evaluates an expression with
 * auto-compilation OFF, then three times with it ON (the second call compiles,
 * the third runs the compiled body), and requires all four results SameQ.  The
 * cases are chosen so the compiled path either answers or must decline:
 * overflow, a failed Part, a local read before it is assigned, a global that
 * changes value or type, an inlined function that is redefined. */

#include "test_utils.h"
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "compile/autocompile.h"
#include <stdio.h>
#include <string.h>

static int failures = 0;

static Expr* ev(const char* s) {
    Expr* p = parse_expression(s);
    Expr* r = evaluate(p);
    expr_free(p);
    return r;
}

static void run(const char* s) { expr_free(ev(s)); }

static bool is_true(const char* s) {
    Expr* r = ev(s);
    bool ok = r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    expr_free(r);
    return ok;
}

/* expr gives the same value with the JIT off and on (three calls). */
static void same(const char* name, const char* expr) {
    char buf[8192];
    autocompile_set_enabled(false);
    snprintf(buf, sizeof buf, "jref = (%s)", expr);
    run(buf);
    autocompile_set_enabled(true);
    for (int i = 1; i <= 3; i++) {
        snprintf(buf, sizeof buf, "jgot%d = (%s)", i, expr);
        run(buf);
    }
    if (!is_true("jref === jgot1 === jgot2 === jgot3")) {
        Expr* a = ev("jref"); Expr* b = ev("jgot3");
        char* sa = expr_to_string(a); char* sb = expr_to_string(b);
        printf("FAIL: %s\n  off: %.300s\n  on:  %.300s\n", name, sa, sb);
        free(sa); free(sb); expr_free(a); expr_free(b);
        failures++;
    } else {
        printf("ok:   %s\n", name);
    }
}

static long jit_runs(void) {
    Expr* r = ev("\"Runs\" /. Internal`JitStats[]");
    long v = r->type == EXPR_INTEGER ? (long)r->data.integer : -1;
    expr_free(r);
    return v;
}

static void test_sha_like(void) {
    run("jM = 2^32; jK = Table[Mod[i 2654435761, 2^32], {i, 64}];"
        "jrotr[x_, n_] := BitOr[BitShiftRight[x, n], BitAnd[BitShiftLeft[x, 32 - n], jM - 1]];"
        "jcomp[h_, blk_] := Module[{w = Join[FromDigits[#, 256] & /@ Partition[blk, 4], ConstantArray[0, 48]],"
        "    a, b, c, d, e, f, g, hh, s0, t1},"
        "  Do[s0 = BitXor[jrotr[w[[t - 15]], 7], jrotr[w[[t - 15]], 18], BitShiftRight[w[[t - 15]], 3]];"
        "     w[[t]] = Mod[w[[t - 16]] + s0 + w[[t - 7]], jM], {t, 17, 64}];"
        "  {a, b, c, d, e, f, g, hh} = h;"
        "  Do[t1 = Mod[hh + BitXor[jrotr[e, 6], jrotr[e, 11]] + BitAnd[e, f] + jK[[t]] + w[[t]], jM];"
        "     hh = g; g = f; f = e; e = Mod[d + t1, jM]; d = c; c = b; b = a; a = t1, {t, 1, 64}];"
        "  Mod[h + {a, b, c, d, e, f, g, hh}, jM]];"
        "jh0 = Range[8] 1000003; jblk = Mod[Range[64] 37, 256];");
    long before = jit_runs();
    same("SHA-like compression (inlining, globals, hoisted initialiser)", "jcomp[jh0, jblk]");
    same("SHA-like, folded over blocks", "Fold[jcomp, jh0, Partition[Mod[Range[256] 91, 256], 64]]");
    if (jit_runs() <= before) { printf("FAIL: the SHA-like body never ran compiled\n"); failures++; }
    else printf("ok:   the SHA-like body ran compiled\n");
}

static void test_destructuring_pattern(void) {
    run("jq[s_, {i_, j_, k_, l_}] := Module[{a = s[[i]], b = s[[j]], c = s[[k]], d = s[[l]], r = s},"
        "  a = Mod[a + b, 2^32]; d = BitXor[d, a]; c = Mod[c + d, 2^32]; b = BitXor[b, c];"
        "  r[[{i, j, k, l}]] = {a, b, c, d}; r];"
        "jrounds = {{1, 5, 9, 13}, {2, 6, 10, 14}, {1, 6, 11, 16}, {4, 5, 10, 15}};");
    same("pattern {i_, j_, k_, l_}", "Nest[Fold[jq, #, jrounds] &, Range[16] 7919, 10]");
    /* a list of another length does not match the pattern at all */
    same("pattern length mismatch", "jq[Range[16], {1, 2, 3}]");
    /* a repeated index keeps the last value, as in the interpreter */
    run("jdup[s_, i_] := Module[{r = s}, r[[{i, i}]] = {10, 20}; r];");
    same("repeated list index", "jdup[Range[5], 2]");
}

static void test_declines(void) {
    test_mute_messages();
    /* int64 overflow: the interpreter's bignum */
    run("jpow[x_] := Module[{s = x}, Do[s = s x, {12}]; s];");
    same("overflow to a bignum", "{jpow[3], jpow[2^20], jpow[3]}");
    /* a Part out of range: the interpreter's message and unevaluated Part */
    run("jpart[v_, i_] := v[[i]] + 1;");
    same("Part out of range", "{jpart[{1, 2, 3}, 2], jpart[{1, 2, 3}, 7], jpart[{1, 2, 3}, 3]}");
    /* a local that may be read before it is assigned stays the bare local */
    run("jrb[x_] := Module[{s}, If[x > 0, s = x]; s];");
    same("read before assignment", "Head /@ {jrb[2], jrb[-1], jrb[3]}");
    /* an Integer assigned to a local that also takes a Real: the interpreter
     * holds both kinds, so the body must not compile to one */
    run("jmix[x_] := Module[{s}, s = x; If[x > 2, s = 1.5]; s];");
    same("mixed local types", "{jmix[1], jmix[3], jmix[1], jmix[3]}");
}

static void test_invalidation(void) {
    /* a global's value is read at every call */
    run("jc0 = 5; jk[x_] := x + 2 jc0;");
    same("global value", "jk[1]");
    run("jc0 = 7;");
    same("global value changed", "jk[1]");
    run("jc0 = 2.5;");
    same("global changed type", "jk[1]");
    /* an inlined function redefined */
    run("jr1[x_] := x + 1; jk2[x_] := jr1[x] 2;");
    same("inlined callee", "jk2[3]");
    run("jr1[x_] := x + 10;");
    same("inlined callee redefined", "jk2[3]");
    run("jr1[x_] := x + 100; jr1[0] = -1;");
    same("inlined callee gains a second rule", "{jk2[3], jk2[0]}");
    /* the function itself redefined */
    run("jself[x_] := x^2;");
    same("own definition", "jself[4]");
    run("jself[x_] := x^3;");
    same("own definition redefined", "jself[4]");
}

static void test_trace(void) {
    run("jtr[x_] := Mod[x x + 1, 97]; jtr[3]; jtr[3];");
    if (!is_true("MemberQ[Trace[jtr[5]], HoldForm[5 5], Infinity]")) {
        printf("FAIL: Trace does not show the interpreted body\n"); failures++;
    } else printf("ok:   Trace sees the interpreted body\n");
}

static void test_leaks(void) {
    /* compile every entry first: the cache is not a leak */
    for (int i = 0; i < 3; i++)
        run("{jcomp[jh0, jblk], Nest[Fold[jq, #, jrounds] &, Range[16], 3], jpow[3], jk[2]}");
    int64_t d = test_eval_live_delta("{jcomp[jh0, jblk], Nest[Fold[jq, #, jrounds] &, Range[16], 3], jpow[3], jk[2]}", 4);
    if (d != 0) { printf("FAIL: JIT calls leak %lld bytes\n", (long long)d); failures++; }
    else printf("ok:   no leak\n");
}

int main(void) {
    symtab_init();
    core_init();
    test_sha_like();
    test_destructuring_pattern();
    test_declines();
    test_invalidation();
    test_trace();
    test_leaks();
    if (failures) { printf("%d JIT test(s) FAILED.\n", failures); return 1; }
    printf("All JIT tests passed!\n");
    return 0;
}
