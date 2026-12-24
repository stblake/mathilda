/* test_interp_fastpath.c -- the InterpolatingFunction machine fast path
 * (issue #205).
 *
 * `Plot[x[t] /. sol, ...]` of an NDSolve solution rebuilt the interpolation
 * grid at every sample: the parsed table was memoised for ONE table, and the
 * rule list of a system holds one interpolant per unknown, so evaluating it
 * alternated between them and every point missed.  The fix keeps the parsed
 * table per table (a multi-entry cache keyed on identity), turns a 1-D
 * scalar-valued table into its piecewise polynomial once, evaluates it with no
 * Expr per point, packs NDSolve's {{t}, y, y', ...} tables, and lowers an
 * applied interpolant in Compile[].
 *
 * Coverage:
 *   - values and derivatives against the outputs of the implementation BEFORE
 *     the change (interp_fastpath_ref.h), to 1e-13 relative: NDSolve solutions
 *     (Hermite, K = 3 supplied derivatives), every Interpolation method and
 *     order, periodic, supplied derivatives, 2-D, vector-valued, exact data;
 *   - extrapolation: the same values and the same dmval message as before;
 *   - surface bit-equality: scalar Map == packed List == NDArray == Compile[]
 *     scalar == Compile[] rank-1, for every 1-D form and its derivatives;
 *   - CompileDiagnostics: Compiled -> True at scalar and rank-1 shapes, and a
 *     compiled out-of-domain call still emits the message;
 *   - Plot of an interpolant samples the same points with the same values;
 *   - NDSolve's table is packed (the object is ~14x smaller);
 *   - per-point cost does not grow with the table size when interpolants
 *     alternate (a ratio, so it holds under load).
 */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <ctype.h>
#include <math.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include "interp_fastpath_ref.h"

/* Evaluate `src` and return its FullForm (caller frees), or NULL. */
static char* eval_ff(const char* src) {
    Expr* e = parse_expression(src);
    if (!e) return NULL;
    Expr* r = evaluate(e);
    char* s = expr_to_string_fullform(r);
    expr_free(r);
    expr_free(e);
    return s;
}

/* The full-precision FullForm of `src`'s value, as the REPL prints it:
 * ToString[FullForm[...]] (expr_to_string_fullform rounds machine reals to six
 * digits).  Caller frees. */
static char* eval_full(const char* src) {
    size_t L = strlen(src) + 32;
    char* w = malloc(L);
    snprintf(w, L, "ToString[FullForm[%s]]", src);
    Expr* e = parse_expression(w);
    free(w);
    if (!e) return NULL;
    Expr* r = evaluate(e);
    char* s = NULL;
    if (r && r->type == EXPR_STRING) {
        size_t n = strlen(r->data.string);
        s = malloc(n + 1);
        if (s) memcpy(s, r->data.string, n + 1);
    }
    expr_free(r);
    expr_free(e);
    return s;
}

static void eval_quiet(const char* src) {
    char* s = eval_ff(src);
    free(s);
}

/* Does `src` evaluate to True? */
static void check_true(const char* src) {
    char* s = eval_ff(src);
    if (!s || strcmp(s, "True") != 0) {
        printf("FAIL (not True): %s -> %s\n", src, s ? s : "(null)");
        ASSERT(0);
    } else {
        printf("PASS: %s\n", src);
    }
    free(s);
}

/* Read one number at *p (a FullForm Real/Integer, with an optional *^exp). */
static bool read_num(const char** p, double* out) {
    const char* s = *p;
    char* end;
    if (!(isdigit((unsigned char)*s) || ((*s == '-' || *s == '.') && (isdigit((unsigned char)s[1]) || s[1] == '.'))))
        return false;
    double v = strtod(s, &end);
    if (end == s) return false;
    if (end[0] == '*' && end[1] == '^') {
        char* e2;
        long ex = strtol(end + 2, &e2, 10);
        v *= pow(10.0, (double)ex);
        end = e2;
    }
    *out = v;
    *p = end;
    return true;
}

/* Same FullForm shape, every number within `tol` relative (absolute below 1). */
static bool ff_close(const char* a, const char* b, double tol, double* worst) {
    *worst = 0.0;
    while (*a || *b) {
        double x, y;
        const char* pa = a; const char* pb = b;
        bool na = read_num(&pa, &x), nb = read_num(&pb, &y);
        if (na != nb) return false;
        if (na) {
            double scale = fmax(1.0, fmax(fabs(x), fabs(y)));
            double rel = fabs(x - y) / scale;
            if (!(rel <= tol) && !(x == y)) { *worst = rel; return false; }
            if (rel > *worst) *worst = rel;
            a = pa; b = pb;
            continue;
        }
        if (*a != *b) return false;
        a++; b++;
    }
    return true;
}

/* The NDSolve-derived probes (lx, ly, lz from the Lorenz system, ou from the
 * oscillator, sol in a plot body) read ADAPTIVE solutions recorded on macOS,
 * and an adaptive solution is reproducible only under the libm that made it:
 * pow() in the step controller differs by an ulp elsewhere, an ulp can flip a
 * step's accept/reject, and that moves the solution by the integrator's own
 * error.  Measured with a one-ulp change of the initial value: ou by up to
 * 2e-13 and its derivative by 3.6e-12 (past 1e-13, so a Linux pass of the
 * oscillator was luck); the chaotic Lorenz flow then amplifies the same change
 * to 7e-9 at t = 0.37 and 5-86% at t = 20.  So the recorded values (and Plot's
 * adaptive samples of them) are compared at 1e-13 on Apple platforms, where
 * they match to 3e-16, and elsewhere only checked to be finite reals / a
 * non-empty sampling: the stored numbers are a property of the platform's
 * table there, not of the interpolant.  The interpolant itself is checked on
 * every platform by test_surface_bit_equality (scalar == Map == packed ==
 * NDArray == Compile, bit for bit, on lx, ly, lz and ou and their
 * derivatives). */
static bool ifp_from_ndsolve(const char* probe) {
    static const char* const names[] = { "lx", "ly", "lz", "ou", "sol", NULL };
    for (const char* q = probe; *q; ) {
        if (isalpha((unsigned char)*q)) {
            const char* b = q;
            while (isalnum((unsigned char)*q)) q++;
            for (int k = 0; names[k]; k++)
                if ((size_t)(q - b) == strlen(names[k]) &&
                    strncmp(b, names[k], (size_t)(q - b)) == 0)
                    return true;
        } else {
            q++;
        }
    }
    return false;
}
#ifdef __APPLE__
#define IFP_NDSOLVE_VALUES_REPRODUCIBLE 1
#else
#define IFP_NDSOLVE_VALUES_REPRODUCIBLE 0
#endif

/* A finite machine real printed by eval_full, "1.5" or "1.5*^-7" (the
 * NDSolve-derived probes' check where their recorded values are not
 * reproducible). */
static bool ifp_finite_real(const char* v) {
    char* end = NULL;
    double d = strtod(v, &end);
    if (end == v || !isfinite(d)) return false;
    if (end[0] == '*' && end[1] == '^') {
        const char* e = end + 2;
        (void)strtol(e, &end, 10);
        if (end == e) return false;
    }
    return *end == '\0';
}

/* Every probe: the value (Quiet) and whether a message was emitted (Check),
 * against the pre-change implementation. */
static void test_against_previous_outputs(void) {
    int n = 0, relaxed = 0;
    double worst_all = 0.0;
    for (const IfpProbe* p = IFP_PROBES; p->probe; p++, n++) {
        char buf[512];
        snprintf(buf, sizeof buf, "Quiet[%s]", p->probe);
        char* v = eval_full(buf);
        snprintf(buf, sizeof buf, "Quiet[Check[%s; False, True]]", p->probe);
        char* m = eval_ff(buf);
        double worst = 0.0;
        bool ok;
        if (!IFP_NDSOLVE_VALUES_REPRODUCIBLE && ifp_from_ndsolve(p->probe)) {
            ok = v && ifp_finite_real(v);
            relaxed++;
        } else {
            ok = v && ff_close(v, p->old, 1e-13, &worst);
        }
        bool mok = m && strcmp(m, p->msg ? "True" : "False") == 0;
        if (!ok || !mok) {
            printf("FAIL: %s\n  old: %s (message %d)\n  new: %s (message %s)\n",
                   p->probe, p->old, p->msg, v ? v : "(null)", m ? m : "(null)");
            ASSERT(0);
        }
        if (worst > worst_all) worst_all = worst;
        free(v); free(m);
    }
    printf("PASS: %d probes match the previous implementation (worst relative difference %.3g)\n",
           n, worst_all);
    if (relaxed)
        printf("  of which %d NDSolve-derived probes: message and a finite real only "
               "(recorded values not reproducible on this platform)\n", relaxed);
}

/* interpreted scalar call per point == Map == packed List == visible NDArray ==
 * Compile[] scalar == Compile[] rank-1, bit for bit (SameQ on machine reals is
 * bitwise here).  The scalar column runs with auto-compilation off, so it is
 * the interpreter's own ifun[x]. */
static void test_surface_bit_equality(void) {
    static const char* const objs[] = {
        "lx", "ly", "lx'", "Derivative[2][lz]", "Derivative[3][ly]", "ou", "ou'",
        "i3", "i3'", "i1", "i5", "i5''", "isp", "isp'", "ihe", "ihe'", "isup", "isup'",
        "isup2", "Derivative[2][isup2]", "uneq", "uneq'", "ispper", "ispper'", NULL
    };
    eval_quiet("ispper = Interpolation[Table[{xx, Cos[xx]}, {xx, 0., 2. Pi, 2. Pi/16}], "
               "Method -> \"Spline\", PeriodicInterpolation -> True];");
    for (int i = 0; objs[i]; i++) {
        char buf[1024];
        /* points spill past both ends: extrapolation is a surface too */
        snprintf(buf, sizeof buf,
            "Quiet[With[{g = %s, pts = Range[-0.31, 20.4, 0.0137]}, "
            "Module[{sc = Block[{$AutoCompilation = False}, Table[g[pts[[i]]], {i, Length[pts]}]], "
            "mp = Map[g, pts], pk = g[pts], nd = Normal[g[NDArray[pts]]], "
            "cs = Compile[{{q, _Real}}, g[q]], cv = Compile[{{v, _Real, 1}}, g[v]]}, "
            "Developer`PackedArrayQ[pk] && sc === pk && mp === pk && pk === nd && "
            "Table[cs[pts[[i]]], {i, Length[pts]}] === pk && cv[pts] === pk]]]", objs[i]);
        check_true(buf);
    }
    /* Table auto-compiles its body; the answer is the scalar path's. */
    check_true("Quiet[Table[lx[q], {q, 0., 20., 0.01}] === Map[lx, Table[q, {q, 0., 20., 0.01}]]]");
    /* an exact argument on packed data is the machine answer */
    check_true("lx[3] === lx[3.]");
}

/* Compile[] lowers an applied interpolant at both shapes. */
static void test_compile_diagnostics(void) {
    static const char* const objs[] = { "lx", "lx'", "i3", "isp", "isup2", "ihe", NULL };
    for (int i = 0; objs[i]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "With[{g = %s}, (\"Compiled\" /. CompileDiagnostics[{{q, _Real}}, g[q]]) === True]",
                 objs[i]);
        check_true(buf);
        snprintf(buf, sizeof buf,
                 "With[{g = %s}, (\"Compiled\" /. CompileDiagnostics[{{v, _Real, 1}}, g[v]]) === True]",
                 objs[i]);
        check_true(buf);
    }
    /* a body mixing an interpolant with other numeric heads stays compiled */
    check_true("With[{g = lx}, (\"Compiled\" /. CompileDiagnostics[{{q, _Real}}, Sin[g[q]]^2 + g'[q]]) === True]");
    /* outside the domain the compiled call warns exactly as the interpreter does */
    check_true("With[{c = With[{g = lx}, Compile[{{q, _Real}}, g[q]]]}, "
               "Quiet[Check[c[20.5], $msg]] === $msg && Quiet[c[20.5]] === Quiet[lx[20.5]]]");
    check_true("Quiet[Check[lx[{1., 20.5}], $msg]] === $msg");
    /* array-valued and 2-D objects are not in the fast form: not lowered */
    check_true("With[{g = ivec}, (\"Compiled\" /. CompileDiagnostics[{{q, _Real}}, g[q]]) === False]");
}

/* Plot samples the same points with the same values as before. */
static void test_plot_samples_unchanged(void) {
    for (const IfpPlot* p = IFP_PLOTS; p->body; p++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "pts = Flatten[Cases[Plot[%s, %s], Line[p_] :> p, Infinity], 1]; Length[pts]",
                 p->body, p->range);
        char* n = eval_ff(buf);
        char* tot = eval_full("Total[pts]");
        char* sel = eval_full("pts[[{1, 2, 7, -1}]]");
        char want_n[32]; snprintf(want_n, sizeof want_n, "%d", p->npts);
        double w1, w2;
        bool ok;
        bool relaxed = !IFP_NDSOLVE_VALUES_REPRODUCIBLE && ifp_from_ndsolve(p->body);
        if (relaxed)
            ok = n && atoi(n) > 0;     /* adaptive samples of a platform-made table */
        else
            ok = n && strcmp(n, want_n) == 0
                 && tot && ff_close(tot, p->total, 1e-13, &w1)
                 && sel && ff_close(sel, p->sel, 1e-13, &w2);
        if (!ok) {
            printf("FAIL: Plot[%s]: %s points (want %d), total %s (want %s)\n",
                   p->body, n ? n : "?", p->npts, tot ? tot : "?", p->total);
            ASSERT(0);
        } else {
            if (relaxed)
                printf("PASS: Plot[%s, %s] sampled (%s points; the recorded samples are not "
                       "reproducible on this platform)\n", p->body, p->range, n);
            else
                printf("PASS: Plot[%s, %s] samples unchanged (%d points)\n", p->body, p->range, p->npts);
        }
        free(n); free(tot); free(sel);
    }
}

/* NDSolve's {{t}, y, y', y'', y'''} table is a packed n x 5 buffer. */
static void test_ndsolve_table_packed(void) {
    check_true("NDArrayQ[lx[[2]]] && Dimensions[lx[[2]]][[2]] == 5");
    check_true("ByteCount[lor] < 400000");
    /* the boxed form of the same data is the same interpolant */
    check_true("With[{d = lx[[1]], tb = Map[{{#[[1]]}, Sequence @@ Rest[#]} &, Normal[lx[[2]]]]}, "
               "Module[{b = InterpolatingFunction[d, tb]}, ListQ[b[[2]]] && "
               "Abs[b[13.1] - lx[13.1]] < 1*^-12 && Abs[b'[0.37] - lx'[0.37]] < 1*^-9]]");
}

/* The default method's solution (an order-9 pair at the default goals, its
 * nodes carrying five Taylor derivatives): a packed n x 7 table, and every
 * surface of it within the goal of the true solution, between the nodes too. */
static void test_default_method_solution(void) {
    eval_quiet("osd = NDSolve[{u''[s] + u[s] == 0, u[0] == 1, u'[0] == 0}, u, {s, 0, 10}]; "
               "oud = u /. osd[[1]]; gpt = N[Range[0, 10, 1/400]];");
    check_true("NDArrayQ[oud[[2]]] && Dimensions[oud[[2]]][[2]] == 7");
    check_true("Max[Abs[oud[gpt] - Cos[gpt]]] < 1*^-7");
    check_true("Max[Abs[oud'[gpt] + Sin[gpt]]] < 1*^-7");
    check_true("With[{c = Compile[{{v, _Real, 1}}, oud[v]]}, c[gpt] === oud[gpt]]");
    check_true("Map[oud, gpt] === oud[gpt]");
}

/* The per-point cost no longer follows the table size when several
 * interpolants alternate (the issue's three-unknown rule list).  Measured as a
 * ratio of a 40000-node triple to a 64-node triple, both timed under the same
 * load, best of three: the old single-entry cache rebuilt a grid per call and
 * gave a ratio in the hundreds. */
static void test_alternating_cost_is_flat(void) {
    eval_quiet("mk[n_] := Interpolation[Table[{{tt}, Sin[tt], Cos[tt]}, {tt, 0., 10., 10./n}]];"
               "{s1, s2, s3} = mk /@ {64, 65, 66}; {b1, b2, b3} = mk /@ {40000, 40001, 40002};"
               "tm[f1_, f2_, f3_] := Min[Table[First[AbsoluteTiming[Do[f1[q] + f2[q] + f3[q], "
               "{q, 0., 9.9, 0.002}]]], {3}]];");
    char* r = eval_ff("tm[b1, b2, b3] / tm[s1, s2, s3]");
    double ratio = r ? atof(r) : 1e9;
    if (!(ratio < 4.0)) {
        printf("FAIL: alternating 40000-node interpolants cost %.1fx the 64-node ones\n", ratio);
        ASSERT(0);
    } else {
        printf("PASS: alternating interpolants: cost ratio 40000 vs 64 nodes = %.2f\n", ratio);
    }
    free(r);
}

int main(void) {
    symtab_init();
    core_init();
    /* The probes test the interpolation layer against its own earlier
     * outputs, and the NDSolve solutions in the setup are only their data
     * (a Lorenz orbit to t = 20, whose digits belong to the integrator that
     * made it).  They were captured under the Dormand-Prince pair the
     * Automatic method used then, still available by name: make the data
     * with it, so the probes keep testing the interpolants, not the default
     * integrator.  test_default_method_solution checks the default one
     * against the true solution instead. */
    eval_quiet("SetOptions[NDSolve, Method -> \"DOPRI5\"];");
    for (int i = 0; IFP_SETUP[i]; i++) eval_quiet(IFP_SETUP[i]);
    eval_quiet("SetOptions[NDSolve, Method -> Automatic];");

    test_against_previous_outputs();
    test_surface_bit_equality();
    test_compile_diagnostics();
    test_plot_samples_unchanged();
    test_ndsolve_table_packed();
    test_default_method_solution();
    test_alternating_cost_is_flat();

    symtab_clear();
    printf("\nAll InterpolatingFunction fast-path tests passed.\n");
    return 0;
}
