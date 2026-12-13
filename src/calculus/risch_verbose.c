/* risch_verbose.c -- Risch`$VerboseLevel, the stage trace of the transcendental
 * Risch algorithm (see risch_verbose.h for the contract).
 *
 * The format is Trager's (src/internal/trager/Common.m, tragerVerbosePrint):
 *
 *     <indent>Risch: <stage>   [<CPU seconds since the previous line> s]
 *     <indent>    <label> = <value in InputForm>
 *
 * so a Risch trace nested inside the trace of another integration method
 * reads as one listing.  The nesting rule is that of the methods' shared trace
 * (src/internal/algebraic/MethodVerbose.m): while a traced method runs, every
 * method it calls inherits its level (MethodVerbose`$TraceActive) and prints
 * once, indented beneath it.  So the effective level here is the larger of
 * Risch`$VerboseLevel and $TraceActive, and an outermost Risch entry starts at
 * the enclosing trace's depth (MethodVerbose`Private`mvDepth) plus one, the
 * indentation MethodVerbose gives another method's machinery.  Both are read
 * once per entry.
 *
 * The relation to Integrate`$Verbose (src/calculus/intrat.c, intrat_trace):
 * that flag is a developer's call trace of the RATIONAL integrator
 * (Integrate`BronsteinRational) -- an "IN"/"OUT" line per helper, on stderr,
 * True/False only, the symbol looked up at every helper call.  It is kept as
 * it is.  This trace does not reuse it: the Risch trace needs levels, elision,
 * CPU times, indentation and an off path of one integer test, and it prints the
 * rational base case C(x) as one stage with its result.  Set both flags to see
 * the rational integrator's internals inside a Risch run.
 */
#include "risch_verbose.h"
#include "risch_tower.h"

#include "expr.h"
#include "print.h"
#include "symtab.h"
#include "sym_names.h"
#include "core.h"        /* tc_register_unwind_counter, leaf_count_internal */
#include "attr.h"

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int g_rv_level = 0;              /* tc_register_unwind_counter */
static int g_rv_depth = 0;       /* entries / pushes open while on; same registry */
static int g_rv_base = 0;        /* indentation of the enclosing .m trace; same registry */
static double g_rv_clock = 0.0;  /* CPU seconds at the previous trace line */
static const char* g_rv_cert = NULL;   /* the certificate the run raised (a literal) */
static unsigned long g_rv_lines = 0;   /* stage headers printed (rv_stage_begin/end) */
static const char* g_rv_pending = NULL;   /* a cascade stage header not printed yet */
static int g_rv_pending_depth = 0;

static double rv_cpu(void) { return (double)clock() / (double)CLOCKS_PER_SEC; }

/* The integer value of a symbol's first OwnValue: True -> 1, a positive integer
 * -> itself, anything else (False, 0, unset) -> 0. */
static int rv_symbol_level(const char* name) {
    SymbolDef* def = symtab_lookup(name);
    if (!def || !def->own_values || !def->own_values->replacement) return 0;
    const Expr* v = def->own_values->replacement;
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True) return 1;
    if (v->type == EXPR_INTEGER && v->data.integer > 0)
        return v->data.integer > 1000 ? 1000 : (int)v->data.integer;
    return 0;
}

static void rv_indent_at(int depth, int extra) {
    int n = g_rv_base + (depth > 0 ? depth - 1 : 0) + extra;
    for (int i = 0; i < n; i++) fputs("  ", stdout);
}
static void rv_indent(int extra) { rv_indent_at(g_rv_depth, extra); }

/* e in InputForm; below level 2 a form over 240 characters is cut to its first
 * 200 and its leaf count (Trager's tragerVerboseForm). */
static void rv_print_value(const Expr* e) {
    Expr* w = expr_new_function(expr_new_symbol(SYM_InputForm), (Expr*[]){ expr_copy((Expr*)e) }, 1);
    char* s = expr_to_string(w);
    expr_free(w);
    if (!s) { fputs("(null)", stdout); return; }
    size_t n = strlen(s);
    if (g_rv_level < 2 && n > 240)
        printf("%.200s ... <<%lld leaves>>", s, (long long)leaf_count_internal((Expr*)e, true));
    else fputs(s, stdout);
    free(s);
}

static void rv_header(int extra, const char* stage) {
    if (g_rv_pending) {
        /* the cascade stage this line belongs to, printed on its first line */
        const char* p = g_rv_pending;
        g_rv_pending = NULL;
        rv_indent_at(g_rv_pending_depth, 0);
        printf("Risch: cascade stage: %s\n", p);
    }
    g_rv_lines++;
    double t = rv_cpu();
    double dt = g_rv_clock > 0 ? t - g_rv_clock : 0.0;
    if (dt < 0) dt = 0;
    g_rv_clock = t;
    rv_indent(extra);
    printf("Risch: %s   [%.3f s]\n", stage, dt);
}

static void rv_items(int extra, va_list ap) {
    for (;;) {
        const char* label = va_arg(ap, const char*);
        if (!label) break;
        const Expr* v = va_arg(ap, const Expr*);
        rv_indent(extra);
        fputs("    ", stdout);
        fputs(label, stdout);
        if (v) { fputs(" = ", stdout); rv_print_value(v); }
        fputc('\n', stdout);
    }
}

void rv_stage(int extra, const char* stage, ...) {
    if (!g_rv_level) return;
    rv_header(extra, stage);
    va_list ap;
    va_start(ap, stage);
    rv_items(extra, ap);
    va_end(ap);
    fflush(stdout);
}

void rv_note(int extra, const char* stage, const char* fmt, ...) {
    if (!g_rv_level) return;
    rv_header(extra, stage);
    rv_indent(extra);
    fputs("    ", stdout);
    va_list ap;
    va_start(ap, fmt);
    vprintf(fmt, ap);
    va_end(ap);
    fputc('\n', stdout);
    fflush(stdout);
}

RvFrame rv_enter(const char* entry, ...) {
    RvFrame saved = { g_rv_level, 0, 0.0 };
    g_rv_level = rv_symbol_level("Risch`$VerboseLevel");
    {   /* the level inherited from an enclosing traced method (MethodVerbose.m) */
        int inh = rv_symbol_level("MethodVerbose`$TraceActive");
        if (inh > g_rv_level) g_rv_level = inh;
    }
    if (!g_rv_level) return saved;
    if (g_rv_depth == 0) {
        /* the outermost traced entry: start the clock, take the indentation of
         * an enclosing Trager/Bronstein trace, forget an earlier certificate */
        g_rv_clock = rv_cpu();
        g_rv_base = rv_symbol_level("MethodVerbose`Private`mvDepth");
        if (g_rv_base > 0) g_rv_base++;   /* another method's run: one deeper */
        g_rv_cert = NULL;
        g_rv_pending = NULL;
        saved.t0 = g_rv_clock;
    }
    g_rv_depth++;
    saved.pushed = 1;
    rv_header(0, entry);
    va_list ap;
    va_start(ap, entry);
    rv_items(0, ap);
    va_end(ap);
    fflush(stdout);
    return saved;
}

void rv_leave(RvFrame saved, const char* entry, const Expr* value) {
    if (saved.pushed) {
        char buf[160];
        snprintf(buf, sizeof buf, "%s returns", entry);
        rv_header(0, buf);
        rv_indent(0);
        fputs("    value = ", stdout);
        if (value) rv_print_value(value); else fputs("(no answer)", stdout);
        fputc('\n', stdout);
        if (g_rv_depth == 1) {
            rv_indent(0);
            printf("    total CPU seconds = %.3f\n", rv_cpu() - saved.t0);
        }
        fflush(stdout);
        g_rv_depth--;
    }
    g_rv_level = saved.level;
}

void rv_push(void) { if (g_rv_level) g_rv_depth++; }

RvStageMark rv_stage_begin(const char* fn) {
    RvStageMark m = { g_rv_lines, g_rv_pending, g_rv_pending_depth, 0 };
    if (!g_rv_level) return m;
    if (g_rv_level >= 2) rv_note(0, "cascade stage: tried", "%s", rv_stage_name(fn));
    else { g_rv_pending = rv_stage_name(fn); g_rv_pending_depth = g_rv_depth; }
    g_rv_depth++;
    m.pushed = 1;
    return m;
}

void rv_stage_end(RvStageMark m, const char* fn, const Expr* r) {
    if (!m.pushed) return;
    if (g_rv_depth > 0) g_rv_depth--;
    bool printed = g_rv_lines != m.lines;
    g_rv_pending = m.pending;            /* an unprinted header is dropped */
    g_rv_pending_depth = m.pending_depth;
    if (r) rv_stage(0, "cascade stage answered", rv_stage_name(fn), RV_TEXT, "antiderivative", r, RV_END);
    else if (printed || g_rv_level >= 2) rv_note(0, "cascade stage declined", "%s", rv_stage_name(fn));
}
void rv_pop(void)  { if (g_rv_level && g_rv_depth > 0) g_rv_depth--; }

void rv_cert(const char* reason) {
    if (!g_rv_level) return;
    if (!g_rv_cert) g_rv_cert = reason;
    rv_note(0, "certificate raised", "%s", reason);
}
const char* rv_cert_reason(void) { return g_rv_cert; }

static const char* rv_kind_name(RtKind k) {
    switch (k) {
    case RT_LOG:  return "logarithm (primitive)";
    case RT_EXP:  return "exponential (hyperexponential)";
    case RT_TAN:  return "tangent (hypertangent)";
    case RT_PRIM: return "Liouvillian primitive";
    }
    return "?";
}

void rv_tower(const void* Tv, const Expr* x, const char* what) {
    if (!g_rv_level) return;
    const RtTower* T = (const RtTower*)Tv;
    rv_note(0, what, "%zu monomial%s over C(%s)", T->n, T->n == 1 ? "" : "s",
            (x && x->type == EXPR_SYMBOL) ? x->data.symbol.name : "x");
    for (size_t i = 0; i < T->n; i++) {
        Expr* dt = rt_eval_own(rt_dt_i((RtTower*)T, i));
        rv_indent(0);
        fputs("    ", stdout);
        rv_print_value(T->t[i]);
        fputs(" = ", stdout);
        rv_print_value(T->kernel[i]);
        printf("   (%s", rv_kind_name(T->kind[i]));
        if (T->kind[i] == RT_TAN) printf(", sigma = %ld", T->tsg[i]);
        fputs(")\n", stdout);
        rv_indent(0);
        fputs("        D ", stdout);
        rv_print_value(T->t[i]);
        fputs(" = ", stdout);
        if (dt) { rv_print_value(dt); expr_free(dt); } else fputs("?", stdout);
        fputc('\n', stdout);
    }
    for (size_t i = 0; i < T->nm; i++) {
        rv_indent(0);
        fputs("    member E^w, w = ", stdout);
        rv_print_value(T->marg[i]);
        fputs("  ->  ", stdout);
        rv_print_value(T->t[T->mprim[i]]);
        printf("^%ld\n", T->mmult[i]);
    }
    for (size_t i = 0; i < T->nlm; i++) {
        rv_indent(0);
        fputs("    dependent logarithm ", stdout);
        rv_print_value(T->lmk[i]);
        fputs("  ->  ", stdout);
        rv_print_value(T->lmv[i]);
        fputc('\n', stdout);
    }
    rv_indent(0);
    printf("    structure theorem (Risch`RationalSpan of the D t_i): %s\n",
           T->dependent ? "DEPENDENT or undecided (no certificate over this tower)"
                        : "algebraically independent");
    fflush(stdout);
}

/* The cascade stages of integrate_risch_transcendental.c (RT_STAGE). */
static const struct { const char* fn; const char* name; } RV_STAGES[] = {
    { "rt_rational_case",               "rational base case C(x) (Integrate`BronsteinRational)" },
    { "rt_log_poly_case",               "single logarithm: polynomial part (IntegratePrimitivePolynomial, Sec 5.8)" },
    { "rt_exp_poly_case",               "single exponential: Laurent polynomial part (Sec 5.9, Risch DE per coefficient)" },
    { "rt_frac_case",                   "single kernel: proper part, residue criterion (Rothstein-Trager / LRT, Sec 5.6)" },
    { "rt_exp_ratreduce_case",          "rational function of one linear exponential (kernelised rational integral)" },
    { "rt_hermite_case",                "single kernel: Hermite reduction of repeated poles (Sec 5.3)" },
    { "rt_hyperexp_case",               "single exponential: hyperexponential case (Sec 5.9)" },
    { "rt_expsum_case",                 "sum of exponential terms (one Risch DE per kernel)" },
    { "rt_recursive_tower_case",        "recursive tower integration (field integrator, depth >= 2)" },
    { "rt_recursive_tower_case_single", "recursive tower integration (field integrator, one monomial)" },
    { "rt_log_tower_case",              "flat logarithmic tower (bounded ansatz, verified)" },
    { "rt_exp_tower_case",              "flat exponential tower (bounded ansatz, verified)" },
    { "rt_hypertangent_case",           "real tangent monomial (hypertangent, Sec 5.10)" },
    { "rt_trig_frontend",               "trigonometric front end (TrigToExp, Gaussian exponential tower)" },
    { NULL, NULL }
};

const char* rv_stage_name(const char* fn) {
    for (int i = 0; RV_STAGES[i].fn; i++)
        if (strcmp(RV_STAGES[i].fn, fn) == 0) return RV_STAGES[i].name;
    return fn;
}

void risch_verbose_init(void) {
    tc_register_unwind_counter(&g_rv_level);
    tc_register_unwind_counter(&g_rv_depth);
    tc_register_unwind_counter(&g_rv_base);
    /* Risch`$VerboseLevel = False, with its usage */
    Expr* pat = expr_new_symbol("Risch`$VerboseLevel");
    Expr* val = expr_new_symbol(SYM_False);
    symtab_add_own_value("Risch`$VerboseLevel", pat, val);
    expr_free(pat); expr_free(val);
    symtab_set_docstring("Risch`$VerboseLevel",
        "Risch`$VerboseLevel traces the transcendental Risch algorithm as "
        "Integrate[f, x, Method -> \"RischTranscendental\"], Risch`ElementaryIntegralQ, "
        "Risch`RischDECertified and the Automatic cascade's Risch stage run it. "
        "False or 0 (the default): no output. True or 1: each stage with its key "
        "results -- the cascade stage that answers, the differential tower (each t_i "
        "with its kind and derivative, the structure theorem's verdict), the canonical "
        "representation, Hermite reduction, the polynomial and log parts, each Risch "
        "differential equation with its degree bound and case, the coupled and "
        "hypertangent systems, the non-elementarity certificate with its reason, the "
        "answer -- indented by depth, with the CPU seconds of each stage; long values "
        "cut to a leaf-count summary. 2: also the intermediate objects (declining "
        "cascade stages, weak normalisation, SPDE, uncertain steps), every value in "
        "full. Output by Print-style text on stdout; the answer is the same at every "
        "level. Inside another method's traced run (Bronstein, Bertrand, ...) it "
        "inherits that run's level and prints beneath it.");
}
