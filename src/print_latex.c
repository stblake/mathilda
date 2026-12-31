/*
 * print_latex.c — typeset (KaTeX) LaTeX serialisation of Mathilda Expr* trees.
 *
 * Converts an expression to a KaTeX-compatible LaTeX string in one of two
 * notations, mirroring the two typeset forms of a Mathematica notebook:
 *
 *   TraditionalForm  textbook notation: \sin(x), \ln(x), |x|, e^{x}, x = 1,
 *                    a \land b, Greek names as letters. The notebook's
 *                    original (and the CLI-independent TeXForm-like) look.
 *   StandardForm     the language's own names, typeset: Sin[x], Log[x],
 *                    Abs[x], ⅇ^x, x == 1, a && b. Fractions, powers, radicals
 *                    and lists are still two-dimensional; only the NAMES and
 *                    the operator spellings stop being textbook ones. Every
 *                    symbol is upright (\mathrm), as Mathematica sets it; the
 *                    notebook sets this form in Arial.
 *
 * Handles: fractions (via Times/Power/-1 and Rational), roots, integer/real
 * powers, Greek symbols, trig/log/exp functions, sums, products, integrals,
 * limits, lists, and complex numbers.
 *
 * Design:
 *   - expr_to_latex_form() is the public entry point; expr_to_latex() is its
 *     TraditionalForm shorthand.
 *   - to_latex_prec(buf, e, ctx_prec) is the recursive workhorse; ctx_prec
 *     controls when to add parentheses.
 *   - A growing-string LBuf avoids repeated reallocation, and carries the
 *     current notation (`std`), so the TraditionalForm[...] / StandardForm[...]
 *     wrappers can switch it for a subtree without threading a parameter
 *     through every renderer.
 */

#include "ds_ops.h"
#include "pvec.h"
#include "print_latex.h"
#include "notation.h"
#include "boxes.h"
#include "linkedlist.h"
#include "print.h"          /* expr_to_string, for fallback */
#include "sym_names.h"
#include "expr.h"
#include "ndarray.h"     /* packed-list and NDArray[...] rendering */
#include "sparse/sparse.h" /* SparseArray summary */
#include "stack_guard.h"   /* mth_stack_low: render_box's depth discipline */
#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdarg.h>

/* =========================================================================
 * Growing string buffer
 * ======================================================================== */

typedef struct {
    char* s; size_t len, cap;
    int std;          /* 1 = StandardForm notation, 0 = TraditionalForm */
    /* Selectable output (expr_to_latex_selectable): when `annot` is set every
     * rendered subexpression is wrapped in \htmlData{mp=K}{...} and its
     * InputForm text is recorded as parts[K]. `overflow` is raised when the
     * budget below is exceeded, and the caller re-renders without parts. */
    int annot, overflow;
    char** parts; size_t nparts, cap_parts, parts_bytes;
    /* User display rules: the BoxContext of the next node when ctx_prec alone
     * cannot tell it (a power's base from its exponent), else SLOT_FROM_PREC;
     * and > 0 inside HoldPattern, whose argument is a pattern, not a value. */
    int slot, held_pattern;
    int script_base;   /* the next node carries a power's exponent */
    /* > 0 while boxes a user rule returned are being rendered. A value left
     * inside them (MakeBoxes[c, _] := SuperscriptBox[c, 2], whose c is not a
     * box) is shown in the built-in notation and never offered to the rules
     * again: that is what the box writer does (ToBoxes[c] is
     * SuperscriptBox[c, 2], its c untouched), and it is what keeps a rule
     * that mentions its own input, or two rules that name each other, from
     * recursing without end. The count lives here, not in render_box's depth,
     * because each round trip through to_latex_prec starts a fresh layout. */
    int user_boxes;
} LBuf;

#define SLOT_FROM_PREC (-1)

static void lb_init(LBuf* b) {
    b->cap = 512; b->len = 0; b->std = 0;
    b->annot = 0; b->overflow = 0;
    b->slot = SLOT_FROM_PREC; b->held_pattern = 0; b->script_base = 0;
    b->user_boxes = 0;
    b->parts = NULL; b->nparts = b->cap_parts = b->parts_bytes = 0;
    b->s = malloc(b->cap);
    if (b->s) b->s[0] = '\0';
}

static void lb_ensure(LBuf* b, size_t extra) {
    if (!b->s) return;
    while (b->len + extra + 1 > b->cap) {
        b->cap *= 2;
        b->s = realloc(b->s, b->cap);
        if (!b->s) return;
    }
}

static void lb_cat(LBuf* b, const char* t) {
    if (!b->s || !t) return;
    size_t n = strlen(t);
    lb_ensure(b, n);
    if (!b->s) return;
    memcpy(b->s + b->len, t, n + 1);
    b->len += n;
}

static void lb_catf(LBuf* b, const char* fmt, ...) {
    char tmp[256];
    va_list ap; va_start(ap, fmt);
    vsnprintf(tmp, sizeof(tmp), fmt, ap);
    va_end(ap);
    lb_cat(b, tmp);
}

/* =========================================================================
 * Operator precedence for parenthesisation
 * ======================================================================== */

/* Below PREC_ADD, in the parser's own order (docs/spec/operators.md): the
 * assignment/rule arrows bind loosest, then Or, And, Not, then the relations,
 * and only then arithmetic. Numeric values are otherwise arbitrary — only the
 * ordering is load-bearing, since it is what decides parenthesisation. */
#define PREC_SET    1   /* Set, SetDelayed */
#define PREC_RULE   2   /* Rule, RuleDelayed */
#define PREC_OR     4   /* Or */
#define PREC_AND    5   /* And */
#define PREC_NOT    6   /* Not */
#define PREC_REL    8   /* Equal, Less, ... and the Inequality chain */
#define PREC_ADD   10   /* Plus */
#define PREC_MUL   20   /* Times */
#define PREC_NEG   15   /* unary minus (between add and mul) */
#define PREC_POW   30   /* Power */
#define PREC_ATOM  99   /* numbers, symbols — never need parens */

static int head_is(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* =========================================================================
 * Derivatives: Derivative[n][f] is f', f'', f^{(n)}; Derivative[n1, n2][f] is
 * f^{(n1,n2)} -- the typeset form of the reference's StandardForm and TeXForm.
 * Exported (print_latex.h) so TeXForm in print.c applies the same rule.
 * ======================================================================== */

int latex_is_derivative(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return 0;
    const Expr* d = e->data.function.head;            /* Derivative[n1, ...] */
    if (!head_is(d, SYM_Derivative) || d->data.function.arg_count == 0) return 0;
    for (size_t i = 0; i < d->data.function.arg_count; i++) {
        const Expr* n = d->data.function.args[i];
        if (n->type != EXPR_INTEGER || n->data.integer < 0) return 0;
    }
    return 1;
}

char* latex_derivative_mark(const Expr* e, const Expr** fn) {
    if (!latex_is_derivative(e)) return NULL;
    const Expr* d = e->data.function.head;
    size_t k = d->data.function.arg_count;

    /* Room for "^{(" + k orders of at most 20 digits and a comma + ")}". */
    size_t cap = 8 + k * 22;
    char* mark = malloc(cap);
    if (!mark) return NULL;
    int64_t n0 = d->data.function.args[0]->data.integer;
    if (k == 1 && n0 <= 2) {
        /* Zero, one or two primes. */
        int64_t j;
        for (j = 0; j < n0; j++) mark[j] = '\'';
        mark[j] = '\0';
    } else {
        size_t len = (size_t)snprintf(mark, cap, "^{(");
        for (size_t i = 0; i < k; i++)
            len += (size_t)snprintf(mark + len, cap - len, i ? ",%" PRId64 : "%" PRId64,
                                    d->data.function.args[i]->data.integer);
        snprintf(mark + len, cap - len, ")}");
    }
    *fn = e->data.function.args[0];
    return mark;
}

/* =========================================================================
 * Heads that print INFIX.
 *
 * Without this table every one of them fell through to the generic
 * `Head[a, b]` arm, so the notebook typeset a rule as `Rule[y[x], ...]` —
 * FullForm dressed up as mathematics. That is what every Solve and DSolve
 * result is made of, so it was the most visible output in the application.
 * The CLI's own TeX renderer (print.c) already had the same list; keeping the
 * two in step is why the operators and spellings here match it exactly.
 * ======================================================================== */

/* `tex` is the TraditionalForm spelling, `stex` the StandardForm one. They
 * differ only where textbook notation and the language disagree: Equal is `=`
 * in a textbook but `==` in Mathilda (where `=` is Set), the logical
 * connectives are \land/\lor against && and ||, SameQ is \equiv against ===.
 * The StandardForm spellings are \mathrel so KaTeX spaces them as one
 * relation rather than as a run of separate `=` signs. Unequal is the single
 * character ≠ rather than \neq: KaTeX builds \neq by overlaying a slash from
 * its own font on `=`, and in StandardForm's Arial that slash is missing. */
typedef struct { const char* sym; const char* tex; const char* stex; int prec; } InfixTeX;

static const InfixTeX INFIX_MAP[] = {
    {"Set",          "=",             "=",                  PREC_SET},
    {"SetDelayed",   ":=",            ":=",                 PREC_SET},
    {"Rule",         "\\to ",         "\\to ",              PREC_RULE},
    /* `:\to`, not `\to`: a delayed rule is a different object from an immediate
     * one, and rendering both the same way makes two different results
     * indistinguishable on screen. Mirrors SetDelayed's `:=`. */
    {"RuleDelayed",  ":\\to ",        ":\\to ",             PREC_RULE},
    {"Or",           "\\lor ",        "\\mathrel{||}",      PREC_OR},
    {"And",          "\\land ",       "\\mathrel{\\&\\&}",  PREC_AND},
    {"Equal",        "=",             "\\mathrel{==}",      PREC_REL},
    {"Unequal",      "\\neq ",        "\\mathrel{\\char\"2260}", PREC_REL},
    {"Less",         "<",             "<",                  PREC_REL},
    {"Greater",      ">",             ">",                  PREC_REL},
    {"LessEqual",    "\\leq ",        "\\leq ",             PREC_REL},
    {"GreaterEqual", "\\geq ",        "\\geq ",             PREC_REL},
    {"SameQ",        "\\equiv ",      "\\mathrel{===}",     PREC_REL},
    {"UnsameQ",      "\\not\\equiv ", "\\mathrel{=!=}",     PREC_REL},
    {NULL, NULL, NULL, 0}
};

/* The spelling of an infix operator in the buffer's current notation. */
static const char* infix_tex(const LBuf* b, const InfixTeX* op) {
    return b->std ? op->stex : op->tex;
}

static const InfixTeX* find_infix(const char* name) {
    for (int i = 0; INFIX_MAP[i].sym; i++)
        if (strcmp(name, INFIX_MAP[i].sym) == 0) return &INFIX_MAP[i];
    return NULL;
}

/* Scripts and accents: Subscript[x, i], Overscript[x, y], OverHat[x], ... The
 * base is argument 0; `under`/`over` say which argument (0 for none) goes
 * below and above it, `stacked` whether they sit over the base or beside it. */
typedef struct { const char* sym; size_t argc; int under, over, stacked; } ScriptTeX;

static const ScriptTeX SCRIPT_MAP[] = {
    {"Subscript",       2, 1, 0, 0}, {"Superscript",     2, 0, 1, 0},
    {"Subsuperscript",  3, 1, 2, 0}, {"Overscript",      2, 0, 1, 1},
    {"Underscript",     2, 1, 0, 1}, {"Underoverscript", 3, 1, 2, 1},
};

/* The same layouts as boxes: SubscriptBox, OverscriptBox, ... */
static const ScriptTeX* find_script(const char* name, size_t argc) {
    for (size_t i = 0; i < sizeof SCRIPT_MAP / sizeof SCRIPT_MAP[0]; i++) {
        size_t n = strlen(SCRIPT_MAP[i].sym);
        if (strncmp(name, SCRIPT_MAP[i].sym, n) || (name[n] && strcmp(name + n, "Box"))) continue;
        /* Subscript[x, i, j] keeps all its indices below. */
        if (argc == SCRIPT_MAP[i].argc || (argc > 2 && i == 0 && !name[n]) ||
            (argc > SCRIPT_MAP[i].argc && name[n])) return &SCRIPT_MAP[i];
    }
    return NULL;
}

/* A one-argument accent head; box_accent_head names the one a mark stands for
 * in an OverscriptBox or UnderscriptBox. `wide` stretches over a longer base. */
typedef struct { const char* sym; const char* tex; const char* wide; } AccentTeX;

static const AccentTeX ACCENT_MAP[] = {
    {"OverHat",    "\\hat",      "\\widehat"},
    {"OverTilde",  "\\tilde",    "\\widetilde"},
    {"OverVector", "\\vec",      "\\overrightarrow"},
    {"OverDot",    "\\dot",      "\\dot"},
    {"OverBar",    "\\overline", "\\overline"},
    {"UnderBar",   "\\underline", "\\underline"},
};

static const AccentTeX* find_accent(const char* name) {
    for (size_t i = 0; name && i < sizeof ACCENT_MAP / sizeof ACCENT_MAP[0]; i++)
        if (!strcmp(name, ACCENT_MAP[i].sym)) return &ACCENT_MAP[i];
    return NULL;
}

/* A base one letter wide: a one-character symbol or box token. */
static int is_narrow(const Expr* e) {
    const char* t = e->type == EXPR_SYMBOL ? e->data.symbol.name :
                    e->type == EXPR_STRING ? e->data.string : NULL;
    if (!t || !*t) return 0;
    for (t++; (*t & 0xC0) == 0x80; t++) {}
    return !*t;
}

static int expr_prec(const Expr* e) {
    if (!e) return PREC_ATOM;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL ||
        e->type == EXPR_BIGINT  || e->type == EXPR_SYMBOL ||
        e->type == EXPR_STRING)  return PREC_ATOM;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    return PREC_ATOM;
#endif
    /* Complex[a, b] is typeset a + b i, a sum, so a product or power holding
     * it brackets it: (1+2 i) x. With a the exact 0 it is b i, which a product
     * need not bracket (2 i x) but a power's base must ((2 i)^x). */
    if (head_is(e, SYM_Complex) && e->data.function.arg_count == 2) {
        const Expr* re = e->data.function.args[0];
        return (re->type == EXPR_INTEGER && re->data.integer == 0) ? PREC_POW : PREC_ADD;
    }
    if (head_is(e, SYM_Plus))    return PREC_ADD;
    if (head_is(e, SYM_Times))   return PREC_MUL;
    if (head_is(e, SYM_Power))   return PREC_POW;
    /* The infix heads must report their level too, or a nested one never gets
     * parenthesised: `Or[And[a, b], c]` would print as `a \land b \lor c`. */
    if (e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Not && e->data.function.arg_count == 1) return PREC_NOT;
        if (h == SYM_Inequality) return PREC_REL;
        /* Already superscripted: x^{2}^{2} is not even TeX. */
        const ScriptTeX* script = find_script(h, e->data.function.arg_count);
        if (script && script->over) return PREC_POW;
        const InfixTeX* op = find_infix(h);
        if (op && e->data.function.arg_count >= 2) return op->prec;
    }
    return PREC_ATOM;
}

/* =========================================================================
 * Symbol → LaTeX mapping
 * ======================================================================== */

typedef struct { const char* sym; const char* latex; } SymTeX;

static const SymTeX SYM_MAP[] = {
    /* constants */
    {"Pi",          "\\pi"},
    {"E",           "e"},
    {"I",           "i"},
    {"Infinity",    "\\infty"},
    {"ComplexInfinity","\\tilde{\\infty}"},
    {"EulerGamma",  "\\gamma"},
    {"GoldenRatio", "\\varphi"},
    {"Catalan",     "G"},          /* Catalan's constant */
    /* Upright, not italic: these are words, and math mode would set `False` as
     * a product of five variables. Matches the CLI TeX renderer (print.c). */
    {"True",          "\\text{True}"},
    {"False",         "\\text{False}"},
    {"Null",          "\\text{Null}"},
    {"Indeterminate", "\\text{Indeterminate}"},
    /* Greek uppercase */
    {"Alpha","\\alpha"},{"Beta","\\beta"},{"Gamma","\\Gamma"},
    {"Delta","\\Delta"},{"Epsilon","\\epsilon"},{"Zeta","\\zeta"},
    {"Eta","\\eta"},{"Theta","\\Theta"},{"Iota","\\iota"},
    {"Kappa","\\kappa"},{"Lambda","\\Lambda"},{"Mu","\\mu"},
    {"Nu","\\nu"},{"Xi","\\Xi"},{"Rho","\\rho"},
    {"Sigma","\\Sigma"},{"Tau","\\tau"},{"Upsilon","\\upsilon"},
    {"Phi","\\Phi"},{"Chi","\\chi"},{"Psi","\\Psi"},{"Omega","\\Omega"},
    {NULL, NULL}
};

static const char* sym_latex(const char* name) {
    for (int i = 0; SYM_MAP[i].sym; i++)
        if (strcmp(name, SYM_MAP[i].sym) == 0) return SYM_MAP[i].latex;
    return name;
}

/* StandardForm symbols: the few with a dedicated glyph in Mathematica's
 * StandardForm. Everything else is its own NAME — `Alpha` is a symbol called
 * Alpha, not the letter alpha (that is `\[Alpha]`, which already arrives here
 * as the UTF-8 letter), and EulerGamma, GoldenRatio, Catalan print as words.
 * E and I are the double-struck ⅇ (U+2147) and ⅈ (U+2148), which is how
 * StandardForm keeps the constants distinct from a variable called e or i. */
static const SymTeX STD_SYM_MAP[] = {
    {"Pi",       "\\pi"},
    {"E",        "\xe2\x85\x87"},
    {"I",        "\xe2\x85\x88"},
    {"Infinity", "\\infty"},
    {"Degree",   "\\degree"},
    {NULL, NULL}
};

/* Emit a symbol name upright, escaping the characters KaTeX would read as
 * markup: `$` (as in $Version or a Module-renamed x$123) and the context mark
 * '`' (a grave accent in math mode). */
static void lb_cat_mathrm_name(LBuf* b, const char* name) {
    lb_cat(b, "\\mathrm{");
    for (const char* p = name; *p; p++) {
        if (*p == '$')       lb_cat(b, "\\$");
        else if (*p == '`')  lb_cat(b, "\\text{`}");
        else { char c[2] = { *p, 0 }; lb_cat(b, c); }
    }
    lb_cat(b, "}");
}

/* A symbol in the buffer's current notation. */
static void render_symbol(LBuf* b, const char* name) {
    if (!b->std) { lb_cat(b, sym_latex(name)); return; }
    for (int i = 0; STD_SYM_MAP[i].sym; i++)
        if (strcmp(name, STD_SYM_MAP[i].sym) == 0) {
            lb_cat(b, STD_SYM_MAP[i].latex);
            return;
        }
    lb_cat_mathrm_name(b, name);
}

/* =========================================================================
 * Forward declaration
 * ======================================================================== */

static void to_latex_prec(LBuf* b, const Expr* e, int ctx_prec);

/* Wrap e in braces if its precedence < ctx_prec */
static void to_latex_maybe_paren(LBuf* b, const Expr* e, int ctx_prec) {
    int p = expr_prec(e);
    int need = (p < ctx_prec);
    if (need) lb_cat(b, "(");
    to_latex_prec(b, e, p);
    if (need) lb_cat(b, ")");
}

/* An operand of one of the loose infix operators (=, ->, &&, <, ...).
 *
 * Not to_latex_maybe_paren: that one hands the operand its OWN precedence as the
 * context, which for an atom is PREC_ATOM, and a negative integer parenthesises
 * itself above PREC_ADD -- right for `(-2)^n`, wrong for `x = (-1)`. Here the
 * inner context is PREC_ADD, so a bare `-1` stays bare and only a genuinely
 * looser operator gets brackets. */
static void to_latex_operand(LBuf* b, const Expr* e, int need_prec) {
    int paren = (expr_prec(e) < need_prec);
    if (paren) lb_cat(b, "\\left(");
    to_latex_prec(b, e, PREC_ADD);
    if (paren) lb_cat(b, "\\right)");
}

/* =========================================================================
 * Helpers: detect numeric factors
 * ======================================================================== */

/* True if e is the integer -1 */
static int is_neg_one(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == -1;
}

/* Real atoms: a machine double (EXPR_REAL) or an arbitrary-precision MPFR.
 * Both are typeset by lb_cat_real, and both take part in the sign handling
 * that turns a + (-b) into a - b; before issue #304 an MPFR had no arm here
 * at all and rendered as the EMPTY string, so the notebook showed
 * 1.5`11 - 2.5`11 I as "+i". */
static int is_real_atom(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return 1;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return 1;
#endif
    return 0;
}

static int real_is_negative(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return e->data.real < 0;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_sgn(e->data.mpfr) < 0;
#endif
    return 0;
}

/* Append the real atom e -- or |e| when `abs` is set -- as TeXForm spells it:
 * a machine real with %g's six digits, an MPFR with the digits its precision
 * carries (print.c's display rule), and an exponent as \times 10^{k}, never
 * %g's "e-25", which KaTeX would set as the letter e. */
static void lb_cat_real(LBuf* b, const Expr* e, int abs) {
    if (e->type == EXPR_REAL) {
        double v = e->data.real == 0.0 ? 0.0 : e->data.real;   /* no -0 */
        if (abs) v = fabs(v);
        char buf[64];
        snprintf(buf, sizeof(buf), "%g", v);
        char* ep = isfinite(v) ? strpbrk(buf, "eE") : NULL;
        if (!ep) { lb_cat(b, buf); return; }
        int k = atoi(ep + 1);
        *ep = '\0';
        lb_cat(b, buf);
        lb_catf(b, k >= 0 && k < 10 ? "\\times 10^%d" : "\\times 10^{%d}", k);
        return;
    }
    char* t = expr_number_to_tex((Expr*)e);
    if (!t) return;
    lb_cat(b, (abs && t[0] == '-') ? t + 1 : t);
    free(t);
}

/* Get the numeric value of an atom; returns 0 and sets ok=0 on failure */
static double atom_value(const Expr* e, int* ok) {
    *ok = 1;
    if (!e) { *ok = 0; return 0; }
    if (e->type == EXPR_INTEGER) return (double)e->data.integer;
    if (e->type == EXPR_REAL)    return e->data.real;
    if (e->type == EXPR_BIGINT)  return mpz_get_d(e->data.bigint);
    *ok = 0; return 0;
}

/* Exact integers in the LaTeX forms.  A Rational's numerator and
 * denominator are integers of any size, so they are printed from the
 * integer itself, never through a double (which loses digits past 2^53 and
 * turns 137942876 into "1.37943e+08" under %g). */
static int int_is_negative(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER) return e->data.integer < 0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) < 0;
    return 0;
}

/* |e| for an EXPR_INTEGER or EXPR_BIGINT, exactly. */
static void lb_cat_abs_int(LBuf* b, const Expr* e) {
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer >= 0) {
            lb_catf(b, "%" PRId64, e->data.integer);
        } else if (e->data.integer == INT64_MIN) {
            lb_cat(b, "9223372036854775808");
        } else {
            lb_catf(b, "%" PRId64, -e->data.integer);
        }
        return;
    }
    if (e->type == EXPR_BIGINT) {
        char* str = mpz_get_str(NULL, 10, e->data.bigint);
        lb_cat(b, str[0] == '-' ? str + 1 : str);
        mth_gmp_str_free(str);
    }
}

/* -e for an integer atom, as a new expression (INT64_MIN promotes). */
static Expr* int_negate(const Expr* e) {
    if (e->type == EXPR_INTEGER && e->data.integer != INT64_MIN)
        return expr_new_integer(-e->data.integer);
    mpz_t z;
    mpz_init(z);
    if (e->type == EXPR_INTEGER) {          /* INT64_MIN: -(-2^63) = 2^63 */
        mpz_set_ui(z, 1);
        mpz_mul_2exp(z, z, 63);
    } else {
        mpz_neg(z, e->data.bigint);
    }
    Expr* r = expr_bigint_normalize(expr_new_bigint_from_mpz(z));
    mpz_clear(z);
    return r;
}

/* \frac{|p|}{q} for Rational[p, q]. */
static void render_rational_abs_frac(LBuf* b, const Expr* p, const Expr* q) {
    lb_cat(b, "\\frac{");
    lb_cat_abs_int(b, p);
    lb_cat(b, "}{");
    if (q->type == EXPR_INTEGER || q->type == EXPR_BIGINT) lb_cat_abs_int(b, q);
    else to_latex_prec(b, q, PREC_ATOM);
    lb_cat(b, "}");
}

/* =========================================================================
 * Fraction detection: split Times[...] into numerator / denominator factors.
 * Returns 1 if the expression has a non-trivial denominator.
 * ======================================================================== */

/* Factors that belong in the denominator (Power[x, n] with n < 0) */
static int is_denom_factor(const Expr* e) {
    if (!head_is(e, SYM_Power) || e->data.function.arg_count < 2) return 0;
    const Expr* exp = e->data.function.args[1];
    int ok;
    double v = atom_value(exp, &ok);
    if (ok && v < 0) return 1;
    /* Rational exponent: Power[x, Rational[-p, q]] */
    if (head_is(exp, SYM_Rational) && exp->data.function.arg_count == 2) {
        double p = atom_value(exp->data.function.args[0], &ok);
        if (ok && p < 0) return 1;
    }
    return 0;
}

/* Collect numerator and denominator factors from a Times expression.
 * caller passes fixed-size arrays; returns 0 if not a fraction. */
#define MAX_FACTORS 32

/* Render a denominator factor: Power[x, -n] → x^{n} (with positive exponent).
 * `alone` is true when it is the \frac's ONLY denominator factor: the brace
 * group then does the grouping, so a bare base x of Power[x, -1] takes no
 * brackets (\frac{4}{a+b}, not \frac{4}{(a+b)}). With several factors side by
 * side each keeps its multiplication-precedence brackets. */
static void render_denom_factor(LBuf* b, const Expr* pow_expr, int alone) {
    /* pow_expr is Power[base, neg_exp] */
    const Expr* base = pow_expr->data.function.args[0];
    const Expr* nexp = pow_expr->data.function.args[1];

    /* StandardForm renders the reciprocal Power[base, -neg_exp] as an
     * expression in its own right, so it is one selectable subexpression --
     * Sqrt[2 + y] in 1/Sqrt[2 + y], x^2 in 1/x^2 -- and is drawn by the Power
     * arm exactly as a numerator factor would be. (Power[x, -1] is just x, which
     * the base render below already makes selectable.) The temporary borrows
     * `base`: its slot is NULLed before the wrapper is freed. */
    if (b->std && !(nexp->type == EXPR_INTEGER && nexp->data.integer == -1)) {
        Expr* pos = NULL;
        if (nexp->type == EXPR_INTEGER && nexp->data.integer != INT64_MIN) {
            pos = expr_new_integer(-nexp->data.integer);
        } else if (head_is(nexp, SYM_Rational) && nexp->data.function.arg_count == 2
                   && nexp->data.function.args[0]->type == EXPR_INTEGER
                   && nexp->data.function.args[0]->data.integer != INT64_MIN) {
            Expr* r[2] = { expr_new_integer(-nexp->data.function.args[0]->data.integer),
                           expr_copy(nexp->data.function.args[1]) };
            pos = expr_new_function(expr_new_symbol(SYM_Rational), r, 2);
        }
        if (pos) {
            Expr* pa[2] = { (Expr*)base, pos };
            Expr* recip = expr_new_function(expr_new_symbol(SYM_Power), pa, 2);
            to_latex_prec(b, recip, PREC_MUL + 1);
            recip->data.function.args[0] = NULL;
            expr_free(recip);
            return;
        }
    }
    /* Power[x, -1/2] is 1/Sqrt[x]: render the root, as the numerator side
     * does, rather than x^{\frac{1}{2}}. */
    if (head_is(nexp, SYM_Rational) && nexp->data.function.arg_count == 2 &&
        nexp->data.function.args[0]->type == EXPR_INTEGER &&
        nexp->data.function.args[0]->data.integer == -1 &&
        nexp->data.function.args[1]->type == EXPR_INTEGER &&
        nexp->data.function.args[1]->data.integer == 2) {
        lb_cat(b, "\\sqrt{");
        to_latex_prec(b, base, 0);
        lb_cat(b, "}");
        return;
    }
    if (alone && nexp->type == EXPR_INTEGER && nexp->data.integer == -1) {
        to_latex_prec(b, base, 0);
        return;
    }
    to_latex_maybe_paren(b, base, PREC_POW);
    /* Negate the exponent */
    if (nexp->type == EXPR_INTEGER && nexp->data.integer == -1) {
        return; /* just the base */
    }
    lb_cat(b, "^{");
    /* Render |exponent| */
    if (nexp->type == EXPR_INTEGER) {
        lb_catf(b, "%lld", (long long)-nexp->data.integer);
    } else if (head_is(nexp, SYM_Rational)) {
        /* Render as fraction: Rational[-p, q] → p/q */
        render_rational_abs_frac(b, nexp->data.function.args[0],
                                 nexp->data.function.args[1]);
    } else {
        to_latex_prec(b, nexp, PREC_ATOM); /* fallback */
    }
    lb_cat(b, "}");
}

/* =========================================================================
 * Trig / named function → LaTeX command mapping
 * ======================================================================== */

typedef struct { const char* sym; const char* latex_cmd; int paren; } FuncTeX;

/* paren=1 → wrap arg in parentheses, paren=0 → use braces (e.g. sqrt) */
static const FuncTeX FUNC_MAP[] = {
    {"Sin","\\sin",1}, {"Cos","\\cos",1}, {"Tan","\\tan",1},
    {"Csc","\\csc",1}, {"Sec","\\sec",1}, {"Cot","\\cot",1},
    {"ArcSin","\\arcsin",1}, {"ArcCos","\\arccos",1}, {"ArcTan","\\arctan",1},
    /* \arccot/\arcsec/\arccsc are not KaTeX/LaTeX builtins → \operatorname. */
    {"ArcCot","\\operatorname{arccot}",1}, {"ArcSec","\\operatorname{arcsec}",1},
    {"ArcCsc","\\operatorname{arccsc}",1},
    {"Sinh","\\sinh",1}, {"Cosh","\\cosh",1}, {"Tanh","\\tanh",1},
    /* \coth is a builtin; \sech/\csch are not → \operatorname. */
    {"Coth","\\coth",1}, {"Sech","\\operatorname{sech}",1}, {"Csch","\\operatorname{csch}",1},
    /* Inverse hyperbolics: none are LaTeX/KaTeX builtins → \operatorname. */
    {"ArcSinh","\\operatorname{arcsinh}",1}, {"ArcCosh","\\operatorname{arccosh}",1},
    {"ArcTanh","\\operatorname{arctanh}",1}, {"ArcCoth","\\operatorname{arccoth}",1},
    {"ArcSech","\\operatorname{arcsech}",1}, {"ArcCsch","\\operatorname{arccsch}",1},
    {"Log","\\ln",1},
    {"Exp","\\exp",1},
    {"Abs","\\left|%s\\right|",0},  /* special: inline arg */
    {"Sqrt","\\sqrt",0},
    {"Floor","\\lfloor %s \\rfloor",0},
    {"Ceiling","\\lceil %s \\rceil",0},
    {"GCD","\\gcd",1},
    {"LCM","\\mathrm{lcm}",1},
    {"Det","\\det",1},
    {"Tr","\\mathrm{tr}",1},
    {"Max","\\max",1},
    {"Min","\\min",1},
    {NULL,NULL,0}
};

static const FuncTeX* find_func(const char* sym) {
    for (int i = 0; FUNC_MAP[i].sym; i++)
        if (strcmp(sym, FUNC_MAP[i].sym) == 0) return &FUNC_MAP[i];
    return NULL;
}

/* =========================================================================
 * Core recursive renderer
 * ======================================================================== */

static void render_times(LBuf* b, const Expr* e, int ctx_prec);
static void render_plus (LBuf* b, const Expr* e, int ctx_prec);

/* One level of a dense buffer as {...}, recursing on rank. `idx` walks the
 * row-major buffer; ndarray_buffer_element_to_expr is the single place that
 * decides an element's HEAD, so an int64 buffer typesets as integers. */
static void to_latex_packed(LBuf* b, const Expr* a, int level, size_t* idx) {
    const NDArrayData* nd = &a->data.ndarray;
    if (level == nd->rank) {
        Expr* leaf = ndarray_buffer_element_to_expr(nd->data, (*idx)++, nd->dtype);
        to_latex_prec(b, leaf, PREC_ADD);
        expr_free(leaf);
        return;
    }
    lb_cat(b, "\\{");
    for (int64_t i = 0; i < nd->dims[level]; i++) {
        if (i) lb_cat(b, ", ");
        to_latex_packed(b, a, level + 1, idx);
    }
    lb_cat(b, "\\}");
}

/* =========================================================================
 * Selectable output: subexpression tagging
 *
 * A notebook reader selects PART of a typeset result and pastes it into a new
 * input. Typeset HTML has no usable text for that (KaTeX's spans are glyphs,
 * positioned), so the selectable StandardForm tags every subexpression it
 * renders with \htmlData{mp=K}{...} -- a data-mp="K" attribute on the span
 * KaTeX builds for it, which leaves layout and spacing untouched -- and records
 * the subexpression's InputForm as parts[K]. The front end maps a click or a
 * drag to the innermost tagged span and copies parts[K].
 *
 * Text per node makes the parts O(size x depth) in the worst case, so it is
 * budgeted: past PARTS_MAX nodes or PARTS_BYTES_MAX bytes the render is
 * abandoned and redone untagged (the result is then simply not selectable,
 * which costs nothing for the long outputs the notebook shows as text anyway).
 * ======================================================================== */

#define PARTS_MAX        4096
#define PARTS_BYTES_MAX  (256u * 1024u)

/* Record e's InputForm text; returns its index, or -1 when over budget. */
static long lb_add_part(LBuf* b, const Expr* e) {
    if (b->overflow) return -1;
    if (b->nparts >= PARTS_MAX) { b->overflow = 1; return -1; }
    char* t = expr_to_string((Expr*)e);   /* const cast: does not modify */
    if (!t) { b->overflow = 1; return -1; }
    b->parts_bytes += strlen(t);
    if (b->parts_bytes > PARTS_BYTES_MAX) { free(t); b->overflow = 1; return -1; }
    if (b->nparts == b->cap_parts) {
        size_t nc = b->cap_parts ? 2 * b->cap_parts : 32;
        char** np = realloc(b->parts, nc * sizeof(char*));
        if (!np) { free(t); b->overflow = 1; return -1; }
        b->parts = np; b->cap_parts = nc;
    }
    b->parts[b->nparts] = t;
    return (long)b->nparts++;
}

/* Node count of e, stopping as soon as it passes `cap` (a dense buffer counts
 * its elements). Lets an obviously over-budget result skip tagging up front,
 * before paying to print its full text as part 0. */
static size_t count_nodes_capped(const Expr* e, size_t cap) {
    if (!e) return 0;
    if (e->type == EXPR_NDARRAY) {
        size_t n = 1;
        for (int i = 0; i < e->data.ndarray.rank && n <= cap; i++)
            n *= (size_t)e->data.ndarray.dims[i];
        return n + 1;
    }
    if (e->type != EXPR_FUNCTION) return 1;
    size_t n = 1 + count_nodes_capped(e->data.function.head, cap);
    for (size_t i = 0; i < e->data.function.arg_count && n <= cap; i++)
        n += count_nodes_capped(e->data.function.args[i], cap - n + 1);
    return n;
}

static void to_latex_node(LBuf* b, const Expr* e, int ctx_prec);
static Expr* user_rule_boxes(LBuf* b, const Expr* e, int ctx_prec, int slot);
static void render_box(LBuf* b, const Expr* e, unsigned depth);
static int  is_negative_term(const Expr* e);
static void render_negate(LBuf* b, const Expr* e);

/* The argument list of a call, `[a, b, ...]`, in the buffer's notation.
 * StandardForm brackets grow with the arguments (Sin[1/2] must not clip its
 * fraction) and are braced so KaTeX sees an ordinary atom: a bare
 * \left...\right is an "inner" one, which it sets a thin space away from the
 * name (`Sin [x]`). */
static void render_call_brackets(LBuf* b, const Expr** args, size_t argc) {
    lb_cat(b, b->std ? "{\\left[" : "[");
    for (size_t i = 0; i < argc; i++) {
        if (i) lb_cat(b, ", ");
        to_latex_prec(b, args[i], 0);
    }
    lb_cat(b, b->std ? "\\right]}" : "]");
}

/* Every recursive render goes through here, so tagging covers every node the
 * renderers visit -- including the display temporaries some build (the
 * positive part of a subtracted term, a packed-array element), whose text is
 * then exactly what is on screen. */
static void to_latex_prec(LBuf* b, const Expr* e, int ctx_prec) {
    int slot = b->slot, script_base = b->script_base;
    b->slot = SLOT_FROM_PREC;
    b->script_base = 0;
    int held = head_is(e, SYM_HoldPattern);
    b->held_pattern += held;
    Expr* boxes = user_rule_boxes(b, e, ctx_prec, slot);
    /* TeX sets an exponent above a subscript only when both are on one atom,
     * and a tag would make the subscripted base an atom of its own. So
     * Subscript[x, i] in Subscript[x, i]^2 has no tag; its parts and the
     * power keep theirs. */
    int merge = script_base &&
        (boxes ? head_is(boxes, SYM_SubscriptBox)
               : head_is(e, SYM_Subscript) && e->data.function.arg_count >= 2);
    long k = b->annot && b->s && e && !merge ? lb_add_part(b, e) : -1;
    if (k >= 0) lb_catf(b, "\\htmlData{mp=%ld}{", k);
    if (boxes) {
        b->user_boxes++;
        render_box(b, boxes, 0);
        b->user_boxes--;
        expr_free(boxes);
    }
    else to_latex_node(b, e, ctx_prec);
    b->held_pattern -= held;
    if (k >= 0) lb_cat(b, "}");
}

/* The first n bytes of t as upright text, whatever TeX makes of them. */
static void render_text(LBuf* b, const char* t, size_t n) {
    lb_cat(b, "\\text{");
    for (size_t i = 0; i < n; i++) {
        /* A quote or backslash inside a string's box is still escaped. */
        if (t[i] == '\\' && i + 1 < n && (t[i + 1] == '"' || t[i + 1] == '\\')) i++;
        switch (t[i]) {
            case '\\': lb_cat(b, "\\textbackslash{}"); break;
            case '^':  lb_cat(b, "\\textasciicircum{}"); break;
            case '~':  lb_cat(b, "\\textasciitilde{}"); break;
            case '{': case '}': case '$': case '%': case '_': case '#': case '&':
                lb_catf(b, "\\%c", t[i]); break;
            default: lb_catf(b, "%c", t[i]); break;
        }
    }
    lb_cat(b, "}");
}

static int is_name_token(const char* t) {
    if (!isalpha((unsigned char)*t)) return 0;
    for (; *t; t++)
        if (!isalnum((unsigned char)*t) && *t != '$' && *t != '`') return 0;
    return 1;
}

/* Names TraditionalForm boxes write that TeX sets as upright operators. */
static int is_tex_function(const char* t) {
    static const char* const names[] = {
        "sin", "cos", "tan", "cot", "sec", "csc", "sinh", "cosh", "tanh", "coth",
        "log", "exp", "max", "min", "lim", "det", "gcd"};
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
        if (!strcmp(t, names[i])) return 1;
    return 0;
}

/* One slot of a script: a box, or an expression in the selectable form. A
 * string there is a label and is shown without quotes. */
static void render_script_part(LBuf* b, const Expr* e, int box, unsigned depth) {
    if (box) render_box(b, e, depth);
    else if (e->type == EXPR_STRING) render_text(b, e->data.string, strlen(e->data.string));
    else to_latex_prec(b, e, 0);
}

static void render_accent(LBuf* b, const AccentTeX* accent, const Expr* base, int box, unsigned depth) {
    lb_catf(b, "%s{", is_narrow(base) ? accent->tex : accent->wide);
    render_script_part(b, base, box, depth);
    lb_cat(b, "}");
}

/* Scripts and accents, as heads (box == 0) or as boxes. Returns 0 for
 * anything else. */
static int render_script(LBuf* b, const Expr* e, int box, unsigned depth) {
    const char* h = e->data.function.head->data.symbol.name;
    const Expr* const* a = (const Expr* const*)e->data.function.args;
    size_t n = e->data.function.arg_count;
    if (!box && n == 1) {
        const AccentTeX* accent = find_accent(h);
        if (accent) render_accent(b, accent, a[0], 0, depth);
        return accent != NULL;
    }
    size_t hl = strlen(h);
    int is_box = hl > 3 && !strcmp(h + hl - 3, "Box");
    const ScriptTeX* s = is_box == box ? find_script(h, n) : NULL;
    if (!s) return 0;
    /* A lone accent character over a base is that accent, for the box and for
     * Overscript[x, "^"] alike. */
    if (s->stacked && !(s->under && s->over) && a[1]->type == EXPR_STRING) {
        const AccentTeX* accent = find_accent(
            box_accent_head(s->over ? "OverscriptBox" : "UnderscriptBox", a[1]->data.string));
        if (accent) { render_accent(b, accent, a[0], box, depth); return 1; }
    }
    if (s->stacked) {
        if (s->over)  { lb_cat(b, "\\overset{");  render_script_part(b, a[s->over], box, depth);  lb_cat(b, "}{"); }
        if (s->under) { lb_cat(b, "\\underset{"); render_script_part(b, a[s->under], box, depth); lb_cat(b, "}{"); }
        render_script_part(b, a[0], box, depth);
        lb_cat(b, s->over && s->under ? "}}" : "}");
        return 1;
    }
    lb_cat(b, "{");
    if (box || a[0]->type == EXPR_STRING) render_script_part(b, a[0], box, depth);
    else { b->slot = BOX_CONTEXT_POWER; to_latex_maybe_paren(b, a[0], PREC_POW + 1); }
    lb_cat(b, "}");
    if (s->under) {
        lb_cat(b, "_{");
        size_t last = box || s->over ? (size_t)s->under : n - 1;
        for (size_t i = (size_t)s->under; i <= last; i++) {
            if (i > (size_t)s->under) lb_cat(b, ",");
            render_script_part(b, a[i], box, depth);
        }
        lb_cat(b, "}");
    }
    if (s->over) { lb_cat(b, "^{"); render_script_part(b, a[s->over], box, depth); lb_cat(b, "}"); }
    return 1;
}

/* Built-in templates the box writer produces, by tag; #1 and #2 are slots. */
static const struct { const char* tag; size_t argc; const char* tex; } TEMPLATE_MAP[] = {
    {"Superscript", 2, "{#1}^{#2}"},      {"Inverse", 1, "{#1}^{-1}"},
    {"Abs", 1, "\\left|#1\\right|"},      {"Norm", 1, "\\left\\|#1\\right\\|"},
    {"Floor", 1, "\\left\\lfloor #1\\right\\rfloor "},
    {"Ceiling", 1, "\\left\\lceil #1\\right\\rceil "},
    {"Binomial", 2, "\\binom{#1}{#2}"},   {"Mod", 2, "#1\\bmod #2"},
    {"Gamma", 1, "\\Gamma (#1)"},        {"Zeta", 1, "\\zeta (#1)"},
    {"BesselJ", 2, "J_{#1}(#2)"},
};

/* A TemplateBox with no DisplayFunction of its own. */
static void render_template(LBuf* b, const char* tag, Expr** v, size_t n, unsigned depth) {
    for (size_t i = 0; i < sizeof TEMPLATE_MAP / sizeof TEMPLATE_MAP[0]; i++) {
        if (n != TEMPLATE_MAP[i].argc || strcmp(tag, TEMPLATE_MAP[i].tag)) continue;
        for (const char* p = TEMPLATE_MAP[i].tex; *p; p++) {
            if (*p == '#') render_box(b, v[*++p - '1'], depth);
            else lb_catf(b, "%c", *p);
        }
        return;
    }
    if (!n) { render_text(b, tag, strlen(tag)); return; }   /* Reals, ... */
    /* Row[list, sep]: the separator leads (twice for a string separator). */
    size_t first = !strcmp(tag, "RowWithSeparators") ? 2 : !strcmp(tag, "RowWithSeparator") ? 1 : 0;
    if (first > n) first = 0;
    int plain = !strcmp(tag, "RowDefault");
    for (size_t i = first; i < n; i++) {
        if (i > first && !plain) {
            if (first) render_box(b, v[first - 1], depth);
            else lb_cat(b, ",");
        }
        render_box(b, v[i], depth);
    }
}

/* True when token is a number with a precision mark or an exponent and
 * nothing else: digits[.digits][`[`][digits[.digits]][*^[+-]digits], with at
 * least one of ` and *^. *digits is set to the length of the mantissa and
 * *exponent to the offset of the exponent's sign or first digit (0 for none).
 * Anything else ("2*x", or text after *^) is an ordinary token and is escaped
 * character by character: it must never reach the TeX source verbatim. */
static int number_mark_token(const char* t, size_t* digits, size_t* exponent) {
    size_t i = 0;
    *exponent = 0;
    while (isdigit((unsigned char)t[i])) i++;
    if (!i) return 0;
    if (t[i] == '.') { i++; while (isdigit((unsigned char)t[i])) i++; }
    *digits = i;
    int marked = 0;
    if (t[i] == '`') {
        marked = 1;
        i++;
        if (t[i] == '`') i++;
        if (isdigit((unsigned char)t[i])) {
            while (isdigit((unsigned char)t[i])) i++;
            if (t[i] == '.') { i++; while (isdigit((unsigned char)t[i])) i++; }
        }
    }
    if (t[i] == '*' && t[i + 1] == '^') {
        size_t start = i + 2, j = start;
        if (t[j] == '+' || t[j] == '-') j++;
        if (!isdigit((unsigned char)t[j])) return 0;
        while (isdigit((unsigned char)t[j])) j++;
        *exponent = start;
        marked = 1;
        i = j;
    }
    return marked && !t[i];
}

/* Box strings are literal tokens, never TeX source. Do not use the input
 * interpretation here: it can differ completely from the visible text. */
static void render_box_token(LBuf* b, const char* token) {
    size_t len = strlen(token);
    /* "\"text\"" is the box of a string: its characters, set as text. */
    if (len >= 2 && token[0] == '"' && token[len - 1] == '"') {
        render_text(b, token + 1, len - 2);
        return;
    }
    if (is_name_token(token)) {
        if (b->std) { lb_cat_mathrm_name(b, token); return; }
        if (is_tex_function(token)) { lb_catf(b, "\\%s ", token); return; }
    }
    size_t digits, exponent;
    if (number_mark_token(token, &digits, &exponent)) {
        /* A machine or arbitrary-precision number, 1.5`20.*^7: its digits,
         * without the precision mark, and the exponent as a power of ten. */
        for (size_t i = 0; i < digits; i++) lb_catf(b, "%c", token[i]);
        if (exponent) lb_catf(b, "\\times 10^{%s}", token + exponent);
        return;
    }
    for (const char* p = token; *p; p++) {
        if (!strncmp(p, "\xe2\x81\xa0", 3)) { p += 2; continue; }   /* \[NoBreak] */
        switch (*p) {
            case '\\': lb_cat(b,"\\backslash{}"); break;
            case '^': lb_cat(b,"\\text{\\textasciicircum{}}"); break;
            case '~': lb_cat(b,"\\text{\\textasciitilde{}}"); break;
            case ' ': lb_cat(b,"\\,"); break;
            case '\n': case '\r': case '\t': lb_cat(b," "); break;
            case '{': case '}': case '$': case '%': case '_': case '#': case '&':
                lb_catf(b,"\\%c",*p); break;
            default: lb_catf(b,"%c",*p); break;
        }
    }
}

static void render_box(LBuf* b, const Expr* e, unsigned depth) {
    if (depth >= FORMAT_DEPTH_LIMIT || mth_stack_low()) { lb_cat(b,"\\ldots"); return; }
    if (e->type == EXPR_STRING) { render_box_token(b,e->data.string); return; }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) {
        to_latex_prec(b,e,0);
        return;
    }
    const char* h = e->data.function.head->data.symbol.name;
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    depth++;
    if (n && (h == SYM_TagBox || h == SYM_FormBox || !strcmp(h,"StyleBox") ||
              !strcmp(h,"InterpretationBox") || !strcmp(h,"TooltipBox"))) {
        render_box(b,a[0],depth);
        return;
    }
    if (h == SYM_RowBox && n == 1 && head_is(a[0],SYM_List)) {
        for (size_t i = 0; i < a[0]->data.function.arg_count; i++)
            render_box(b,a[0]->data.function.args[i],depth);
        return;
    }
    if (h == SYM_TemplateBox && n >= 2 && head_is(a[0],SYM_List)) {
        for (size_t i = 2; i < n; i++) {
            if ((!head_is(a[i],SYM_Rule) && !head_is(a[i],SYM_RuleDelayed)) ||
                a[i]->data.function.arg_count != 2) continue;
            Expr** opt = a[i]->data.function.args;
            if (opt[0]->type != EXPR_SYMBOL || strcmp(opt[0]->data.symbol.name,"DisplayFunction")) continue;
            Expr* body = box_fill_slots(opt[1],a[0]);
            if (body) {
                render_box(b,body,depth);
                expr_free(body);
                return;
            }
            break;
        }
        /* With no usable display rule, show the slots and never the code. */
        render_template(b,a[1]->type == EXPR_STRING ? a[1]->data.string : "",
                        a[0]->data.function.args,a[0]->data.function.arg_count,depth);
        return;
    }
    if ((h == SYM_FractionBox && n >= 2) || (h == SYM_SqrtBox && n)) {
        lb_cat(b,h == SYM_FractionBox ? "\\frac{" : "\\sqrt{");
        render_box(b,a[0],depth);
        if (h == SYM_FractionBox) { lb_cat(b,"}{"); render_box(b,a[1],depth); }
        lb_cat(b,"}");
        return;
    }
    if (h == SYM_RadicalBox && n >= 2) {
        lb_cat(b,"\\sqrt["); render_box(b,a[1],depth);
        lb_cat(b,"]{"); render_box(b,a[0],depth); lb_cat(b,"}");
        return;
    }
    if (render_script(b,e,1,depth)) return;
    if (h == SYM_GridBox && n && head_is(a[0],SYM_List)) {
        lb_cat(b,"\\begin{matrix}");
        for (size_t i = 0; i < a[0]->data.function.arg_count; i++) {
            Expr* row = a[0]->data.function.args[i];
            if (!head_is(row,SYM_List)) continue;
            if (i) lb_cat(b,"\\\\");
            for (size_t j = 0; j < row->data.function.arg_count; j++) {
                if (j) lb_cat(b,"&");
                render_box(b,row->data.function.args[j],depth);
            }
        }
        lb_cat(b,"\\end{matrix}");
        return;
    }
    /* Not a box at all (MakeBoxes[f[x_], _] := x gives f[f[a]] the "boxes"
     * f[a]): a value, shown as one. An unknown box keeps its placeholder. */
    size_t hl = strlen(h);
    if (hl < 3 || strcmp(h + hl - 3, "Box")) { to_latex_prec(b,e,0); return; }
    lb_cat(b,"\\square");
}

/* The boxes (owned) of e under the user's MakeBoxes or Format rule for the
 * current notation, or NULL when no rule applies. */
static Expr* user_rule_boxes(LBuf* b, const Expr* e, int ctx_prec, int slot) {
    if (!b->s || !e || b->held_pattern || b->user_boxes) return NULL;
    if (slot == SLOT_FROM_PREC)
        slot = ctx_prec <= 0 ? BOX_CONTEXT_NONE :
               ctx_prec <= PREC_ADD ? BOX_CONTEXT_SUM : BOX_CONTEXT_PRODUCT;
    return boxes_user_display(e, b->std ? SYM_StandardForm : SYM_TraditionalForm,
                              (BoxContext)slot);
}

static void render_notation(LBuf* b, const NotationRule* rule, const Expr* e, int ctx_prec) {
    Expr** a = e->data.function.args;
    if (rule->kind == NOTATION_ANGLE || rule->kind == NOTATION_PAREN) {
        bool angle = rule->kind == NOTATION_ANGLE;
        lb_cat(b,angle ? "\\left\\langle " : "\\left(");
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (i) lb_cat(b,",");
            to_latex_prec(b,a[i],0);
        }
        lb_cat(b,angle ? "\\right\\rangle" : "\\right)");
        return;
    }
    size_t n = e->data.function.arg_count;
    if (rule->kind == NOTATION_COORDINATE) {     /* a declared atom: its spelling */
        render_box_token(b,rule->token);
        return;
    }
    /* notation_writer admits a one-argument superscript and prefix and a
     * two-argument infix/neighbour; any other shape is not this notation's. */
    bool prefix = rule->kind == NOTATION_PREFIX;
    bool script = rule->kind == NOTATION_SUPERSCRIPT;
    if (n < 1 || (!prefix && !script && n < 2)) return;
    /* The operands' rendering may run user formatting that removes this
     * declaration, freeing `rule`: read the token first and keep the
     * declaration tree (which owns the token's text) alive, as print.c does. */
    const char* token = rule->token;
    Expr* hold = expr_copy(rule->declaration);
    int p = prefix ? PREC_MUL + 1 : script ? PREC_POW : rule->precedence > 3500 ? PREC_MUL : PREC_ADD;
    if (ctx_prec > p) lb_cat(b,"\\left(");
    if (prefix) {
        lb_cat(b,"\\nabla ");
        if (!strcmp(token,"∇·")) lb_cat(b,"\\cdot ");
        else if (!strcmp(token,"∇×")) lb_cat(b,"\\times ");
        else if (!strcmp(token,"∇²")) lb_cat(b,"^{2}");
        to_latex_prec(b,a[0],p);
    } else if (script) {
        to_latex_prec(b,a[0],p + 1);
        lb_cat(b,"^{");
        render_box_token(b,token);
        lb_cat(b,"}");
    } else {
        to_latex_prec(b,a[0],p);
        lb_cat(b,"\\mathbin{");
        render_box_token(b,token);
        lb_cat(b,"}");
        to_latex_prec(b,a[1],p+1);
    }
    if (ctx_prec > p) lb_cat(b,"\\right)");
    expr_free(hold);
}

static void to_latex_node(LBuf* b, const Expr* e, int ctx_prec) {
    if (!b->s || !e) return;

    /* ---- Atoms ---- */
    if (e->type == EXPR_INTEGER) {
        if (e->data.integer < 0 && ctx_prec > PREC_ADD) {
            lb_cat(b, "(");
            lb_catf(b, "%lld", (long long)e->data.integer);
            lb_cat(b, ")");
        } else {
            lb_catf(b, "%lld", (long long)e->data.integer);
        }
        return;
    }
    if (is_real_atom(e)) {
        lb_cat_real(b, e, 0);
        return;
    }
    if (e->type == EXPR_BIGINT) {
        char* s = mpz_get_str(NULL, 10, e->data.bigint);
        lb_cat(b, s);
        mth_gmp_str_free(s);
        return;
    }
    if (e->type == EXPR_SYMBOL) {
        render_symbol(b, e->data.symbol.name);
        return;
    }
    if (e->type == EXPR_STRING) {
        /* Use a directional quote pair so the opening quote is a left double
         * quote: a straight " renders as a closing quote in the math font, so
         * "apples" would show as ”apples”. U+201C / U+201D give “apples”. */
        lb_cat(b, "\\text{\xe2\x80\x9c");
        lb_cat(b, e->data.string);
        lb_cat(b, "\xe2\x80\x9d}");
        return;
    }

    /* ---- A LinkedList / PVector: its summary Name[<n>], from the ds_ops row ---- */
    if (e->type == EXPR_PVEC || e->type == EXPR_LINKEDLIST) {
        const DsOps* o = ds_ops(e->type);
        char buf[128];
        snprintf(buf, sizeof buf, "\\text{%s}\\left[\\langle %" PRId64 "\\rangle \\right]",
                 o->name, o->length(e));
        lb_cat(b, buf);
        return;
    }

    /* ---- A SparseArray: its summary, SparseArray[<n>, dims] ---- */
    if (e->type == EXPR_SPARSE) {
        const SparseArray* sa = e->data.sparse;
        char buf[128];
        snprintf(buf, sizeof buf, "\\text{SparseArray}\\left[\\langle %" PRId64 "\\rangle ,\\{", sp_nnz(sa));
        lb_cat(b, buf);
        for (int k = 0; k < sa->rank; k++) {
            snprintf(buf, sizeof buf, k ? ",%" PRId64 : "%" PRId64, sa->dims[k]);
            lb_cat(b, buf);
        }
        lb_cat(b, "\\}\\right]");
        return;
    }

    /* ---- A dense buffer: packed List, or an explicit NDArray[...] ----
     * Streamed from the buffer one element at a time, the same way print.c does
     * it, so a 10^6-element value does not materialise 10^6 Expr nodes just to
     * be typeset. Without this arm the LaTeX came back EMPTY for every packed
     * result (and always had for a visible NDArray[...]), because the
     * EXPR_FUNCTION test below is the printer's only gate. */
    if (e->type == EXPR_NDARRAY) {
        bool visible = (e->data.ndarray.present_as == NDA_HEAD_NDARRAY);
        if (visible) lb_cat(b, "\\text{NDArray}\\left[");
        size_t idx = 0;
        to_latex_packed(b, e, 0, &idx);
        if (visible) lb_cat(b, "\\right]");
        return;
    }

    if (e->type != EXPR_FUNCTION) return;

    if (notation_rules) {
        const NotationRule* rule = notation_writer(e);
        if (rule) { render_notation(b,rule,e,ctx_prec); return; }
    }

    const Expr* head = e->data.function.head;
    size_t argc = e->data.function.arg_count;
    const Expr** args = (const Expr**)e->data.function.args;

    if (head->type == EXPR_SYMBOL && argc) {
        const char* h = head->data.symbol.name;
        if (!strcmp(h,"RawBoxes") || !strcmp(h,"DisplayForm")) {
            render_box(b,args[0],0);
            return;
        }
        if (!strcmp(h,"Interpretation") || !strcmp(h,"Tooltip")) {
            to_latex_prec(b,args[0],ctx_prec);
            return;
        }
        if (render_script(b,e,0,0)) return;
    }

    /* ---- Derivatives (issue #238) ----
     * Derivative[1][f] is f', Derivative[1, 1][f] is f^{(1,1)}, and a call of
     * one, Derivative[1][y][x], is that followed by the arguments in the same
     * brackets as any other call -- not the FullForm `Derivative[1][y][x]`
     * that the non-symbol-head fallback below would print. */
    {
        const Expr* fn = NULL;
        char* mark = latex_derivative_mark(e, &fn);
        if (mark) {
            if (fn->type == EXPR_SYMBOL) {
                render_symbol(b, fn->data.symbol.name);
            } else {             /* (#^2 &)', (f[a])': a bracketed operand */
                lb_cat(b, "\\left(");
                to_latex_prec(b, fn, 0);
                lb_cat(b, "\\right)");
            }
            lb_cat(b, mark);
            free(mark);
            return;
        }
        if (latex_is_derivative(head)) {
            to_latex_prec(b, head, PREC_ATOM);   /* f' via the arm above */
            render_call_brackets(b, args, argc);
            return;
        }
    }

    if (!head || head->type != EXPR_SYMBOL) goto fallback;
    const char* hname = head->data.symbol.name;

    /* ---- HoldForm[x] → x (transparent) ----
     * HoldForm suppresses evaluation but is invisible when printed; it must
     * render its argument at the enclosing precedence, exactly as the plain
     * printer does (print.c). Trace[expr] wraps each step in HoldForm, so
     * without this the notebook LaTeX would leak "HoldForm[...]". */
    if (hname == SYM_HoldForm && argc == 1) {
        to_latex_prec(b, args[0], ctx_prec);
        return;
    }

    /* ---- TraditionalForm[x] / StandardForm[x] → x, in that notation ----
     * Display wrappers: invisible themselves, they switch the notation for
     * their subtree only, so `{Sin[x], TraditionalForm[Sin[x]]}` typesets as
     * {Sin[x], sin(x)} in StandardForm. Restored on the way out. */
    if ((hname == SYM_TraditionalForm || hname == SYM_StandardForm) && argc == 1) {
        int saved = b->std;
        b->std = (hname == SYM_StandardForm);
        to_latex_prec(b, args[0], ctx_prec);
        b->std = saved;
        return;
    }

    /* ---- SeriesData[...] → a0 + a1 (x-x0) + ... + O[x-x0]^n ----
     * SeriesData is an inert head that must display as the sum it represents,
     * not as the literal 6-argument container. The plain printer (print.c)
     * builds an equivalent Plus/Times/Power/O tree and delegates; we call the
     * same shared builder so the notebook LaTeX matches the CLI exactly (gh
     * #22). A NULL result (unrenderable shape) falls through to generic. */
    if (hname == SYM_SeriesData && argc == 6) {
        Expr* disp = series_data_to_display_expr((Expr*)e);
        if (disp) {
            to_latex_prec(b, disp, ctx_prec);
            expr_free(disp);
            return;
        }
    }

    /* ---- Rational[p, q] ---- */
    if (hname == SYM_Rational && argc == 2) {
        if (args[0]->type == EXPR_INTEGER || args[0]->type == EXPR_BIGINT) {
            /* \frac{-p}{q}: the sign stays in the numerator, as before. */
            lb_cat(b, "\\frac{");
            if (int_is_negative(args[0])) lb_cat(b, "-");
            lb_cat_abs_int(b, args[0]);
            lb_cat(b, "}{");
            to_latex_prec(b, args[1], PREC_ATOM);
            lb_cat(b, "}");
            return;
        }
    }

    /* ---- Complex[a, b] → a + b i ---- */
    if (hname == SYM_Complex && argc == 2) {
        /* a - b i for a negative imaginary part (was "a+-b i"); an exact 0 real
         * part and an exact unit imaginary part are left out, as for I. */
        const Expr* re = args[0];
        const Expr* im = args[1];
        int neg  = is_negative_term(im);
        int unit = im->type == EXPR_INTEGER &&
                   (im->data.integer == 1 || im->data.integer == -1);
        if (!(re->type == EXPR_INTEGER && re->data.integer == 0)) {
            to_latex_prec(b, re, PREC_ADD);
            lb_cat(b, neg ? "-" : "+");
        } else if (neg) {
            lb_cat(b, "-");
        }
        if (!unit) {
            if (neg) render_negate(b, im);
            else     to_latex_prec(b, im, PREC_MUL);
            if (b->std) lb_cat(b, "\\,");
        }
        render_symbol(b, "I");
        return;
    }

    /* ---- C[k] → c_k : the DSolve/Reduce/Integrate generated constant of
     * integration, matching Mathematica's TeXForm (c_1, c_2, ...) and the
     * CLI TeX renderer (print.c). A single-character subscript stays bare;
     * anything longer is braced so LaTeX groups the whole subscript. */
    if (!b->std && hname == SYM_C && argc == 1) {
        const Expr* sub = args[0];
        int bare = (sub->type == EXPR_INTEGER
                    && sub->data.integer >= 0 && sub->data.integer <= 9)
                || (sub->type == EXPR_SYMBOL && strlen(sub->data.symbol.name) == 1);
        if (b->annot) bare = 0;   /* c_\htmlData{..}{1} is not a subscript */
        lb_cat(b, "c_");
        if (!bare) lb_cat(b, "{");
        to_latex_prec(b, sub, PREC_ATOM);
        if (!bare) lb_cat(b, "}");
        return;
    }

    /* ---- The loose infix operators: a -> b, x == 1, a && b, ... ----
     * Above Plus so the whole ladder reads loosest-first. Each operand is
     * bracketed only when it is looser than the operator holding it. */
    {
        const InfixTeX* op = find_infix(hname);
        if (op && argc >= 2) {
            for (size_t i = 0; i < argc; i++) {
                if (i) lb_cat(b, infix_tex(b, op));
                to_latex_operand(b, args[i], op->prec + 1);
            }
            return;
        }
    }

    /* ---- Not[a] → \neg a ---- */
    if (hname == SYM_Not && argc == 1) {
        lb_cat(b, b->std ? "!" : "\\neg ");
        to_latex_operand(b, args[0], PREC_NOT + 1);
        return;
    }

    /* ---- Inequality[v0, op0, v1, op1, v2, ...] → a < b <= c ----
     * The chained form `1 < x < 2` parses to this rather than to nested Less,
     * and Reduce returns it, so without this arm an interval printed as
     * `Inequality[1, Less, x, Less, 2]`. The odd positions are operator SYMBOLS,
     * looked up in the same table as the two-argument heads. */
    if (hname == SYM_Inequality && argc >= 3 && (argc % 2) == 1) {
        for (size_t i = 0; i < argc; i++) {
            if (i % 2 == 0) {
                to_latex_operand(b, args[i], PREC_REL + 1);
            } else {
                const InfixTeX* rel = args[i]->type == EXPR_SYMBOL
                    ? find_infix(args[i]->data.symbol.name) : NULL;
                /* An unrecognised relation is still better spelled out than
                   dropped, which would invert the meaning of the chain. */
                lb_cat(b, rel ? infix_tex(b, rel) : "\\,?\\,");
            }
        }
        return;
    }

    /* ---- Plus[...] ---- */
    if (hname == SYM_Plus && argc >= 1) {
        render_plus(b, e, ctx_prec);
        return;
    }

    /* ---- Times[...] ---- */
    if (hname == SYM_Times && argc >= 1) {
        render_times(b, e, ctx_prec);
        return;
    }

    /* ---- Power[base, exp] ---- */
    if (hname == SYM_Power && argc == 2) {
        const Expr* base = args[0];
        const Expr* exp  = args[1];
        /* Power[x, -1] → \frac{1}{x} */
        if (exp->type == EXPR_INTEGER && exp->data.integer == -1) {
            lb_cat(b, "\\frac{1}{");
            to_latex_prec(b, base, 0);   /* the brace group is the grouping */
            lb_cat(b, "}");
            return;
        }

        /* Power[x, Rational[1, 2]] → \sqrt{x} */
        if (head_is(exp, SYM_Rational) && exp->data.function.arg_count == 2) {
            const Expr* p = exp->data.function.args[0];
            const Expr* q = exp->data.function.args[1];
            if (p->type == EXPR_INTEGER && p->data.integer == 1) {
                if (q->type == EXPR_INTEGER && q->data.integer == 2) {
                    /* The radical groups its body: no brackets inside it
                     * (Sqrt[1 + x] is √(1+x) drawn as a radical, not √((1+x))). */
                    lb_cat(b, "\\sqrt{");
                    to_latex_prec(b, base, 0);
                    lb_cat(b, "}");
                    return;
                }
                /* n-th root. StandardForm has no surd: x^(1/3) stays a
                 * power, as Mathematica shows it; only Sqrt is a radical. */
                if (b->std) goto general_power;
                lb_cat(b, "\\sqrt[");
                to_latex_prec(b, q, PREC_ATOM);
                lb_cat(b, "]{");
                to_latex_prec(b, base, 0);
                lb_cat(b, "}");
                return;
            }
        }

        /* Power[E, x] → e^{x} */
        if (!b->std && base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E) {
            lb_cat(b, "e^{");
            b->slot = BOX_CONTEXT_NONE;
            to_latex_prec(b, exp, PREC_ATOM);
            lb_cat(b, "}");
            return;
        }

        /* General Power[base, exp] → base^{exp} */
    general_power:
        if (latex_is_derivative(base)) {
            /* (f^{(3)})^{2}: a bare derivative's mark is itself a superscript
             * (or primes), so it is bracketed -- f^{(3)}^{2} is not even TeX. */
            lb_cat(b, "\\left(");
            to_latex_prec(b, base, 0);
            lb_cat(b, "\\right)");
        } else {
            b->slot = BOX_CONTEXT_POWER;
            b->script_base = 1;
            to_latex_maybe_paren(b, base, PREC_POW + 1); /* base needs parens if lower prec */
        }
        lb_cat(b, "^{");
        b->slot = BOX_CONTEXT_NONE;   /* the brace groups the exponent */
        to_latex_prec(b, exp, PREC_ATOM);
        lb_cat(b, "}");
        return;
    }

    /* ---- Sqrt[x] ---- */
    if (hname == SYM_Sqrt && argc == 1) {
        lb_cat(b, "\\sqrt{");
        to_latex_prec(b, args[0], 0);
        lb_cat(b, "}");
        return;
    }

    /* ---- List[a, b, ...] → {a, b, ...} ---- */
    if (hname == SYM_List) {
        lb_cat(b, "\\{");
        for (size_t i = 0; i < argc; i++) {
            if (i) lb_cat(b, ", ");
            to_latex_prec(b, args[i], PREC_ADD);
        }
        lb_cat(b, "\\}");
        return;
    }

    /* ---- Association[k->v, ...] → ⟨| k → v, ... |⟩ ---- */
    if (hname == SYM_Association) {
        bool all_rules = true;
        for (size_t i = 0; i < argc; i++) {
            const Expr* r = args[i];
            if (!((head_is(r, SYM_Rule) || head_is(r, SYM_RuleDelayed)) &&
                  r->data.function.arg_count == 2)) { all_rules = false; break; }
        }
      if (all_rules) {
        lb_cat(b, "\\left\\langle\\!\\left|\\, ");
        for (size_t i = 0; i < argc; i++) {
            if (i) lb_cat(b, ",\\; ");
            const Expr* rule = args[i];
            if ((head_is(rule, SYM_Rule) || head_is(rule, SYM_RuleDelayed)) &&
                rule->data.function.arg_count == 2) {
                to_latex_prec(b, rule->data.function.args[0], PREC_ATOM);
                lb_cat(b, " \\to ");
                to_latex_prec(b, rule->data.function.args[1], PREC_ADD);
            } else {
                to_latex_prec(b, rule, PREC_ADD);
            }
        }
        lb_cat(b, "\\, \\right|\\!\\right\\rangle");
        return;
      }
      /* else fall through to generic head[args] printing below */
    }

    /* ---- Factorial[n] → n! ---- */
    if (hname == SYM_Factorial && argc == 1) {
        to_latex_maybe_paren(b, args[0], PREC_POW);
        lb_cat(b, "!");
        return;
    }

    /* ---- Binomial[n, k] ---- */
    if (!b->std && hname == SYM_Binomial && argc == 2) {
        lb_cat(b, "\\binom{");
        to_latex_prec(b, args[0], PREC_ATOM);
        lb_cat(b, "}{");
        to_latex_prec(b, args[1], PREC_ATOM);
        lb_cat(b, "}");
        return;
    }

    /* ---- Sum[f, {n, a, b}] ---- */
    if (hname == SYM_Sum && argc == 2 && head_is(args[1], SYM_List)
            && args[1]->data.function.arg_count == 3) {
        const Expr* iter = args[1];
        lb_cat(b, "\\sum_{");
        to_latex_prec(b, iter->data.function.args[0], PREC_ATOM);
        lb_cat(b, "=");
        to_latex_prec(b, iter->data.function.args[1], PREC_ATOM);
        lb_cat(b, "}^{");
        to_latex_prec(b, iter->data.function.args[2], PREC_ATOM);
        lb_cat(b, "} ");
        to_latex_prec(b, args[0], PREC_ADD);
        return;
    }

    /* ---- Product[f, {n, a, b}] ---- */
    if (hname == SYM_Product && argc == 2 && head_is(args[1], SYM_List)
            && args[1]->data.function.arg_count == 3) {
        const Expr* iter = args[1];
        lb_cat(b, "\\prod_{");
        to_latex_prec(b, iter->data.function.args[0], PREC_ATOM);
        lb_cat(b, "=");
        to_latex_prec(b, iter->data.function.args[1], PREC_ATOM);
        lb_cat(b, "}^{");
        to_latex_prec(b, iter->data.function.args[2], PREC_ATOM);
        lb_cat(b, "} ");
        to_latex_prec(b, args[0], PREC_ADD);
        return;
    }

    /* ---- Integrate[f, {x, a, b}] ---- */
    if (hname == SYM_Integrate && argc == 2) {
        if (head_is(args[1], SYM_List) && args[1]->data.function.arg_count == 3) {
            const Expr* iter = args[1];
            lb_cat(b, "\\int_{");
            to_latex_prec(b, iter->data.function.args[1], PREC_ATOM);
            lb_cat(b, "}^{");
            to_latex_prec(b, iter->data.function.args[2], PREC_ATOM);
            lb_cat(b, "} ");
            to_latex_prec(b, args[0], PREC_MUL);
            lb_cat(b, b->std ? "\\,\xe2\x85\x86" : "\\,d");   /* StandardForm: ⅆ */
            to_latex_prec(b, iter->data.function.args[0], PREC_ATOM);
        } else {
            lb_cat(b, "\\int ");
            to_latex_prec(b, args[0], PREC_MUL);
            lb_cat(b, b->std ? "\\,\xe2\x85\x86" : "\\,d");   /* StandardForm: ⅆ */
            to_latex_prec(b, args[1], PREC_ATOM);
        }
        return;
    }

    /* ---- D[f, x] → f' or \frac{d}{dx} f ---- */
    if (!b->std && hname == SYM_D && argc == 2) {
        lb_cat(b, "\\frac{d}{d");
        to_latex_prec(b, args[1], PREC_ATOM);
        lb_cat(b, "}\\left(");
        to_latex_prec(b, args[0], PREC_ADD);
        lb_cat(b, "\\right)");
        return;
    }

    /* ---- Limit[f, x->a] ---- */
    if (hname == SYM_Limit && argc >= 2) {
        const Expr* rule = args[1];
        lb_cat(b, "\\lim_{");
        if (head_is(rule, SYM_Rule) && rule->data.function.arg_count == 2) {
            to_latex_prec(b, rule->data.function.args[0], PREC_ATOM);
            lb_cat(b, "\\to ");
            to_latex_prec(b, rule->data.function.args[1], PREC_ATOM);
        } else {
            to_latex_prec(b, rule, PREC_ATOM);
        }
        lb_cat(b, "} ");
        to_latex_prec(b, args[0], PREC_ADD);
        return;
    }

    /* ---- Log[b, x] → \log_b x ---- */
    if (!b->std && hname == SYM_Log && argc == 2) {
        lb_cat(b, "\\log_{");
        to_latex_prec(b, args[0], PREC_ATOM);
        lb_cat(b, "}\\left(");
        to_latex_prec(b, args[1], PREC_ADD);
        lb_cat(b, "\\right)");
        return;
    }

    /* ---- Named functions: sin, cos, sqrt, ... ----
     * TraditionalForm only: StandardForm keeps the Mathilda name, so these
     * reach the generic Name[args] arm below (Sqrt was handled above). */
    if (!b->std && head->type == EXPR_SYMBOL) {
        const FuncTeX* ft = find_func(hname);
        if (ft) {
            if (strcmp(ft->latex_cmd, "\\sqrt") == 0 && argc == 1) {
                lb_cat(b, "\\sqrt{");
                to_latex_prec(b, args[0], 0);
                lb_cat(b, "}");
                return;
            }
            if (ft->paren && argc >= 1) {
                lb_cat(b, ft->latex_cmd);
                lb_cat(b, "\\left(");
                for (size_t i = 0; i < argc; i++) {
                    if (i) lb_cat(b, ", ");
                    to_latex_prec(b, args[i], PREC_ADD);
                }
                lb_cat(b, "\\right)");
                return;
            }
        }
    }

    /* ---- Generic function: head[a, b, ...] ---- */
    fallback: {
        /* For a symbol-headed function, render Name[arg, ...] with each argument
         * in LaTeX, so nested strings (curly quotes via \text), fractions, etc.
         * render properly rather than dumping the plain re-parseable form (which
         * would show straight quotes, e.g. Key["a"]). */
        if (e->type == EXPR_FUNCTION && head && head->type == EXPR_SYMBOL) {
            /* StandardForm: an upright name and brackets that grow with the
             * arguments (Sin[1/2] must not clip its fraction), as in
             * Mathematica. The head is always a NAME here, so a head that
             * happens to be a constant (E[x]) is still spelled out. */
            if (b->std) lb_cat_mathrm_name(b, head->data.symbol.name);
            else        lb_cat(b, sym_latex(head->data.symbol.name));
            render_call_brackets(b, args, argc);
            return;
        }
        /* Non-symbol head or atom: fall back to the plain string form. */
        char* s = expr_to_string((Expr*)e);  /* const cast: expr_to_string doesn't modify */
        if (s) { lb_cat(b, s); free(s); }
    }
}

/* =========================================================================
 * Plus renderer — handles subtraction (negative terms)
 * ======================================================================== */

/* True if e is Rational[p, q] with a negative integer numerator p. Such a
 * coefficient (e.g. -1/6) should display as subtraction, matching the plain
 * printer, rather than "+ -1/6" (surfaced by series output, gh #22). */
static int is_neg_rational(const Expr* e) {
    return head_is(e, SYM_Rational) && e->data.function.arg_count == 2
        && int_is_negative(e->data.function.args[0]);
}

/* Render |Rational[-p, q]| = \frac{p}{q} (numerator already known negative). */
static void render_rational_abs(LBuf* b, const Expr* e) {
    render_rational_abs_frac(b, e->data.function.args[0], e->data.function.args[1]);
}

/* True if e is a negative term: Times[-1, ...] or negative integer/real,
 * a negative rational, or a Times led by one of those. */
static int is_negative_term(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER) return e->data.integer < 0;
    if (is_real_atom(e))         return real_is_negative(e);
    if (is_neg_rational(e))      return 1;
    if (head_is(e, SYM_Times) && e->data.function.arg_count >= 1) {
        const Expr* first = e->data.function.args[0];
        if (first->type == EXPR_INTEGER && first->data.integer < 0) return 1;
        if (is_real_atom(first) && real_is_negative(first)) return 1;
        if (is_neg_rational(first)) return 1;
    }
    return 0;
}

/* Return -e (negate a negative term) for display as subtraction */
static void render_negate(LBuf* b, const Expr* e) {
    if (e->type == EXPR_INTEGER) { lb_catf(b, "%lld", (long long)-e->data.integer); return; }
    if (is_real_atom(e))         { lb_cat_real(b, e, 1); return; }
    if (is_neg_rational(e))      { render_rational_abs(b, e); return; }
    if (head_is(e, SYM_Times) && e->data.function.arg_count >= 2) {
        /* Times[-c, rest...] with c a positive integer, real or rational
         * (is_negative_term's three lead kinds): render Times[c, rest...]
         * through render_times, dropping c == 1, so a denominator among
         * `rest` still forms one fraction (1 - 2 a/c is 1-\frac{2 a}{c},
         * not 1-2 a \frac{1}{c}). The temporary borrows `rest`: the
         * argument slots are NULLed before the wrapper is freed. */
        const Expr* first = e->data.function.args[0];
        Expr* pos = NULL;
        if (first->type == EXPR_INTEGER && first->data.integer < 0 &&
            first->data.integer != INT64_MIN) {
            if (first->data.integer != -1) pos = expr_new_integer(-first->data.integer);
        } else if (first->type == EXPR_REAL && first->data.real < 0) {
            pos = expr_new_real(-first->data.real);
#ifdef USE_MPFR
        } else if (first->type == EXPR_MPFR && mpfr_sgn(first->data.mpfr) < 0) {
            pos = expr_new_mpfr_copy(first->data.mpfr);
            mpfr_neg(pos->data.mpfr, pos->data.mpfr, MPFR_RNDN);
#endif
        } else if (is_neg_rational(first)) {
            Expr* r[2] = { int_negate(first->data.function.args[0]),
                           expr_copy(first->data.function.args[1]) };
            pos = expr_new_function(expr_new_symbol(SYM_Rational), r, 2);
        } else {
            to_latex_prec(b, e, PREC_MUL);
            return;
        }
        size_t rest = e->data.function.arg_count - 1;
        size_t n = rest + (pos ? 1 : 0);
        Expr** t = malloc(sizeof(Expr*) * n);
        size_t k = 0;
        if (pos) t[k++] = pos;
        for (size_t i = 1; i <= rest; i++) t[k++] = e->data.function.args[i];
        if (n == 1) {
            to_latex_prec(b, t[0], PREC_MUL);
        } else {
            Expr* tmp = expr_new_function(expr_new_symbol(SYM_Times), t, n);
            to_latex_prec(b, tmp, PREC_MUL);
            for (size_t i = pos ? 1 : 0; i < n; i++) tmp->data.function.args[i] = NULL;
            expr_free(tmp);
        }
        if (n == 1 && pos) expr_free(pos);
        free(t);
        return;
    }
    to_latex_prec(b, e, PREC_MUL);
}

static void render_plus(LBuf* b, const Expr* e, int ctx_prec) {
    size_t argc = e->data.function.arg_count;
    const Expr** args = (const Expr**)e->data.function.args;
    int need_paren = ctx_prec > PREC_ADD;
    if (need_paren) lb_cat(b, "\\left(");
    for (size_t i = 0; i < argc; i++) {
        if (i == 0) {
            to_latex_prec(b, args[i], PREC_ADD);
        } else if (is_negative_term(args[i])) {
            lb_cat(b, "-");
            render_negate(b, args[i]);
        } else {
            lb_cat(b, "+");
            to_latex_prec(b, args[i], PREC_ADD);
        }
    }
    if (need_paren) lb_cat(b, "\\right)");
}

/* =========================================================================
 * Times renderer — handles fractions and implicit multiplication
 * ======================================================================== */

/* Render |n| for an integer or bigint atom. */
static void render_abs_integer(LBuf* b, const Expr* n) {
    if (n->type == EXPR_INTEGER) {
        long long v = (long long)n->data.integer;
        lb_catf(b, "%lld", v < 0 ? -v : v);
    } else if (n->type == EXPR_BIGINT) {
        mpz_t a; mpz_init(a); mpz_abs(a, n->data.bigint);
        char* str = mpz_get_str(NULL, 10, a);
        lb_cat(b, str);
        mth_gmp_str_free(str);
        mpz_clear(a);
    } else {
        to_latex_prec(b, n, PREC_ATOM);
    }
}

static void render_times(LBuf* b, const Expr* e, int ctx_prec) {
    size_t argc = e->data.function.arg_count;
    const Expr** args = (const Expr**)e->data.function.args;

    /* Collect numerator and denominator factors */
    const Expr* num_f[MAX_FACTORS];
    const Expr* den_f[MAX_FACTORS];
    int nnum = 0, nden = 0;

    /* Separate sign/coefficient from positive factors */
    int sign = 1;

    for (size_t i = 0; i < argc && i < MAX_FACTORS; i++) {
        const Expr* f = args[i];
        if (is_denom_factor(f)) {
            den_f[nden++] = f;
        } else if (is_neg_one(f)) {
            sign = -sign;
        } else {
            num_f[nnum++] = f;
        }
    }

    int is_frac = nden > 0;
    /* A leading rational coefficient p/q of a fraction folds q into the
     * denominator, as Mathematica does: Times[-1/2, a, 1/h] is
     * -\frac{a}{2 h}, not -\frac{\frac{1}{2} a}{h}. Its sign joins the
     * leading minus. */
    const Expr* coeff = NULL;
    const Expr* int_coeff = NULL;  /* negative integer lead of a fraction */
    if (is_frac && nnum > 0 && head_is(num_f[0], SYM_Rational) &&
        num_f[0]->data.function.arg_count == 2) {
        coeff = num_f[0];
        const Expr* p = coeff->data.function.args[0];
        if ((p->type == EXPR_INTEGER && p->data.integer < 0) ||
            (p->type == EXPR_BIGINT && mpz_sgn(p->data.bigint) < 0))
            sign = -sign;
    } else if (is_frac && nnum > 0 &&
               ((num_f[0]->type == EXPR_INTEGER && num_f[0]->data.integer < 0) ||
                (num_f[0]->type == EXPR_BIGINT && mpz_sgn(num_f[0]->data.bigint) < 0))) {
        /* Times[-2, a, 1/c]: -\frac{2 a}{c}, not \frac{(-2) a}{c}. */
        int_coeff = num_f[0];
        sign = -sign;
    }
    int need_paren = ctx_prec > PREC_MUL && !is_frac;
    if (need_paren) lb_cat(b, "\\left(");
    if (sign < 0) lb_cat(b, "-");

    if (is_frac) {
        int first = 0;
        lb_cat(b, "\\frac{");
        if (coeff) {
            const Expr* p = coeff->data.function.args[0];
            int unit = p->type == EXPR_INTEGER &&
                       (p->data.integer == 1 || p->data.integer == -1);
            first = 1;
            if (!unit || nnum == 1) render_abs_integer(b, p);
            if (!unit && nnum > 1) lb_cat(b, " ");
        } else if (int_coeff) {
            first = 1;
            if (!is_neg_one(int_coeff) || nnum == 1) render_abs_integer(b, int_coeff);
            if (!is_neg_one(int_coeff) && nnum > 1) lb_cat(b, " ");
        }
        if (nnum - first == 0) {
            /* An empty numerator is 1 -- unless the coefficient branch above
             * already wrote it: Times[-4, 1/d] is -\frac{4}{d}, and an
             * unconditional "1" here made it -\frac{41}{d} (issue #143). */
            if (!first) lb_cat(b, "1");
        } else {
            /* A sole numerator factor is grouped by the brace:
             * \frac{a+b}{c}, not \frac{(a+b)}{c}. */
            int sole = !first && nnum == 1;
            for (int i = first; i < nnum; i++) {
                if (i > first) lb_cat(b, " ");
                if (sole) to_latex_prec(b, num_f[i], 0);
                else      to_latex_maybe_paren(b, num_f[i], PREC_MUL + 1);
            }
        }
        lb_cat(b, "}{");
        if (coeff) {
            to_latex_prec(b, coeff->data.function.args[1], PREC_ATOM);
            if (nden > 0) lb_cat(b, " ");
        }
        for (int i = 0; i < nden; i++) {
            if (i > 0) lb_cat(b, " ");
            render_denom_factor(b, den_f[i], nden == 1 && !coeff);
        }
        lb_cat(b, "}");
    } else {
        for (int i = 0; i < nnum; i++) {
            if (i > 0) {
                /* No \cdot between number and symbol, but yes between two symbols */
                const Expr* prev = num_f[i-1];
                int prev_num = (prev->type == EXPR_INTEGER || prev->type == EXPR_REAL ||
                                prev->type == EXPR_BIGINT  || head_is(prev, SYM_Rational));
                (void)prev_num;
                /* Use thin space between terms */
                lb_cat(b, "\\,");
            }
            to_latex_maybe_paren(b, num_f[i], PREC_MUL + 1);
        }
    }
    if (need_paren) lb_cat(b, "\\right)");
}

/* =========================================================================
 * Printer directives: the expressions that have no typeset form
 *
 * InputForm, FullForm, TeXForm and NumberForm are instructions to the
 * PRINTER, not mathematics. The plain printer (print.c) consumes each one and
 * renders its argument in the notation asked for, so `expr // InputForm` comes
 * out of expr_to_string already in exactly the form the user requested.
 *
 * The LaTeX writer has no such notation to offer — typesetting *is*
 * StandardForm — so whatever it produced for these heads was wrong twice over:
 * the wrapper leaked into the output (`InputForm[\frac{1}{2}]`, which KaTeX
 * renders as an upright product) and what it wrapped was the StandardForm the
 * user had just asked NOT to see. Because both the notebook and the FFI prefer
 * the `latex` field whenever it is non-empty, that leak was the entire visible
 * result: `D[Log[1 - Sqrt[x]] Sqrt[x], x] // InputForm` typeset the derivative
 * and ignored the directive.
 *
 * Emitting no LaTeX is the answer rather than some fallback rendering: it hands
 * the consumer back to the plain-text payload, which is precisely the form the
 * directive asked for. The scan covers the whole tree rather than the outermost
 * head alone, so a directive nested anywhere (`Hold[InputForm[x]]`,
 * `{InputForm[1/2], 3}`) cannot leak either — there is no partial typesetting
 * that would be more faithful than the text the printer has already produced.
 * HoldForm is absent on purpose: it is transparent to both printers, and
 * to_latex_prec renders through it above.
 * ======================================================================== */
static int has_print_directive(const Expr* e) {
    /* Atoms carry none, and an EXPR_NDARRAY holds machine numbers, not heads. */
    if (!e || e->type != EXPR_FUNCTION) return 0;

    const Expr* head = e->data.function.head;
    if (head && head->type == EXPR_SYMBOL) {
        const char* h = head->data.symbol.name;   /* interned: compare by pointer */
        if ((!strcmp(h,"RawBoxes") || !strcmp(h,"DisplayForm")) && e->data.function.arg_count) return 0;
        if ((!strcmp(h,"Interpretation") || !strcmp(h,"Tooltip")) && e->data.function.arg_count)
            return has_print_directive(e->data.function.args[0]);
        if (h == SYM_InputForm || h == SYM_FullForm
            || h == SYM_TeXForm || h == SYM_NumberForm)
            return 1;
    }
    if (has_print_directive(head)) return 1;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_print_directive(e->data.function.args[i])) return 1;
    return 0;
}

/* =========================================================================
 * Public entry point
 * ======================================================================== */

static char* empty_latex(void) {
    char* none = malloc(1);              /* "": no typeset form of this kind */
    if (none) none[0] = '\0';
    return none;
}

char* expr_to_latex_form(const Expr* e, LatexForm form) {
    if (has_print_directive(e)) return empty_latex();   /* use the text */

    /* An outermost TraditionalForm[...] asks for that notation OUTRIGHT, so
     * there is no StandardForm rendering of it to offer: the consumer shows
     * the TraditionalForm LaTeX instead (and in that form's font). */
    if (form == LATEX_FORM_STANDARD && head_is(e, SYM_TraditionalForm)
        && e->data.function.arg_count == 1)
        return empty_latex();

    LBuf b;
    lb_init(&b);
    if (!b.s) return NULL;
    b.std = (form == LATEX_FORM_STANDARD);
    to_latex_prec(&b, e, 0);
    if (!b.s) return NULL;
    return b.s;  /* caller frees */
}

char* expr_to_latex(const Expr* e) {
    return expr_to_latex_form(e, LATEX_FORM_TRADITIONAL);
}

void latex_parts_free(LatexParts* p) {
    if (!p) return;
    for (size_t i = 0; i < p->count; i++) free(p->text[i]);
    free(p->text);
    p->text = NULL;
    p->count = 0;
}

char* expr_to_latex_selectable(const Expr* e, LatexParts* parts) {
    parts->text = NULL;
    parts->count = 0;
    if (has_print_directive(e)
        || (head_is(e, SYM_TraditionalForm) && e->data.function.arg_count == 1))
        return empty_latex();               /* as expr_to_latex_form(STANDARD) */

    if (count_nodes_capped(e, PARTS_MAX) > PARTS_MAX)   /* plainly over budget */
        return expr_to_latex_form(e, LATEX_FORM_STANDARD);

    LBuf b;
    lb_init(&b);
    if (!b.s) return NULL;
    b.std = 1;
    b.annot = 1;
    to_latex_prec(&b, e, 0);
    if (b.s && !b.overflow) {
        parts->text = b.parts;
        parts->count = b.nparts;
        return b.s;                         /* caller frees both */
    }
    /* Over budget (or out of memory): drop the parts, render untagged. */
    LatexParts drop = { b.parts, b.nparts };
    latex_parts_free(&drop);
    free(b.s);
    return expr_to_latex_form(e, LATEX_FORM_STANDARD);
}
