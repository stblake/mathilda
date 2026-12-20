/* integrate_quadrad.c
 *
 * Integration of rational functions of x and square roots of a common quadratic
 * argument -- the classical Euler substitution.  See integrate_quadrad.h for the
 * high-level description.
 *
 * ---------------------------------------------------------------------
 * Algorithm
 * ---------------------------------------------------------------------
 * Identify the integrand as
 *
 *     R[x, (a x^2 + b x + c)^(n1/2), (a x^2 + b x + c)^(n2/2), ...]
 *
 * with R rational, a, b, c free of x, every radical a square root (denominator
 * 2) and a single shared degree-2 radicand rad = a x^2 + b x + c:
 *
 *   1. Scan f for every Power[base, p/q] whose x-dependent base is a degree-2
 *      polynomial.  Each such radical must have q == 2 and all bases must be
 *      structurally equal.  Reject otherwise.
 *   2. Substitute the radicals to a fresh symbol y via poly_subst_radical_to_gen
 *      (rad^(p/2) -> y^p, bare rad -> y^2).  exy = R(x, y) must be rational in
 *      {x, y}.
 *   3. Choose exactly ONE Euler substitution so the auxiliary constants stay
 *      real (see qr_select):
 *        a > 0                       Euler I    : y = Sqrt[a] x + u
 *        a < 0 and b^2-4ac > 0       Euler III  : y = (x - alpha) u
 *        a symbolic                  Euler I    (best-effort, a > 0 branch)
 *      Each builds x = X(u), the radical image y = ysub(u), and dx = X'(u) du.
 *   4. Form the rationalised integrand exy * dx /. {y -> ysub, x -> X}, Cancel/
 *      Together it, and recurse: Integrate[., u].
 *   5. Back-substitute u -> U(x).  The Euler substitution is an exact bijection
 *      on the relevant domain, so the antiderivative is correct by construction
 *      once the rational sub-integral closes -- no differentiate-back check is
 *      performed (it is unnecessary and, for symbolic parameters, prohibitively
 *      expensive).  Mirrors integrate_linrad.c.
 *
 * Memory: builtins take ownership of `res`; helpers below own every Expr they
 * construct and free intermediates explicitly.  `eval_take` consumes its
 * argument.  We never expr_free(res).  The small helper set mirrors
 * integrate_linrad.c (each integration-method file keeps a private copy).
 */

#include "integrate_quadrad.h"
#include "core.h"           /* tc_register_unwind_counter */
#include "modular.h"           /* mth_scratch_symbol */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "internal.h"
#include "sym_intern.h"
#include "arithmetic.h"       /* make_rational */
#include "sym_names.h"
#include "arithmetic.h"
#include "poly.h"
#include "message.h"         /* mth_msg_suppress_push: the sq -> Sqrt[a] specialisation */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------- */
/* Small builders / evaluation helpers (mirrors integrate_linrad.c)       */
/* ---------------------------------------------------------------------- */

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }

static Expr* mk_fn1(const char* name, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(name), args, 1);
}

static Expr* mk_fn2(const char* name, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(name), args, 2);
}

static Expr* mk_fn3(const char* name, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c };
    return expr_new_function(expr_new_symbol(name), args, 3);
}

/* Small algebraic builders.  Every one ADOPTS its Expr* arguments (expr_new_function
 * takes ownership of the pointer array), matching the nested-mk_fn style below. */
static Expr* mk_neg(Expr* e)     { return mk_fn2("Times", mk_int(-1), e); }
static Expr* mk_inv(Expr* e)     { return mk_fn2("Power", e, mk_int(-1)); }
static Expr* mk_pow_int(Expr* base, int64_t n) { return mk_fn2("Power", base, mk_int(n)); }
static Expr* mk_sqrt(Expr* e)    { return mk_fn1("Sqrt", e); }

/* Evaluate `call` to a fixed point, freeing `call`. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* True if `f` contains no subexpression structurally equal to `x`. */
static bool expr_free_of(const Expr* f, const Expr* x) {
    if (expr_eq((Expr*)f, (Expr*)x)) return false;
    if (f->type == EXPR_FUNCTION) {
        if (!expr_free_of(f->data.function.head, x)) return false;
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            if (!expr_free_of(f->data.function.args[i], x)) return false;
        }
    }
    return true;
}

/* True if `e` contains any unevaluated Integrate[...] call. */
static bool contains_unintegrated(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Integrate)) return true;
    if (contains_unintegrated(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_unintegrated(e->data.function.args[i])) return true;
    }
    return false;
}

/* Cancel[Together[e]], consuming `e`. */
static Expr* cancel_together(Expr* e) {
    if (!e) return NULL;
    Expr* t = eval_take(internal_together((Expr*[]){ e }, 1));
    if (!t) return NULL;
    return eval_take(internal_cancel((Expr*[]){ t }, 1));
}

/* ReplaceAll[expr, from -> to]; consumes `expr`; returns owned (evaluated). */
static Expr* replace_one(Expr* expr, const Expr* from, const Expr* to) {
    Expr* rule = mk_fn2("Rule", expr_copy((Expr*)from), expr_copy((Expr*)to));
    Expr* call = internal_replace_all((Expr*[]){ expr, rule }, 2);
    return eval_take(call);
}

/* e holds Indeterminate, ComplexInfinity or a DirectedInfinity: a 0/0 or c/0
 * met while specialising a generic antiderivative. */
static bool qr_has_singular(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Indeterminate || e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_DirectedInfinity)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (qr_has_singular(e->data.function.args[i])) return true;
    return false;
}

/* ReplaceAll[expr, {rule1, rule2}] -- simultaneous list of rules.  Consumes
 * `expr`, `rule1`, `rule2`; returns owned (evaluated). */
static Expr* replace_rules2(Expr* expr, Expr* rule1, Expr* rule2) {
    Expr* rules = expr_new_function(expr_new_symbol(SYM_List),
                      (Expr*[]){ rule1, rule2 }, 2);
    Expr* call = internal_replace_all((Expr*[]){ expr, rules }, 2);
    return eval_take(call);
}

/* Recurse into the full integrator: Integrate[g, u].  Returns the closed
 * antiderivative, or NULL if it does not close.  Borrows g and u. */
static Expr* integrate_in(const Expr* g, const Expr* u) {
    Expr* r = eval_take(mk_fn2("Integrate", expr_copy((Expr*)g),
                               expr_copy((Expr*)u)));
    if (!r) return NULL;
    if (contains_unintegrated(r)) { expr_free(r); return NULL; }
    return r;
}

/* True if `e` has at least one free variable (Variables[e] =!= {}); used for the
 * symbolic-leading-coefficient branch.  Borrows e. */
static bool has_variables(Expr* e) {
    Expr* v = eval_take(internal_variables((Expr*[]){ expr_copy(e) }, 1));
    bool nonempty = v && v->type == EXPR_FUNCTION && head_is(v, SYM_List)
                    && v->data.function.arg_count > 0;
    if (v) expr_free(v);
    return nonempty;
}

static bool is_int_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* ---------------------------------------------------------------------- */
/* Recursion guard + fresh-symbol counter                                 */
/* ---------------------------------------------------------------------- */

#define QR_MAX_DEPTH 8
/* The largest polynomial degree the closed-form path reduces (qr_direct). */
#define QR_MAX_POLY_DEGREE 12
static int qr_depth = 0;

/* ---------------------------------------------------------------------- */
/* Identification: the shared degree-2 radicand                           */
/* ---------------------------------------------------------------------- */

/* Walk `e` collecting every Power[base, p/q] whose x-dependent base is a
 * degree-2 polynomial in x.  Each such radical must be a square root (q == 2)
 * and all bases must be structurally equal.
 *  *first_rad : owned copy of the shared radicand (NULL until found).
 *  *found     : count flag (0 = none yet).
 *  *ok        : cleared on any rejecting condition. */
static void qr_scan(Expr* e, Expr* x, Expr** first_rad, int* found, bool* ok) {
    if (!*ok || !e) return;
    if (e->type != EXPR_FUNCTION) return;

    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        int64_t p, q;
        if (is_rational(exp, &p, &q)) {
            int64_t qa = q < 0 ? -q : q;
            if (qa > 1 && !expr_free_of(base, x)) {
                /* A genuine radical whose argument depends on x. */
                Expr* vars[1] = { x };
                /* Degree of the EXPANDED radicand: get_degree_poly reads only bare
                 * x^n terms, so 1 - (c + k x)^2 scored 0 and the radical was never
                 * claimed (the later stages then spent 110 s failing on it). */
                int deg = -1;
                if (is_polynomial(base, vars, 1)) {
                    Expr* eb = eval_take(internal_expand((Expr*[]){ expr_copy(base) }, 1));
                    deg = eb ? get_degree_poly(eb, x) : -1;
                    if (eb) expr_free(eb);
                }
                if (deg == 2) {
                    if (qa != 2) {
                        *ok = false;     /* non-square root of the quadratic */
                        return;
                    }
                    if (*found == 0) {
                        *first_rad = expr_copy(base);
                        *found = 1;
                    } else if (!expr_eq(base, *first_rad)) {
                        *ok = false;     /* distinct quadratic radicands */
                        return;
                    }
                }
                /* Radical of a non-degree-2 base (linear, cubic, ...): left in
                 * place -- the downstream rationality check rejects it. */
            }
        }
    }

    qr_scan(e->data.function.head, x, first_rad, found, ok);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        qr_scan(e->data.function.args[i], x, first_rad, found, ok);
    }
}

/* Sign of the discriminant b^2 - 4 a c: +1, -1, or 0 (unknown). */
static int qr_disc_sign(Expr* a, Expr* b, Expr* c) {
    Expr* disc = eval_take(mk_fn2("Plus",
        mk_fn2("Power", expr_copy(b), mk_int(2)),
        mk_fn3("Times", mk_int(-4), expr_copy(a), expr_copy(c))));
    int s = disc ? expr_numeric_sign(disc) : 0;
    if (disc) expr_free(disc);
    return s;
}

/* ---------------------------------------------------------------------- */
/* Euler substitutions: build X(u), ysub(u), dx(u), U(x)                  */
/* ---------------------------------------------------------------------- */

typedef struct {
    Expr* X;     /* x as a function of u                       */
    Expr* ysub;  /* the radical Sqrt[rad] as a function of u   */
    Expr* dx;    /* dx/du                                      */
    Expr* U;     /* u as a function of x (back-substitution)   */
} QrSub;

/* Evaluate every piece of a substitution, consuming the built trees.
 *
 * The builders assemble X, ysub, dx and U as raw trees (Sqrt[a] with a = 1 is
 * the literal Sqrt[1]).  X, ysub and dx only ever reach the answer through an
 * evaluating ReplaceAll, but U is the REPLACEMENT in the back-substitution
 * u -> U(x), and ReplaceAll inserts its right-hand side as given: inside a held
 * body -- the Function of a RootSum -- nothing evaluates it afterwards, so
 * Integrate[x/(x^2 Sqrt[x^2 + 1] + 1), x] carried a literal Sqrt[1] x in its
 * RootSum.  Evaluated here, no unevaluated literal can reach a held body. */
static QrSub qr_sub_eval(QrSub s) {
    s.X    = s.X    ? eval_take(s.X)    : NULL;
    s.ysub = s.ysub ? eval_take(s.ysub) : NULL;
    s.dx   = s.dx   ? eval_take(s.dx)   : NULL;
    s.U    = s.U    ? eval_take(s.U)    : NULL;
    return s;
}

/* Euler's first substitution (a > 0, or symbolic a): Sqrt[rad] = Sqrt[a] x + u.
 *   X  = (u^2 - c)/(b - 2 Sqrt[a] u)
 *   dx = 2(-Sqrt[a] u^2 + b u - Sqrt[a] c)/(b - 2 Sqrt[a] u)^2
 *   U  = Sqrt[rad] - Sqrt[a] x
 * `sa_in` stands for Sqrt[a]: NULL builds Sqrt[a] itself; otherwise it is an
 * opaque symbol s (see qr_core) -- the rational integral in u is then exact for
 * EVERY s, so substituting any s with s^2 == a afterwards is exact.  All
 * arguments are borrowed. */
static QrSub qr_euler1(Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x, Expr* u,
                       const Expr* sa_in) {
    QrSub s;
    Expr* sa  = sa_in ? expr_copy((Expr*)sa_in) : mk_fn1("Sqrt", expr_copy(a));
    Expr* den = mk_fn2("Plus", expr_copy(b),
                    mk_fn3("Times", mk_int(-2), expr_copy(sa), expr_copy(u)));

    s.X = mk_fn2("Times",
            mk_fn2("Plus", mk_fn2("Power", expr_copy(u), mk_int(2)),
                           mk_fn2("Times", mk_int(-1), expr_copy(c))),
            mk_fn2("Power", expr_copy(den), mk_int(-1)));

    s.ysub = mk_fn2("Plus", mk_fn2("Times", expr_copy(sa), expr_copy(s.X)),
                            expr_copy(u));

    {
        Expr* dxnum = mk_fn3("Plus",
            mk_fn3("Times", mk_int(-1), expr_copy(sa),
                   mk_fn2("Power", expr_copy(u), mk_int(2))),
            mk_fn2("Times", expr_copy(b), expr_copy(u)),
            mk_fn3("Times", mk_int(-1), expr_copy(sa), expr_copy(c)));
        s.dx = mk_fn3("Times", mk_int(2), dxnum,
            mk_fn2("Power", mk_fn2("Power", expr_copy(den), mk_int(2)), mk_int(-1)));
    }

    s.U = mk_fn2("Plus", mk_fn1("Sqrt", expr_copy(rad)),
            mk_fn3("Times", mk_int(-1), expr_copy(sa), expr_copy(x)));

    expr_free(sa);
    expr_free(den);
    return s;
}

/* Euler's third substitution (a < 0, b^2-4ac > 0): Sqrt[rad] = (x - alpha) u,
 * with alpha, beta the real roots of rad.
 *   X  = (a beta - alpha u^2)/(a - u^2)
 *   dx = 2 u a (beta - alpha)/(u^2 - a)^2
 *   U  = Sqrt[rad]/(x - alpha)
 * All coefficient arguments are borrowed. */
static QrSub qr_euler3(Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x, Expr* u) {
    QrSub s;
    Expr* disc  = mk_fn2("Plus", mk_fn2("Power", expr_copy(b), mk_int(2)),
                      mk_fn3("Times", mk_int(-4), expr_copy(a), expr_copy(c)));
    Expr* sdisc = mk_fn1("Sqrt", disc);                 /* consumes disc */
    Expr* two_a = mk_fn2("Times", mk_int(2), expr_copy(a));

    Expr* alpha = mk_fn2("Times",
        mk_fn2("Plus", mk_fn2("Times", mk_int(-1), expr_copy(b)),
                       mk_fn2("Times", mk_int(-1), expr_copy(sdisc))),
        mk_fn2("Power", expr_copy(two_a), mk_int(-1)));
    Expr* beta = mk_fn2("Times",
        mk_fn2("Plus", mk_fn2("Times", mk_int(-1), expr_copy(b)), expr_copy(sdisc)),
        mk_fn2("Power", expr_copy(two_a), mk_int(-1)));

    {
        Expr* xnum = mk_fn2("Plus", mk_fn2("Times", expr_copy(a), expr_copy(beta)),
            mk_fn3("Times", mk_int(-1), expr_copy(alpha),
                   mk_fn2("Power", expr_copy(u), mk_int(2))));
        Expr* xden = mk_fn2("Plus", expr_copy(a),
            mk_fn2("Times", mk_int(-1), mk_fn2("Power", expr_copy(u), mk_int(2))));
        s.X = mk_fn2("Times", xnum, mk_fn2("Power", expr_copy(xden), mk_int(-1)));
        expr_free(xden);
    }

    s.ysub = mk_fn2("Times",
        mk_fn2("Plus", expr_copy(s.X), mk_fn2("Times", mk_int(-1), expr_copy(alpha))),
        expr_copy(u));

    {
        Expr* dxnum = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
            mk_int(2), expr_copy(u), expr_copy(a),
            mk_fn2("Plus", expr_copy(beta), mk_fn2("Times", mk_int(-1), expr_copy(alpha)))
        }, 4);
        Expr* dxden = mk_fn2("Power",
            mk_fn2("Plus", mk_fn2("Power", expr_copy(u), mk_int(2)),
                           mk_fn2("Times", mk_int(-1), expr_copy(a))), mk_int(2));
        s.dx = mk_fn2("Times", dxnum, mk_fn2("Power", expr_copy(dxden), mk_int(-1)));
        expr_free(dxden);
    }

    s.U = mk_fn2("Times", mk_fn1("Sqrt", expr_copy(rad)),
        mk_fn2("Power", mk_fn2("Plus", expr_copy(x),
            mk_fn2("Times", mk_int(-1), expr_copy(alpha))), mk_int(-1)));

    expr_free(sdisc);
    expr_free(two_a);
    expr_free(alpha);
    expr_free(beta);
    return s;
}

/* ---------------------------------------------------------------------- */
/* Closed-form path (preferred): partial fractions + standard reductions. */
/*                                                                        */
/* The Euler substitution below always closes but emits Log-of-radical    */
/* antiderivatives.  For the common shape rational(x)/Sqrt[rad] this path  */
/* instead writes the answer with ArcTan / ArcTanh / ArcSinh / ArcSin /    */
/* Log directly (matching Mathematica): split the integrand as            */
/*     f = E(x) + H(x)/Sqrt[rad]        (E, H rational in x)               */
/* integrate E as a rational function, and reduce H by partial fractions   */
/* into the standard building blocks                                       */
/*     I_n  = Integrate[x^n / Sqrt[rad], x]      (reduction down to I0)    */
/*     J(p) = Integrate[1/((x-p) Sqrt[rad]), x]  (ArcTanh / ArcTan)        */
/* Each block is an exact identity (differentiates back to its integrand), */
/* so the assembled sum needs no verification.  Any shape it cannot fully  */
/* decompose (higher-order poles, irreducible-quadratic denominators, a    */
/* non-closing rational part) returns NULL and qr_core falls back to the   */
/* Euler substitution -- nothing that closes today stops closing.          */
/* ---------------------------------------------------------------------- */

/* Best-effort numeric sign of a parameter expression: exact test first,
 * then a probe substituting each free variable with a distinct small positive
 * rational and taking the sign of N[.].  The choice it feeds (ArcTanh vs ArcTan)
 * is cosmetic -- both differentiate back to the same integrand -- so a wrong or
 * unknown (0) guess is harmless. */
static int qr_sign_probe(Expr* e) {
    int s = expr_numeric_sign(e);
    if (s != 0) return s;
    Expr* vars = eval_take(mk_fn1("Variables", expr_copy(e)));
    if (!vars || !head_is(vars, SYM_List)) { if (vars) expr_free(vars); return 0; }
    static const int64_t pr[] = { 2, 3, 5, 7, 11, 13, 17, 19 };
    Expr* subd = expr_copy(e);
    /* Substituting fixed rationals and numericalising can land on a pole (1/0);
     * the sign guess is cosmetic (ArcTanh vs ArcTan both differentiate back to
     * the same integrand), so that Power::infy is noise -- mute it. */
    arith_warnings_mute_push();
    for (size_t i = 0; i < vars->data.function.arg_count && subd; i++) {
        Expr* rule = mk_fn2("Rule", expr_copy(vars->data.function.args[i]),
                                    make_rational(pr[i % 8], pr[(i + 3) % 8]));
        subd = eval_take(internal_replace_all((Expr*[]){ subd, rule }, 2));
    }
    expr_free(vars);
    if (!subd) { arith_warnings_mute_pop(); return 0; }
    Expr* nn = eval_take(mk_fn2("N", subd, mk_int(30)));
    int r = nn ? expr_numeric_sign(nn) : 0;
    if (nn) expr_free(nn);
    arith_warnings_mute_pop();
    return r;
}

/* A sum built term by term as ONE flat Plus.  Accumulating with
 * Plus[acc, t] nests one level per term, and every recursive walker after it
 * (Together's together_recursive, Expand, the evaluator) then recurses once per
 * term: (x^2 + 1)^(100001/2) folded 50001 terms into a Plus 50001 deep and
 * overflowed the C stack (SIGSEGV).  qs_add adopts t; qs_take returns the Plus
 * (0 when empty, the term itself when single) and resets the sum. */
typedef struct { Expr** v; size_t n, cap; } QrSum;

static void qs_add(QrSum* q, Expr* t) {
    if (!t) return;
    if (q->n == q->cap) {
        size_t nc = q->cap ? 2 * q->cap : 8;
        Expr** nv = realloc(q->v, nc * sizeof(Expr*));
        if (!nv) { expr_free(t); return; }
        q->v = nv; q->cap = nc;
    }
    q->v[q->n++] = t;
}

static Expr* qs_take(QrSum* q) {
    Expr* r;
    if (q->n == 0) r = mk_int(0);
    else if (q->n == 1) r = q->v[0];
    else r = expr_new_function(expr_new_symbol(SYM_Plus), q->v, q->n);
    free(q->v);
    q->v = NULL; q->n = q->cap = 0;
    return r;
}

static void qs_free(QrSum* q) {
    for (size_t i = 0; i < q->n; i++) expr_free(q->v[i]);
    free(q->v);
    q->v = NULL; q->n = q->cap = 0;
}

/* Fold a polynomial in y (= Sqrt[rad], so y^2 -> rad) to its even (parity 0) or
 * odd (parity 1) part as a polynomial in x: sum over matching powers of
 * Coefficient[poly, y, pw] * rad^((pw-parity)/2).  Borrows poly,y,rad. */
static Expr* qr_fold_y(Expr* poly, Expr* y, Expr* rad, int parity) {
    int d = get_degree_poly(poly, y);
    QrSum acc = { NULL, 0, 0 };
    for (int pw = parity; pw >= 0 && pw <= d; pw += 2) {
        Expr* ck = get_coeff(poly, y, pw);
        if (!ck) continue;
        qs_add(&acc, mk_fn2("Times", ck, mk_pow_int(expr_copy(rad), (pw - parity) / 2)));
    }
    return cancel_together(qs_take(&acc));
}

/* Split f = E(x) + H(x)/Sqrt[rad] with E,H rational in x, via y = Sqrt[rad] and
 * the conjugate over y^2 = rad.  Sets *E_out,*H_out (owned) and returns true;
 * false on failure.  Borrows f,rad,x. */
static bool qr_split(Expr* f, Expr* rad, Expr* x, Expr** E_out, Expr** H_out) {
    Expr* y = mth_scratch_symbol("Integrate`QuadraticRadicals`g");   /* reclaimed after */
    const char* yname = y->data.symbol.name;
    Expr* one = mk_int(1);
    Expr* exy = poly_subst_radical_to_gen(f, rad, one, 2, yname);
    expr_free(one);
    if (exy) exy = cancel_together(exy);
    if (!exy) { expr_free(y); return false; }

    Expr* num = eval_take(mk_fn1("Numerator",   expr_copy(exy)));
    Expr* den = eval_take(mk_fn1("Denominator", expr_copy(exy)));
    expr_free(exy);
    Expr* vars2[2] = { x, y };
    if (!num || !den || !is_polynomial(num, vars2, 2) || !is_polynomial(den, vars2, 2)) {
        if (num) expr_free(num);
        if (den) expr_free(den);
        expr_free(y);
        return false;
    }

    Expr* n0 = qr_fold_y(num, y, rad, 0), *n1 = qr_fold_y(num, y, rad, 1);
    Expr* d0 = qr_fold_y(den, y, rad, 0), *d1 = qr_fold_y(den, y, rad, 1);
    expr_free(num); expr_free(den); expr_free(y);
    if (!n0 || !n1 || !d0 || !d1) {
        if (n0) expr_free(n0);
        if (n1) expr_free(n1);
        if (d0) expr_free(d0);
        if (d1) expr_free(d1);
        return false;
    }

    /* denom = d0^2 - rad d1^2 (the norm of the conjugate). */
    Expr* denom = cancel_together(mk_fn2("Plus", mk_pow_int(expr_copy(d0), 2),
        mk_neg(mk_fn2("Times", expr_copy(rad), mk_pow_int(expr_copy(d1), 2)))));
    /* E = (n0 d0 - rad n1 d1)/denom. */
    Expr* E = cancel_together(mk_fn2("Times",
        mk_fn2("Plus", mk_fn2("Times", expr_copy(n0), expr_copy(d0)),
            mk_neg(mk_fn3("Times", expr_copy(rad), expr_copy(n1), expr_copy(d1)))),
        mk_inv(expr_copy(denom))));
    /* H = rad (n1 d0 - n0 d1)/denom. */
    Expr* H = cancel_together(mk_fn3("Times", expr_copy(rad),
        mk_fn2("Plus", mk_fn2("Times", expr_copy(n1), expr_copy(d0)),
            mk_neg(mk_fn2("Times", expr_copy(n0), expr_copy(d1)))),
        mk_inv(expr_copy(denom))));
    expr_free(n0); expr_free(n1); expr_free(d0); expr_free(d1); expr_free(denom);
    if (!E || !H) { if (E) expr_free(E); if (H) expr_free(H); return false; }
    *E_out = E; *H_out = H; return true;
}

/* I0 = Integrate[1/Sqrt[rad], x], rad = a x^2 + b x + c.  ArcSinh / ArcSin / Log
 * by the signs of a and the discriminant 4ac-b^2 (Log form for symbolic a;
 * ArcTan for a < 0 with a discriminant of unknown sign).
 * Borrows a,b,c,rad,x; returns owned. */
static Expr* qr_I0(Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x) {
    int sa = expr_numeric_sign(a);
    Expr* disc = eval_take(mk_fn2("Plus",
        mk_fn3("Times", mk_int(4), expr_copy(a), expr_copy(c)),
        mk_neg(mk_pow_int(expr_copy(b), 2))));         /* 4 a c - b^2 */
    int sd = disc ? expr_numeric_sign(disc) : 0;
    Expr* lin = mk_fn2("Plus", mk_fn3("Times", mk_int(2), expr_copy(a), expr_copy(x)),
                               expr_copy(b));           /* 2 a x + b */
    /* Form selection so the derivative stays Simplify-reducible AND the branch is
     * stable under the differentiate-back sampler:
     *  - numeric a with a PERFECT-SQUARE |disc|: the pretty ArcSinh/ArcSin;
     *  - otherwise (numeric a with non-square disc, or symbolic a): the Log form
     *    below, whose derivative cancels algebraically without a leftover
     *    Sqrt[rational*rad] that Simplify cannot pull apart, and which -- unlike
     *    ArcSinh[.../Sqrt[disc]] when disc<0 -- has no spurious branch jump at the
     *    numeric sample points the Goursat verifier probes.  (The symbolic-a
     *    pure-polynomial case, where the Log form's symbolic Simplify is costly,
     *    is declined in qr_direct so it routes to the Euler substitution.) */
    Expr* res = NULL;
    int64_t rn, rd;
    if (sa > 0 && sd > 0) {
        Expr* sq = eval_take(mk_sqrt(expr_copy(disc)));           /* Sqrt[4ac-b^2] */
        if (sq && is_rational(sq, &rn, &rd))
            res = mk_fn2("Times", mk_inv(mk_sqrt(expr_copy(a))),
                mk_fn1("ArcSinh", mk_fn2("Times", expr_copy(lin), mk_inv(sq))));
        else if (sq) expr_free(sq);
    } else if (sa < 0 && sd < 0) {
        Expr* sq = eval_take(mk_sqrt(mk_neg(expr_copy(disc))));   /* Sqrt[b^2-4ac] */
        if (sq && is_rational(sq, &rn, &rd))
            res = mk_neg(mk_fn2("Times", mk_inv(mk_sqrt(mk_neg(expr_copy(a)))),
                mk_fn1("ArcSin", mk_fn2("Times", expr_copy(lin), mk_inv(sq)))));
        else if (sq) expr_free(sq);
    }
    if (!res && sa < 0 && sd == 0) {
        /* a < 0 with a discriminant of unknown sign (a symbolic parameter:
         * 2 a y - y^2).  The Log form is complex there; the ArcTan form
         *   -(1/Sqrt[-a]) ArcTan[(2 a x + b)/(2 Sqrt[-a] Sqrt[rad])]
         * is real wherever rad > 0, whatever the sign of b^2 - 4ac. */
        Expr* k = mk_sqrt(mk_neg(expr_copy(a)));                     /* Sqrt[-a] */
        res = mk_neg(mk_fn2("Times", mk_inv(expr_copy(k)),
            mk_fn1("ArcTan", mk_fn2("Times", expr_copy(lin),
                mk_inv(mk_fn3("Times", mk_int(2), k, mk_sqrt(expr_copy(rad))))))));
    }
    if (disc) expr_free(disc);
    if (!res) {   /* (1/Sqrt[a]) Log[2 a x + b + 2 Sqrt[a] Sqrt[rad]] */
        res = mk_fn2("Times", mk_inv(mk_sqrt(expr_copy(a))),
            mk_fn1("Log", mk_fn2("Plus", expr_copy(lin),
                mk_fn3("Times", mk_int(2), mk_sqrt(expr_copy(a)), mk_sqrt(expr_copy(rad))))));
    }
    expr_free(lin);
    return eval_take(res);
}

/* I_n = Integrate[x^n/Sqrt[rad], x], n >= 0, via the standard reduction
 *   I_n = x^{n-1} Sqrt[rad]/(n a) - ((2n-1)b)/(2 n a) I_{n-1}
 *                                 - ((n-1)c)/(n a)   I_{n-2},
 * from the table I[0..n-1] of the lower ones (borrowed, each evaluated).
 * Borrows a,b,c,rad,x; returns owned. */
static Expr* qr_In_step(int n, Expr** I, Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x) {
    if (n <= 0) return qr_I0(a, b, c, rad, x);
    Expr* na  = mk_fn2("Times", mk_int(n), expr_copy(a));
    Expr* term1 = mk_fn2("Times",
        mk_fn2("Times", mk_pow_int(expr_copy(x), n - 1), mk_sqrt(expr_copy(rad))),
        mk_inv(expr_copy(na)));
    Expr* term2 = mk_fn2("Times",
        mk_fn3("Times", mk_int(-(2 * n - 1)), expr_copy(b),
               mk_inv(mk_fn2("Times", mk_int(2), expr_copy(na)))), expr_copy(I[n - 1]));
    Expr* sum = mk_fn2("Plus", term1, term2);
    if (n >= 2) {
        sum = mk_fn2("Plus", sum, mk_fn2("Times",
            mk_fn3("Times", mk_int(-(n - 1)), expr_copy(c), mk_inv(expr_copy(na))),
            expr_copy(I[n - 2])));
    }
    expr_free(na);
    return eval_take(sum);
}

/* The table I_0, ..., I_pd (owned, freed with qr_In_free), bottom up: each I_n
 * once, no recursion.  The former recursive qr_In recomputed I_{n-1} and
 * I_{n-2} at every level -- exponential time (Fibonacci) and a C recursion n
 * deep -- so (x^2 + 1)^(10001/2) ran to any time limit and (x^2 + 1)^(100001/2)
 * overflowed the C stack (SIGSEGV).  NULL on a failed step. */
static Expr** qr_In_table(int pd, Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x) {
    Expr** I = calloc((size_t)pd + 1, sizeof(Expr*));
    if (!I) return NULL;
    for (int n = 0; n <= pd; n++) {
        I[n] = qr_In_step(n, I, a, b, c, rad, x);
        if (!I[n]) {
            for (int k = 0; k < n; k++) expr_free(I[k]);
            free(I);
            return NULL;
        }
    }
    return I;
}

static void qr_In_free(Expr** I, int pd) {
    if (!I) return;
    for (int n = 0; n <= pd; n++) if (I[n]) expr_free(I[n]);
    free(I);
}

/* A number, free of symbols (Sqrt[2], 3/4): NumericQ. */
static bool qr_numeric(Expr* e) {
    Expr* r = eval_take(mk_fn1("NumericQ", expr_copy(e)));
    bool v = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return v;
}

/* Integrate[P(x)/Sqrt[rad], x] for a polynomial P of degree pd (its
 * coefficient list `cl`, length pd + 1) and NUMERIC a, b, c, by the reduction
 *   Integrate[P/Sqrt[rad]] = Q(x) Sqrt[rad] + lambda Integrate[1/Sqrt[rad]],
 * deg Q = pd - 1.  Differentiating, P = Q' rad + Q rad'/2 + lambda; the
 * coefficient of x^j is
 *   p_j = j a q_{j-1} + (j + 1/2) b q_j + (j + 1) c q_{j+1}   (+ lambda, j = 0),
 * so the q_j follow top-down from q_pd = q_{pd+1} = 0 in O(pd) exact steps.
 * This is the closed form of the I_n table without its nesting: the table
 * declines past QR_MAX_POLY_DEGREE, and (x^2 + 1)^(10001/2) then ran out of
 * time in the Euler substitution (adversarial B07).  Borrows everything;
 * returns owned, or NULL. */
static Expr* qr_poly_reduce(Expr* cl, int pd, Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x) {
    if (pd < 1 || !head_is(cl, SYM_List) || (int)cl->data.function.arg_count != pd + 1) return NULL;
    Expr** q = calloc((size_t)pd + 2, sizeof(Expr*));
    if (!q) return NULL;
    for (int k = 0; k <= pd + 1; k++) q[k] = mk_int(0);
    bool ok = true;
    for (int j = pd; j >= 1 && ok; j--) {
        /* q_{j-1} = (p_j - (j + 1/2) b q_j - (j + 1) c q_{j+1}) / (j a) */
        Expr* num = mk_fn3("Plus", expr_copy(cl->data.function.args[j]),
            mk_fn3("Times", make_rational(-(2 * (int64_t)j + 1), 2), expr_copy(b), expr_copy(q[j])),
            mk_fn3("Times", mk_int(-((int64_t)j + 1)), expr_copy(c), expr_copy(q[j + 1])));
        Expr* v = eval_take(mk_fn2("Times", num,
            mk_inv(mk_fn2("Times", mk_int(j), expr_copy(a)))));
        if (!v) { ok = false; break; }
        expr_free(q[j - 1]);
        q[j - 1] = v;
    }
    Expr* res = NULL;
    if (ok) {
        /* lambda = p_0 - (b/2) q_0 - c q_1 */
        Expr* lambda = eval_take(mk_fn3("Plus", expr_copy(cl->data.function.args[0]),
            mk_fn3("Times", make_rational(-1, 2), expr_copy(b), expr_copy(q[0])),
            mk_fn3("Times", mk_int(-1), expr_copy(c), expr_copy(q[1]))));
        QrSum Q = { NULL, 0, 0 };   /* flat: see QrSum */
        for (int k = 0; k < pd; k++)
            if (!is_int_zero(q[k]))
                qs_add(&Q, mk_fn2("Times", expr_copy(q[k]), mk_pow_int(expr_copy(x), k)));
        QrSum s = { NULL, 0, 0 };
        qs_add(&s, mk_fn2("Times", qs_take(&Q), mk_sqrt(expr_copy(rad))));
        if (lambda && !is_int_zero(lambda))
            qs_add(&s, mk_fn2("Times", expr_copy(lambda), qr_I0(a, b, c, rad, x)));
        if (lambda) expr_free(lambda);
        res = eval_take(qs_take(&s));
    }
    for (int k = 0; k <= pd + 1; k++) expr_free(q[k]);
    free(q);
    return res;
}

/* J(p) = Integrate[1/((x-p) Sqrt[rad]), x], A = rad(p):
 *   A>0 : -(1/Sqrt[A])  ArcTanh[(2A + (2 a p + b)(x-p))/(2 Sqrt[A]  Sqrt[rad])]
 *   A<0 :  (1/Sqrt[-A]) ArcTan [(2A + (2 a p + b)(x-p))/(2 Sqrt[-A] Sqrt[rad])]
 * A == 0 (pole at a branch point) -> NULL.  Borrows p,a,b,c,rad,x. */
static Expr* qr_Jp(Expr* p, Expr* a, Expr* b, Expr* c, Expr* rad, Expr* x) {
    Expr* A = eval_take(mk_fn3("Plus",
        mk_fn2("Times", expr_copy(a), mk_pow_int(expr_copy(p), 2)),
        mk_fn2("Times", expr_copy(b), expr_copy(p)), expr_copy(c)));
    if (!A) return NULL;
    int sA = qr_sign_probe(A);
    if (sA == 0) {
        Expr* z = eval_take(mk_fn1("PossibleZeroQ", expr_copy(A)));
        bool zero = z && z->type == EXPR_SYMBOL && z->data.symbol.name == SYM_True;
        if (z) expr_free(z);
        if (zero) { expr_free(A); return NULL; }   /* pole on a branch point */
        sA = 1;                                     /* indeterminate -> ArcTanh */
    }
    Expr* B   = mk_fn2("Plus", mk_fn3("Times", mk_int(2), expr_copy(a), expr_copy(p)),
                               expr_copy(b));                        /* 2 a p + b */
    Expr* xmp = mk_fn2("Plus", expr_copy(x), mk_neg(expr_copy(p))); /* x - p */
    Expr* numArg = mk_fn2("Plus", mk_fn2("Times", mk_int(2), expr_copy(A)),
                                  mk_fn2("Times", B, xmp));          /* 2A + B(x-p) */
    Expr* res;
    if (sA > 0) {
        Expr* sq = mk_sqrt(expr_copy(A));
        res = mk_neg(mk_fn2("Times", mk_inv(expr_copy(sq)),
            mk_fn1("ArcTanh", mk_fn2("Times", numArg,
                mk_inv(mk_fn3("Times", mk_int(2), sq, mk_sqrt(expr_copy(rad))))))));
    } else {
        Expr* sq = mk_sqrt(mk_neg(expr_copy(A)));
        res = mk_fn2("Times", mk_inv(expr_copy(sq)),
            mk_fn1("ArcTan", mk_fn2("Times", numArg,
                mk_inv(mk_fn3("Times", mk_int(2), sq, mk_sqrt(expr_copy(rad)))))));
    }
    expr_free(A);
    return eval_take(res);
}

/* True if `e` contains a Log (the transcendental part of I_0). */
static bool qr_has_log(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Log)) return true;
    if (qr_has_log(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (qr_has_log(e->data.function.args[i])) return true;
    return false;
}

/* Append the distinct Log[...] subexpressions of `e` to *out (borrowed). */
static void qr_collect_logs(const Expr* e, Expr*** out, size_t* n) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (head_is((Expr*)e, SYM_Log)) {
        for (size_t i = 0; i < *n; i++) if (expr_eq((*out)[i], (Expr*)e)) return;
        *out = realloc(*out, (*n + 1) * sizeof(Expr*));
        (*out)[(*n)++] = (Expr*)e;
        return;
    }
    qr_collect_logs(e->data.function.head, out, n);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        qr_collect_logs(e->data.function.args[i], out, n);
}

/* Collect[Expand[total], {Log terms..., Sqrt[rad]}, Together]: the textbook
 * shape of a symbolic-coefficient closed form.  Consumes `total`, borrows `rad`;
 * returns `total` unchanged if the tidy fails. */
static Expr* qr_tidy_closed_form(Expr* total, Expr* rad) {
    Expr** logs = NULL; size_t nlogs = 0;
    qr_collect_logs(total, &logs, &nlogs);
    Expr** keys = malloc((nlogs + 1) * sizeof(Expr*));
    for (size_t i = 0; i < nlogs; i++) keys[i] = expr_copy(logs[i]);
    keys[nlogs] = mk_sqrt(expr_copy(rad));
    free(logs);
    Expr* klist = expr_new_function(expr_new_symbol(SYM_List), keys, nlogs + 1);
    free(keys);
    Expr* ex = eval_take(internal_expand((Expr*[]){ expr_copy(total) }, 1));
    if (!ex) { expr_free(klist); return total; }
    Expr* tidy = eval_take(mk_fn3("Collect", ex, klist, expr_new_symbol(SYM_Together)));
    if (!tidy) return total;
    expr_free(total);
    return tidy;
}

/* Closed-form driver.  Borrows f,x,rad,a,b,c; returns owned antiderivative or
 * NULL (caller then tries the Euler substitution). */
static Expr* qr_direct(Expr* f, Expr* x, Expr* rad, Expr* a, Expr* b, Expr* c) {
    Expr* E = NULL, *H = NULL;
    if (!qr_split(f, rad, x, &E, &H)) return NULL;

    QrSum total = { NULL, 0, 0 };   /* flat: see QrSum */
    bool okflag = true;
    bool has_pole = false;   /* did any 1/((x-p)Sqrt[rad]) term (-> ArcTan/ArcTanh) appear? */

    /* Rational (non-radical) part E. */
    if (!is_int_zero(E)) {
        if (expr_free_of(E, x)) {
            qs_add(&total, mk_fn2("Times", expr_copy(E), expr_copy(x)));
        } else {
            qr_depth++;
            Expr* gE = integrate_in(E, x);
            qr_depth--;
            if (!gE) okflag = false;
            else qs_add(&total, gE);
        }
    }
    expr_free(E);
    if (!okflag) { expr_free(H); qs_free(&total); return NULL; }

    /* Radical part: partial-fraction H, classify each term. */
    Expr* Hp = eval_take(mk_fn2("Apart", H, expr_copy(x)));   /* consumes H */
    if (!Hp) { qs_free(&total); return NULL; }

    QrSum poly_sum = { NULL, 0, 0 };
    Expr* one_term[1] = { Hp };
    size_t nterms; Expr** terms;
    if (head_is(Hp, SYM_Plus)) { nterms = Hp->data.function.arg_count; terms = Hp->data.function.args; }
    else                       { nterms = 1; terms = one_term; }

    for (size_t i = 0; i < nterms && okflag; i++) {
        Expr* t = terms[i];
        Expr* dent = eval_take(mk_fn1("Expand",
                        eval_take(mk_fn1("Denominator", expr_copy(t)))));
        if (!dent) { okflag = false; break; }
        if (expr_free_of(dent, x)) {          /* polynomial-in-x term */
            qs_add(&poly_sum, expr_copy(t));
            expr_free(dent);
            continue;
        }
        int deg = get_degree_poly(dent, x);
        if (deg != 1) { expr_free(dent); okflag = false; break; }   /* higher/irreducible pole */
        Expr* A1 = get_coeff(dent, x, 1);
        Expr* A0 = get_coeff(dent, x, 0);
        expr_free(dent);
        Expr* numt = eval_take(mk_fn1("Numerator", expr_copy(t)));
        if (!A1 || !A0 || !numt || !expr_free_of(numt, x)) {
            if (A1) expr_free(A1);
            if (A0) expr_free(A0);
            if (numt) expr_free(numt);
            okflag = false; break;
        }
        /* term = numt/(A1 x + A0) = (numt/A1)/(x - p), p = -A0/A1. */
        Expr* p     = cancel_together(mk_fn2("Times", mk_neg(A0), mk_inv(expr_copy(A1))));
        Expr* coeff = cancel_together(mk_fn2("Times", numt, mk_inv(A1)));
        Expr* J = p ? qr_Jp(p, a, b, c, rad, x) : NULL;
        if (p) expr_free(p);
        if (!J) { if (coeff) expr_free(coeff); okflag = false; break; }
        has_pole = true;
        qs_add(&total, mk_fn2("Times", coeff, J));
    }
    expr_free(Hp);
    if (!okflag) { qs_free(&poly_sum); qs_free(&total); return NULL; }

    /* Polynomial part: sum_n Coefficient[poly,x,n] * I_n. */
    Expr* poly_acc = eval_take(mk_fn1("Expand", qs_take(&poly_sum)));
    if (poly_acc && !is_int_zero(poly_acc)) {
        int pd = get_degree_poly(poly_acc, x);
        /* Each I_n holds I_{n-1} and I_{n-2} unexpanded, so the closed form of
         * a degree-pd part grows like Fibonacci(pd): past QR_MAX_POLY_DEGREE
         * the polynomial part is reduced as a whole (qr_poly_reduce, numeric
         * a, b, c), else the stage declines to the Euler substitution (and the
         * later stages). */
        bool reduced = false;
        if (pd > QR_MAX_POLY_DEGREE && qr_numeric(a) && qr_numeric(b) && qr_numeric(c)) {
            Expr* cl = eval_take(mk_fn2("CoefficientList", expr_copy(poly_acc), expr_copy(x)));
            Expr* r = cl ? qr_poly_reduce(cl, pd, a, b, c, rad, x) : NULL;
            if (cl) expr_free(cl);
            if (r) { qs_add(&total, r); reduced = true; }
        }
        if (!reduced && (pd < 0 || pd > QR_MAX_POLY_DEGREE)) okflag = false;
        Expr** In = (okflag && !reduced) ? qr_In_table(pd, a, b, c, rad, x) : NULL;
        if (okflag && !reduced && !In) okflag = false;
        for (int n = 0; n <= pd && okflag && !reduced; n++) {
            Expr* qn = get_coeff(poly_acc, x, n);
            if (!qn || is_int_zero(qn)) { if (qn) expr_free(qn); continue; }
            qs_add(&total, mk_fn2("Times", qn, expr_copy(In[n])));
        }
        if (In) qr_In_free(In, pd);
    }
    if (poly_acc) expr_free(poly_acc);
    if (!okflag) { qs_free(&total); return NULL; }

    Expr* total_e = eval_take(qs_take(&total));
    /* A pure polynomial-over-Sqrt[rad] integrand with a SYMBOLIC leading
     * coefficient (no ArcTan/ArcTanh pole term).  This used to decline to the
     * Euler substitution, guarding a costly symbolic Simplify in a
     * differentiate-back check that no longer reproduces: the quadrad, Goursat,
     * dispatch, linrad and Weierstrass suites pass identically and in the same
     * time either way.  The Euler form it fell back to is a rational function of
     * (Sqrt[rad] - Sqrt[a] x) that a SECOND quadrature cannot close (the double
     * quadrature of the missing-y ODE y''y''' == a Sqrt[1 + b^2 y''^2] spun for
     * 110 s, unevaluated), so emit the textbook closed form instead, collected
     * over Sqrt[rad] and its Log (the nested I_n recurrence distributed, so a
     * cancelled I_0 vanishes: (k x + c)/Sqrt[1 - (k x + c)^2] -> -Sqrt[..]/k):
     *   ((b + 2 a x) Sqrt[rad])/(4 a) + ((4 a c - b^2) Log[..])/(8 a^(3/2)).
     * MATHILDA_QR_SYMBOLIC_EULER restores the old decline for A/B. */
    if (!has_pole && expr_numeric_sign(a) == 0 && total_e) {
        if (getenv("MATHILDA_QR_SYMBOLIC_EULER") && qr_has_log(total_e)) {
            expr_free(total_e); return NULL;
        }
        total_e = qr_tidy_closed_form(total_e, rad);
    }
    return total_e;
}

/* ---------------------------------------------------------------------- */
/* Core driver                                                            */
/* ---------------------------------------------------------------------- */

static Expr* qr_core(Expr* f, Expr* x) {
    if (x->type != EXPR_SYMBOL) return NULL;
    if (expr_free_of(f, x))      return NULL;   /* nothing to integrate in x */
    if (qr_depth >= QR_MAX_DEPTH) return NULL;

    Expr* rad = NULL, *rade = NULL;
    Expr* a = NULL, *b = NULL, *c = NULL;
    Expr* exy = NULL, *y = NULL, *u = NULL, *su = NULL;
    Expr* sq = NULL, *sqval = NULL;   /* opaque Sqrt[a] stand-in and its value */
    Expr* result = NULL;

    /* --- 1. Identify the shared degree-2 radicand. --- */
    int found = 0;
    bool ok = true;
    qr_scan(f, x, &rad, &found, &ok);
    if (!ok || !found || !rad) goto done;

    /* a x^2 + b x + c coefficients (a != 0 since deg == 2). */
    rade = eval_take(internal_expand((Expr*[]){ expr_copy(rad) }, 1));
    if (!rade) goto done;
    a = get_coeff(rade, x, 2);
    b = get_coeff(rade, x, 1);
    c = get_coeff(rade, x, 0);
    if (!a || !b || !c) goto done;
    if (is_int_zero(b) && is_int_zero(c)) goto done;   /* degenerate Sqrt[a x^2] */

    /* --- Narrow real-form recognizer: k/Sqrt[c - x^2] (c free of x) ->
     * k ArcSin[x/Sqrt[c]].  The general path below drives this symbolic form
     * (a = -1, b = 0, c symbolic) through the Euler substitution, which emits a
     * complex Log antiderivative; the ArcSin form is the standard real one (and
     * matches the CRC table).  Restricted to the exact a = -1, b = 0 shape with
     * an x-free numerator, so nothing else is diverted. --- */
    if (is_int_zero(b) && expr_free_of(c, x) &&
        a->type == EXPR_INTEGER && a->data.integer == -1) {
        Expr* k = eval_take(mk_fn2("Times", expr_copy(f), mk_sqrt(expr_copy(rad))));
        if (k && expr_free_of(k, x)) {
            /* ArcSin[x/Sqrt[c]]' = 1/(Sqrt[c] Sqrt[1 - x^2/c]), which is
             * 1/Sqrt[c - x^2] for every complex x only when Sqrt[c] is a
             * positive real (Sqrt[c] Sqrt[w] = Sqrt[c w] for c > 0).  For a
             * numeric c that is not positive (c = -1: ArcSin[-I x] =
             * -I ArcSinh[x], wrong wherever Im[-1 - x^2] < 0) use
             *   ArcTan[x/Sqrt[c - x^2]],  derivative c/s^3 / (c/s^2) = 1/s,
             * an identity for every c and x.  A symbolic c keeps ArcSin. */
            Expr* arg;
            if (has_variables(c) || expr_numeric_sign(c) > 0)
                arg = mk_fn1("ArcSin", mk_fn2("Times", expr_copy(x),
                          mk_inv(mk_sqrt(expr_copy(c)))));
            else
                arg = mk_fn1("ArcTan", mk_fn2("Times", expr_copy(x),
                          mk_inv(mk_sqrt(expr_copy(rad)))));
            result = eval_take(mk_fn2("Times", k, arg));
            goto done;
        }
        if (k) expr_free(k);
    }

    /* --- Preferred closed-form path (ArcTan/ArcTanh/ArcSinh/ArcSin/Log). ---
     * Emits clean antiderivatives directly; falls through to the Euler
     * substitution below when it cannot fully decompose the integrand. */
    result = qr_direct(f, x, rad, a, b, c);
    if (result) goto done;

    /* --- 3. Choose exactly one real-valued Euler substitution. --- */
    int branch;
    {
        int sa = expr_numeric_sign(a);
        if (sa > 0) {
            branch = 1;
        } else if (sa < 0 && qr_disc_sign(a, b, c) > 0) {
            branch = 3;
        } else if (has_variables(a)) {
            branch = 1;
        } else {
            goto done;   /* no real branch (e.g. a < 0, disc <= 0) */
        }
    }

    /* --- 2. Substitute radicals -> y and require a rational function. --- */
    y = mth_scratch_symbol("Integrate`QuadraticRadicals`y");   /* reclaimed after */
    const char* yname = y->data.symbol.name;
    {
        Expr* one = mk_int(1);
        exy = poly_subst_radical_to_gen(f, rad, one, 2, yname);
        expr_free(one);
    }
    if (exy) exy = cancel_together(exy);
    if (!exy) goto done;
    {
        Expr* num = eval_take(mk_fn1("Numerator",   expr_copy(exy)));
        Expr* den = eval_take(mk_fn1("Denominator", expr_copy(exy)));
        Expr* vars2[2] = { x, y };
        bool rat_ok = num && den &&
                      is_polynomial(num, vars2, 2) &&
                      is_polynomial(den, vars2, 2);
        if (num) expr_free(num);
        if (den) expr_free(den);
        if (!rat_ok) goto done;
    }

    /* Fresh substitution variable u. */
    u = mth_scratch_symbol("Integrate`QuadraticRadicals`u");

    /* A SYMBOLIC leading coefficient enters the substitution as an opaque symbol
     * sq standing for Sqrt[a], not as Sqrt[a] itself.  The u-integrand otherwise
     * mixes Sqrt[a^2], (a^2)^(3/2) and a^3, which the rational integrator reads as
     * unrelated symbols: the Hermite gcd misses a repeated factor and the log part
     * becomes a RootSum over a multiple root -- 0 (a DROPPED Log term, a wrong
     * antiderivative of Sqrt[(a x + c)^2 - 1]) or a bogus RootSum.  The u-integral
     * is exact for a GENERIC sq, so sq -> PowerExpand[Sqrt[Factor[a]]] (any
     * square root of a) afterwards is exact wherever the specialisation is
     * defined: a^2 -> a, 4 a^2 b^6 -> 2 a b^3.  Where it is not (a 0/0 at
     * sq^2 = a) the stage declines: see the back-substitution below. */
    /* The same holds for a NUMERIC a that is not a perfect square: Sqrt[3/8] =
     * Sqrt[3/2]/2 is a number-field generator the rational integrator reads as
     * an indeterminate, so the Hermite gcd missed the repeated factor (the
     * exquo "failed to produce a zero remainder" warnings) and the log part
     * divided by zero -- Integrate[(5/6 + 7 x/4 + 3 x^2/8)^(-5/2), x] and the
     * x^-3 (a + b x + c x^2)^(+-3/2) family answered Indeterminate.  The opaque
     * sq keeps the u-integral rational over Q; Sqrt[a] is put back at the end. */
    bool irrational_root = false;
    if (branch == 1 && expr_numeric_sign(a) > 0) {
        Expr* r = eval_take(mk_sqrt(expr_copy(a)));
        int64_t rn, rd;
        irrational_root = r && !is_rational(r, &rn, &rd) &&
                          !(r->type == EXPR_INTEGER || r->type == EXPR_BIGINT);
        if (r) expr_free(r);
    }
    if (branch == 1 && (expr_numeric_sign(a) == 0 || irrational_root)) {
        sq = mth_scratch_symbol("Integrate`QuadraticRadicals`s");
        sqval = irrational_root
              ? eval_take(mk_sqrt(expr_copy(a)))
              : eval_take(mk_fn1("PowerExpand", mk_sqrt(eval_take(mk_fn1("Factor", expr_copy(a))))));
        if (!sqval) goto done;
    }

    /* --- 4. Rationalise: exy * dx /. {y -> ysub, x -> X}, then Cancel. --- */
    {
        QrSub s = qr_sub_eval((branch == 1) ? qr_euler1(a, b, c, rad, x, u, sq)
                                            : qr_euler3(a, b, c, rad, x, u));
        if (!s.X || !s.ysub || !s.dx || !s.U) {
            if (s.X) expr_free(s.X);
            if (s.ysub) expr_free(s.ysub);
            if (s.dx) expr_free(s.dx);
            if (s.U) expr_free(s.U);
            goto done;
        }
        su = s.U;                                       /* freed at done */
        Expr* prod  = mk_fn2("Times", expr_copy(exy), s.dx);   /* consumes s.dx */
        Expr* ruleY = mk_fn2("Rule", expr_copy(y), s.ysub);    /* consumes s.ysub */
        Expr* ruleX = mk_fn2("Rule", expr_copy(x), s.X);       /* consumes s.X */
        Expr* integrand = replace_rules2(prod, ruleY, ruleX);  /* consumes all */
        if (integrand) integrand = cancel_together(integrand);

        /* --- 5. Recurse and back-substitute. --- */
        if (integrand) {
            qr_depth++;
            Expr* G = integrate_in(integrand, u);
            qr_depth--;
            expr_free(integrand);
            if (G) result = replace_one(G, u, su);     /* consumes G; borrows su */
            /* The u-integral is exact for a GENERIC sq, not for every value:
             * at sq^2 = a the integrand's denominator can acquire a factor the
             * generic answer divides by (Integrate[(-1 - 2 x - s)/(-1 + 2 x +
             * 2 x^2 - s + x s), x], s = Sqrt[-1 + 2 x + 2 x^2], has
             * Sqrt[-128 + 96 sq^4 - 32 sq^6] = 0 at sq = Sqrt[2]), and the
             * answer specialised to Indeterminate with Power::infy and
             * Infinity::indet.  The specialisation is a probe: quiet (invisible
             * to Check[] too), and a singular value declines the stage. */
            if (result && sq) {
                unsigned long fired = mth_msg_fired_count();
                mth_msg_suppress_push();
                result = replace_one(result, sq, sqval);
                mth_msg_suppress_pop();
                mth_msg_fired_restore(fired);
                if (qr_has_singular(result)) {
                    expr_free(result);
                    result = NULL;
                }
            }
        }
    }

done:
    if (rad)  expr_free(rad);
    if (rade) expr_free(rade);
    if (a)    expr_free(a);
    if (b)    expr_free(b);
    if (c)    expr_free(c);
    if (exy)  expr_free(exy);
    if (y)    expr_free(y);
    if (u)    expr_free(u);
    if (su)   expr_free(su);
    if (sq)   expr_free(sq);
    if (sqval) expr_free(sqval);
    return result;
}

/* ---------------------------------------------------------------------- */
/* Public entry points                                                    */
/* ---------------------------------------------------------------------- */

Expr* integrate_quadrad_try(Expr* f, Expr* x) {
    return qr_core(f, x);
}

Expr* builtin_integrate_quadrad(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* x = res->data.function.args[1];
    return qr_core(f, x);
}

void integrate_quadrad_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&qr_depth);
    symtab_add_builtin("Integrate`QuadraticRadicals", builtin_integrate_quadrad);
    symtab_get_def("Integrate`QuadraticRadicals")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`QuadraticRadicals",
        "Integrate`QuadraticRadicals[f, x] integrates a rational function of x and\n"
        "square roots (a x^2 + b x + c)^(m/2) sharing one quadratic argument. It\n"
        "first tries the closed forms (ArcTan/ArcTanh/ArcSinh/ArcSin/Log, also for a\n"
        "symbolic a), else applies a single real-valued Euler substitution chosen\n"
        "by the sign of a (and, when a < 0, of the discriminant), reduces f to a\n"
        "rational function of u, integrates that, and back-substitutes. The\n"
        "substitution is exact, so the result is not re-verified. Strict: returns\n"
        "unevaluated when f is not of this form or the reduced integral does not\n"
        "close.");
}
