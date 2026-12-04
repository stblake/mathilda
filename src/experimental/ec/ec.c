/* ec.c -- Experimental`EllipticCurve`: the group of a short-Weierstrass curve
 * over a prime field, in native arithmetic.
 *
 * A curve is the list {a, b, p}: y^2 = x^3 + a x + b over F_p, p an odd prime
 * above 3 and 4 a^3 + 27 b^2 nonzero mod p.  A point is {x, y} with 0 <= x,
 * y < p, or {} for the point at infinity -- the convention of the in-language
 * elliptic-curve code these heads stand in for (benchmarks 105, 106).
 *
 *   ECPointQ[curve, P]                 True when P is a point of the curve
 *   ECAdd[curve, P, Q]                 P + Q (P + P is the doubling)
 *   ECMultiply[curve, k, P]            k P, any integer k (negative: -|k| P)
 *   ECLinearCombination[curve, {k1, k2}, {P, Q}]   k1 P + k2 Q
 *
 * The group law has one answer, so every result is exactly the affine point
 * the textbook formulas give (and the in-language implementations in the
 * benchmarks, which carry the same CHECK values).  Internally:
 *
 *   - Jacobian coordinates (X : Y : Z) ~ (X/Z^2, Y/Z^3), so a scalar
 *     multiplication takes ONE modular inversion, at the end;
 *   - the scalar in width-4 non-adjacent form, with the odd multiples
 *     P, 3P, 5P, 7P precomputed: about bits/5 additions besides the doublings;
 *   - k1 P + k2 Q by interleaving both wNAF expansions over shared doublings
 *     (Shamir's trick), the cost of ECDSA verification's u1 G + u2 Q;
 *   - a = 0 (secp256k1, BN curves) skips the a Z^4 term of the doubling.
 *
 * p is not tested for primality (a 256-bit test costs more than the
 * arithmetic); a composite p shows when an inversion fails, and the call then
 * returns unevaluated with ECAdd::nprime (and its siblings).  Inputs are
 * validated: the curve is checked nonsingular and every point on it.
 *
 * Symbolic bignum objects: no packed-array or Compile surface (as for the
 * other Experimental` heads).  Memory: arguments borrowed; results fresh. */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "message.h"
#include "print.h"
#include "sym_names.h"
#include <gmp.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define EC_CTX "Experimental`EllipticCurve`"
#define EC_POINTQ EC_CTX "ECPointQ"
#define EC_ADD    EC_CTX "ECAdd"
#define EC_MUL    EC_CTX "ECMultiply"
#define EC_LIN    EC_CTX "ECLinearCombination"

#define EC_W 4                          /* wNAF window */
#define EC_NPRE (1 << (EC_W - 2))       /* odd multiples 1, 3, ..., 2^(w-1) - 1 */

typedef struct {
    mpz_t p, a, b;
    bool a0;                            /* a == 0 */
    mpz_t t[10];                        /* scratch for the point formulas */
} Curve;

typedef struct { mpz_t X, Y, Z; } JPt;  /* Z == 0: the point at infinity */

/* ---------------------------------------------------------------- input -- */

static bool get_int(const Expr* e, mpz_t out) {
    if (e->type == EXPR_INTEGER) { mth_mpz_set_i64(out, e->data.integer); return true; }
    if (e->type == EXPR_BIGINT) { mpz_set(out, e->data.bigint); return true; }
    return false;
}

static bool is_list(const Expr* e, size_t n) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List &&
           (n == (size_t)-1 || e->data.function.arg_count == n);
}

static void msg_with(const char* head, const char* tag, const char* fmt, const Expr* e) {
    char* s = expr_to_string((Expr*)e);
    mth_message(head, tag, fmt, s ? s : "");
    free(s);
}

static void curve_clear(Curve* C) {
    mpz_clears(C->p, C->a, C->b, NULL);
    for (int i = 0; i < 10; i++) mpz_clear(C->t[i]);
}

/* {a, b, p} with p odd > 3 and 4 a^3 + 27 b^2 != 0 mod p; false with
 * head::curve otherwise (C is then left cleared). */
static bool read_curve(const char* head, const Expr* e, Curve* C) {
    mpz_inits(C->p, C->a, C->b, NULL);
    for (int i = 0; i < 10; i++) mpz_init(C->t[i]);
    bool ok = is_list(e, 3) && get_int(e->data.function.args[0], C->a) &&
              get_int(e->data.function.args[1], C->b) && get_int(e->data.function.args[2], C->p) &&
              mpz_cmp_ui(C->p, 3) > 0 && mpz_odd_p(C->p);
    if (ok) {
        mpz_mod(C->a, C->a, C->p);
        mpz_mod(C->b, C->b, C->p);
        mpz_t d, u;
        mpz_inits(d, u, NULL);
        mpz_powm_ui(d, C->a, 3, C->p);
        mpz_mul_ui(d, d, 4);
        mpz_mul(u, C->b, C->b);
        mpz_mul_ui(u, u, 27);
        mpz_add(d, d, u);
        mpz_mod(d, d, C->p);
        ok = mpz_sgn(d) != 0;
        mpz_clears(d, u, NULL);
    }
    if (!ok) {
        msg_with(head, "curve",
                 "`%s` is not a curve {a, b, p}: integers with p odd and above 3 "
                 "and 4 a^3 + 27 b^2 nonzero mod p.", e);
        curve_clear(C);
        return false;
    }
    C->a0 = mpz_sgn(C->a) == 0;
    return true;
}

/* {x, y} on the curve (coordinates reduced mod p) or {} (infinity) into J;
 * 0 on success, 1 when e is not of the point shape, 2 when it is off the
 * curve.  J must be initialised. */
static int read_point(const Curve* C, const Expr* e, JPt* J) {
    if (is_list(e, 0)) { mpz_set_ui(J->X, 1); mpz_set_ui(J->Y, 1); mpz_set_ui(J->Z, 0); return 0; }
    if (!is_list(e, 2) || !get_int(e->data.function.args[0], J->X) ||
        !get_int(e->data.function.args[1], J->Y)) return 1;
    mpz_mod(J->X, J->X, C->p);
    mpz_mod(J->Y, J->Y, C->p);
    mpz_set_ui(J->Z, 1);
    mpz_t l, r;
    mpz_inits(l, r, NULL);
    mpz_mul(l, J->Y, J->Y);
    mpz_mod(l, l, C->p);
    mpz_mul(r, J->X, J->X);
    mpz_add(r, r, C->a);
    mpz_mul(r, r, J->X);
    mpz_add(r, r, C->b);
    mpz_mod(r, r, C->p);
    int on = mpz_cmp(l, r) == 0;
    mpz_clears(l, r, NULL);
    return on ? 0 : 2;
}

static bool read_point_msg(const char* head, const Curve* C, const Expr* e, JPt* J) {
    int r = read_point(C, e, J);
    if (r == 0) return true;
    msg_with(head, "point",
             "`%s` is not a point of the curve: expected {x, y} with y^2 == x^3 + a x + b "
             "mod p, or {} for the point at infinity.", e);
    return false;
}

static void jpt_init(JPt* P) { mpz_inits(P->X, P->Y, P->Z, NULL); }
static void jpt_clear(JPt* P) { mpz_clears(P->X, P->Y, P->Z, NULL); }
static void jpt_set(JPt* R, const JPt* P) { mpz_set(R->X, P->X); mpz_set(R->Y, P->Y); mpz_set(R->Z, P->Z); }
static bool jpt_inf(const JPt* P) { return mpz_sgn(P->Z) == 0; }

/* ----------------------------------------------------- field arithmetic -- */

static inline void fmul(mpz_t r, const mpz_t x, const mpz_t y, const Curve* C) {
    mpz_mul(r, x, y);
    mpz_mod(r, r, C->p);
}
static inline void fsub(mpz_t r, const mpz_t x, const mpz_t y, const Curve* C) {
    mpz_sub(r, x, y);
    if (mpz_sgn(r) < 0) mpz_add(r, r, C->p);
}
static inline void fadd(mpz_t r, const mpz_t x, const mpz_t y, const Curve* C) {
    mpz_add(r, x, y);
    if (mpz_cmp(r, C->p) >= 0) mpz_sub(r, r, C->p);
}
static inline void fmul_ui(mpz_t r, const mpz_t x, unsigned long k, const Curve* C) {
    mpz_mul_ui(r, x, k);
    mpz_mod(r, r, C->p);
}

/* ------------------------------------------------------- the group law -- */

/* R = 2 P (R may be P). */
static void jdbl(JPt* R, const JPt* P, Curve* C) {
    if (jpt_inf(P) || mpz_sgn(P->Y) == 0) { mpz_set_ui(R->X, 1); mpz_set_ui(R->Y, 1); mpz_set_ui(R->Z, 0); return; }
    mpz_t *XX = &C->t[0], *YY = &C->t[1], *YYYY = &C->t[2], *S = &C->t[3], *M = &C->t[4], *u = &C->t[5];
    fmul(*XX, P->X, P->X, C);
    fmul(*YY, P->Y, P->Y, C);
    fmul(*YYYY, *YY, *YY, C);
    fmul(*S, P->X, *YY, C);
    fmul_ui(*S, *S, 4, C);                         /* S = 4 X Y^2 */
    fmul_ui(*M, *XX, 3, C);                        /* M = 3 X^2 + a Z^4 */
    if (!C->a0) {
        fmul(*u, P->Z, P->Z, C);
        fmul(*u, *u, *u, C);
        fmul(*u, *u, C->a, C);
        fadd(*M, *M, *u, C);
    }
    fmul(*u, P->Y, P->Z, C);                       /* Z3 = 2 Y Z (before Y changes) */
    fadd(R->Z, *u, *u, C);
    fmul(R->X, *M, *M, C);                         /* X3 = M^2 - 2 S */
    fsub(R->X, R->X, *S, C);
    fsub(R->X, R->X, *S, C);
    fsub(*u, *S, R->X, C);                         /* Y3 = M (S - X3) - 8 Y^4 */
    fmul(*u, *M, *u, C);
    fmul_ui(*YYYY, *YYYY, 8, C);
    fsub(R->Y, *u, *YYYY, C);
}

/* R = P + Q (R may alias either). */
static void jadd(JPt* R, const JPt* P, const JPt* Q, Curve* C) {
    if (jpt_inf(P)) { jpt_set(R, Q); return; }
    if (jpt_inf(Q)) { jpt_set(R, P); return; }
    mpz_t *Z1Z1 = &C->t[0], *Z2Z2 = &C->t[1], *U1 = &C->t[2], *U2 = &C->t[3],
          *S1 = &C->t[4], *S2 = &C->t[5], *H = &C->t[6], *r = &C->t[7], *HH = &C->t[8], *HHH = &C->t[9];
    fmul(*Z1Z1, P->Z, P->Z, C);
    fmul(*Z2Z2, Q->Z, Q->Z, C);
    fmul(*U1, P->X, *Z2Z2, C);
    fmul(*U2, Q->X, *Z1Z1, C);
    fmul(*S1, P->Y, Q->Z, C);
    fmul(*S1, *S1, *Z2Z2, C);
    fmul(*S2, Q->Y, P->Z, C);
    fmul(*S2, *S2, *Z1Z1, C);
    fsub(*H, *U2, *U1, C);
    fsub(*r, *S2, *S1, C);
    if (mpz_sgn(*H) == 0) {
        if (mpz_sgn(*r) == 0) { JPt T; jpt_init(&T); jpt_set(&T, P); jdbl(R, &T, C); jpt_clear(&T); return; }
        mpz_set_ui(R->X, 1); mpz_set_ui(R->Y, 1); mpz_set_ui(R->Z, 0);   /* P = -Q */
        return;
    }
    fmul(*HH, *H, *H, C);
    fmul(*HHH, *HH, *H, C);
    fmul(*U1, *U1, *HH, C);                        /* V = U1 H^2 */
    fmul(R->Z, P->Z, Q->Z, C);                     /* Z3 = Z1 Z2 H */
    fmul(R->Z, R->Z, *H, C);
    fmul(*Z1Z1, *r, *r, C);                        /* X3 = r^2 - H^3 - 2 V */
    fsub(*Z1Z1, *Z1Z1, *HHH, C);
    fsub(*Z1Z1, *Z1Z1, *U1, C);
    fsub(R->X, *Z1Z1, *U1, C);
    fsub(*U1, *U1, R->X, C);                       /* Y3 = r (V - X3) - S1 H^3 */
    fmul(*U1, *r, *U1, C);
    fmul(*S1, *S1, *HHH, C);
    fsub(R->Y, *U1, *S1, C);
}

static void jneg(JPt* R, const JPt* P, const Curve* C) {
    jpt_set(R, P);
    if (mpz_sgn(R->Y)) mpz_sub(R->Y, C->p, R->Y);
}

/* The affine point as an Expr ({} at infinity); NULL when Z has no inverse
 * (p composite), with head::nprime. */
static Expr* to_affine(const char* head, const JPt* P, Curve* C) {
    if (jpt_inf(P)) return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    mpz_t zi, z2, x, y;
    mpz_inits(zi, z2, x, y, NULL);
    Expr* out = NULL;
    if (!mpz_invert(zi, P->Z, C->p)) {
        char* ps = mpz_get_str(NULL, 10, C->p);
        mth_message(head, "nprime", "The modulus %s is not prime: an inversion failed.", ps);
        mth_gmp_str_free(ps);
    } else {
        fmul(z2, zi, zi, C);
        fmul(x, P->X, z2, C);
        fmul(z2, z2, zi, C);
        fmul(y, P->Y, z2, C);
        Expr* a[2] = { expr_bigint_normalize(expr_new_bigint_from_mpz(x)),
                       expr_bigint_normalize(expr_new_bigint_from_mpz(y)) };
        out = expr_new_function(expr_new_symbol(SYM_List), a, 2);
    }
    mpz_clears(zi, z2, x, y, NULL);
    return out;
}

/* --------------------------------------------------- scalar multiplication -- */

/* Width-EC_W NAF of |k|, least significant digit first; returns the length.
 * digits must hold bits(k) + 1 entries. */
static size_t wnaf(const mpz_t k, int8_t* digits) {
    mpz_t d;
    mpz_init(d);
    mpz_abs(d, k);
    size_t n = 0;
    const long W = 1L << EC_W, H = 1L << (EC_W - 1);
    while (mpz_sgn(d) > 0) {
        long z = 0;
        if (mpz_odd_p(d)) {
            z = (long)mpz_fdiv_ui(d, (unsigned long)W);
            if (z >= H) z -= W;
            if (z > 0) mpz_sub_ui(d, d, (unsigned long)z);
            else mpz_add_ui(d, d, (unsigned long)(-z));
        }
        digits[n++] = (int8_t)z;
        mpz_tdiv_q_2exp(d, d, 1);
    }
    mpz_clear(d);
    return n;
}

/* pre[i] = (2 i + 1) P. */
static void odd_multiples(JPt* pre, const JPt* P, Curve* C) {
    jpt_set(&pre[0], P);
    if (EC_NPRE > 1) {
        JPt P2;
        jpt_init(&P2);
        jdbl(&P2, P, C);
        for (int i = 1; i < EC_NPRE; i++) jadd(&pre[i], &pre[i - 1], &P2, C);
        jpt_clear(&P2);
    }
}

/* R = sum of k_i P_i over n terms (n = 1 or 2), interleaving the wNAFs over
 * one chain of doublings. */
static void multi_mul(JPt* R, mpz_t* ks, const JPt* Ps, int n, Curve* C) {
    int8_t* dg[2] = { NULL, NULL };
    size_t len[2] = { 0, 0 }, top = 0;
    JPt pre[2][EC_NPRE];
    for (int j = 0; j < n; j++) {
        dg[j] = malloc(mpz_sizeinbase(ks[j], 2) + 2);
        len[j] = wnaf(ks[j], dg[j]);
        if (len[j] > top) top = len[j];
        for (int i = 0; i < EC_NPRE; i++) jpt_init(&pre[j][i]);
        JPt base;
        jpt_init(&base);
        if (mpz_sgn(ks[j]) < 0) jneg(&base, &Ps[j], C); else jpt_set(&base, &Ps[j]);
        odd_multiples(pre[j], &base, C);
        jpt_clear(&base);
    }
    JPt T;
    jpt_init(&T);
    mpz_set_ui(R->X, 1); mpz_set_ui(R->Y, 1); mpz_set_ui(R->Z, 0);
    for (size_t i = top; i-- > 0; ) {
        jdbl(R, R, C);
        for (int j = 0; j < n; j++) {
            if (i >= len[j] || dg[j][i] == 0) continue;
            int d = dg[j][i];
            if (d > 0) jadd(R, R, &pre[j][d / 2], C);
            else { jneg(&T, &pre[j][(-d) / 2], C); jadd(R, R, &T, C); }
        }
    }
    jpt_clear(&T);
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < EC_NPRE; i++) jpt_clear(&pre[j][i]);
        free(dg[j]);
    }
}

/* -------------------------------------------------------------- builtins -- */

static Expr* builtin_ec_pointq(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Curve C;
    if (!read_curve(EC_POINTQ, res->data.function.args[0], &C)) return NULL;
    JPt P;
    jpt_init(&P);
    int r = read_point(&C, res->data.function.args[1], &P);
    jpt_clear(&P);
    curve_clear(&C);
    return expr_new_symbol(r == 0 ? SYM_True : SYM_False);
}

static Expr* builtin_ec_add(Expr* res) {
    if (res->data.function.arg_count != 3) return NULL;
    Curve C;
    if (!read_curve(EC_ADD, res->data.function.args[0], &C)) return NULL;
    JPt P, Q, R;
    jpt_init(&P); jpt_init(&Q); jpt_init(&R);
    Expr* out = NULL;
    if (read_point_msg(EC_ADD, &C, res->data.function.args[1], &P) &&
        read_point_msg(EC_ADD, &C, res->data.function.args[2], &Q)) {
        if (jpt_inf(&P) || jpt_inf(&Q)) {
            out = to_affine(EC_ADD, jpt_inf(&P) ? &Q : &P, &C);
        } else {
            /* Both affine (Z = 1): the chord / tangent formula takes one
             * inversion and three products, against a Jacobian addition and
             * its conversion back. */
            mpz_t *num = &C.t[0], *den = &C.t[1], *lam = &C.t[2], *x3 = &C.t[3], *y3 = &C.t[4];
            bool inf = false;
            if (mpz_cmp(P.X, Q.X) != 0) {
                fsub(*num, Q.Y, P.Y, &C);
                fsub(*den, Q.X, P.X, &C);
            } else if (mpz_cmp(P.Y, Q.Y) == 0 && mpz_sgn(P.Y) != 0) {
                fmul(*num, P.X, P.X, &C);             /* (3 x^2 + a) / (2 y) */
                fmul_ui(*num, *num, 3, &C);
                fadd(*num, *num, C.a, &C);
                fadd(*den, P.Y, P.Y, &C);
            } else {
                inf = true;                           /* P = -Q */
            }
            if (inf) {
                out = expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
            } else if (!mpz_invert(*lam, *den, C.p)) {
                char* ps = mpz_get_str(NULL, 10, C.p);
                mth_message(EC_ADD, "nprime", "The modulus %s is not prime: an inversion failed.", ps);
                mth_gmp_str_free(ps);
            } else {
                fmul(*lam, *lam, *num, &C);
                fmul(*x3, *lam, *lam, &C);
                fsub(*x3, *x3, P.X, &C);
                fsub(*x3, *x3, Q.X, &C);
                fsub(*y3, P.X, *x3, &C);
                fmul(*y3, *lam, *y3, &C);
                fsub(*y3, *y3, P.Y, &C);
                Expr* a[2] = { expr_bigint_normalize(expr_new_bigint_from_mpz(*x3)),
                               expr_bigint_normalize(expr_new_bigint_from_mpz(*y3)) };
                out = expr_new_function(expr_new_symbol(SYM_List), a, 2);
            }
        }
    }
    jpt_clear(&P); jpt_clear(&Q); jpt_clear(&R);
    curve_clear(&C);
    return out;
}

static Expr* builtin_ec_multiply(Expr* res) {
    if (res->data.function.arg_count != 3) return NULL;
    mpz_t k;
    mpz_init(k);
    if (!get_int(res->data.function.args[1], k)) {
        msg_with(EC_MUL, "int", "The scalar `%s` is not an integer.", res->data.function.args[1]);
        mpz_clear(k);
        return NULL;
    }
    Curve C;
    if (!read_curve(EC_MUL, res->data.function.args[0], &C)) { mpz_clear(k); return NULL; }
    JPt P, R;
    jpt_init(&P); jpt_init(&R);
    Expr* out = NULL;
    if (read_point_msg(EC_MUL, &C, res->data.function.args[2], &P)) {
        multi_mul(&R, &k, &P, 1, &C);
        out = to_affine(EC_MUL, &R, &C);
    }
    jpt_clear(&P); jpt_clear(&R);
    curve_clear(&C);
    mpz_clear(k);
    return out;
}

static Expr* builtin_ec_lincomb(Expr* res) {
    if (res->data.function.arg_count != 3) return NULL;
    const Expr* ke = res->data.function.args[1];
    const Expr* pe = res->data.function.args[2];
    if (!is_list(ke, 2) || !is_list(pe, 2)) {
        mth_message(EC_LIN, "args", "Expected {k1, k2} and {P, Q}.");
        return NULL;
    }
    mpz_t ks[2];
    mpz_inits(ks[0], ks[1], NULL);
    if (!get_int(ke->data.function.args[0], ks[0]) || !get_int(ke->data.function.args[1], ks[1])) {
        msg_with(EC_LIN, "int", "The scalars `%s` are not integers.", ke);
        mpz_clears(ks[0], ks[1], NULL);
        return NULL;
    }
    Curve C;
    if (!read_curve(EC_LIN, res->data.function.args[0], &C)) { mpz_clears(ks[0], ks[1], NULL); return NULL; }
    JPt Ps[2], R;
    jpt_init(&Ps[0]); jpt_init(&Ps[1]); jpt_init(&R);
    Expr* out = NULL;
    if (read_point_msg(EC_LIN, &C, pe->data.function.args[0], &Ps[0]) &&
        read_point_msg(EC_LIN, &C, pe->data.function.args[1], &Ps[1])) {
        multi_mul(&R, ks, Ps, 2, &C);
        out = to_affine(EC_LIN, &R, &C);
    }
    jpt_clear(&Ps[0]); jpt_clear(&Ps[1]); jpt_clear(&R);
    curve_clear(&C);
    mpz_clears(ks[0], ks[1], NULL);
    return out;
}

static void reg(const char* name, BuiltinFunc f, const char* doc) {
    symtab_add_builtin(name, f);
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(name, doc);
}

void experimental_ec_init(void) {
    reg(EC_POINTQ, builtin_ec_pointq,
        "Experimental`EllipticCurve`ECPointQ[{a, b, p}, P] is True when P is {x, y} with "
        "y^2 == x^3 + a x + b mod p, or {} (the point at infinity).");
    reg(EC_ADD, builtin_ec_add,
        "Experimental`EllipticCurve`ECAdd[{a, b, p}, P, Q] is P + Q on y^2 = x^3 + a x + b "
        "over F_p (p an odd prime above 3). Points are {x, y} with 0 <= x, y < p, or {} for "
        "the point at infinity; ECAdd[c, P, P] doubles. Native arithmetic in Jacobian "
        "coordinates.");
    reg(EC_MUL, builtin_ec_multiply,
        "Experimental`EllipticCurve`ECMultiply[{a, b, p}, k, P] is k P for any integer k "
        "(a negative k gives -|k| P): width-4 NAF over Jacobian coordinates, one inversion.");
    reg(EC_LIN, builtin_ec_lincomb,
        "Experimental`EllipticCurve`ECLinearCombination[{a, b, p}, {k1, k2}, {P, Q}] is "
        "k1 P + k2 Q over one chain of doublings (Shamir's trick), as in ECDSA verification.");
}
