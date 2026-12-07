/* ec_internal.h -- the curve and point types and the group law shared by
 * ec.c (the Experimental`EllipticCurve` heads) and ec_count.c (point
 * counting and CM construction). */
#ifndef MATHILDA_EC_INTERNAL_H
#define MATHILDA_EC_INTERNAL_H

#include "expr.h"
#include <gmp.h>
#include <stdbool.h>
#include <stdint.h>

#define EC_CTX "Experimental`EllipticCurve`"

#define EC_W 4                          /* wNAF window */
#define EC_NPRE (1 << (EC_W - 2))       /* odd multiples 1, 3, ..., 2^(w-1) - 1 */

typedef struct {
    mpz_t p, a, b;
    bool a0;                            /* a == 0 */
    mpz_t t[10];                        /* scratch for the point formulas */
} Curve;

typedef struct { mpz_t X, Y, Z; } JPt;  /* Z == 0: the point at infinity */

/* field arithmetic mod C->p */

static inline void ec_fmul(mpz_t r, const mpz_t x, const mpz_t y, const Curve* C) {
    mpz_mul(r, x, y);
    mpz_mod(r, r, C->p);
}
static inline void ec_fsub(mpz_t r, const mpz_t x, const mpz_t y, const Curve* C) {
    mpz_sub(r, x, y);
    if (mpz_sgn(r) < 0) mpz_add(r, r, C->p);
}
static inline void ec_fadd(mpz_t r, const mpz_t x, const mpz_t y, const Curve* C) {
    mpz_add(r, x, y);
    if (mpz_cmp(r, C->p) >= 0) mpz_sub(r, r, C->p);
}
static inline void ec_fmul_ui(mpz_t r, const mpz_t x, unsigned long k, const Curve* C) {
    mpz_mul_ui(r, x, k);
    mpz_mod(r, r, C->p);
}


bool ec_get_int(const Expr* e, mpz_t out);
bool ec_is_list(const Expr* e, size_t n);
void ec_msg_with(const char* head, const char* tag, const char* fmt, const Expr* e);
void ec_curve_clear(Curve* C);
/* {a, b, p} validated (head::curve otherwise; C left cleared on failure). */
bool ec_read_curve(const char* head, const Expr* e, Curve* C);
/* Initialise C from a, b, p directly (reduced, a0 set); no validation. */
void ec_curve_init(Curve* C, const mpz_t a, const mpz_t b, const mpz_t p);
int  ec_read_point(const Curve* C, const Expr* e, JPt* J);
void ec_jpt_init(JPt* P);
void ec_jpt_clear(JPt* P);
void ec_jpt_set(JPt* R, const JPt* P);
bool ec_jpt_inf(const JPt* P);
void ec_jdbl(JPt* R, const JPt* P, Curve* C);
void ec_jadd(JPt* R, const JPt* P, const JPt* Q, Curve* C);
void ec_jneg(JPt* R, const JPt* P, const Curve* C);
/* R = sum of ks[j] Ps[j], n = 1 or 2 (wNAF, shared doublings). */
void ec_multi_mul(JPt* R, mpz_t* ks, const JPt* Ps, int n, Curve* C);

#endif
