/* The hypergeometric accuracy suite (issue #195).
 *
 * tests/data/hypergeometric_accuracy/corpus.tsv holds ~1300 points across the
 * regimes where the hypergeometric functions are hard -- large |a|, |b|, |c|,
 * large |z|, z near 1 and on the cut, complex parameters, terminating series
 * of degree up to 1000, a non-positive lower parameter, the regularized
 * functions at the poles of Gamma(b) -- with reference values from arb
 * (acb_hypgeom_*, certified to >= 100 bits). Every point is evaluated in four
 * spellings and checked against its reference:
 *
 *   M    machine: z and every non-integer parameter a machine Real, integer
 *        parameters exact (the issue's Hypergeometric2F1[-700, 1.5, 2.5, 2.0 + I])
 *   MR   machine: every number a machine Real
 *   P30  30-digit MPFR numbers (integer parameters exact)
 *   X    N[f[exact rationals], 30]
 *
 * A machine answer must be correct to MACHINE_TOL relative error -- Mathilda
 * has no significance arithmetic, so a machine input asks for a machine-
 * precision answer, however badly the series cancels -- and a 30-digit answer
 * to MPFR_TOL. Each data point is a dyadic rational, so all four spellings
 * name the same number and share one reference value. The comparison runs in
 * Mathilda itself, against the reference parsed as a 40-digit number. */
#include "test_utils.h"
#include "core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MACHINE_TOL "1*^-13"
#define MPFR_TOL    "1*^-27"

static const char* head_of(const char* fn) {
    if (!strcmp(fn, "f01"))  return "Hypergeometric0F1";
    if (!strcmp(fn, "m"))    return "Hypergeometric1F1";
    if (!strcmp(fn, "u"))    return "HypergeometricU";
    if (!strcmp(fn, "f21"))  return "Hypergeometric2F1";
    if (!strcmp(fn, "pfq"))  return "HypergeometricPFQ";
    if (!strcmp(fn, "f01r")) return "Hypergeometric0F1Regularized";
    if (!strcmp(fn, "mr"))   return "Hypergeometric1F1Regularized";
    if (!strcmp(fn, "f21r")) return "Hypergeometric2F1Regularized";
    if (!strcmp(fn, "pfqr")) return "HypergeometricPFQRegularized";
    return NULL;
}

/* An exact decimal (the corpus spelling) as a rational "(n/d)". */
static void exact_of(const char* s, char* out, size_t n) {
    const char* dot = strchr(s, '.');
    if (!dot) { snprintf(out, n, "(%s)", s); return; }
    char digits[128]; size_t k = 0;
    int neg = (*s == '-');
    for (const char* p = s + neg; *p && k + 1 < sizeof digits; p++) {
        if (*p == '.') continue;
        digits[k++] = *p;
    }
    digits[k] = 0;
    char* dg = digits;
    while (dg[0] == '0' && dg[1]) dg++;                              /* leading zeros */
    size_t frac = strlen(dot + 1);
    char den[128] = "1";
    for (size_t i = 0; i < frac && i + 2 < sizeof den; i++) strcat(den, "0");
    snprintf(out, n, "(%s%s/%s)", neg ? "-" : "", dg, den);
}

static int is_integer_str(const char* s) { return strchr(s, '.') == NULL; }

/* One real number in the spelling of `mode`; z is never left exact in M/P30. */
static void num_of(const char* s, const char* mode, int is_z, char* out, size_t n) {
    if (!strcmp(mode, "X")) { exact_of(s, out, n); return; }
    if (is_integer_str(s) && !is_z && (!strcmp(mode, "M") || !strcmp(mode, "P30"))) {
        snprintf(out, n, "%s", s); return;
    }
    if (!strcmp(mode, "P30")) {
        snprintf(out, n, "%s%s`30", s, is_integer_str(s) ? "." : ""); return;
    }
    /* machine: the shortest round-trip spelling (a long decimal would parse as
     * an arbitrary-precision number) */
    double d = strtod(s, NULL);
    char buf[64];
    snprintf(buf, sizeof buf, "%.17g", d);
    char* e = strchr(buf, 'e');
    if (e) {
        char mant[64]; size_t ml = (size_t)(e - buf);
        memcpy(mant, buf, ml); mant[ml] = 0;
        snprintf(out, n, "%s%s*^%d", mant, strchr(mant, '.') ? "" : ".", atoi(e + 1));
    } else {
        snprintf(out, n, "%s%s", buf, strchr(buf, '.') ? "" : ".");
    }
}

static void cnum_of(const char* re, const char* im, const char* mode, int is_z,
                    char* out, size_t n) {
    char a[256], b[256];
    num_of(re, mode, is_z, a, sizeof a);
    if (strtod(im, NULL) == 0.0) { snprintf(out, n, "%s", a); return; }
    num_of(im, mode, is_z, b, sizeof b);
    snprintf(out, n, "Complex[%s, %s]", a, b);
}

/* "1.234e-5" -> "1.234*^-5" with 40 digits of precision. */
static void ref_of(const char* s, char* out, size_t n) {
    char m[96];
    const char* e = strpbrk(s, "eE");
    size_t ml = e ? (size_t)(e - s) : strlen(s);
    if (ml >= sizeof m) ml = sizeof m - 1;
    memcpy(m, s, ml); m[ml] = 0;
    if (!strchr(m, '.')) strcat(m, ".");
    if (e) snprintf(out, n, "%s`40*^%d", m, atoi(e + 1));
    else snprintf(out, n, "%s`40", m);
}

static int eval_true(const char* src) {
    struct Expr* p = parse_expression(src);
    if (!p) return -1;
    struct Expr* r = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(r);
    int ok = s && !strcmp(s, "True");
    free(s);
    expr_free(r);
    return ok;
}

static FILE* open_corpus(void) {
    const char* ups[] = { ".", "..", "../..", "../../..", NULL };
    for (int i = 0; ups[i]; i++) {
        char path[256];
        snprintf(path, sizeof path, "%s/tests/data/hypergeometric_accuracy/corpus.tsv", ups[i]);
        FILE* f = fopen(path, "r");
        if (f) return f;
        snprintf(path, sizeof path, "%s/data/hypergeometric_accuracy/corpus.tsv", ups[i]);
        f = fopen(path, "r");
        if (f) return f;
    }
    return NULL;
}

int main(void) {
    core_init();
    test_mute_messages();
    FILE* f = open_corpus();
    if (!f) { fprintf(stderr, "FAIL: corpus.tsv not found\n"); return 1; }
    static char line[8192];
    const char* modes[4] = { "M", "MR", "P30", "X" };
    int npts = 0, nfail = 0, nchk = 0;
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        char* tok[80]; int nt = 0;
        for (char* s = strtok(line, "\t\n"); s && nt < 80; s = strtok(NULL, "\t\n")) tok[nt++] = s;
        if (nt < 8) continue;
        const char* head = head_of(tok[0]);
        int p = atoi(tok[2]), q = atoi(tok[3]);
        if (!head || nt != 4 + 2 * (p + q + 1) + 2) {
            fprintf(stderr, "FAIL: malformed corpus line %d\n", npts + 1); return 1;
        }
        npts++;
        char rre[96], rim[96];
        ref_of(tok[nt - 2], rre, sizeof rre);
        ref_of(tok[nt - 1], rim, sizeof rim);
        for (int mi = 0; mi < 4; mi++) {
            const char* mode = modes[mi];
            char args[40][256];
            for (int k = 0; k < p + q + 1; k++)
                cnum_of(tok[4 + 2 * k], tok[5 + 2 * k], mode, k == p + q, args[k], sizeof args[k]);
            char call[8192], ups[3200] = "", lows[3200] = "";
            int pfq = !strcmp(tok[0], "pfq") || !strcmp(tok[0], "pfqr");
            if (pfq) {
                for (int k = 0; k < p; k++) { if (k) strcat(ups, ", "); strcat(ups, args[k]); }
                for (int k = 0; k < q; k++) { if (k) strcat(lows, ", "); strcat(lows, args[p + k]); }
                snprintf(call, sizeof call, "%s[{%s}, {%s}, %s]", head, ups, lows, args[p + q]);
            } else {
                char all[6400] = "";
                for (int k = 0; k < p + q + 1; k++) { if (k) strcat(all, ", "); strcat(all, args[k]); }
                snprintf(call, sizeof call, "%s[%s]", head, all);
            }
            char src[12288];
            const char* tol = (!strcmp(mode, "M") || !strcmp(mode, "MR")) ? MACHINE_TOL : MPFR_TOL;
            snprintf(src, sizeof src,
                     "With[{v = %s%s%s, r = %s + %s I}, NumberQ[v] && "
                     "Abs[v - r] <= %s Max[Abs[r], 10^-300]]",
                     !strcmp(mode, "X") ? "N[" : "", call, !strcmp(mode, "X") ? ", 30]" : "",
                     rre, rim, tol);
            nchk++;
            if (eval_true(src) != 1) {
                nfail++;
                fprintf(stderr, "FAIL [%s %s %s]: %s\n", tok[0], tok[1], mode, src);
            }
        }
    }
    fclose(f);
    printf("hypergeometric accuracy: %d points, %d checks, %d failures\n", npts, nchk, nfail);
    if (npts < 1000) { fprintf(stderr, "FAIL: corpus too small (%d)\n", npts); return 1; }
    return nfail ? 1 : 0;
}
