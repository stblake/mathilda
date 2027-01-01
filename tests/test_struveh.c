/* Tests for StruveH[nu, z], the Struve function H_nu(z).
 *
 * Covers: the exact origin value (StruveH[nu,0]=0 for real nu > -1) and
 * symbolic/exact passthrough; machine-precision real numerics across the
 * convergent-series (small/moderate z) and Y_nu+K_nu asymptotic (large z)
 * regimes; a closed-form oracle for half-integer order (H_{1/2}, H_{-1/2});
 * the middle band z ~ 8-50 and nu ~ z (few-ulp, vs mpmath on the same doubles);
 * the machine complex path of StruveH and StruveL and its bit-for-bit agreement
 * across scalar / List / packed / NDArray / Compile; large |z| off the positive
 * axis; z = 0 limits; TimeConstrained in the arb path;
 * arbitrary-precision real values (vs mpmath, exact arguments)
 * and precision tracking; a genuinely-complex arbitrary-precision value; list
 * threading; argument-count diagnostics; attributes.
 *
 * Reference values are from mpmath 1.4 (mp.struveh). StruveH has no symbolic
 * .m rewrites, so -- unlike Bessel -- every path here is the C kernel the REPL
 * also uses; this harness loads core_init() only (no init.m), which is exactly
 * what the numeric paths need.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- numeric helpers ------------------------------------------------- */

static double eval_real(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT_MSG(r->type == EXPR_REAL, "%s: expected a Real result", input);
    double v = r->data.real;
    expr_free(r);
    return v;
}

static void assert_close(const char* input, double expected, double tol) {
    double v = eval_real(input);
    ASSERT_MSG(fabs(v - expected) <= tol,
               "%s: expected %.12g, got %.12g", input, expected, v);
}

/* ---- exact origin value and passthrough ----------------------------- */

void test_struveh_exact() {
    /* H_nu(0) = 0 for a real nu > -1 (exact). */
    assert_eval_eq("StruveH[0, 0]", "0", 0);
    assert_eval_eq("StruveH[1, 0]", "0", 0);
    assert_eval_eq("StruveH[3, 0]", "0", 0);
    assert_eval_eq("StruveH[1/2, 0]", "0", 0);
    assert_eval_eq("StruveH[-1/2, 0]", "0", 0);
    /* Exact non-zero / symbolic arguments stay symbolic (no auto-numericize). */
    assert_eval_eq("StruveH[0, 2]", "StruveH[0, 2]", 0);
    assert_eval_eq("StruveH[nu, x]", "StruveH[nu, x]", 0);
    assert_eval_eq("StruveH[1, z]", "StruveH[1, z]", 0);
}

/* ---- machine-precision real (vs mpmath) ----------------------------- */

void test_struveh_machine_real() {
    assert_close("StruveH[0, 0.5]", 0.30955591458375472,  1e-9);
    assert_close("StruveH[0, 1.0]", 0.56865662704828795,  1e-9);
    assert_close("StruveH[0, 1.5]", 0.73672346560439987,  1e-9);
    assert_close("StruveH[1, 1.0]", 0.19845733620194440,  1e-9);
    assert_close("StruveH[1, 1.3]", 0.32012314597642024,  1e-9);
    assert_close("StruveH[2, 3.0]", 0.74238666967748319,  1e-9);
    assert_close("StruveH[2, 5.5]", 1.62394289163940280,  1e-9);
}

/* ---- large-z asymptotic (Y_nu + K_nu) ------------------------------- */

void test_struveh_asymptotic() {
    assert_close("StruveH[0, 30.0]", -0.09609842155416211, 1e-9);
    assert_close("StruveH[1, 30.0]",  0.72175037834698999, 1e-9);
    assert_close("StruveH[0, 100.0]", -0.070878751689647343, 1e-9);
}

/* ---- the middle band, z ~ 8-50 ---------------------------------------- */
/* Neither the double series (cancelling e^z) nor the asymptotic K_nu reaches
 * double precision here; the kernel used to accept a 1e-7 predicted error
 * (StruveH[0., 20.] 4.7e6 ulp off, StruveH[10., 35.] 2.6e7). Now the
 * double-double series or Y_nu + the Laplace-integral K_nu answers. References:
 * mpmath at 40 digits on the same doubles, points away from a zero of H
 * (|Y| + |K| < 2.5 |H|), where the relative error is a few ulp. */
static double rel_err(double got, double want) { return fabs(got - want) / fabs(want); }

void test_struveh_transition_band() {
    static const struct { double nu, z, h; } T[] = {
        { 0.0, 8.0, 0.3019881117101377669 },   { 0.0, 12.0, -0.1725341351199887173 },
        { 0.0, 15.0, 0.2477238309811512424 },  { 0.0, 20.0, 0.0943936980813234509 },
        { 0.0, 35.0, 0.06397238222066918038 }, { 0.0, 50.0, -0.08533767482611899895 },
        { 1.0, 10.0, 0.8918324920945381111 },  { 1.0, 20.0, 0.4726881842910428799 },
        { 1.0, 29.0, 0.7854082170112404996 },  { 2.0, 12.0, 2.816322778697388064 },
        { 2.0, 35.0, 7.406952634713923805 },   { 5.0, 15.0, 35.77883064137925802 },
        { 5.0, 35.0, 1018.621365773766367 },   { -0.7, 10.0, -0.2041164612662557809 },
        { -0.7, 29.0, -0.1291073258516707167 },
        { 0.3333333333333333, 10.0, 0.340600738587212474 },
        { 0.3333333333333333, 29.0, 0.1659245594472995426 },
        { 10.0, 12.0, 6.219218224816653376 },  { 10.0, 20.0, 525.1927521745221582 },
        { 10.0, 35.0, 77877.17627378677645 },  { 10.0, 50.0, 1913839.858581667481 },
        { -2.0, 15.0, -0.2021001760040612032 }, { -2.0, 20.0, -0.07895586827059823006 },
    };
    char in[96];
    for (size_t i = 0; i < sizeof T / sizeof T[0]; i++) {
        snprintf(in, sizeof in, "StruveH[%.17g`, %.17g`]", T[i].nu, T[i].z);
        double got = eval_real(in);
        ASSERT_MSG(rel_err(got, T[i].h) <= 3e-15, "%s = %.17g, want %.17g (rel %.2g)",
                   in, got, T[i].h, rel_err(got, T[i].h));
    }
    /* integer order, z < 0: H_n(-x) = (-1)^(n+1) H_n(x), through the same regimes */
    assert_close("StruveH[0., -20.]", -0.0943936980813234509, 1e-17);
    assert_close("StruveH[1., -29.]", 0.7854082170112404996, 2e-15);
}

/* ---- order close to the argument ------------------------------------ */
/* nu ~ z: the double series loses 60-300x and Y + K cancels outright (and the
 * asymptotic K is no error bound before l >= nu - 1/2 terms: K_100(50) ~ 3e18
 * where its truncated series gives 1.5e-19). StruveH[50., 50.] was 7.9e3 ulp
 * off; StruveH[100., 50.] came back as -3.3e18 from an early build of the
 * middle regime. */
void test_struveh_order_near_argument() {
    static const struct { double nu, z, h; } T[] = {
        { 50.0, 50.0, 43379.48946341474352 },   { 100.0, 100.0, 97523575911.86112799 },
        { 50.0, 35.0, 0.001190246326964534528 }, { 100.0, 50.0, 1.67890145991278092e-19 },
        { 50.0, 31.0, 3.244690708322509273e-6 }, { 25.5, 20.0, 0.1393278293425701308 },
    };
    char in[96];
    for (size_t i = 0; i < sizeof T / sizeof T[0]; i++) {
        snprintf(in, sizeof in, "StruveH[%.17g`, %.17g`]", T[i].nu, T[i].z);
        double got = eval_real(in);
        ASSERT_MSG(rel_err(got, T[i].h) <= 3e-15, "%s = %.17g, want %.17g (rel %.2g)",
                   in, got, T[i].h, rel_err(got, T[i].h));
    }
}

/* ---- the machine complex path --------------------------------------- */
/* Real order, complex z: a double re/im kernel (reflection to Re z >= 0,
 * L_nu(z) = e^(-(nu+1) pi i/2) H_nu(i z)), shared by the scalar builtins, the
 * packed / NDArray kernels and Compile[]. Every complex input used to go to arb
 * at ~35 us. References: mpmath, 40 digits. */
static void assert_complex_rel(const char* f, double wr, double wi, double tol) {
    char in[256];
    snprintf(in, sizeof in, "Re[%s]", f);
    double re = eval_real(in);
    snprintf(in, sizeof in, "Im[%s]", f);
    double im = eval_real(in);
    double err = hypot(re - wr, im - wi) / hypot(wr, wi);
    ASSERT_MSG(err <= tol, "%s = %.17g + %.17g I, want %.17g + %.17g I (rel %.2g)",
               f, re, im, wr, wi, err);
}

void test_struve_complex_machine() {
    assert_complex_rel("StruveH[0.3, 2. + 3. I]", 4.29287438196446708, 1.276502596880696966, 4e-15);
    assert_complex_rel("StruveL[0.3, 2. + 3. I]", -1.500983959314399606, 1.182829658533115486, 4e-15);
    assert_complex_rel("StruveH[1., 15. + 20. I]", 20002989.37130621363, 32597852.9185327513, 4e-15);
    assert_complex_rel("StruveL[2.5, -3. - 7. I]", 0.9000701100701516202, 2.708564627474668719, 4e-15);
    assert_complex_rel("StruveH[-3.3, 25. I]", -4120842092.905069905, 2099673919.683017064, 4e-15);
    assert_complex_rel("StruveL[0., 40. + 5. I]", 3310662877549418.503, -14462318138065432.4, 4e-15);
    /* z < 0 at a non-integer order: complex, on the cut from above */
    assert_complex_rel("StruveH[0.3, -2.]", -0.4833353185848917726, -0.6652539940254197844, 4e-15);
    assert_complex_rel("StruveL[0.3, -2.]", -1.016495801849678103, -1.399086443900745319, 4e-15);
    assert_complex_rel("StruveL[12.2, -2.5]", -6.549124104716604971e-9, -4.75821718326162567e-9, 4e-15);
    /* hugging the real axis keeps the real kernel's accuracy */
    assert_complex_rel("StruveH[-0.7, -12. + 1.*^-300 I]", -0.03515674063867517684, -0.04838910219776670623, 4e-15);
    /* the machine kernel answers: no trip through arb */
    assert_eval_eq("Precision[StruveH[0.3, 2. + 3. I]]", "MachinePrecision", 0);
    assert_eval_eq("Precision[StruveL[0.3, -2.]]", "MachinePrecision", 0);
}

/* scalar == unpacked List == packed List == NDArray == Compile, bit for bit,
 * for real and complex arguments, and CompileDiagnostics at both shapes. */
void test_struve_surfaces() {
    const char* heads[] = { "StruveH", "StruveL" };
    const char* nus[] = { "0.3", "2.", "-1.5", "10.2" };
    char buf[2048];
    for (int h = 0; h < 2; h++) {
        for (int n = 0; n < 4; n++) {
            for (int c = 0; c < 2; c++) {
                const char* xs = c
                    ? "{0.3 + 0.2 I, 1.7 - 3. I, -4.2 + 1. I, 9.9 + 9.9 I, -15.5 - 2. I, 33. I,"
                      " -47. + 0.5 I, 120. - 80. I, 2. + 0. I, -3. + 0. I}"
                    : "{0.3, 1.7, 4.2, 9.9, 15.5, 20., 33., 47., 120., -2.5, -13.}";
                const char* t = c ? "_Complex" : "_Real";
                snprintf(buf, sizeof buf,
                    "Module[{xs = %s, sc, cf, cfa},"
                    " sc = %s[%s, #] & /@ xs;"
                    " cf = Compile[{{x, %s}}, %s[%s, x]];"
                    " cfa = Compile[{{v, %s, 1}}, %s[%s, v]];"
                    " sc === %s[%s, Developer`FromPackedArray[xs]] &&"
                    " sc === %s[%s, Developer`ToPackedArray[xs]] &&"
                    " sc === Normal[%s[%s, NDArray[xs]]] &&"
                    " sc === (cf /@ xs) && sc === cfa[xs] &&"
                    " Lookup[CompileDiagnostics[{{x, %s}}, %s[%s, x]], \"Compiled\"] &&"
                    " Lookup[CompileDiagnostics[{{v, %s, 1}}, %s[%s, v]], \"Compiled\"]]",
                    xs, heads[h], nus[n], t, heads[h], nus[n], t, heads[h], nus[n],
                    heads[h], nus[n], heads[h], nus[n], heads[h], nus[n],
                    t, heads[h], nus[n], t, heads[h], nus[n]);
                assert_eval_eq(buf, "True", 0);
            }
        }
    }
}

/* ---- large |z| off the positive real axis (arb and machine) --------- */
/* Reflection to Re z >= 0 plus the complex-sector asymptotic of K_nu, with the
 * remainder bound |t_l| / cos(arg(z)/2)^(2l+1). StruveH[0., 1.*^7 I] never
 * finished; StruveH[0.3, -1.*^5] took 0.69 s through the cancelling 1F2. */
void test_struve_large_offaxis() {
    assert_eval_eq("NumberQ[TimeConstrained[StruveH[0., 1.*^7 I], 5, $Aborted]]", "True", 0);
    assert_complex_rel("StruveH[0.3, -1.*^5]", -0.001572283602992264541, -0.002164062725011829083, 4e-15);
    assert_eval_startswith("N[Re[StruveH[3/10, -10^5]], 30]", "-0.0015722836029922644914724882");
    assert_eval_startswith("N[Im[StruveH[3/10, -10^5]], 30]", "-0.0021640627250118291742077718");
    assert_eval_startswith("N[Re[StruveL[1/3, 10^6 I]], 30]", "0.00035744365992718121194631082");
    assert_eval_startswith("N[Im[StruveL[1/3, 10^6 I]], 30]", "-0.00061911057983724936123476548");
    assert_eval_startswith("N[Re[StruveH[0, 10^6 + I]], 30]", "-0.0011195911540071005527863774");
    assert_eval_startswith("N[Im[StruveH[0, 10^6 + I]], 30]", "0.00038904270437182332679973794");
    /* the negative real axis stays continuous from above at arbitrary precision */
    assert_eval_eq("Im[N[StruveH[3/10, -10^5], 20]] < 0 && "
                   "Abs[N[StruveH[3/10, -10^5], 20] - N[StruveH[3/10, -10^5 + I/10^30], 20]] < 10^-18",
                   "True", 0);
    /* an integer order on the negative axis is real */
    assert_eval_eq("Head[N[StruveH[2, -10^3], 30]]", "Real", 0);
}

/* ---- z = 0 ------------------------------------------------------------ */
/* H_nu(0) = L_nu(0): 0 for nu > -1 and nu = -3/2, -5/2, ... (H_{-(n+1/2)} =
 * (-1)^n J_{n+1/2}), 2/Pi at nu = -1, ComplexInfinity below otherwise.
 * StruveH[-5/2, 0.] stayed unevaluated with Power::infy messages, and
 * StruveH[-3/2, 0] gave Indeterminate. */
void test_struve_at_zero() {
    assert_eval_eq("StruveH[-5/2, 0.] === 0.", "True", 0);
    assert_eval_eq("StruveH[-5/2, 0]", "0", 0);
    assert_eval_eq("StruveH[-3/2, 0]", "0", 0);
    assert_eval_eq("StruveH[-1.5, 0.] === 0.", "True", 0);
    assert_eval_eq("StruveH[-2.3, 0.]", "ComplexInfinity", 0);
    assert_eval_eq("StruveH[-7/3, 0]", "ComplexInfinity", 0);
    assert_eval_eq("StruveH[-2, 0]", "ComplexInfinity", 0);
    assert_close("StruveH[-1., 0.]", 2.0 / M_PI, 1e-16);
    assert_eval_eq("StruveL[-5/2, 0.] === 0.", "True", 0);
    assert_eval_eq("StruveL[-1.5, 0] === 0.", "True", 0);
    assert_eval_eq("StruveL[-2.3, 0]", "ComplexInfinity", 0);
    /* the same limits on the packed / NDArray surface */
    assert_eval_eq("StruveH[-5/2, {0., 1.}] === {StruveH[-5/2, 0.], StruveH[-5/2, 1.]}", "True", 0);
    /* no Power::infy / Infinity::indet on the way */
    assert_eval_eq("Check[StruveH[-5/2, 0.]; StruveH[-3/2, 0]; \"clean\", \"msg\"]", "\"clean\"", 0);
}

/* ---- TimeConstrained inside the arb path ---------------------------- */
/* The arb ladders run abort-protected and poll the deadline between rungs,
 * so a timeout is taken cooperatively (it used to unwind through arb and leak
 * every ball: 44 MB over 12 timeouts under leaks --atExit). */
void test_struve_timeconstrained() {
    assert_eval_eq("TimeConstrained[N[StruveH[1/3, 2000 + 2000 I], 3000], 0.05, $to]", "$to", 0);
    assert_eval_eq("TimeConstrained[N[StruveL[1/3, 2000 + 2000 I], 3000], 0.05, $to]", "$to", 0);
    assert_eval_eq("First[AbsoluteTiming[TimeConstrained[N[StruveH[1/3, 2000 + 2000 I], 3000], 0.05]]] < 2",
                   "True", 0);
    /* and the kernel still answers afterwards */
    assert_close("StruveH[0, 1.0]", 0.56865662704828795, 1e-15);
}

/* ---- closed-form oracle for half-integer order ---------------------- */
/* H_{1/2}(x) = sqrt(2/(pi x)) (1 - cos x),  H_{-1/2}(x) = sqrt(2/(pi x)) sin x
 * (DLMF 11.4.5-6). For a half-integer order the K_nu asymptotic terminates, so
 * both regimes are near-exact -- the strongest oracle-free check of the core. */
void test_struveh_halfinteger_oracle() {
    for (int t = 1; t <= 30; t++) {
        double x = t * 0.5;
        char in[64];
        double s = sqrt(2.0 / (M_PI * x));

        snprintf(in, sizeof(in), "StruveH[1/2, %.4f]", x);
        double got = eval_real(in);
        double want = s * (1.0 - cos(x));
        ASSERT_MSG(fabs(got - want) <= 1e-9 * (1.0 + fabs(want)),
                   "StruveH[1/2, %.4f]: builtin %.14g vs closed form %.14g",
                   x, got, want);

        snprintf(in, sizeof(in), "StruveH[-1/2, %.4f]", x);
        got = eval_real(in);
        want = s * sin(x);
        ASSERT_MSG(fabs(got - want) <= 1e-9 * (1.0 + fabs(want)),
                   "StruveH[-1/2, %.4f]: builtin %.14g vs closed form %.14g",
                   x, got, want);
    }
}

/* ---- nu = -(n+1/2): the Gamma(nu+3/2) poles ------------------------- */
/* H_{-(n+1/2)}(x) = (-1)^n J_{n+1/2}(x) (DLMF 11.4.4): the 1F2 series loses its
 * first n terms to 1/Gamma(k+1-n) = 0 and K_nu vanishes identically. The machine
 * kernel used to decline at the pole and the unregularized fallback template
 * returned `0.0 HypergeometricPFQ[...]`. Oracle: the elementary J_{3/2}, J_{5/2};
 * spot values from mpmath 1.4 (mp.struveh). */
void test_struveh_negative_halfinteger() {
    for (int t = 1; t <= 40; t++) {
        double x = t * 0.5;
        char in[64];
        double s = sqrt(2.0 / (M_PI * x)), sn = sin(x), cs = cos(x);
        double j32 = s * (sn / x - cs);
        double j52 = s * ((3.0 / (x * x) - 1.0) * sn - 3.0 * cs / x);

        snprintf(in, sizeof(in), "StruveH[-3/2, %.4f]", x);
        double got = eval_real(in);
        ASSERT_MSG(fabs(got + j32) <= 1e-13 * (1.0 + fabs(j32)),
                   "StruveH[-3/2, %.4f]: %.16g vs -J_{3/2} %.16g", x, got, -j32);

        snprintf(in, sizeof(in), "StruveH[-5/2, %.4f]", x);
        got = eval_real(in);
        ASSERT_MSG(fabs(got - j52) <= 1e-13 * (1.0 + fabs(j52)),
                   "StruveH[-5/2, %.4f]: %.16g vs J_{5/2} %.16g", x, got, j52);
    }
    assert_close("StruveH[-3/2, 2.]", -0.491293778687162, 1e-14);
    assert_close("StruveH[-5/2, 2.]", 0.223924531468916, 1e-14);
    assert_close("StruveH[-7/2, 2.]", -0.0685175499851271, 1e-15);
    assert_close("StruveH[-3/2, 30.]", 0.0272679457111777, 1e-15);
    /* the Hankel series of a half-integer order is finite: summed whole, not
     * cut at its first growing term (that left an 8e-10 floor here) */
    assert_close("StruveH[-13/2, 20.]", -0.147368651190097, 1e-14);
    assert_close("StruveH[9/2, 20.]", 75.9102805710853, 1e-12);
    /* kernel declines (complex value) -> arb at 53 bits, demoted to machine */
    assert_close("Re[StruveH[-3/2, 2. + I]]", -0.646752436117891, 1e-14);
    assert_close("Im[StruveH[-3/2, 2. + I]]", -0.172080645894644, 1e-14);
    assert_close("Im[StruveH[-3/2, -2.]]", 0.491293778687162, 1e-14);
    assert_eval_eq("FreeQ[StruveH[-3/2, -2.], HypergeometricPFQ]", "True", 0);
    /* scalar == packed == NDArray == Compile, bit for bit */
    assert_eval_eq(
        "With[{zs = 0.37 N[Range[40]]}, "
        "Table[StruveH[-7/2, z], {z, zs}] === StruveH[-7/2, zs] === "
        "Normal[StruveH[-7/2, NDArray[zs]]] === "
        "Compile[{{v, _Real, 1}}, StruveH[-7/2, v]][zs] === "
        "Table[Compile[{{x, _Real}}, StruveH[-7/2, x]][z], {z, zs}]]", "True", 0);
}

/* ---- negative-argument parity (integer nu is real) ------------------ */
/* H_nu(-z) = (-1)^(nu+1) H_nu(z); for integer nu this is a real value. */
void test_struveh_negative_arg() {
    /* H_1 is even: H_1(-z) = H_1(z). */
    assert_close("StruveH[1, -1.3]", 0.32012314597642024, 1e-9);
    /* H_0 is odd: H_0(-z) = -H_0(z). */
    assert_close("StruveH[0, -1.5]", -0.73672346560439987, 1e-9);
}

/* ---- arbitrary-precision real (vs mpmath, exact arguments) ---------- */

void test_struveh_arbitrary_real() {
    /* 50 digits from an exact argument; last printed digit is unpinned by N. */
    assert_eval_startswith("N[StruveH[0, 3], 50]",
        "0.5743061488143983979756175433066279369885366610067");
    assert_eval_startswith("N[StruveH[1, 13/10], 50]",
        "0.3201231459764202395239403961772816052031112705381");
    assert_eval_startswith("N[StruveH[2, 7/2], 50]",
        "1.005657904832457848395587132374085637990379463552");
    /* Precision tracks the input. */
    assert_eval_startswith("StruveH[0, 3.0`45]",
        "0.57430614881439839797561754330662793698853666");
}

/* ---- genuinely-complex arbitrary precision -------------------------- */
/* H_1(1 + 2 I) = -0.486907231297804... + 1.203779527377793... I (mpmath). */
void test_struveh_complex() {
    assert_eval_startswith("N[StruveH[1, 1 + 2 I], 30]",
        "-0.4869072312978040009409313970");
    assert_eval_startswith("N[Im[StruveH[1, 1 + 2 I]], 30]",
        "1.2037795273777930258452114499");
}

/* ---- list threading (Listable) -------------------------------------- */

void test_struveh_listable() {
    assert_eval_eq("StruveH[1, {a, b}]", "{StruveH[1, a], StruveH[1, b]}", 0);
    assert_eval_eq("StruveH[1, {}]", "{}", 0);
    assert_close("StruveH[0, {0.5, 1.0, 1.5}][[1]]", 0.30955591458375472, 1e-9);
    assert_close("StruveH[0, {0.5, 1.0, 1.5}][[2]]", 0.56865662704828795, 1e-9);
    assert_close("StruveH[0, {0.5, 1.0, 1.5}][[3]]", 0.73672346560439987, 1e-9);
    /* Threading also over the order. */
    assert_eval_eq("StruveH[{0, 1}, x]", "{StruveH[0, x], StruveH[1, x]}", 0);
}

/* ---- argument count ------------------------------------------------- */

void test_struveh_argcount() {
    assert_eval_eq("StruveH[]", "StruveH[]", 0);
    assert_eval_eq("StruveH[1]", "StruveH[1]", 0);
    assert_eval_eq("StruveH[1, 2, 3]", "StruveH[1, 2, 3]", 0);
}

/* ---- attributes ----------------------------------------------------- */

void test_struveh_attributes() {
    SymbolDef* d = symtab_get_def("StruveH");
    ASSERT_MSG(d != NULL, "StruveH not registered");
    ASSERT_MSG((d->attributes & ATTR_LISTABLE) != 0, "StruveH not Listable");
    ASSERT_MSG((d->attributes & ATTR_NUMERICFUNCTION) != 0, "StruveH not NumericFunction");
    ASSERT_MSG((d->attributes & ATTR_PROTECTED) != 0, "StruveH not Protected");
}

/* ---- half-odd-integer order: elementary closed forms ---------------- */

void test_struveh_halfinteger_elementary() {
    /* DLMF 11.4.4/11.4.5 with the spherical-Bessel forms written out. */
    assert_eval_eq("StruveH[1/2, x]",
        "Sqrt[2]/(Sqrt[Pi] Sqrt[x]) - (Sqrt[2] Cos[x])/(Sqrt[Pi] Sqrt[x])", 0);
    assert_eval_eq("StruveH[-1/2, x]", "(Sqrt[2] Sin[x])/(Sqrt[Pi] Sqrt[x])", 0);
    assert_eval_eq("StruveH[1/2, 2]", "1/Sqrt[Pi] - Cos[2]/Sqrt[Pi]", 0);
    /* Values at 13/10 against the reference system's 25-digit StruveH. */
    assert_close("N[StruveH[5/2, x] /. x -> 13/10]", 0.038804081097075112823, 1e-15);
    assert_close("N[StruveH[7/2, x] /. x -> 13/10]", 0.0063957243807799023608, 1e-16);
    assert_close("N[StruveH[9/2, x] /. x -> 13/10]", 0.00083931298990262896181, 1e-17);
    assert_close("N[StruveH[-9/2, x] /. x -> 13/10]", 0.0025450232156187135632, 1e-16);
    assert_close("N[StruveH[-3/2, x] /. x -> 13/10]", -0.33149086451171976044, 1e-15);
    /* Other rational orders stay symbolic. */
    assert_eval_eq("StruveH[1/3, x]", "StruveH[1/3, x]", 0);
}

/* ---- derivatives (DLMF 11.4.23-26) ----------------------------------- */

void test_struve_derivative() {
    assert_eval_eq("D[StruveH[nu, x], x]",
        "1/2 (x^nu/(2^nu Sqrt[Pi] Gamma[3/2 + nu]) + StruveH[-1 + nu, x] - StruveH[1 + nu, x])", 0);
    assert_eval_eq("D[StruveL[nu, x], x]",
        "1/2 (x^nu/(2^nu Sqrt[Pi] Gamma[3/2 + nu]) + StruveL[-1 + nu, x] + StruveL[1 + nu, x])", 0);
    assert_eval_eq("D[StruveH[nu, x], nu]", "Derivative[1, 0][StruveH][nu, x]", 0);
    assert_eval_eq("D[StruveH[nu, y], x]", "0", 0);
    /* The derivative of the elementary H_{1/2} agrees with the rule's value. */
    assert_eval_eq("Abs[N[(D[StruveH[1/2, x], x] - (1/2 (StruveH[-1/2, x] - "
                   "StruveH[3/2, x] + (2^(-1/2) x^(1/2))/(Sqrt[Pi] Gamma[2])))) "
                   "/. x -> 13/10]] < 10^-14", "True", 0);
}

/* Negative integer order: the series of H_{-n} re-indexed by k -> k + n is
 * (-1)^n times that of H_n, the first n terms a Laurent polynomial:
 *   H_{-n} = (-1)^n H_n + Sum_{k<n} (-1)^k (z/2)^(2k-n+1)/(Gamma(k+3/2) Gamma(k-n+3/2)),
 * and the same for L without the signs.  Checked against the direct
 * numeric evaluation (arb's 1F2) at z = 1.3. */
void test_struve_negative_integer_order() {
    assert_eval_eq("StruveH[-1, x]", "2/Pi - StruveH[1, x]", 0);
    assert_eval_eq("StruveL[-1, x]", "2/Pi + StruveL[1, x]", 0);
    assert_eval_eq("StruveH[-2, x]", "-2/(Pi x) - (2 x)/(3 Pi) + StruveH[2, x]", 0);
    assert_eval_eq("StruveH[-1, 0]", "2/Pi", 0);
    assert_eval_eq("D[StruveH[0, x], x]", "2/Pi - StruveH[1, x]", 0);
    assert_eval_eq("D[StruveL[0, x], x]", "2/Pi + StruveL[1, x]", 0);
    for (int n = 1; n <= 6; n++) {
        char buf[256];
        snprintf(buf, sizeof buf,
                 "Abs[(N[StruveH[-%d, x] /. x -> 13/10] - StruveH[-%d, 1.3])/StruveH[-%d, 1.3]] < 10^-13",
                 n, n, n);
        assert_eval_eq(buf, "True", 0);
        snprintf(buf, sizeof buf,
                 "Abs[(N[StruveL[-%d, x] /. x -> 13/10] - StruveL[-%d, 1.3])/StruveL[-%d, 1.3]] < 10^-13",
                 n, n, n);
        assert_eval_eq(buf, "True", 0);
        /* The derivative rule at integer order n - 1 has no StruveH[-k] left. */
        snprintf(buf, sizeof buf, "FreeQ[D[StruveH[%d, x], x], StruveH[_?Negative, _]]", n - 1);
        assert_eval_eq(buf, "True", 0);
    }
}

int main() {
    symtab_init();
    core_init();

    TEST(test_struveh_exact);
    TEST(test_struveh_machine_real);
    TEST(test_struveh_asymptotic);
    TEST(test_struveh_transition_band);
    TEST(test_struveh_halfinteger_oracle);
    TEST(test_struveh_negative_halfinteger);
    TEST(test_struveh_negative_arg);
    TEST(test_struveh_arbitrary_real);
    TEST(test_struveh_complex);
    TEST(test_struveh_listable);
    TEST(test_struveh_argcount);
    TEST(test_struveh_attributes);
    TEST(test_struveh_halfinteger_elementary);
    TEST(test_struve_derivative);
    TEST(test_struve_negative_integer_order);
    TEST(test_struveh_order_near_argument);
    TEST(test_struve_complex_machine);
    TEST(test_struve_surfaces);
    TEST(test_struve_large_offaxis);
    TEST(test_struve_at_zero);
    TEST(test_struve_timeconstrained);

    printf("All StruveH tests passed.\n");
    return 0;
}
