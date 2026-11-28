/* Mathilda -- StieltjesGamma, the Stieltjes constants gamma_n and their
 * generalisation gamma_n(a).
 *
 *   StieltjesGamma[n] = gamma_n, the coefficients of the Laurent expansion
 *   of the Riemann zeta function about s = 1:
 *
 *     zeta(s) = 1/(s-1) + Sum_{n>=0} ((-1)^n / n!) gamma_n (s-1)^n,
 *
 *   and StieltjesGamma[n, a] = gamma_n(a), the same coefficients for the
 *   Hurwitz zeta function zeta(s, a).
 *
 * gamma_0 is EulerGamma. The higher constants have no elementary closed form,
 * so an exact call stays symbolic, apart from StieltjesGamma[0] -> EulerGamma
 * and StieltjesGamma[n, 1] -> StieltjesGamma[n]. It is the natural output of
 * Series[Zeta[x], {x, 1, n}] (and the Taylor expansion of Zeta about 0).
 *
 * Numerically (an inexact a, or N[...]) both forms come from arb's
 * acb_dirichlet_stieltjes through flint_num_stieltjes; a at 0 or a negative
 * integer, where zeta(s, a) has no Laurent expansion about s = 1, gives
 * ComplexInfinity. The order n must be a non-negative machine integer
 * (StieltjesGamma::intnm otherwise, as in the reference).
 *
 * Attributes: Listable, NHoldFirst, Protected. NHoldFirst keeps N from turning
 * the order into a real; numeric_stieltjes_n is N's route to the value. */
#include "stieltjesgamma.h"
#include "sym_names.h"

#include <math.h>
#include <stdbool.h>
#include <stdlib.h>

#include "arithmetic.h"
#include "attr.h"
#include "flint_num_bridge.h"
#include "message.h"
#include "numeric.h"
#include "print.h"
#include "symtab.h"
#include "sf_dd.h"        /* double-double: the Euler-Maclaurin sum's cancellation */
#include "sf_scalar.h"    /* sf_machine_scalar_args */

/* An exact Integer >= 0 (the order). */
static bool sg_order_ok(const Expr* n) {
    return n->type == EXPR_INTEGER && n->data.integer >= 0;
}

static Expr* sg_intnm(Expr* res) {
    char* s = expr_to_string(res);
    mth_message("StieltjesGamma", "intnm",
                "Non-negative machine-sized integer expected at position 1 in %s.",
                s ? s : "");
    free(s);
    return NULL;
}

/* A number whose value is 0 or a negative integer: a pole of zeta(s, a). */
static bool sg_is_pole(const Expr* a) {
    if (a->type == EXPR_INTEGER) return a->data.integer <= 0;
    if (a->type == EXPR_REAL) return a->data.real <= 0 && a->data.real == floor(a->data.real);
#ifdef USE_MPFR
    /* an arbitrary-precision 0 or negative integer (-2.`30, 0``10) is the same
     * pole (audit StieltjesGamma#2) */
    if (a->type == EXPR_MPFR) return mpfr_integer_p(a->data.mpfr) && mpfr_sgn(a->data.mpfr) <= 0;
#endif
    return false;
}

/* ------------------------------------------------------------------ */
/* Machine gamma_n(a)                                                  */
/* ------------------------------------------------------------------ */

/* log(1 + j/128), j = 0..128, as double-doubles (50-digit decimal values). */
static const double SG_LOGTAB[129][2] = {
    { 0.00000000000000000e+00, 0.00000000000000000e+00 },
    { 7.78214044205494896e-03, -1.28191791233438450e-20 },
    { 1.55041865359652545e-02, -3.27832102289242913e-19 },
    { 2.31670592815343794e-02, -1.17695449320633050e-18 },
    { 3.07716586667536873e-02, 1.04317320290059678e-18 },
    { 3.83188643021366016e-02, -2.35799615735128612e-18 },
    { 4.58095360312942013e-02, 1.90295986647425706e-18 },
    { 5.32445145188122845e-02, -1.66557581697366292e-18 },
    { 6.06246218164348399e-02, 2.64240259387269342e-18 },
    { 6.79506619085077507e-02, -1.28021412406117326e-18 },
    { 7.52234212375875316e-02, -5.93060419629324072e-18 },
    { 8.24436692110745856e-02, 5.70043777381398719e-18 },
    { 8.96121586896871380e-02, -5.42681293366471353e-18 },
    { 9.67296264585511129e-02, -5.59739748628996477e-19 },
    { 1.03796793681643559e-01, 5.47772415726659013e-18 },
    { 1.10814366340290113e-01, 1.18374834282564891e-18 },
    { 1.17783035656383456e-01, -1.19716857475936773e-18 },
    { 1.24703478500957241e-01, -4.65226096364966240e-18 },
    { 1.31576357788719261e-01, 1.11230008797295880e-17 },
    { 1.38402322859119131e-01, 4.44777730135752685e-18 },
    { 1.45182009844497889e-01, 8.24241878302247539e-18 },
    { 1.51916042025841969e-01, 6.48386312440221939e-18 },
    { 1.58605030176638573e-01, 1.12570038721825922e-17 },
    { 1.65249572895307173e-01, -1.00949356223226275e-17 },
    { 1.71850256926659228e-01, -6.02245382101137048e-18 },
    { 1.78407657472818310e-01, -1.24325537887011311e-17 },
    { 1.84922338494011990e-01, 3.02366141535740643e-18 },
    { 1.91394852999629467e-01, -1.21294969057928841e-17 },
    { 1.97825743329919868e-01, 1.28211943729801419e-17 },
    { 2.04215541428690889e-01, 2.73382810187227727e-18 },
    { 2.10564769107349642e-01, -4.24940531472989533e-18 },
    { 2.16873938300614355e-01, 4.55102619323428319e-18 },
    { 2.23143551314209765e-01, -9.09127059732479905e-18 },
    { 2.29374101064845820e-01, 9.92767182397802549e-18 },
    { 2.35566071312766911e-01, -2.39433714951873546e-18 },
    { 2.41719936887145159e-01, 8.90099002216664258e-18 },
    { 2.47836163904581269e-01, -1.24322095787025232e-17 },
    { 2.53915209980963452e-01, -8.04809739442420131e-18 },
    { 2.59957524436926046e-01, 2.06980693897893503e-17 },
    { 2.65963548497137936e-01, 5.33938027613143145e-18 },
    { 2.71933715483641758e-01, 7.83319637697442012e-19 },
    { 2.77868451003456307e-01, -9.16018294909263084e-19 },
    { 2.83768173130644619e-01, -2.03266558112665612e-17 },
    { 2.89633292583042656e-01, 2.05359532198581741e-17 },
    { 2.95464212893835898e-01, -2.16461086040598997e-17 },
    { 3.01261330578161790e-01, -9.04851114404856361e-18 },
    { 3.07025035294911874e-01, -1.23199162001019643e-17 },
    { 3.12755710003896903e-01, -1.45180835309895110e-17 },
    { 3.18453731118534589e-01, 2.71147793673262360e-17 },
    { 3.24119468654211984e-01, -7.95821438189381257e-18 },
    { 3.29753286372467980e-01, 2.12202061619694602e-18 },
    { 3.35355541921137812e-01, 1.83456443705947297e-17 },
    { 3.40926586970593193e-01, 1.74671364435447471e-17 },
    { 3.46466767346208571e-01, 1.02858358549626507e-17 },
    { 3.51976423157178198e-01, -1.29538930301919629e-17 },
    { 3.57455888921803799e-01, -2.51369100724135473e-17 },
    { 3.62905493689368475e-01, -2.14923614553109720e-17 },
    { 3.68325561158707626e-01, 2.69067238013265914e-17 },
    { 3.73716409793584059e-01, 2.18362112811981843e-17 },
    { 3.79078352934969443e-01, 1.58793941533844707e-17 },
    { 3.84411698910332056e-01, -1.61214970076467292e-17 },
    { 3.89716751140025186e-01, 2.73417266785669890e-17 },
    { 3.94993808240868993e-01, -1.51137244183361680e-17 },
    { 4.00243164127012718e-01, -1.13492392051887110e-17 },
    { 4.05465108108164385e-01, -2.88113802596264264e-18 },
    { 4.10659924985268376e-01, 9.53814259997221943e-18 },
    { 4.15827895143710990e-01, -2.48753990369597002e-17 },
    { 4.20969294644129632e-01, 3.72992377565534288e-18 },
    { 4.26084395310900088e-01, -2.49917677654746604e-17 },
    { 4.31173464818371321e-01, 1.94205110535374921e-17 },
    { 4.36236766774918072e-01, -1.83796482306204566e-18 },
    { 4.41274560804875204e-01, 2.50889084237001733e-17 },
    { 4.46287102628419530e-01, -1.81825411946495981e-17 },
    { 4.51274644139458558e-01, 2.67773974561405272e-17 },
    { 4.56237433481587573e-01, 2.12222278406231800e-17 },
    { 4.61175715122170149e-01, 1.74161476279837594e-17 },
    { 4.66089729924599239e-01, -1.41165232399044064e-17 },
    { 4.70979715218791006e-01, 6.23209543960159128e-18 },
    { 4.75845904869963920e-01, -6.18195272254221888e-18 },
    { 4.80688529345751903e-01, 5.06604558555857340e-18 },
    { 4.85507815781700824e-01, -1.66183506938520484e-17 },
    { 4.90303988045193817e-01, 2.10923255463148639e-17 },
    { 4.95077266797851523e-01, -8.30795095962735617e-18 },
    { 4.99827869556449311e-01, 1.85600278233558518e-17 },
    { 5.04556010752395312e-01, -2.48885188735979048e-17 },
    { 5.09261901789807903e-01, 4.42299495547473154e-17 },
    { 5.13945751102234283e-01, 3.39754855933214217e-17 },
    { 5.18607764208045663e-01, -3.07373792013846987e-17 },
    { 5.23248143764547868e-01, -3.18338822163509250e-17 },
    { 5.27867089620842389e-01, -3.93887612197391897e-18 },
    { 5.32464798869471845e-01, -9.14923924118080424e-19 },
    { 5.37041465896883619e-01, 3.59974384693958574e-17 },
    { 5.41597282432744409e-01, -3.74876424612563901e-17 },
    { 5.46132437598135678e-01, -2.78537359077938075e-17 },
    { 5.50647117952662302e-01, -2.23942948585690808e-17 },
    { 5.55141507540501622e-01, -2.92379300898345846e-17 },
    { 5.59615787935422659e-01, 2.68549258021230796e-17 },
    { 5.64070138284803013e-01, -4.71352853850378790e-17 },
    { 5.68504735352668766e-01, -5.42673460294827735e-17 },
    { 5.72919753561785483e-01, 2.60280178713073961e-17 },
    { 5.77315365034823613e-01, -8.90359184697401311e-18 },
    { 5.81691739634622507e-01, -2.41288532040032120e-17 },
    { 5.86049045003578239e-01, -3.05836320526357680e-17 },
    { 5.90387446602176347e-01, 2.78980990050236788e-17 },
    { 5.94707107746692776e-01, 1.37516899643236755e-17 },
    { 5.99008189646083378e-01, 2.16930875964673685e-17 },
    { 6.03290851438084252e-01, 9.94005634701749929e-18 },
    { 6.07555250224541821e-01, -2.52127676049715252e-17 },
    { 6.11801541105992941e-01, -3.73977594487260014e-17 },
    { 6.16029877215514055e-01, -3.48861189563214492e-17 },
    { 6.20240409751857569e-01, -3.98916106430765127e-17 },
    { 6.24433288011893461e-01, 3.95981372344022935e-17 },
    { 6.28608659422374094e-01, 4.35387426079703869e-17 },
    { 6.32766669571037776e-01, 5.31030074914328753e-17 },
    { 6.36907462237069177e-01, 5.42295587346524719e-17 },
    { 6.41031179420931241e-01, 5.02356760557764482e-17 },
    { 6.45137961373584701e-01, 9.34696092012090559e-19 },
    { 6.49227946625109853e-01, -3.40830383627994625e-17 },
    { 6.53301272012745682e-01, -4.30689232202940824e-17 },
    { 6.57358072708359997e-01, 3.28703467163944097e-17 },
    { 6.61398482245365016e-01, -7.60333378563400294e-18 },
    { 6.65422632545090487e-01, -3.76942198674311179e-17 },
    { 6.69430653942629239e-01, 2.82373394392834330e-17 },
    { 6.73422675212166699e-01, 2.10656191728261321e-17 },
    { 6.77398823591806143e-01, -2.09781838826520053e-18 },
    { 6.81359224807903119e-01, -4.98887333192425661e-17 },
    { 6.85304003098919368e-01, 4.89348494627026124e-17 },
    { 6.89233281238809004e-01, -2.32077938372292054e-17 },
    { 6.93147180559945286e-01, 2.31904681384629956e-17 },
};

/* log y for a double-double y > 0, to ~2^-104: y = 2^e m, m in [1, 2), c the
 * nearest 1 + j/128, log m = log c + 2 atanh(u), u = (m - c)/(m + c),
 * |u| <= 2^-9, the series to u^11 (u^7 on in double).  ~20x faster than
 * sdd_log's double-double exp, which made the sum below cost 30 us. */
static sdd sg_log(sdd y) {
    int e;
    double m = frexp(y.hi, &e);                           /* [1/2, 1) */
    m *= 2.0; e -= 1;
    double sc = ldexp(1.0, -e);
    sdd M = { m, y.lo * sc };
    int j = (int)((m - 1.0) * 128.0 + 0.5);              /* m - 1 >= 0; no nearbyint (slow: it saves the FP environment) */
    double c = 1.0 + (double)j / 128.0;
    sdd u = sdd_div(sdd_add_d(M, -c), sdd_add_d(M, c));
    sdd u2 = sdd_mul(u, u);
    static const sdd THIRD = { 0.3333333333333333, 1.850371707708594e-17 };
    static const sdd FIFTH = { 0.2, -1.1102230246251566e-17 };
    double t = u2.hi;
    double tail = t * t * t * (1.0 / 7.0 + t * (1.0 / 9.0 + t / 11.0));
    sdd s = sdd_add(sdd_mul(u2, THIRD), sdd_mul(sdd_mul(u2, u2), FIFTH));
    s = sdd_add_d(s, tail);
    sdd at = sdd_add(u, sdd_mul(u, s));                   /* atanh(u) */
    sdd lc = { SG_LOGTAB[j][0], SG_LOGTAB[j][1] };
    static const sdd LN2 = { 0.6931471805599453, 2.3190468138462996e-17 };
    sdd r = sdd_add(lc, sdd_mul_d(at, 2.0));
    return sdd_add(r, sdd_mul_d(LN2, (double)e));
}

/* x^n, n >= 0, by binary powering in double-double. */
static sdd sg_pow(sdd x, int n) {
    sdd r = sdd_from(1.0);
    while (n > 0) {
        if (n & 1) r = sdd_mul(r, x);
        n >>= 1;
        if (n) x = sdd_mul(x, x);
    }
    return r;
}

/* gamma_n(a) for an integer 0 <= n <= SG_MACHINE_NMAX and a real a > 0 -- the
 * helper the scalar builtin (a machine a), the packed / NDArray binary kernel
 * and Compile[] share; it replaces arb's acb_dirichlet_stieltjes (~115 us per
 * value) at machine precision.
 *
 * Euler-Maclaurin on f(x) = log(x + a)^n / (x + a), regularized as the
 * defining limit gamma_n(a) = lim_N [Sum_{k<=N} f(k) - log(N + a)^(n+1)/(n+1)]:
 *   gamma_n(a) = Sum_{k=0}^{M-1} f(k) + f(M)/2 - L^(n+1)/(n+1)
 *                - Sum_{j=1}^{P} B_{2j}/(2j)! f^(2j-1)(M),   L = log(M + a),
 * with f^(m)(x) = P_m(log y)/y^(m+1), y = x + a, P_0 = L^n and
 * P_{m+1}(L) = P_m'(L) - (m+1) P_m(L).  The value is a small difference of
 * terms of size ~L^n (gamma_1 = -0.0728 from terms near 5; gamma_10 = 2e-4 from
 * terms near 1e5), so everything is summed in double-double: the cancellation
 * then costs digits of the 106-bit sum, not of the answer.  M = 6 + n: a
 * larger M only grows the cancelling terms (M = 16 + 2n lost 2^10 at n = 30),
 * while the P = 12 term remainder ~ 23!/(2 pi M)^24 L^n stays below 2^-60 of
 * gamma_n.  Against arb at 40 digits: 0 ulp (correctly rounded) on n <= 21 and
 * a in [1e-5, 1e6], at most 1.3 ulp to n = 24; past that the cancellation
 * exceeds the double-double sum (n = 30: ~450 ulp), so n > 24 declines to arb.
 * Declines n outside [0, SG_MACHINE_NMAX], a <= 0 (a pole, or a complex value
 * for a negative non-integer a), a non-finite input or value.  ~4 us per value
 * at n = 1 (arb's acb_dirichlet_stieltjes: ~115 us). */
#define SG_MACHINE_NMAX 24
bool sf_machine_stieltjes(double n, double a, double* out) {
    /* B_{2j}/(2j)! = num/den, exact in double for j <= 7 (formed as a
     * double-double quotient); j = 8..12 are below 2^-50 of the first and
     * enter in double: B16/16!, B18/18!, B20/20!, B22/22!, B24/24!. */
    static const double BNUM[7] = { 1.0, -1.0, 1.0, -1.0, 1.0, -691.0, 1.0 };
    static const double BDEN[7] = { 12.0, 720.0, 30240.0, 1209600.0, 47900160.0,
                                    1307674368000.0, 74724249600.0 };
    static const double BHI[5] = {
        (-3617.0 / 510.0) / 20922789888000.0,
        (43867.0 / 798.0) / 6402373705728000.0,
        (-174611.0 / 330.0) / 2432902008176640000.0,
        (854513.0 / 138.0) / 1124000727777607680000.0,
        (-236364091.0 / 2730.0) / 620448401733239439360000.0,
    };
    if (!isfinite(n) || !isfinite(a) || n != floor(n) || n < 0.0 ||
        n > SG_MACHINE_NMAX || !(a > 0.0)) return false;
    int N = (int)n;
    int M = 6 + N;
    sdd sum = sdd_from(0.0);
    for (int k = M - 1; k >= 0; k--) {                    /* small terms first */
        sdd y = sdd_two_sum((double)k, a);
        sdd L = sg_log(y);
        sum = sdd_add(sum, sdd_div(sg_pow(L, N), y));
    }
    sdd y = sdd_two_sum((double)M, a);
    sdd L = sg_log(y), iy = sdd_div(sdd_from(1.0), y);
    sdd LN = sg_pow(L, N);
    sum = sdd_add(sum, sdd_mul_d(sdd_mul(LN, iy), 0.5));          /* f(M)/2 */
    sum = sdd_sub(sum, sdd_div_d(sdd_mul(LN, L), (double)(N + 1)));  /* L^(n+1)/(n+1) */
    /* P_m's coefficients c[0..N]; f^(m)(M) = P_m(L) iy^(m+1) */
    double c[SG_MACHINE_NMAX + 1];
    for (int i = 0; i <= N; i++) c[i] = 0.0;
    c[N] = 1.0;
    sdd ipow = iy;                                         /* iy^(m+1) */
    for (int m = 0; m < 23; m++) {
        /* P_{m+1} = P_m' - (m+1) P_m */
        for (int i = 0; i <= N; i++)
            c[i] = (i < N ? (i + 1) * c[i + 1] : 0.0) - (m + 1) * c[i];
        ipow = sdd_mul(ipow, iy);
        if ((m + 1) & 1) {                                 /* odd order 2j - 1 */
            int j = (m + 2) / 2;
            sdd pv = sdd_from(c[N]);
            for (int i = N - 1; i >= 0; i--) pv = sdd_add_d(sdd_mul(pv, L), c[i]);
            sdd b = j <= 7 ? sdd_div(sdd_from(BNUM[j - 1]), sdd_from(BDEN[j - 1]))
                           : sdd_from(BHI[j - 8]);
            sum = sdd_sub(sum, sdd_mul(b, sdd_mul(pv, ipow)));
        }
    }
    double v = sum.hi + sum.lo;
    if (!isfinite(v)) return false;
    *out = v;
    return true;
}

/* gamma_n(a) for an inexact (or exact, under N) a, with a's precision; the
 * machine result is lowered to a Real. NULL when arb declines. */
static Expr* sg_numeric(const Expr* n, const Expr* a) {
    if (sg_is_pole(a)) return expr_new_symbol(SYM_ComplexInfinity);
    Expr* r = flint_num_stieltjes(n, a);
    if (!r) return NULL;
#ifdef USE_MPFR
    /* An arbitrary-precision a below 53 bits keeps its own precision
     * (StieltjesGamma[1, 1.5`10] is a 10-digit number, as Sin[1.5`10] is --
     * StieltjesGamma#1 of the 2026-11 audit); a machine a lowers. */
    if (a->type == EXPR_MPFR && mpfr_get_prec(a->data.mpfr) < 53 && r->type == EXPR_MPFR) {
        Expr* t = expr_new_mpfr_bits(mpfr_get_prec(a->data.mpfr));
        mpfr_set(t->data.mpfr, r->data.mpfr, MPFR_RNDN);
        expr_free(r);
        return t;
    }
    if (numeric_min_inexact_bits(a) <= 53) r = numeric_lower_mpfr_to_machine(r);
#endif
    return r;
}

Expr* builtin_stieltjesgamma(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 2) return NULL;
    Expr* n = res->data.function.args[0];
    bool n_numeric = n->type == EXPR_INTEGER || n->type == EXPR_BIGINT ||
                     n->type == EXPR_REAL ||
#ifdef USE_MPFR
                     n->type == EXPR_MPFR ||
#endif
                     (n->type == EXPR_FUNCTION &&
                      n->data.function.head->type == EXPR_SYMBOL &&
                      (n->data.function.head->data.symbol.name == SYM_Rational ||
                       n->data.function.head->data.symbol.name == SYM_Complex));
    if (n_numeric && !sg_order_ok(n)) return sg_intnm(res);
    if (!n_numeric) return NULL;

    if (argc == 1) {
        if (n->data.integer == 0) return expr_new_symbol(SYM_EulerGamma);
        return NULL; /* inert; N[...] goes through numeric_stieltjes_n */
    }
    Expr* a = res->data.function.args[1];
    if (a->type == EXPR_INTEGER && a->data.integer == 1) {
        Expr* one[1] = { expr_copy(n) };
        return expr_new_function(expr_new_symbol(SYM_StieltjesGamma), one, 1);
    }
    if (sg_is_pole(a) && a->type == EXPR_INTEGER) return expr_new_symbol(SYM_ComplexInfinity);
    /* A machine-real a: the double-double Euler-Maclaurin helper the packed /
     * NDArray kernel and Compile[] share (a decline -- a <= 0, n > 24 -- takes
     * arb below). */
    if (a->type == EXPR_REAL) {
        double v;
        if (sf_machine_stieltjes((double)n->data.integer, a->data.real, &v))
            return expr_new_real(v);
    }
    if (arg_is_inexact(a)) return sg_numeric(n, a);
    return NULL;
}

Expr* numeric_stieltjes_n(const Expr* call, NumericSpec spec) {
    if (!call || call->type != EXPR_FUNCTION) return NULL;
    size_t argc = call->data.function.arg_count;
    if (argc != 1 && argc != 2) return NULL;
    const Expr* n = call->data.function.args[0];
    if (!sg_order_ok(n)) return NULL;
    /* The precision rides on `a`: N[..., p] numericalizes it (a = 1 for the
     * one-argument form) at p digits, so the result comes back at p. */
    Expr* one = expr_new_integer(1);
    const Expr* a_exact = argc == 2 ? call->data.function.args[1] : one;
    Expr* a = numericalize(a_exact, spec);
    expr_free(one);
    if (!a) return NULL;
    Expr* r = arg_is_inexact(a) ? sg_numeric(n, a) : NULL;
    expr_free(a);
    return r;
}

void stieltjesgamma_init(void) {
    symtab_add_builtin("StieltjesGamma", builtin_stieltjesgamma);
    symtab_get_def("StieltjesGamma")->attributes |=
        (ATTR_LISTABLE | ATTR_NHOLDFIRST | ATTR_PROTECTED);
    /* Docstring lives in info.c (info_init). */
}
