/* sf_machine_meijerg.c -- machine-precision Meijer G-function.
 *
 * See sf_machine_meijerg.h for the method (Slater's theorem with regularized
 * pFq terms) and the decline contract. The per-term pFq values come from the
 * shared hypergeometric kernels (sf_machine_pfq / sf_machine_pfq_c), so every
 * Slater term is evaluated by exactly the code HypergeometricPFQ uses.
 */
#include "sf_machine_meijerg.h"
#include "sf_machine.h"        /* sf_machine_pfq (real)              */
#include "sf_machine_hyper.h"  /* sf_machine_pfq_c (complex)         */
#include "sf_machine_gamma.h"  /* sfg_gamma_c, sfg_loggamma_c        */
#include "flint_num_bridge.h"  /* flint_mg_eval_d (arb fallback), flint_mg_laurent */
#include "sf_dd.h"             /* double-double: the log-case table and re-sum */
#include "sf_machine_bessel.h" /* sf_bessel_k_r / _c: the G^{2,0}_{0,2} closed form */
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <float.h>
#include <limits.h>
#ifdef MATHILDA_THREADS
#include <pthread.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Long double with a 64-bit mantissa in hardware (x87): the extended-precision
 * Slater sum (see eval_series_ld). */
#if defined(LDBL_MANT_DIG) && LDBL_MANT_DIG == 64 && !defined(MG_NO_LD)
#define MG_HAVE_LD 1
static void build_ld(SfMgSeries* S);
#endif

/* The plan memo's lock, which also guards the lazily built parts of a plan
 * (the re-sum table, its rows). */
#ifdef MATHILDA_THREADS
static pthread_mutex_t g_memo_lock = PTHREAD_MUTEX_INITIALIZER;
#define MG_LOCK()   pthread_mutex_lock(&g_memo_lock)
#define MG_UNLOCK() pthread_mutex_unlock(&g_memo_lock)
#else
#define MG_LOCK()   ((void)0)
#define MG_UNLOCK() ((void)0)
#endif
#ifndef M_LN2
#define M_LN2 0.693147180559945309417
#endif

/* ------------------------------------------------------------------ */
/*  (re, im) arithmetic                                                */
/* ------------------------------------------------------------------ */

static inline void c_mul(double ar, double ai, double br, double bi,
                         double* rr, double* ri) {
    double r = ar * br - ai * bi;
    double i = ar * bi + ai * br;
    *rr = r; *ri = i;
}

static inline void c_div(double ar, double ai, double br, double bi,
                         double* rr, double* ri) {
    /* Smith's algorithm: no overflow for large |b|. */
    if (fabs(br) >= fabs(bi)) {
        double t = bi / br, d = br + bi * t;
        *rr = (ar + ai * t) / d;
        *ri = (ai - ar * t) / d;
    } else {
        double t = br / bi, d = br * t + bi;
        *rr = (ar * t + ai) / d;
        *ri = (ai * t - ar) / d;
    }
}

static inline double c_abs(double r, double i) { return hypot(r, i); }

static inline void c_exp(double zr, double zi, double* rr, double* ri) {
    double m = exp(zr);
    if (zi == 0.0) { *rr = m; *ri = 0.0; return; }
    *rr = m * cos(zi);
    *ri = m * sin(zi);
}

/* Principal log; a signed-zero imaginary part is read as +0, so the negative
 * real axis has arg +pi (Mathematica's branch, continuous from above). */
static inline void c_log(double zr, double zi, double* lr, double* li) {
    if (zi == 0.0) zi = 0.0;               /* -0.0 -> +0.0 */
    *lr = log(c_abs(zr, zi));
    *li = atan2(zi, zr);
}

/* sin(pi x) and cos(pi x) with the argument reduced EXACTLY to |f| <= 1/4 first,
 * so sin(pi k) is exactly 0 and the pi/sin(pi d) factors are as accurate as the
 * difference d itself. */
static void sincospi(double x, double* s, double* c) {
    double n = nearbyint(2.0 * x);
    double f = x - 0.5 * n;                /* exact: |f| <= 1/4 */
    double sf = sin(M_PI * f), cf = cos(M_PI * f);
    double k4 = fmod(n, 4.0);
    if (k4 < 0) k4 += 4.0;
    switch ((int)k4) {
        case 0:  *s = sf;  *c = cf;  break;
        case 1:  *s = cf;  *c = -sf; break;
        case 2:  *s = -sf; *c = -cf; break;
        default: *s = -cf; *c = sf;  break;
    }
}

/* sin(pi (x + i y)). */
static void c_sinpi(double x, double y, double* rr, double* ri) {
    double s, c;
    sincospi(x, &s, &c);
    if (y == 0.0) { *rr = s; *ri = 0.0; return; }
    *rr = s * cosh(M_PI * y);
    *ri = c * sinh(M_PI * y);
}

static inline bool is_nonpos_int(double r, double i) {
    return i == 0.0 && r <= 0.0 && r == nearbyint(r);
}

static inline bool is_int(double r, double i) {
    return i == 0.0 && r == nearbyint(r);
}

/* ------------------------------------------------------------------ */
/*  The coefficient of one Slater term                                 */
/* ------------------------------------------------------------------ */

/* A running product kept as a finite complex mantissa plus a power-of-two
 * exponent, so a coefficient that is the ratio of two huge Gamma values stays
 * representable until the very end. */
typedef struct { double r, i; long e; bool zero; } Prod;

static void prod_init(Prod* P) { P->r = 1.0; P->i = 0.0; P->e = 0; P->zero = false; }

static void prod_norm(Prod* P) {
    double a = c_abs(P->r, P->i);
    if (a == 0.0 || !isfinite(a)) return;
    int ex;
    (void)frexp(a, &ex);
    if (ex > 64 || ex < -64) {
        P->r = ldexp(P->r, -ex); P->i = ldexp(P->i, -ex); P->e += ex;
    }
}

static void prod_mul(Prod* P, double r, double i) {
    c_mul(P->r, P->i, r, i, &P->r, &P->i);
    prod_norm(P);
}

static void prod_div(Prod* P, double r, double i) {
    c_div(P->r, P->i, r, i, &P->r, &P->i);
    prod_norm(P);
}

/* Multiply by Gamma(z) (inv = false) or 1/Gamma(z) (inv = true). A pole of the
 * numerator Gamma is an inconsistent parameter set: returns false. A pole under
 * 1/Gamma zeroes the product. Large arguments, where Gamma itself overflows,
 * go through LogGamma. */
static bool prod_gamma(Prod* P, double zr, double zi, bool inv) {
    if (is_nonpos_int(zr, zi)) {
        if (inv) { P->zero = true; return true; }
        return false;
    }
    double gr, gi;
    if (c_abs(zr, zi) < 150.0 && sfg_gamma_c(zr, zi, &gr, &gi) &&
        isfinite(gr) && isfinite(gi) && (gr != 0.0 || gi != 0.0)) {
        if (inv) prod_div(P, gr, gi); else prod_mul(P, gr, gi);
        return true;
    }
    double lr, li;
    if (!sfg_loggamma_c(zr, zi, &lr, &li) || !isfinite(lr) || !isfinite(li)) return false;
    if (inv) { lr = -lr; li = -li; }
    /* exp(lr + i li) = 2^(lr / ln 2) * e^(i li): split off the binary exponent. */
    double l2 = lr / M_LN2;
    double ie = floor(l2);
    double mag = exp((l2 - ie) * M_LN2);
    double er = mag * cos(li), ei = mag * sin(li);
    c_mul(P->r, P->i, er, ei, &P->r, &P->i);
    P->e += (long)ie;
    prod_norm(P);
    return true;
}

static bool prod_value(const Prod* P, double* rr, double* ri) {
    if (P->zero) { *rr = 0.0; *ri = 0.0; return true; }
    if (P->e > 2000 || P->e < -2000) return false;
    *rr = ldexp(P->r, (int)P->e);
    *ri = ldexp(P->i, (int)P->e);
    return isfinite(*rr) && isfinite(*ri);
}

/* ------------------------------------------------------------------ */
/*  Gamma products in double-double (the Slater coefficients, no arb)  */
/* ------------------------------------------------------------------ */

/* The exponential and the log in double-double (defined with the re-sum below). */
static sdd mg_dd_exp(sdd a);
static sdd mg_dd_log(sdd a);
static void mg_dd_sincos(sdd a, sdd* s, sdd* c);

static const sdd MG_STIRLING[15] = {   /* B_2k / (2k (2k-1)), k = 1..15 */
    { 0.08333333333333333, 4.625929269271485e-18 },
    { -0.002777777777777778, 1.0601087908747154e-19 },
    { 0.0007936507936507937, 6.883823317368282e-22 },
    { -0.0005952380952380953, 5.36938218754726e-20 },
    { 0.0008417508417508417, 3.6870174889237694e-20 },
    { -0.0019175269175269176, 1.0675702776872475e-19 },
    { 0.00641025641025641, 2.2240044563805217e-19 },
    { -0.029550653594771242, 4.861760957508855e-19 },
    { 0.17964437236883057, -6.401600482710946e-19 },
    { -1.3924322169059011, 1.5837056989230303e-17 },
    { 13.402864044168393, -6.154114101993966e-16 },
    { -156.84828462600203, 9.391823141715389e-15 },
    { 2193.1033333333335, -1.3339255626002948e-13 },
    { -36108.77125372499, 5.897583353514365e-13 },
    { 691472.268851313, 2.5585296305158e-11 },
};
#define MG_HALF_LN_2PI_HI 0.9189385332046728
#define MG_HALF_LN_2PI_LO (-3.8782941580672414e-17)
#define MG_LN_PI_HI 1.1447298858494002
#define MG_LN_PI_LO 1.0265951162707826e-17
/* (Large arguments) Stirling's series is summed from y >= 24, where its 15th term is below
 * 10^-34 and ln Gamma(y) ~ 50: ~2^-108 relative to e^{ln Gamma}. */
#define MG_STIRLING_Y0 24.0

/* prod Gamma(x_i)^{s_i} carried as e^{lg} * P / Q, with P and Q held as a
 * double-double mantissa and a binary exponent (the shift products of a few
 * Gammas reach 10^100). */
typedef struct { sdd lg, P, Q; long pe, qe; bool zero, ok; } MgGammaAcc;

static void gacc_init(MgGammaAcc* G) {
    G->lg = sdd_from(0.0); G->P = sdd_from(1.0); G->Q = sdd_from(1.0);
    G->pe = G->qe = 0; G->zero = false; G->ok = true;
}

static void gacc_mul(sdd* M, long* e, sdd f) {
    *M = sdd_mul(*M, f);
    int k;
    (void)frexp(M->hi, &k);
    if (k > 200 || k < -200) { *M = sdd_ldexp(*M, -k); *e += k; }
}

/* 1/Gamma on [1, 2) in double-double: Taylor polynomials about the midpoints
 * of the eight sixteenths-wide pieces (|t| <= 1/16, tail below 2^-112
 * relative), no exp or log. */
#define MG_RG_DEG 18
static const sdd MG_RGAMMA[8][MG_RG_DEG + 1] = {   /* 1/Gamma(x0 + t), x0 = 17/16, 19/16, ..., 31/16 */
  {
    { 1.0335062011776512, 4.946526838417528e-17 },
    { 0.4948980514326787, -1.0551687456735207e-17 },
    { -0.6599553983894505, -7.170098516309668e-18 },
    { -0.0020595213936873183, 2.140421053905697e-19 },
    { 0.1528484484261192, -1.2526340866142137e-17 },
    { -0.04523010857521897, -1.1442885680009728e-19 },
    { -0.0065951368144824525, -3.715956998672895e-19 },
    { 0.006609740345130769, 3.60298006122641e-20 },
    { -0.0012645513823878879, -3.6329380386797325e-20 },
    { -0.00013959128971714508, -8.146048851268725e-21 },
    { 0.00011396116857442219, 6.572962013395129e-22 },
    { -2.0745632393556252e-05, 1.6638527480406212e-21 },
    { -4.0219380416492405e-07, 1.7742011728152986e-23 },
    { 9.56248008425423e-07, 1.0398956839527862e-22 },
    { -1.977464715543341e-07, 7.506138237338632e-24 },
    { 1.0511744892711971e-08, -4.267182713903123e-25 },
    { 3.8108420317848934e-09, -2.233549267112098e-25 },
    { -1.0596736217446283e-09, -1.6009262123875708e-26 },
    { 1.1100353923873177e-10, -5.660123738534016e-27 },
  },
  {
    { 1.0850885461235458, 1.0118116518615962e-16 },
    { 0.33095054174143973, 2.3888303548486408e-17 },
    { -0.6473016307317401, 3.843215242711152e-17 },
    { 0.06709415602558201, 4.89627151018059e-18 },
    { 0.1234636733719154, -4.473923395323824e-18 },
    { -0.04814940474377552, 1.2836052640049423e-18 },
    { -0.0013822073679153983, -5.577364228953581e-20 },
    { 0.005291703329465296, -5.1038001693099236e-20 },
    { -0.0013481615184059081, -8.639075176741933e-20 },
    { -1.49858628792024e-05, 3.1150694368905295e-22 },
    { 8.550805982847966e-05, 6.2544475102155194e-21 },
    { -2.0320118504953523e-05, 1.5623352176200468e-21 },
    { 8.81381044467945e-07, -4.172758758354795e-23 },
    { 6.310191820599836e-07, 2.631651371010835e-23 },
    { -1.722152301355001e-07, -7.701544339207307e-24 },
    { 1.606056809244715e-08, -3.848125996052336e-25 },
    { 1.8278449773108456e-09, 6.488894079065966e-26 },
    { -8.064864152461058e-10, 3.465768546350401e-26 },
    { 1.1162393680285482e-10, 2.9986474395412562e-27 },
  },
  {
    { 1.1165029893998777, 1.0910559402289572e-16 },
    { 0.17317583951087684, -5.021889968285897e-18 },
    { -0.6115088354454783, 2.2308560324785818e-17 },
    { 0.12129156884216548, 2.735905598480715e-18 },
    { 0.09338504592498273, 4.813607053939188e-19 },
    { -0.04759701411121942, 1.7690712854805752e-19 },
    { 0.0026598548180633004, 2.3194789851731024e-21 },
    { 0.00395354125383573, 9.666829611187243e-20 },
    { -0.001311316859002345, 1.0004969162365127e-19 },
    { 7.491527332246447e-05, 2.183804556371525e-21 },
    { 5.8788738185426414e-05, 3.827597830236246e-22 },
    { -1.834586710118731e-05, -6.267023481287852e-23 },
    { 1.6768589677325475e-06, -1.0468182787103364e-22 },
    { 3.5755134652197043e-07, -7.834040936935608e-24 },
    { -1.3966335234625834e-07, 6.857766206326658e-24 },
    { 1.8177119454062642e-08, -7.86742396428268e-25 },
    { 3.740278353262144e-10, 2.843731818459439e-27 },
    { -5.658957981769717e-10, -1.1536354341426531e-26 },
    { 1.0082371451039305e-10, 7.0983933635720745e-28 },
  },
  {
    { 1.1288533998723642, 6.97081708817256e-17 },
    { 0.02665622943341622, 2.875747582724004e-19 },
    { -0.5581871425016812, 1.5851671990100435e-17 },
    { 0.16068252780150302, 6.62175831591999e-19 },
    { 0.06450849931197207, -1.1304641404088611e-18 },
    { -0.04444556759589009, -8.138359134542548e-19 },
    { 0.005560554665641039, 1.0697194630958635e-19 },
    { 0.0026967074345304386, 7.115931589846947e-20 },
    { -0.0011913984402781048, -5.61183511604857e-20 },
    { 0.00013340997161560765, 1.2160595830088166e-20 },
    { 3.5459698349327775e-05, -2.0803781378751188e-21 },
    { -1.5488022656995808e-05, 4.741055178647443e-22 },
    { 2.0755158856418055e-06, -9.424370620112811e-23 },
    { 1.430682864712209e-07, -4.402628054932885e-24 },
    { -1.0555852145006358e-07, 4.227153968782147e-24 },
    { 1.787710618558495e-08, 6.547316160398546e-26 },
    { -6.001034997290213e-10, 4.293618925618006e-26 },
    { -3.572731857354108e-10, 1.6569039071182007e-26 },
    { 8.398412184095741e-11, 6.269277266663792e-27 },
  },
  {
    { 1.1237920027140587, -4.259481443395603e-17 },
    { -0.10490775918663613, 9.841803910581888e-19 },
    { -0.4927296335378362, -4.945966098702231e-18 },
    { 0.18623041838958865, -6.621411220305291e-18 },
    { 0.03819779800694641, 2.4494536478607026e-18 },
    { -0.039516253556426524, -1.0517583180706995e-18 },
    { 0.007422431475878286, 2.7285186302685278e-19 },
    { 0.0015874660913985802, 3.321225344712362e-20 },
    { -0.0010211155895547702, -8.903384986963296e-20 },
    { 0.00016533526072642847, 3.449751209442672e-21 },
    { 1.6359780012255016e-05, -9.465837642090417e-23 },
    { -1.2269567907420223e-05, 8.432879964811085e-22 },
    { 2.1734693528961323e-06, 6.570125412321231e-23 },
    { -1.317231031090802e-08, 1.0369491507313096e-25 },
    { -7.357869397831798e-08, 6.395795504600769e-25 },
    { 1.6044085565450928e-08, -5.38963972560527e-25 },
    { -1.1734888818026847e-09, 6.256790806218182e-27 },
    { -1.8949526982223239e-10, -9.690015339191828e-27 },
    { 6.506387664424538e-11, -1.30857792255602e-27 },
  },
  {
    { 1.1033515122832158, 5.586600006645188e-18 },
    { -0.21910903635410386, -8.445641335459686e-18 },
    { -0.42005589198169835, 1.961866329584699e-17 },
    { 0.19945671500567438, -5.070831825086954e-18 },
    { 0.015331486383797858, 7.308629905847082e-19 },
    { -0.03353503615036493, 1.1966898020793029e-18 },
    { 0.008392524957406498, -5.387626829945522e-19 },
    { 0.0006622497264471755, -1.263459164274609e-20 },
    { -0.0008273031599064599, -3.469175122053323e-20 },
    { 0.0001761682433597879, 9.367218180304592e-21 },
    { 1.706607835498888e-06, 1.713023375167357e-23 },
    { -9.072545182824238e-06, 7.911253353129487e-22 },
    { 2.061149779402688e-06, -9.537028657061939e-23 },
    { -1.1699011601638089e-07, 5.990453062229614e-24 },
    { -4.590220239638623e-08, 8.103087778596468e-25 },
    { 1.3390645820027335e-08, -4.509635577907445e-25 },
    { -1.4355315427481628e-09, 7.132081580374279e-26 },
    { -6.401716897081734e-11, -4.01344790521489e-27 },
    { 4.673260282132222e-11, 1.879045505550367e-27 },
  },
  {
    { 1.069791825236546, -9.430116264926507e-17 },
    { -0.31469308357986797, 2.4231235346136296e-17 },
    { -0.34444620476155896, 2.0788978801996525e-17 },
    { 0.20221474329139538, 1.342314262611191e-17 },
    { -0.0036291032732191203, -5.935138594785366e-20 },
    { -0.02710841088201485, 4.533107720393404e-19 },
    { 0.00863891768173052, -5.730789516601291e-19 },
    { -6.62407708159146e-05, -2.1538750381524945e-21 },
    { -0.0006305936885653406, 8.647926949661341e-21 },
    { 0.00017136745637953688, -1.2418979083015189e-20 },
    { -8.717965980793224e-06, 6.486390767196742e-22 },
    { -6.1517670589269165e-06, -1.524667291679991e-22 },
    { 1.8170267258561864e-06, -4.515237840658679e-24 },
    { -1.7694577721736053e-07, 8.7275976088033e-24 },
    { -2.3539017371896306e-08, -1.561402109649925e-24 },
    { 1.0451276057226066e-08, -2.2955237022985526e-25 },
    { -1.473245841141623e-09, 5.154211742706979e-26 },
    { 2.2462882116747298e-11, 8.394926977173206e-30 },
    { 3.058914046352883e-11, 1.9393067829207496e-27 },
  },
  {
    { 1.025466488102517, -6.299310785989486e-17 },
    { -0.3913856846197262, 5.007683586965678e-18 },
    { -0.2694538358381725, 1.5091311587923637e-17 },
    { 0.19650037083508165, -7.971975063063025e-18 },
    { -0.018561767622651736, -3.360913030435598e-19 },
    { -0.02071473471523676, 3.2138825855977184e-19 },
    { 0.008332659797292625, 4.42964419647242e-19 },
    { -0.0006029364397433468, 2.076969903293439e-20 },
    { -0.00044570522450653453, 7.40520713812701e-21 },
    { 0.00015593194341073475, 5.4949565178811054e-21 },
    { -1.5406517179465586e-05, 1.2257885431856573e-21 },
    { -3.6553263855855148e-06, 2.1159936832076952e-22 },
    { 1.504659699515938e-06, 8.837812135815029e-23 },
    { -2.0258336814315653e-07, 1.063606464584298e-23 },
    { -6.654650348468927e-09, -2.0006536521494065e-25 },
    { 7.59564294988382e-09, -5.383897326211674e-25 },
    { -1.363514002461726e-09, 6.5147243321552e-26 },
    { 7.58700730363203e-11, -1.123464114044474e-27 },
    { 1.7407689579897668e-11, -9.218994109251141e-28 },
  },
};


/* Multiply Gamma(x)^s (s = +-1) into G. x is real, a double-double. For
 * |x| <= 40: x is shifted into [1, 2) by the recurrence (the shift product
 * goes into P or Q) and 1/Gamma there is a polynomial -- ~0.3 us; beyond, or
 * where that fails, Stirling's series in the log. */
static void gacc_gamma_stirling(MgGammaAcc* G, sdd x, int s);

static void gacc_gamma(MgGammaAcc* G, sdd x, int s) {
    if (!G->ok || G->zero) return;
    if (x.lo == 0.0 && x.hi <= 0.0 && x.hi == nearbyint(x.hi)) {
        if (s < 0) G->zero = true;          /* 1/Gamma at a pole */
        else G->ok = false;                 /* a Gamma pole: no such coefficient */
        return;
    }
    if (!(fabs(x.hi) <= 40.0)) { gacc_gamma_stirling(G, x, s); return; }
    double n = floor(x.hi);
    sdd x0 = sdd_add_d(x, -n);                       /* [0, 1) up to rounding */
    if (x0.hi < 0.0) { x0 = sdd_add_d(x0, 1.0); n -= 1.0; }
    if (x0.hi >= 1.0) { x0 = sdd_add_d(x0, -1.0); n += 1.0; }
    x0 = sdd_add_d(x0, 1.0);                         /* [1, 2) */
    /* Gamma(x) = Gamma(x0) * prod_{i=1}^{n-1} (x0 + i - 1)      (n >= 1)
     *          = Gamma(x0) / prod_{i=0}^{-n} (x + i)            (n <= 0) */
    sdd pr = sdd_from(1.0);
    if (n >= 2.0) {
        sdd y = x0;
        for (double i = 1.0; i < n; i += 1.0) { pr = sdd_mul(pr, y); y = sdd_add_d(y, 1.0); }
        if (s > 0) gacc_mul(&G->P, &G->pe, pr); else gacc_mul(&G->Q, &G->qe, pr);
    } else if (n <= 0.0) {
        sdd y = x;
        for (double i = 0.0; i <= -n; i += 1.0) { pr = sdd_mul(pr, y); y = sdd_add_d(y, 1.0); }
        if (s > 0) gacc_mul(&G->Q, &G->qe, pr); else gacc_mul(&G->P, &G->pe, pr);
    }
    int seg = (int)((x0.hi - 1.0) * 8.0);
    if (seg < 0) seg = 0;
    if (seg > 7) seg = 7;
    sdd t = sdd_add_d(x0, -(1.0625 + 0.125 * seg));
    sdd r = MG_RGAMMA[seg][MG_RG_DEG];
    for (int k = MG_RG_DEG - 1; k >= 0; k--) r = sdd_add(sdd_mul(r, t), MG_RGAMMA[seg][k]);
    /* Gamma(x0) = 1 / r */
    if (s > 0) gacc_mul(&G->Q, &G->qe, r); else gacc_mul(&G->P, &G->pe, r);
}

static void gacc_gamma_stirling(MgGammaAcc* G, sdd x, int s) {
    if (!(fabs(x.hi) < 1.0e6)) { G->ok = false; return; }
    if (x.hi < 0.5) {
        /* Gamma(x) = pi / (sin(pi x) Gamma(1 - x)) */
        double n = nearbyint(x.hi);
        sdd r = sdd_add_d(x, -n);                             /* |r| <= 1/2, exact */
        sdd pi = { SDD_PI_HI, SDD_PI_LO }, sn, cs;
        mg_dd_sincos(sdd_mul(pi, r), &sn, &cs);
        if (fmod(n, 2.0) != 0.0) sn = sdd_neg(sn);            /* sin(pi x) */
        sdd lnpi = { MG_LN_PI_HI, MG_LN_PI_LO };
        G->lg = s > 0 ? sdd_add(G->lg, lnpi) : sdd_sub(G->lg, lnpi);
        if (s > 0) gacc_mul(&G->Q, &G->qe, sn); else gacc_mul(&G->P, &G->pe, sn);
        x = sdd_sub(sdd_from(1.0), x);
        s = -s;
    }
    /* Gamma(x) = Gamma(y) / (x (x+1) ... (y-1)),  y = x + N >= Y0 */
    sdd y = x, pr = sdd_from(1.0);
    while (y.hi < MG_STIRLING_Y0) { pr = sdd_mul(pr, y); y = sdd_add_d(y, 1.0); }
    if (pr.hi != 1.0 || pr.lo != 0.0) {
        if (s > 0) gacc_mul(&G->Q, &G->qe, pr); else gacc_mul(&G->P, &G->pe, pr);
    }
    /* ln Gamma(y) = (y - 1/2) ln y - y + ln(2 pi)/2 + sum_k B_2k / (2k (2k-1) y^{2k-1}) */
    sdd ly = mg_dd_log(y);
    sdd z = sdd_div(sdd_from(1.0), y), z2 = sdd_mul(z, z);
    sdd t = MG_STIRLING[14];
    for (int k = 13; k >= 0; k--) t = sdd_add(sdd_mul(t, z2), MG_STIRLING[k]);
    sdd h2 = { MG_HALF_LN_2PI_HI, MG_HALF_LN_2PI_LO };
    sdd lg = sdd_add(sdd_sub(sdd_mul(sdd_add_d(y, -0.5), ly), y), sdd_add(h2, sdd_mul(t, z)));
    G->lg = s > 0 ? sdd_add(G->lg, lg) : sdd_sub(G->lg, lg);
}

/* The accumulated product as a double-double; false when it does not exist. */
static bool gacc_value(const MgGammaAcc* G, sdd* v) {
    if (!G->ok) return false;
    if (G->zero) { *v = sdd_from(0.0); return true; }
    long e = G->pe - G->qe;
    sdd ex = (G->lg.hi == 0.0 && G->lg.lo == 0.0) ? sdd_from(1.0) : mg_dd_exp(G->lg);
    if (!isfinite(ex.hi) || ex.hi == 0.0) return false;
    sdd r = sdd_div(sdd_mul(ex, G->P), G->Q);
    if (e > 900 || e < -900) return false;
    r = sdd_ldexp(r, (int)e);
    *v = r;
    return isfinite(r.hi) && r.hi != 0.0;
}

/* S's coefficient C_h in double-double: the textbook route of build_series
 *   prod_{j<m, j!=h} G(B_j - B_h) prod_{j<n} G(1 + B_h - A_j)
 *     / ( prod_{j>=n} G(A_j - B_h) prod_{j>=m} G(1 + B_h - B_j) ),
 * from the exact (double-double) parameters. series_dd_ok: real parameters, a
 * non-log series, no term with the regularization shift (otherwise the re-sum
 * table comes from arb). */
static bool series_dd_ok(const SfMgSeries* S) {
    if (!S->valid || S->log_case || S->nt == 0) return false;
    for (size_t j = 0; j < S->gp; j++) if (S->Ai[j] != 0.0) return false;
    for (size_t j = 0; j < S->gq; j++) if (S->Bi[j] != 0.0) return false;
    for (size_t h = 0; h < S->nt; h++) if (S->kx[h] != 0) return false;
    return true;
}

static bool series_dd_coef(const SfMgSeries* S, size_t h, sdd* v) {
    size_t n = S->gn, p = S->gp, m = S->gm, q = S->gq;
    sdd bh = { S->Br[h], S->Brl[h] };
    MgGammaAcc G; gacc_init(&G);
    for (size_t j = 0; j < q; j++) {
        if (j == h) continue;
        sdd bj = { S->Br[j], S->Brl[j] };
        if (j < m) gacc_gamma(&G, sdd_sub(bj, bh), +1);
        else       gacc_gamma(&G, sdd_add_d(sdd_sub(bh, bj), 1.0), -1);
    }
    for (size_t j = 0; j < p; j++) {
        sdd aj = { S->Ar[j], S->Arl[j] };
        if (j < n) gacc_gamma(&G, sdd_add_d(sdd_sub(bh, aj), 1.0), +1);
        else       gacc_gamma(&G, sdd_sub(aj, bh), -1);
    }
    return gacc_value(&G, v);
}

/* ------------------------------------------------------------------ */
/*  One Slater expansion                                               */
/* ------------------------------------------------------------------ */

/* Build S for G^{m,n}_{p,q}(A; B; .) expanded about 0 (the "z-series").
 * Returns false when the parameters are inconsistent (a numerator Gamma pole:
 * a_j - b_h a positive integer for j <= n, h <= m). */
static bool build_series(SfMgSeries* S,
                         const double* Ar, const double* Ai, size_t n, size_t p,
                         const double* Br, const double* Bi, size_t m, size_t q) {
    memset(S, 0, sizeof *S);
    S->nt = m;
    S->pu = p;
    S->ql = q ? q - 1 : 0;
    S->sgn = (((long)p - (long)m - (long)n) % 2 != 0) ? -1.0 : 1.0;
    S->real = true;
    for (size_t j = 0; j < p; j++) if (Ai[j] != 0.0) S->real = false;
    for (size_t j = 0; j < q; j++) if (Bi[j] != 0.0) S->real = false;

    /* The log case: two of b_1..b_m an integer apart. */
    for (size_t h = 0; h < m; h++)
        for (size_t j = h + 1; j < m; j++)
            if (is_int(Br[j] - Br[h], Bi[j] - Bi[h])) S->log_case = true;

    for (size_t h = 0; h < m; h++) {
        S->er[h] = Br[h]; S->ei[h] = Bi[h];
        /* Upper parameters 1 + b_h - a_k, lower 1 + b_h - b_j (j != h). */
        size_t nl = 0;
        for (size_t k = 0; k < p; k++) {
            S->ur[h][k] = 1.0 + Br[h] - Ar[k];
            S->ui[h][k] = Bi[h] - Ai[k];
        }
        for (size_t j = 0; j < q; j++) {
            if (j == h) continue;
            S->lr[h][nl] = 1.0 + Br[h] - Br[j];
            S->li[h][nl] = Bi[h] - Bi[j];
            nl++;
        }
        Prod C; prod_init(&C);
        /* Numerator Gammas Gamma(1 + b_h - a_j), j <= n. */
        for (size_t j = 0; j < n; j++)
            if (!prod_gamma(&C, 1.0 + Br[h] - Ar[j], Bi[h] - Ai[j], false)) return false;
        if (S->log_case) { S->cr[h] = 0.0; S->ci[h] = 0.0; continue; }
        /* 1/Gamma(a_j - b_h), j > n. */
        for (size_t j = n; j < p; j++)
            if (!prod_gamma(&C, Ar[j] - Br[h], Ai[j] - Bi[h], true)) return false;
        /* A lower parameter 1 + b_h - b_j (necessarily j > m: j <= m would be
         * the log case) that is a non-positive integer needs the regularized
         * form; the common case does not, and keeps the textbook coefficient. */
        bool shift = false;
        for (size_t l = 0; l < nl; l++)
            if (is_nonpos_int(S->lr[h][l], S->li[h][l])) shift = true;
        if (!shift) {
            /* Gamma(b_j - b_h), j <= m, j != h; 1/Gamma(1 + b_h - b_j), j > m:
             * the latter pairs with the term's own lower parameter. */
            for (size_t j = 0; j < q; j++) {
                if (j == h) continue;
                bool ok = (j < m) ? prod_gamma(&C, Br[j] - Br[h], Bi[j] - Bi[h], false)
                                  : prod_gamma(&C, 1.0 + Br[h] - Br[j], Bi[h] - Bi[j], true);
                if (!ok) return false;
            }
            S->kx[h] = 0;
            if (!prod_value(&C, &S->cr[h], &S->ci[h])) return false;
            if (S->ci[h] != 0.0) S->real = false;
            continue;
        }
        /* Regularized route. pi / sin(pi (b_j - b_h)), j <= m, j != h, is the
         * Gamma pair Gamma(b_j - b_h) Gamma(1 + b_h - b_j); the term is then
         * C * R(u; l; x) with R the REGULARIZED pFq, every lower parameter's
         * 1/Gamma applied below. */
        for (size_t j = 0; j < m; j++) {
            if (j == h) continue;
            double sr, si;
            c_sinpi(Br[j] - Br[h], Bi[j] - Bi[h], &sr, &si);
            prod_mul(&C, M_PI, 0.0);
            prod_div(&C, sr, si);
        }
        /* A non-positive integer lower parameter -N is shifted out exactly:
         *   R(u; -N, l'; x) = prod_k (u_k)_{N+1} x^{N+1} R(u+N+1; N+2, l'+N+1; x)
         * repeated until no such parameter remains. */
        int kx = 0;
        for (int guard = 0; guard < 64; guard++) {
            size_t hit = (size_t)-1;
            for (size_t l = 0; l < nl; l++)
                if (is_nonpos_int(S->lr[h][l], S->li[h][l])) { hit = l; break; }
            if (hit == (size_t)-1) break;
            /* bound before converting: out-of-range -> long is UB (G10) */
            if (!(-S->lr[h][hit] <= 1.0e6)) return false;
            long N = (long)(-S->lr[h][hit]);
            for (size_t k = 0; k < p; k++) {
                for (long t = 0; t <= N; t++) prod_mul(&C, S->ur[h][k] + (double)t, S->ui[h][k]);
                S->ur[h][k] += (double)(N + 1);
            }
            for (size_t l = 0; l < nl; l++) {
                if (l == hit) S->lr[h][l] = (double)(N + 2);
                else          S->lr[h][l] += (double)(N + 1);
            }
            kx += (int)(N + 1);
        }
        S->kx[h] = kx;
        /* 1/Gamma of every (now pole-free) lower parameter. */
        for (size_t l = 0; l < nl; l++)
            if (!prod_gamma(&C, S->lr[h][l], S->li[h][l], true)) return false;
        if (!prod_value(&C, &S->cr[h], &S->ci[h])) return false;
        if (S->ci[h] != 0.0) S->real = false;
    }
    S->valid = true;
    return true;
}

/* The cancellation-free closed form of S's shape, if it has one (see the
 * header). Real parameters only: the U, K and 2F1 kernels' transformations
 * need real parameters. Constants that do not exist (a Gamma pole in the
 * prefactor, a 2F1 lower parameter at a pole) leave the shape unset, and the
 * Slater sum or arb take the point as before. */
static void build_shape(SfMgSeries* S) {
    S->shape = SF_MG_SHAPE_NONE;
    if (!S->valid) return;
    for (size_t j = 0; j < S->gp; j++) if (S->Ai[j] != 0.0) return;
    for (size_t j = 0; j < S->gq; j++) if (S->Bi[j] != 0.0) return;
    const double* A = S->Ar;
    const double* B = S->Br;
    size_t n = S->gn, p = S->gp, m = S->gm, q = S->gq;
    Prod C; prod_init(&C);
    int shape = SF_MG_SHAPE_NONE;
    if (p == 1 && n == 1 && m == 2 && q == 2) {
        if (!prod_gamma(&C, 1.0 - A[0] + B[0], 0.0, false) ||
            !prod_gamma(&C, 1.0 - A[0] + B[1], 0.0, false)) return;
        S->sh_u = 1.0 - A[0] + B[0];
        S->sh_v = 1.0 + B[0] - B[1];
        S->sh_e = B[0];
        shape = SF_MG_SHAPE_U;
    } else if (p == 0 && m == 2 && q == 2) {
        prod_mul(&C, 2.0, 0.0);
        S->sh_u = B[0] - B[1];
        S->sh_e = 0.5 * (B[0] + B[1]);
        shape = SF_MG_SHAPE_K;
    } else if (p == 2 && q == 2 && m == 2) {
        double s = A[0] + A[1] - B[0] - B[1];
        if (n == 0) {
            if (is_nonpos_int(s, 0.0)) return;
            if (!prod_gamma(&C, s, 0.0, true)) return;
            S->sh_u = A[1] - B[1]; S->sh_v = A[0] - B[1]; S->sh_c = s;
            S->sh_s1 = s - 1.0;
            S->sh_e = B[0];
            shape = SF_MG_SHAPE_22N0;
        } else if (n == 2) {
            double c = 2.0 - s;
            if (is_nonpos_int(c, 0.0)) return;
            for (size_t i = 0; i < 2; i++)
                for (size_t j = 0; j < 2; j++)
                    if (!prod_gamma(&C, 1.0 - A[i] + B[j], 0.0, false)) return;
            if (!prod_gamma(&C, c, 0.0, true)) return;
            S->sh_u = 1.0 - A[0] + B[0]; S->sh_v = 1.0 - A[1] + B[0]; S->sh_c = c;
            S->sh_e = B[0];
            shape = SF_MG_SHAPE_22N2;
        } else {
            double c = 1.0 - A[0] + A[1];
            if (is_nonpos_int(c, 0.0)) return;
            if (!prod_gamma(&C, 1.0 + B[0] - A[0], 0.0, false) ||
                !prod_gamma(&C, 1.0 + B[1] - A[0], 0.0, false) ||
                !prod_gamma(&C, c, 0.0, true)) return;
            S->sh_u = 1.0 + B[0] - A[0]; S->sh_v = 1.0 + B[1] - A[0]; S->sh_c = c;
            S->sh_e = A[0] - 1.0;
            shape = SF_MG_SHAPE_22N1;
        }
    }
    if (shape == SF_MG_SHAPE_NONE) return;
    double pi_;
    if (!prod_value(&C, &S->sh_pref, &pi_) || C.zero || S->sh_pref == 0.0) return;
    S->shape = shape;
}

/* ------------------------------------------------------------------ */
/*  The log case: the residue table                                    */
/* ------------------------------------------------------------------ */

/* One linear factor of R(beta + k + eps): (c0 + dir k) + sg eps, in the
 * numerator (num) or the denominator. iz: c0 is an exact (snapped) integer, so
 * the constant term is zero exactly when c0 + dir k == 0. */
typedef struct { scdd c0; bool iz, num; double dir, sg; } MgLinFac;

/* A parameter as an exact complex double-double: the double (hi) plus the low
 * part the dual's 1 - x lost to rounding (lo; NULL for the primary
 * expansion, whose parameters are exactly the doubles). */
typedef struct { const double *r, *i, *rl, *il; } MgParams;

static scdd mg_param(const MgParams* X, size_t j) {
    scdd v;
    v.re.hi = X->r[j]; v.re.lo = X->rl ? X->rl[j] : 0.0;
    v.im.hi = X->i[j]; v.im.lo = X->il ? X->il[j] : 0.0;
    return v;
}

/* param - beta: the exact integer when the double difference is one (the rule
 * that detected the log case), else the exact double-double difference. The
 * low parts matter: the G-function can amplify a parameter's rounding by ~10^2
 * (MeijerG[{{1,2},{}},{{1/3,1/5},{}},5] moves 7e-15 under the 5.5e-17 that
 * 1 - b loses in double), so the dual's parameters are carried exactly. */
static scdd mg_diff_snap(scdd x, scdd beta, bool* iz) {
    double dr = x.re.hi - beta.re.hi, di = x.im.hi - beta.im.hi;
    if (is_int(dr, di)) { *iz = true; return scdd_from(dr, 0.0); }
    *iz = false;
    scdd d; d.re = sdd_sub(x.re, beta.re); d.im = sdd_sub(x.im, beta.im);
    return d;
}

static scdd mg_one_minus(scdd d) {
    scdd r; r.re = sdd_sub(sdd_from(1.0), d.re); r.im = sdd_neg(d.im); return r;
}

static scdd mg_minus_one(scdd d) { d.re = sdd_add_d(d.re, -1.0); return d; }

static void mg_put_x(double* x, scdd d) {
    x[0] = d.re.hi; x[1] = d.re.lo; x[2] = d.im.hi; x[3] = d.im.lo;
}

static void log_tab_free(SfMgLogTab* t) {
    if (!t) return;
    for (size_t c = 0; c < t->nc; c++) free(t->cl[c].c);
    free(t);
}

/* Tabulate one class with base beta and T members (see the header). */
static bool build_log_class(SfMgLogClass* C, scdd beta, size_t T,
                            const MgParams* A, size_t n, size_t p,
                            const MgParams* B, size_t m, size_t q) {
    double x[4 * 2 * SF_MG_MAXP];
    int sg[2 * SF_MG_MAXP], ex[2 * SF_MG_MAXP];
    MgLinFac lf[2 * SF_MG_MAXP];
    size_t nf = 0;
    /* F(beta + eps) = prod_{j<m} Gamma(D_j - eps) prod_{j<n} Gamma(1 - A_j + eps)
     *               / prod_{j>=m} Gamma(1 - D_j + eps) / prod_{j>=n} Gamma(A_j - eps),
     * with D_j = b_j - beta, A_j = a_j - beta. */
    for (size_t j = 0; j < q; j++, nf++) {
        bool iz;
        scdd D = mg_diff_snap(mg_param(B, j), beta, &iz);
        if (j < m) {
            mg_put_x(x + 4 * nf, D); sg[nf] = -1; ex[nf] = +1;
            lf[nf].c0 = mg_minus_one(D); lf[nf].dir = -1.0; lf[nf].sg = -1.0;
        } else {
            mg_put_x(x + 4 * nf, mg_one_minus(D)); sg[nf] = +1; ex[nf] = -1;
            lf[nf].c0 = mg_one_minus(D); lf[nf].dir = +1.0; lf[nf].sg = +1.0;
        }
        lf[nf].iz = iz; lf[nf].num = false;
    }
    for (size_t j = 0; j < p; j++, nf++) {
        bool iz;
        scdd D = mg_diff_snap(mg_param(A, j), beta, &iz);
        if (j < n) {
            /* Gamma(1 - A_j + s) would have a pole on the class's poles: the
             * contour cannot separate them (an inconsistent parameter set). */
            if (iz && D.re.hi >= 1.0) return false;
            mg_put_x(x + 4 * nf, mg_one_minus(D)); sg[nf] = +1; ex[nf] = +1;
            lf[nf].c0 = mg_one_minus(D); lf[nf].dir = +1.0; lf[nf].sg = +1.0;
        } else {
            mg_put_x(x + 4 * nf, D); sg[nf] = -1; ex[nf] = -1;
            lf[nf].c0 = mg_minus_one(D); lf[nf].dir = -1.0; lf[nf].sg = -1.0;
        }
        lf[nf].iz = iz; lf[nf].num = true;
    }

    double f0[4 * SF_MG_MAXP];
    long v;
    if (!flint_mg_laurent(nf, x, sg, ex, T, &v, f0)) return false;
    scdd f[SF_MG_MAXP];
    for (size_t i = 0; i < T; i++) {
        f[i].re.hi = f0[4 * i];     f[i].re.lo = f0[4 * i + 1];
        f[i].im.hi = f0[4 * i + 2]; f[i].im.lo = f0[4 * i + 3];
    }
    C->br = beta.re.hi + beta.re.lo; C->bi = beta.im.hi + beta.im.lo; C->T = T;
    C->brl = beta.re.lo - (C->br - beta.re.hi);
    C->bil = beta.im.lo - (C->bi - beta.im.hi);
    C->c = calloc((size_t)SF_MG_LOG_KMAX * T * 4, sizeof(double));
    if (!C->c) return false;

    double fact = 1.0;                       /* j!, exact for j < 18 */
    double ifact[SF_MG_MAXP];
    for (size_t j = 0; j < T; j++) { if (j) fact *= (double)j; ifact[j] = fact; }

    size_t K = 0;
    for (size_t k = 0; k < SF_MG_LOG_KMAX; k++) {
        if (-v > (long)T) return false;      /* pole order beyond the class: inconsistent */
        /* Residue row: c[k][j] = -f_{-1-j} / j!, f_{e} at index e - v. */
        double* row = C->c + 4 * k * T;
        bool tiny = true;
        for (size_t j = 0; j < T; j++) {
            long idx = -1 - (long)j - v;
            if (idx < 0 || idx >= (long)T) continue;
            scdd cc;
            cc.re = sdd_neg(sdd_div_d(f[idx].re, ifact[j]));
            cc.im = sdd_neg(sdd_div_d(f[idx].im, ifact[j]));
            row[4 * j] = cc.re.hi; row[4 * j + 1] = cc.re.lo;
            row[4 * j + 2] = cc.im.hi; row[4 * j + 3] = cc.im.lo;
        }
        K = k + 1;
        for (size_t i = 0; i < T; i++) {
            if (!isfinite(f[i].re.hi) || !isfinite(f[i].im.hi)) return false;
            if (fabs(f[i].re.hi) > 1e-280 || fabs(f[i].im.hi) > 1e-280) tiny = false;
        }
        if (tiny) break;                     /* every later row underflows too */
        /* f <- f * R(beta + k + eps). */
        for (size_t i = 0; i < nf; i++) {
            scdd c = lf[i].c0;
            c.re = sdd_add_d(c.re, lf[i].dir * (double)k);
            if (lf[i].iz && c.re.hi == 0.0) {
                /* (sg eps)^{+-1}: the pole order moves, the coefficients only flip sign. */
                v += lf[i].num ? 1 : -1;
                if (lf[i].sg < 0.0)
                    for (size_t t = 0; t < T; t++) { f[t].re = sdd_neg(f[t].re); f[t].im = sdd_neg(f[t].im); }
                continue;
            }
            if (lf[i].num) {
                for (size_t t = T; t-- > 1;)
                    f[t] = scdd_add(scdd_mul(c, f[t]), scdd_mul_d(f[t - 1], lf[i].sg));
                f[0] = scdd_mul(c, f[0]);
            } else {
                scdd ic = scdd_inv(c);
                f[0] = scdd_mul(f[0], ic);
                for (size_t t = 1; t < T; t++)
                    f[t] = scdd_mul(scdd_add(f[t], scdd_mul_d(f[t - 1], -lf[i].sg)), ic);
            }
        }
    }
    C->K = K;
    return true;
}

/* Partition b_1..b_m into integer-spaced classes and tabulate each. NULL when
 * a class cannot be tabulated (no FLINT, an inconsistent set, overflow): the
 * series then declines, as it did before the table existed. */
static SfMgLogTab* build_log_table(const MgParams* A, size_t n, size_t p,
                                   const MgParams* B, size_t m, size_t q) {
    const double *Br = B->r, *Bi = B->i;
    SfMgLogTab* t = calloc(1, sizeof *t);
    if (!t) return NULL;
    int cls[SF_MG_MAXP];
    for (size_t j = 0; j < m; j++) cls[j] = -1;
    for (size_t h = 0; h < m; h++) {
        if (cls[h] >= 0) continue;
        int c = (int)t->nc;
        size_t T = 0, base = h;
        double lo = 0.0;
        for (size_t j = h; j < m; j++) {
            if (cls[j] >= 0 || !is_int(Br[j] - Br[h], Bi[j] - Bi[h])) continue;
            cls[j] = c; T++;
            if (Br[j] - Br[h] < lo) { lo = Br[j] - Br[h]; base = j; }
        }
        scdd beta = mg_param(B, base);
        double br = Br[base], bi = Bi[base];
        for (size_t j = h; j < m; j++)        /* integer offsets >= 0 from the base */
            if (cls[j] == c && (!is_int(Br[j] - br, Bi[j] - bi) || Br[j] - br < 0.0)) {
                log_tab_free(t); return NULL;
            }
        t->nc++;
        if (!build_log_class(&t->cl[c], beta, T, A, n, p, B, m, q)) {
            log_tab_free(t); return NULL;
        }
    }
    return t;
}

void sf_mg_plan_free(SfMgPlan* P) {
    if (!P) return;
    log_tab_free(P->zs.lt); P->zs.lt = NULL;
    log_tab_free(P->ds.lt); P->ds.lt = NULL;
    log_tab_free(P->zs.slt); P->zs.slt = NULL; P->zs.slt_state = 0;
    log_tab_free(P->ds.slt); P->ds.slt = NULL; P->ds.slt_state = 0;
    free(P->zs.ldr); P->zs.ldr = NULL; P->zs.ldr_n = 0;
    free(P->ds.ldr); P->ds.ldr = NULL; P->ds.ldr_n = 0;
}

/* Record S's own G parameters (lo: the low parts of a dual's 1 - x, or NULL). */
static void series_params(SfMgSeries* S, const double* Ar, const double* Ai,
                          const double* Arl, size_t n, size_t p,
                          const double* Br, const double* Bi, const double* Brl,
                          size_t m, size_t q) {
    S->gn = n; S->gp = p; S->gm = m; S->gq = q;
    S->has_lo = (Arl != NULL);
    for (size_t j = 0; j < p; j++) {
        S->Ar[j] = Ar[j]; S->Ai[j] = Ai[j]; S->Arl[j] = Arl ? Arl[j] : 0.0;
    }
    for (size_t j = 0; j < q; j++) {
        S->Br[j] = Br[j]; S->Bi[j] = Bi[j]; S->Brl[j] = Brl ? Brl[j] : 0.0;
    }
}

bool sf_mg_plan(const double* ar, const double* ai, size_t n, size_t p,
                const double* br, const double* bi, size_t m, size_t q,
                double r, SfMgPlan* P) {
    memset(P, 0, sizeof *P);
    if (p > SF_MG_MAXP || q > SF_MG_MAXP || n > p || m > q) return false;
    if (!isfinite(r) || r == 0.0) return false;
    P->n = n; P->p = p; P->m = m; P->q = q; P->r = r;
    P->real_params = true;
    for (size_t j = 0; j < p; j++) {
        P->ar[j] = ar[j]; P->ai[j] = ai ? ai[j] : 0.0;
        if (!isfinite(P->ar[j]) || !isfinite(P->ai[j])) return false;
        if (P->ai[j] != 0.0) P->real_params = false;
    }
    for (size_t j = 0; j < q; j++) {
        P->br[j] = br[j]; P->bi[j] = bi ? bi[j] : 0.0;
        if (!isfinite(P->br[j]) || !isfinite(P->bi[j])) return false;
        if (P->bi[j] != 0.0) P->real_params = false;
    }
    if (p <= q) {
        if (!build_series(&P->zs, P->ar, P->ai, n, p, P->br, P->bi, m, q))
            P->zs.valid = false;
        series_params(&P->zs, P->ar, P->ai, NULL, n, p, P->br, P->bi, NULL, m, q);
        build_shape(&P->zs);
#ifdef MG_HAVE_LD
        build_ld(&P->zs);
#endif
        if (P->zs.valid && P->zs.log_case) {
            MgParams A = { P->ar, P->ai, NULL, NULL }, B = { P->br, P->bi, NULL, NULL };
            P->zs.lt = build_log_table(&A, n, p, &B, m, q);
        }
    }
    if (p >= q) {
        /* Dual: G^{n,m}_{q,p}(1 - b; 1 - a; 1/w). */
        double Ar[SF_MG_MAXP], Ai[SF_MG_MAXP], Br[SF_MG_MAXP], Bi[SF_MG_MAXP];
        for (size_t j = 0; j < q; j++) { Ar[j] = 1.0 - P->br[j]; Ai[j] = -P->bi[j]; }
        for (size_t j = 0; j < p; j++) { Br[j] = 1.0 - P->ar[j]; Bi[j] = -P->ai[j]; }
        /* 1 - x exactly: the rounded double plus what it lost. */
        double Arl[SF_MG_MAXP], Brl[SF_MG_MAXP];
        for (size_t j = 0; j < q; j++) Arl[j] = sdd_two_sum(1.0, -P->br[j]).lo;
        for (size_t j = 0; j < p; j++) Brl[j] = sdd_two_sum(1.0, -P->ar[j]).lo;
        if (!build_series(&P->ds, Ar, Ai, m, q, Br, Bi, n, p)) P->ds.valid = false;
        series_params(&P->ds, Ar, Ai, Arl, m, q, Br, Bi, Brl, n, p);
        build_shape(&P->ds);
#ifdef MG_HAVE_LD
        build_ld(&P->ds);
#endif
        if (P->ds.valid && P->ds.log_case) {
            MgParams A = { Ar, Ai, Arl, NULL }, B = { Br, Bi, Brl, NULL };
            P->ds.lt = build_log_table(&A, m, q, &B, n, p);
        }
    }
    P->ok = true;
    return true;
}

/* ------------------------------------------------------------------ */
/*  Evaluation                                                         */
/* ------------------------------------------------------------------ */

/* One expansion's point: the series variable v (w, or 1/w for the dual) and
 * its log on the sheet that log z / r names. For r == 1, v is z itself (or 1/z
 * by one division), not exp(log z): the round trip costs ulps, and on the real
 * axis it leaves an imaginary part that the terms then multiply. For r != 1 a
 * log that is a multiple k of pi to rounding is snapped, so v = +-|v| exactly
 * (the singular point x = 1 is then met exactly, and integer powers stay real). */
typedef struct {
    double vr, vi;      /* v */
    double lr, li;      /* log v */
    double zr, zi, r;   /* the caller's z and root (for the double-double log) */
    double sl;          /* +1: v = w, -1: v = 1/w */
    long   k;           /* li = k pi exactly (v real), or MG_NOSNAP */
} MgPt;

#define MG_NOSNAP LONG_MIN

static void mk_pt(MgPt* X, const SfMgPlan* P, double sl, double zr, double zi,
                  double lr, double li) {
    X->sl = sl; X->zr = zr; X->zi = zi; X->r = P->r;
    X->lr = sl * lr; X->li = sl * li;
    X->k = MG_NOSNAP;
    if (P->r == 1.0) {
        if (sl > 0.0) { X->vr = zr; X->vi = zi; }
        else c_div(1.0, 0.0, zr, zi, &X->vr, &X->vi);
        if (zi == 0.0) { X->vi = 0.0; X->k = (zr > 0.0) ? 0 : (sl > 0.0 ? 1 : -1); }
        return;
    }
    double kk = nearbyint(X->li / M_PI);
    if (X->li == 0.0 || (kk != 0.0 && fabs(kk) < 1.0e9 &&
                         fabs(X->li - kk * M_PI) <= 8.0 * DBL_EPSILON * fabs(X->li))) {
        double a = exp(X->lr);
        X->k = (long)kk;
        X->vr = (fmod(kk, 2.0) == 0.0) ? a : -a;
        X->vi = 0.0;
        return;
    }
    c_exp(X->lr, X->li, &X->vr, &X->vi);
}

/* pFq(u; l; x) for one term, real lane. om (when has_om): 1 - x, computed
 * from z without the rounding of x itself; near the singular point x = 1 a 2F1
 * term is then read through Pfaff's transformation
 *   2F1(a, b; c; x) = (1 - x)^{-a} 2F1(a, c - b; c; x / (x - 1)),
 * whose argument -x / (1 - x) carries only an ulp or two, where the kernel's own
 * 1 - x (rounded x) would be multiplied by 2F1's condition number there, which
 * grows like 1 / |1 - x| (MeijerG[{{1/2},{1}},{{0},{1/3}},1.001] lost 20 ulp). */
/* 1F0(u;;1) = (1 - 1)^{-u}: 0 for Re u < 0, 1 for u = 0, a pole otherwise --
 * the value of G at its singular point when the excess makes it finite
 * (MeijerG[{{3/2},{}},{{0},{}},-1.] = Gamma(-1/2) 0^{1/2} = 0). */
static bool pfq10_at_one(double ur, double ui, double* F) {
    if (ur < 0.0) { *F = 0.0; return true; }
    if (ur == 0.0 && ui == 0.0) { *F = 1.0; return true; }
    return false;
}

static bool term_pfq_r(const SfMgSeries* S, size_t h, double x, bool has_om, double om,
                       double* F) {
    if (S->pu == 0 && S->ql == 0) { *F = exp(x); return isfinite(*F); }
    if (S->pu == 1 && S->ql == 0) {
        if (x == 1.0) return pfq10_at_one(S->ur[h][0], S->ui[h][0], F);
        if (!(x < 1.0)) return false;
        *F = pow(1.0 - x, -S->ur[h][0]);
        return isfinite(*F);
    }
    if (has_om && S->pu == 2 && S->ql == 1 && om > 0.0) {
        double a = S->ur[h][0], u[2] = { a, S->lr[h][0] - S->ur[h][1] }, l[1] = { S->lr[h][0] };
        double G;
        if (!sf_machine_pfq(u, 2, l, 1, -x / om, &G)) return false;
        *F = pow(om, -a) * G;
        return isfinite(*F);
    }
    return sf_machine_pfq(S->ur[h], S->pu, S->lr[h], S->ql, x, F);
}

/* pFq(u; l; x) for one term, complex lane. */
static bool term_pfq_c(const SfMgSeries* S, size_t h, double xr, double xi,
                       bool has_om, double omr, double omi, double* Fr, double* Fi) {
    if (S->pu == 0 && S->ql == 0) { c_exp(xr, xi, Fr, Fi); return isfinite(*Fr) && isfinite(*Fi); }
    if (has_om && S->pu == 2 && S->ql == 1) {          /* Pfaff, as in term_pfq_r */
        double ur[2] = { S->ur[h][0], S->lr[h][0] - S->ur[h][1] };
        double ui[2] = { S->ui[h][0], S->li[h][0] - S->ui[h][1] };
        double yr, yi, Gr, Gi, lr, li, er, ei, pr, pi;
        c_div(-xr, -xi, omr, omi, &yr, &yi);
        if (!sf_machine_pfq_c(ur, ui, 2, S->lr[h], S->li[h], 1, yr, yi, &Gr, &Gi)) return false;
        c_log(omr, omi, &lr, &li);
        c_mul(-ur[0], -ui[0], lr, li, &er, &ei);
        c_exp(er, ei, &pr, &pi);
        c_mul(pr, pi, Gr, Gi, Fr, Fi);
        return isfinite(*Fr) && isfinite(*Fi);
    }
    if (S->pu == 1 && S->ql == 0) {
        /* 1F0(u;;x) = (1 - x)^(-u), principal branch: the closed form is valid
         * on the whole plane bar the cut, so |x| = 1 needs no series. */
        if (xr == 1.0 && xi == 0.0) {
            *Fi = 0.0;
            return pfq10_at_one(S->ur[h][0], S->ui[h][0], Fr);
        }
        double lr, li, er, ei;
        c_log(1.0 - xr, -xi, &lr, &li);
        c_mul(-S->ur[h][0], -S->ui[h][0], lr, li, &er, &ei);
        c_exp(er, ei, Fr, Fi);
        return isfinite(*Fr) && isfinite(*Fi);
    }
    return sf_machine_pfq_c(S->ur[h], S->ui[h], S->pu, S->lr[h], S->li[h], S->ql,
                            xr, xi, Fr, Fi);
}

/* Is every live term's power v^{b_h} real at log v = i k pi + log|v|, i.e.
 * k b_h an (exactly representable) integer? */
static bool powers_real(const SfMgSeries* S, long k) {
    for (size_t h = 0; h < S->nt; h++) {
        if (S->cr[h] == 0.0 && S->ci[h] == 0.0) continue;
        double e = (double)k * S->er[h];
        if (S->ei[h] != 0.0 || e != nearbyint(e) || fabs(e) > 9.0e15) return false;
    }
    return true;
}

/* The Slater sum of one expansion, in double. lane 0: complex; 1: real (v > 0
 * on the principal sheet); 2: real v on another multiple of pi with every live
 * power real (powers_real), so v^e = |v|^e (-1)^{k e}. *lost: the
 * measured cancellation between the terms, in bits. */
static bool eval_series(const SfMgSeries* S, const MgPt* X, int lane,
                        double* rr, double* ri, double* lost) {
    if (!S->valid || S->log_case) return false;
    *lost = 0.0;
    if (S->nt == 0) { *rr = 0.0; *ri = 0.0; return true; }
    double xr = S->sgn * X->vr, xi = S->sgn * X->vi;
    /* 1 - x from z itself (r = 1): 1 - sgn z, or (z - sgn) / z for the dual --
     * exact differences where x is near 1 (see term_pfq_r) */
    bool has_om = false;
    double omr = 0.0, omi = 0.0;
    if (S->pu == 2 && S->ql == 1 && X->r == 1.0) {
        if (X->sl > 0.0) { omr = 1.0 - S->sgn * X->zr; omi = -S->sgn * X->zi; }
        else c_div(X->zr - S->sgn, X->zi, X->zr, X->zi, &omr, &omi);
        has_om = c_abs(omr, omi) < 0.5 && c_abs(xr, xi) <= 1.0;
    }
    double sr = 0.0, si = 0.0, maxabs = 0.0;
    for (size_t h = 0; h < S->nt; h++) {
        if (S->cr[h] == 0.0 && S->ci[h] == 0.0) continue;
        double tr, ti;
        if (lane) {
            double F;
            if (!term_pfq_r(S, h, xr, has_om && omi == 0.0, omr, &F)) return false;
            double pw = pow(fabs(X->vr), S->er[h]);      /* |v|^e */
            /* e^{i k pi e} = (-1)^{k e}, k e an integer (powers_real) */
            if (lane == 2 && fmod((double)X->k * S->er[h], 2.0) != 0.0) pw = -pw;
            tr = S->cr[h] * pw * F;
            for (int k = 0; k < S->kx[h]; k++) tr *= xr;
            ti = 0.0;
        } else {
            double Fr, Fi, er, ei, pr, pi;
            if (!term_pfq_c(S, h, xr, xi, has_om, omr, omi, &Fr, &Fi)) return false;
            c_mul(S->er[h], S->ei[h], X->lr, X->li, &er, &ei);
            c_exp(er, ei, &pr, &pi);
            c_mul(S->cr[h], S->ci[h], pr, pi, &tr, &ti);
            c_mul(tr, ti, Fr, Fi, &tr, &ti);
            for (int k = 0; k < S->kx[h]; k++) c_mul(tr, ti, xr, xi, &tr, &ti);
        }
        if (!isfinite(tr) || !isfinite(ti)) return false;
        double a = c_abs(tr, ti);
        if (a > maxabs) maxabs = a;
        sr += tr; si += ti;
    }
    double s = c_abs(sr, si);
    if (maxabs > 0.0) {
        if (s == 0.0) return false;                     /* total cancellation */
        *lost = log2(maxabs / s);
    }
    *rr = sr; *ri = si;
    return true;
}

/* ---- the closed forms ------------------------------------------------------ */

/* S's closed form (S->shape) at X. The kernels take their own principal log of
 * their argument, so log v must lie on the principal sheet of that argument --
 * (-pi, pi] for U and the 2F1 forms, (-2 pi, 2 pi] for K (whose argument is
 * sqrt v); a point past it is reflected (real parameters: G(conj v) =
 * conj G(v)) when that brings it back, else declined. On the negative axis the
 * 2F1 in 1 - v is read from below (zi = -0), which is where 1 - v lies for arg v
 * = +pi; the n = 1 form's -1/v would lie above, so that one point declines. */
static bool eval_shape(const SfMgSeries* S, const MgPt* X, bool real_lane,
                       double* rr, double* ri, bool* is_c) {
    double vr = X->vr, vi = X->vi, lr = X->lr, li = X->li;
    const double pref = S->sh_pref, e = S->sh_e;
    bool conj = false;
    double Fr = 0.0, Fi = 0.0;
    if (real_lane) {
        double F;
        switch (S->shape) {
            case SF_MG_SHAPE_U:
                if (!sf_machine_hyperu(S->sh_u, S->sh_v, vr, &F)) return false;
                break;
            case SF_MG_SHAPE_K:
                if (!sf_bessel_k_r(S->sh_u, 2.0 * sqrt(vr), &F)) return false;
                break;
            case SF_MG_SHAPE_22N0: {
                if (!(vr <= 1.0)) return false;
                double y = 1.0 - vr, g;
                if (!sf_machine_hyper2f1(S->sh_u, S->sh_v, S->sh_c, y, &F)) return false;
                if (y == 0.0) {
                    if (S->sh_s1 < 0.0) return false;
                    g = (S->sh_s1 == 0.0) ? 1.0 : 0.0;
                } else g = pow(y, S->sh_s1);
                F *= g;
                break;
            }
            case SF_MG_SHAPE_22N2:
                if (!sf_machine_hyper2f1(S->sh_u, S->sh_v, S->sh_c, 1.0 - vr, &F)) return false;
                break;
            case SF_MG_SHAPE_22N1:
                if (!sf_machine_hyper2f1(S->sh_u, S->sh_v, S->sh_c, -1.0 / vr, &F)) return false;
                break;
            default: return false;
        }
        *rr = pref * pow(vr, e) * F;
        *ri = 0.0;
        *is_c = false;
        return isfinite(*rr);
    }
    double lim = (S->shape == SF_MG_SHAPE_K) ? 2.0 * M_PI : M_PI;
    if (!(li > -lim && li <= lim)) {
        if (!(-li > -lim && -li <= lim)) return false;
        conj = true; li = -li; vi = -vi;
    }
    if (vi == 0.0) vi = 0.0;                           /* -0 -> +0: arg v = +pi */
    switch (S->shape) {
        case SF_MG_SHAPE_U:
            if (!sf_machine_hyperu_c(S->sh_u, S->sh_v, vr, vi, &Fr, &Fi)) return false;
            break;
        case SF_MG_SHAPE_K: {
            double yr, yi;
            c_exp(0.5 * lr, 0.5 * li, &yr, &yi);
            yr *= 2.0; yi *= 2.0;
            if (li == 2.0 * M_PI) yi = 0.0;            /* arg y = +pi exactly */
            if (!sf_bessel_k_c(S->sh_u, yr, yi, &Fr, &Fi)) return false;
            break;
        }
        case SF_MG_SHAPE_22N0: {
            if (!(lr <= 0.0)) return false;
            double yr = 1.0 - vr, yi = -vi, gl, ga, gr, gi;
            if (yr == 0.0 && yi == 0.0) return false;
            if (!sf_machine_hyper2f1_c(S->sh_u, 0.0, S->sh_v, 0.0, S->sh_c, 0.0,
                                       yr, yi, &Fr, &Fi)) return false;
            c_log(yr, yi, &gl, &ga);
            c_exp(S->sh_s1 * gl, S->sh_s1 * ga, &gr, &gi);
            c_mul(Fr, Fi, gr, gi, &Fr, &Fi);
            break;
        }
        case SF_MG_SHAPE_22N2:
            if (!sf_machine_hyper2f1_c(S->sh_u, 0.0, S->sh_v, 0.0, S->sh_c, 0.0,
                                       1.0 - vr, -vi, &Fr, &Fi)) return false;
            break;
        case SF_MG_SHAPE_22N1: {
            if (!(li < M_PI)) return false;
            double yr, yi;
            c_div(-1.0, 0.0, vr, vi, &yr, &yi);
            if (!sf_machine_hyper2f1_c(S->sh_u, 0.0, S->sh_v, 0.0, S->sh_c, 0.0,
                                       yr, yi, &Fr, &Fi)) return false;
            break;
        }
        default: return false;
    }
    double pr, pi, tr, ti;
    c_exp(e * lr, e * li, &pr, &pi);
    c_mul(pr * pref, pi * pref, Fr, Fi, &tr, &ti);
    if (!isfinite(tr) || !isfinite(ti)) return false;
    *rr = tr; *ri = conj ? -ti : ti;
    *is_c = true;
    return true;
}

/* ---- the residue series, per point ------------------------------------------ */

/* Termination: stop after three consecutive terms below tol times the largest
 * (the series is entire for p < q, geometric for p == q, so once past the peak
 * the terms only shrink); 2^-60 for the double sum, 2^-112 for the dd one. */
#define MG_LOG_TOL_D  8.673617379884035e-19
#define MG_LOG_TOL_DD 1.925929944387236e-34

/* Each class sum V = sum_j (sum_k c[k][j] w^k) L^j, with its term mass
 * M = sum_k |w|^k sum_j |c[k][j]| |L|^j (the cancellation measure). The
 * magnitudes are scanned first for the truncation point (three consecutive
 * terms below 2^-60 of the largest), then each polynomial in w is summed by
 * Horner, whose rounding does not grow with the power as a running w^k does
 * (MeijerG[{{1/2,1/2},{}},{{0,0},{}},0.5+0.5 I]: 6 -> 1 ulp). Returns false
 * when the table ends before the terms do. */
static bool lc_scan_d(const SfMgLogClass* C, double aw, double aL, size_t* K, double* M) {
    size_t T = C->T;
    double lp[SF_MG_MAXP];
    for (size_t j = 0; j < T; j++) lp[j] = j ? lp[j - 1] * aL : 1.0;
    double pm = 1.0, mass = 0.0, amax = 0.0;
    int small = 0;
    const double* c = C->c;
    for (size_t k = 0; k < C->K; k++, c += 4 * T) {
        double a = 0.0;
        for (size_t j = 0; j < T; j++) a += (fabs(c[4 * j]) + fabs(c[4 * j + 2])) * lp[j];
        a *= pm;
        mass += a;
        if (a > amax) amax = a;
        if (amax > 0.0 && a <= MG_LOG_TOL_D * amax) {
            if (++small >= 3) { *K = k + 1; *M = mass; return isfinite(mass); }
        } else small = 0;
        pm *= aw;
    }
    if (amax > 0.0) return false;
    *K = C->K; *M = mass;
    return true;
}

static bool lc_real_d(const SfMgLogClass* C, double w, double L, double* V, double* M) {
    size_t T = C->T, K;
    if (!lc_scan_d(C, fabs(w), fabs(L), &K, M)) return false;
    double v = 0.0;
    for (size_t j = T; j-- > 0;) {
        double Sj = 0.0;
        for (size_t k = K; k-- > 0;) Sj = Sj * w + C->c[4 * (k * T + j)];
        v = (j == T - 1) ? Sj : v * L + Sj;
    }
    *V = v;
    return isfinite(v);
}

static bool lc_cplx_d(const SfMgLogClass* C, double wr, double wi, double Lr, double Li,
                      double* Vr, double* Vi, double* M) {
    size_t T = C->T, K;
    if (!lc_scan_d(C, c_abs(wr, wi), c_abs(Lr, Li), &K, M)) return false;
    double vr = 0.0, vi = 0.0;
    for (size_t j = T; j-- > 0;) {
        double sr = 0.0, si = 0.0;
        for (size_t k = K; k-- > 0;) {
            const double* cc = C->c + 4 * (k * T + j);
            c_mul(sr, si, wr, wi, &sr, &si);
            sr += cc[0]; si += cc[2];
        }
        if (j == T - 1) { vr = sr; vi = si; }
        else { c_mul(vr, vi, Lr, Li, &vr, &vi); vr += sr; vi += si; }
    }
    *Vr = vr; *Vi = vi;
    return isfinite(vr) && isfinite(vi);
}

/* The class sum in double-double (value kept in double-double). */
static bool lc_real_dd(const SfMgLogClass* C, sdd w, sdd L, sdd* V, double* M) {
    size_t T = C->T;
    sdd S[SF_MG_MAXP];
    double lp[SF_MG_MAXP];
    for (size_t j = 0; j < T; j++) { S[j] = sdd_from(0.0); lp[j] = j ? lp[j - 1] * fabs(L.hi) : 1.0; }
    sdd wk = sdd_from(1.0);
    double mass = 0.0, amax = 0.0;
    int small = 0;
    bool conv = false;
    const double* c = C->c;
    for (size_t k = 0; k < C->K; k++, c += 4 * T) {
        double a = 0.0;
        for (size_t j = 0; j < T; j++) {
            sdd cj = { c[4 * j], c[4 * j + 1] };
            S[j] = sdd_add(S[j], sdd_mul(cj, wk));
            a += fabs(cj.hi) * lp[j];
        }
        a *= fabs(wk.hi);
        mass += a;
        if (a > amax) amax = a;
        if (amax > 0.0 && a <= MG_LOG_TOL_DD * amax) { if (++small >= 3) { conv = true; break; } }
        else small = 0;
        wk = sdd_mul(wk, w);
    }
    if (!conv && amax > 0.0) return false;
    sdd v = S[T - 1];
    for (size_t j = T - 1; j-- > 0;) v = sdd_add(sdd_mul(v, L), S[j]);
    *V = v; *M = mass;
    return isfinite(v.hi) && isfinite(mass);
}

static bool lc_cplx_dd(const SfMgLogClass* C, scdd w, scdd L, scdd* V, double* M) {
    size_t T = C->T;
    scdd S[SF_MG_MAXP];
    double lp[SF_MG_MAXP];
    double aL = c_abs(L.re.hi, L.im.hi), aw = c_abs(w.re.hi, w.im.hi);
    for (size_t j = 0; j < T; j++) { S[j] = scdd_from(0.0, 0.0); lp[j] = j ? lp[j - 1] * aL : 1.0; }
    scdd wk = scdd_from(1.0, 0.0);
    double pm = 1.0, mass = 0.0, amax = 0.0;
    int small = 0;
    bool conv = false;
    const double* c = C->c;
    for (size_t k = 0; k < C->K; k++, c += 4 * T) {
        double a = 0.0;
        for (size_t j = 0; j < T; j++) {
            scdd cj; cj.re.hi = c[4 * j]; cj.re.lo = c[4 * j + 1];
            cj.im.hi = c[4 * j + 2]; cj.im.lo = c[4 * j + 3];
            S[j] = scdd_add(S[j], scdd_mul(cj, wk));
            a += (fabs(cj.re.hi) + fabs(cj.im.hi)) * lp[j];
        }
        a *= pm;
        mass += a;
        if (a > amax) amax = a;
        if (amax > 0.0 && a <= MG_LOG_TOL_DD * amax) { if (++small >= 3) { conv = true; break; } }
        else small = 0;
        wk = scdd_mul(wk, w);
        pm *= aw;
    }
    if (!conv && amax > 0.0) return false;
    scdd v = S[T - 1];
    for (size_t j = T - 1; j-- > 0;) v = scdd_add(scdd_mul(v, L), S[j]);
    *V = v; *M = mass;
    return isfinite(v.re.hi) && isfinite(v.im.hi) && isfinite(mass);
}

/* e^a, ln a, sin/cos and the complex exp / log in double-double, tuned for the
 * re-sum's few calls per point. sf_dd.h's versions divide by n in every Taylor
 * step (a double-double division each) and square ten times; here every series
 * runs on the double-double 1/k! below by Horner, with no division:
 *   e^a = 2^k (1 + s)^(2^8), s = expm1(r 2^-8) to degree 10
 *         ((2^-8 ln2/2)^11 / 11! < 2^-110), eight squarings s <- s (s + 2);
 *   ln a: one Newton step on log(a.hi);
 *   sin/cos: reduction by pi/2, Taylor to degree 27/26 on |r| <= pi/4
 *         ((pi/4)^28 / 28! < 2^-110).
 * Same accuracy, 1.6-2.5x faster. */
static const sdd MG_IF[28] = {   /* 1/k!, k = 0..27 */
    { 1.0, 0.0 },
    { 1.0, 0.0 },
    { 0.5, 0.0 },
    { 0.16666666666666666, 9.25185853854297e-18 },
    { 0.041666666666666664, 2.3129646346357427e-18 },
    { 0.008333333333333333, 1.1564823173178714e-19 },
    { 0.001388888888888889, -5.300543954373577e-20 },
    { 0.0001984126984126984, 1.7209558293420705e-22 },
    { 2.48015873015873e-05, 2.1511947866775882e-23 },
    { 2.7557319223985893e-06, -1.858393274046472e-22 },
    { 2.755731922398589e-07, 2.3767714622250297e-23 },
    { 2.505210838544172e-08, -1.448814070935912e-24 },
    { 2.08767569878681e-09, -1.20734505911326e-25 },
    { 1.6059043836821613e-10, 1.2585294588752098e-26 },
    { 1.1470745597729725e-11, 2.0655512752830745e-28 },
    { 7.647163731819816e-13, 7.03872877733453e-30 },
    { 4.779477332387385e-14, 4.399205485834081e-31 },
    { 2.8114572543455206e-15, 1.6508842730861433e-31 },
    { 1.5619206968586225e-16, 1.1910679660273754e-32 },
    { 8.22063524662433e-18, 2.2141894119604265e-34 },
    { 4.110317623312165e-19, 1.4412973378659527e-36 },
    { 1.9572941063391263e-20, -1.3643503830087908e-36 },
    { 8.896791392450574e-22, -7.911402614872376e-38 },
    { 3.868170170630684e-23, -8.843177655482344e-40 },
    { 1.6117375710961184e-24, -3.6846573564509766e-41 },
    { 6.446950284384474e-26, -1.9330404233703465e-42 },
    { 2.4795962632247976e-27, -1.2953730964765229e-43 },
    { 9.183689863795546e-29, 1.4303150396787322e-45 },
};

static sdd mg_dd_exp(sdd a) {
    if (a.hi > 709.0)  { sdd r = { INFINITY, 0.0 }; return r; }
    if (a.hi < -708.0) { sdd r = { 0.0, 0.0 }; return r; }
    double k = nearbyint(a.hi / SDD_LN2_HI);
    sdd ln2 = { SDD_LN2_HI, SDD_LN2_LO };
    sdd r = sdd_ldexp(sdd_sub(a, sdd_mul_d(ln2, k)), -8);   /* |r| <= 1.4e-3 */
    sdd t = MG_IF[10];
    for (int n = 9; n >= 2; n--) t = sdd_add(sdd_mul(t, r), MG_IF[n]);
    sdd s = sdd_mul(r, sdd_add_d(sdd_mul(t, r), 1.0));       /* expm1(r) */
    for (int i = 0; i < 8; i++) s = sdd_mul(s, sdd_add_d(s, 2.0));
    return sdd_ldexp(sdd_add_d(s, 1.0), (int)k);
}

static sdd mg_dd_log(sdd a) {                               /* a > 0 */
    double x0 = log(a.hi);
    sdd e = mg_dd_exp(sdd_from(x0));
    return sdd_add_d(sdd_div(sdd_sub(a, e), e), x0);
}

static void mg_dd_sincos(sdd a, sdd* s, sdd* c) {
    double k = nearbyint(a.hi / SDD_PIO2_HI);
    sdd pio2 = { SDD_PIO2_HI, SDD_PIO2_LO };
    sdd r = sdd_sub(a, sdd_mul_d(pio2, k));                 /* |r| <= pi/4 (+ulp) */
    sdd r2 = sdd_mul(r, r);
    /* sin r / r = 1/1! - r^2 (1/3! - r^2 (1/5! - ...)), to 1/27!;
     * cos r     = 1/0! - r^2 (1/2! - r^2 (1/4! - ...)), to 1/26! */
    sdd ts = MG_IF[27], tc = MG_IF[26];
    for (int n = 12; n >= 0; n--) {
        ts = sdd_sub(MG_IF[2 * n + 1], sdd_mul(ts, r2));
        tc = sdd_sub(MG_IF[2 * n], sdd_mul(tc, r2));
    }
    sdd sr = sdd_mul(r, ts), cr = tc;
    long q = (long)fmod(k, 4.0);
    if (q < 0) q += 4;
    switch (q) {
        case 0:  *s = sr;          *c = cr;          break;
        case 1:  *s = cr;          *c = sdd_neg(sr); break;
        case 2:  *s = sdd_neg(sr); *c = sdd_neg(cr); break;
        default: *s = sdd_neg(cr); *c = sr;          break;
    }
}

/* Principal log of the double z, on c_log's branch (zi = 0 reads as +0). */
static scdd mg_scdd_log_d(double zr, double zi) {
    scdd L;
    if (zi == 0.0) {
        L.re = mg_dd_log(sdd_from(fabs(zr)));
        L.im = (zr > 0.0) ? sdd_from(0.0) : (sdd){ SDD_PI_HI, SDD_PI_LO };
        return L;
    }
    sdd m2 = sdd_add(sdd_two_prod(zr, zr), sdd_two_prod(zi, zi));
    L.re = sdd_mul_d(mg_dd_log(m2), 0.5);
    double t0 = atan2(zi, zr);
    sdd s, c;
    mg_dd_sincos(sdd_from(t0), &s, &c);
    sdd u = sdd_add(sdd_mul_d(c, zr), sdd_mul_d(s, zi));
    sdd v = sdd_sub(sdd_mul_d(c, zi), sdd_mul_d(s, zr));
    L.im = sdd_add_d(sdd_div(v, u), t0);
    return L;
}

static scdd mg_scdd_exp(scdd a) {
    sdd m = mg_dd_exp(a.re), s, c;
    mg_dd_sincos(a.im, &s, &c);
    scdd r; r.re = sdd_mul(m, c); r.im = sdd_mul(m, s); return r;
}

/* v and log v of X in double-double (real lane: v > 0). */
static void pt_dd_real(const MgPt* X, sdd* w, sdd* L) {
    sdd l = mg_dd_log(sdd_from(X->zr));
    if (X->r != 1.0) l = sdd_div_d(l, X->r);
    if (X->sl < 0.0) l = sdd_neg(l);
    *L = l;
    if (X->r == 1.0) *w = (X->sl > 0.0) ? sdd_from(X->zr) : sdd_div(sdd_from(1.0), sdd_from(X->zr));
    else *w = mg_dd_exp(l);
}

static void pt_dd_cplx(const MgPt* X, scdd* w, scdd* L) {
    scdd l = mg_scdd_log_d(X->zr, X->zi);
    if (X->r != 1.0) { l.re = sdd_div_d(l.re, X->r); l.im = sdd_div_d(l.im, X->r); }
    if (X->sl < 0.0) { l.re = sdd_neg(l.re); l.im = sdd_neg(l.im); }
    *L = l;
    if (X->r == 1.0) {
        scdd z = scdd_from(X->zr, X->zi);
        *w = (X->sl > 0.0) ? z : scdd_inv(z);
    } else if (X->k != MG_NOSNAP) {
        sdd a = mg_dd_exp(l.re);
        w->re = (X->k & 1) ? sdd_neg(a) : a; w->im = sdd_from(0.0);
    } else {
        *w = mg_scdd_exp(l);
    }
}

/* Truncation of the double-double re-sum: its omitted tail stays below
 * 2^-(53 + this) of the value (eval_table_dd). */
#define MG_DD_GUARD_BITS 8.0

/* Every class of table t summed in double-double and combined in double-double:
 * the series at ~2^-100 relative to its term mass, so up to
 * SF_MG_DD_MAX_LOST_BITS of cancellation -- inside a class or between the
 * classes (the Slater terms) -- still leaves a double-precision answer.
 *
 * Cost is what decides where this path can be used, so:
 *   - each class is truncated where the rest of its terms falls below
 *     2^-(53 + MG_DD_GUARD_BITS) of the VALUE, |s_est| (the caller's double
 *     estimate; 0: unknown, truncate at 2^-112 of the class's largest term).
 *     The term magnitudes come from a scan in double; the value cannot be
 *     bounded from the double pass's own cancellation measure, which sees
 *     only the cancellation between the Slater terms, not the one inside a
 *     term's pFq series (a 2F2 at x = -25);
 *   - G = w^{beta_0} sum_c w^{beta_c - beta_0} V_c: only the RELATIVE powers
 *     take part in the cancellation and need double-double; the common factor
 *     w^{beta_0} multiplies the finished sum and is taken in double;
 *   - Horner runs as two independent chains (even and odd powers). */
/* Initial rows of a lazy class, and the step by which a point that needs
 * more adds them (each row costs ~0.1 us: build only what is summed). */
#define MG_LAZY_ROWS0 16
#define MG_LAZY_STEP 4
static void class_extend(SfMgLogClass* C, size_t want);
static size_t class_rows(const SfMgLogClass* C, bool* more);

/* A class's truncation point: the rows up to the first of three consecutive
 * terms past the peak below bound/8 (the omitted tail is then below the bound:
 * past their peak the terms decay at least geometrically, with ratio |w| <=
 * 0.86 when p = q), or below 2^-112 of the largest term when no bound is
 * given. A lazy class grows as needed. *M: the term mass. False when the table
 * ends first. */
static bool class_scan(const SfMgLogClass* Cc, double aw, double aL, double bound,
                       size_t* K, double* M) {
    SfMgLogClass* C = (SfMgLogClass*)Cc;            /* lazy growth only */
    size_t T = C->T;
    double lp[SF_MG_MAXP];
    for (size_t j = 0; j < T; j++) lp[j] = j ? lp[j - 1] * aL : 1.0;
    double pm = 1.0, mass = 0.0, amax = 0.0;
    int small = 0;
    bool more;
    size_t rows = class_rows(C, &more);
    for (size_t k = 0;; k++) {
        if (k == rows) {
            if (!more) break;
            class_extend(C, rows + MG_LAZY_STEP);
            rows = class_rows(C, &more);
            if (k == rows) break;
        }
        const double* c = C->c + 4 * k * T;
        double a = 0.0;
        for (size_t j = 0; j < T; j++) a += (fabs(c[4 * j]) + fabs(c[4 * j + 2])) * lp[j];
        a *= pm;
        mass += a;
        if (a > amax) amax = a;
        double thr = bound > 0.0 ? 0.125 * bound : MG_LOG_TOL_DD * amax;
        if (amax > 0.0 && a <= thr && a <= 0.0625 * amax) {
            if (++small >= 3) { *K = k + 1; *M = mass; return isfinite(mass); }
        } else small = 0;
        pm *= aw;
    }
    /* a lazy table that is done before its end (a terminating series) ends
     * the sum exactly; any other table ending first declines */
    bool exact_end = false;
    MG_LOCK();
    exact_end = C->lazy && C->done && C->K < SF_MG_LOG_KMAX;
    MG_UNLOCK();
    if (amax > 0.0 && !exact_end) return false;
    *K = rows; *M = mass;
    return isfinite(mass);
}

/* sum_{k<K} c[k][j] w^k by Horner in double-double, split into the even and
 * odd powers (E(w^2) + w O(w^2)): two independent dependency chains, which is
 * what the latency-bound double-double arithmetic needs (~1.7x here). */
static sdd horner_real(const SfMgLogClass* C, size_t K, size_t j, sdd w) {
    size_t T = C->T;
    sdd w2 = sdd_mul(w, w), E = sdd_from(0.0), O = sdd_from(0.0);
    size_t k = K;
    if (k & 1) { k--; const double* cc = C->c + 4 * (k * T + j); E.hi = cc[0]; E.lo = cc[1]; }
    while (k >= 2) {
        k -= 2;
        const double* ce = C->c + 4 * (k * T + j);
        const double* co = C->c + 4 * ((k + 1) * T + j);
        sdd ck = { ce[0], ce[1] }, ck1 = { co[0], co[1] };
        E = sdd_add(sdd_mul(E, w2), ck);
        O = sdd_add(sdd_mul(O, w2), ck1);
    }
    /* K odd: E started with c[K-1] at power (K-1)/2 of w^2, O is one power of
     * w^2 behind it: the even/odd pairing is by absolute index, so it is exact */
    return sdd_add(E, sdd_mul(O, w));
}

static scdd horner_cplx(const SfMgLogClass* C, size_t K, size_t j, scdd w) {
    size_t T = C->T;
    scdd w2 = scdd_mul(w, w), E = scdd_from(0.0, 0.0), O = scdd_from(0.0, 0.0);
    size_t k = K;
    if (k & 1) {
        k--;
        const double* cc = C->c + 4 * (k * T + j);
        E.re.hi = cc[0]; E.re.lo = cc[1]; E.im.hi = cc[2]; E.im.lo = cc[3];
    }
    while (k >= 2) {
        k -= 2;
        const double* ce = C->c + 4 * (k * T + j);
        const double* co = C->c + 4 * ((k + 1) * T + j);
        scdd ck, ck1;
        ck.re.hi = ce[0]; ck.re.lo = ce[1]; ck.im.hi = ce[2]; ck.im.lo = ce[3];
        ck1.re.hi = co[0]; ck1.re.lo = co[1]; ck1.im.hi = co[2]; ck1.im.lo = co[3];
        E = scdd_add(scdd_mul(E, w2), ck);
        O = scdd_add(scdd_mul(O, w2), ck1);
    }
    return scdd_add(E, scdd_mul(O, w));
}

static bool eval_table_dd(const SfMgLogTab* t, const MgPt* X, bool real_lane,
                          double s_est, double* rr, double* ri) {
    const double lim_dd = ldexp(1.0, (int)SF_MG_DD_MAX_LOST_BITS);
    const double rel = ldexp(1.0, -(int)(53.0 + MG_DD_GUARD_BITS));
    double mass = 0.0;
    const SfMgLogClass* C0 = &t->cl[0];
    double bound = (s_est > 0.0) ? rel * s_est / (double)t->nc : 0.0;
    if (real_lane) {
        sdd w, L, s = sdd_from(0.0);
        pt_dd_real(X, &w, &L);
        sdd b0 = { C0->br, C0->brl };
        /* |w^beta0|, to put the bound on the classes' scale */
        double f = pow(fabs(X->vr), C0->br + C0->brl);
        double cb = (f > 0.0 && isfinite(f)) ? bound / f : 0.0;
        for (size_t c = 0; c < t->nc; c++) {
            const SfMgLogClass* C = &t->cl[c];
            size_t K, T = C->T;
            double M;
            sdd bc = { C->br, C->brl };
            sdd d = sdd_sub(bc, b0);
            double dm = pow(fabs(w.hi), d.hi);                /* |w^{beta_c - beta_0}| */
            if (!class_scan(C, fabs(w.hi), fabs(L.hi), (dm > 0.0 && isfinite(dm)) ? cb / dm : 0.0,
                            &K, &M)) return false;
            sdd V = sdd_from(0.0);
            for (size_t j = T; j-- > 0;) {
                sdd Sj = horner_real(C, K, j, w);
                V = (j == T - 1) ? Sj : sdd_add(sdd_mul(V, L), Sj);
            }
            double dpw = 1.0;
            if (d.hi != 0.0 || d.lo != 0.0) {
                sdd pw = mg_dd_exp(sdd_mul(d, L));
                V = sdd_mul(V, pw);
                dpw = pw.hi;
            }
            s = sdd_add(s, V);
            mass += M * dpw;
        }
        double v = s.hi + s.lo;
        if (!isfinite(v) || !isfinite(mass)) return false;
        if (mass > 0.0 && !(mass <= fabs(v) * lim_dd)) return false;
        /* the estimate was the value's magnitude to a few bits; if the sum
         * came out far smaller, truncate again against the sum itself */
        if (bound > 0.0 && fabs(v * f) < 0.25 * s_est)
            return eval_table_dd(t, X, real_lane, fabs(v * f), rr, ri);
        *rr = v * f; *ri = 0.0;
        return isfinite(*rr);
    }
    scdd w, L, s = scdd_from(0.0, 0.0);
    pt_dd_cplx(X, &w, &L);
    scdd b0; b0.re.hi = C0->br; b0.re.lo = C0->brl; b0.im.hi = C0->bi; b0.im.lo = C0->bil;
    double aw = c_abs(w.re.hi, w.im.hi), aL = c_abs(L.re.hi, L.im.hi);
    double er, ei, fr, fi;
    c_mul(C0->br + C0->brl, C0->bi + C0->bil, X->lr, X->li, &er, &ei);
    c_exp(er, ei, &fr, &fi);
    double fa = c_abs(fr, fi);
    double cb = (fa > 0.0 && isfinite(fa)) ? bound / fa : 0.0;
    for (size_t c = 0; c < t->nc; c++) {
        const SfMgLogClass* C = &t->cl[c];
        size_t K, T = C->T;
        double M;
        scdd bc; bc.re.hi = C->br; bc.re.lo = C->brl; bc.im.hi = C->bi; bc.im.lo = C->bil;
        scdd d; d.re = sdd_sub(bc.re, b0.re); d.im = sdd_sub(bc.im, b0.im);
        /* |w^d| = exp(Re(d log w)) */
        double dm = exp(d.re.hi * L.re.hi - d.im.hi * L.im.hi);
        if (!class_scan(C, aw, aL, (dm > 0.0 && isfinite(dm)) ? cb / dm : 0.0, &K, &M))
            return false;
        scdd V = scdd_from(0.0, 0.0);
        for (size_t j = T; j-- > 0;) {
            scdd Sj = horner_cplx(C, K, j, w);
            V = (j == T - 1) ? Sj : scdd_add(scdd_mul(V, L), Sj);
        }
        double dpw = 1.0;
        if (d.re.hi != 0.0 || d.re.lo != 0.0 || d.im.hi != 0.0 || d.im.lo != 0.0) {
            scdd pw = mg_scdd_exp(scdd_mul(d, L));
            V = scdd_mul(V, pw);
            dpw = c_abs(pw.re.hi, pw.im.hi);
        }
        s = scdd_add(s, V);
        mass += M * dpw;
    }
    double vr = s.re.hi + s.re.lo, vi = s.im.hi + s.im.lo;
    if (!isfinite(vr) || !isfinite(vi) || !isfinite(mass)) return false;
    if (mass > 0.0 && !(mass <= c_abs(vr, vi) * lim_dd)) return false;
    double va = c_abs(vr, vi) * fa;
    if (bound > 0.0 && va < 0.25 * s_est)
        return eval_table_dd(t, X, real_lane, va, rr, ri);
    c_mul(vr, vi, fr, fi, rr, ri);
    return isfinite(*rr) && isfinite(*ri);
}

/* The log-case series at X. Each class is summed in double first and re-summed
 * in double-double only when its measured cancellation exceeds
 * SF_MG_LOG_D_LOST_BITS (the double sum's error is ~ 2^lost ulp); the classes
 * are then combined in double, *lost reporting the cancellation between them
 * (the caller re-sums everything in double-double past SF_MG_FAST_LOST_BITS). */
static bool eval_log_series(const SfMgSeries* S, const MgPt* X, bool real_lane,
                            double* rr, double* ri, double* lost) {
    const SfMgLogTab* t = S->lt;
    if (!S->valid || !t) return false;
    const double lim_d = ldexp(1.0, (int)SF_MG_LOG_D_LOST_BITS);
    const double lim_dd = ldexp(1.0, (int)SF_MG_DD_MAX_LOST_BITS);
    double wr = X->vr, wi = real_lane ? 0.0 : X->vi, lr = X->lr, li = real_lane ? 0.0 : X->li;
    bool have_dd = false;
    sdd wd = sdd_from(0.0), Ld = sdd_from(0.0);
    scdd wc = scdd_from(0.0, 0.0), Lc = scdd_from(0.0, 0.0);
    double sr = 0.0, si = 0.0, smass = 0.0;
    *lost = 0.0;
    for (size_t c = 0; c < t->nc; c++) {
        const SfMgLogClass* C = &t->cl[c];
        double Vr = 0.0, Vi = 0.0, M = 0.0;
        bool ok = real_lane ? lc_real_d(C, wr, lr, &Vr, &M)
                            : lc_cplx_d(C, wr, wi, lr, li, &Vr, &Vi, &M);
        /* the table ends before the terms do (|w| ~ 1 for p = q): so it does
         * at double-double's tighter tolerance -- decline at once (the 2F1
         * closed forms or arb take the point) */
        if (!ok) return false;
        if (!(M == 0.0 || M <= c_abs(Vr, Vi) * lim_d)) {
            if (!have_dd) {
                if (real_lane) pt_dd_real(X, &wd, &Ld);
                else pt_dd_cplx(X, &wc, &Lc);
                have_dd = true;
            }
            if (real_lane) {
                sdd V;
                ok = lc_real_dd(C, wd, Ld, &V, &M);
                Vr = V.hi + V.lo; Vi = 0.0;
            } else {
                scdd V;
                ok = lc_cplx_dd(C, wc, Lc, &V, &M);
                Vr = V.re.hi + V.re.lo; Vi = V.im.hi + V.im.lo;
            }
            if (!ok || (M > 0.0 && !(M <= c_abs(Vr, Vi) * lim_dd))) return false;
        }
        /* times w^beta = exp(beta log w) */
        double er, ei, pr, pi, tr, ti;
        c_mul(C->br, C->bi, lr, li, &er, &ei);
        c_exp(er, ei, &pr, &pi);
        c_mul(Vr, Vi, pr, pi, &tr, &ti);
        if (!isfinite(tr) || !isfinite(ti)) return false;
        sr += tr; si += ti;
        smass += c_abs(tr, ti);
    }
    double s = c_abs(sr, si);
    if (smass > 0.0) {
        if (s == 0.0) return false;                     /* total cancellation */
        *lost = log2(smass / s);
    }
    *rr = sr; *ri = real_lane ? 0.0 : si;
    return true;
}

/* The double-double re-sum table of a non-log series: the residue table with
 * one member per class (row 0 is each C_h, computed in arb), built the first
 * time a point needs it. Plans are shared between threads, so the build runs
 * unlocked and is published under the memo lock (a thread that loses the race
 * frees its copy); the lock is never held across the arb work. */
static const SfMgLogTab* build_log_table_S(const SfMgSeries* S);

static const SfMgLogTab* series_slt(const SfMgSeries* S);

/* The last-resort budget of the double Slater sum where no re-sum exists (a
 * build without FLINT has neither the table nor the arb fallback). */
#ifdef USE_FLINT
#define MG_LAST_LOST_BITS SF_MG_FAST_LOST_BITS
#else
#define MG_LAST_LOST_BITS 6.0
#endif

#define MG_U_EARLY_LOG 3.4011973816621555  /* log 30 */
#define MG_TABLE_LOG_V (-0.15082288973458366) /* log 0.86 */

static bool eval_expansion_sum(const SfMgPlan* P, const SfMgSeries* S, const MgPt* X,
                               bool real_lane, double* rr, double* ri, bool* is_c);

/* ---- the extended-precision Slater sum (x87 long double) ------------------

 * Where long double carries a 64-bit mantissa (x86: LDBL_MANT_DIG == 64, in
 * hardware), a Slater sum whose terms cancel by a few bits is summed in it
 * directly -- the pFq series of each term by its term ratio, the coefficients
 * from tgammal, the parameters and the powers from the exact inputs -- for
 * ~0.5 us a point, where double-double costs ~3 us: 11 more bits than double,
 * so up to MG_LD_BITS of measured cancellation still leaves about an ulp. Other
 * targets (no extended type, or a slow software quad) skip it: the double sum
 * and the double-double re-sum then take those points, with the same accuracy. */
#ifdef MG_HAVE_LD
#define MG_LD_BITS 9.0
#define MG_LD_TOL 1.3552527156068805e-20L     /* 2^-66: the series' truncation */
#define MG_LD_KMAX 200

/* C_h in long double and the eligibility of S (real parameters, non-log, no
 * regularization shift). */
static void build_ld(SfMgSeries* S) {
    S->ld_ok = series_dd_ok(S);
}

/* C_h in long double (from tgammal), with the first ratio rows; false when a
 * coefficient overflows (the point then takes the double sum). Under the
 * plan lock. */
static bool ld_coefs(SfMgSeries* S) {
    size_t n = S->gn, p = S->gp, m = S->gm, q = S->gq;
    for (size_t h = 0; h < m; h++) {
        long double bh = (long double)S->Br[h] + S->Brl[h], C = 1.0L;
        bool zero = false;
        for (size_t j = 0; j < q && !zero; j++) {
            if (j == h) continue;
            long double bj = (long double)S->Br[j] + S->Brl[j];
            if (j < m) C *= tgammal(bj - bh);
            else {
                long double x = 1.0L + bh - bj;
                if (x <= 0.0L && x == nearbyintl(x)) zero = true; else C /= tgammal(x);
            }
        }
        for (size_t j = 0; j < p && !zero; j++) {
            long double aj = (long double)S->Ar[j] + S->Arl[j];
            if (j < n) C *= tgammal(1.0L + bh - aj);
            else {
                long double x = aj - bh;
                if (x <= 0.0L && x == nearbyintl(x)) zero = true; else C /= tgammal(x);
            }
        }
        if (zero) C = 0.0L;
        if (!(fabsl(C) < 1.0e4000L)) return false;
        S->ldc[h] = C;
    }
    return true;
}

/* The term ratios r_k = prod (u + k) / ((k + 1) prod (l + k)) of each
 * term's pFq are point-independent: they are tabulated on first need, in
 * steps, so a point pays two multiplications a term instead of a division
 * chain (the x87 division is the loop's latency). Rows [0, ldr_n) are final;
 * ldr_n is read and written under the plan lock; the rows are published with
 * the count. */
#define MG_LD_RSTEP 12
static size_t ld_ratios(const SfMgSeries* Sc, size_t want) {
    SfMgSeries* S = (SfMgSeries*)Sc;          /* the lazily filled cache */
    MG_LOCK();
    size_t have = S->ldr_n;
    if (want > MG_LD_KMAX) want = MG_LD_KMAX;
    if (have < want && !S->ldr_done) {
        if (!S->ldr) {
            S->ldr = malloc(sizeof(long double) * (S->gm ? S->gm : 1) * MG_LD_KMAX);
            if (!S->ldr || !ld_coefs(S)) {
                free(S->ldr); S->ldr = NULL; S->ldr_done = true;   /* never again */
                MG_UNLOCK(); return 0;
            }
        }
        size_t p = S->gp, q = S->gq, m = S->gm;
        for (size_t k = have; k < want; k++) {
            for (size_t h = 0; h < m; h++) {
                long double bh = (long double)S->Br[h] + S->Brl[h];
                long double num = 1.0L, den = (long double)(k + 1);
                for (size_t i = 0; i < p; i++)
                    num *= 1.0L + bh - ((long double)S->Ar[i] + S->Arl[i]) + (long double)k;
                for (size_t j = 0; j < q; j++) {
                    if (j == h) continue;
                    den *= 1.0L + bh - ((long double)S->Br[j] + S->Brl[j]) + (long double)k;
                }
                S->ldr[k * m + h] = num / den;
            }
        }
        S->ldr_n = have = want;
    }
    MG_UNLOCK();
    return have;
}

/* Is the point within the range where the term series are short? */
static bool ld_range(const SfMgSeries* S, const MgPt* X) {
    if (!S->ld_ok) return false;
    double ax = exp(X->lr);                       /* |x| = |v| */
    if (S->pu < S->ql + 1) return ax <= 16.0;     /* entire: ~4|x| + 40 terms */
    return ax <= 0.5;                             /* p == q: geometric */
}

/* The Slater sum of S at X in long double. lane as in eval_series. *lost: the
 * cancellation between all the terms of all the series (mass / |sum|). */
static bool eval_series_ld(const SfMgSeries* S, const MgPt* X, int lane,
                           double* rr, double* ri, double* lost) {
    size_t m = S->gm;
    long double zr = X->zr, zi = X->zi;
    long double vr, vi, lr = 0.0L, li = 0.0L;     /* v, and log v (lane 0 only) */
    if (zi == 0.0L) zi = 0.0L;
    if (X->r == 1.0) {
        if (X->sl > 0.0) { vr = zr; vi = zi; }
        else { long double d = zr * zr + zi * zi; vr = zr / d; vi = -zi / d; }
        if (lane == 0) {
            lr = X->sl * logl(hypotl(zr, zi)); li = X->sl * atan2l(zi, zr);
        }
    } else {
        lr = X->sl * logl(hypotl(zr, zi)) / X->r; li = X->sl * atan2l(zi, zr) / X->r;
        long double a = expl(lr);
        if (X->k != MG_NOSNAP) { vr = (X->k & 1) ? -a : a; vi = 0.0L; }
        else { vr = a * cosl(li); vi = a * sinl(li); }
    }
    bool xreal = (lane != 0) || vi == 0.0L;
    long double xr = S->sgn * vr, xi = xreal ? 0.0L : S->sgn * vi;
    long double sr = 0.0L, si = 0.0L, mass = 0.0L;
    size_t nr = ld_ratios(S, MG_LD_RSTEP);
    if (nr == 0) return false;
    for (size_t h = 0; h < m; h++) {
        long double C = S->ldc[h];
        if (C == 0.0L) continue;
        long double bh = (long double)S->Br[h] + S->Brl[h];
        /* pFq(u; l; x) by its tabulated term ratio */
        long double tr = 1.0L, ti = 0.0L, fr = 1.0L, fi = 0.0L, fm = 1.0L;
        int small = 0;
        bool conv = false;
        for (size_t k = 0; k < MG_LD_KMAX; k++) {
            if (k == nr) { nr = ld_ratios(S, nr + MG_LD_RSTEP); if (k == nr) break; }
            long double rt = S->ldr[k * m + h];
            if (xreal) tr *= rt * xr;
            else {
                long double ar = rt * (tr * xr - ti * xi), ai = rt * (tr * xi + ti * xr);
                tr = ar; ti = ai;
            }
            fr += tr; fi += ti;
            long double a = fabsl(tr) + fabsl(ti);
            fm += a;
            if (rt == 0.0L) { conv = true; break; }          /* a polynomial */
            if (a <= MG_LD_TOL * fm) { if (++small >= 3) { conv = true; break; } }
            else small = 0;
        }
        if (!conv) return false;
        /* C v^{b_h} */
        long double pr, pi;
        if (lane == 1) { pr = powl(vr, bh); pi = 0.0L; }
        else if (lane == 2) {
            pr = powl(fabsl(vr), bh);
            long double e = (long double)X->k * bh;
            if (fmodl(e, 2.0L) != 0.0L) pr = -pr;
            pi = 0.0L;
        } else {
            long double mg = expl(bh * lr), ph = bh * li;
            pr = mg * cosl(ph); pi = mg * sinl(ph);
        }
        long double cr = C * pr, ci = C * pi;
        sr += cr * fr - ci * fi;
        si += cr * fi + ci * fr;
        mass += (fabsl(cr) + fabsl(ci)) * fm;
    }
    double sa = (double)(fabsl(sr) + fabsl(si));
    if (!(mass > 0.0L)) { *rr = 0.0; *ri = 0.0; *lost = 0.0; return true; }
    if (sa == 0.0) return false;
    *lost = log2((double)mass / sa);
    *rr = (double)sr; *ri = (double)si;
    return isfinite(*rr) && isfinite(*ri);
}
#endif

/* One expansion S at X. */
static bool eval_expansion(const SfMgPlan* P, const SfMgSeries* S, const MgPt* X,
                           double* rr, double* ri, bool* is_c) {
    if (!S->valid) return false;
    bool real_lane = P->real_params && S->real && X->k == 0 && X->li == 0.0 && X->vr > 0.0;
    /* The closed forms go LAST, where the series cannot be summed: the 2F1
     * forms near the singular point (|w| ~ 1, where the residue series runs
     * out of terms), U and K where it cancels past even double-double. The
     * series is the more accurate route wherever it converges: it carries the
     * parameters exactly (a shape's combined parameters, 2 - a1 - a2 + b1 + b2,
     * are rounded, and G can amplify that ~100x: MeijerG[{{1,2},{}},
     * {{1/3,1/5},{}},5.] came out 16 ulp off), and K's argument 2 sqrt v is
     * rounded too (~sqrt|v| ulp). The one exception is U past |v| = 30, where
     * its asymptotic series is fast and exact and the series cancels too far. */
    bool shape_late = !(S->shape == SF_MG_SHAPE_U && X->lr > MG_U_EARLY_LOG);
    if (S->shape != SF_MG_SHAPE_NONE && !shape_late && eval_shape(S, X, real_lane, rr, ri, is_c))
        return true;
    if (eval_expansion_sum(P, S, X, real_lane, rr, ri, is_c)) return true;
    return shape_late && eval_shape(S, X, real_lane, rr, ri, is_c);
}

/* The Slater sum (or the log-case residue series) of S at X, in double while
 * it cancels by at most SF_MG_FAST_LOST_BITS, else re-summed in double-double. */
static bool eval_expansion_sum(const SfMgPlan* P, const SfMgSeries* S, const MgPt* X,
                               bool real_lane, double* rr, double* ri, bool* is_c) {
    double lost = 0.0;
    /* p == q: the residue table's SF_MG_LOG_KMAX terms of a geometric series
     * in |v| reach 2^-60 only for |v| below ~2^(-60/256) = 0.85; past that
     * the table cannot end the sum, and scanning it to find so cost more than
     * the closed form that takes the point */
    bool table_short = (P->p == P->q && X->lr > MG_TABLE_LOG_V);
    if (S->log_case) {
        if (table_short) return false;
        bool lok = eval_log_series(S, X, real_lane, rr, ri, &lost);
        if (lok && lost <= SF_MG_FAST_LOST_BITS) {
            *is_c = !real_lane;
            return true;
        }
        /* (a failed double pass fails here too: the same table, or more
         * cancellation than double-double absorbs) */
        if (!lok || !eval_table_dd(S->lt, X, real_lane, c_abs(*rr, *ri), rr, ri))
            return false;
        *is_c = !real_lane;
        return true;
    }
    /* real v = e^{i k pi} |v| with every live power v^{b_h} real -- k b_h an
     * integer: integer powers on the negative axis, or, for r != 1,
     * MeijerG[{{},{}},{{0,1/3},{}},-1-I,1/4], whose w = -4 sits at k = -3 --
     * the value is real, and answered as a Real */
    bool neg_lane = !real_lane && P->real_params && S->real && !S->log_case &&
                    X->k != MG_NOSNAP && X->vi == 0.0 && powers_real(S, X->k);
    int lane = real_lane ? 1 : (neg_lane ? 2 : 0);
    bool ok;
#ifdef MG_HAVE_LD
    /* the extended-precision sum first where its series are short: it cancels
     * by at most MG_LD_BITS here, or hands the double-double re-sum a value to
     * truncate against */
    if (ld_range(S, X) && eval_series_ld(S, X, lane, rr, ri, &lost)) {
        if (lost <= MG_LD_BITS) {
            *is_c = (lane == 0) && !neg_lane;
            if (!*is_c) *ri = 0.0;
            return true;
        }
        ok = true;
        goto resum;
    }
#endif
    ok = eval_series(S, X, lane, rr, ri, &lost);
    if (!ok && lane == 2) { lane = 0; ok = eval_series(S, X, 0, rr, ri, &lost); }
    if (ok && lost <= MG_LAST_LOST_BITS) {
        *is_c = (lane == 0);
        if (lane) *ri = 0.0;
        if (lane == 0 && neg_lane) { *ri = 0.0; *is_c = false; }   /* real by construction */
        return true;
    }
    /* cancellation past the double budget: the same series in double-double */
#ifdef MG_HAVE_LD
resum:
#endif
    if (table_short) return false;
    const SfMgLogTab* t = series_slt(S);
    if (!t) return false;
    bool rl = (lane == 1);
    if (!eval_table_dd(t, X, rl, ok ? c_abs(*rr, *ri) : 0.0, rr, ri)) return false;
    *is_c = !(rl || neg_lane);
    if (!*is_c) *ri = 0.0;
    return true;
}

/* ---- the unit circle --------------------------------------------------------- */

bool sf_mg_unit_undefined(size_t n, size_t p, size_t m, size_t q, double excess,
                          bool on_ray, long k) {
    if (p != q) return false;
    long delta = (long)m + (long)n - (long)p;
    if (delta < 0) return true;
    double e1 = excess - 1.0;
    if (delta == 0) {
        if (!(on_ray && k == 0)) return true;
        /* w = 1: each expansion's terms are pF(p-1) at x = zeta, convergent for
         * e1 > 0 (x = 1) or e1 > -1 (x = -1); e1 = 0 at x = 1 is the jump case
         * the evaluators own (G^{0,1}_{1,1}(1 | 1; 0)). */
        int zeta = ((((long)p - (long)m - (long)n) % 2) != 0) ? -1 : 1;
        return zeta > 0 ? (e1 < 0.0) : (e1 <= -1.0);
    }
    /* delta > 0: the Mellin-Barnes integral converges for |arg w| < delta pi,
     * so G is analytic at w = e^{i k pi} for |k| < delta (G^{2,2}_{2,2}(1 |
     * 0, 0; 0, 0) = 1); |k| = delta is the singular point on the edge of that
     * sector, where G diverges unless the excess makes its singular part
     * (1 - x)^{e1} vanish (G^{1,1}_{1,1}(-1 | 0; 0) = 1/(1 + z) there). */
    if (!on_ray) return false;
    return (k == delta || k == -delta) && e1 <= 0.0;
}

/* log z / r and where w lies on the unit circle: *on_ray when w is real
 * (log w = i k pi to rounding), false when |w| != 1. */
static bool mg_on_circle(const SfMgPlan* P, double zr, double zi, bool* on_ray, long* k) {
    if (!P->ok || P->p != P->q || !isfinite(zr) || !isfinite(zi)) return false;
    double lr, li;
    c_log(zr, zi, &lr, &li);
    if (lr != 0.0) return false;
    li /= P->r;
    MgPt X;
    mk_pt(&X, P, 1.0, zr, zi, 0.0, li);
    *on_ray = (X.k != MG_NOSNAP);
    *k = *on_ray ? X.k : 0;
    return true;
}

static double mg_excess(const SfMgPlan* P) {
    double ex = 0.0;
    for (size_t j = 0; j < P->p; j++) ex += P->ar[j];
    for (size_t j = 0; j < P->q; j++) ex -= P->br[j];
    return ex;
}

bool sf_mg_point_undefined(const SfMgPlan* P, double zr, double zi) {
    bool on_ray; long k;
    if (!mg_on_circle(P, zr, zi, &on_ray, &k)) return false;
    return sf_mg_unit_undefined(P->n, P->p, P->m, P->q, mg_excess(P), on_ray, k);
}

static bool mg_eval_machine_raw(const SfMgPlan* P, double zr, double zi,
                                double* rr, double* ri, bool* is_c);

bool sf_mg_eval_machine(const SfMgPlan* P, double zr, double zi,
                        double* rr, double* ri, bool* is_c) {
    if (!mg_eval_machine_raw(P, zr, zi, rr, ri, is_c)) return false;
    /* a zero is +0: a negative coefficient times an exact zero term is -0.0,
     * which no surface should hand out */
    *rr += 0.0; *ri += 0.0;
    return true;
}

static bool mg_eval_machine_raw(const SfMgPlan* P, double zr, double zi,
                                double* rr, double* ri, bool* is_c) {
    if (!P->ok || !isfinite(zr) || !isfinite(zi)) return false;
    if (zr == 0.0 && zi == 0.0) return false;           /* the exact path owns z = 0 */
    double lr, li;
    c_log(zr, zi, &lr, &li);
    lr /= P->r; li /= P->r;
    MgPt X;
    if (P->p < P->q) { mk_pt(&X, P, 1.0, zr, zi, lr, li); return eval_expansion(P, &P->zs, &X, rr, ri, is_c); }
    if (P->p > P->q) { mk_pt(&X, P, -1.0, zr, zi, lr, li); return eval_expansion(P, &P->ds, &X, rr, ri, is_c); }
    if (lr < 0.0) { mk_pt(&X, P, 1.0, zr, zi, lr, li); return eval_expansion(P, &P->zs, &X, rr, ri, is_c); }
    if (lr > 0.0) { mk_pt(&X, P, -1.0, zr, zi, lr, li); return eval_expansion(P, &P->ds, &X, rr, ri, is_c); }
    /* |w| = 1 exactly. Where G has no value (sf_mg_unit_undefined) decline;
     * otherwise only the shapes whose term functions continue analytically past
     * the unit circle (1F0, 2F1): with delta = m + n - p = 0 the value at w = 1
     * is the mean of the two radial limits (the inverse Mellin transform at a
     * jump; see mg_eval_at in flint_num_bridge.c), for delta > 0 the inner
     * expansion continued to the circle. */
    bool on_ray; long k;
    if (!mg_on_circle(P, zr, zi, &on_ray, &k)) return false;
    if (sf_mg_unit_undefined(P->n, P->p, P->m, P->q, mg_excess(P), on_ray, k)) return false;
    if (P->p > 2) return false;
    long delta = (long)P->m + (long)P->n - (long)P->p;
    mk_pt(&X, P, 1.0, zr, zi, 0.0, li);
    if (delta == 0) {
        MgPt Y;
        double ar, ai, br, bi;
        bool ca, cb;
        mk_pt(&Y, P, -1.0, zr, zi, 0.0, li);
        if (!eval_expansion(P, &P->zs, &X, &ar, &ai, &ca) ||
            !eval_expansion(P, &P->ds, &Y, &br, &bi, &cb))
            return false;
        *rr = 0.5 * (ar + br);
        *ri = 0.5 * ((ca ? ai : 0.0) + (cb ? bi : 0.0));
        *is_c = ca || cb;
        return isfinite(*rr) && isfinite(*ri);
    }
    return eval_expansion(P, &P->zs, &X, rr, ri, is_c);
}

bool sf_mg_eval(const SfMgPlan* P, double zr, double zi,
                double* rr, double* ri, bool* is_c) {
    if (sf_mg_eval_machine(P, zr, zi, rr, ri, is_c)) return true;
    return sf_mg_eval_arb(P, zr, zi, rr, ri, is_c);
}

bool sf_mg_eval_arb(const SfMgPlan* P, double zr, double zi,
                    double* rr, double* ri, bool* is_c) {
    if (!P->ok || !isfinite(zr) || !isfinite(zi)) return false;
    if (zr == 0.0 && zi == 0.0) return false;
    /* no value at the point: nothing to ask arb */
    if (sf_mg_point_undefined(P, zr, zi)) return false;
    return flint_mg_eval_d(P->ar, P->ai, P->n, P->p, P->br, P->bi, P->m, P->q,
                           P->r, zr, zi, rr, ri, is_c);
}

/* ------------------------------------------------------------------ */
/*  Flattened n-ary layout (ndkernels.c, Compile[])                    */
/* ------------------------------------------------------------------ */

double sf_mg_shape_code(size_t n, size_t p, size_t m) {
    return (double)n + 64.0 * (double)p + 4096.0 * (double)m;
}

/* A small, append-only cache of plans keyed by the parameter block, so a
 * compiled loop over z builds the plan once. Entries are never replaced or
 * freed while the process runs (plans are immutable once published), which is
 * what makes the lookup safe from the threaded fused-map loops without holding
 * the lock during evaluation; once the cache is full, further parameter sets
 * build their plan per call on the stack. */
#define MG_MEMO_SLOTS 16
#define MG_KEY_MAX (2 + 4 * SF_MG_MAXP)
typedef struct { size_t len; double key[MG_KEY_MAX]; SfMgPlan* plan; } MgMemo;
static MgMemo g_memo[MG_MEMO_SLOTS];
static size_t g_memo_n = 0;
static const SfMgPlan* memo_find(const double* key, size_t len) {
    const SfMgPlan* hit = NULL;
    MG_LOCK();
    for (size_t s = 0; s < g_memo_n; s++)
        if (g_memo[s].len == len && memcmp(g_memo[s].key, key, len * sizeof(double)) == 0) {
            hit = g_memo[s].plan; break;
        }
    MG_UNLOCK();
    return hit;
}

/* Publish P (moving its heap tables into the memo's copy) and return the
 * published plan, or NULL when the memo is full (P keeps its tables). */
static const SfMgPlan* memo_add(const double* key, size_t len, SfMgPlan* P) {
    SfMgPlan* c = NULL;
    MG_LOCK();
    if (g_memo_n < MG_MEMO_SLOTS) {
        c = malloc(sizeof *c);
        if (c) {
            *c = *P;
            P->zs.lt = NULL; P->ds.lt = NULL;        /* ownership moved */
            P->zs.slt = NULL; P->ds.slt = NULL;
            P->zs.slt_state = 0; P->ds.slt_state = 0;
            P->zs.ldr = NULL; P->ds.ldr = NULL;
            P->zs.ldr_n = 0; P->ds.ldr_n = 0;
            g_memo[g_memo_n].len = len;
            memcpy(g_memo[g_memo_n].key, key, len * sizeof(double));
            g_memo[g_memo_n].plan = c;
            g_memo_n++;
        }
    }
    MG_UNLOCK();
    return c;
}

/* ---- the lazily grown re-sum table of a non-log series ------------------- */


/* One row step of a lazy class: row k -> row k + 1 (caller holds the lock). */
static void class_step(SfMgLogClass* C) {
    size_t k = C->K - 1;
    sdd f = { C->c[4 * k], C->c[4 * k + 1] };
    sdd num = sdd_from(1.0), den = sdd_from(1.0);
    for (size_t i = 0; i < C->nnum; i++) {
        sdd c = sdd_add_d((sdd){ C->fnum[i][0], C->fnum[i][1] }, C->fnum[i][2] * (double)k);
        num = (c.lo == 0.0) ? sdd_mul_d(num, c.hi) : sdd_mul(num, c);
    }
    for (size_t i = 0; i < C->nden; i++) {
        sdd c = sdd_add_d((sdd){ C->fden[i][0], C->fden[i][1] }, C->fden[i][2] * (double)k);
        den = (c.lo == 0.0) ? sdd_mul_d(den, c.hi) : sdd_mul(den, c);
    }
    if (den.hi == 0.0) { C->done = true; return; }   /* excluded by the build */
    /* 1/den: the double reciprocal and one Newton step (one division on the
     * dependency chain, where sdd_div has three) */
    double i0 = 1.0 / den.hi;
    sdd e = sdd_add_d(sdd_neg(sdd_mul_d(den, i0)), 1.0);      /* 1 - den i0, ~2^-53 */
    sdd inv = sdd_add_d(sdd_mul_d(e, i0), i0);
    f = sdd_mul(sdd_mul(f, num), inv);
    if (!isfinite(f.hi)) { C->done = true; return; }
    C->c[4 * (k + 1)] = f.hi; C->c[4 * (k + 1) + 1] = f.lo;
    C->c[4 * (k + 1) + 2] = 0.0; C->c[4 * (k + 1) + 3] = 0.0;
    C->K = k + 2;
    if (f.hi == 0.0 || fabs(f.hi) < 1e-280) C->done = true;   /* terminates / underflows */
}

/* Append rows to lazy classes until each has `want` (or is done). The classes
 * are stepped in turn, so their (latency-bound) double-double recurrences
 * overlap. Rows [0, K) are never written again, so readers of those need no
 * lock; K itself is read and written under the plan lock. */
static void class_extend_all(SfMgLogClass* const* cs, size_t nc, size_t want) {
    MG_LOCK();
    if (want > SF_MG_LOG_KMAX) want = SF_MG_LOG_KMAX;
    for (bool any = true; any;) {
        any = false;
        for (size_t c = 0; c < nc; c++) {
            SfMgLogClass* C = cs[c];
            if (C->lazy && !C->done && C->K < want) { class_step(C); any = true; }
        }
    }
    MG_UNLOCK();
}

static void class_extend(SfMgLogClass* C, size_t want) { class_extend_all(&C, 1, want); }

static size_t class_rows(const SfMgLogClass* C, bool* more) {
    MG_LOCK();
    size_t K = C->K;
    *more = C->lazy && !C->done && K < SF_MG_LOG_KMAX;
    MG_UNLOCK();
    return K;
}

/* The re-sum table of a real non-log series from its double-double
 * coefficients (series_dd_coef): one class per term, beta = b_h, row 0 = C_h,
 * each next row the exact term ratio of the residue series (the one-member
 * case of build_log_class's F(s+1) = F(s) R(s)), rows added on demand. No arb
 * (the arb table cost ~0.15 ms a term). NULL when a ratio factor would vanish
 * in a denominator (a coincidence the non-log series does not have, kept for
 * safety) -- the arb table is built instead. */
static SfMgLogTab* build_fast_table(const SfMgSeries* S) {
    if (!series_dd_ok(S)) return NULL;
    SfMgLogTab* t = calloc(1, sizeof *t);
    if (!t) return NULL;
    size_t n = S->gn, p = S->gp, m = S->gm, q = S->gq;
    for (size_t h = 0; h < m; h++) {
        if (S->cr[h] == 0.0 && S->ci[h] == 0.0) continue;
        sdd ch;
        if (!series_dd_coef(S, h, &ch)) { log_tab_free(t); return NULL; }
        if (ch.hi == 0.0) continue;
        SfMgLogClass* C = &t->cl[t->nc];
        sdd beta = { S->Br[h], S->Brl[h] };
        C->br = beta.hi; C->brl = beta.lo; C->bi = 0.0; C->bil = 0.0;
        C->T = 1;
        /* rows are written before they are read (class_extend), so no zeroing */
        C->c = malloc((size_t)SF_MG_LOG_KMAX * 4 * sizeof(double));
        if (!C->c) { log_tab_free(t); return NULL; }
        t->nc++;
        C->lazy = true;
        /* R(beta + k) = prod_{j<n} (1 - A_j + k) prod_{j>=n} (A_j - 1 - k)
         *             / ( prod_{j<m} (B_j - 1 - k) prod_{j>=m} (1 - B_j + k) ),
         * A_j, B_j measured from beta */
        for (size_t j = 0; j < q; j++) {
            sdd bj = { S->Br[j], S->Brl[j] };
            sdd D = (j == h) ? sdd_from(0.0) : sdd_sub(bj, beta);
            sdd c0 = (j < m) ? sdd_add_d(D, -1.0) : sdd_sub(sdd_from(1.0), D);
            double dir = (j < m) ? -1.0 : 1.0;
            /* a zero at some k >= 0: an integer c0 of the opposite sign to dir */
            if (c0.lo == 0.0 && c0.hi == nearbyint(c0.hi) && c0.hi * dir <= 0.0) {
                log_tab_free(t); return NULL;
            }
            C->fden[C->nden][0] = c0.hi; C->fden[C->nden][1] = c0.lo;
            C->fden[C->nden][2] = dir; C->nden++;
        }
        for (size_t j = 0; j < p; j++) {
            sdd aj = { S->Ar[j], S->Arl[j] };
            sdd D = sdd_sub(aj, beta);
            sdd c0 = (j < n) ? sdd_sub(sdd_from(1.0), D) : sdd_add_d(D, -1.0);
            C->fnum[C->nnum][0] = c0.hi; C->fnum[C->nnum][1] = c0.lo;
            C->fnum[C->nnum][2] = (j < n) ? 1.0 : -1.0; C->nnum++;
        }
        C->c[0] = ch.hi; C->c[1] = ch.lo; C->c[2] = 0.0; C->c[3] = 0.0;
        C->K = 1;
    }
    if (t->nc == 0) { log_tab_free(t); return NULL; }
    SfMgLogClass* cs[SF_MG_MAXP];
    for (size_t c = 0; c < t->nc; c++) cs[c] = &t->cl[c];
    class_extend_all(cs, t->nc, MG_LAZY_ROWS0);
    return t;
}

static const SfMgLogTab* build_log_table_S(const SfMgSeries* S) {
    SfMgLogTab* f = build_fast_table(S);
    if (f) return f;
    MgParams A = { S->Ar, S->Ai, S->has_lo ? S->Arl : NULL, NULL };
    MgParams B = { S->Br, S->Bi, S->has_lo ? S->Brl : NULL, NULL };
    return build_log_table(&A, S->gn, S->gp, &B, S->gm, S->gq);
}

static const SfMgLogTab* series_slt(const SfMgSeries* S) {
    SfMgSeries* M = (SfMgSeries*)S;      /* the lazily filled cache (see above) */
    int state;
    const SfMgLogTab* t;
    MG_LOCK();
    state = M->slt_state; t = M->slt;
    MG_UNLOCK();
    if (state != 0) return t;
    SfMgLogTab* nt = (SfMgLogTab*)build_log_table_S(S);
    MG_LOCK();
    if (M->slt_state == 0) { M->slt = nt; M->slt_state = nt ? 1 : 2; nt = NULL; }
    t = M->slt;
    MG_UNLOCK();
    log_tab_free(nt);
    return t;
}

/* Sort (re[lo..hi), im[lo..hi)) by real part, then imaginary part. */
static void sort_group(double* re, double* im, size_t lo, size_t hi) {
    for (size_t i = lo + 1; i < hi; i++) {
        double r = re[i], m = im[i];
        size_t j = i;
        while (j > lo && (re[j - 1] > r || (re[j - 1] == r && im[j - 1] > m))) {
            re[j] = re[j - 1]; im[j] = im[j - 1]; j--;
        }
        re[j] = r; im[j] = m;
    }
}

/* The sorted parameters and the memo key of a call (false: shape too big).
 * G is symmetric within each of its four parameter groups, but the Slater sum
 * (and its double-double re-sum) adds the terms in parameter order, so two
 * orders can differ in the last bit. Every surface meets the same sorted order
 * here: the buffer path sees the call before the builtin's canonical sort,
 * the scalar path after it. */
static bool mg_sorted_key(const double* ar_in, const double* ai_in, size_t n, size_t p,
                          const double* br_in, const double* bi_in, size_t m, size_t q,
                          double r, double* ar, double* ai, double* br, double* bi,
                          double* key, size_t* len) {
    if (p > SF_MG_MAXP || q > SF_MG_MAXP || n > p || m > q) return false;
    for (size_t j = 0; j < p; j++) { ar[j] = ar_in[j]; ai[j] = ai_in ? ai_in[j] : 0.0; }
    for (size_t j = 0; j < q; j++) { br[j] = br_in[j]; bi[j] = bi_in ? bi_in[j] : 0.0; }
    sort_group(ar, ai, 0, n); sort_group(ar, ai, n, p);
    sort_group(br, bi, 0, m); sort_group(br, bi, m, q);
    /* Key: shape code, r, then (re, im) of every parameter; q is implied by
     * the length. */
    size_t l = 0;
    key[l++] = sf_mg_shape_code(n, p, m); key[l++] = r;
    for (size_t j = 0; j < p; j++) { key[l++] = ar[j]; key[l++] = ai[j]; }
    for (size_t j = 0; j < q; j++) { key[l++] = br[j]; key[l++] = bi[j]; }
    *len = l;
    return true;
}

const SfMgPlan* sf_mg_plan_get(const double* ar_in, const double* ai_in, size_t n, size_t p,
                               const double* br_in, const double* bi_in, size_t m, size_t q,
                               double r, bool memo_all, SfMgPlan* scratch) {
    /* (no memset of the ~10 KB scratch on a memo hit: sf_mg_plan clears it
     * when it is built, and callers free it only when it is returned) */
    scratch->ok = false;
    scratch->zs.lt = scratch->ds.lt = NULL;
    scratch->zs.slt = scratch->ds.slt = NULL;
    scratch->zs.ldr = scratch->ds.ldr = NULL;
    double ar[SF_MG_MAXP], ai[SF_MG_MAXP], br[SF_MG_MAXP], bi[SF_MG_MAXP];
    double key[MG_KEY_MAX];
    size_t len;
    if (!mg_sorted_key(ar_in, ai_in, n, p, br_in, bi_in, m, q, r, ar, ai, br, bi, key, &len))
        return NULL;
    const SfMgPlan* P = memo_find(key, len);
    if (P) return P;
    if (!sf_mg_plan(ar, ai, n, p, br, bi, m, q, r, scratch)) {
        sf_mg_plan_free(scratch);
        return NULL;
    }
    if (memo_all || scratch->zs.lt || scratch->ds.lt) {
        const SfMgPlan* pub = memo_add(key, len, scratch);
        if (pub) return pub;
    }
    return scratch;
}

/* The evaluator's own plan cache: MG_LRU_SLOTS owned plans, least recently
 * used evicted. The tables a plan builds on first need (the extended-precision
 * term ratios, the re-sum rows; an arb table for complex parameters, ~0.15 ms
 * a term) must not be rebuilt per call by a scalar loop over z or repeated
 * buffer calls with one parameter set -- and the
 * shared memo is append-only (its plans are read lock-free by the threaded
 * loops), so it cannot take an unbounded stream of parameter sets. Only the
 * evaluator thread calls this; a returned plan stays valid until its next
 * call (the buffer path's worker threads finish within the call). */
#define MG_LRU_SLOTS 8
typedef struct { size_t len; double key[MG_KEY_MAX]; SfMgPlan* plan; unsigned long used; } MgLru;
static MgLru g_lru[MG_LRU_SLOTS];
static unsigned long g_lru_clock = 0;

const SfMgPlan* sf_mg_plan_cached(const double* ar_in, const double* ai_in, size_t n, size_t p,
                                  const double* br_in, const double* bi_in, size_t m, size_t q,
                                  double r) {
    double ar[SF_MG_MAXP], ai[SF_MG_MAXP], br[SF_MG_MAXP], bi[SF_MG_MAXP];
    double key[MG_KEY_MAX];
    size_t len;
    if (!mg_sorted_key(ar_in, ai_in, n, p, br_in, bi_in, m, q, r, ar, ai, br, bi, key, &len))
        return NULL;
    const SfMgPlan* M = memo_find(key, len);
    if (M) return M;
    size_t lru = 0;
    for (size_t s = 0; s < MG_LRU_SLOTS; s++) {
        if (g_lru[s].plan && g_lru[s].len == len &&
            memcmp(g_lru[s].key, key, len * sizeof(double)) == 0) {
            g_lru[s].used = ++g_lru_clock;
            return g_lru[s].plan;
        }
        if (!g_lru[s].plan || g_lru[s].used < g_lru[lru].used) lru = s;
        if (!g_lru[lru].plan) break;
    }
    SfMgPlan* P = malloc(sizeof *P);
    if (!P) return NULL;
    if (!sf_mg_plan(ar, ai, n, p, br, bi, m, q, r, P)) {
        sf_mg_plan_free(P); free(P);
        return NULL;
    }
    /* a log-case plan (its table built at once) goes to the shared memo, as in
     * sf_mg_plan_get */
    if (P->zs.lt || P->ds.lt) {
        const SfMgPlan* pub = memo_add(key, len, P);
        if (pub) { sf_mg_plan_free(P); free(P); return pub; }
    }
    if (g_lru[lru].plan) { sf_mg_plan_free(g_lru[lru].plan); free(g_lru[lru].plan); }
    g_lru[lru].plan = P;
    g_lru[lru].len = len;
    memcpy(g_lru[lru].key, key, len * sizeof(double));
    g_lru[lru].used = ++g_lru_clock;
    return P;
}

bool sf_mg_eval_flat(const double* re, const double* im, size_t count,
                     double* rr, double* ri) {
    if (count < 3 || im[0] != 0.0 || im[1] != 0.0) return false;
    double code = re[0];
    if (!(code >= 0.0) || code != nearbyint(code)) return false;
    long c = (long)code;
    size_t n = (size_t)(c % 64), p = (size_t)((c / 64) % 64), m = (size_t)(c / 4096);
    if (count < p + 3) return false;
    size_t q = count - p - 3;
    if (p > SF_MG_MAXP || q > SF_MG_MAXP) return false;
    SfMgPlan local;
    const SfMgPlan* P = sf_mg_plan_get(re + 2, im + 2, n, p, re + 2 + p, im + 2 + p, m, q,
                                       re[1], true, &local);
    if (!P) return false;
    bool is_c;
    bool ok = sf_mg_eval(P, re[count - 1], im[count - 1], rr, ri, &is_c);
    if (P == &local) sf_mg_plan_free(&local);
    return ok;
}
