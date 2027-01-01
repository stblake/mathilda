/* Tests for MeijerG (src/special_functions/meijer_g.c), its machine Slater
 * engine (sf_machine_meijerg.c), the arb engine (flint_num_bridge.c), the
 * Compile[] / NDArray / packed surfaces, D, Series and FunctionExpand.
 *
 * Every reference value below was computed with Mathematica 14 (exact inputs
 * via SetPrecision[x, Infinity], N[..., 30+]) -- not recalled -- and the
 * machine values are compared to a relative tolerance of 2e-14.
 */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "ndarray.h"
#include "arithmetic.h"
#include "attr.h"
#include "special_functions/sf_machine_meijerg.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- helpers --------------------------------------------------------- */

/* Machine values out of a result: Real, Complex[Real, Real], or a List /
 * NDArray of those. Returns the count found. */
static int collect(const Expr* e, double* re, double* im, int cap) {
    if (!e || cap <= 0) return 0;
    if (e->type == EXPR_REAL) { re[0] = e->data.real; im[0] = 0.0; return 1; }
    Expr *a, *b;
    if (is_complex((Expr*)e, &a, &b) && a->type == EXPR_REAL && b->type == EXPR_REAL) {
        re[0] = a->data.real; im[0] = b->data.real; return 1;
    }
    if (is_ndarray(e)) {
        Expr* l = ndarray_to_nested_list(e);
        int n = collect(l, re, im, cap);
        expr_free(l);
        return n;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        strcmp(e->data.function.head->data.symbol.name, "List") == 0) {
        int n = 0;
        for (size_t i = 0; i < e->data.function.arg_count && n < cap; i++)
            n += collect(e->data.function.args[i], re + n, im + n, cap - n);
        return n;
    }
    return 0;
}

static int eval_vals(const char* input, double* re, double* im, int cap) {
    Expr* p = parse_expression(input);
    ASSERT_MSG(p != NULL, "parse failed: %s", input);
    Expr* r = evaluate(p);
    expr_free(p);
    int n = collect(r, re, im, cap);
    expr_free(r);
    return n;
}

/* The printed result of evaluating `input`. Caller frees. */
static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT_MSG(p != NULL, "parse failed: %s", input);
    Expr* r = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(r);
    expr_free(r);
    return s;
}

/* `input` must evaluate to True. */
static void assert_true(const char* input) {
    char* s = eval_str(input);
    ASSERT_MSG(strcmp(s, "True") == 0, "%s -> %s", input, s);
    free(s);
}

static void mlit(char* buf, size_t sz, double x) {
    char t[64];
    snprintf(t, sizeof t, "%.17g", x);
    char* e = strchr(t, 'e');
    if (e) { *e = '\0'; snprintf(buf, sz, "%s`*^%d", t, atoi(e + 1)); }
    else   snprintf(buf, sz, "%s`", t);
}

/* ---- machine spot values vs Mathematica -------------------------------- */

typedef struct { const char* expr; double re, im; } Ref;
static const Ref REFS[] = {
    /* the documented examples */
    { "MeijerG[{{1},{2}},{{2.3,1.5},{4}},3.]", -1.8225742114495970, 0 },
    { "MeijerG[{{31,4},{2,3}},{{5,1.5},{.1}},3]", -1.2507804606047746e-28, 0 },
    { "MeijerG[{{3+I},{2.}},{{2/3,1/5},{4}},3]", -0.66457769279907138, -3.0296642161867087 },
    /* p < q: G^{1,1}_{1,2}, G^{2,1}_{2,3} small and large z */
    { "MeijerG[{{1/3},{}},{{1/2},{1}},0.7]", -0.0035085068168862805, 0 },
    { "MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},0.7]", 0.64569576912679501, 0 },
    { "MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},25.]", 0.029162489315014610, 0 },
    { "MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},0.5+1.2 I]", 0.53463815758638143, -0.53278087315953023 },
    /* p == q: both sides of the unit circle, and on it */
    { "MeijerG[{{1/3,1/2},{}},{{1/5,1/7},{}},0.4]", 3.0471803443053128, 0 },
    { "MeijerG[{{1/3,1/2},{}},{{1/5,1/7},{}},3.]", 2.0087816470898505, 0 },
    { "MeijerG[{{1/2,1/3},{}},{{1/5,1/4},{}},1.]", 2.0569165030652114, 0 },
    { "MeijerG[{{1/3,2/3},{1/2}},{{0.1},{0.2,0.3}},0.6]", 1.0805783965590123, 0 },
    { "MeijerG[{{1/3,2/3},{1/2}},{{0.1},{0.2,0.3}},1.6]", 1.1266218312991154, 0 },
    /* p > q */
    { "MeijerG[{{1/2,1},{3,4}},{{1/5},{}},2.5]", 0.61101996069060312, 0 },
    /* the log case (integer-spaced b's) */
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},3.]", 0.041591159875396984, 0 },
    { "MeijerG[{{},{}},{{0,0,1},{}},1.5]", 0.13633421667032781, 0 },
    { "MeijerG[{{},{0.5}},{{0.25,0.25},{}},2.0]", 0.13209146198011134, 0 },
    { "MeijerG[{{0.5},{}},{{0.0},{0.0}},7.5]", 0.38011522630654138, 0 },
    /* negative and complex arguments, complex values */
    { "MeijerG[{{1/3},{}},{{1/2},{1}},-0.7]", 0, 1.6480274201707194 },
    { "MeijerG[{{0.3},{0.6}},{{0.1,0.2},{0.4}},-2.5]", 6.7601525852185073, -8.6356804073956984 },
    { "MeijerG[{{},{}},{{1.25},{0.5}},-3.0]", -11.976047357515326, -11.976047357515326 },
    /* cancellation between Slater terms (BesselK-like), large parameters */
    { "MeijerG[{{},{}},{{0.25,0.75},{}},10.]", 0.0056474898653363598, 0 },
    { "MeijerG[{{},{}},{{30.5,2.25},{}},4.]", 4.8795090431307002e29, 0 },
    /* the generalized form */
    { "MeijerG[{{1/3},{}},{{1/2},{1}},0.3,1/2]", 0.12611212330424155, 0 },
    { "MeijerG[{{1/2},{}},{{1/3,1/4},{1/5}},2.0,2]", 0.51716307002853507, 0 },
    { "MeijerG[{{1/2},{}},{{1/3,1/4},{1/5}},2.0,-1/3]", 1.1905566604670160, 0 },
};

void test_mg_machine_values() {
    for (size_t i = 0; i < sizeof REFS / sizeof REFS[0]; i++) {
        double re, im;
        ASSERT_MSG(eval_vals(REFS[i].expr, &re, &im, 1) == 1, "no machine value: %s", REFS[i].expr);
        double d = hypot(re - REFS[i].re, im - REFS[i].im);
        double s = hypot(REFS[i].re, REFS[i].im);
        ASSERT_MSG(d <= 2e-14 * s, "%s = %.17g%+.17gi, want %.17g%+.17gi (rel %.3g)",
                   REFS[i].expr, re, im, REFS[i].re, REFS[i].im, d / s);
    }
}

/* ---- the log case: the machine residue-series kernel -------------------- */

/* References: N[..., 30] of the exact call (the arb perturbation engine),
 * cross-checked against mpmath's meijerg to < 1e-30. The machine kernel is held
 * to 1e-15: a few ulp, not the 2e-14 the Slater table above allows. Covers the
 * real and complex lanes, the negative axis, a triple pole, equal b's, a
 * j > m b on the class's lattice (1/Gamma zeros), a log class beside a
 * singleton, complex parameters, n > 0, p == q on both sides (the dual's a's
 * integer-spaced, where 1 - b must be carried exactly: [{{1,2},{}},{{1/3,1/5},
 * {}},5] moved 7e-15 under the rounding of 1 - 1/3), p > q, and r != 1. */
static const Ref LOG_REFS[] = {
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[1/2]]", 0.34262361824553751, 0 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[2]]", 0.10618736107936532, 0 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[4]]", 0.015864691547299182, 0 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[6]]", 0.0022362556754388202, 0 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[10]]", 0.000042497231344177857, 0 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[1+2I]]", -0.077995973365857538, -0.30095709451102893 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[-3]]", 27.450942132638667, 6.4535868450016939 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[4-3I]]", -0.016137525255138102, 0.0033353526190916015 },
    { "MeijerG[{{},{}},{{0,1,2},{}},N[1]]", 0.38765435986163989, 0 },
    { "MeijerG[{{},{}},{{0,1,2},{}},N[5]]", 0.10084792557230176, 0 },
    { "MeijerG[{{},{}},{{0,1,2},{}},N[-2]]", -0.17988404634277521, -1.2688441902141011 },
    { "MeijerG[{{},{}},{{0,1,2},{}},N[2+3I]]", 0.10104882756199226, -0.1502385448040353 },
    { "MeijerG[{{},{}},{{0,1},{3}},N[1]]", -0.65631932807346815, 0 },
    { "MeijerG[{{},{}},{{0,1},{3}},N[8]]", -0.2332115624312092, 0 },
    { "MeijerG[{{},{}},{{0,1},{3}},N[-1/2+I]]", -0.013912032331918432, -1.2736484490270695 },
    { "MeijerG[{{},{}},{{1/2,1/2},{}},N[1]]", 0.22778774549906687, 0 },
    { "MeijerG[{{},{}},{{1/2,1/2},{}},N[20]]", 0.00048263684423674198, 0 },
    { "MeijerG[{{},{}},{{1/2,1/2},{}},N[3I]]", -0.088040551755930794, -0.1756170680570507 },
    { "MeijerG[{{},{}},{{0,1,1/3},{}},N[2]]", 0.09873141941875017, 0 },
    { "MeijerG[{{},{}},{{0,1,1/3},{}},N[-1+I]]", -0.22074033463949931, -0.31051991204309688 },
    { "MeijerG[{{},{}},{{I,1+I},{}},N[3]]", 0.036540441647046558, 0.071547402493918697 },
    { "MeijerG[{{},{}},{{I,1+I},{}},N[2-I]]", 0.035892882980992611, 0.20563495430207833 },
    { "MeijerG[{{-1/2},{}},{{0,1},{}},N[1]]", 0.25367456811498862, 0 },
    { "MeijerG[{{-1/2},{}},{{0,1},{}},N[9]]", 0.031160768831454853, 0 },
    { "MeijerG[{{1/3,1/2},{}},{{0,1},{}},N[1/2]]", 1.9481251471517893, 0 },
    { "MeijerG[{{1/3,1/2},{}},{{0,1},{}},N[-1/3]]", 2.5177120660887332, -0.58389122078948413 },
    { "MeijerG[{{1,2},{}},{{1/3,1/5},{}},N[3]]", -46.420860906000778, 0 },
    { "MeijerG[{{1,2},{}},{{1/3,1/5},{}},N[5]]", -6.4518380587371442, 0 },
    { "MeijerG[{{1,2},{}},{{1/3,1/5},{}},N[-4]]", -210.64881181949378, -38.334613520392391 },
    { "MeijerG[{{1,2},{}},{{1/3,1/5},{}},N[2+3I]]", -71.6043566995666, 57.341285496496347 },
    { "MeijerG[{{0,1,2},{}},{{1/3},{}},N[10]]", -53.183476871568586, 0 },
    { "MeijerG[{{0,1,2},{}},{{1/3},{}},N[4+I]]", -26.973931467268104, -4.5787839099439607 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[9],2]", 0.041591159875396984, 0 },
    { "MeijerG[{{},{2}},{{1/2,3/2},{}},N[2+I],2]", 0.1662487911486264, -0.050955241814240161 },
    { "MeijerG[{{},{}},{{0,1},{}},N[3],1/2]", 0.008063518306413054, 0 },
    { "MeijerG[{{},{}},{{0,1},{}},N[1+I],1/2]", -0.034715510866210254, -0.31043835712896461 },
};

void test_mg_log_case() {
    for (size_t i = 0; i < sizeof LOG_REFS / sizeof LOG_REFS[0]; i++) {
        double re, im;
        ASSERT_MSG(eval_vals(LOG_REFS[i].expr, &re, &im, 1) == 1, "no machine value: %s", LOG_REFS[i].expr);
        double d = hypot(re - LOG_REFS[i].re, im - LOG_REFS[i].im);
        double s = hypot(LOG_REFS[i].re, LOG_REFS[i].im);
        ASSERT_MSG(d <= 1e-15 * s, "%s = %.17g%+.17gi, want %.17g%+.17gi (rel %.3g)",
                   LOG_REFS[i].expr, re, im, LOG_REFS[i].re, LOG_REFS[i].im, d / s);
    }
    /* The buffer stays on the machine kernel: 10^5 points cost ~30 ms there,
     * ~12 s through the per-point arb perturbation it replaced. */
    assert_true("SeedRandom[7]; First[AbsoluteTiming[MeijerG[{{},{2}},{{1/2,3/2},{}},"
                "RandomReal[{0.3, 6.}, 10^5]];]] < 1.5");
    /* A parameter set beyond the plan memo (16 slots) still answers right:
     * those plans are built, used and freed per call. */
    assert_true("Max[Table[Abs[MeijerG[{{},{}},{{k/40,k/40+1},{}},2.5] - "
                "N[MeijerG[{{},{}},{{k/40,k/40+1},{}},5/2],20]], {k, 1, 24}]] < 10^-14");
}

/* ---- arbitrary precision ---------------------------------------------- */

void test_mg_arbitrary_precision() {
    /* N at 50 digits; references from Mathematica at 60. */
    assert_true("Abs[N[MeijerG[{{},{2}},{{1/2,3/2},{}},3],50] - "
                "0.04159115987539698367033039074977875862652971515903948663784`60] < 10^-50");
    assert_true("Abs[N[MeijerG[{{1},{2}},{{2/3,1/5},{4}},3],50] - "
                "(-1.11627350824129439412252452587551932545307762389209666266967`60)] < 10^-48");
    /* The precision of the output tracks the input: 3`100 -> ~100 digits. */
    assert_true("Abs[MeijerG[{{1},{3}},{{2/3,1/5},{4}},3`100] - (-0.2438696021081476521086452421104677"
                "4509093659460150419408877915645122075868755865256614836627675990176208335956`110)] < 10^-97");
    assert_true("Precision[MeijerG[{{1},{3}},{{2/3,1/5},{4}},3`100]] >= 99");
    /* complex parameter, p == q outside the circle, the dual, the log case,
     * a negative z (purely imaginary value), the generalized form */
    assert_true("Abs[N[MeijerG[{{I+3},{2}},{{2/3,1/5},{4}},3],30] - "
                "(-0.66457769279907138064717710520500160030`40 - 3.02966421618670871838178752107873339197`40 I)] < 10^-28");
    assert_true("Abs[N[MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},25],30] - 0.0291624893150146101482229833989580335745`40] < 10^-31");
    assert_true("Abs[N[MeijerG[{{1/2,1},{3,4}},{{1/5},{}},5/2],30] - 0.6110199606906031232416204130638200637143`40] < 10^-29");
    assert_true("Abs[N[MeijerG[{{},{}},{{0,0,1},{}},3/2],30] - 0.1363342166703278065085771760345031828333`40] < 10^-29");
    assert_true("Abs[N[MeijerG[{{1/3},{}},{{1/2},{1}},-7/10],30] - 1.6480274201707195339669908042365607492807`40 I] < 10^-28");
    assert_true("Abs[N[MeijerG[{{1/2},{}},{{1/3,1/4},{1/5}},2,-1/3],30] - 1.1905566604670160436786072879547898995228`40] < 10^-28");
    assert_true("Abs[N[MeijerG[{{1/3,1/2},{}},{{1/5,1/7},{}},3],30] - 2.0087816470898505035902289882105181632582`40] < 10^-28");
    /* a 1000-digit evaluation: its leading digits, and that it is fast */
    assert_true("Abs[MeijerG[{{6},{2}},{{2/3,1/5},{4}},3`1000] - "
                "0.0001083421017540477353652918178612563224185424970489029005`58] < 10^-58");
    assert_true("First[Timing[MeijerG[{{6},{2}},{{2/3,1/5},{4}},3`1000];]] < 2");
    /* a machine Real anywhere makes the answer machine precision */
    assert_true("MachineNumberQ[MeijerG[{{},{2.0`60}},{{0.5,1.5},{}},3]]");
    assert_true("Abs[MeijerG[{{},{2.0`60}},{{1/2,3/2}//N,{}},3] - 0.0415911598753969837] < 10^-15");
}

/* ---- threading and the buffer / Compile surfaces ----------------------- */

/* scalar == unpacked List == packed List == NDArray == Compile, bit for bit. */
static void check_surfaces(const char* head, const char* spec,
                           const double* xr, const double* xi, int n, int cplx) {
    char lits[16][96];
    for (int i = 0; i < n; i++) {
        if (cplx) {
            char a[48], b[48];
            mlit(a, sizeof a, xr[i]); mlit(b, sizeof b, xi[i]);
            snprintf(lits[i], sizeof lits[i], "Complex[%s, %s]", a, b);
        } else mlit(lits[i], sizeof lits[i], xr[i]);
    }
    char list[2048] = "{";
    for (int i = 0; i < n; i++) { strcat(list, lits[i]); strcat(list, i + 1 < n ? ", " : "}"); }
    double sr[16], si[16];
    for (int i = 0; i < n; i++) {
        char e[512], c[1024], body[256];
        snprintf(e, sizeof e, head, lits[i]);
        ASSERT_MSG(eval_vals(e, &sr[i], &si[i], 1) == 1, "scalar %s", e);
        snprintf(body, sizeof body, head, "x");
        snprintf(c, sizeof c, "Compile[{{x, %s}}, %s][%s]", spec, body, lits[i]);
        double cr, ci;
        ASSERT_MSG(eval_vals(c, &cr, &ci, 1) == 1, "compile %s", c);
        ASSERT_MSG(cr == sr[i] && ci == si[i], "%s: Compile %.17g%+.17gi != scalar %.17g%+.17gi",
                   c, cr, ci, sr[i], si[i]);
    }
    const char* wraps[3] = { "FromPackedArray[%s]", "ToPackedArray[%s]", "NDArray[%s]" };
    for (int w = 0; w < 3; w++) {
        char arg[2100], e[2600];
        snprintf(arg, sizeof arg, wraps[w], list);
        snprintf(e, sizeof e, head, arg);
        double vr[16], vi[16];
        int m = eval_vals(e, vr, vi, 16);
        ASSERT_MSG(m == n, "%s: %d values", e, m);
        for (int i = 0; i < n; i++)
            ASSERT_MSG(vr[i] == sr[i] && vi[i] == si[i], "%s [%d]: %.17g%+.17gi != %.17g%+.17gi",
                       e, i, vr[i], vi[i], sr[i], si[i]);
    }
    /* Compile at rank 1: the fused strip loop. */
    {
        char body[256], c[3000];
        snprintf(body, sizeof body, head, "v");
        snprintf(c, sizeof c, "Compile[{{v, %s, 1}}, %s][%s]", spec, body, list);
        double vr[16], vi[16];
        int m = eval_vals(c, vr, vi, 16);
        ASSERT_MSG(m == n, "%s: %d values", c, m);
        for (int i = 0; i < n; i++)
            ASSERT_MSG(vr[i] == sr[i] && vi[i] == si[i], "%s [%d]: %.17g%+.17gi != %.17g%+.17gi",
                       c, i, vr[i], vi[i], sr[i], si[i]);
    }
}

void test_mg_surfaces() {
    double x[] = { 0.05, 0.7, 1.9, 6.25, 31.0 };
    check_surfaces("MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},%s]", "_Real", x, NULL, 5, 0);
    check_surfaces("MeijerG[{{1/3},{}},{{1/2},{1}},%s,1/2]", "_Real", x, NULL, 5, 0);
    /* the log case: the residue-series kernel (its double and dd passes, and
     * the arb fallback past its reach at 31.0) */
    check_surfaces("MeijerG[{{},{2}},{{1/2,3/2},{}},%s]", "_Real", x, NULL, 5, 0);
    check_surfaces("MeijerG[{{},{}},{{0,1,2},{}},%s]", "_Real", x, NULL, 5, 0);
    double lc_r[] = { 0.5, -1.25, 3.0 }, lc_i[] = { 1.2, 0.5, -2.0 };
    check_surfaces("MeijerG[{{},{2}},{{1/2,3/2},{}},%s]", "_Complex", lc_r, lc_i, 3, 1);
    double du[] = { 0.4, 1.5, 3.0, 5.0 };
    check_surfaces("MeijerG[{{1,2},{}},{{1/3,1/5},{}},%s]", "_Real", du, NULL, 4, 0);
    /* p == q, both expansions */
    double y[] = { 0.2, 0.9, 1.0, 1.4, 8.0 };
    check_surfaces("MeijerG[{{1/3,1/2},{}},{{1/5,1/7},{}},%s]", "_Real", y, NULL, 5, 0);
    /* complex z */
    double cr[] = { 0.5, -1.25, 3.0 }, ci[] = { 1.2, 0.5, -2.0 };
    check_surfaces("MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},%s]", "_Complex", cr, ci, 3, 1);
}

void test_mg_compile() {
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{x, _Real}}, MeijerG[{{1/3},{}},{{1/2},{1}},x]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{v, _Real, 1}}, MeijerG[{{1/3},{}},{{1/2},{1}},v]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{v, _Complex, 1}}, MeijerG[{{1/3},{}},{{1/2},{1}},v]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{x, _Real}, {a, _Real}}, MeijerG[{{a},{}},{{1/2},{1}},x, 1/3]]) === True");
    /* A real-typed compiled function whose value is complex (z < 0) hands the
     * call to the interpreter rather than dropping the imaginary part. */
    assert_true("Abs[Compile[{{x, _Real}}, MeijerG[{{1},{2}},{{2.3,1.5},{4}},x]][-3.] - "
                "MeijerG[{{1},{2}},{{2.3,1.5},{4}},-3.]] == 0");
    /* the documented threading example */
    assert_true("Max[Abs[MeijerG[{{1/3},{}},{{1/2},{1}},{0.1, 0.3, 0.5},1/2] - "
                "{0.0511285, 0.126112, 0.133903}]] < 10^-6");
    /* the plain flat kernel declines garbage instead of crashing */
    double re[3] = { -1.0, 1.0, 0.5 }, im[3] = { 0, 0, 0 }, rr, ri;
    ASSERT(!sf_mg_eval_flat(re, im, 3, &rr, &ri));
}

/* ---- exact and symbolic evaluation -------------------------------------- */

static void assert_str(const char* input, const char* want) {
    char* s = eval_str(input);
    ASSERT_MSG(strcmp(s, want) == 0, "%s\n  got:  %s\n  want: %s", input, s, want);
    free(s);
}

/* p == q, m + n == p at its singular point z = 1 with sum a - sum b = 1:
 * G jumps there (G^{0,1}_{1,1}(z | 1; 0) is 0 inside the unit circle and 1
 * outside), and the Mellin-Barnes integral -- a principal value at z = 1 --
 * is the mean of the two radial limits.  The inner sum alone was returned
 * numerically (0.), and the exact G stayed unevaluated.  Elsewhere on the
 * circle the two expansions differ and G is not defined by its integral. */
void test_mg_unit_circle_jump() {
    assert_str("MeijerG[{{1},{}},{{},{0}},1]", "1/2");
    assert_str("MeijerG[{{},{1}},{{0},{}},1]", "1/2");
    assert_str("MeijerG[{{3},{}},{{},{0}},1]", "0");            /* continuous: both limits 0 */
    /* a radial limit diverges (excess 1/2 - 1 < 0): no value, Indeterminate
     * (it stayed unevaluated before 2027-01) */
    assert_str("MeijerG[{{1/2},{}},{{},{0}},1]", "Indeterminate");
    assert_true("N[MeijerG[{{1},{}},{{},{0}},1]] == 0.5");
    assert_true("N[MeijerG[{{1},{}},{{},{0}},1], 30] == 1/2");
    assert_true("N[MeijerG[{{},{1}},{{0},{}},1]] == 0.5");
    assert_true("N[MeijerG[{{1/2},{}},{{},{0}},1]] === Indeterminate");
    /* off z = 1 the circle separates the two expansions (0 inside, 1 outside):
     * Indeterminate */
    assert_true("N[MeijerG[{{1},{}},{{},{0}},I]] === Indeterminate");
    assert_true("N[MeijerG[{{1},{}},{{},{0}},1.001]] == 1.");
    assert_true("N[MeijerG[{{1},{}},{{},{0}},0.999]] == 0.");
}

void test_mg_reductions() {
    assert_str("MeijerG[{{},{}},{{v},{-v}},z]", "BesselJ[2 v, 2 Sqrt[z]]");
    assert_str("MeijerG[{{1/2,1/2,1/2},{}},{{0},{-(3/2),-(3/2)}},-x]",
               "16/9 Sqrt[Pi] HypergeometricPFQ[{1/2, 1/2, 1/2}, {5/2, 5/2}, x]");
    assert_str("MeijerG[{{},{}},{{5},{4}},5]", "625 Sqrt[5] BesselJ[1, 2 Sqrt[5]]");
    assert_str("MeijerG[{{1/2},{}},{{0},{0}},x]", "(Sqrt[Pi] BesselI[0, 1/2 x])/E^(1/2 x)");
    assert_str("MeijerG[{{1/2,3/2},{}},{{0},{0}},x]", "-4 EllipticE[-x]");
    assert_str("MeijerG[{{},{}},{{b},{}},-x]", "E^x (-x)^b");
    assert_str("MeijerG[{{a},{}},{{d},{}},x]", "x^d (1 + x)^(-1 + a - d) Gamma[1 - a + d]");   /* as the reference */
    assert_str("MeijerG[{{},{}},{{b,c},{}},z]", "2 z^(1/2 (b + c)) BesselK[b - c, 2 Sqrt[z]]");
    assert_str("MeijerG[{{1,1},{}},{{1},{0}},z]", "Log[1 + z]");
    /* stays: two 2F2 terms; p == q with m + n == p; the log case */
    assert_str("MeijerG[{{1},{2}},{{2/3,1/5},{4}},3]", "MeijerG[{{1}, {2}}, {{1/5, 2/3}, {4}}, 3]");
    assert_str("MeijerG[{{},{a}},{{b},{}},z]", "MeijerG[{{}, {a}}, {{b}, {}}, z]");
    assert_str("MeijerG[{{},{2}},{{1/2,3/2},{}},3]", "MeijerG[{{}, {2}}, {{1/2, 3/2}, {}}, 3]");
    /* the reduced forms are the same function: compare against the machine
     * numerics of an unreduced (inexact-parameter) call */
    const char* pairs[][2] = {
        { "MeijerG[{{1/2},{}},{{0},{0}},x]", "MeijerG[{{0.5},{}},{{0.},{0.}},x]" },
        { "MeijerG[{{1/2,3/2},{}},{{0},{0}},x]", "MeijerG[{{0.5,1.5},{}},{{0.},{0.}},x]" },
        { "MeijerG[{{},{}},{{1/3},{1/5}},x]", "MeijerG[{{},{}},{{1/3.},{0.2}},x]" },
        { "MeijerG[{{1/3},{}},{{1/4,1/5},{}},x]", "MeijerG[{{1/3.},{}},{{0.25,0.2},{}},x]" },
        { "MeijerG[{{1/3},{1/7}},{{1/4},{1/5}},x]", "MeijerG[{{1/3.},{1/7.}},{{0.25},{0.2}},x]" },
        { "MeijerG[{{1/3,2/3},{}},{{1/4,1/5},{}},x]", "MeijerG[{{1/3.,2/3.},{}},{{0.25,0.2},{}},x]" },
        { "MeijerG[{{},{}},{{1/3},{1/5}},x,1/3]", "MeijerG[{{},{}},{{1/3.},{0.2}},x,1/3]" },
        { "MeijerG[{{1/3,1/7},{}},{{},{1/5}},x]", "MeijerG[{{1/3.,1/7.},{}},{{},{0.2}},x]" },
    };
    double pts[] = { 0.3, 2.7, -1.6 };
    for (size_t i = 0; i < sizeof pairs / sizeof pairs[0]; i++)
        for (size_t k = 0; k < 3; k++) {
            char e[1024];
            snprintf(e, sizeof e, "Abs[N[(%s) /. x -> %g] - ((%s) /. x -> %g)] < 10^-12 Max[1, Abs[(%s) /. x -> %g]]",
                     pairs[i][0], pts[k], pairs[i][1], pts[k], pairs[i][1], pts[k]);
            assert_true(e);
        }
}

void test_mg_zero() {
    assert_str("MeijerG[{{1/2},{1/2}},{{},{}},0]", "ComplexInfinity");
    assert_str("MeijerG[{{1/2},{}},{{1},{}},0]", "0");
    assert_str("MeijerG[{{1/2},{}},{{0},{0}},0]", "Sqrt[Pi]");
    assert_str("MeijerG[{{1/2,1},{3,4}},{{1/5},{}},0]", "MeijerG[{{1/2, 1}, {3, 4}}, {{1/5}, {}}, 0]");
    assert_str("MeijerG[{{},{1}},{{0,1/3},{}},0]", "Gamma[1/3]");
    assert_str("MeijerG[{{},{1}},{{-1/4,1/3},{}},0]", "ComplexInfinity");
    assert_str("MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},0]", "0");
    assert_str("MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},0.]", "0.0");
}

void test_mg_messages() {
    assert_str("Check[MeijerG[{{},{}},{{},{0}},z], failed]", "failed");
    assert_str("Quiet[MeijerG[{{},{}},{{},{0}},z]]", "MeijerG[{{}, {}}, {{}, {0}}, z]");
    assert_str("Check[MeijerG[], failed]", "failed");
    assert_str("Quiet[MeijerG[]]", "MeijerG[]");
    assert_str("Quiet[MeijerG[1, 2, 3]]", "MeijerG[1, 2, 3]");
    /* a pole collision (a_k - b_j a positive integer) */
    assert_str("Check[MeijerG[{{3/2},{}},{{1/2},{}},z], failed]", "failed");
    assert_str("Check[MeijerG[{{1.5},{}},{{0.5,1.0},{0.25}},0.01], failed]", "failed");
    /* ... resolved by the Gamma-pair move when one exists (no message) */
    assert_str("Check[MeijerG[{{31,4},{2,3}},{{5,3/2},{1/10}},3], failed]",
               "-MeijerG[{{2, 4, 31}, {3}}, {{3/2}, {1/10, 5}}, 3]");
    /* canonical order within each group */
    assert_str("MeijerG[{{1},{2}},{{2/3,1/5},{4}},z]", "MeijerG[{{1}, {2}}, {{1/5, 2/3}, {4}}, z]");
    /* r = 1 is the ordinary function */
    assert_str("MeijerG[{{1},{2}},{{2/3,1/5},{4}},z,1]", "MeijerG[{{1}, {2}}, {{1/5, 2/3}, {4}}, z]");
}

/* ---- D, Series, FunctionExpand ----------------------------------------- */

void test_mg_derivative() {
    assert_str("D[MeijerG[{{a1,a2},{a3,a4}},{{v},{-v}},z],z]",
               "MeijerG[{{-1, -1 + a1, -1 + a2}, {-1 + a3, -1 + a4}}, {{-1 + v}, {0, -1 - v}}, z]");
    /* against a 40-digit central difference */
    const char* fs[] = {
        "MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},#]&",
        "MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},#,1/3]&",
        "MeijerG[{{1/2,1},{3,4}},{{1/5},{}},#]&",
        "MeijerG[{{},{2}},{{1/2,3/2},{}},#]&",
    };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char e[1024];
        snprintf(e, sizeof e,
                 "With[{f = %s, h = 10^-15}, Abs[N[(D[f[t], t] /. t -> 7/5) - (f[7/5 + h] - f[7/5 - h])/(2 h), 40]] < 10^-25]",
                 fs[i]);
        assert_true(e);
    }
    /* chain rule through the argument */
    assert_true("Abs[N[(D[MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},x^2],x] /. x -> 9/10) - "
                "2 (9/10) (D[MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},t],t] /. t -> 81/100), 30]] < 10^-25");
    /* a parameter depending on the variable: unevaluated derivative, no crash */
    assert_true("!FreeQ[D[MeijerG[{{x},{}},{{1/2},{1}},z],x], Derivative]");
}

void test_mg_series() {
    assert_str("Series[MeijerG[{{a},{}},{{d},{}},x],{x,0,2}]",
               "x^d (Gamma[1 - a + d] + (-1 + a - d) Gamma[1 - a + d] x + 1/2 (-2 + a - d) (-1 + a - d) Gamma[1 - a + d] x^2 + O[x]^3)");
    /* the log case: 2 z^(a+1/2) BesselK[1, 2 Sqrt[z]] */
    assert_str("Series[MeijerG[{{},{}},{{a,a+1},{}},z],{z,0,1}]",
               "z^(1/2 (1 + 2 a)) (1/Sqrt[z] + (-1 + 2 EulerGamma + Log[z]) Sqrt[z] + O[z]^(3/2))");
    /* truncated series against the value (unreduced shapes, incl. log case) */
    const char* gs[] = {
        "MeijerG[{{1/3},{1/4}},{{1/5,1/6},{1/7}},x]",
        "MeijerG[{{},{2}},{{1/2,3/2},{}},x]",
        "MeijerG[{{},{}},{{0,0,1},{}},x]",
        "MeijerG[{{1/3},{2}},{{0,1,1/2},{}},x]",
    };
    for (size_t i = 0; i < sizeof gs / sizeof gs[0]; i++) {
        char e[1024];
        snprintf(e, sizeof e, "Abs[N[Normal[Series[%s, {x, 0, 12}]] /. x -> 1/20, 30] - N[%s /. x -> 1/20, 30]] < 10^-14",
                 gs[i], gs[i]);
        assert_true(e);
    }
    /* at Infinity (p >= q): the dual expansion */
    assert_true("Abs[N[Normal[Series[MeijerG[{{1/3,1/2},{1/4}},{{1/5},{1/7}},x], {x, Infinity, 12}]] /. x -> 20, 30]"
                " - N[MeijerG[{{1/3,1/2},{1/4}},{{1/5},{1/7}},20], 30]] < 10^-14");
}

void test_mg_function_expand() {
    assert_str("FunctionExpand[MeijerG[{{1/2,1},{3,4}},{{1/5},{}},z]]",
               "1/12 Sqrt[Pi] Gamma[1/5] HypergeometricPFQ[{1/5}, {1/2, 3, 4}, 1/z] - (256 Gamma[7/10] "
               "HypergeometricPFQ[{7/10}, {3/2, 7/2, 9/2}, 1/z])/(1575 Sqrt[Pi] Sqrt[z])");
    assert_true("Abs[N[FunctionExpand[MeijerG[{{1/2,1},{3,4}},{{1/5},{}},z]] /. z -> 5/2, 30] - "
                "N[MeijerG[{{1/2,1},{3,4}},{{1/5},{}},5/2], 30]] < 10^-25");
    assert_true("Abs[N[FunctionExpand[MeijerG[{{1},{2}},{{2/3,1/5},{4}},z]] /. z -> 3, 30] - "
                "N[MeijerG[{{1},{2}},{{2/3,1/5},{4}},3], 30]] < 10^-25");
    /* the log case is left alone, as is anything without a MeijerG */
    assert_str("FunctionExpand[MeijerG[{{},{2}},{{1/2,3/2},{}},z]]", "MeijerG[{{}, {2}}, {{1/2, 3/2}, {}}, z]");
    assert_str("FunctionExpand[Sin[x] + 1]", "1 + Sin[x]");
}

/* `closed` equals MeijerG[params, z] to 30 digits, the right side computed
 * by the arb Slater engine (an MPFR z bypasses every exact reduction). */
static void check_mg30(const char* closed, const char* params, const char* z) {
    char e[2048];
    snprintf(e, sizeof e,
             "Abs[N[(%s) - MeijerG[%s, N[%s, 50]], 40]] < 10^-30 Max[1, Abs[N[%s, 40]]]",
             closed, params, z, closed);
    assert_true(e);
}

void test_mg_named_closed_forms() {
    /* 1F1(1/2; 3/2; -z) is the error function */
    assert_str("MeijerG[{{1},{}},{{1/2},{0}},z]", "Sqrt[Pi] Erf[Sqrt[z]]");
    check_mg30("Sqrt[Pi] Erf[Sqrt[7/3]]", "{{1},{}},{{1/2},{0}}", "7/3");
    assert_str("MeijerG[{{1},{}},{{1/2},{0}},-z]", "(Sqrt[Pi] Sqrt[-z] Erfi[Sqrt[z]])/Sqrt[z]");
    check_mg30("MeijerG[{{1},{}},{{1/2},{0}},-z] /. z -> 5/2", "{{1},{}},{{1/2},{0}}", "-5/2");
    /* 2F1(1/2, 1; 3/2; -1/z): ArcTan */
    assert_str("MeijerG[{{1/2},{1}},{{0,1/2},{}},z]", "(2 ArcTan[Sqrt[1/z]])/(Sqrt[1/z] Sqrt[z])");
    check_mg30("MeijerG[{{1/2},{1}},{{0,1/2},{}},z] /. z -> 3/7", "{{1/2},{1}},{{0,1/2},{}}", "3/7");
    /* Gamma-pair cancellation */
    assert_str("MeijerG[{{},{0}},{{0,0},{}},z]", "E^(-z)");
    assert_str("MeijerG[{{0,0},{0}},{{0},{}},z]", "MeijerG[{{0, 0}, {}}, {{}, {}}, z]");
    assert_str("MeijerG[{{a},{b}},{{b},{c}},z]", "MeijerG[{{a}, {}}, {{}, {c}}, z]");
    assert_str("MeijerG[{{a},{b}},{{c},{a}},z]", "MeijerG[{{}, {b}}, {{c}, {}}, z]");
    check_mg30("E^(-13/10)", "{{},{0}},{{0,0},{}}", "13/10");
    check_mg30("MeijerG[{{0,0},{}},{{},{}},5/3]", "{{0,0},{0}},{{0},{}}", "5/3");
    /* a cancellation that leaves m = n = 0 does not exist */
    assert_true("Check[MeijerG[{{},{0}},{{0},{}},z]; False, True]");
    /* z = 1 on the unit circle, when the Slater terms converge there */
    assert_str("MeijerG[{{1/2},{1}},{{0,1/2},{}},1]", "1/2 Pi");
    check_mg30("Pi/2", "{{1/2},{1}},{{0,1/2},{}}", "1");
    assert_str("MeijerG[{{1},{1}},{{1/2},{0}},1]", "Sqrt[Pi]");
    check_mg30("Sqrt[Pi]", "{{1},{1}},{{1/2},{0}}", "1");
    check_mg30("MeijerG[{{1},{1}},{{1/3},{0}},1]", "{{1},{1}},{{1/3},{0}}", "1");
    /* ... and not off z = 1, where (m + n = p) the circle separates the two
     * expansions: no value, Indeterminate */
    assert_str("MeijerG[{{1/2},{1}},{{0,1/2},{}},-1]", "Indeterminate");
    /* p == q, m + n == p at a numeric z: the expansion that converges there */
    assert_str("MeijerG[{{1},{1}},{{1/2},{0}},4]", "Sqrt[Pi]");
    assert_str("MeijerG[{{1},{1}},{{1/2},{0}},1/4]", "1/3 Sqrt[Pi]");
    check_mg30("Sqrt[Pi]", "{{1},{1}},{{1/2},{0}}", "4");
    check_mg30("Sqrt[Pi]/3", "{{1},{1}},{{1/2},{0}}", "1/4");
    check_mg30("MeijerG[{{1},{1}},{{1/3},{0}},4]", "{{1},{1}},{{1/3},{0}}", "4");
    /* the symbolic call stays (FunctionExpand gives the Piecewise) */
    assert_str("MeijerG[{{1},{1}},{{1/2},{0}},z]", "MeijerG[{{1}, {1}}, {{1/2}, {0}}, z]");
}

void test_mg_function_expand_named() {
    /* the BesselK shape read in 1/z (the automatic reduction keeps it) */
    assert_str("MeijerG[{{0,0},{}},{{},{}},z]", "MeijerG[{{0, 0}, {}}, {{}, {}}, z]");
    assert_str("FunctionExpand[MeijerG[{{0,0},{}},{{},{}},z]]", "(2 BesselK[0, 2/Sqrt[z]])/z");
    check_mg30("FunctionExpand[MeijerG[{{0,0},{}},{{},{}},z]] /. z -> 5/3", "{{0,0},{}},{{},{}}", "5/3");
    check_mg30("FunctionExpand[MeijerG[{{1/3,1/4},{}},{{},{}},z]] /. z -> 2/9",
               "{{1/3,1/4},{}},{{},{}}", "2/9");
    /* p == q, m + n == p: the inner / outer Piecewise */
    assert_str("FunctionExpand[MeijerG[{{1},{1}},{{1/2},{0}},z]]",
               "Piecewise[{{(2 ArcSin[Sqrt[z]])/Sqrt[Pi], z == 1 || Abs[z] < 1}, "
               "{Sqrt[Pi], Abs[z] > 1}}, Indeterminate]");
    const char* zs[] = { "1/5", "2/3", "3", "7/2 + I" };
    for (size_t k = 0; k < sizeof zs / sizeof zs[0]; k++) {
        char c[512];
        snprintf(c, sizeof c, "FunctionExpand[MeijerG[{{1},{1}},{{1/3},{0}},z]] /. z -> %s", zs[k]);
        check_mg30(c, "{{1},{1}},{{1/3},{0}}", zs[k]);
        snprintf(c, sizeof c, "FunctionExpand[MeijerG[{{1/2},{}},{{},{0}},z]] /. z -> %s", zs[k]);
        check_mg30(c, "{{1/2},{}},{{},{0}}", zs[k]);
    }
}

/* p == q >= 3 across |w| = 1: the G-equation continued from |w| = 3/4 inside
 * (from the dual inside |1/w| < 1 for |w| > 1). On the circle the value
 * exists when delta = m + n - p > 0 (the vertical Mellin-Barnes integral
 * converges there); the 30-digit references are that integral by
 * NIntegrate at WorkingPrecision 40 and, for G^{1,3}_{3,3}, the 3F2 it is
 * (DLMF 16.18.1). The singular point w = (-1)^(p-m-n) and the circle when
 * delta <= 0 (inner and outer G are different functions there) decline. */
/* a 30-digit literal reference: agreement to 28 digits */
static void check_mg_lit(const char* lit, const char* params, const char* z) {
    char e[2048];
    snprintf(e, sizeof e, "Abs[N[MeijerG[%s, N[%s, 50]], 40] - (%s)] < 10^-28 Abs[%s]",
             params, z, lit, lit);
    assert_true(e);
}

void test_mg_unit_circle() {
    const char* g = "{{1/2, 1/3}, {1/4}}, {{0, 1/5}, {1/6}}";      /* m = n = 2: delta 1 */
    check_mg_lit("1.75551366531696418740366095202", g, "1");
    check_mg_lit("1.89746889991258133885539521039 - 0.678133106002852167662526872811 I", g, "I");
    check_mg_lit("2.02943143727792305513660992129 - 0.941349461598993167160978674424 I", g, "Exp[2 I]");
    check_mg_lit("1.75967071269568021478056007631 - 0.116401568809675351955574701143 I", g, "Exp[3 I/10]");
    check_mg_lit("2.35637190901671858440044615883 + 1.39988124586557566711727308063 I", g, "Exp[-5 I/2]");
    /* G^{1,3}_{3,3}(w | 1 - a; 0, 1 - b) = Gamma(a)/Gamma(b) 3F2(a; b; -w) */
    const char* ws[] = { "1", "I", "-I", "Exp[2 I]", "Exp[-3 I]", "9/10 Exp[I/3]", "11/10 Exp[-I/5]" };
    for (size_t k = 0; k < sizeof ws / sizeof ws[0]; k++) {
        char c[512];
        snprintf(c, sizeof c, "Gamma[1/3] Gamma[1/2] Gamma[3/4]/(Gamma[5/4] Gamma[7/3]) "
                              "HypergeometricPFQ[{1/3, 1/2, 3/4}, {5/4, 7/3}, -N[%s, 50]]", ws[k]);
        check_mg30(c, "{{2/3, 1/2, 1/4}, {}}, {{0}, {-1/4, -4/3}}", ws[k]);
    }
    /* the machine call and its MPFR twin agree */
    assert_true("Abs[MeijerG[{{1/2, 1/3}, {1/4}}, {{0, 1/5}, {1/6}}, Exp[2. I]] - "
                "(2.02943143727792305513660992129 - 0.941349461598993167160978674424 I)] < 10^-14");
    /* the singular point (w = -1 here: delta = 1, excess 0.72 - 1 < 0) and
     * delta <= 0 on the circle have no value: Indeterminate */
    assert_true("MeijerG[{{1/2, 1/3}, {1/4}}, {{0, 1/5}, {1/6}}, -1.] === Indeterminate");
    assert_true("MeijerG[{{1/3, 1/4, 2/7}, {}}, {{}, {1/6, 3/5, 1/11}}, 1.*I] === Indeterminate");
    /* inside and outside the annulus agree with the Slater sums they replace */
    check_mg_lit("-0.0103674562490505824652101530668",
                 "{{1/3, 1/4, 2/7}, {}}, {{}, {1/6, 3/5, 1/11}}", "6/5");
    assert_true("MeijerG[{{1/3, 1/4, 2/7}, {}}, {{}, {1/6, 3/5, 1/11}}, 0.9] == 0");
}

/* ---- the 2027-01 fix campaign (review of v0.7713) ------------------------ */

/* One machine value against a reference, to a relative tolerance. */
static void check_close(const char* input, double re, double im, double relt) {
    double r[4], i[4];
    int n = eval_vals(input, r, i, 4);
    ASSERT_MSG(n == 1, "%s: no machine value", input);
    double err = hypot(r[0] - re, i[0] - im), mag = hypot(re, im);
    ASSERT_MSG(err <= relt * mag, "%s -> %.17g %+.17g I, want %.17g %+.17g I (%.2g ulp)",
               input, r[0], i[0], re, im, err / (mag * 1.1102230246251565e-16));
}

/* A few ulp: the review's accuracy target (2^-53 = 1.11e-16 relative). */
#define MG_FEW_ULP 6.7e-16

/* Finding 1: MeijerG[.., z, r] with r < 1. The exact rewrites handed
 * Power[z, 1/r] -- a principal power -- to HypergeometricU, BesselK and the
 * Bessel normalisation, which read it on the wrong sheet once |arg z| > r pi.
 * References: mpmath 1.4 at 50 digits. */
void test_mg_r_branch() {
    /* the review's repro: the U rewrite at z = -1 + I, r = 1/2 */
    assert_true("Abs[N[MeijerG[{{1/2},{}},{{0,1/3},{}}, -1 + I, 1/2], 30] - "
                "(-4.4545848368873851843 - 5.167156713470246404 I)] < 10^-18");
    assert_true("Abs[N[MeijerG[{{1/2},{}},{{0,1/3},{}}, -2, 1/2], 30] - "
                "(242.12475359566538401 - 139.25972982609483225 I)] < 10^-16");
    /* K with r = 1/4 in the third quadrant: w = -4 on the sheet k = -3, where
     * both powers w^0 and w^(1/3) are real -- a Real machine answer */
    assert_true("Abs[N[MeijerG[{{},{}},{{0,1/3},{}}, -1 - I, 1/4], 30] + "
                "3.1468748543289547059] < 10^-18");
    check_close("MeijerG[{{},{}},{{0,1/3},{}}, -1. - I, 1/4]", -3.1468748543289547059, 0.0, MG_FEW_ULP);
    assert_true("Head[MeijerG[{{},{}},{{0,1/3},{}}, -1. - I, 1/4]] === Real");
    /* the symbolic forms: U / K only for r >= 1 / r >= 1/2, the Slater sum
     * (entire 1F1 / 0F1 terms) otherwise; the Bessel normalisation on the
     * Bessel's own argument */
    assert_true("FreeQ[MeijerG[{{1/2},{}},{{0,1/3},{}}, z, 1/2], HypergeometricU | MeijerG]");
    assert_true("!FreeQ[MeijerG[{{1/2},{}},{{0,1/3},{}}, z, 2], HypergeometricU]");
    assert_true("FreeQ[MeijerG[{{},{}},{{0,1/3},{}}, z, 1/4], BesselK | MeijerG]");
    assert_true("!FreeQ[MeijerG[{{},{}},{{0,1/3},{}}, z, 1/2], BesselK]");
    assert_true("FreeQ[MeijerG[{{},{}},{{1/3},{0}}, z, 1/3], MeijerG]");
    /* every rewrite, every quadrant and the negative axis: the closed form
     * numericized agrees with the arb engine, which carries log z / r */
    const char* shapes[] = {
        "{{1/2},{}},{{0,1/3},{}}",       /* U */
        "{{},{}},{{0,1/3},{}}",          /* K */
        "{{},{}},{{1/3},{0}}",           /* BesselJ normalisation */
        "{{1/3},{}},{{0},{}}",           /* 1F0 */
        "{{1/4},{}},{{0},{1/2}}",        /* 1F1 */
        "{{1/2,1/3},{}},{{0,1/4},{}}",   /* p = q = 2, two 2F1 terms */
        "{{1/2},{1}},{{0},{1/3}}",       /* p = q = 2, one 2F1 term */
    };
    const char* zs[] = { "1 + I", "-1 + I", "-1 - I", "1 - I", "-2", "3 I", "-1/3 - I/4" };
    const char* rs[] = { "1/2", "1/3", "1/4", "2/3", "2" };
    for (size_t a = 0; a < sizeof shapes / sizeof shapes[0]; a++)
        for (size_t b = 0; b < sizeof zs / sizeof zs[0]; b++)
            for (size_t c = 0; c < sizeof rs / sizeof rs[0]; c++) {
                char e[1024];
                snprintf(e, sizeof e,
                         "Module[{g = MeijerG[%s, %s, %s], v}, v = MeijerG[%s, N[%s, 30], %s]; "
                         "FreeQ[g, MeijerG] && Abs[N[g, 25] - v] <= 10^-15 Abs[v]]",
                         shapes[a], zs[b], rs[c], shapes[a], zs[b], rs[c]);
                assert_true(e);
            }
}

/* Finding 2: the points where G has no value. MeijerG[{{0},{}},{{0},{}},-1.]
 * (= 1/(1 + z) at z = -1) returned 0.5 - 8.2e15 I. */
void test_mg_poles() {
    assert_true("MeijerG[{{0},{}},{{0},{}}, -1.] === Indeterminate");
    assert_true("MeijerG[{{0},{}},{{0},{}}, -1] === Indeterminate");
    assert_true("MeijerG[{{0},{}},{{0},{}}, -1`30] === Indeterminate");
    assert_true("N[MeijerG[{{0},{}},{{0},{}}, -1], 30] === Indeterminate");
    assert_true("MeijerG[{{1/2},{}},{{0},{}}, -1.] === Indeterminate");
    /* excess > 1: the singular part vanishes there, Gamma(-1/2) (1 + z)^(1/2) = 0 */
    assert_true("MeijerG[{{3/2},{}},{{0},{}}, -1] === 0");
    assert_true("MeijerG[{{3/2},{}},{{0},{}}, -1.] == 0");
    /* inside the Mellin-Barnes sector (delta = 2): analytic, -Log[z]/(1 - z) -> 1 */
    assert_true("MeijerG[{{0,0},{}},{{0,0},{}}, 1.] == 1");
    assert_true("Head[MeijerG[{{0,0},{}},{{0,0},{}}, 1]] === MeijerG");
    /* delta = 0: the circle separates two different functions */
    assert_true("MeijerG[{{1/2},{1}},{{0},{1/3}}, -1.] === Indeterminate");
    assert_true("MeijerG[{{1/2},{1}},{{0},{1/3}}, I] === Indeterminate");
    assert_true("MeijerG[{{1/2},{1}},{{0},{1/3}}, 3/5 + 4/5 I] === Indeterminate");
    assert_true("MeijerG[{{1/2},{1}},{{0},{1/3}}, 1] === Sqrt[Pi]/Gamma[2/3]");
    assert_true("MeijerG[{{},{1/2,2/3}},{{0,1/5},{}}, 1] === Indeterminate");
    assert_true("MeijerG[{{},{1/2,2/3}},{{0,1/5},{}}, 1.] === Indeterminate");
    /* delta < 0: the whole circle */
    assert_true("MeijerG[{{},{1/2,1/3,1/4}},{{0},{1/5,1/6}}, 1.] === Indeterminate");
    /* r: w = z^2 = -1 is the singular point; w = 1 (z = -1) is not */
    assert_true("MeijerG[{{0},{}},{{0},{}}, 1. I, 1/2] === Indeterminate");
    assert_true("MeijerG[{{0},{}},{{0},{}}, -1., 1/2] == 1/2");
    assert_true("Head[MeijerG[{{0},{}},{{0},{}}, -1., 1/2]] === Real");
    /* the buffer and compiled surfaces answer the same element */
    assert_true("MeijerG[{{0},{}},{{0},{}}, {-1., 0.5, -0.5}] === {Indeterminate, 0.6666666666666666, 2.}");
    assert_true("MeijerG[{{0.},{}},{{0.},{}}, Developer`ToPackedArray[{-1., 0.5, -0.5}]] === "
                "{Indeterminate, 0.6666666666666666, 2.}");
    assert_true("Compile[{{v, _Real, 1}}, MeijerG[{{0.},{}},{{0.},{}}, v]][{-1., 0.5, -0.5}] === "
                "{Indeterminate, 0.6666666666666666, 2.}");
}

/* Finding 3: the log case near |w| = 1 (p = q = 2) ran out of residue terms and
 * took every point to arb, 2.5-5.7 ms each; the 2F1 connection about the
 * singular point is exact there. References: mpmath, 50 digits. */
void test_mg_log_case_unit() {
    const char* g = "MeijerG[{{1/2,1/2},{}},{{0,0},{}}, %s]";
    struct { const char* z; double re, im; } pts[] = {
        { "0.95",  9.996569524530281583, 0.0 },
        { "0.999", 9.8720731910673169459, 0.0 },
        { "1.001", 9.8671383869391139616, 0.0 },
        { "1.05",  9.7495880831086651979, 0.0 },
        { "2.5",   7.747261156238981621, 0.0 },
        { "-0.999", 8.240438862797250121, -8.23855541593236416 },
        { "0.999 I", 9.4853869648874477297, -3.9284116548107180936 },
    };
    for (size_t k = 0; k < sizeof pts / sizeof pts[0]; k++) {
        char e[256];
        snprintf(e, sizeof e, g, pts[k].z);
        check_close(e, pts[k].re, pts[k].im, MG_FEW_ULP);
    }
    check_close("MeijerG[{{},{1/2,1/2}},{{0,1},{}}, 0.999]", 0.25003126172485725655, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{1/3},{3/4}},{{0,1},{}}, 0.999]", 0.80906719276190784824, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{1/3},{3/4}},{{0,1},{}}, 1.001]", 0.80859972444850273639, 0.0, MG_FEW_ULP);
    /* 10^4 points across |w| = 1: 55 s per 10^5 before, ~1 ms now */
    assert_true("First[AbsoluteTiming[MeijerG[{{1/2,1/2},{}},{{0,0},{}}, "
                "0.9 + 0.00002 Range[10^4]];]] < 1.0");
}

/* Finding 4: the Slater terms cancel, and a double sum loses the cancelled bits
 * (up to 239 ulp at G^{2,1}_{1,2}(2.94 | 1/2; 0, 1/3)); past one bit the
 * series is re-summed in double-double, and the p = q = 2, m = 2 shapes use
 * the 2F1 connection. References: mpmath, 50 digits, on the double-rounded
 * parameters the machine path uses. */
void test_mg_accuracy() {
    check_close("MeijerG[{{1/2,1/3},{}},{{0,1/4},{}}, 0.999]", 3.5028768852540426853, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{1/4},{}},{{0,1/2},{1/3}}, 1.001]", 0.1585400067852808288, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{},{}},{{0,1/3,2/3},{}}, -1.]",
                -0.69278461913855186675, -0.41859411159195806589, MG_FEW_ULP);
    check_close("MeijerG[{{},{}},{{0,1/3,2/3},{}}, 0.3]", 0.48688470555349903342, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{1/2},{1}},{{0},{1/3}}, 1.001]", 0.96810277504621013812, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{1/2},{}},{{0,1/3},{}}, 5., 2]", 1.170629139193907723, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{1/2},{}},{{0,1/3},{}}, 2.94]", 1.0475279603792409073, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{},{1/2,2/3}},{{0,1/5},{}}, 0.999]", 1.2339665759578737996, 0.0, MG_FEW_ULP);
    /* the parameter order given does not change a bit on any surface (the
     * buffer path sees the call before the canonical sort, the scalar after) */
    assert_true("With[{xs = Table[0.173 k, {k, 1, 40}]}, "
                "Table[MeijerG[{{1., 1/3}, {}}, {{1/2}, {}}, x], {x, xs}] === "
                "MeijerG[{{1., 1/3}, {}}, {{1/2}, {}}, Developer`ToPackedArray[xs]]]");
}

/* The accuracy above must not cost the speed: a loop over parameters (each
 * call a new plan, the terms cancelling at z = 2) built its re-sum table
 * through arb, ~0.6 ms a call; a double-double Gamma and (on x87) the
 * extended-precision sum bring it to ~5 us. Generous bound: 1001 calls in 0.3 s. */
void test_mg_fresh_parameters_speed() {
    assert_true("First[AbsoluteTiming[Table[MeijerG[{{a},{}},{{0,1/3},{}}, 2.], "
                "{a, 0.0005, 0.9995, 0.001}];]] < 0.3");
    /* and those values within a few ulp (mpmath, 40 digits) */
    check_close("MeijerG[{{0.2505},{}},{{0,1/3},{}}, 2.]", 0.53463572398624946677, 0.0, MG_FEW_ULP);
    check_close("MeijerG[{{0.6005},{}},{{0,1/3},{}}, 2.]", 1.8940644951277300013, 0.0, MG_FEW_ULP);
}

/* Finding 5: real values on the negative axis carried a spurious imaginary
 * part (MeijerG[{{},{}},{{0},{}},-12.] = 162754.79 - 2.4e-10 I). */
void test_mg_negative_axis_real() {
    assert_true("Head[MeijerG[{{},{}},{{0},{}}, -12.]] === Real");
    check_close("MeijerG[{{},{}},{{0},{}}, -12.]", 162754.79141900392081, 0.0, MG_FEW_ULP);
    assert_true("Head[MeijerG[{{1/2},{}},{{0},{}}, -0.5]] === Real");
    assert_true("Head[MeijerG[{{},{}},{{1},{}}, -0.5]] === Real");
    assert_true("Head[MeijerG[{{},{}},{{1},{1/2}}, -0.5]] === Real");
    check_close("MeijerG[{{},{}},{{1},{1/2}}, -0.5]", -0.77197997076739145717, 0.0, MG_FEW_ULP);
    /* a non-integer power stays complex */
    assert_true("Head[MeijerG[{{1/2,1/3},{}},{{0,1/4},{}}, -0.5]] === Complex");
    /* the surfaces agree element for element */
    assert_true("With[{xs = {-12., -3., -0.5, 0.5, 2.}}, "
                "Table[MeijerG[{{},{}},{{0},{}}, x], {x, xs}] === "
                "MeijerG[{{},{}},{{0},{}}, Developer`ToPackedArray[xs]] && "
                "Table[MeijerG[{{},{}},{{0},{}}, x], {x, xs}] === "
                "Compile[{{v, _Real, 1}}, MeijerG[{{},{}},{{0.},{}}, v]][xs]]");
}

/* Finding 6: a TimeConstrained timeout inside the arb fallback unwound through
 * its allocations (4.49 MB over 12 timeouts). The evaluator-free paths run
 * abort-protected and poll the deadline before every arb call, so the timeout
 * is taken between points -- within one arb call of the deadline. (The leak
 * itself is checked with leaks --atExit; this pins the prompt return.) */
void test_mg_timeout() {
    assert_true("First[AbsoluteTiming[r = TimeConstrained[MeijerG[{{1/2,1/2,1/3},{}},"
                "{{0,0,0},{}}, Range[0.9,1.1,0.0005]], 0.05]]] < 3 && r === $Aborted");
    /* and the next call is unaffected */
    check_close("MeijerG[{{},{}},{{0},{}}, -12.]", 162754.79141900392081, 0.0, MG_FEW_ULP);
}

void test_mg_attributes() {
    SymbolDef* d = symtab_get_def("MeijerG");
    ASSERT(d && (d->attributes & ATTR_NUMERICFUNCTION) && (d->attributes & ATTR_PROTECTED));
    ASSERT(!(d->attributes & ATTR_LISTABLE));
    ASSERT(d->docstring != NULL);
    SymbolDef* f = symtab_get_def("FunctionExpand");
    ASSERT(f && (f->attributes & ATTR_PROTECTED) && f->docstring != NULL);
    /* N numericalizes an unevaluated exact call */
    assert_true("MachineNumberQ[N[MeijerG[{{1},{2}},{{2/3,1/5},{4}},3]]]");
    assert_true("NumericQ[MeijerG[{{1},{2}},{{2/3,1/5},{4}},3]]");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_mg_machine_values);
    TEST(test_mg_log_case);
    TEST(test_mg_arbitrary_precision);
    TEST(test_mg_surfaces);
    TEST(test_mg_unit_circle);
    TEST(test_mg_compile);
    TEST(test_mg_unit_circle_jump);
    TEST(test_mg_reductions);
    TEST(test_mg_zero);
    TEST(test_mg_messages);
    TEST(test_mg_derivative);
    TEST(test_mg_series);
    TEST(test_mg_function_expand);
    TEST(test_mg_named_closed_forms);
    TEST(test_mg_function_expand_named);
    TEST(test_mg_r_branch);
    TEST(test_mg_poles);
    TEST(test_mg_log_case_unit);
    TEST(test_mg_accuracy);
    TEST(test_mg_negative_axis_real);
    TEST(test_mg_fresh_parameters_speed);
    TEST(test_mg_timeout);
    TEST(test_mg_attributes);

    printf("All MeijerG tests passed.\n");
    return 0;
}
