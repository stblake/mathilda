/*
 * nint_infinite.c -- NIntegrate: half-line and whole-line ranges (Fourier, contour rotation, sinh-sinh).
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  Oscillatory half lines at WorkingPrecision: contour rotation       *
 * ------------------------------------------------------------------ *
 *
 * An integrand on [a, oo) that is a finite sum of linear-phase groups,
 *     f(x) = sum_j A_j(x) e^(lam_j x),  A_j non-oscillatory,
 * (Sin, Cos and complex exponentials through TrigToExp; BesselJ and BesselY
 * through the scaled Hankel functions, nc_phase.c) is integrated without
 * resolving a single oscillation.  Beyond a base point X0 every group with
 * Im lam != 0 is moved onto the vertical ray X0 + i s t, s = sign(Im lam),
 * where its factor e^(lam x) decays like e^(-|Im lam| t):
 *     int_X0^oo A e^(lam x) dx = i s int_0^oo A(X0 + i s t) e^(lam (X0 + i s t)) dt,
 * exact by Cauchy's theorem when A is analytic and of sub-exponential growth in
 * the quarter plane Re x >= X0, s Im x >= 0.  A group with Im lam = 0 stays on
 * the real axis; [a, X0] is an ordinary finite integral of f.
 *
 * Partial-sum extrapolation between the zeros, the previous route, has no
 * model for several frequencies at once: J_0(x) Cos[x/2] (frequencies 1/2 and
 * 3/2) ran past 100 s at 30 digits; and on a single frequency it stopped near
 * 21 digits.  On the rotated rays exp-sinh converges double-exponentially.
 *
 * Analyticity is established, not assumed: each amplitude may contain only
 * sums, products, the placeholder Bessel K of a linear argument, and powers and
 * logarithms whose base is a numeric constant or a polynomial in x (or a
 * non-negative integer power of an allowed expression).  The polynomials' roots
 * (all of them, complex ones included) are the only possible singularities;
 * X0 is placed to the right of every one, and an integrand with such a root on
 * the real axis inside the range is left to the other rules. */
#define NI_ROT_MAX_GROUPS 16

static bool ni_has_bessel_phase(const Expr* e, const char* var);
static bool ni_rot_ray_run(NiBind* bind, Expr* G, const NiOpts* o, bool mach,
                           mpfr_t re, mpfr_t im, double* err);


typedef struct { double maxre; bool ok; const char* var; int nroots; } NiRotScan;

static void ni_rot_poly_roots(Expr* u, NiRotScan* sc, double a) {
    const char* var = sc->var;
    int deg = ni_numeric_poly_degree(u, var);
    if (deg == 0) return;
    if (deg < 0 || deg > NI_SING_MAX_DEGREE) { sc->ok = false; return; }
    Expr* eq = expr_new_function(expr_new_symbol(SYM_Equal),
                                 (Expr*[]){ expr_copy(u), expr_new_integer(0) }, 2);
    Expr* sol = ni_ev(SYM_Solve, (Expr*[]){ eq, expr_new_symbol(var) }, 2, var);
    if (!sol || sol->type != EXPR_FUNCTION || sol->data.function.head->type != EXPR_SYMBOL
        || sol->data.function.head->data.symbol.name != SYM_List) {
        expr_free(sol); sc->ok = false; return;
    }
    for (size_t j = 0; j < sol->data.function.arg_count && sc->ok; j++) {
        Expr* rs = sol->data.function.args[j];
        Expr* r = (rs->type == EXPR_FUNCTION && rs->data.function.arg_count == 1)
                  ? rs->data.function.args[0] : NULL;
        if (!r || r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) { sc->ok = false; break; }
        Expr* num = numericalize(r->data.function.args[1], numeric_machine_spec());
        double _Complex z;
        if (!num || !ni_to_complex(num, &z)) sc->ok = false;
        else {
            /* a real singularity on the path itself: not this method's */
            if (fabs(cimag(z)) <= 1e-12 * (1.0 + fabs(creal(z))) && creal(z) > a) sc->ok = false;
            if (creal(z) > sc->maxre) sc->maxre = creal(z);
            sc->nroots++;
        }
        expr_free(num);
    }
    expr_free(sol);
}

/* Walk an amplitude: every head must be in the analytic whitelist. */
static void ni_rot_scan(Expr* e, NiRotScan* sc, double a) {
    if (!sc->ok || !e) return;
    if (e->type != EXPR_FUNCTION) return;            /* numbers and symbols */
    if (ni_free_of_var(e, sc->var)) return;         /* a constant subexpression */
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL) { sc->ok = false; return; }
    const char* h = hd->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Plus || h == SYM_Times) {
        for (size_t i = 0; i < n; i++) ni_rot_scan(e->data.function.args[i], sc, a);
        return;
    }
    if (h == SYM_Power && n == 2) {
        Expr* b = e->data.function.args[0];
        Expr* p = e->data.function.args[1];
        if (!ni_free_of_var(p, sc->var)) {
            /* b^(var-dependent): only a constant base, e^(g x) with g analytic */
            if (!ni_free_of_var(b, sc->var)) { sc->ok = false; return; }
            ni_rot_scan(p, sc, a);
            return;
        }
        if (p->type == EXPR_INTEGER && p->data.integer >= 0) { ni_rot_scan(b, sc, a); return; }
        ni_rot_poly_roots(b, sc, a);
        return;
    }
    if (h == SYM_Log && n == 1) { ni_rot_poly_roots(e->data.function.args[0], sc, a); return; }
    if (h == SYM_BesselK && n == 2 && ni_free_of_var(e->data.function.args[0], sc->var)) {
        /* K_nu(w): branch point at w = 0 only; w is linear here */
        ni_rot_poly_roots(e->data.function.args[1], sc, a);
        return;
    }
    /* I_nu(c x + d) with c REAL: entire apart from the branch point at its zero,
     * and |I| ~ e^(c Re x) / Sqrt[x] does not grow along the vertical rays, so
     * an I factor whose real-axis growth the rest of the amplitude cancels
     * (I_nu(x/5) K_nu(x/5), e^-x I_0(x/2)) is sub-exponential on the whole
     * quarter plane.  (A complex slope would grow along the rays: declined.) */
    if (h == SYM_BesselI && n == 2 && ni_free_of_var(e->data.function.args[0], sc->var)
        && ni_numeric_poly_degree(e->data.function.args[1], sc->var) == 1) {
        Expr* c = ni_ev2(SYM_D, expr_copy(e->data.function.args[1]),
                         expr_new_symbol(sc->var), sc->var);
        Expr* cn = c ? numericalize(c, numeric_machine_spec()) : NULL;
        bool real_slope = cn && (cn->type == EXPR_REAL || cn->type == EXPR_INTEGER);
        expr_free(c); expr_free(cn);
        if (!real_slope) { sc->ok = false; return; }
        ni_rot_poly_roots(e->data.function.args[1], sc, a);
        return;
    }
    sc->ok = false;
}

/* int over the ray X0 + i s t (s = +-1) of A e^(lam x), or, for s = 0, over the
 * real half line [X0, oo), at the working precision; adds into (re, im). */
static bool ni_rot_ray(NiBind* bind, const char* var, Expr* A, Expr* lam, int64_t X0, int s,
                       const NiOpts* o, bool mach, mpfr_t re, mpfr_t im, double* err) {
    ni_bind_clear_temp(symtab_get_def(var));
    Expr* X0e = expr_new_integer(X0);
    Expr* z = s ? ni_ev2(SYM_Plus, expr_copy(X0e),
                         ni_ev2(SYM_Times, expr_new_integer(s),
                                ni_ev2(SYM_Times, expr_new_symbol(SYM_I), expr_new_symbol(var), var),
                                var), var)
                : ni_ev2(SYM_Plus, expr_copy(X0e), expr_new_symbol(var), var);
    expr_free(X0e);
    Expr* Az = ni_ev(SYM_ReplaceAll, (Expr*[]){ expr_copy(A),
                     expr_new_function(expr_new_symbol(SYM_Rule),
                                       (Expr*[]){ expr_new_symbol(var), expr_copy(z) }, 2) },
                     2, var);
    Expr* ph = ni_ev2(SYM_Power, expr_new_symbol(SYM_E), ni_ev2(SYM_Times, expr_copy(lam), z, var), var);
    Expr* G = ni_ev2(SYM_Times, Az, ph, var);
    if (s) G = ni_ev2(SYM_Times, ni_ev2(SYM_Times, expr_new_integer(s), expr_new_symbol(SYM_I), var),
                      G, var);
    if (!G) return false;
    /* The ray integrand decays exponentially: its far samples underflow (an
     * arbitrary-precision e^(-1000 t) at t = 10^3), which is the 0 the rule
     * expects, not a General::unfl for the user.  Silenced and unseen by
     * Check[] (the fired count is restored). */
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    bool rok = ni_rot_ray_run(bind, G, o, mach, re, im, err);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);
    expr_free(G);
    return rok;
}

static bool ni_rot_ray_run(NiBind* bind, Expr* G, const NiOpts* o, bool mach,
                           mpfr_t re, mpfr_t im, double* err) {
    if (mach) {
        /* machine rays (no Bessel factor): the ray integrand decays
         * exponentially, exp-sinh settles it to the double's precision; its
         * own context, so a far sample that underflows into an arbitrary
         * precision number does not void the caller's machine pass */
        NiContext rcx;
        ni_context_init(&rcx);
        NiCtx gc;
        ni_ctx_init(&gc, G, bind, numeric_machine_spec(), &rcx);
        gc.ac_enabled = true;
        double _Complex v; double e = INFINITY;
        bool conv = dequad_halfline_machine(ni_sample_machine, &gc, 0.0, NI_MACHINE_MIN_RELTOL,
                                            NI_DE_LEVELS_AUTO, &v, &e);
        bool ok = isfinite(creal(v)) && isfinite(cimag(v));
        if (ok) {
            mpfr_t t;
            mpfr_init2(t, mpfr_get_prec(re));
            mpfr_set_d(t, creal(v), MPFR_RNDN); mpfr_add(re, re, t, MPFR_RNDN);
            mpfr_set_d(t, cimag(v), MPFR_RNDN); mpfr_add(im, im, t, MPFR_RNDN);
            mpfr_clear(t);
            *err += e;
        }
        autocompiled_free(gc.ac);
        autocompiled_free(gc.ac_prec);
        return ok && conv;
    }
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
    NiCtx gc;
    ni_ctx_init(&gc, G, bind, sp, o->cx);
    gc.ac_enabled = true;
    mpfr_t a0, rr, ri;
    mpfr_inits2(o->bits, a0, rr, ri, (mpfr_ptr)0);
    mpfr_set_zero(a0, 1);
    double e = INFINITY;
    bool conv = dequad_halfline_mpfr(ni_sample_mpfr, &gc, a0, o->bits, ni_mpfr_reltol(o) * 1e-2,
                                     ni_mpfr_levels(o), rr, ri, &e);
    bool ok = mpfr_number_p(rr) && mpfr_number_p(ri);
    if (ok) {
        mpfr_add(re, re, rr, MPFR_RNDN);
        mpfr_add(im, im, ri, MPFR_RNDN);
        *err += e;
    }
    mpfr_clears(a0, rr, ri, (mpfr_ptr)0);
    autocompiled_free(gc.ac);
    autocompiled_free(gc.ac_prec);
    return ok && conv;
}

/* Returns true with (re, im, *abserr) set when the rotation applied and
 * converged; false (nothing usable written) otherwise.  ctx is the half-line
 * context (affine, unreflected), bind its variable frame. */
static bool ni_try_rotated_halfline_mpfr(NiCtx* ctx, NiBind* bind, Expr* body, const char* var,
                                         double a, const NiOpts* o, NiCtx* mach,
                                         mpfr_t re, mpfr_t im, double* abserr) {
    if (!nc_has_phase(body, var)) return false;
    ni_bind_clear_temp(symtab_get_def(var));
    double nchk = (a > 0.0 ? a : 0.0) + 1.0;
    bool bad = false;
    Expr* hk = nc_bessel_to_hankel(body, var, nchk, &bad);
    if (bad || !hk) { expr_free(hk); return false; }
    Expr* ex = ni_ev(SYM_Expand, (Expr*[]){ ni_ev(SYM_TrigToExp, (Expr*[]){ hk }, 1, var) }, 1, var);
    if (!ex) return false;
    Expr* lams[NI_ROT_MAX_GROUPS];
    double _Complex lamd[NI_ROT_MAX_GROUPS];
    Expr* amps[NI_ROT_MAX_GROUPS];
    int ng = 0;
    bool ok = true;
    Expr* const* ts; Expr* one[1]; size_t nt;
    if (ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL
        && ex->data.function.head->data.symbol.name == SYM_Plus) {
        ts = ex->data.function.args; nt = ex->data.function.arg_count;
    } else { one[0] = ex; ts = one; nt = 1; }
    for (size_t i = 0; i < nt && ok; i++) {
        Expr* lam = NULL;
        Expr* f = nc_strip_phase(ts[i], var, &lam);
        double _Complex ld = 0.0;
        Expr* ln = lam ? numericalize(lam, numeric_machine_spec()) : NULL;
        bool lok = ln && ni_to_complex(ln, &ld);
        expr_free(ln);
        if (!f || !lok || creal(ld) > 1e-12) { expr_free(f); expr_free(lam); ok = false; break; }
        int j = 0;
        for (; j < ng; j++) if (cabs(lamd[j] - ld) <= 1e-12 * (1.0 + cabs(ld))) break;
        if (j == ng) {
            if (ng == NI_ROT_MAX_GROUPS) { expr_free(f); expr_free(lam); ok = false; break; }
            lams[ng] = lam; lamd[ng] = ld; amps[ng] = f; ng++;
        } else {
            expr_free(lam);
            amps[j] = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ amps[j], f }, 2);
        }
    }
    expr_free(ex);
    int nosc = 0;
    NiRotScan sc; sc.maxre = -INFINITY; sc.ok = ok; sc.var = var; sc.nroots = 0;
    for (int j = 0; j < ng && sc.ok; j++) {
        Expr* ae = nc_hankel_expand(amps[j]);
        expr_free(amps[j]);
        amps[j] = ni_ev(SYM_Together, (Expr*[]){ ae }, 1, var);  /* poles show as denominators */
        if (!amps[j]) { sc.ok = false; break; }
        ni_rot_scan(amps[j], &sc, a);
        if (fabs(cimag(lamd[j])) > 1e-12) nosc++;
    }
    bool done = false;
    if (sc.ok && nosc > 0) {
        /* The rays start at the range's own start when nothing forces them
         * farther out: no singularity of an amplitude to pass (sc.maxre) and
         * no Bessel factor (whose Hankel form holds from nchk on).  Starting
         * at a + 1 put a finite piece [a, a + 1] in front, which for a high
         * frequency (Cos[1000 x] Exp[-x]: 160 periods) cost far more at the
         * working precision than the rays themselves. */
        double x0 = a;
        if (isfinite(sc.maxre) && sc.maxre + 1.0 > x0) x0 = sc.maxre + 1.0;
        if (ni_has_bessel_phase(body, var) && x0 < nchk) x0 = nchk;
        int64_t X0 = (int64_t)ceil(x0);
        long bits = o->bits;
        mpfr_t tr, ti, pr, pi;
        mpfr_inits2(bits, tr, ti, pr, pi, (mpfr_ptr)0);
        mpfr_set_zero(tr, 1); mpfr_set_zero(ti, 1);
        double err = 0.0;
        bool all = true;
        /* [a, X0]: the integrand itself */
        if ((double)X0 > a && mach) {
            /* machine rays: the finite piece by the machine cascade */
            NiOpts mo = *o;
            mo.prec_mpfr = false;
            NiAtt fa = ni_core_finite(mach, a, (double)X0, &mo);
            if (!fa.have || !fa.conv) all = false;
            else {
                mpfr_set_d(pr, creal(fa.val), MPFR_RNDN); mpfr_add(tr, tr, pr, MPFR_RNDN);
                mpfr_set_d(pi, cimag(fa.val), MPFR_RNDN); mpfr_add(ti, ti, pi, MPFR_RNDN);
                err += fa.err;
            }
        } else if ((double)X0 > a) {
            double ferr = 0.0;
            if (!ni_mpfr_finite(ctx, a, (double)X0, o, pr, pi, &ferr)) all = false;
            if (!mpfr_number_p(pr) || !mpfr_number_p(pi)) all = false;
            else { mpfr_add(tr, tr, pr, MPFR_RNDN); mpfr_add(ti, ti, pi, MPFR_RNDN); err += ferr; }
        }
        for (int j = 0; j < ng && all; j++) {
            int s = cimag(lamd[j]) > 1e-12 ? 1 : cimag(lamd[j]) < -1e-12 ? -1 : 0;
            if (!ni_rot_ray(bind, var, amps[j], lams[j], X0, s, o, mach != NULL, tr, ti, &err))
                all = false;
        }
        if (all) {
            mpfr_set(re, tr, MPFR_RNDN); mpfr_set(im, ti, MPFR_RNDN);
            *abserr = err;
            done = true;
        }
        mpfr_clears(tr, ti, pr, pi, (mpfr_ptr)0);
    }
    for (int j = 0; j < ng; j++) { expr_free(lams[j]); expr_free(amps[j]); }
    return done;
}

/* True when e contains a BesselJ / BesselY whose argument depends on var: the
 * oscillation is hidden inside the function, so the machine path's
 * integrate-between-the-zeros + Wynn fallback has no model for it. */
static bool ni_has_bessel_phase(const Expr* e, const char* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL
        && (hd->data.symbol.name == SYM_BesselJ || hd->data.symbol.name == SYM_BesselY)
        && e->data.function.arg_count == 2
        && !ni_free_of_var(e->data.function.args[1], var))
        return true;
    if (ni_has_bessel_phase(hd, var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ni_has_bessel_phase(e->data.function.args[i], var)) return true;
    return false;
}

/* Machine-precision entry to the contour rotation above, for an integrand on
 * [a, oo) with a Bessel J / Y factor of a linear argument.
 *
 * Products of Bessel functions carry several frequencies at once
 * (J_mu(x) J_nu(x) has e^(+-2ix) and a non-oscillating part; J(ax) J(bx) has
 * a+b and |a-b|): the zero-to-zero partial sums of the machine fallback mix
 * them and Wynn's epsilon then converges to the wrong limit or not at all --
 * Int J_{7/4}(7x/4) J_{3/4}(7x/4) came out 0.630 for 2/7, J_0 J_1 0.5205 for
 * 1/2, J_3 J_0 -0.49947 for -1/2 with no message.  The rotation integrates
 * each Hankel group on its own ray, where it decays exponentially; it runs at
 * a modest MPFR precision (~24 digits) and the result is rounded to machine
 * precision.  The same holds for a product of circular functions of several
 * frequencies (J_{1/2} J_{3/2} evaluates to one: 0.49989 for 1/2, silently),
 * which is tried (bessel_only false) only once exp-sinh has failed, so the
 * integrands exp-sinh already handles keep their path.  A real integrand's
 * value is real: the rotated rays leave a rounding-level imaginary part,
 * dropped when it is below the error estimate.  Declines (false, nothing
 * written) when the integrand is not of the supported form, leaving the
 * machine cascade unchanged. */
/* The integrand is real on the half line, judged at a few sample points (the
 * machine context `rc`, real abscissae).  Used only to drop a rounding-level
 * imaginary part, so a false "complex" merely keeps it. */
static bool ni_samples_real(NiCtx* rc, double a) {
    static const double off[3] = { 0.613, 2.297, 7.91 };
    for (int i = 0; i < 3; i++) {
        double _Complex v;
        if (!ni_sample_machine(rc, a + off[i], &v) || cimag(v) != 0.0) return false;
    }
    return true;
}

static bool ni_try_rotated_halfline_machine(NiCtx* rc, NiBind* bind, Expr* body,
                                            const char* var,
                                            double a, const NiOpts* o, bool bessel_only,
                                            double _Complex* val, double* abserr) {
    if (bessel_only ? !ni_has_bessel_phase(body, var) : !nc_has_phase(body, var))
        return false;
    NiOpts mo = *o;
    mo.prec_mpfr = true;
    mo.target_bits = 80;     /* ~24 digits, asked for 14 (a machine result) */
    mo.bits = 112;
    if (!(mo.prec_goal > 0.0)) mo.prec_goal = 14.0;
    mo.pre_body = NULL;
    mo.exact_body = NULL;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = mo.bits;
    NiCtx mctx;
    ni_ctx_init(&mctx, body, bind, sp, o->cx);
    mctx.ac_enabled = true;
    mpfr_t re, im;
    mpfr_inits2(mo.bits, re, im, (mpfr_ptr)0);
    double err = INFINITY;
    /* machine rays and finite piece unless a Bessel factor is involved:
     * its Hankel expansion is evaluated at the modest MPFR precision */
    NiCtx* mach = ni_has_bessel_phase(body, var) ? NULL : rc;
    bool conv = ni_try_rotated_halfline_mpfr(&mctx, bind, body, var, a, &mo, mach, re, im, &err);
    if (conv) {
        double vr = mpfr_get_d(re, MPFR_RNDN), vi = mpfr_get_d(im, MPFR_RNDN);
        conv = isfinite(vr) && isfinite(vi) && isfinite(err);
        if (conv && vi != 0.0 && fabs(vi) <= err + 1e-15 * fabs(vr)
            && ni_samples_real(rc, a))
            vi = 0.0;
        if (conv) { *val = vr + I * vi; *abserr = err; }
    }
    mpfr_clears(re, im, (mpfr_ptr)0);
    autocompiled_free(mctx.ac);
    autocompiled_free(mctx.ac_prec);
    return conv;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Narrow peaks on an infinite range (machine precision)              *
 * ------------------------------------------------------------------ *
 *
 * Exp-sinh and sinh-sinh place their first nodes at offsets of order 1 from
 * the origin of the map and spread them geometrically: a peak of width 1 at
 * x = 100 (Exp[-(x - 100)^2] on the whole line) falls between two nodes at
 * every level, every sample is 0, and the levels agree on 0.  A peak read off
 * the integrand (ni_peak_features) that is narrow against its distance from
 * the map origin becomes a split point instead: each tail is an exp-sinh
 * half line STARTED at the peak (its nodes cluster double-exponentially at
 * the start, on every scale), and a stretch between two points is a finite
 * range with the peaks' breakpoint ladders (ni_core_finite). */
#define NI_INF_PEAKS 8

/* The split points in x of the narrow peaks inside (lo, hi) (lo, hi may be
 * infinite), sorted; their count. */
static int ni_inf_cuts(Expr* body, const char* var, double lo, double hi,
                       double* cuts) {
    double cs[NI_INF_PEAKS], ws[NI_INF_PEAKS];
    int np = ni_peak_features(body, var, cs, ws, NI_INF_PEAKS);
    int n = 0;
    bool narrow = false;
    double org = isfinite(lo) ? lo : (isfinite(hi) ? hi : 0.0);
    for (int i = 0; i < np; i++) {
        double c = cs[i], w = ws[i];
        if (!(c > lo && c < hi)) continue;
        /* narrow against its distance from the origin of the map, or on the
         * scale of the map's first nodes */
        if (w < 0.125 * fmax(fabs(c - org), 1.0)) narrow = true;
        cuts[n++] = c;
    }
    /* Once the range is split, every peak is a cut: a broad one next to the
     * origin (Exp[-(x - 3)^2] beside a narrow peak at 500) would otherwise sit
     * inside a half line started hundreds of widths away from it. */
    if (!narrow) return 0;
    qsort(cuts, (size_t)n, sizeof(double), ni_dbl_cmp);
    return n;
}

/* Integral over (lo, hi) (one end or both infinite) split at cuts[0..n-1]:
 * an infinite end is an exp-sinh half line started at the outermost point,
 * a stretch between finite points a finite range.  ctx's map is used and
 * restored.  false when a piece has no estimate. */
static bool ni_inf_split_machine(NiCtx* ctx, double lo, double hi, const double* cuts,
                                 int n, const NiOpts* o, double reltol,
                                 double _Complex* val, double* err, bool* conv) {
    double _Complex sc = ctx->x_scale, sh = ctx->x_shift;
    double ea = ctx->ep_lo, eb = ctx->ep_hi;
    double _Complex tot = 0.0;
    double terr = 0.0;
    bool allc = true, ok = true;
    double pts[NI_INF_PEAKS + 2];
    int np = 0;
    if (isfinite(lo)) pts[np++] = lo;
    for (int i = 0; i < n; i++) pts[np++] = cuts[i];
    if (isfinite(hi)) pts[np++] = hi;
    /* the finite stretches, on the plain axis */
    ctx->x_scale = 1.0; ctx->x_shift = 0.0;
    for (int i = 0; i + 1 < np && ok; i++) {
        ctx->ep_lo = pts[i]; ctx->ep_hi = pts[i + 1];
        NiAtt r = ni_core_finite(ctx, pts[i], pts[i + 1], o);
        if (!r.have) { ok = false; break; }
        tot += r.val; terr += r.err;
        if (!r.conv) allc = false;
    }
    ctx->ep_lo = ea; ctx->ep_hi = eb;
    /* the infinite tails, exp-sinh from the outermost points */
    for (int side = -1; side <= 1 && ok; side += 2) {
        if (side < 0 && isfinite(lo)) continue;
        if (side > 0 && isfinite(hi)) continue;
        ctx->x_scale = (double)side;
        ctx->x_shift = side < 0 ? pts[0] : pts[np - 1];
        double _Complex v; double e;
        bool c = dequad_halfline_machine(ni_sample_machine, ctx, 0.0, reltol,
                                         ni_de_levels(o), &v, &e);
        if (!isfinite(creal(v)) || !isfinite(cimag(v))) { ok = false; break; }
        tot += v; terr += e;
        if (!c) allc = false;
    }
    ctx->x_scale = sc; ctx->x_shift = sh;
    if (!ok) return false;
    *val = tot; *err = terr; *conv = allc;
    return true;
}

/* Every exp-sinh / sinh-sinh sample was 0 and no peak was read off the
 * integrand: probe |f| on a log-spaced grid of offsets 10^-6 .. 10^8 from the
 * map origin (both signs for the whole line) for a point where it is not 0,
 * to be split at like a peak.  1 with *cut set when one is found, else 0. */
static int ni_inf_zero_probe(NiCtx* ctx, double lo, double hi, double* cut) {
    double _Complex sc = ctx->x_scale, sh = ctx->x_shift;
    ctx->x_scale = 1.0; ctx->x_shift = 0.0;
    double org = isfinite(lo) ? lo : (isfinite(hi) ? hi : 0.0);
    double best = 0.0, bx = 0.0;
    arith_warnings_mute_push();
    for (int k = 0; k <= 1400; k++) {
        double d = pow(10.0, -6.0 + 0.01 * k);
        for (int side = -1; side <= 1; side += 2) {
            double x = org + side * d;
            if (!(x > lo && x < hi)) continue;
            double _Complex v;
            if (ni_sample_machine(ctx, x, &v) && cabs(v) > best) { best = cabs(v); bx = x; }
        }
    }
    arith_warnings_mute_pop();
    ctx->x_scale = sc; ctx->x_shift = sh;
    if (!(best > 0.0)) return 0;
    *cut = bx;
    return 1;
}

/* ------------------------------------------------------------------ *
 *  Evaluation budget of the machine half-line cascade                 *
 * ------------------------------------------------------------------ *
 *
 * The half-line rules sample ever farther out (exp-sinh to x ~ e^700, the
 * lobe rule to its 600th zero), and an integrand whose evaluation cost grows
 * without bound there -- Sin[Exp[x]] at x = 6.6e6 is the sine of an MPFR
 * number of 10^7 exponent bits, 2.7 s, and the next exp-sinh node is at
 * x = 4e18 -- ran for ever.  Two bounds, both through this sampler:
 *   - a horizon: a sample beyond NI_HL_FAR of the start that costs more than
 *     NI_HL_SLOW seconds and NI_HL_GROWTH times the first sample (a cost that
 *     GREW: an integrand slow everywhere, a nested NIntegrate, is not cut)
 *     marks its abscissa, and no sample at or beyond it is taken (the rule
 *     then sees a failed sample: the tail is cut there);
 *   - a wall-clock budget of NI_HL_BUDGET seconds for the whole cascade, read
 *     every 16 samples, after which every sample is declined and the result
 *     is reported unconverged (NIntegrate::slwcon).
 * A phase the symbolic substitution can take (ni_try_phase_substitution)
 * never gets here; this is the backstop for one it cannot. */
#define NI_HL_FAR     1e3
#define NI_HL_SLOW    0.05
#define NI_HL_GROWTH  100.0
#define NI_HL_BUDGET  30.0

typedef struct {
    NiCtx* c;
    double a;          /* start of the half line (sampling variable)   */
    double t0;         /* cascade start (mth_mono_seconds)               */
    double horizon;    /* |u - a| at or beyond which no sample is taken */
    double base;       /* cost of the first sample (-1: not yet taken)  */
    unsigned long n;
    bool exhausted;    /* the wall-clock budget ran out                 */
} NiHlBudget;

static bool ni_hl_sample(void* vp, double u, double _Complex* out) {
    NiHlBudget* b = (NiHlBudget*)vp;
    if (b->exhausted) return false;
    double d = fabs(u - b->a);
    if (d >= b->horizon) return false;
    bool far = d > NI_HL_FAR * (1.0 + fabs(b->a));
    bool first = b->base < 0.0;
    bool timed = far || first || ((++b->n & 15u) == 0);
    double w0 = timed ? mth_mono_seconds() : 0.0;
    bool ok = ni_sample_machine(b->c, u, out);
    if (timed) {
        double w1 = mth_mono_seconds();
        if (first) b->base = w1 - w0;
        else if (far && w1 - w0 > NI_HL_SLOW && w1 - w0 > NI_HL_GROWTH * b->base)
            b->horizon = d;
        if (w1 - b->t0 > NI_HL_BUDGET) b->exhausted = true;
    }
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Algebraic tails: the logarithmic substitution                      *
 * ------------------------------------------------------------------ *
 *
 * An integrand decaying like x^-p, p just above 1 (1/x^1.01 on [1, oo)),
 * has a share 100 X^-0.01 of its integral beyond X: still 0.1 past the
 * largest double.  No rule sampling x can reach it (NIntegrate returned
 * 99.91 for 100, warned).  In s = Log[x] the same tail is e^(-(p - 1) s), an
 * exponential decay on the scale 1/(p - 1) that exp-sinh resolves to machine
 * precision -- provided the integrand is rewritten symbolically, so that
 * (E^s)^-1.01 E^s becomes E^(-0.01 s) instead of an overflow at s = 710.
 * Taken for a non-oscillatory integrand only, after the half-line cascade
 * failed, and kept only when it converges; [a, 1] (a <= 0) stays a finite
 * range.  Its samples run in a context of their own: one that still leaves
 * the double range is a decline, not an escalation of the caller's pass. */
static bool ni_try_log_tail(NiCtx* ctx, Expr* body, const char* var, double a,
                            const NiOpts* o, double reltol,
                            double _Complex* val, double* err) {
    double c = (a > 0.0) ? a : 1.0;
    Expr* ex = ni_ev2(SYM_Power, expr_new_symbol(SYM_E), expr_new_symbol(var), var);
    Expr* sub = ni_ev2(SYM_ReplaceAll, expr_copy(body),
                       ni_ev2(SYM_Rule, expr_new_symbol(var), expr_copy(ex), var), var);
    Expr* b2 = sub ? ni_ev2(SYM_Times, sub, ex, var) : NULL;
    if (!sub) expr_free(ex);
    if (!b2) return false;
    /* (E^s)^p -> E^(p s): exact for real s, and what keeps the samples in
     * the double range (the evaluator keeps (E^s)^p as it stands, rightly for
     * a complex s) */
    {
        Expr* pp = expr_new_symbol("NIntegrate`Private`p");
        Expr* pat = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_new_symbol(SYM_E), expr_new_symbol(var) }, 2),
                       expr_new_function(expr_new_symbol(SYM_Pattern),
                           (Expr*[]){ expr_copy(pp),
                                      expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2) }, 2);
        Expr* rhs = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_new_symbol(SYM_E),
                       expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_copy(pp), expr_new_symbol(var) }, 2) }, 2);
        expr_free(pp);
        Expr* rule = expr_new_function(expr_new_symbol(SYM_RuleDelayed), (Expr*[]){ pat, rhs }, 2);
        b2 = ni_ev2(SYM_ReplaceAll, b2, rule, var);
        if (!b2) return false;
    }
    NiContext lcx;
    ni_context_init(&lcx);
    NiCtx lc;
    ni_ctx_init(&lc, b2, ctx->bind, numeric_machine_spec(), &lcx);
    lc.ac_enabled = true;
    double _Complex v = 0.0; double e = INFINITY;
    bool conv = dequad_halfline_machine(ni_sample_machine, &lc, log(c), reltol,
                                        ni_de_levels(o), &v, &e);
    autocompiled_free(lc.ac);
    autocompiled_free(lc.ac_prec);
    expr_free(b2);
    if (!conv || lcx.beyond || !isfinite(creal(v)) || !isfinite(cimag(v))) return false;
    if (a < c) {
        NiAtt f = ni_core_finite(ctx, a, c, o);
        if (!f.have || !f.conv) return false;
        v += f.val; e += f.err;
    }
    *val = v; *err = e;
    return true;
}

bool ni_osc_divergent(Expr* body, const char* var, double a, bool reflect,
                      const NiOpts* o, double* lobe) {
    *lobe = NAN;
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.ac_enabled = true;
    if (reflect) ctx.x_scale = -1.0;
    /* the screen's samples are internal probes: an overflow far out is the
     * screen's own business, not a reason to re-run the call in MPFR */
    bool beyond = o->cx->beyond;
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    int r = osc_tail_divergent_machine(ni_sample_machine, &ctx, a, lobe);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    o->cx->beyond = beyond;
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    return r == 1;
}

Expr* ni_run_1d_halfline(Expr* body, const char* var, double a,
                                bool reflect, double sign, const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.ac_enabled = true;
    if (reflect) ctx.x_scale = -1.0;

#ifdef USE_MPFR
    if (o->prec_mpfr) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        long bits = o->bits;
        mpfr_t am, re, im;
        mpfr_init2(am, bits); mpfr_init2(re, bits); mpfr_init2(im, bits);
        ni_endpoint_mpfr(o, a, am);
        double abserr;
        double mreltol = ni_mpfr_reltol(o);
        /* The oscillatory rules below are asked for the working precision
         * less 2 digits, not the Automatic PrecisionGoal (WP - 10): a
         * double-exponential level doubles the digits and a Wynn lobe adds a
         * fixed number, so the last eight digits cost a level or a few lobes,
         * and the result then carries the precision it is labelled with
         * (Sin[x]/x at WorkingPrecision -> 30 had 20 correct digits,
         * Cos[x]/(1 + x^2) 18). */
        double oreltol = mreltol;
        if (!(o->prec_goal > 0.0)) {
            double t = pow(10.0, -(ni_wp_digits(o) - 2.0));
            if (t < oreltol && t > 0.0) oreltol = t;
        }
        /* Geometry ctx: the zero-finding for the oscillatory fallback needs only
         * a few correct digits, so it samples at machine precision — a shallow
         * copy of ctx with the machine spec (borrowed pointers, never freed). */
        NiCtx gctx = ctx;
        gctx.spec = numeric_machine_spec();
        bool conv = false;
        /* the cascade's samples are internal: an MPFR exponential that
         * underflows far out (a complex-decaying integrand) is the 0 the rule
         * expects, not a General::unfl for the user (silenced, and restored
         * out of Check's sight) */
        unsigned long hl_fired = mth_msg_fired_count();
        mth_msg_suppress_push();

        /* Fast path: a well-aligned Fourier integrand ∫_0^∞ amp·{sin|cos}(ωx) dx
         * is done by the Ooura–Mori double-exponential rule, whose nodes fall on
         * the oscillation's zeros — a few thousand samples reach hundreds of
         * digits, where integrate-between-the-zeros + Wynn needs one costly
         * high-precision panel per half-period. */
        if ((NI_AUTO_OSC(o) || o->method == NI_LEVIN)
            && !reflect && sign > 0.0 && a == 0.0) {
            OscDeKind fkind; double fomega;
            if (ni_fourier_detect(body, var, &fkind, &fomega))
                conv = oscde_fourier_mpfr(ni_sample_mpfr, &ctx, fomega, fkind,
                                          bits, oreltol, 16, re, im, &abserr);
        }
        /* Any other sum of linear-phase groups (several frequencies, Bessel
         * factors): rotate each group off the real axis. */
        if (!conv && NI_AUTO_OSC(o) && !reflect)
            conv = ni_try_rotated_halfline_mpfr(&ctx, &bind, body, var, a, o, NULL, re, im, &abserr);

        /* A narrow or far-off-centre feature (exp(-x^2 - b/x^2), x^n e^-x,
         * a Lorentzian peak): the exp-sinh rule recentred on it (denint.h). */
        if (!conv && o->method == NI_AUTO)
            conv = ni_mpfr_rc(&ctx, DEN_RC_HALFLINE, am, NULL, o, 0, re, im, &abserr) == 1;
        if (!conv && o->method == NI_LEVIN) {
            conv = osc_integrate_mpfr(ni_sample_machine, &gctx, ni_sample_mpfr, &ctx,
                                      a, bits, oreltol, NI_OSC_HALFLINE_LOBES, ni_mpfr_levels(o),
                                      re, im, &abserr);
        } else if (!conv) {
            conv = dequad_halfline_mpfr(ni_sample_mpfr, &ctx, am, bits,
                                        mreltol, ni_mpfr_levels(o),
                                        re, im, &abserr);
            /* Oscillatory fallback: a slowly-decaying oscillatory tail
             * (x Sin[x]/(x^2+a), Bessel functions, …) defeats exp-sinh at any
             * precision.  Integrate between the zeros and accelerate the partial
             * sums with the MPFR Wynn epsilon — the high-precision counterpart of
             * the machine path's fallback. */
            if (!conv && NI_AUTO_OSC(o)) {
                mpfr_t ore, oim;
                mpfr_init2(ore, bits); mpfr_init2(oim, bits);
                double oerr;
                if (osc_integrate_mpfr(ni_sample_machine, &gctx, ni_sample_mpfr, &ctx,
                                       a, bits, oreltol, NI_OSC_HALFLINE_LOBES, ni_mpfr_levels(o),
                                       ore, oim, &oerr)) {
                    mpfr_set(re, ore, MPFR_RNDN); mpfr_set(im, oim, MPFR_RNDN);
                    abserr = oerr; conv = true;
                }
                mpfr_clears(ore, oim, (mpfr_ptr)0);
            }
        }
        mth_msg_suppress_pop();
        mth_msg_fired_restore(hl_fired);
        ni_bind_restore(&bind);
        Expr* out = ni_mpfr_result(re, im, sign, conv, abserr, o);
        mpfr_clears(am, re, im, (mpfr_ptr)0);
        autocompiled_free(ctx.ac);        /* MPFR branch returns here, before the */
        autocompiled_free(ctx.ac_prec);   /* machine-path free at the function end */
        return out;
    }
#endif

    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    double _Complex val = 0.0; double abserr = INFINITY;
    bool conv = false, done = false, zero = false;
    NiHlBudget hb = { &ctx, a, mth_mono_seconds(), INFINITY, -1.0, 0, false };
    /* the range in x: [a, oo), or (-oo, -a] through the reflection x = -u */
    double xlo = reflect ? -INFINITY : a, xhi = reflect ? -a : INFINITY;
    double cuts[NI_INF_PEAKS];
    int ncut = (o->method == NI_AUTO) ? ni_inf_cuts(body, var, xlo, xhi, cuts) : 0;
    if (ncut > 0)
        done = ni_inf_split_machine(&ctx, xlo, xhi, cuts, ncut, o, reltol, &val, &abserr, &conv);
    /* A well-aligned Fourier integrand amp(x) {Sin|Cos}[w x] on [0, oo): the
     * Ooura-Mori rule, as on the MPFR path.  Exp-sinh cannot converge on an
     * oscillatory tail, so the cascade below spent every one of its levels
     * (some 3 x 10^4 samples) before integrating between the zeros; this rule
     * needs a few hundred.  Declines (falls through) when it does not settle. */
    /* The samples of the machine cascade are internal probes: an exponent
     * that underflows far out on the half line (Exp[-x] at x = 10^300 in
     * Cos[1000 x] Exp[-x]) is a 0, not a General::unfl for the user. */
    arith_warnings_mute_push();
    bool fourier = false;
    if (!done && (NI_AUTO_OSC(o) || o->method == NI_LEVIN)
        && !reflect && sign > 0.0 && a == 0.0) {
        OscDeKind fkind; double fomega;
        if (ni_fourier_detect(body, var, &fkind, &fomega)) {
            fourier = true;
            conv = oscde_fourier_machine(ni_hl_sample, &hb, fomega, fkind,
                                         reltol, 12, 200000, &val, &abserr);
        }
    }
#ifdef USE_MPFR
    /* A Bessel J / Y factor (often a product of several): rotate each Hankel
     * group off the real axis (see ni_try_rotated_halfline_machine).  A
     * Fourier integrand Ooura-Mori did not settle -- an amplitude decaying
     * fast against the frequency, Cos[1000 x] Exp[-x], where its nodes, spaced
     * Pi/omega, need ~10^4 per level to reach the decay -- is rotated too, at
     * once: on the ray its factor e^(i omega x) decays like e^(-omega t), and
     * the exp-sinh and lobe rules below could only grind through the
     * oscillation. */
    if (!done && !conv && NI_AUTO_OSC(o) && !reflect)
        conv = ni_try_rotated_halfline_machine(&ctx, &bind, body, var, a, o,
                                               !(fourier || (!ni_body_nonoscillatory(body, var)
                                                             && nc_has_phase(body, var))),
                                               &val, &abserr);
#endif
    if (conv || done) {
        /* done */
    } else if (o->method == NI_LEVIN) {
        conv = osc_integrate_machine(ni_hl_sample, &hb, a, 0.0, true,
                                     reltol, NI_OSC_HALFLINE_LOBES, &val, &abserr);
    } else {
        conv = dequad_halfline_machine_ex(ni_hl_sample, &hb, a, reltol,
                                          ni_de_levels(o), o->min_recursion, &val,
                                          &abserr, &zero);
        /* every sample 0: look for the integrand's support (see
         * ni_inf_zero_probe) and split there */
        double cut;
        if (zero && o->method == NI_AUTO && ni_inf_zero_probe(&ctx, xlo, xhi, &cut)
            && ni_inf_split_machine(&ctx, xlo, xhi, &cut, 1, o, reltol, &val, &abserr, &conv))
            zero = false;
        /* Oscillatory fallback: a slowly-decaying oscillatory tail (Sin[x]/x,
         * Bessel functions, …) defeats exp-sinh; integrate between the zeros
         * and accelerate the partial sums with Wynn's epsilon. */
#ifdef USE_MPFR
        /* Several circular frequencies at once: the rotation, before the
         * zero-to-zero fallback that has no model for a mixture. */
        if (!conv && NI_AUTO_OSC(o) && !reflect) {
            double _Complex rv; double rerr;
            if (ni_try_rotated_halfline_machine(&ctx, &bind, body, var, a, o, false, &rv, &rerr)) {
                val = rv; abserr = rerr; conv = true;
            }
        }
#endif
        if (!conv && NI_AUTO_OSC(o)) {
            double _Complex ov; double oerr;
            if (osc_integrate_machine(ni_hl_sample, &hb, a, 0.0, true,
                                      reltol, NI_OSC_HALFLINE_LOBES, &ov, &oerr)) {
                val = ov; abserr = oerr; conv = true;
            }
        }
    }
    if (!conv && !done && !zero && !hb.exhausted && o->method == NI_AUTO && !reflect
        && ni_body_nonoscillatory(body, var)) {
        double _Complex lv; double lerr;
        if (ni_try_log_tail(&ctx, body, var, a, o, reltol, &lv, &lerr)) {
            val = lv; abserr = lerr; conv = true;
        }
    }
    arith_warnings_mute_pop();
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);

    if (!isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    if (hb.exhausted) {
        ni_warn("slwcon", "Numerical integration converging too slowly; the evaluation "
                "budget of %g s for the half line was exhausted (the integrand's "
                "cost grows without bound toward infinity); returning the best "
                "approximation obtained.", NI_HL_BUDGET);
    } else if (zero && val == 0.0 && ni_mentions(body, var)) ni_warn_izero(o);
    else if (!conv) ni_warn_goal(o, abserr, cabs(val));
    return ni_from_complex_d(val * sign);
}

/* Doubly-infinite range via sinh-sinh. */
/* ------------------------------------------------------------------ *
 *  Gaussian Fourier integrals: the contour shifted to the saddle      *
 * ------------------------------------------------------------------ *
 *
 * P(x) e^(q(x)) {Cos|Sin}(w x + phi) on the real line, with P a real
 * polynomial and q a real quadratic of negative leading coefficient a, is
 * the real (imaginary) part of the integral of the entire function
 * h(x) = P(x) e^(q(x) + i (w x + phi)), which decays like a Gaussian in
 * every direction of the strip, so its line may be moved to Im x = y0
 * without changing the value.  At y0 = -w/(2a), the saddle of the exponent,
 * the phase of h(t + i y0) is constant in t: the oscillation is gone, and
 * with it the cancellation.  Cos[x] Exp[-x^2/100] is Sqrt[100 Pi] e^-25
 * = 2.5 10^-10 from an integrand of size 1 -- every real-axis rule loses all
 * of it to rounding (the battery's E22 came back 1.7 10^-10, silently); on
 * the shifted line it is a Gaussian times e^-25.  NULL when the integrand
 * is not of that form. */

/* e at var = x, numericalized: true with the value when it is a real number */
static bool ni_real_at(const Expr* e, const char* var, double x, double* out) {
    Expr* r = ni_ev2(SYM_ReplaceAll, expr_copy((Expr*)e),
                     expr_new_function(expr_new_symbol(SYM_Rule),
                         (Expr*[]){ expr_new_symbol(var), expr_new_real(x) }, 2), var);
    Expr* n = r ? numericalize(r, numeric_machine_spec()) : NULL;
    expr_free(r);
    bool ok = n && ni_to_double_real(n, out) && isfinite(*out);
    expr_free(n);
    return ok;
}

/* e at var = k exactly, evaluated */
static Expr* ni_subst_int(const Expr* e, const char* var, int k) {
    return ni_ev2(SYM_ReplaceAll, expr_copy((Expr*)e),
                  expr_new_function(expr_new_symbol(SYM_Rule),
                      (Expr*[]){ expr_new_symbol(var), expr_new_integer(k) }, 2), var);
}

/* head[args...], consuming the arguments */
static Expr* ni_fn(const char* head, int n, ...) {
    Expr* a[4];
    va_list ap;
    va_start(ap, n);
    for (int i = 0; i < n && i < 4; i++) a[i] = va_arg(ap, Expr*);
    va_end(ap);
    return expr_new_function(expr_new_symbol(head), a, (size_t)n);
}

static Expr* ni_gauss_fourier_shift(Expr* body, const char* var, double sign,
                                    const NiOpts* o) {
    if (!body || body->type != EXPR_FUNCTION || body->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    Expr* const* fs;
    size_t nf;
    Expr* one[1] = { body };
    if (body->data.function.head->data.symbol.name == SYM_Times) {
        fs = body->data.function.args; nf = body->data.function.arg_count;
    } else { fs = one; nf = 1; }
    const Expr* trig = NULL;
    Expr* q = expr_new_integer(0);
    Expr* P = expr_new_integer(1);
    bool ok = true;
    for (size_t i = 0; i < nf && ok; i++) {
        Expr* f = fs[i];
        const char* h = (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL)
                      ? f->data.function.head->data.symbol.name : NULL;
        if ((h == SYM_Cos || h == SYM_Sin) && f->data.function.arg_count == 1
            && !ni_free_of_var(f, var)) {
            if (trig) ok = false;
            trig = f;
        } else if (h == SYM_Power && f->data.function.arg_count == 2
                   && f->data.function.args[0]->type == EXPR_SYMBOL
                   && f->data.function.args[0]->data.symbol.name == SYM_E) {
            q = expr_new_function(expr_new_symbol(SYM_Plus),
                                  (Expr*[]){ q, expr_copy(f->data.function.args[1]) }, 2);
        } else if (ni_numeric_poly_degree(f, var) >= 0) {
            P = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ P, expr_copy(f) }, 2);
        } else ok = false;
    }
    Expr* out = NULL;
    Expr* arg = trig ? trig->data.function.args[0] : NULL;
    if (ok && trig && ni_numeric_poly_degree(arg, var) == 1
        && ni_numeric_poly_degree(q, var) == 2 && ni_numeric_poly_degree(P, var) >= 0) {
        /* real coefficients, read off values at three points: the phase
         * w x + phi, the quadratic q = a x^2 + b x + c, P real */
        double g0, g1, q0, q1, qm, p0, p1, pm;
        if (ni_real_at(arg, var, 0.0, &g0) && ni_real_at(arg, var, 1.0, &g1)
            && ni_real_at(q, var, 0.0, &q0) && ni_real_at(q, var, 1.0, &q1)
            && ni_real_at(q, var, -1.0, &qm) && ni_real_at(P, var, 0.0, &p0)
            && ni_real_at(P, var, 1.0, &p1) && ni_real_at(P, var, -1.0, &pm)) {
            double w = g1 - g0, a = 0.5 * (q1 + qm) - q0;
            if (w != 0.0 && a < 0.0 && isfinite(w / a)) {
                /* y0 = -w/(2a), exactly when the coefficients are exact
                 * (the WorkingPrecision rules sample the shifted line) */
                Expr* g1e = ni_subst_int(arg, var, 1), *g0e = ni_subst_int(arg, var, 0);
                Expr* q1e = ni_subst_int(q, var, 1), *qme = ni_subst_int(q, var, -1);
                Expr* q0e = ni_subst_int(q, var, 0);
                Expr* y0 = (g1e && g0e && q1e && qme && q0e)
                    /* -(g1 - g0)/((q1 + q-1) - 2 q0) */
                    ? eval_and_free(ni_fn(SYM_Times, 3, expr_new_integer(-1),
                          ni_fn(SYM_Plus, 2, g1e, ni_fn(SYM_Times, 2, expr_new_integer(-1), g0e)),
                          ni_fn(SYM_Power, 2,
                                ni_fn(SYM_Plus, 3, q1e, qme,
                                      ni_fn(SYM_Times, 2, expr_new_integer(-2), q0e)),
                                expr_new_integer(-1))))
                    : (expr_free(g1e), expr_free(g0e), expr_free(q1e), expr_free(qme),
                       expr_free(q0e), expr_new_real(-w / (2.0 * a)));
                if (!y0) y0 = expr_new_real(-w / (2.0 * a));
                /* h(x + i y0) */
                Expr* hx = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    expr_copy(P),
                    expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                        expr_new_symbol(SYM_E),
                        expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
                            expr_copy(q),
                            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                                expr_new_symbol(SYM_I), expr_copy(arg) }, 2) }, 2) }, 2) }, 2);
                Expr* sh = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
                    expr_new_symbol(var),
                    expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                        expr_new_symbol(SYM_I), y0 }, 2) }, 2);
                Expr* hs = ni_ev2(SYM_ReplaceAll, hx,
                                  expr_new_function(expr_new_symbol(SYM_Rule),
                                      (Expr*[]){ expr_new_symbol(var), sh }, 2), var);
                Expr* r = hs ? ni_run_1d_wholeline(hs, var, sign, o) : NULL;
                expr_free(hs);
                if (r) {
                    const char* part = trig->data.function.head->data.symbol.name == SYM_Cos
                                     ? SYM_Re : SYM_Im;
                    out = eval_and_free(expr_new_function(expr_new_symbol(part),
                                                          (Expr*[]){ r }, 1));
                }
            }
        }
    }
    expr_free(q);
    expr_free(P);
    return out;
}

Expr* ni_run_1d_wholeline(Expr* body, const char* var, double sign,
                                 const NiOpts* o) {
    if (NI_AUTO_OSC(o)) {
        Expr* g = ni_gauss_fourier_shift(body, var, sign, o);
        if (g) return g;
    }
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.ac_enabled = true;

#ifdef USE_MPFR
    /* An oscillatory integrand at WorkingPrecision: the two half lines,
     * where the oscillatory rules apply (Ooura-Mori, the contour rotation,
     * the lobe sums).  Sinh-sinh presumes decaying tails and ground through
     * its levels: Cos[x]/(1 + x^2) and Sin[x]/x on the line at
     * WorkingPrecision -> 30 took 12-17 s and missed the goal (slwcon). */
    if (o->prec_mpfr && NI_AUTO_OSC(o) && nc_has_phase(body, var)) {
        ni_bind_restore(&bind);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        /* (-oo, 0] as [0, oo) of f(-x), so both halves get the rules the
         * reflected half line does not take (Ooura-Mori, the rotation) */
        Expr* fm = ni_ev2(SYM_ReplaceAll, expr_copy(body),
                          expr_new_function(expr_new_symbol(SYM_Rule),
                              (Expr*[]){ expr_new_symbol(var),
                                         expr_new_function(expr_new_symbol(SYM_Times),
                                             (Expr*[]){ expr_new_integer(-1),
                                                        expr_new_symbol(var) }, 2) }, 2),
                          var);
        if (!fm) return NULL;
        Expr* r = ni_run_1d_halfline(body, var, 0.0, false, sign, o);
        Expr* l = r ? ni_run_1d_halfline(fm, var, 0.0, false, sign, o) : NULL;
        expr_free(fm);
        if (!r || !l) { expr_free(r); expr_free(l); return NULL; }
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                               (Expr*[]){ r, l }, 2));
    }
    if (o->prec_mpfr) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        long bits = o->bits;
        mpfr_t re, im;
        mpfr_init2(re, bits); mpfr_init2(im, bits);
        double abserr;
        bool conv = denint_sinhsinh_mpfr(ni_sample_mpfr, &ctx, bits,
                                         ni_mpfr_reltol(o), ni_mpfr_levels(o),
                                         re, im, &abserr);
        ni_bind_restore(&bind);
        Expr* out = ni_mpfr_result(re, im, sign, conv, abserr, o);
        mpfr_clears(re, im, (mpfr_ptr)0);
        autocompiled_free(ctx.ac);        /* MPFR branch returns here, before the */
        autocompiled_free(ctx.ac_prec);   /* machine-path free at the function end */
        return out;
    }
#endif

    /* an exactly even integrand: twice the half line [0, oo), where the
     * half-line rules apply (Ooura-Mori, contour rotation, exp-sinh) */
    int par = (NI_AUTO_PAR(o) && ni_parity_possible(&ctx, 1.0)) ? ni_parity(body, var) : 0;
    if (par > 0) {
        ni_bind_restore(&bind);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        return ni_run_1d_halfline(body, var, 0.0, false, 2.0 * sign, o);
    }
    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    /* an exactly odd integrand: 0, once its half line is seen to converge
     * (a divergent one, x/(1 + x^2), keeps the whole-line rules and their
     * warning) */
    if (par < 0) {
        double _Complex hv; double he;
        arith_warnings_mute_push();
        bool hc = dequad_halfline_machine(ni_sample_machine, &ctx, 0.0, reltol,
                                          ni_de_levels(o), &hv, &he);
        arith_warnings_mute_pop();
        if (hc && !o->cx->beyond) {
            ni_bind_restore(&bind);
            autocompiled_free(ctx.ac);
            autocompiled_free(ctx.ac_prec);
            return expr_new_real(0.0);
        }
    }
    double _Complex val = 0.0; double abserr = INFINITY;
    bool conv = false, done = false, zero = false;
    /* narrow peaks: split there (ni_inf_split_machine) */
    double cuts[NI_INF_PEAKS];
    int ncut = (o->method == NI_AUTO)
             ? ni_inf_cuts(body, var, -INFINITY, INFINITY, cuts) : 0;
    if (ncut > 0)
        done = ni_inf_split_machine(&ctx, -INFINITY, INFINITY, cuts, ncut, o, reltol,
                                    &val, &abserr, &conv);
    if (!done) {
        conv = denint_sinhsinh_machine_ex(ni_sample_machine, &ctx, reltol,
                                          ni_de_levels(o), o->min_recursion, &val,
                                          &abserr, &zero);
        double cut;
        if (zero && o->method == NI_AUTO
            && ni_inf_zero_probe(&ctx, -INFINITY, INFINITY, &cut)
            && ni_inf_split_machine(&ctx, -INFINITY, INFINITY, &cut, 1, o, reltol,
                                    &val, &abserr, &conv)) {
            zero = false;
            done = true;
        }
    }

    /* Oscillatory fallback: a non-decaying oscillatory integrand (Exp[I x^2],
     * Cos[x^2], Sin[x] …) defeats sinh-sinh, which presumes the tails decay and
     * otherwise diverges into garbage.  Split the line at 0 — integrating the
     * left half via the reflection x = -u — and integrate each half between the
     * zeros of the oscillation, accelerating the partial sums with Wynn's
     * epsilon (mirrors the half-line path).  If neither half registers as
     * oscillatory, osc_integrate reports failure and the sinh-sinh result
     * stands. */
    if (!conv && !done && NI_AUTO_OSC(o)) {
        double _Complex lv, rv; double lerr, rerr;
        ctx.x_scale = -1.0;   /* (-∞, 0] via x = -u, u in [0, ∞) */
        bool lc = osc_integrate_machine(ni_sample_machine, &ctx, 0.0, 0.0, true,
                                        reltol, NI_OSC_HALFLINE_LOBES, &lv, &lerr);
        ctx.x_scale = 1.0;    /* [0, ∞) */
        bool rc = osc_integrate_machine(ni_sample_machine, &ctx, 0.0, 0.0, true,
                                        reltol, NI_OSC_HALFLINE_LOBES, &rv, &rerr);
        if (lc && rc) { val = lv + rv; abserr = lerr + rerr; conv = true; }
    }

    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);

    if (!isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    if (zero && val == 0.0 && ni_mentions(body, var)) ni_warn_izero(o);
    else if (!conv) ni_warn_goal(o, abserr, cabs(val));
    return ni_from_complex_d(val * sign);
}
