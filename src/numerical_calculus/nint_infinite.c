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
                       const NiOpts* o, mpfr_t re, mpfr_t im, double* err) {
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
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
    NiCtx gc;
    ni_ctx_init(&gc, G, bind, sp);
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
    expr_free(G);
    return ok && conv;
}

/* Returns true with (re, im, *abserr) set when the rotation applied and
 * converged; false (nothing usable written) otherwise.  ctx is the half-line
 * context (affine, unreflected), bind its variable frame. */
static bool ni_try_rotated_halfline_mpfr(NiCtx* ctx, NiBind* bind, Expr* body, const char* var,
                                         double a, const NiOpts* o,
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
        double x0 = a + 1.0;
        if (isfinite(sc.maxre) && sc.maxre + 1.0 > x0) x0 = sc.maxre + 1.0;
        if (x0 < nchk) x0 = nchk;
        int64_t X0 = (int64_t)ceil(x0);
        long bits = o->bits;
        mpfr_t tr, ti, pr, pi;
        mpfr_inits2(bits, tr, ti, pr, pi, (mpfr_ptr)0);
        mpfr_set_zero(tr, 1); mpfr_set_zero(ti, 1);
        double err = 0.0;
        bool all = true;
        /* [a, X0]: the integrand itself */
        if ((double)X0 > a) {
            double ferr = 0.0;
            if (!ni_mpfr_finite(ctx, a, (double)X0, o, pr, pi, &ferr)) all = false;
            if (!mpfr_number_p(pr) || !mpfr_number_p(pi)) all = false;
            else { mpfr_add(tr, tr, pr, MPFR_RNDN); mpfr_add(ti, ti, pi, MPFR_RNDN); err += ferr; }
        }
        for (int j = 0; j < ng && all; j++) {
            int s = cimag(lamd[j]) > 1e-12 ? 1 : cimag(lamd[j]) < -1e-12 ? -1 : 0;
            if (!ni_rot_ray(bind, var, amps[j], lams[j], X0, s, o, tr, ti, &err)) all = false;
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
    mo.target_bits = 80;     /* ~24 digits: reltol ~1e-14 (ni_mpfr_reltol) */
    mo.bits = 112;
    mo.pre_body = NULL;
    mo.exact_body = NULL;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = mo.bits;
    NiCtx mctx;
    ni_ctx_init(&mctx, body, bind, sp);
    mctx.ac_enabled = true;
    mpfr_t re, im;
    mpfr_inits2(mo.bits, re, im, (mpfr_ptr)0);
    double err = INFINITY;
    bool conv = ni_try_rotated_halfline_mpfr(&mctx, bind, body, var, a, &mo, re, im, &err);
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

Expr* ni_run_1d_halfline(Expr* body, const char* var, double a,
                                bool reflect, double sign, const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec());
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
        /* Geometry ctx: the zero-finding for the oscillatory fallback needs only
         * a few correct digits, so it samples at machine precision — a shallow
         * copy of ctx with the machine spec (borrowed pointers, never freed). */
        NiCtx gctx = ctx;
        gctx.spec = numeric_machine_spec();
        bool conv = false;

        /* Fast path: a well-aligned Fourier integrand ∫_0^∞ amp·{sin|cos}(ωx) dx
         * is done by the Ooura–Mori double-exponential rule, whose nodes fall on
         * the oscillation's zeros — a few thousand samples reach hundreds of
         * digits, where integrate-between-the-zeros + Wynn needs one costly
         * high-precision panel per half-period. */
        if ((o->method == NI_AUTO || o->method == NI_LEVIN)
            && !reflect && sign > 0.0 && a == 0.0) {
            OscDeKind fkind; double fomega;
            if (ni_fourier_detect(body, var, &fkind, &fomega))
                conv = oscde_fourier_mpfr(ni_sample_mpfr, &ctx, fomega, fkind,
                                          bits, mreltol, 16, re, im, &abserr);
        }
        /* Any other sum of linear-phase groups (several frequencies, Bessel
         * factors): rotate each group off the real axis. */
        if (!conv && o->method == NI_AUTO && !reflect)
            conv = ni_try_rotated_halfline_mpfr(&ctx, &bind, body, var, a, o, re, im, &abserr);

        /* A narrow or far-off-centre feature (exp(-x^2 - b/x^2), x^n e^-x,
         * a Lorentzian peak): the exp-sinh rule recentred on it (denint.h). */
        if (!conv && o->method == NI_AUTO)
            conv = ni_mpfr_rc(&ctx, DEN_RC_HALFLINE, am, NULL, o, 0, re, im, &abserr) == 1;
        if (!conv && o->method == NI_LEVIN) {
            conv = osc_integrate_mpfr(ni_sample_machine, &gctx, ni_sample_mpfr, &ctx,
                                      a, bits, mreltol, 600, ni_mpfr_levels(o),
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
            if (!conv && o->method == NI_AUTO) {
                mpfr_t ore, oim;
                mpfr_init2(ore, bits); mpfr_init2(oim, bits);
                double oerr;
                if (osc_integrate_mpfr(ni_sample_machine, &gctx, ni_sample_mpfr, &ctx,
                                       a, bits, mreltol, 600, ni_mpfr_levels(o),
                                       ore, oim, &oerr)) {
                    mpfr_set(re, ore, MPFR_RNDN); mpfr_set(im, oim, MPFR_RNDN);
                    abserr = oerr; conv = true;
                }
                mpfr_clears(ore, oim, (mpfr_ptr)0);
            }
        }
        if (sign < 0) { mpfr_neg(re, re, MPFR_RNDN); mpfr_neg(im, im, MPFR_RNDN); }
        ni_bind_restore(&bind);
        double rmag = hypot(mpfr_get_d(re, MPFR_RNDN), mpfr_get_d(im, MPFR_RNDN));
        bool in_range = isfinite(rmag) && isfinite(abserr);
        Expr* out = (mpfr_number_p(re) && mpfr_number_p(im))
                  ? ni_mpfr_build(re, im, o->target_bits) : NULL;
        mpfr_clears(am, re, im, (mpfr_ptr)0);
        if (out && !conv) ni_warn_goal_mpfr(o, in_range, abserr, rmag);
        autocompiled_free(ctx.ac);        /* MPFR branch returns here, before the */
        autocompiled_free(ctx.ac_prec);   /* machine-path free at the function end */
        return out;
    }
#endif

    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    double _Complex val; double abserr;
    bool conv = false;
    /* A well-aligned Fourier integrand amp(x) {Sin|Cos}[w x] on [0, oo): the
     * Ooura-Mori rule, as on the MPFR path.  Exp-sinh cannot converge on an
     * oscillatory tail, so the cascade below spent every one of its levels
     * (some 3 x 10^4 samples) before integrating between the zeros; this rule
     * needs a few hundred.  Declines (falls through) when it does not settle. */
    if ((o->method == NI_AUTO || o->method == NI_LEVIN)
        && !reflect && sign > 0.0 && a == 0.0) {
        OscDeKind fkind; double fomega;
        if (ni_fourier_detect(body, var, &fkind, &fomega))
            conv = oscde_fourier_machine(ni_sample_machine, &ctx, fomega, fkind,
                                         reltol, 12, 200000, &val, &abserr);
    }
#ifdef USE_MPFR
    /* A Bessel J / Y factor (often a product of several): rotate each Hankel
     * group off the real axis (see ni_try_rotated_halfline_machine). */
    if (!conv && o->method == NI_AUTO && !reflect)
        conv = ni_try_rotated_halfline_machine(&ctx, &bind, body, var, a, o, true, &val, &abserr);
#endif
    if (conv) {
        /* done */
    } else if (o->method == NI_LEVIN) {
        conv = osc_integrate_machine(ni_sample_machine, &ctx, a, 0.0, true,
                                     reltol, 600, &val, &abserr);
    } else {
        conv = dequad_halfline_machine(ni_sample_machine, &ctx, a, reltol,
                                       ni_de_levels(o), &val, &abserr);
        /* Oscillatory fallback: a slowly-decaying oscillatory tail (Sin[x]/x,
         * Bessel functions, …) defeats exp-sinh; integrate between the zeros
         * and accelerate the partial sums with Wynn's epsilon. */
#ifdef USE_MPFR
        /* Several circular frequencies at once: the rotation, before the
         * zero-to-zero fallback that has no model for a mixture. */
        if (!conv && o->method == NI_AUTO && !reflect) {
            double _Complex rv; double rerr;
            if (ni_try_rotated_halfline_machine(&ctx, &bind, body, var, a, o, false, &rv, &rerr)) {
                val = rv; abserr = rerr; conv = true;
            }
        }
#endif
        if (!conv && o->method == NI_AUTO) {
            double _Complex ov; double oerr;
            if (osc_integrate_machine(ni_sample_machine, &ctx, a, 0.0, true,
                                      reltol, 600, &ov, &oerr)) {
                val = ov; abserr = oerr; conv = true;
            }
        }
    }
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);

    if (!isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    if (!conv) ni_warn_goal(o, abserr, cabs(val));
    return ni_from_complex_d(val * sign);
}

/* Doubly-infinite range via sinh-sinh. */
Expr* ni_run_1d_wholeline(Expr* body, const char* var, double sign,
                                 const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec());
    ctx.ac_enabled = true;

#ifdef USE_MPFR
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
        if (sign < 0) { mpfr_neg(re, re, MPFR_RNDN); mpfr_neg(im, im, MPFR_RNDN); }
        ni_bind_restore(&bind);
        double rmag = hypot(mpfr_get_d(re, MPFR_RNDN), mpfr_get_d(im, MPFR_RNDN));
        bool in_range = isfinite(rmag) && isfinite(abserr);
        Expr* out = (mpfr_number_p(re) && mpfr_number_p(im))
                  ? ni_mpfr_build(re, im, o->target_bits) : NULL;
        mpfr_clears(re, im, (mpfr_ptr)0);
        if (out && !conv) ni_warn_goal_mpfr(o, in_range, abserr, rmag);
        autocompiled_free(ctx.ac);        /* MPFR branch returns here, before the */
        autocompiled_free(ctx.ac_prec);   /* machine-path free at the function end */
        return out;
    }
#endif

    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    double _Complex val; double abserr;
    bool conv = denint_sinhsinh_machine(ni_sample_machine, &ctx, reltol,
                                        ni_de_levels(o), &val, &abserr);

    /* Oscillatory fallback: a non-decaying oscillatory integrand (Exp[I x^2],
     * Cos[x^2], Sin[x] …) defeats sinh-sinh, which presumes the tails decay and
     * otherwise diverges into garbage.  Split the line at 0 — integrating the
     * left half via the reflection x = -u — and integrate each half between the
     * zeros of the oscillation, accelerating the partial sums with Wynn's
     * epsilon (mirrors the half-line path).  If neither half registers as
     * oscillatory, osc_integrate reports failure and the sinh-sinh result
     * stands. */
    if (!conv && o->method == NI_AUTO) {
        double _Complex lv, rv; double lerr, rerr;
        ctx.x_scale = -1.0;   /* (-∞, 0] via x = -u, u in [0, ∞) */
        bool lc = osc_integrate_machine(ni_sample_machine, &ctx, 0.0, 0.0, true,
                                        reltol, 600, &lv, &lerr);
        ctx.x_scale = 1.0;    /* [0, ∞) */
        bool rc = osc_integrate_machine(ni_sample_machine, &ctx, 0.0, 0.0, true,
                                        reltol, 600, &rv, &rerr);
        if (lc && rc) { val = lv + rv; abserr = lerr + rerr; conv = true; }
    }

    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);

    if (!isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    if (!conv) ni_warn_goal(o, abserr, cabs(val));
    return ni_from_complex_d(val * sign);
}
