/*
 * ac_riemann.c
 * ------------
 * The Riemann surface of a plane curve, numerically (wave W4):
 * MonodromyGroup, HomologyBasis, PeriodMatrix (and the Riemann matrix).
 *
 * PATHS (Bruin, Sijsling, Zotine; the approach of Sage's RiemannSurface).
 * The x-plane is cut by the Voronoi diagram of the branch points (the roots of
 * disc_y(f) lc_y(f)) together with guard points on a large circle, so every
 * branch point lies alone in a bounded Voronoi cell and every Voronoi edge
 * keeps half the distance between two sites away from them.  The fibre over
 * each Voronoi vertex is computed, and the n sheets are continued along every
 * edge (Newton with step control: a step is accepted only when every root
 * moves less than a quarter of its distance to the nearest other root), which
 * gives a sheet permutation per edge.  Lifting the Voronoi graph to the sheets
 * gives a graph on the Riemann surface whose cycles generate H_1.
 *
 * MONODROMY.  The loop around a branch point is the boundary of its Voronoi
 * cell (a face of the planar graph), joined to the base vertex by a tree path;
 * its monodromy is the product of the edge permutations along it.
 *
 * HOMOLOGY.  Fundamental cycles of a spanning tree of the lifted graph; their
 * intersection numbers come from the rotation system of the planar graph: at
 * every vertex both cycles pass through on the same sheet, cycle B moving
 * from side s1 to side s2 of cycle A (sides: +1 left, -1 right, 0 along A)
 * contributes (s2 - s1)/2.  Integer symplectic Gram-Schmidt then extracts a
 * canonical basis a_1..a_g, b_1..b_g (a_i.b_j = delta_ij).
 *
 * PERIODS.  Each holomorphic differential P_j dx / f_y is integrated along
 * every lifted edge by Gauss-Legendre quadrature in ball arithmetic at the
 * working precision (the number of nodes doubled until two rules agree), the
 * sheet at each node refined by Newton from the continued value.  Then
 * A = (int_{a_k} w_j), B = (int_{b_k} w_j), Omega = A^-1 B, which must be
 * symmetric with positive-definite imaginary part -- a certificate of the
 * whole pipeline.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "ac_numeric.h"
#include "alg_curves.h"

#include "sym_names.h"   /* both branches register property symbols */
#ifdef USE_FLINT

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <flint/arb_fmpz_poly.h>
#include <flint/arb_hypgeom.h>
#include <flint/acb_poly.h>
#include <flint/arb_mat.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/fmpz_mat.h>

#include "eval.h"
#include "core.h"     /* tc_deadline_passed / tc_note_deadline */
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/*  Complex doubles (no <complex.h>)                                   */
/* ------------------------------------------------------------------ */

typedef struct { double re, im; } cd;
static cd cmk(double a, double b) { cd z = { a, b }; return z; }
static cd cadd(cd a, cd b) { return cmk(a.re + b.re, a.im + b.im); }
static cd csub(cd a, cd b) { return cmk(a.re - b.re, a.im - b.im); }
static cd cmul(cd a, cd b) { return cmk(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
static cd cscale(cd a, double s) { return cmk(a.re * s, a.im * s); }
static cd cdiv(cd a, cd b) {
    double d = b.re * b.re + b.im * b.im;
    return cmk((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
}
static double cabs2(cd a) { return hypot(a.re, a.im); }

/* ------------------------------------------------------------------ */
/*  The curve in doubles                                               */
/* ------------------------------------------------------------------ */

typedef struct {
    slong   n;             /* deg_y f                                     */
    slong   dx;            /* deg_x f                                     */
    double* a;             /* a[j*(dx+1)+i] = coefficient of x^i y^j      */
} DCurve;

static void dcurve_init(DCurve* D, const ac_bpoly_t f) {
    D->n = f->len - 1;
    D->dx = ac_bpoly_deg_x(f);
    D->a = mth_xcalloc((size_t)((D->n + 1) * (D->dx + 1)), sizeof(double));
    for (slong j = 0; j <= D->n; j++)
        for (slong i = 0; i <= fmpz_poly_degree(f->c + j); i++)
            D->a[j * (D->dx + 1) + i] = fmpz_get_d(f->c[j].coeffs + i);
}

static void dcurve_clear(DCurve* D) { free(D->a); }

/* c[j] = coefficient of y^j at x (and its x-derivative in dc). */
static void dcurve_coeffs(const DCurve* D, cd x, cd* c, cd* dc) {
    for (slong j = 0; j <= D->n; j++) {
        cd s = cmk(0, 0), ds = cmk(0, 0);
        for (slong i = D->dx; i >= 0; i--) {
            ds = cadd(cmul(ds, x), s);
            s = cadd(cmul(s, x), cmk(D->a[j * (D->dx + 1) + i], 0));
        }
        c[j] = s;
        if (dc) dc[j] = ds;
    }
}

static void dpoly_eval(const cd* c, slong n, cd y, cd* f, cd* fy) {
    cd s = cmk(0, 0), ds = cmk(0, 0);
    for (slong j = n; j >= 0; j--) {
        ds = cadd(cmul(ds, y), s);
        s = cadd(cmul(s, y), c[j]);
    }
    *f = s;
    *fy = ds;
}

/* All n roots of f(x, y) in y, by FLINT (acb_poly_find_roots) at 106 bits. */
static int fibre_roots(const DCurve* D, cd x, cd* roots) {
    slong n = D->n;
    cd* c = mth_xmalloc((size_t)(n + 1) * sizeof(cd));
    dcurve_coeffs(D, x, c, NULL);
    acb_poly_t P;
    acb_poly_init(P);
    for (slong j = 0; j <= n; j++) {
        acb_t t;
        acb_init(t);
        arb_set_d(acb_realref(t), c[j].re);
        arb_set_d(acb_imagref(t), c[j].im);
        acb_poly_set_coeff_acb(P, j, t);
        acb_clear(t);
    }
    acb_ptr r = _acb_vec_init(n);
    slong found = acb_poly_find_roots(r, P, NULL, 0, 106);
    (void)found;
    for (slong k = 0; k < n; k++)
        roots[k] = cmk(arf_get_d(arb_midref(acb_realref(r + k)), ARF_RND_NEAR),
                       arf_get_d(arb_midref(acb_imagref(r + k)), ARF_RND_NEAR));
    /* polish by Newton in doubles */
    for (slong k = 0; k < n; k++)
        for (int it = 0; it < 6; it++) {
            cd fv, fyv;
            dpoly_eval(c, n, roots[k], &fv, &fyv);
            if (cabs2(fyv) == 0) break;
            roots[k] = csub(roots[k], cdiv(fv, fyv));
        }
    _acb_vec_clear(r, n);
    acb_poly_clear(P);
    free(c);
    return 1;
}

/* Continue the n sheets y from x0 to x1 along the segment; 1 on success. */
static int continue_segment(const DCurve* D, cd x0, cd x1, cd* y) {
    slong n = D->n;
    cd* c = mth_xmalloc((size_t)(n + 1) * sizeof(cd));
    cd* dc = mth_xmalloc((size_t)(n + 1) * sizeof(cd));
    cd* yn = mth_xmalloc((size_t)n * sizeof(cd));
    double t = 0, h = 0.125;
    int ok = 1;
    int guard = 0;
    while (t < 1 && ok) {
        if (++guard > 200000) { ok = 0; break; }
        double t1 = t + h > 1 ? 1 : t + h;
        cd xa = cadd(x0, cscale(csub(x1, x0), t));
        cd xb = cadd(x0, cscale(csub(x1, x0), t1));
        /* separations at xa */
        double sep = 1e300;
        for (slong i = 0; i < n; i++)
            for (slong k = i + 1; k < n; k++) {
                double d = cabs2(csub(y[i], y[k]));
                if (d < sep) sep = d;
            }
        /* predictor dy/dx = -f_x/f_y at xa */
        dcurve_coeffs(D, xa, c, dc);
        int accept = 1;
        for (slong i = 0; i < n && accept; i++) {
            cd fv, fyv, fxv, tmp;
            dpoly_eval(c, n, y[i], &fv, &fyv);
            dpoly_eval(dc, n, y[i], &fxv, &tmp);
            cd dy = cabs2(fyv) > 0 ? cscale(cdiv(fxv, fyv), -1) : cmk(0, 0);
            yn[i] = cadd(y[i], cmul(dy, csub(xb, xa)));
        }
        dcurve_coeffs(D, xb, c, NULL);
        for (slong i = 0; i < n && accept; i++) {
            cd start = yn[i];
            for (int it = 0; it < 12; it++) {
                cd fv, fyv;
                dpoly_eval(c, n, yn[i], &fv, &fyv);
                if (cabs2(fyv) == 0) { accept = 0; break; }
                cd step = cdiv(fv, fyv);
                yn[i] = csub(yn[i], step);
                if (cabs2(step) <= 1e-15 * (1 + cabs2(yn[i]))) break;
            }
            /* the root may move at most a quarter of the separation */
            if (cabs2(csub(yn[i], y[i])) > sep / 4 || cabs2(csub(yn[i], start)) > sep / 8) accept = 0;
        }
        /* the new roots must stay distinct */
        for (slong i = 0; i < n && accept; i++)
            for (slong k = i + 1; k < n; k++)
                if (cabs2(csub(yn[i], yn[k])) < sep / 4) accept = 0;
        if (accept) {
            memcpy(y, yn, (size_t)n * sizeof(cd));
            t = t1;
            h *= 1.5;
        } else {
            h /= 2;
            if (h < 1e-14) ok = 0;
        }
    }
    free(c);
    free(dc);
    free(yn);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Voronoi graph                                                      */
/* ------------------------------------------------------------------ */

typedef struct {
    slong  nv;
    cd*    v;              /* vertices                                    */
    slong  ne;
    slong* eu;             /* edges (eu[k], ev[k])                         */
    slong* ev;
    slong  nb;             /* branch points (the first nb sites)            */
    cd*    b;
} VGraph;

static void vgraph_clear(VGraph* G) {
    free(G->v); free(G->eu); free(G->ev); free(G->b);
}

/* Circumcentre of three points; 0 if collinear. */
static int circumcentre(cd a, cd b, cd c, cd* o, double* r2) {
    double d = 2 * (a.re * (b.im - c.im) + b.re * (c.im - a.im) + c.re * (a.im - b.im));
    if (fabs(d) < 1e-300) return 0;
    double a2 = a.re * a.re + a.im * a.im, b2 = b.re * b.re + b.im * b.im, c2 = c.re * c.re + c.im * c.im;
    o->re = (a2 * (b.im - c.im) + b2 * (c.im - a.im) + c2 * (a.im - b.im)) / d;
    o->im = (a2 * (c.re - b.re) + b2 * (a.re - c.re) + c2 * (b.re - a.re)) / d;
    *r2 = (a.re - o->re) * (a.re - o->re) + (a.im - o->im) * (a.im - o->im);
    return 1;
}

/* Is d strictly inside the circle through a, b, c?  The incircle determinant,
 * with every row translated to d (so its entries are differences of nearby
 * values, not squares of large ones), signed by the orientation of a, b, c,
 * against a forward error bound.  The test "|d - o|^2 < r^2 (1 - 1e-12)" on the
 * circumcentre o cannot see a site 10^-8 inside a circle of radius 5 10^7 (the
 * cluster {0, I, -I} next to a branch point at 10^8): that relative gap of
 * 2 10^-16 is below its tolerance, a non-Delaunay triangle was kept, and a
 * Voronoi "edge" ran through the branch point 0. */
static int in_circle(cd a, cd b, cd c, cd d) {
    double adx = a.re - d.re, ady = a.im - d.im;
    double bdx = b.re - d.re, bdy = b.im - d.im;
    double cdx = c.re - d.re, cdy = c.im - d.im;
    double al = adx * adx + ady * ady, bl = bdx * bdx + bdy * bdy, cl = cdx * cdx + cdy * cdy;
    double det = al * (bdx * cdy - cdx * bdy) + bl * (cdx * ady - adx * cdy) + cl * (adx * bdy - bdx * ady);
    double perm = al * (fabs(bdx * cdy) + fabs(cdx * bdy)) + bl * (fabs(cdx * ady) + fabs(adx * cdy)) +
                  cl * (fabs(adx * bdy) + fabs(bdx * ady));
    double orient = (b.re - a.re) * (c.im - a.im) - (b.im - a.im) * (c.re - a.re);
    if (orient < 0) det = -det;
    return det > 1e-14 * perm;
}

/* Voronoi diagram of the sites via brute-force Delaunay triangles: O(ns^4) in
 * in_circle tests, so the triple loop polls the TimeConstrained deadline once
 * per outer site and declines (returns 0, with the timeout recorded) when it has
 * passed -- a curve with ~150 distinct branch points would otherwise run for
 * minutes past its budget, the async backstop being the only way out. */
static int vgraph_build(VGraph* G, const cd* sites, slong ns, slong nb, cd cen, double Rmax) {
    memset(G, 0, sizeof *G);
    G->nb = nb;
    G->b = mth_xmalloc((size_t)(nb > 0 ? nb : 1) * sizeof(cd));
    /* triangles */
    slong cap = 64, nt = 0;
    slong (*tri)[3] = mth_xmalloc((size_t)cap * sizeof *tri);
    cd* cc = mth_xmalloc((size_t)cap * sizeof(cd));
    double* rr = mth_xmalloc((size_t)cap * sizeof(double));
    memcpy(G->b, sites, (size_t)nb * sizeof(cd));
    for (slong i = 0; i < ns; i++) {
        if (tc_deadline_passed()) {
            tc_note_deadline();
            free(tri); free(cc); free(rr);
            return 0;
        }
        for (slong j = i + 1; j < ns; j++)
            for (slong k = j + 1; k < ns; k++) {
                cd o;
                double r2;
                if (!circumcentre(sites[i], sites[j], sites[k], &o, &r2)) continue;
                int empty = 1;
                for (slong m = 0; m < ns && empty; m++) {
                    if (m == i || m == j || m == k) continue;
                    if (in_circle(sites[i], sites[j], sites[k], sites[m])) empty = 0;
                }
                if (!empty) continue;
                /* a thin triangle on the hull: its Voronoi vertex lies far outside
                 * the guard circle; the branch-point cells do not need it */
                if (cabs2(csub(o, cen)) > Rmax) continue;
                if (nt == cap) {
                    cap *= 2;
                    tri = mth_xrealloc(tri, (size_t)cap * sizeof *tri);
                    cc = mth_xrealloc(cc, (size_t)cap * sizeof(cd));
                    rr = mth_xrealloc(rr, (size_t)cap * sizeof(double));
                }
                tri[nt][0] = i; tri[nt][1] = j; tri[nt][2] = k;
                cc[nt] = o;
                rr[nt] = sqrt(r2);
                nt++;
            }
    }
    /* merge coincident circumcentres (cocircular sites: the same empty circle).
     * The tolerance is relative to the circle, not to the whole configuration:
     * with a branch point at 10^8 and three near 0, a global 10^-9 * 10^8 merged
     * the distinct vertices of the small cluster and broke the graph. */
    slong* id = mth_xmalloc((size_t)(nt > 0 ? nt : 1) * sizeof(slong));
    double* vr = mth_xmalloc((size_t)(nt > 0 ? nt : 1) * sizeof(double));
    G->v = mth_xmalloc((size_t)(nt > 0 ? nt : 1) * sizeof(cd));
    G->nv = 0;
    for (slong t = 0; t < nt; t++) {
        slong f = -1;
        for (slong u = 0; u < G->nv && f < 0; u++)
            if (cabs2(csub(G->v[u], cc[t])) < 1e-9 * fmax(vr[u], rr[t])) f = u;
        if (f < 0) { f = G->nv++; G->v[f] = cc[t]; vr[f] = rr[t]; }
        id[t] = f;
    }
    free(vr);
    /* edges: two triangles sharing two sites (a Delaunay edge) */
    slong ecap = 64;
    G->eu = mth_xmalloc((size_t)ecap * sizeof(slong));
    G->ev = mth_xmalloc((size_t)ecap * sizeof(slong));
    G->ne = 0;
    for (slong s = 0; s < nt; s++)
        for (slong t = s + 1; t < nt; t++) {
            int share = 0;
            for (int p = 0; p < 3; p++)
                for (int q = 0; q < 3; q++)
                    if (tri[s][p] == tri[t][q]) share++;
            if (share != 2 || id[s] == id[t]) continue;
            slong a = FLINT_MIN(id[s], id[t]), bb = FLINT_MAX(id[s], id[t]);
            int dup = 0;
            for (slong e = 0; e < G->ne && !dup; e++) if (G->eu[e] == a && G->ev[e] == bb) dup = 1;
            if (dup) continue;
            if (G->ne == ecap) {
                ecap *= 2;
                G->eu = mth_xrealloc(G->eu, (size_t)ecap * sizeof(slong));
                G->ev = mth_xrealloc(G->ev, (size_t)ecap * sizeof(slong));
            }
            G->eu[G->ne] = a;
            G->ev[G->ne] = bb;
            G->ne++;
        }
    free(id);
    free(tri);
    free(cc);
    free(rr);
    return G->nv >= 3 && G->ne >= 3;
}

/* ------------------------------------------------------------------ */
/*  The lifted graph                                                   */
/* ------------------------------------------------------------------ */

typedef struct {
    DCurve   D;
    VGraph   G;
    slong    n;            /* sheets                                       */
    cd*      fib;          /* fib[v*n + s] = sheet s over vertex v          */
    slong*   perm;         /* perm[e*n + s] = sheet at ev[e] of sheet s at eu[e] */
    slong**  adj;          /* adjacency lists of the downstairs graph, CCW    */
    slong*   deg;
} Surface;

static void surface_clear(Surface* S) {
    dcurve_clear(&S->D);
    if (S->adj) for (slong v = 0; v < S->G.nv; v++) free(S->adj[v]);
    free(S->adj);
    free(S->deg);
    vgraph_clear(&S->G);
    free(S->fib);
    free(S->perm);
}

/* The other end of edge e from v. */
static slong edge_other(const VGraph* G, slong e, slong v) { return G->eu[e] == v ? G->ev[e] : G->eu[e]; }

/* Sheet at the far end of edge e, entering it from v on sheet s. */
static slong edge_sheet(const Surface* S, slong e, slong v, slong s) {
    slong n = S->n;
    if (S->G.eu[e] == v) return S->perm[e * n + s];
    for (slong k = 0; k < n; k++) if (S->perm[e * n + k] == s) return k;
    return -1;
}

static int angle_cmp_v = 0;
static const Surface* g_sort_S;
static int cmp_angle(const void* a, const void* b) {
    const Surface* S = g_sort_S;
    slong v = angle_cmp_v;
    slong ea = *(const slong*)a, eb = *(const slong*)b;
    cd pa = csub(S->G.v[edge_other(&S->G, ea, v)], S->G.v[v]);
    cd pb = csub(S->G.v[edge_other(&S->G, eb, v)], S->G.v[v]);
    double aa = atan2(pa.im, pa.re), ab = atan2(pb.im, pb.re);
    return aa < ab ? -1 : aa > ab ? 1 : 0;
}

/* Build: branch points, Voronoi graph, fibres, edge permutations. */
static int surface_build(Surface* S, const ac_bpoly_t f) {
    memset(S, 0, sizeof *S);
    dcurve_init(&S->D, f);
    S->n = S->D.n;
    /* branch points: roots of the squarefree part of disc * lc */
    fmpz_poly_t Dp, lc;
    fmpz_poly_init(Dp);
    fmpz_poly_init(lc);
    if (!ac_bpoly_disc_y(Dp, f)) { fmpz_poly_clear(Dp); fmpz_poly_clear(lc); return 0; }
    fmpz_poly_set(lc, f->c + f->len - 1);
    fmpz_poly_mul(Dp, Dp, lc);
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, Dp);
    fmpz_poly_t sq;
    fmpz_poly_init(sq);
    fmpz_poly_one(sq);
    for (slong i = 0; i < fac->num; i++) fmpz_poly_mul(sq, sq, fac->p + i);
    slong nb = fmpz_poly_degree(sq);
    cd* sites = mth_xmalloc((size_t)(nb + 64) * sizeof(cd));
    if (nb > 0) {
        acb_ptr r = _acb_vec_init(nb);
        arb_fmpz_poly_complex_roots(r, sq, 0, 64);
        for (slong k = 0; k < nb; k++)
            sites[k] = cmk(arf_get_d(arb_midref(acb_realref(r + k)), ARF_RND_NEAR),
                           arf_get_d(arb_midref(acb_imagref(r + k)), ARF_RND_NEAR));
        _acb_vec_clear(r, nb);
    }
    fmpz_poly_factor_clear(fac);
    fmpz_poly_clear(sq);
    fmpz_poly_clear(Dp);
    fmpz_poly_clear(lc);
    /* guard points on a circle enclosing everything */
    double R = 1;
    cd cen = cmk(0, 0);
    for (slong k = 0; k < nb; k++) cen = cadd(cen, sites[k]);
    if (nb > 0) cen = cscale(cen, 1.0 / (double)nb);
    for (slong k = 0; k < nb; k++) R = fmax(R, cabs2(csub(sites[k], cen)));
    R = 3 * R + 1;
    slong ng = 12 + 2 * nb;
    if (ng > 60) ng = 60;
    for (slong k = 0; k < ng; k++) {
        double th = 2 * M_PI * (double)k / (double)ng + 0.1234;
        sites[nb + k] = cadd(cen, cmk(R * cos(th), R * sin(th)));
    }
    int ok = vgraph_build(&S->G, sites, nb + ng, nb, cen, 1.5 * R);
    free(sites);
    if (!ok) return 0;
    /* rotation system */
    S->adj = mth_xcalloc((size_t)S->G.nv, sizeof(slong*));
    S->deg = mth_xcalloc((size_t)S->G.nv, sizeof(slong));
    for (slong e = 0; e < S->G.ne; e++) { S->deg[S->G.eu[e]]++; S->deg[S->G.ev[e]]++; }
    for (slong v = 0; v < S->G.nv; v++) { S->adj[v] = mth_xmalloc((size_t)(S->deg[v] + 1) * sizeof(slong)); S->deg[v] = 0; }
    for (slong e = 0; e < S->G.ne; e++) {
        S->adj[S->G.eu[e]][S->deg[S->G.eu[e]]++] = e;
        S->adj[S->G.ev[e]][S->deg[S->G.ev[e]]++] = e;
    }
    g_sort_S = S;
    for (slong v = 0; v < S->G.nv; v++) {
        angle_cmp_v = (int)v;
        qsort(S->adj[v], (size_t)S->deg[v], sizeof(slong), cmp_angle);
    }
    /* fibres and edge permutations */
    slong n = S->n;
    S->fib = mth_xmalloc((size_t)(S->G.nv * n) * sizeof(cd));
    for (slong v = 0; v < S->G.nv && ok; v++) ok = fibre_roots(&S->D, S->G.v[v], S->fib + v * n);
    S->perm = mth_xmalloc((size_t)(S->G.ne * n) * sizeof(slong));
    cd* y = mth_xmalloc((size_t)n * sizeof(cd));
    for (slong e = 0; e < S->G.ne && ok; e++) {
        slong a = S->G.eu[e], b = S->G.ev[e];
        memcpy(y, S->fib + a * n, (size_t)n * sizeof(cd));
        ok = continue_segment(&S->D, S->G.v[a], S->G.v[b], y);
        for (slong s = 0; s < n && ok; s++) {
            slong best = -1;
            double bd = 1e300, second = 1e300;
            for (slong k = 0; k < n; k++) {
                double d = cabs2(csub(y[s], S->fib[b * n + k]));
                if (d < bd) { second = bd; bd = d; best = k; }
                else if (d < second) second = d;
            }
            if (n > 1 && !(bd < second / 4)) ok = 0;
            S->perm[e * n + s] = best;
        }
        /* a permutation */
        for (slong s = 0; s < n && ok; s++)
            for (slong t = s + 1; t < n; t++)
                if (S->perm[e * n + s] == S->perm[e * n + t]) ok = 0;
    }
    free(y);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Cycles and intersections                                           */
/* ------------------------------------------------------------------ */

/* A closed walk on the lifted graph: vertices vs[k] (downstairs), sheets
 * ss[k], edges es[k] from step k to k+1 (mod len). */
typedef struct {
    slong  len;
    slong* vs;
    slong* ss;
    slong* es;
} Walk;

static void walk_clear(Walk* w) { free(w->vs); free(w->ss); free(w->es); }

/* Position of edge e in the rotation at v. */
static slong rot_pos(const Surface* S, slong v, slong e) {
    for (slong k = 0; k < S->deg[v]; k++) if (S->adj[v][k] == e) return k;
    return -1;
}

/* Side of edge f relative to the passage e_in -> e_out at v: +1 left, -1
 * right, 0 on the passage. */
static int side_of(const Surface* S, slong v, slong e_in, slong e_out, slong f) {
    if (f == e_in || f == e_out) return 0;
    slong d = S->deg[v];
    slong pin = rot_pos(S, v, e_in), pout = rot_pos(S, v, e_out), pf = rot_pos(S, v, f);
    /* CCW from e_out to e_in is the left side */
    slong a = (pf - pout + d) % d, b = (pin - pout + d) % d;
    return a < b ? 1 : -1;
}

/* Twice the intersection number A . B. */
static slong intersect2(const Surface* S, const Walk* A, const Walk* B) {
    slong total = 0;
    for (slong i = 0; i < A->len; i++) {
        slong v = A->vs[i], s = A->ss[i];
        slong ain = A->es[(i + A->len - 1) % A->len], aout = A->es[i];
        for (slong j = 0; j < B->len; j++) {
            if (B->vs[j] != v || B->ss[j] != s) continue;
            slong bin = B->es[(j + B->len - 1) % B->len], bout = B->es[j];
            int s1 = side_of(S, v, ain, aout, bin), s2 = side_of(S, v, ain, aout, bout);
            total += s2 - s1;
        }
    }
    return total;
}

/* Spanning tree of the lifted graph (BFS from (0, 0)) and the fundamental
 * cycles of its non-tree edges. */
static slong fundamental_cycles(const Surface* S, Walk** out) {
    slong n = S->n, nv = S->G.nv;
    slong N = nv * n;
    slong* par = mth_xmalloc((size_t)N * sizeof(slong));      /* parent node      */
    slong* pe = mth_xmalloc((size_t)N * sizeof(slong));       /* edge to parent   */
    slong* depth = mth_xmalloc((size_t)N * sizeof(slong));
    for (slong i = 0; i < N; i++) par[i] = -2;
    slong* q = mth_xmalloc((size_t)N * sizeof(slong));
    slong qh = 0, qt = 0;
    par[0] = -1; pe[0] = -1; depth[0] = 0;
    q[qt++] = 0;
    while (qh < qt) {
        slong u = q[qh++];
        slong v = u / n, s = u % n;
        for (slong k = 0; k < S->deg[v]; k++) {
            slong e = S->adj[v][k];
            slong w = edge_other(&S->G, e, v);
            slong t = edge_sheet(S, e, v, s);
            slong x = w * n + t;
            if (par[x] != -2) continue;
            par[x] = u; pe[x] = e; depth[x] = depth[u] + 1;
            q[qt++] = x;
        }
    }
    slong ncyc = 0, cap = 16;
    Walk* W = mth_xmalloc((size_t)cap * sizeof(Walk));
    for (slong e = 0; e < S->G.ne; e++)
        for (slong s = 0; s < n; s++) {
            slong a = S->G.eu[e] * n + s;
            slong b = S->G.ev[e] * n + S->perm[e * n + s];
            if (par[a] == -2 || par[b] == -2) continue;
            if ((pe[b] == e && par[b] == a) || (pe[a] == e && par[a] == b)) continue;   /* tree edge */
            /* cycle: a -> (edge e) -> b -> tree path to lca -> back to a */
            slong* pa = mth_xmalloc((size_t)N * sizeof(slong));
            slong* pb = mth_xmalloc((size_t)N * sizeof(slong));
            slong la = 0, lb = 0, x = a, y = b;
            while (depth[x] > depth[y]) { pa[la++] = x; x = par[x]; }
            while (depth[y] > depth[x]) { pb[lb++] = y; y = par[y]; }
            while (x != y) { pa[la++] = x; x = par[x]; pb[lb++] = y; y = par[y]; }
            /* walk: lca, ..., (reverse pa) a, b, (pb) ..., back to lca */
            slong len = la + lb + 1;
            Walk w;
            w.len = len;
            w.vs = mth_xmalloc((size_t)len * sizeof(slong));
            w.ss = mth_xmalloc((size_t)len * sizeof(slong));
            w.es = mth_xmalloc((size_t)len * sizeof(slong));
            slong k = 0;
            slong* nodes = mth_xmalloc((size_t)len * sizeof(slong));
            nodes[k++] = x;                                     /* lca */
            for (slong i = la - 1; i >= 0; i--) nodes[k++] = pa[i];   /* down to a */
            for (slong i = 0; i < lb; i++) nodes[k++] = pb[i];        /* b up to lca's child */
            /* nodes: lca, ..., a, b, ..., (child of lca); closes back to lca */
            for (slong i = 0; i < len; i++) {
                w.vs[i] = nodes[i] / n;
                w.ss[i] = nodes[i] % n;
            }
            for (slong i = 0; i < len; i++) {
                slong u = nodes[i], uu = nodes[(i + 1) % len];
                slong ed;
                if (u == a && uu == b) ed = e;
                else if (par[uu] == u) ed = pe[uu];
                else ed = pe[u];
                w.es[i] = ed;
            }
            free(nodes);
            free(pa);
            free(pb);
            if (ncyc == cap) { cap *= 2; W = mth_xrealloc(W, (size_t)cap * sizeof(Walk)); }
            W[ncyc++] = w;
        }
    free(par); free(pe); free(depth); free(q);
    *out = W;
    return ncyc;
}

/* Integer symplectic basis from the intersection matrix K (m x m) of the
 * cycles: rows of T (2g x m) with T K T^t = J.  Returns g, or -1. */
static slong symplectic_basis(fmpz_mat_t T, const fmpz_mat_t K) {
    slong m = fmpz_mat_nrows(K);
    fmpz_mat_t V, KV;
    fmpz_mat_init(V, m, m);
    fmpz_mat_one(V);                      /* current vectors (rows) */
    fmpz_mat_init(KV, m, m);
    slong* used = mth_xcalloc((size_t)m, sizeof(slong));
    slong ga = 0;
    slong* ai = mth_xmalloc((size_t)m * sizeof(slong));
    slong* bi = mth_xmalloc((size_t)m * sizeof(slong));
    fmpz_t p, q, t;
    fmpz_init(p); fmpz_init(q); fmpz_init(t);
    for (;;) {
        /* pairing matrix of the current vectors: P = V K V^t */
        fmpz_mat_t Vt, P;
        fmpz_mat_init(Vt, m, m);
        fmpz_mat_init(P, m, m);
        fmpz_mat_transpose(Vt, V);
        fmpz_mat_mul(KV, V, K);
        fmpz_mat_mul(P, KV, Vt);
        /* a pivot with |P_ij| = 1 among unused */
        slong pi = -1, pj = -1;
        for (slong i = 0; i < m && pi < 0; i++) {
            if (used[i]) continue;
            for (slong j = 0; j < m; j++) {
                if (used[j] || i == j) continue;
                if (fmpz_is_pm1(fmpz_mat_entry(P, i, j))) { pi = i; pj = j; break; }
            }
        }
        if (pi < 0) {
            int any = 0;
            for (slong i = 0; i < m && !any; i++)
                for (slong j = 0; j < m; j++)
                    if (!used[i] && !used[j] && !fmpz_is_zero(fmpz_mat_entry(P, i, j))) any = 1;
            fmpz_mat_clear(Vt);
            fmpz_mat_clear(P);
            if (any) { ga = -1; }
            break;
        }
        /* orient so that P(a, b) = +1 */
        if (fmpz_cmp_si(fmpz_mat_entry(P, pi, pj), 0) < 0) { slong tt = pi; pi = pj; pj = tt; }
        used[pi] = used[pj] = 1;
        ai[ga] = pi;
        bi[ga] = pj;
        ga++;
        /* v <- v - P(v, b) a + P(v, a) b   for every other unused v */
        for (slong k = 0; k < m; k++) {
            if (used[k]) continue;
            fmpz_set(p, fmpz_mat_entry(P, k, pj));   /* P(v, b) */
            fmpz_set(q, fmpz_mat_entry(P, k, pi));   /* P(v, a) */
            for (slong c = 0; c < m; c++) {
                fmpz_mul(t, p, fmpz_mat_entry(V, pi, c));
                fmpz_sub(fmpz_mat_entry(V, k, c), fmpz_mat_entry(V, k, c), t);
                fmpz_mul(t, q, fmpz_mat_entry(V, pj, c));
                fmpz_add(fmpz_mat_entry(V, k, c), fmpz_mat_entry(V, k, c), t);
            }
        }
        fmpz_mat_clear(Vt);
        fmpz_mat_clear(P);
    }
    if (ga >= 0) {
        fmpz_mat_init(T, 2 * ga > 0 ? 2 * ga : 1, m);
        for (slong i = 0; i < ga; i++)
            for (slong c = 0; c < m; c++) {
                fmpz_set(fmpz_mat_entry(T, i, c), fmpz_mat_entry(V, ai[i], c));
                fmpz_set(fmpz_mat_entry(T, ga + i, c), fmpz_mat_entry(V, bi[i], c));
            }
    }
    fmpz_clear(p); fmpz_clear(q); fmpz_clear(t);
    free(used); free(ai); free(bi);
    fmpz_mat_clear(V);
    fmpz_mat_clear(KV);
    return ga;
}

/* ------------------------------------------------------------------ */
/*  Periods                                                            */
/* ------------------------------------------------------------------ */

typedef struct {
    slong      g;
    ac_bpoly_struct* P;     /* adjoint numerators (g)                     */
    ac_bpoly_t fy;
    const ac_bpoly_struct* f;
    slong      prec;
    DCurve*    dP;          /* the same in doubles (machine precision)     */
    DCurve     dfy;
} PerCtx;

/* acb value of an integer bpoly at (x, y). */
static void bpoly_eval_acb(acb_t out, const ac_bpoly_t B, const acb_t x, const acb_t y, slong prec) {
    acb_t c, t;
    acb_init(c); acb_init(t);
    acb_zero(out);
    for (slong j = B->len - 1; j >= 0; j--) {
        acb_mul(out, out, y, prec);
        acb_zero(c);
        for (slong i = fmpz_poly_degree(B->c + j); i >= 0; i--) {
            acb_mul(c, c, x, prec);
            acb_set_fmpz(t, B->c[j].coeffs + i);
            acb_add(c, c, t, prec);
        }
        acb_add(out, out, c, prec);
    }
    acb_clear(c); acb_clear(t);
}

/* Gauss-Legendre rules, cached per (N, precision): nodes descending from 1 to
 * -1 as arb_hypgeom_legendre_p_ui_root returns them (index k), with weights. */
typedef struct { slong N, prec; arb_ptr node, weight; } GLRule;
static GLRule* g_gl = NULL;
static slong g_ngl = 0;

static void gl_cache_clear(void) {
    for (slong i = 0; i < g_ngl; i++) {
        _arb_vec_clear(g_gl[i].node, g_gl[i].N);
        _arb_vec_clear(g_gl[i].weight, g_gl[i].N);
    }
    free(g_gl);
    g_gl = NULL;
    g_ngl = 0;
}

/* The rule is built in locals and committed (array grown, count bumped) only
 * once complete: a TimeConstrained timeout's backstop jump out of the root
 * loop then leaks the half-built vectors instead of leaving a cache entry with
 * uninitialised or partial nodes that every later period matrix would read. */
static const GLRule* gl_rule(slong N, slong prec) {
    for (slong i = 0; i < g_ngl; i++)
        if (g_gl[i].N == N && g_gl[i].prec >= prec) return g_gl + i;
    arb_ptr node = _arb_vec_init(N);
    arb_ptr weight = _arb_vec_init(N);
    for (slong k = 0; k < N; k++) {
        arb_hypgeom_legendre_p_ui_root(node + k, weight + k, (ulong)N, (ulong)k, prec);
        arb_get_mid_arb(node + k, node + k);
        arb_get_mid_arb(weight + k, weight + k);
    }
    if (g_ngl == 0) atexit(gl_cache_clear);
    g_gl = mth_xrealloc(g_gl, (size_t)(g_ngl + 1) * sizeof(GLRule));
    GLRule* r = g_gl + g_ngl;
    r->N = N;
    r->prec = prec;
    r->node = node;
    r->weight = weight;
    g_ngl++;                                  /* commit last */
    return r;
}

/* Integrals of the g differentials along one piece (x0 -> x1) of an edge, on
 * the sheet whose value at x0 is yfib[sheet] (doubles); res[j] += integral.
 * The piece is short against its distance to the branch points (see
 * edge_integrals), so Gauss-Legendre converges geometrically.  1 on success. */
static int edge_piece(const Surface* S, const PerCtx* C, cd x0, cd x1, const cd* yfib, slong sheet,
                      acb_ptr res) {
    cd y0 = yfib[sheet];
    if (C->prec <= 53 && C->dP) {
        /* machine precision: all in doubles (the continued sheet values are
         * converged Newton iterates already) */
        slong g = C->g, n = S->n;
        cd* prev = mth_xcalloc((size_t)g, sizeof(cd));
        cd* cur = mth_xcalloc((size_t)g, sizeof(cd));
        cd* yv = mth_xmalloc((size_t)n * sizeof(cd));
        cd* c = mth_xmalloc((size_t)(FLINT_MAX(C->dfy.n, n) + 2) * sizeof(cd));
        cd hx = cscale(csub(x1, x0), 0.5);
        int ok = 0;
        for (slong N = 12; N <= 1536; N *= 2) {
            const GLRule* rule = gl_rule(N, 64);
            memcpy(yv, yfib, (size_t)n * sizeof(cd));
            for (slong j = 0; j < g; j++) cur[j] = cmk(0, 0);
            double tprev = 0;
            int cont_ok = 1;
            for (slong k = N - 1; k >= 0 && cont_ok; k--) {
                double nd = arf_get_d(arb_midref(rule->node + k), ARF_RND_NEAR);
                double wd = arf_get_d(arb_midref(rule->weight + k), ARF_RND_NEAR);
                double tn = (nd + 1) / 2;
                cd xa = cadd(x0, cscale(csub(x1, x0), tprev));
                cd xb = cadd(x0, cscale(csub(x1, x0), tn));
                if (tn > tprev) cont_ok = continue_segment(&S->D, xa, xb, yv);
                tprev = tn;
                cd y = yv[sheet], fyv, dum;
                dcurve_coeffs(&C->dfy, xb, c, NULL);
                dpoly_eval(c, C->dfy.n, y, &fyv, &dum);
                for (slong j = 0; j < g; j++) {
                    cd pv;
                    dcurve_coeffs(C->dP + j, xb, c, NULL);
                    dpoly_eval(c, C->dP[j].n, y, &pv, &dum);
                    cur[j] = cadd(cur[j], cscale(cdiv(pv, fyv), wd));
                }
            }
            if (!cont_ok) break;
            for (slong j = 0; j < g; j++) cur[j] = cmul(cur[j], hx);
            if (N > 12) {
                int agree = 1;
                for (slong j = 0; j < g && agree; j++)
                    if (cabs2(csub(cur[j], prev[j])) > 1e-13 * (1 + cabs2(cur[j]))) agree = 0;
                if (agree) { ok = 1; break; }
            }
            memcpy(prev, cur, (size_t)g * sizeof(cd));
        }
        if (ok)
            for (slong j = 0; j < g; j++) {
                acb_t t;
                acb_init(t);
                acb_set_d_d(t, cur[j].re, cur[j].im);
                acb_add(res + j, res + j, t, C->prec + 20);
                acb_clear(t);
            }
        free(prev); free(cur); free(yv); free(c);
        return ok;
    }
    slong prec = C->prec + 20;
    slong g = C->g;
    acb_ptr prev = _acb_vec_init(g), cur = _acb_vec_init(g);
    int ok = 0;
    for (slong N = 12; N <= 1536; N *= 2) {
        _acb_vec_zero(cur, g);
        /* nodes on (0, 1) in increasing order, continued from y0 */
        cd yc = y0;
        double tprev = 0;
        cd* yv = mth_xmalloc((size_t)S->n * sizeof(cd));
        memcpy(yv, yfib, (size_t)S->n * sizeof(cd));
        int cont_ok = 1;
        acb_t x, y, fv, fyv, step, w, dx, tmp;
        acb_init(x); acb_init(y); acb_init(fv); acb_init(fyv); acb_init(step);
        acb_init(w); acb_init(dx); acb_init(tmp);
        arb_t node, weight;
        arb_init(node); arb_init(weight);
        /* dx = (x1 - x0)/2 */
        {
            /* exact: the endpoints are doubles, their difference is not */
            acb_t xa, xb;
            acb_init(xa);
            acb_init(xb);
            acb_set_d_d(xa, x0.re, x0.im);
            acb_set_d_d(xb, x1.re, x1.im);
            acb_sub(dx, xb, xa, prec);
            acb_mul_2exp_si(dx, dx, -1);
            acb_clear(xa);
            acb_clear(xb);
        }
        for (slong k = N - 1; k >= 0 && cont_ok; k--) {      /* roots descend from 1 to -1 */
            {
                const GLRule* rule = gl_rule(N, prec);
                arb_set(node, rule->node + k);
                arb_set(weight, rule->weight + k);
            }
            double tn = (arf_get_d(arb_midref(node), ARF_RND_NEAR) + 1) / 2;
            (void)tprev;
            /* continue all sheets from the previous node to this one; ours is index s */
            {
                cd xa = cadd(x0, cscale(csub(x1, x0), tprev));
                cd xb = cadd(x0, cscale(csub(x1, x0), tn));
                if (tn > tprev) cont_ok = continue_segment(&S->D, xa, xb, yv);
                yc = yv[sheet];
            }
            tprev = tn;
            /* refine at the working precision */
            arb_add_ui(acb_realref(tmp), node, 1, prec);         /* (node + 1) */
            arb_zero(acb_imagref(tmp));
            acb_mul(x, dx, tmp, prec);                           /* dx (node + 1) */
            acb_t x0a;
            acb_init(x0a);
            acb_set_d_d(x0a, x0.re, x0.im);
            acb_add(x, x, x0a, prec);
            acb_get_mid(x, x);
            acb_clear(x0a);
            acb_set_d_d(y, yc.re, yc.im);
            for (int it = 0; it < 64; it++) {
                bpoly_eval_acb(fv, C->f, x, y, prec);
                bpoly_eval_acb(fyv, C->fy, x, y, prec);
                acb_get_mid(fv, fv);
                acb_get_mid(fyv, fyv);
                acb_div(step, fv, fyv, prec);
                acb_get_mid(step, step);
                acb_sub(y, y, step, prec);
                acb_get_mid(y, y);
                if (acb_is_zero(step) || arf_cmpabs_2exp_si(arb_midref(acb_realref(step)), -prec) < 0) {
                    if (arf_cmpabs_2exp_si(arb_midref(acb_imagref(step)), -prec) < 0) break;
                }
            }
            /* get rid of the error radius growth: keep the midpoint */
            acb_get_mid(y, y);
            bpoly_eval_acb(fyv, C->fy, x, y, prec);
            acb_get_mid(fyv, fyv);
            for (slong j = 0; j < g; j++) {
                bpoly_eval_acb(w, C->P + j, x, y, prec);
                acb_get_mid(w, w);
                acb_div(w, w, fyv, prec);
                acb_mul_arb(w, w, weight, prec);
                acb_add(cur + j, cur + j, w, prec);
            }
        }
        for (slong j = 0; j < g; j++) { acb_mul(cur + j, cur + j, dx, prec); acb_get_mid(cur + j, cur + j); }
        acb_clear(x); acb_clear(y); acb_clear(fv); acb_clear(fyv); acb_clear(step);
        acb_clear(w); acb_clear(dx); acb_clear(tmp);
        arb_clear(node); arb_clear(weight);
        free(yv);
        if (!cont_ok) break;
        if (N > 12) {
            int agree = 1;
            for (slong j = 0; j < g && agree; j++) {
                acb_t d;
                acb_init(d);
                acb_sub(d, cur + j, prev + j, prec);
                acb_get_mid(d, d);
                arb_t a;
                arb_init(a);
                acb_abs(a, d, prec);
                /* relative to the integral (an absolute 2^-prec test never passes
                 * for a large one, and is vacuous for a tiny one) */
                arb_t m;
                arb_init(m);
                acb_abs(m, cur + j, prec);
                arb_get_mid_arb(m, m);
                if (arf_cmpabs_2exp_si(arb_midref(m), 0) < 0) arb_one(m);
                arb_mul_2exp_si(m, m, -C->prec - 4);
                if (arf_cmpabs(arb_midref(a), arb_midref(m)) > 0) agree = 0;
                arb_clear(m);
                arb_clear(a);
                acb_clear(d);
            }
            if (agree) { ok = 1; break; }
        }
        _acb_vec_set(prev, cur, g);
    }
    if (ok) _acb_vec_add(res, res, cur, g, prec);
    _acb_vec_clear(prev, g);
    _acb_vec_clear(cur, g);
    return ok;
}

/* Distance from the segment [a, b] to the point p. */
static double seg_dist(cd a, cd b, cd p) {
    cd ab = csub(b, a), ap = csub(p, a);
    double l2 = ab.re * ab.re + ab.im * ab.im;
    double t = l2 > 0 ? (ap.re * ab.re + ap.im * ab.im) / l2 : 0;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    return cabs2(csub(p, cadd(a, cscale(ab, t))));
}

/* Split [a, b] (in place, appending the interior break points in order) until
 * every piece is no longer than its distance to the nearest branch point: the
 * Bernstein ellipse of a piece then reaches rho >= 2 + sqrt(5), and N nodes give
 * about 2.1 N bits whatever the edge.  A Voronoi edge can pass close to a branch
 * point it does not separate (a thin cell); one rule over the whole edge then
 * needs thousands of nodes at 30 digits and gave up ("did not converge"). */
static void split_piece(const VGraph* G, cd a, cd b, int depth, cd* pts, slong* np, slong cap) {
    double d = 1e300;
    for (slong k = 0; k < G->nb; k++) d = fmin(d, seg_dist(a, b, G->b[k]));
    if (depth < 24 && *np + 2 < cap && cabs2(csub(b, a)) > d) {
        cd m = cscale(cadd(a, b), 0.5);
        split_piece(G, a, m, depth + 1, pts, np, cap);
        pts[(*np)++] = m;
        split_piece(G, m, b, depth + 1, pts, np, cap);
    }
}

/* Integrals of the differentials along edge (x0 -> x1) on the sheet whose
 * value at x0 is yfib[sheet]; res[j] += integral.  The edge is cut into pieces
 * (split_piece); the fibre is continued from piece to piece, keeping the sheet
 * order, so the sheet index names the same branch throughout.  1 on success. */
static int edge_integrals(const Surface* S, const PerCtx* C, cd x0, cd x1, const cd* yfib, slong sheet,
                          acb_ptr res) {
    enum { CAP = 4096 };
    cd* pts = mth_xmalloc((size_t)CAP * sizeof(cd));
    slong np = 0;
    pts[np++] = x0;
    split_piece(&S->G, x0, x1, 0, pts, &np, CAP - 1);
    pts[np++] = x1;
    slong n = S->n;
    cd* yv = mth_xmalloc((size_t)n * sizeof(cd));
    memcpy(yv, yfib, (size_t)n * sizeof(cd));
    int ok = 1;
    for (slong k = 0; k + 1 < np && ok; k++) {
        ok = edge_piece(S, C, pts[k], pts[k + 1], yv, sheet, res);
        if (ok && k + 2 < np) ok = continue_segment(&S->D, pts[k], pts[k + 1], yv);
    }
    free(yv);
    free(pts);
    return ok;
}

/* The differentials w_j = P_j / f_y of HolomorphicDifferentials[c]. */
static int perctx_build(PerCtx* C, AcCurve* c, slong g, slong prec) {
    memset(C, 0, sizeof *C);
    C->g = g;
    C->prec = prec;
    C->f = c->f;
    ac_bpoly_init(C->fy);
    ac_bpoly_deriv_y(C->fy, c->f);
    C->P = flint_malloc((size_t)g * sizeof(ac_bpoly_struct));
    for (slong j = 0; j < g; j++) ac_bpoly_init(C->P + j);
    Expr* ad = ac_apply_property(c, "HolomorphicDifferentials");
    int ok = ad && (slong)ad->data.function.arg_count == g;
    fmpq_t sc;
    fmpq_init(sc);
    for (slong j = 0; ok && j < g; j++) {
        Expr* fye = ac_bpoly_to_expr(C->fy, c->x, c->y);
        Expr* num = ac_eval(ac_fn(SYM_Together, 1, ac_fn(SYM_Times, 2, expr_copy(ad->data.function.args[j]), fye)));
        ok = ac_bpoly_from_expr_content(C->P + j, num, c->x, c->y, sc);
        /* the numerator is content * P_j: keep the exact differential */
        if (ok && !fmpq_is_one(sc)) {
            for (slong k = 0; k < C->P[j].len; k++)
                fmpz_poly_scalar_mul_fmpz(C->P[j].c + k, C->P[j].c + k, fmpq_numref(sc));
            /* a denominator is absorbed by scaling f_y would change every w;
             * the adjoint basis is integral and primitive, so sc is an integer */
            if (!fmpz_is_one(fmpq_denref(sc))) ok = 0;
        }
        expr_free(num);
    }
    fmpq_clear(sc);
    if (ad) expr_free(ad);
    if (ok) {
        C->dP = mth_xmalloc((size_t)g * sizeof(DCurve));
        for (slong j = 0; j < g; j++) dcurve_init(C->dP + j, C->P + j);
        dcurve_init(&C->dfy, C->fy);
    }
    return ok;
}

static void perctx_clear(PerCtx* C) {
    if (C->dP) {
        for (slong j = 0; j < C->g; j++) dcurve_clear(C->dP + j);
        free(C->dP);
        dcurve_clear(&C->dfy);
    }
    for (slong j = 0; j < C->g; j++) ac_bpoly_clear(C->P + j);
    flint_free(C->P);
    ac_bpoly_clear(C->fy);
}

/* Integrals along the lifted edges, memoised: memo[(e * n + s) * g + j] is the
 * integral along edge e from eu[e] on sheet s (computed once); a traversal from
 * ev[e] is minus the integral from eu[e] on the corresponding sheet. */
typedef struct {
    acb_ptr        val;
    unsigned char* have;
} EdgeMemo;

static int memo_edge(const Surface* S, const PerCtx* C, EdgeMemo* M, slong e, slong s) {
    slong n = S->n, g = C->g;
    if (M->have[e * n + s]) return 1;
    acb_ptr r = M->val + (e * n + s) * g;
    _acb_vec_zero(r, g);
    slong a = S->G.eu[e], b = S->G.ev[e];
    if (!edge_integrals(S, C, S->G.v[a], S->G.v[b], S->fib + a * n, s, r)) return 0;
    M->have[e * n + s] = 1;
    return 1;
}

/* The integrals of the differentials along a walk. */
static int walk_integrals(const Surface* S, const PerCtx* C, EdgeMemo* M, const Walk* W, acb_ptr res) {
    slong n = S->n, g = C->g;
    _acb_vec_zero(res, g);
    for (slong i = 0; i < W->len; i++) {
        slong v = W->vs[i], s = W->ss[i], e = W->es[i];
        if (S->G.eu[e] == v) {
            if (!memo_edge(S, C, M, e, s)) return 0;
            _acb_vec_add(res, res, M->val + (e * n + s) * g, g, C->prec + 20);
        } else {
            /* from ev[e] on sheet s: minus the forward integral on the sheet at eu[e] */
            slong s0 = edge_sheet(S, e, v, s);
            if (!memo_edge(S, C, M, e, s0)) return 0;
            _acb_vec_sub(res, res, M->val + (e * n + s0) * g, g, C->prec + 20);
        }
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/*  The full computation (cached per curve and precision)              */
/* ------------------------------------------------------------------ */

typedef struct {
    slong   g;
    slong   prec;
    int     have_periods;  /* 0: only the surface (MonodromyGroup)          */
    acb_mat_t A, B, Omega;
    Surface S;
    Walk*   cyc;
    slong   ncyc;
    fmpz_mat_t T;          /* symplectic basis in terms of the cycles      */
} RiemannData;

static void riemann_free(void* p) {
    RiemannData* R = p;
    if (!R) return;
    acb_mat_clear(R->A);
    acb_mat_clear(R->B);
    acb_mat_clear(R->Omega);
    for (slong i = 0; i < R->ncyc; i++) walk_clear(R->cyc + i);
    free(R->cyc);
    fmpz_mat_clear(R->T);
    surface_clear(&R->S);
    free(R);
}

static RiemannData* riemann_compute(AcCurve* c, slong prec, const char* H, int need_periods) {
    /* cached? (ext[0]).  The surface does not depend on the precision (it is
     * built in doubles); the periods do. */
    RiemannData* R = c->ext[0];
    if (R && !need_periods) return R;
    if (R && R->have_periods && R->prec >= prec) return R;
    Expr* ge = ac_apply_property(c, "Genus");
    slong g = (ge && ge->type == EXPR_INTEGER) ? (slong)ge->data.integer : -1;
    if (ge) expr_free(ge);
    if (g < 1) {
        if (g == 0) ac_msg(H, "genus", "%s", "The curve has genus 0: its Riemann surface is the sphere.");
        return NULL;
    }
    R = mth_xcalloc(1, sizeof(RiemannData));
    R->g = g;
    R->prec = prec;
    acb_mat_init(R->A, g, g);
    acb_mat_init(R->B, g, g);
    acb_mat_init(R->Omega, g, g);
    fmpz_mat_init(R->T, 1, 1);
    int ok = surface_build(&R->S, c->f);
    if (!ok) ac_msg(H, "path", "%s", "The analytic continuation along the Voronoi paths failed.");
    if (ok && !need_periods) {
        /* the monodromy needs the lifted graph only */
        if (c->ext[0]) riemann_free(c->ext[0]);
        c->ext[0] = R;
        c->ext_free[0] = riemann_free;
        return R;
    }
    if (ok) {
        R->ncyc = fundamental_cycles(&R->S, &R->cyc);
        fmpz_mat_t K;
        fmpz_mat_init(K, R->ncyc, R->ncyc);
        for (slong i = 0; i < R->ncyc && ok; i++)
            for (slong j = 0; j < R->ncyc; j++) {
                slong v2 = intersect2(&R->S, R->cyc + i, R->cyc + j);
                if (v2 % 2 != 0) ok = 0;
                fmpz_set_si(fmpz_mat_entry(K, i, j), v2 / 2);
            }
        fmpz_mat_clear(R->T);
        slong gg = ok ? symplectic_basis(R->T, K) : -1;
        if (!ok || gg != g) {
            if (gg >= 0) fmpz_mat_clear(R->T);
            fmpz_mat_init(R->T, 1, 1);
            ac_msg(H, "homol", "Internal inconsistency: the intersection form has rank %ld, the genus is %ld.",
                   (long)(2 * gg), (long)g);
            ok = 0;
        }
        fmpz_mat_clear(K);
    }
    if (ok) {
        PerCtx C;
        ok = perctx_build(&C, c, g, prec);
        /* period of each cycle */
        acb_mat_t Pc;
        acb_mat_init(Pc, g, R->ncyc);
        acb_ptr tmp = _acb_vec_init(g);
        EdgeMemo M;
        M.val = _acb_vec_init(R->S.G.ne * R->S.n * g);
        M.have = mth_xcalloc((size_t)(R->S.G.ne * R->S.n), 1);
        for (slong k = 0; k < R->ncyc && ok; k++) {
            /* only cycles used by the symplectic basis */
            int used = 0;
            for (slong r = 0; r < 2 * g && !used; r++) if (!fmpz_is_zero(fmpz_mat_entry(R->T, r, k))) used = 1;
            if (!used) continue;
            ok = walk_integrals(&R->S, &C, &M, R->cyc + k, tmp);
            for (slong j = 0; j < g && ok; j++) acb_set(acb_mat_entry(Pc, j, k), tmp + j);
        }
        if (!ok) ac_msg(H, "quad", "%s", "The period integrals did not converge.");
        if (ok) {
            /* A = Pc T_a^t, B = Pc T_b^t */
            for (slong j = 0; j < g; j++)
                for (slong i = 0; i < g; i++) {
                    acb_zero(acb_mat_entry(R->A, j, i));
                    acb_zero(acb_mat_entry(R->B, j, i));
                    for (slong k = 0; k < R->ncyc; k++) {
                        acb_addmul_fmpz(acb_mat_entry(R->A, j, i), acb_mat_entry(Pc, j, k), fmpz_mat_entry(R->T, i, k), prec + 20);
                        acb_addmul_fmpz(acb_mat_entry(R->B, j, i), acb_mat_entry(Pc, j, k), fmpz_mat_entry(R->T, g + i, k), prec + 20);
                    }
                }
            acb_mat_t Ai;
            acb_mat_init(Ai, g, g);
            ok = acb_mat_inv(Ai, R->A, prec + 20);
            if (ok) acb_mat_mul(R->Omega, Ai, R->B, prec + 20);
            acb_mat_clear(Ai);
            if (ok) {
                /* orientation: Im Omega must be positive definite; if negative,
                 * the intersection convention was reversed: b -> -b */
                arb_mat_t Y, L;
                arb_mat_init(Y, g, g);
                arb_mat_init(L, g, g);
                for (slong i = 0; i < g; i++)
                    for (slong j = 0; j < g; j++)
                        arb_set(arb_mat_entry(Y, i, j), acb_imagref(acb_mat_entry(R->Omega, i, j)));
                if (!arb_mat_cho(L, Y, prec)) {
                    arb_mat_neg(Y, Y);
                    if (arb_mat_cho(L, Y, prec)) {
                        acb_mat_neg(R->B, R->B);
                        acb_mat_neg(R->Omega, R->Omega);
                        for (slong i = 0; i < g; i++)
                            for (slong k = 0; k < R->ncyc; k++)
                                fmpz_neg(fmpz_mat_entry(R->T, g + i, k), fmpz_mat_entry(R->T, g + i, k));
                    } else ok = 0;
                }
                /* symmetry */
                for (slong i = 0; i < g && ok; i++)
                    for (slong j = i + 1; j < g; j++) {
                        acb_t d;
                        acb_init(d);
                        acb_sub(d, acb_mat_entry(R->Omega, i, j), acb_mat_entry(R->Omega, j, i), prec);
                        acb_get_mid(d, d);
                        arb_t a;
                        arb_init(a);
                        acb_abs(a, d, prec);
                        if (arf_cmpabs_2exp_si(arb_midref(a), -(prec / 2)) > 0) ok = 0;
                        arb_clear(a);
                        acb_clear(d);
                    }
                /* Return Omega exactly symmetric: each pair of transposed
                 * entries becomes its average. The true Omega is symmetric,
                 * so it lies in both balls and hence in their average; the
                 * enclosure stays rigorous. Without this the two entries
                 * differed in the last bits and SiegelTheta / SiegelReduce,
                 * which then tested symmetry exactly, rejected the matrix. */
                for (slong i = 0; i < g && ok; i++)
                    for (slong j = i + 1; j < g; j++) {
                        acb_t s2;
                        acb_init(s2);
                        acb_add(s2, acb_mat_entry(R->Omega, i, j), acb_mat_entry(R->Omega, j, i), prec);
                        acb_mul_2exp_si(s2, s2, -1);
                        acb_set(acb_mat_entry(R->Omega, i, j), s2);
                        acb_set(acb_mat_entry(R->Omega, j, i), s2);
                        acb_clear(s2);
                    }
                arb_mat_clear(Y);
                arb_mat_clear(L);
                if (!ok) ac_msg(H, "riem", "%s", "Internal inconsistency: the Riemann matrix is not symmetric with positive-definite imaginary part.");
            }
        }
        _acb_vec_clear(tmp, g);
        _acb_vec_clear(M.val, R->S.G.ne * R->S.n * g);
        free(M.have);
        acb_mat_clear(Pc);
        perctx_clear(&C);
    }
    if (!ok) {
        riemann_free(R);
        return NULL;
    }
    R->have_periods = 1;
    if (c->ext[0]) riemann_free(c->ext[0]);
    c->ext[0] = R;
    c->ext_free[0] = riemann_free;
    return R;
}

/* ------------------------------------------------------------------ */
/*  Properties                                                         */
/* ------------------------------------------------------------------ */

static slong prop_prec(Expr* const* r, size_t n, const char* H) {
    slong p = ac_working_precision(r, n, 53);
    if (p < 0) ac_msg(H, "wprec", "%s", "WorkingPrecision must be a positive number or MachinePrecision.");
    return p;
}

static Expr* prop_period_matrix(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_PeriodMatrix;
    slong prec = prop_prec(r, n, H);
    if (prec < 0) return NULL;
    RiemannData* R = riemann_compute(c, prec, H, 1);
    if (!R) return NULL;
    slong g = R->g;
    acb_mat_t AB;
    acb_mat_init(AB, g, 2 * g);
    for (slong i = 0; i < g; i++)
        for (slong j = 0; j < g; j++) {
            acb_set(acb_mat_entry(AB, i, j), acb_mat_entry(R->A, i, j));
            acb_set(acb_mat_entry(AB, i, g + j), acb_mat_entry(R->B, i, j));
        }
    ac_acb_mat_trim(AB, prec, 0);
    Expr* out = ac_acb_mat_to_expr(AB, prec);
    acb_mat_clear(AB);
    return out;
}

static Expr* prop_riemann_matrix(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_PeriodMatrix;
    slong prec = prop_prec(r, n, H);
    if (prec < 0) return NULL;
    RiemannData* R = riemann_compute(c, prec, H, 1);
    if (!R) return NULL;
    acb_mat_t W;
    acb_mat_init(W, R->g, R->g);
    acb_mat_set(W, R->Omega);
    ac_acb_mat_trim(W, prec, 0);
    Expr* out = ac_acb_mat_to_expr(W, prec);
    acb_mat_clear(W);
    return out;
}

/* A double complex as an Expr, with a component below 10^-13 of the scale
 * (max of |z| and the given scale) set to 0: the noise of a Newton-polished
 * root or a circumcentre (3e-210 I on a real sheet, -4e-17 for a vertex at 0). */
static Expr* cd_expr(cd z, double scale) {
    double s = fmax(scale, cabs2(z));
    double re = fabs(z.re) < 1e-13 * s ? 0.0 : z.re;
    double im = fabs(z.im) < 1e-13 * s ? 0.0 : z.im;
    return ac_eval(ac_fn(SYM_Complex, 2, expr_new_real(re), expr_new_real(im)));
}

/* The size of the branch-point configuration (at least 1). */
static double graph_scale(const VGraph* G) {
    double s = 1;
    for (slong k = 0; k < G->nb; k++) s = fmax(s, cabs2(G->b[k]));
    return s;
}

static Expr* walk_expr(const Surface* S, const Walk* w) {
    Expr** it = mth_xmalloc((size_t)(w->len + 1) * sizeof(Expr*));
    for (slong i = 0; i <= w->len; i++) {
        slong k = i % w->len;
        Expr* xe = cd_expr(S->G.v[w->vs[k]], graph_scale(&S->G));
        it[i] = ac_list((Expr*[]){ xe, expr_new_integer(w->ss[k] + 1) }, 2);
    }
    Expr* l = ac_list(it, (size_t)(w->len + 1));
    free(it);
    return l;
}

/* The basis cycles as lists of {x, sheet} along the paths (sheet 1-based, the
 * sheet order of the fibre over each vertex), with integer combination. */
static Expr* prop_homology(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_HomologyBasis;
    slong prec = prop_prec(r, n, H);
    if (prec < 0) return NULL;
    RiemannData* R = riemann_compute(c, prec, H, 1);
    if (!R) return NULL;
    slong g = R->g;
    Expr** cyc = mth_xmalloc((size_t)(R->ncyc > 0 ? R->ncyc : 1) * sizeof(Expr*));
    for (slong k = 0; k < R->ncyc; k++) cyc[k] = walk_expr(&R->S, R->cyc + k);
    Expr** rows = mth_xmalloc((size_t)(2 * g) * sizeof(Expr*));
    for (slong i = 0; i < 2 * g; i++) {
        Expr** it = mth_xmalloc((size_t)(R->ncyc > 0 ? R->ncyc : 1) * sizeof(Expr*));
        for (slong k = 0; k < R->ncyc; k++) it[k] = ac_fmpz_to_expr(fmpz_mat_entry(R->T, i, k));
        rows[i] = ac_list(it, (size_t)R->ncyc);
        free(it);
    }
    Expr* a = ac_list(rows, (size_t)g);
    Expr* b = ac_list(rows + g, (size_t)g);
    free(rows);
    Expr* rules[3] = { ac_srule("Cycles", ac_list(cyc, (size_t)R->ncyc)),
                       ac_srule("a", a), ac_srule("b", b) };
    free(cyc);
    return ac_eval(expr_new_function(expr_new_symbol(SYM_Association), rules, 3));
}

/* The edge at vertex v that starts the face of the planar graph winding once
 * (counterclockwise) about the point b, traversed with the interior on the
 * left (at each vertex leave by the edge just clockwise of the arriving one);
 * -1 when v is not on such a face. */
static slong face_about(const Surface* S, slong v, cd b) {
    for (slong j = 0; j < S->deg[v]; j++) {
        slong e0 = S->adj[v][j];
        double wind = 0;
        slong u = v, e = e0;
        int len = 0;
        for (;;) {
            slong w = edge_other(&S->G, e, u);
            double a1 = atan2(S->G.v[u].im - b.im, S->G.v[u].re - b.re);
            double a2 = atan2(S->G.v[w].im - b.im, S->G.v[w].re - b.re);
            double d = a2 - a1;
            while (d > M_PI) d -= 2 * M_PI;
            while (d < -M_PI) d += 2 * M_PI;
            wind += d;
            slong pw = rot_pos(S, w, e);
            slong en = S->adj[w][(pw - 1 + S->deg[w]) % S->deg[w]];
            u = w;
            e = en;
            if (++len > 100000) break;
            if (u == v && e == e0) break;
        }
        if (fabs(wind - 2 * M_PI) < 1e-6) return e0;
    }
    return -1;
}

/* Monodromy around each branch point: the boundary of its Voronoi cell. */
static Expr* prop_monodromy(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_MonodromyGroup;
    slong prec = prop_prec(r, n, H);
    if (prec < 0) return NULL;
    RiemannData* R = riemann_compute(c, prec < 53 ? 53 : prec, H, 0);
    if (!R) return NULL;
    const Surface* S = &R->S;
    slong nsh = S->n, nb = S->G.nb;
    /* tree paths from the base vertex 0 (downstairs BFS) */
    slong nv = S->G.nv;
    slong* par = mth_xmalloc((size_t)nv * sizeof(slong));
    slong* pe = mth_xmalloc((size_t)nv * sizeof(slong));
    for (slong i = 0; i < nv; i++) par[i] = -2;
    slong* q = mth_xmalloc((size_t)nv * sizeof(slong));
    slong qh = 0, qt = 0;
    par[0] = -1;
    q[qt++] = 0;
    while (qh < qt) {
        slong u = q[qh++];
        for (slong k = 0; k < S->deg[u]; k++) {
            slong e = S->adj[u][k], w = edge_other(&S->G, e, u);
            if (par[w] != -2) continue;
            par[w] = u; pe[w] = e;
            q[qt++] = w;
        }
    }
    uint32_t* perm = mth_xmalloc((size_t)nsh * sizeof(uint32_t));
    uint32_t* tmp = mth_xmalloc((size_t)nsh * sizeof(uint32_t));
    uint32_t* total = mth_xmalloc((size_t)nsh * sizeof(uint32_t));
    for (slong s = 0; s < nsh; s++) total[s] = (uint32_t)s;
    Expr** items = mth_xmalloc((size_t)(nb + 1) * sizeof(Expr*));
    slong made = 0;
    int ok = 1;
    for (slong k = 0; k < nb && ok; k++) {
        cd bk = S->G.b[k];
        /* a vertex of b_k's cell with the face (edge) that winds once about b_k.
         * The vertex nearest b_k need not lie on its cell (a long thin cell has
         * its vertices far away while a neighbour's are close), so candidates are
         * tried in order of distance until a face around b_k is found. */
        slong start = -1, face_e = -1;
        {
            slong* ord = mth_xmalloc((size_t)nv * sizeof(slong));
            double* dist = mth_xmalloc((size_t)nv * sizeof(double));
            for (slong v = 0; v < nv; v++) { ord[v] = v; dist[v] = cabs2(csub(S->G.v[v], bk)); }
            for (slong i = 1; i < nv; i++) {             /* insertion sort: nv is small */
                slong o = ord[i];
                slong j = i;
                while (j > 0 && dist[ord[j - 1]] > dist[o]) { ord[j] = ord[j - 1]; j--; }
                ord[j] = o;
            }
            for (slong i = 0; i < nv && face_e < 0; i++) {
                slong cand = ord[i];
                face_e = face_about(S, cand, bk);
                if (face_e >= 0) start = cand;
            }
            free(ord);
            free(dist);
        }
        if (face_e < 0) { ok = 0; break; }
        /* sheets: carry the sheet labels from the base to start, around, back */
        for (slong s = 0; s < nsh; s++) perm[s] = (uint32_t)s;
        /* path base -> start */
        slong* path = mth_xmalloc((size_t)nv * sizeof(slong));
        slong pl = 0;
        for (slong v = start; v != 0; v = par[v]) path[pl++] = v;
        /* apply edges from the base outwards */
        for (slong i = pl - 1; i >= 0; i--) {
            slong v = path[i], e = pe[v], u = par[v];
            for (slong s = 0; s < nsh; s++) tmp[s] = (uint32_t)edge_sheet(S, e, u, (slong)perm[s]);
            memcpy(perm, tmp, (size_t)nsh * sizeof(uint32_t));
        }
        /* around the cell (face_about: interior on the left) */
        slong v = start;
        {
            slong e = face_e;
            int len = 0;
            for (;;) {
                slong w = edge_other(&S->G, e, v);
                for (slong s = 0; s < nsh; s++) tmp[s] = (uint32_t)edge_sheet(S, e, v, (slong)perm[s]);
                memcpy(perm, tmp, (size_t)nsh * sizeof(uint32_t));
                slong pw = rot_pos(S, w, e);
                slong en = S->adj[w][(pw - 1 + S->deg[w]) % S->deg[w]];
                v = w;
                e = en;
                if (++len > 100000) { ok = 0; break; }
                if (v == start && e == face_e) break;
            }
        }
        /* back to the base */
        for (slong i = 0; ok && i < pl; i++) {
            slong vv = path[i], e = pe[vv], u = par[vv];
            for (slong s = 0; s < nsh; s++) tmp[s] = (uint32_t)edge_sheet(S, e, vv, (slong)perm[s]);
            memcpy(perm, tmp, (size_t)nsh * sizeof(uint32_t));
            (void)u;
        }
        free(path);
        if (!ok) break;
        Expr* bx = cd_expr(bk, graph_scale(&S->G));
        items[k] = ac_rule(bx, ac_perm_to_cycles(perm, (uint32_t)nsh));
        made = k + 1;
        /* total: around all finite branch points in angular order is the inverse of
         * the monodromy at infinity -- not needed for the per-point output */
        ac_perm_mul(tmp, total, perm, (uint32_t)nsh);
        memcpy(total, tmp, (size_t)nsh * sizeof(uint32_t));
    }
    Expr* out = NULL;
    if (ok) {
        Expr** sh = mth_xmalloc((size_t)nsh * sizeof(Expr*));
        for (slong s = 0; s < nsh; s++)
            sh[s] = cd_expr(S->fib[s], 0);
        Expr* base = cd_expr(S->G.v[0], graph_scale(&S->G));
        /* transitivity check */
        const uint32_t** gens = mth_xmalloc((size_t)(nb > 0 ? nb : 1) * sizeof(uint32_t*));
        (void)gens;
        free(gens);
        Expr* rules[3] = { ac_srule("BasePoint", base), ac_srule("Sheets", ac_list(sh, (size_t)nsh)),
                           ac_srule("Monodromy", ac_list(items, (size_t)nb)) };
        free(sh);
        out = ac_eval(expr_new_function(expr_new_symbol(SYM_Association), rules, 3));
    } else {
        for (slong k = 0; k < made; k++) expr_free(items[k]);
        ac_msg(H, "path", "%s", "A loop around a branch point could not be traced.");
    }
    free(items);
    free(perm); free(tmp); free(total);
    free(par); free(pe); free(q);
    return out;
}

/* A point {x, y} as doubles (numericalised through N). */
static int point_cd(const Expr* P, cd* x, cd* y) {
    if (!ac_is_head(P, SYM_List) || P->data.function.arg_count != 2) return 0;
    cd out[2];
    for (int i = 0; i < 2; i++) {
        Expr* v = ac_eval(ac_fn(SYM_N, 2, expr_copy(P->data.function.args[i]), expr_new_integer(30)));
        acb_t z;
        acb_init(z);
        int ok = ac_expr_to_acb(z, v, 128, NULL);
        out[i] = cmk(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
                     arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
        acb_clear(z);
        expr_free(v);
        if (!ok) return 0;
    }
    *x = out[0];
    *y = out[1];
    return 1;
}

/* An endpoint of an Abel-map path and its leg to the path graph.
 *
 * A point P = (x, y) is attached to a vertex v of the path graph by a straight
 * leg.  The vertices are tried nearest first until the sheets continue along the
 * leg: the nearest vertex may lie behind a branch point on the same line ((5, 5)
 * on 11a1, whose nearest vertex 1.19 is behind the branch point 4.35).
 *
 * When x is a branch point the sheet through P may be ramified there (e of the
 * fibre roots meet at y: the 2-torsion point (0, 0) of y^2 = x^3 - x, e = 2), or
 * other sheets meet over x.  Then the part of the leg near x is integrated in the
 * local parameter s, x = x + (xm - x) s^e: P/f_y dx = P/f_y e (xm - x) s^(e-1) ds
 * is analytic in s at 0 for a smooth point (the place's uniformiser is
 * (x - b)^(1/e)), and Gauss-Legendre in s converges geometrically.  xm is a
 * quarter of the way to the next branch point, the rest of the leg (xm -> v)
 * is an ordinary edge.  Any of the e coalescing sheets at v names the same place
 * (choosing another adds a closed loop, a period, removed by the reduction
 * modulo the lattice).  A singular point (f_x = f_y = 0: several places) has no
 * well-defined Abel image and is refused. */
typedef struct {
    slong v;          /* the vertex                                        */
    slong sv;         /* the sheet at v                                    */
    int   ram;        /* x is a branch point                               */
    slong e;          /* coalescing sheets at y (ram)                      */
    cd    xm;         /* end of the local-parameter part (ram)             */
    cd*   fibm;       /* the fibre at xm, ordered as at v (ram), or at x   */
    slong sm;         /* our sheet in fibm                                 */
} AbelLeg;

static void abel_leg_clear(AbelLeg* L) { free(L->fibm); L->fibm = NULL; }

/* 1: attached; 0: not on the curve; -1: a singular point; -2: no leg found. */
static int abel_attach(const Surface* S, cd x, cd y, AbelLeg* L) {
    slong n = S->n, nv = S->G.nv;
    memset(L, 0, sizeof *L);
    cd* fib = mth_xmalloc((size_t)n * sizeof(cd));
    fibre_roots(&S->D, x, fib);
    double tol = 1e-6 * (1 + cabs2(y));
    slong si = -1, e = 0;
    double far = 1e300;                       /* distance from y to the nearest other root */
    for (slong k = 0; k < n; k++) {
        double d = cabs2(csub(fib[k], y));
        if (d < tol) { e++; if (si < 0 || d < cabs2(csub(fib[si], y))) si = k; }
        else if (d < far) far = d;
    }
    if (e == 0) { free(fib); return 0; }
    /* over a branch point? */
    double bd = 1e300;
    for (slong k = 0; k < S->G.nb; k++) bd = fmin(bd, cabs2(csub(S->G.b[k], x)));
    L->ram = bd < 1e-9 * (1 + cabs2(x)) || e > 1;
    L->e = e;
    if (e > 1) {
        /* smooth (one place) iff f_x(P) != 0 */
        cd* c = mth_xmalloc((size_t)(n + 1) * sizeof(cd));
        cd* dc = mth_xmalloc((size_t)(n + 1) * sizeof(cd));
        dcurve_coeffs(&S->D, x, c, dc);
        cd fx, dum;
        dpoly_eval(dc, n, y, &fx, &dum);
        double scale = 0, yp = 1;
        for (slong j = 0; j <= n; j++) { scale += cabs2(dc[j]) * yp; yp *= fmax(1, cabs2(y)); }
        free(c);
        free(dc);
        if (cabs2(fx) <= 1e-8 * (scale > 0 ? scale : 1)) { free(fib); return -1; }
    }
    /* vertices nearest first */
    slong* ord = mth_xmalloc((size_t)nv * sizeof(slong));
    double* dist = mth_xmalloc((size_t)nv * sizeof(double));
    for (slong v = 0; v < nv; v++) { ord[v] = v; dist[v] = cabs2(csub(S->G.v[v], x)); }
    for (slong i = 1; i < nv; i++) {
        slong o = ord[i], j = i;
        while (j > 0 && dist[ord[j - 1]] > dist[o]) { ord[j] = ord[j - 1]; j--; }
        ord[j] = o;
    }
    cd* yy = mth_xmalloc((size_t)n * sizeof(cd));
    int found = 0;
    for (slong i = 0; i < nv && !found; i++) {
        slong v = ord[i];
        cd xv = S->G.v[v];
        if (!L->ram) {
            memcpy(yy, fib, (size_t)n * sizeof(cd));
            if (!continue_segment(&S->D, x, xv, yy)) continue;
            slong sv = -1;
            double md = 1e300, m2 = 1e300;
            for (slong k = 0; k < n; k++) {
                double d = cabs2(csub(yy[si], S->fib[v * n + k]));
                if (d < md) { m2 = md; md = d; sv = k; } else if (d < m2) m2 = d;
            }
            if (n > 1 && !(md < m2 / 4)) continue;
            L->v = v; L->sv = sv;
            L->fibm = fib; fib = NULL;
            L->sm = si;
            L->xm = x;
            found = 1;
        } else {
            /* xm: a quarter of the distance to the nearest other branch point */
            double r0 = 1e300;
            for (slong k = 0; k < S->G.nb; k++) {
                double d = cabs2(csub(S->G.b[k], x));
                if (d > 1e-9 * (1 + cabs2(x))) r0 = fmin(r0, d);
            }
            double Lv = cabs2(csub(xv, x));
            if (Lv == 0) continue;
            double frac = r0 >= 1e300 ? 0.5 : fmin(0.5, 0.25 * r0 / Lv);
            cd xm = cadd(x, cscale(csub(xv, x), frac));
            /* identify the sheet: continue the fibre at v towards x, to a point much
             * closer to x than xm; the sheet that ends near y is ours */
            cd xn = cadd(x, cscale(csub(xv, x), frac * 1e-4));
            memcpy(yy, S->fib + v * n, (size_t)n * sizeof(cd));
            if (!continue_segment(&S->D, xv, xn, yy)) continue;
            slong sv = -1;
            double md = 1e300;
            for (slong k = 0; k < n; k++) {
                double d = cabs2(csub(yy[k], y));
                if (d < md) { md = d; sv = k; }
            }
            if (!(md < 0.1 * fmin(far, 1 + cabs2(y)))) continue;
            /* the fibre at xm, ordered as at v */
            cd* fm = mth_xmalloc((size_t)n * sizeof(cd));
            memcpy(fm, S->fib + v * n, (size_t)n * sizeof(cd));
            if (!continue_segment(&S->D, xv, xm, fm)) { free(fm); continue; }
            L->v = v; L->sv = sv;
            L->xm = xm;
            L->fibm = fm;
            L->sm = sv;
            found = 1;
        }
    }
    free(yy);
    free(ord);
    free(dist);
    free(fib);
    return found ? 1 : -2;
}

/* The local-parameter part of a ramified leg: res[j] += integral of w_j from
 * b (the branch point) to xm on sheet sm of the fibre fm at xm, through
 * x = b + (xm - b) s^e, s in [0, 1]. */
static int ram_piece(const Surface* S, const PerCtx* C, cd b, cd xm, slong e, const cd* fm, slong sm,
                     acb_ptr res) {
    slong prec = C->prec + 20, g = C->g, n = S->n;
    acb_ptr prev = _acb_vec_init(g), cur = _acb_vec_init(g);
    acb_t x, y, fv, fyv, step, w, u, tmp, ds;
    acb_init(x); acb_init(y); acb_init(fv); acb_init(fyv); acb_init(step);
    acb_init(w); acb_init(u); acb_init(tmp); acb_init(ds);
    acb_t ba;
    acb_init(ba);
    acb_set_d_d(ba, b.re, b.im);
    acb_set_d_d(u, xm.re, xm.im);
    acb_sub(u, u, ba, prec);                         /* u = xm - b */
    cd* yv = mth_xmalloc((size_t)n * sizeof(cd));
    int ok = 0;
    for (slong N = 12; N <= 1536 && !ok; N *= 2) {
        const GLRule* rule = gl_rule(N, prec);
        _acb_vec_zero(cur, g);
        memcpy(yv, fm, (size_t)n * sizeof(cd));
        double sprev = 1;
        int cont = 1;
        for (slong k = 0; k < N && cont; k++) {      /* nodes descend from 1 to -1: s from 1 to 0 */
            double sd = (arf_get_d(arb_midref(rule->node + k), ARF_RND_NEAR) + 1) / 2;
            cd xa = cadd(b, cscale(csub(xm, b), pow(sprev, (double)e)));
            cd xb = cadd(b, cscale(csub(xm, b), pow(sd, (double)e)));
            cont = continue_segment(&S->D, xa, xb, yv);
            sprev = sd;
            /* s, x = b + u s^e at the working precision */
            arb_t sa;
            arb_init(sa);
            arb_add_ui(sa, rule->node + k, 1, prec);
            arb_mul_2exp_si(sa, sa, -1);
            acb_set_arb(ds, sa);
            acb_pow_ui(tmp, ds, (ulong)e, prec);
            acb_mul(x, u, tmp, prec);
            acb_add(x, x, ba, prec);
            acb_get_mid(x, x);
            acb_set_d_d(y, yv[sm].re, yv[sm].im);
            for (int it = 0; it < 64; it++) {
                bpoly_eval_acb(fv, C->f, x, y, prec);
                bpoly_eval_acb(fyv, C->fy, x, y, prec);
                acb_get_mid(fv, fv);
                acb_get_mid(fyv, fyv);
                if (acb_is_zero(fyv)) break;
                acb_div(step, fv, fyv, prec);
                acb_get_mid(step, step);
                acb_sub(y, y, step, prec);
                acb_get_mid(y, y);
                if (acb_is_zero(step) ||
                    (arf_cmpabs_2exp_si(arb_midref(acb_realref(step)), -prec) < 0 &&
                     arf_cmpabs_2exp_si(arb_midref(acb_imagref(step)), -prec) < 0)) break;
            }
            bpoly_eval_acb(fyv, C->fy, x, y, prec);
            acb_get_mid(fyv, fyv);
            /* dx/ds = e u s^(e-1), times the weight / 2 */
            acb_pow_ui(tmp, ds, (ulong)(e - 1), prec);
            acb_mul(tmp, tmp, u, prec);
            acb_mul_ui(tmp, tmp, (ulong)e, prec);
            acb_mul_arb(tmp, tmp, rule->weight + k, prec);
            acb_mul_2exp_si(tmp, tmp, -1);
            for (slong j = 0; j < g; j++) {
                bpoly_eval_acb(w, C->P + j, x, y, prec);
                acb_get_mid(w, w);
                acb_div(w, w, fyv, prec);
                acb_mul(w, w, tmp, prec);
                acb_add(cur + j, cur + j, w, prec);
            }
            arb_clear(sa);
        }
        if (!cont) break;
        if (N > 12) {
            int agree = 1;
            for (slong j = 0; j < g && agree; j++) {
                arb_t a, m;
                arb_init(a); arb_init(m);
                acb_sub(w, cur + j, prev + j, prec);
                acb_abs(a, w, prec);
                acb_abs(m, cur + j, prec);
                arb_get_mid_arb(m, m);
                if (arf_cmpabs_2exp_si(arb_midref(m), 0) < 0) arb_one(m);
                arb_mul_2exp_si(m, m, -C->prec - 4);
                if (arf_cmpabs(arb_midref(a), arb_midref(m)) > 0) agree = 0;
                arb_clear(a); arb_clear(m);
            }
            if (agree) ok = 1;
        }
        _acb_vec_set(prev, cur, g);
    }
    if (ok) _acb_vec_add(res, res, cur, g, prec);
    free(yv);
    acb_clear(x); acb_clear(y); acb_clear(fv); acb_clear(fyv); acb_clear(step);
    acb_clear(w); acb_clear(u); acb_clear(tmp); acb_clear(ds); acb_clear(ba);
    _acb_vec_clear(prev, g);
    _acb_vec_clear(cur, g);
    return ok;
}

/* res[j] += sign * (integral of w_j from P = (x, .) to the leg's vertex). */
static int abel_leg_integral(const Surface* S, const PerCtx* C, cd x, const AbelLeg* L, int sign, acb_ptr res) {
    slong g = C->g;
    acb_ptr t = _acb_vec_init(g);
    int ok = 1;
    if (L->ram) ok = ram_piece(S, C, x, L->xm, L->e, L->fibm, L->sm, t);
    if (ok) ok = edge_integrals(S, C, L->xm, S->G.v[L->v], L->fibm, L->sm, t);
    if (ok) {
        if (sign > 0) _acb_vec_add(res, res, t, g, C->prec + 20);
        else _acb_vec_sub(res, res, t, g, C->prec + 20);
    }
    _acb_vec_clear(t, g);
    return ok;
}

/* AbelMap[c, P0, P]: the Abel-Jacobi image of P - P0 in C^g / (Z^g + Omega Z^g). */
static Expr* prop_abel(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = SYM_AbelMap;
    if (n < 2) return NULL;
    slong prec = prop_prec(r + 2, n - 2, H);
    if (prec < 0) return NULL;
    cd x0, y0, x1, y1;
    if (!point_cd(r[0], &x0, &y0) || !point_cd(r[1], &x1, &y1)) {
        ac_msg(H, "pt", "%s", "The points must be given as {x, y} with numeric coordinates.");
        return NULL;
    }
    RiemannData* R = riemann_compute(c, prec, H, 1);
    if (!R) return NULL;
    Surface* S = &R->S;
    slong ns = S->n, g = R->g;
    AbelLeg La, Lb;
    int st0 = abel_attach(S, x0, y0, &La);
    int st1 = st0 == 1 ? abel_attach(S, x1, y1, &Lb) : 0;
    if (st0 != 1 || st1 != 1) {
        int bad = st0 != 1 ? st0 : st1;
        if (st0 == 1) abel_leg_clear(&La);
        if (st1 == 1) abel_leg_clear(&Lb);
        if (bad == -1)
            ac_msg(H, "sing", "%s", "A point is a singular point of the curve (several places); its Abel image is not defined.");
        else if (bad == -2)
            ac_msg(H, "path", "%s", "No path from a point to the path graph could be traced.");
        else
            ac_msg(H, "pt", "%s", "A point is not on the curve.");
        return NULL;
    }
    slong va = La.v, sa = La.sv, vb = Lb.v, sb = Lb.sv;
    /* BFS in the lifted graph from (va, sa) to (vb, sb) */
    slong N = S->G.nv * ns;
    slong* par = mth_xmalloc((size_t)N * sizeof(slong));
    slong* pe = mth_xmalloc((size_t)N * sizeof(slong));
    for (slong i = 0; i < N; i++) par[i] = -2;
    slong* q = mth_xmalloc((size_t)N * sizeof(slong));
    slong qh = 0, qt = 0, src = va * ns + sa, dst = vb * ns + sb;
    par[src] = -1;
    q[qt++] = src;
    while (qh < qt && par[dst] == -2) {
        slong u = q[qh++], v = u / ns, sh = u % ns;
        for (slong k = 0; k < S->deg[v]; k++) {
            slong e = S->adj[v][k], w = edge_other(&S->G, e, v);
            slong x = w * ns + edge_sheet(S, e, v, sh);
            if (par[x] != -2) continue;
            par[x] = u; pe[x] = e;
            q[qt++] = x;
        }
    }
    int ok = par[dst] != -2;
    PerCtx C;
    acb_ptr acc = _acb_vec_init(g);
    if (ok) ok = perctx_build(&C, c, g, prec);
    if (ok) {
        /* P0 -> va */
        ok = abel_leg_integral(S, &C, x0, &La, 1, acc);
        /* graph path, from src to dst */
        slong len = 0;
        for (slong u = dst; u != src; u = par[u]) len++;
        slong* path = mth_xmalloc((size_t)(len + 1) * sizeof(slong));
        slong k = len;
        for (slong u = dst; ; u = par[u]) { path[k--] = u; if (u == src) break; }
        for (slong i = 0; ok && i < len; i++) {
            slong u = path[i], w = path[i + 1];
            ok = edge_integrals(S, &C, S->G.v[u / ns], S->G.v[w / ns], S->fib + (u / ns) * ns, u % ns, acc);
        }
        free(path);
        /* vb -> P: minus the leg P -> vb */
        if (ok) ok = abel_leg_integral(S, &C, x1, &Lb, -1, acc);
        perctx_clear(&C);
    }
    Expr* out = NULL;
    if (ok) {
        /* normalise by A^-1, then reduce modulo Z^g + Omega Z^g */
        slong wp = prec + 20;
        acb_mat_t Am, z, Y;
        acb_mat_init(Am, g, g);
        acb_mat_init(z, g, 1);
        acb_mat_init(Y, g, 1);
        for (slong j = 0; j < g; j++) acb_set(acb_mat_entry(Y, j, 0), acc + j);
        ok = acb_mat_solve(z, R->A, Y, wp);
        if (ok) {
            arb_mat_t Im, Ii, iv, nv;
            arb_mat_init(Im, g, g); arb_mat_init(Ii, g, g); arb_mat_init(iv, g, 1); arb_mat_init(nv, g, 1);
            for (slong i = 0; i < g; i++) {
                for (slong j = 0; j < g; j++) arb_set(arb_mat_entry(Im, i, j), acb_imagref(acb_mat_entry(R->Omega, i, j)));
                arb_set(arb_mat_entry(iv, i, 0), acb_imagref(acb_mat_entry(z, i, 0)));
            }
            if (arb_mat_inv(Ii, Im, wp)) {
                arb_mat_mul(nv, Ii, iv, wp);
                for (slong i = 0; i < g; i++) {
                    double nd = round(arf_get_d(arb_midref(arb_mat_entry(nv, i, 0)), ARF_RND_NEAR));
                    for (slong j = 0; j < g; j++) {
                        acb_t t;
                        acb_init(t);
                        acb_mul_si(t, acb_mat_entry(R->Omega, j, i), (slong)nd, wp);
                        acb_sub(acb_mat_entry(z, j, 0), acb_mat_entry(z, j, 0), t, wp);
                        acb_clear(t);
                    }
                }
                for (slong j = 0; j < g; j++) {
                    double md = round(arf_get_d(arb_midref(acb_realref(acb_mat_entry(z, j, 0))), ARF_RND_NEAR));
                    arb_sub_si(acb_realref(acb_mat_entry(z, j, 0)), acb_realref(acb_mat_entry(z, j, 0)), (slong)md, wp);
                }
            }
            arb_mat_clear(Im); arb_mat_clear(Ii); arb_mat_clear(iv); arb_mat_clear(nv);
            ac_acb_mat_trim(z, prec, 1);
            Expr** it = mth_xmalloc((size_t)g * sizeof(Expr*));
            for (slong j = 0; j < g; j++) it[j] = ac_acb_to_expr(acb_mat_entry(z, j, 0), prec);
            out = ac_list(it, (size_t)g);
            free(it);
        }
        acb_mat_clear(Am); acb_mat_clear(z); acb_mat_clear(Y);
    }
    if (!out) ac_msg(H, "fail", "%s", "The Abel map could not be computed.");
    _acb_vec_clear(acc, g);
    free(par); free(pe); free(q);
    abel_leg_clear(&La);
    abel_leg_clear(&Lb);
    return out;
}

static const char* DOC_ABEL =
    "AbelMap[c, P0, P] gives the Abel-Jacobi image of the divisor P - P0 on the absolutely irreducible plane "
    "curve c of genus g >= 1: the vector of the integrals from P0 to P of the normalised holomorphic "
    "differentials (A^-1 times those of HolomorphicDifferentials[c], so that their a-periods are the unit "
    "vectors), reduced modulo the period lattice Z^g + Omega Z^g of c[\"RiemannMatrix\"] to the fundamental "
    "parallelotope. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}; P0 and P are points "
    "{x, y} of the curve (exact or numeric), the sheet being fixed by y; a point over a branch point (a "
    "ramification point, or an unramified sheet there) is allowed, and the leg near it is integrated in the "
    "local parameter x = b + (x_m - b) s^e. A singular endpoint gives ::sing, a point off the curve ::pt. The "
    "path runs from P0 to the nearest workable vertex of the Voronoi path graph, along the lifted graph to a "
    "vertex near P on the sheet that continues to P, then to P; the integrals are Gauss-Legendre quadratures in ball "
    "arithmetic. Option WorkingPrecision as for PeriodMatrix. The result is a vector z for SiegelTheta[Omega, z]. "
    "Corresponds to Maple's algcurves[AbelMap].";

static const char* DOC_MONO =
    "MonodromyGroup[c] gives the monodromy of the projection (x, y) -> x of the plane curve c, as an "
    "Association: \"BasePoint\" -> the base point x0 (a vertex of the path graph), \"Sheets\" -> the n roots "
    "y of f(x0, y) in the order that numbers the sheets, \"Monodromy\" -> {b -> Cycles[...], ...}, the "
    "permutation of the sheets produced by continuing them once counterclockwise around each finite branch "
    "point b (a root of disc_y(f) lc_y(f), numerically). The curve c is an AlgebraicCurve object or the two "
    "arguments f, {x, y}. Paths: the Voronoi diagram of the branch points (with guard points on a large "
    "circle), so each loop runs along the boundary of the branch point's own Voronoi cell, joined to the base "
    "point by a tree path; analytic continuation uses Newton steps accepted only while every root moves less "
    "than a quarter of its distance to the others. The loop around b starts at the nearest vertex of b's own "
    "cell (the face of the path graph that winds once around b). Only the lifted path graph is built: no "
    "period integrals. The base point, sheets and branch points are machine numbers (labels: components below "
    "10^-13 of the scale are 0); option WorkingPrecision is accepted for uniformity with PeriodMatrix and "
    "changes nothing, since the sheet permutations are discrete. Branch points closer than about 10^-10 "
    "relative to their size (a near-node) give ::path. Corresponds to Maple's algcurves[monodromy].";

static const char* DOC_HOMOL =
    "HomologyBasis[c] gives a canonical homology basis a_1, ..., a_g, b_1, ..., b_g (a_i.b_j = delta_ij, "
    "a_i.a_j = b_i.b_j = 0) of the Riemann surface of the absolutely irreducible plane curve c of genus g >= 1, "
    "as an Association: \"Cycles\" -> the fundamental cycles of the lifted path graph, each a closed list of "
    "{x, sheet} pairs (x a vertex of the Voronoi path graph, sheet the 1-based index of the root of f(x, y) "
    "in the order of the vertex's fibre), and \"a\" -> {...}, \"b\" -> {...}, the integer combinations of those "
    "cycles forming the basis. Algorithm: the cycles of the Voronoi graph lifted to the n sheets generate "
    "H_1; their intersection numbers are read off the rotation system of the planar graph (at each vertex the "
    "change of side of one cycle relative to the other); integer symplectic Gram-Schmidt reduces the "
    "intersection form to the standard J. The rank of the form is checked to be 2g (::homol otherwise). "
    "Corresponds to Maple's algcurves[homology] (which uses the Tretkoff spanning tree instead).";

static const char* DOC_PERIOD =
    "PeriodMatrix[c] gives the g x 2g period matrix (A | B) of the absolutely irreducible plane curve c of "
    "genus g >= 1: A_jk and B_jk are the integrals of the j-th holomorphic differential of "
    "HolomorphicDifferentials[c] along the cycles a_k and b_k of HomologyBasis[c]. c[\"RiemannMatrix\"] gives "
    "the normalised Riemann matrix Omega = A^-1 B, symmetric with positive-definite imaginary part, ready "
    "for SiegelTheta and SiegelReduce. The curve c is an AlgebraicCurve object or the two arguments f, {x, y}. "
    "Option WorkingPrecision -> p (digits; default MachinePrecision) sets the accuracy, and the entries are "
    "returned with Precision p: each lifted path edge is cut into pieces no longer than their distance to the "
    "nearest branch point (so the quadrature converges geometrically even along an edge that passes close to "
    "a branch point), each piece is integrated by Gauss-Legendre quadrature in ball arithmetic with the number "
    "of nodes doubled until two rules agree to p digits relative to the integral, and the sheet at each node "
    "is refined by Newton. Components below 2^-(3/4 of the working bits) of the largest entry are rounding "
    "noise of an exact 0 and are returned as 0. The symmetry and "
    "positivity of Omega are checked (::riem otherwise), which certifies the cycles, the intersection numbers "
    "and the integrals together. Genus 0 gives ::genus. Corresponds to Maple's algcurves[periodmatrix].";

void ac_riemann_register(void) {
    ac_register_property("MonodromyGroup", SYM_MonodromyGroup, prop_monodromy, 0, 1, DOC_MONO);
    ac_register_property("HomologyBasis", SYM_HomologyBasis, prop_homology, 0, 1, DOC_HOMOL);
    ac_register_property("PeriodMatrix", SYM_PeriodMatrix, prop_period_matrix, 0, 1, DOC_PERIOD);
    ac_register_property("RiemannMatrix", NULL, prop_riemann_matrix, 0, 1, NULL);
    ac_register_property("AbelMap", SYM_AbelMap, prop_abel, 2, 3, DOC_ABEL);
}

#else /* !USE_FLINT */

void ac_riemann_register(void) {
    ac_register_property("MonodromyGroup", SYM_MonodromyGroup, NULL, 0, 1,
        "MonodromyGroup[c] gives the monodromy of the curve c.");
    ac_register_property("HomologyBasis", SYM_HomologyBasis, NULL, 0, 1,
        "HomologyBasis[c] gives a canonical homology basis of the curve c.");
    ac_register_property("PeriodMatrix", SYM_PeriodMatrix, NULL, 0, 1,
        "PeriodMatrix[c] gives the period matrix of the curve c.");
    ac_register_property("AbelMap", SYM_AbelMap, NULL, 2, 3,
        "AbelMap[c, P0, P] gives the Abel-Jacobi image of P - P0.");
}

#endif /* USE_FLINT */
