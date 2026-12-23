/* Mathilda — NDSolve explicit fixed-step maps: ExplicitEuler, ExplicitMidpoint,
 * ExplicitModifiedMidpoint (Gragg) and classical RK4, as NdOsm objects (see
 * ndsolve_rk.h).  They are the sub-methods of DoubleStep, Extrapolation,
 * Composition, Splitting and Projection; used alone they take a fixed step
 * with StartingStepSize and are made adaptive by step doubling otherwise.
 * Each object owns its scratch, so a step allocates nothing. */
#include "ndsolve_rk.h"
#include <stdlib.h>
#include <string.h>

typedef struct {
    NdOsm  base;
    size_t d;
    int    nsub;            /* modified midpoint: substeps (even)          */
    double *k1, *k2, *k3, *tmp, *z0, *z1;
} NdFixed;

static void fixed_free(NdOsm* Mb) {
    NdFixed* M = (NdFixed*)Mb;
    free(M->k1); free(M->k2); free(M->k3); free(M->tmp); free(M->z0); free(M->z1);
    free(M);
}

static NdFixed* fixed_new(NdProblem* P, const char* name, int order) {
    NdFixed* M = calloc(1, sizeof(NdFixed));
    if (!M) return NULL;
    nd_osm_defaults(&M->base);
    size_t d = P->d;
    M->d = d;
    M->base.name = name;
    M->base.order = order;
    M->base.q = 0;
    M->base.free_fn = fixed_free;
    M->k1 = malloc(sizeof(double) * d); M->k2 = malloc(sizeof(double) * d);
    M->k3 = malloc(sizeof(double) * d); M->tmp = malloc(sizeof(double) * d);
    M->z0 = malloc(sizeof(double) * d); M->z1 = malloc(sizeof(double) * d);
    if (!M->k1 || !M->k2 || !M->k3 || !M->tmp || !M->z0 || !M->z1) { fixed_free(&M->base); return NULL; }
    return M;
}

/* Forward Euler: Ynew = Y + h f(t, Y).  Order 1. */
static bool euler_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                       double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)Mb; (void)P; (void)t; (void)fnew; (void)err; (void)h_next;
    size_t d = P->d;
    for (size_t i = 0; i < d; i++) Ynew[i] = Y[i] + h * f0[i];
    return true;
}

/* Explicit midpoint (order 2): Ynew = Y + h f(t + h/2, Y + h/2 f0). */
static bool midpoint_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                          double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)fnew; (void)err; (void)h_next;
    NdFixed* M = (NdFixed*)Mb;
    size_t d = M->d;
    for (size_t i = 0; i < d; i++) M->tmp[i] = Y[i] + 0.5 * h * f0[i];
    if (!nd_osm_rhs(Mb, P, t + 0.5 * h, M->tmp, M->k2)) return false;
    for (size_t i = 0; i < d; i++) Ynew[i] = Y[i] + h * M->k2[i];
    return true;
}

/* Gragg's modified midpoint rule over H with n (even) substeps of h = H/n:
 *   z0 = Y, z1 = z0 + h f0, z_{k+1} = z_{k-1} + 2h f(z_k),
 * then (smooth) Gragg's smoothing  (z_{n-1} + 2 z_n + z_{n+1}) / 4, i.e.
 * (z_n + z_{n-1} + h f(z_n)) / 2; else z_n.  Its error expansion is in even
 * powers of h, which is what Extrapolation eliminates.  n + smooth
 * evaluations (f0 is given).  Scratch: three d-vectors in s0..s2. */
bool nd_gragg(NdOsm* M, NdProblem* P, double t, const double* Y, const double* f0,
              double H, int n, bool smooth, double* out, double* s0, double* s1, double* s2) {
    size_t d = P->d;
    double h = H / n;
    double* zm = s0;   /* z_{k-1} */
    double* zk = s1;   /* z_k     */
    double* fk = s2;
    memcpy(zm, Y, sizeof(double) * d);
    for (size_t i = 0; i < d; i++) zk[i] = Y[i] + h * f0[i];
    for (int k = 1; k < n; k++) {
        if (!nd_osm_rhs(M, P, t + k * h, zk, fk)) return false;
        for (size_t i = 0; i < d; i++) {
            double znew = zm[i] + 2.0 * h * fk[i];
            zm[i] = zk[i];
            zk[i] = znew;
        }
    }
    if (!smooth) { memcpy(out, zk, sizeof(double) * d); return true; }
    if (!nd_osm_rhs(M, P, t + H, zk, fk)) return false;
    for (size_t i = 0; i < d; i++) out[i] = 0.5 * (zk[i] + zm[i] + h * fk[i]);
    return true;
}

static bool modmid_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                        double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)fnew; (void)err; (void)h_next;
    NdFixed* M = (NdFixed*)Mb;
    return nd_gragg(Mb, P, t, Y, f0, h, M->nsub, true, Ynew, M->z0, M->z1, M->k2);
}

/* Classical RK4. */
static bool rk4_step(NdOsm* Mb, NdProblem* P, double t, const double* Y, const double* f0,
                     double h, double* Ynew, double* fnew, double* err, double* h_next) {
    (void)fnew; (void)err; (void)h_next;
    NdFixed* M = (NdFixed*)Mb;
    size_t d = M->d;
    for (size_t i = 0; i < d; i++) M->tmp[i] = Y[i] + 0.5 * h * f0[i];
    if (!nd_osm_rhs(Mb, P, t + 0.5 * h, M->tmp, M->k1)) return false;
    for (size_t i = 0; i < d; i++) M->tmp[i] = Y[i] + 0.5 * h * M->k1[i];
    if (!nd_osm_rhs(Mb, P, t + 0.5 * h, M->tmp, M->k2)) return false;
    for (size_t i = 0; i < d; i++) M->tmp[i] = Y[i] + h * M->k2[i];
    if (!nd_osm_rhs(Mb, P, t + h, M->tmp, M->k3)) return false;
    for (size_t i = 0; i < d; i++)
        Ynew[i] = Y[i] + (h / 6.0) * (f0[i] + 2.0 * M->k1[i] + 2.0 * M->k2[i] + M->k3[i]);
    return true;
}

NdOsm* nd_osm_euler_new(NdProblem* P) {
    NdFixed* M = fixed_new(P, "ExplicitEuler", 1);
    if (!M) return NULL;
    M->base.step = euler_step;
    return &M->base;
}

NdOsm* nd_osm_midpoint_new(NdProblem* P) {
    NdFixed* M = fixed_new(P, "ExplicitMidpoint", 2);
    if (!M) return NULL;
    M->base.step = midpoint_step;
    return &M->base;
}

NdOsm* nd_osm_modmidpoint_new(NdProblem* P, int nsub) {
    NdFixed* M = fixed_new(P, "ExplicitModifiedMidpoint", 2);
    if (!M) return NULL;
    M->nsub = nsub < 2 ? 2 : (nsub % 2 ? nsub + 1 : nsub);
    M->base.step = modmid_step;
    return &M->base;
}

NdOsm* nd_osm_rk4_new(NdProblem* P) {
    NdFixed* M = fixed_new(P, "RK4", 4);
    if (!M) return NULL;
    M->base.step = rk4_step;
    return &M->base;
}

/* Registry entries (ND_SELF_DRIVEN: driven by nd_rk_integrate). */
static bool nd_fixed_registry_step(const NdStepper* S, NdProblem* P, double t, const double* Y,
                                   double h, double* Ynew, double* Yerr, double* K) {
    (void)Yerr; (void)K;
    NdOsm* M = (S == &nd_stepper_explicit_euler) ? nd_osm_euler_new(P) : nd_osm_midpoint_new(P);
    double* f0 = M ? malloc(sizeof(double) * P->d) : NULL;
    double err = 0.0, hn = 0.0;
    bool ok = f0 && nd_rhs_real(P, t, Y, f0) && M->step(M, P, t, Y, f0, h, Ynew, NULL, &err, &hn);
    free(f0);
    nd_osm_free(M);
    return ok;
}

const NdStepper nd_stepper_explicit_euler = {
    "ExplicitEuler", ND_SELF_DRIVEN, 1, 0, 0, nd_fixed_registry_step,
    "NDSolve`ExplicitEuler[eqns, u, {x, xmin, xmax}]\n"
    "\tForward (explicit) Euler method, order 1: a fixed step with\n"
    "\tStartingStepSize, else made adaptive by step doubling."
};

const NdStepper nd_stepper_explicit_midpoint = {
    "ExplicitMidpoint", ND_SELF_DRIVEN, 2, 0, 0, nd_fixed_registry_step,
    "NDSolve`ExplicitMidpoint[eqns, u, {x, xmin, xmax}]\n"
    "\tExplicit midpoint method, order 2: a fixed step with StartingStepSize,\n"
    "\telse made adaptive by step doubling."
};
