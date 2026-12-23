/* Mathilda — NDSolve events: WhenEvent[event, action] (see ndsolve_events.h). */
#include "ndsolve_events.h"
#include "ndsolve_discont.h"     /* [discont] switching surfaces as events */
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../common.h"
#include "../arithmetic.h"
#include "../numeric.h"
#include "../compile/autocompile.h"
#include "../message.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ *
 *  Representation                                                     *
 * ------------------------------------------------------------------ */
typedef enum {
    EVK_ZERO,   /* lhs == rhs: g = lhs - rhs changes sign (either direction)   */
    EVK_RISE,   /* inequality: g > 0 (strict) or g >= 0 becomes true           */
    EVK_BOOL    /* any other condition: becomes True (located by bisection)    */
} EvKind;

typedef struct {
    EvKind  kind;
    bool    strict;        /* EVK_RISE: true iff g > 0 (else g >= 0)           */
    Expr*   g;             /* event function in the reduced state (owned)      */
    Expr*   cond;          /* EVK_BOOL condition (owned)                       */
    bool    stop, remove;  /* "StopIntegration" / "RemoveEvent"                */
    size_t  nreset;
    size_t* ridx;          /* reduced index of each reset target               */
    Expr**  rrhs;          /* reset right-hand sides (owned)                   */
    size_t  nact;
    Expr**  act;           /* expression actions (owned, held)                 */
    bool    active;        /* armed in the current direction                   */
    bool    known;         /* the stored node value below is valid             */
    double  gp;            /* g at the current node (ZERO/RISE)                */
    int     tp;            /* truth at the current node (RISE/BOOL)            */
    double  gscale;        /* |g| across the last located step (ZERO)          */
    double  groot;         /* g at the located root (ZERO)                     */
    int     detect;        /* EV_DET_*: "DetectionMethod"                       */
    int     locate;        /* EV_LOC_*: "LocationMethod"                        */
    AutoCompiled* ac;      /* machine compiled g, or NULL                      */
    bool    ac_tried;
    int     sw1;           /* [discont] 1 + the switch index of a switching
                              surface (ndsolve_discont.c), 0 for a WhenEvent   */
#ifdef USE_MPFR
    AutoCompiled* acp;     /* MPFR compiled g at acp_bits, or NULL             */
    bool    acp_tried;
    long    acp_bits;
    mpfr_t  gp_mp, groot_mp, gscale_mp;
    bool    mp_init;
#endif
} NdEvent;

/* "DetectionMethod": Automatic and "Interpolation" also look for a sign
 * change of g between the step's ends (an even number of crossings inside one
 * step leaves the end signs equal: Sin[50 y] == 0 at y' = 1 fired at 5 of its 15
 * zeros in [0, 1]) on the step's cubic Hermite interpolant; "Sign" checks the
 * ends only; "Derivative" samples the interpolant too. */
enum { EV_DET_AUTO = 0, EV_DET_SIGN, EV_DET_INTERP };
/* "LocationMethod": Automatic / "Brent" (safeguarded Illinois to the working
 * precision), "LinearInterpolation" (one secant), "StepBegin", "StepEnd". */
enum { EV_LOC_AUTO = 0, EV_LOC_LINEAR, EV_LOC_BEGIN, EV_LOC_END };

struct NdEvents {
    size_t   n;
    NdEvent* ev;
    /* slopes f(ta, Ya), f(tb, Yb) of the step being checked (borrowed, set by
     * nd_events_set_step_slopes for the next nd_events_locate), or NULL */
    const double* fa;
    const double* fb;
    /* [discont] the switching functions of the right-hand side, whose
     * surfaces are the events with sw1 > 0 (owned), or NULL */
    struct NdDiscont* dc;
    double   dir;        /* direction of the step last checked (+1 / -1)   */
    Expr*    keep;       /* [discont] an expression kept alive with the events
                            (the filtered Method sub-options), or NULL      */
};

void nd_events_keep(NdProblem* P, Expr* e) {
    if (!P->events) P->events = calloc(1, sizeof(struct NdEvents));
    expr_free(P->events->keep);
    P->events->keep = e;
}

void nd_events_add_switch(NdProblem* P, Expr* g, size_t k) {
    struct NdEvents* E = P->events;
    if (!E) { E = calloc(1, sizeof(*E)); P->events = E; }
    E->ev = realloc(E->ev, sizeof(NdEvent) * (E->n + 1));
    NdEvent* v = &E->ev[E->n++];
    memset(v, 0, sizeof(*v));
    v->kind = EVK_ZERO;
    v->g = g;
    v->sw1 = (int)k + 1;
}

/* [discont] The switches to reconcile after an event at (te, Y): those whose
 * event function, positive while the branch agrees with the state, is not
 * clearly so (by the compiled function: a reconciliation by the interpreter
 * of every switch after every event cost 30 us per switch), and those that
 * slide.  Owned array indexed by switch, or NULL (all). */
static bool ev_value(NdProblem* P, NdEvent* v, double t, const double* Y, double* g, int* truth);
static bool* ev_switch_suspects(NdProblem* P, double te, const double* Y) {
    struct NdEvents* E = P->events;
    size_t ns = nd_discont_count(E->dc);
    if (ns == 0) return NULL;
    bool* need = calloc(ns, sizeof(bool));
    double sc = 1.0 + fabs(te);
    for (size_t c = 0; c < P->d; c++) if (fabs(Y[c]) + 1.0 > sc) sc = fabs(Y[c]) + 1.0;
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* w = &E->ev[i];
        if (!w->sw1 || !w->active) continue;
        size_t q = (size_t)(w->sw1 - 1);
        double g; int tr;
        need[q] = nd_discont_sliding(E->dc, q, Y) || !ev_value(P, w, te, Y, &g, &tr) || !(g > 1e-9 * sc);
    }
    return need;
}

/* [discont] Is te the end of the integration in direction dir?  A switch
 * there has no step after it: no branch change (a repeated abscissa at the
 * end of the solution would be the last node). */
static bool ev_at_end(const NdProblem* P, double te, double dir) {
    double end = dir > 0.0 ? P->tmax : P->tmin;
    return fabs(te - end) <= 16.0 * DBL_EPSILON * (1.0 + fabs(end));
}

void nd_events_set_discont(NdProblem* P, struct NdDiscont* D) {
    if (!P->events) { nd_discont_free(D); return; }
    nd_discont_free(P->events->dc);
    P->events->dc = D;
}

void nd_events_set_step_slopes(NdProblem* P, const double* fa, const double* fb) {
    if (!P->events) return;
    P->events->fa = fa; P->events->fb = fb;
}

bool nd_is_when_event(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, "WhenEvent") == 0;
}

void nd_events_free(struct NdEvents* E) {
    if (!E) return;
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        expr_free(v->g); expr_free(v->cond);
        for (size_t j = 0; j < v->nreset; j++) expr_free(v->rrhs[j]);
        free(v->rrhs); free(v->ridx);
        for (size_t j = 0; j < v->nact; j++) expr_free(v->act[j]);
        free(v->act);
        if (v->ac) autocompiled_free(v->ac);
#ifdef USE_MPFR
        if (v->acp) autocompiled_free(v->acp);
        if (v->mp_init) { mpfr_clear(v->gp_mp); mpfr_clear(v->groot_mp); mpfr_clear(v->gscale_mp); }
#endif
    }
    free(E->ev);
    nd_discont_free(E->dc);
    expr_free(E->keep);
    free(E);
}

/* ------------------------------------------------------------------ *
 *  Construction                                                       *
 * ------------------------------------------------------------------ */

/* Structural (non-evaluating) substitution: every subexpression equal to
 * lits[i] is replaced by a copy of subs[i].  WhenEvent holds its arguments, and
 * an action such as Sow[t] must not run while it is being rewritten. */
static Expr* ev_subst(const Expr* e, Expr** lits, Expr** subs, size_t n);
Expr* nd_subst_struct(const Expr* e, Expr** lits, Expr** subs, size_t n) {
    return ev_subst(e, lits, subs, n);
}

static Expr* ev_subst(const Expr* e, Expr** lits, Expr** subs, size_t n) {
    for (size_t i = 0; i < n; i++) if (expr_eq(e, lits[i])) return expr_copy(subs[i]);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t na = e->data.function.arg_count;
    Expr* head = ev_subst(e->data.function.head, lits, subs, n);
    Expr** args = malloc(sizeof(Expr*) * (na ? na : 1));
    for (size_t i = 0; i < na; i++) args[i] = ev_subst(e->data.function.args[i], lits, subs, n);
    Expr* r = expr_new_function(head, args, na);
    free(args);
    return r;
}

static bool ev_head(const Expr* e, const char* name, size_t nargs) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name && e->data.function.arg_count == nargs;
}

/* Match  u[t]  or  Derivative[m][u][t]  with t the independent variable. */
static bool ev_match_state(const Expr* e, const char* tvar, const char** fname, int* order) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return false;
    const Expr* a = e->data.function.args[0];
    if (a->type != EXPR_SYMBOL || a->data.symbol.name != tvar) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) { *fname = h->data.symbol.name; *order = 0; return true; }
    if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1
        && h->data.function.args[0]->type == EXPR_SYMBOL
        && ev_head(h->data.function.head, SYM_Derivative, 1)
        && h->data.function.head->data.function.args[0]->type == EXPR_INTEGER) {
        *fname = h->data.function.args[0]->data.symbol.name;
        *order = (int)h->data.function.head->data.function.args[0]->data.integer;
        return true;
    }
    return false;
}

typedef struct {
    NdProblem* P;
    Expr** lits; Expr** subs; size_t nsub;
    const char** fnames; const size_t* base; const int* maxorder; size_t nfun;
} EvBuildCtx;

static void ev_warn(const char* tag, const char* msg) { mth_message("NDSolve", tag, "%s", msg); }

/* Parse one action (recursively for a List) into v. */
static bool ev_parse_action(const EvBuildCtx* B, NdEvent* v, const Expr* a) {
    if (a->type == EXPR_STRING) {
        const char* s = a->data.string;
        if (strcmp(s, "StopIntegration") == 0) { v->stop = true; return true; }
        if (strcmp(s, "RemoveEvent") == 0) { v->remove = true; return true; }
        if (strcmp(s, "CrossDiscontinuity") == 0 || strcmp(s, "RestartIntegration") == 0)
            return true;   /* every event already restarts the step at the event */
        mth_message("NDSolve", "wevact", "unknown WhenEvent action \"%s\"", s);
        return false;
    }
    if (ev_head(a, SYM_List, a->type == EXPR_FUNCTION ? a->data.function.arg_count : 0)) {
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            if (!ev_parse_action(B, v, a->data.function.args[i])) return false;
        return true;
    }
    if (ev_head(a, SYM_Rule, 2) || ev_head(a, SYM_RuleDelayed, 2)) {
        const char* fn; int ord;
        const Expr* lhs = a->data.function.args[0];
        if (ev_match_state(lhs, B->P->tvar, &fn, &ord)) {
            for (size_t k = 0; k < B->nfun; k++) if (B->fnames[k] == fn) {
                if (ord < 0 || ord >= B->maxorder[k]) break;
                v->ridx = realloc(v->ridx, sizeof(size_t) * (v->nreset + 1));
                v->rrhs = realloc(v->rrhs, sizeof(Expr*) * (v->nreset + 1));
                v->ridx[v->nreset] = B->base[k] + (size_t)ord;
                v->rrhs[v->nreset] = ev_subst(a->data.function.args[1], B->lits, B->subs, B->nsub);
                v->nreset++;
                return true;
            }
        }
        ev_warn("wevrs", "a WhenEvent state reset must have the form u[t] -> value or "
                         "u'[t] -> value for a dependent function u below its highest order");
        return false;
    }
    v->act = realloc(v->act, sizeof(Expr*) * (v->nact + 1));
    v->act[v->nact++] = ev_subst(a, B->lits, B->subs, B->nsub);
    return true;
}

/* Mod[u, p] == c with a numeric period p > 0 and a numeric c in [0, p): the
 * periodic event u = c + k p (k any integer). Mod is discontinuous exactly
 * there -- it jumps back from p to 0 -- so g = Mod[u, p] - c never changes sign
 * at the event (Mod[t, 1] == 0 is >= 0 throughout) and the zero-crossing
 * detector saw nothing (audit WhenEvent#2). The sawtooth recentred on the
 * event, g = Mod[u - c + p/2, p] - p/2, vanishes at the same points and is
 * continuous through them (from -0 to +0); its own jump, at the half periods,
 * is the discontinuity the locator already refuses (WhenEvent#1). Mod is exact
 * there, so an event on the end point (t = 3.5 for Mod[t, 1] == 1/2) still
 * reads g = 0. Returns the owned g, or NULL. */
static Expr* ev_periodic_g(const Expr* lhs, const Expr* rhs) {
    const Expr* m = lhs;
    const Expr* c = rhs;
    if (!ev_head(m, SYM_Mod, 2)) { m = rhs; c = lhs; }
    if (!ev_head(m, SYM_Mod, 2)) return NULL;
    const Expr* p = m->data.function.args[1];
    if (!expr_is_numeric_quantity(p) || !expr_is_numeric_quantity(c)) return NULL;
    Expr* pv = numericalize_machine_unplanned(p);
    Expr* cv = numericalize_machine_unplanned(c);
    bool ok = pv && cv && pv->type == EXPR_REAL && cv->type == EXPR_REAL &&
              pv->data.real > 0.0 && cv->data.real >= 0.0 && cv->data.real < pv->data.real;
    if (pv) expr_free(pv);
    if (cv) expr_free(cv);
    if (!ok) return NULL;
    /* Mod[u - c + p/2, p] - p/2 */
    Expr* half = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ expr_copy((Expr*)p), make_rational(1, 2) }, 2);
    Expr* shifted = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
        expr_copy((Expr*)m->data.function.args[0]),
        expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)c) }, 2),
        expr_copy(half) }, 3);
    Expr* md = expr_new_function(expr_new_symbol(SYM_Mod),
                                 (Expr*[]){ shifted, expr_copy((Expr*)p) }, 2);
    return eval_and_free(nd_call2(SYM_Subtract, md, half));
}

/* Add one event condition (a List of conditions adds one event per element,
 * sharing the actions). */
static bool ev_add(const EvBuildCtx* B, struct NdEvents* E, const Expr* cond, const Expr* action) {
    if (ev_head(cond, SYM_List, cond->type == EXPR_FUNCTION ? cond->data.function.arg_count : 0)) {
        for (size_t i = 0; i < cond->data.function.arg_count; i++)
            if (!ev_add(B, E, cond->data.function.args[i], action)) return false;
        return true;
    }
    E->ev = realloc(E->ev, sizeof(NdEvent) * (E->n + 1));
    NdEvent* v = &E->ev[E->n++];
    memset(v, 0, sizeof(*v));
    Expr* c = ev_subst(cond, B->lits, B->subs, B->nsub);
    const char* h = (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL)
                    ? c->data.function.head->data.symbol.name : NULL;
    bool two = c->type == EXPR_FUNCTION && c->data.function.arg_count == 2;
    if (two && (h == SYM_Equal || h == SYM_Greater || h == SYM_GreaterEqual
                || h == SYM_Less || h == SYM_LessEqual)) {
        bool flip = (h == SYM_Less || h == SYM_LessEqual);
        Expr* per = h == SYM_Equal ? ev_periodic_g(c->data.function.args[0],
                                                   c->data.function.args[1]) : NULL;
        if (per) {
            v->g = per;
        } else {
            Expr* l = expr_copy(c->data.function.args[flip ? 1 : 0]);
            Expr* r = expr_copy(c->data.function.args[flip ? 0 : 1]);
            v->g = eval_and_free(nd_call2(SYM_Subtract, l, r));
        }
        v->kind = (h == SYM_Equal) ? EVK_ZERO : EVK_RISE;
        v->strict = (h == SYM_Greater || h == SYM_Less);
        expr_free(c);
    } else {
        v->kind = EVK_BOOL;
        v->cond = c;
    }
    return ev_parse_action(B, v, action);
}

bool nd_events_build(NdProblem* P, Expr** items, size_t nitems,
                     Expr** lits, Expr** subs, size_t nsub,
                     const char** fnames, const size_t* base,
                     const int* maxorder, size_t nfun) {
    if (nitems == 0) return true;
    struct NdEvents* E = calloc(1, sizeof(*E));
    EvBuildCtx B = { P, lits, subs, nsub, fnames, base, maxorder, nfun };
    bool ok = true;
    for (size_t i = 0; i < nitems && ok; i++) {
        const Expr* w = items[i];
        if (w->data.function.arg_count < 2) {
            ev_warn("wevarg", "WhenEvent needs an event and an action: WhenEvent[event, action]");
            ok = false; break;
        }
        size_t first = E->n;
        ok = ev_add(&B, E, w->data.function.args[0], w->data.function.args[1]);
        /* options: "DetectionMethod", "LocationMethod" (others, such as
         * "IntegrateEvent" and "Priority", are accepted) */
        for (size_t a = 2; ok && a < w->data.function.arg_count; a++) {
            const Expr* r = w->data.function.args[a];
            if (!(ev_head(r, SYM_Rule, 2) || ev_head(r, SYM_RuleDelayed, 2))) {
                ev_warn("wevopt", "WhenEvent options must be rules name -> value");
                ok = false; break;
            }
            const Expr* k = r->data.function.args[0];
            const Expr* v = r->data.function.args[1];
            const char* kn = k->type == EXPR_STRING ? k->data.string : (k->type == EXPR_SYMBOL ? k->data.symbol.name : "");
            const char* vn = v->type == EXPR_STRING ? v->data.string : (v->type == EXPR_SYMBOL ? v->data.symbol.name : "");
            int code = -1;
            if (strcmp(kn, "DetectionMethod") == 0) {
                if (strcmp(vn, "Automatic") == 0) code = EV_DET_AUTO;
                else if (strcmp(vn, "Sign") == 0) code = EV_DET_SIGN;
                else if (strcmp(vn, "Interpolation") == 0 || strcmp(vn, "Derivative") == 0) code = EV_DET_INTERP;
                for (size_t q = first; q < E->n && code >= 0; q++) E->ev[q].detect = code;
            } else if (strcmp(kn, "LocationMethod") == 0) {
                if (strcmp(vn, "Automatic") == 0 || strcmp(vn, "Brent") == 0) code = EV_LOC_AUTO;
                else if (strcmp(vn, "LinearInterpolation") == 0) code = EV_LOC_LINEAR;
                else if (strcmp(vn, "StepBegin") == 0) code = EV_LOC_BEGIN;
                else if (strcmp(vn, "StepEnd") == 0) code = EV_LOC_END;
                for (size_t q = first; q < E->n && code >= 0; q++) E->ev[q].locate = code;
            } else continue;
            if (code < 0) {
                mth_message("NDSolve", "wevopt", "unknown value %s of the WhenEvent option \"%s\"",
                            vn[0] ? vn : "?", kn);
                ok = false;
            }
        }
    }
    if (!ok) { nd_events_free(E); return false; }
    P->events = E;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Machine precision                                                  *
 * ------------------------------------------------------------------ */

/* g (ZERO/RISE) or the truth (RISE/BOOL) at (t, Y).  Returns false when the
 * condition does not evaluate to a real number / a Boolean there. */
static bool ev_value(NdProblem* P, NdEvent* v, double t, const double* Y, double* g, int* truth) {
    size_t d = P->d;
    if (v->kind == EVK_BOOL) {
        nd_bind_point(P, t, Y);
        arith_warnings_mute_push();
        Expr* r = eval_and_free(expr_copy(v->cond));
        arith_warnings_mute_pop();
        bool ok = r && r->type == EXPR_SYMBOL
                  && (r->data.symbol.name == SYM_True || r->data.symbol.name == SYM_False);
        if (ok) *truth = r->data.symbol.name == SYM_True;
        expr_free(r);
        return ok;
    }
    bool ok = false;
    if (!v->ac_tried) {
        v->ac_tried = true;
        if (!P->eval_monitor) {
            const Expr** vars = malloc(sizeof(Expr*) * (d + 1));
            for (size_t i = 0; i < d; i++) vars[i] = P->ysym[i];
            Expr* ts = expr_new_symbol(P->tvar);
            vars[d] = ts;
            v->ac = autocompile_new(v->g, vars, d + 1);
            expr_free(ts); free(vars);
        }
    }
    if (v->ac) {
        double* xs = malloc(sizeof(double) * (d + 1));
        memcpy(xs, Y, sizeof(double) * d);
        xs[d] = t;
        ok = autocompiled_eval_real(v->ac, xs, g);
        free(xs);
    }
    if (!ok) {
        nd_bind_point(P, t, Y);
        ok = nd_eval_bound(P, v->g, g);
    }
    if (ok) *truth = v->strict ? (*g > 0.0) : (*g >= 0.0);
    return ok;
}

/* Has the event fired at a point with value (g, truth), relative to the
 * stored node value?  `sb` is the sign of g on the crossed side (ZERO). */
static bool ev_fired_side(const NdEvent* v, double g, int truth, int sb) {
    if (v->kind == EVK_ZERO) return g == 0.0 || (g > 0.0 ? 1 : -1) == sb;
    return truth != 0;
}

void nd_events_begin(NdProblem* P, double t0, const double* Y0) {
    struct NdEvents* E = P->events;
    if (!E) return;
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        v->active = true;
        v->known = ev_value(P, v, t0, Y0, &v->gp, &v->tp);
        if (!v->known && !v->sw1)
            mth_message("NDSolve", "evnum",
                        "the event condition of WhenEvent did not evaluate to %s at the initial point",
                        v->kind == EVK_BOOL ? "True or False" : "a real number");
    }
}

/* Locate the crossing of event v in the step from a (not fired, value fa) to
 * b (fired, value fb) by a safeguarded Illinois iteration; returns the fired
 * end of the final bracket.  Ys is scratch for the state. */
static double ev_solve(NdProblem* P, NdEvent* v, double a, double fa, double b, double fb,
                       int sb, NdEvAdvance adv, void* ctx, double* Ys, int* nadv,
                       bool* jump) {
    int last = 0;               /* +1: b moved last, -1: a moved last         */
    double ga = fa, gb = fb;    /* true values at the bracket ends (fa/fb are
                                   Illinois-scaled)                            */
    bool certain = true;        /* every probe evaluated                      */
    double w4 = fabs(b - a);    /* bracket width four iterations ago          */
    bool bisect = (v->kind == EVK_BOOL);
    bool force_mid = false;     /* slow progress: take one bisection         */
    for (int it = 0; it < 400; it++) {
        double tol = 2.0 * DBL_EPSILON * fmax(fabs(a), fabs(b));
        if (!(fabs(b - a) > tol)) break;
        double c;
        if (bisect || force_mid || fb == fa) c = 0.5 * (a + b);
        else {
            c = b - fb * (b - a) / (fb - fa);
            if (!isfinite(c) || !((c - a) * (c - b) < 0.0)) c = 0.5 * (a + b);
        }
        if (c == a || c == b) { c = 0.5 * (a + b); if (c == a || c == b) break; }
        double gc = 0.0; int tc = 0;
        (*nadv)++;
        if (!adv(ctx, c, Ys) || !ev_value(P, v, c, Ys, &gc, &tc)) {
            /* unevaluable inside the step: fall back to bisection on b */
            b = c; fb = 0.5 * fb; bisect = true; certain = false; continue;
        }
        if (v->kind == EVK_ZERO && gc == 0.0) { b = c; gb = 0.0; break; }
        if (ev_fired_side(v, gc, tc, sb)) { b = c; fb = gc; gb = gc; if (last == 1) fa *= 0.5; last = 1; }
        else                               { a = c; fa = gc; ga = gc; if (last == -1) fb *= 0.5; last = -1; }
        force_mid = false;
        if (!bisect && (it & 3) == 3) {
            if (fabs(b - a) > 0.5 * w4) force_mid = true;
            w4 = fabs(b - a);
        }
    }
    /* WhenEvent#1: a sign change of g = lhs - rhs is a root only if g is
     * continuous there.  A jump (Mod[t, 1] - 1/2 at an integer) leaves the
     * collapsed bracket with |g| ~ the jump at both ends, where a root leaves
     * values of the order of the bracket width times the slope. */
    *jump = v->kind == EVK_ZERO && certain
         && fmin(fabs(ga), fabs(gb)) > 1e-3 * v->gscale;
    return b;
}

/* [discont] The first sign change of switch event v's function along the
 * step (ta, Ea) -> (tb, Eb).  A frozen branch gives the integrator no reason
 * to shorten its step near a switching surface, so one step may span several
 * crossings (Sign[Sin[50 t]] at the 0.3 of MaxStepFraction): the function is
 * marched along the step's cubic Hermite interpolant (linear without the end
 * slopes fa, fb), each sample no farther than half the distance to zero its
 * secant slope and curvature predict, between |h|/2048 and four times the
 * last spacing.  A sign change between samples is confirmed by `conf` (the
 * function on the method's own state at a time); when the method disagrees
 * the march goes on from the method's value.  The ends are always compared.
 * Returns true with the bracket [s1, s2] (E1 on the unfired side, E2 on the
 * fired one, both the method's values). */
typedef bool (*EvConfirm)(void* cctx, double s, double* E);
static bool ev_switch_scan(NdProblem* P, NdEvent* v, double ta, const double* Ya, double Ea,
                           double tb, const double* Yb, double Eb,
                           const double* fa, const double* fb,
                           EvConfirm conf, void* cctx, double* Ys,
                           double* s1, double* E1, double* s2, double* E2) {
    size_t d = P->d;
    double h = tb - ta, H = fabs(h), dir = h > 0.0 ? 1.0 : -1.0;
    if (!(H > 0.0)) return false;
    double sp = ta, Ep = Ea, dprev = H / 64.0, Edp = NAN, Edd = NAN;
    double ap = ta, Eap = Ea;        /* the last point with the method's value */
    for (int ns = 0; ns < 4096; ns++) {
        double rem = fabs(tb - sp);
        if (!(rem > 0.0)) break;
        double del = ns == 0 ? H / 64.0 : rem;
        if (ns > 0 && Ep != 0.0) {
            if (isfinite(Edp) && Edp != 0.0) del = fmin(del, 0.5 * fabs(Ep / Edp));
            if (isfinite(Edd) && Edd != 0.0) del = fmin(del, 0.5 * sqrt(2.0 * fabs(Ep / Edd)));
        }
        if (ns > 0) del = fmin(del, 4.0 * dprev);
        if (del < H / 2048.0) del = H / 2048.0;
        bool last = del >= rem * (1.0 - 1e-12);
        double s = last ? tb : sp + dir * del, Es = Eb;
        int tr;
        if (!last) {
            double th = (s - ta) / h;
            if (fa && fb) {
                double h00 = (1 + 2 * th) * (1 - th) * (1 - th), h10 = th * (1 - th) * (1 - th);
                double h01 = th * th * (3 - 2 * th), h11 = th * th * (th - 1);
                for (size_t c = 0; c < d; c++)
                    Ys[c] = h00 * Ya[c] + h10 * h * fa[c] + h01 * Yb[c] + h11 * h * fb[c];
            } else
                for (size_t c = 0; c < d; c++) Ys[c] = Ya[c] + th * (Yb[c] - Ya[c]);
            if (!ev_value(P, v, s, Ys, &Es, &tr)) { sp = s; dprev = del; continue; }
        }
        double dl = fabs(s - sp);
        if (Ep != 0.0 && (Es == 0.0 || (Es > 0.0) != (Ep > 0.0))) {
            /* the method's values at the sample's ends */
            double ga2 = Eap, gb2 = Es;
            bool ok = true;
            if (sp != ap) ok = conf && conf(cctx, sp, &ga2);
            if (ok && s != tb) ok = conf && conf(cctx, s, &gb2);
            if (ok && ga2 != 0.0 && (gb2 == 0.0 || (ga2 > 0.0) != (gb2 > 0.0))) {
                *s1 = sp; *E1 = ga2; *s2 = s; *E2 = gb2;
                return true;
            }
            if (ok) { ap = s; Eap = gb2; Es = gb2; }   /* go on from the method's value */
        }
        if (dl > 0.0) {
            double Edn = (Es - Ep) / dl;
            Edd = isfinite(Edp) ? (Edn - Edp) / (0.5 * (dl + dprev)) : NAN;
            Edp = Edn;
            dprev = dl;
        }
        sp = s; Ep = Es;
        if (last) break;
    }
    /* the method's own ends */
    if (Eap != 0.0 && (Eb == 0.0 || (Eb > 0.0) != (Eap > 0.0))) {
        *s1 = ap; *E1 = Eap; *s2 = tb; *E2 = Eb;
        return true;
    }
    if (Ea != 0.0 && (Eb == 0.0 || (Eb > 0.0) != (Ea > 0.0))) {
        *s1 = ta; *E1 = Ea; *s2 = tb; *E2 = Eb;
        return true;
    }
    return false;
}

/* the machine confirmation: the method's state at s */
typedef struct { NdProblem* P; NdEvent* v; NdEvAdvance adv; void* ctx; double* Ys; int* nadv; } EvConfCtx;
static bool ev_conf_machine(void* c, double s, double* E) {
    EvConfCtx* C = (EvConfCtx*)c;
    int tr;
    (*C->nadv)++;
    return C->adv(C->ctx, s, C->Ys) && ev_value(C->P, C->v, s, C->Ys, E, &tr);
}

int nd_events_locate(NdProblem* P, double ta, const double* Ya,
                     double tb, const double* Yb,
                     NdEvAdvance adv, void* ctx, double* te, double* Ye) {
    struct NdEvents* E = P->events;
    if (!E) return -1;
    size_t d = P->d;
    double* gb = malloc(sizeof(double) * E->n);
    int* tbv = malloc(sizeof(int) * E->n);
    bool* okb = malloc(sizeof(bool) * E->n);
    double* Ys = malloc(sizeof(double) * d);
    int best = -1; double tbest = tb; int nadv = 0;
    double dir = tb > ta ? 1.0 : -1.0;
    E->dir = dir;
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        okb[i] = v->active && ev_value(P, v, tb, Yb, &gb[i], &tbv[i]);
    }
    /* [discont] the step's end slopes for the switch scan: the driver's, or
     * f at both ends (the stiff and multistep loops pass none) */
    const double* sfa = E->fa;
    const double* sfb = E->fb;
    double* own_f = NULL;
    if (E->dc && (!sfa || !sfb) && !P->eval_monitor) {
        own_f = malloc(sizeof(double) * 2 * d);
        if (nd_rhs_real(P, ta, Ya, own_f) && nd_rhs_real(P, tb, Yb, own_f + d)) { sfa = own_f; sfb = own_f + d; }
        else { sfa = sfb = NULL; }
    }
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        if (!okb[i] || !v->known) continue;
        bool fire;
        int sb = 0;
        double a = ta, ga = v->gp, b = tb, gbb = gb[i];
        if (v->sw1) {
            double s1, g1, s2, g2;
            double* Yc = malloc(sizeof(double) * d);
            EvConfCtx cc = { P, v, adv, ctx, Yc, &nadv };
            fire = ev_switch_scan(P, v, ta, Ya, v->gp, tb, Yb, gb[i], sfa, sfb, ev_conf_machine, &cc, Ys,
                                  &s1, &g1, &s2, &g2);
            free(Yc);
            if (fire) {
                a = s1; ga = g1; b = s2; gbb = g2;
                sb = g2 > 0.0 ? 1 : (g2 < 0.0 ? -1 : (g1 > 0.0 ? -1 : 1));
            }
        } else if (v->kind == EVK_ZERO) {
            sb = gb[i] > 0.0 ? 1 : (gb[i] < 0.0 ? -1 : 0);
            fire = v->gp != 0.0 && (sb == 0 || (v->gp > 0.0) != (sb > 0));
            if (sb == 0) sb = v->gp > 0.0 ? -1 : 1;
            /* an even number of crossings inside the step: look for a sign
             * change on the step's cubic Hermite interpolant, then confirm it
             * on the integrator's own states at the bracket's ends */
            /* A step that starts ON the surface (just after this event
             * fired) has no sign at ta: its reference sign is the first
             * sample's, and the end is compared with the last sample. */
            if (!fire && v->detect != EV_DET_SIGN && E->fa && E->fb) {
                const int NS = 4;
                double sprev = ta, gprev = v->gp;
                for (int q = 1; q <= NS && !fire; q++) {
                    double sq = ta + (tb - ta) * (double)q / NS, th = (double)q / NS, hh = tb - ta;
                    double h00 = (1 + 2 * th) * (1 - th) * (1 - th), h10 = th * (1 - th) * (1 - th);
                    double h01 = th * th * (3 - 2 * th), h11 = th * th * (th - 1);
                    for (size_t c = 0; c < d; c++)
                        Ys[c] = h00 * Ya[c] + h10 * hh * E->fa[c] + h01 * Yb[c] + h11 * hh * E->fb[c];
                    double gq; int tq;
                    if (q == NS) { gq = gb[i]; sq = tb; }
                    else if (!ev_value(P, v, sq, Ys, &gq, &tq)) break;
                    if (gprev == 0.0) { sprev = sq; gprev = gq; continue; }
                    if (q == NS && v->gp != 0.0) break;   /* the end check above */
                    if ((gq > 0.0) != (gprev > 0.0) || gq == 0.0) {
                        /* confirm with the method's states at the bracket ends */
                        double ga2 = gprev, gb2 = gq; int t2;
                        bool okc = true;
                        if (sprev != ta) { nadv++; okc = adv(ctx, sprev, Ys) && ev_value(P, v, sprev, Ys, &ga2, &t2); }
                        if (okc && sq != tb) { nadv++; okc = adv(ctx, sq, Ys) && ev_value(P, v, sq, Ys, &gb2, &t2); }
                        if (okc && ga2 != 0.0 && (gb2 == 0.0 || (ga2 > 0.0) != (gb2 > 0.0))) {
                            fire = true; a = sprev; ga = ga2; b = sq; gbb = gb2;
                            sb = gb2 > 0.0 ? 1 : (gb2 < 0.0 ? -1 : (ga2 > 0.0 ? -1 : 1));
                        }
                    }
                    sprev = sq; gprev = gq;
                }
            }
        } else fire = !v->tp && tbv[i];
        if (!fire) continue;
        double t;
        if (v->locate == EV_LOC_BEGIN) t = ta;
        else if (v->locate == EV_LOC_END) t = tb;
        else if (v->kind == EVK_ZERO && gbb == 0.0) t = b;
        else if (v->locate == EV_LOC_LINEAR && v->kind != EVK_BOOL && ga != gbb)
            t = a - ga * (b - a) / (gbb - ga);
        else {
            v->gscale = fabs(ga) + fabs(gbb);
            bool jump = false;
            t = ev_solve(P, v, a, ga, b, gbb, sb, adv, ctx, Ys, &nadv, &jump);
            if (jump) continue;          /* a discontinuity, not an event */
        }
        if (best < 0 || (t - tbest) * dir < 0.0) { best = (int)i; tbest = t; }
    }
    if (best >= 0) {
        *te = tbest;
        if (tbest == tb && nadv == 0) memcpy(Ye, Yb, sizeof(double) * d);
        else if (!adv(ctx, tbest, Ye)) { best = -1; }
        if (best >= 0) {
            NdEvent* v = &E->ev[best];
            int tr;
            if (v->kind == EVK_ZERO && !ev_value(P, v, tbest, Ye, &v->groot, &tr)) v->groot = 0.0;
        }
    }
    if (best < 0) {
        for (size_t i = 0; i < E->n; i++) {
            NdEvent* v = &E->ev[i];
            if (!v->active) continue;
            v->known = okb[i];
            if (okb[i]) { v->gp = gb[i]; v->tp = tbv[i]; }
        }
    }
    free(gb); free(tbv); free(okb); free(Ys); free(own_f);
    E->fa = E->fb = NULL;   /* the slopes are per step */
    return best;
}

/* Run the expression actions with t and the state bound to the event point. */
static void ev_run_actions(NdEvent* v) {
    for (size_t j = 0; j < v->nact; j++) {
        if (eval_unwind_pending()) return;
        Expr* r = eval_and_free(expr_copy(v->act[j]));
        nd_park_user_unwind(r);   /* Catch[NDSolve[..., WhenEvent[c, Throw[t]]]] */
        expr_free(r);
    }
}

unsigned nd_events_fire(NdProblem* P, int k, double te, const double* Ye, double* Ynew) {
    struct NdEvents* E = P->events;
    size_t d = P->d;
    memcpy(Ynew, Ye, sizeof(double) * d);
    if (!E || k < 0 || (size_t)k >= E->n) return 0;
    NdEvent* v = &E->ev[k];
    unsigned flags = 0;
    if (v->sw1 && ev_at_end(P, te, E->dir)) return 0;
    if (v->sw1) {
        /* [discont] a switching surface: the branch on the far side (or the
         * sliding mode), and a restart of the step there */
        nd_discont_cross(P, E->dc, (size_t)(v->sw1 - 1), te, Ynew, E->dir);
        flags |= ND_EVF_RESET;
    } else {
        nd_bind_point(P, te, Ye);
        ev_run_actions(v);
        if (v->nreset) {
            /* every right-hand side sees the pre-event state */
            double* val = malloc(sizeof(double) * v->nreset);
            bool ok = true;
            nd_bind_point(P, te, Ye);
            for (size_t j = 0; j < v->nreset && ok; j++) ok = nd_eval_bound(P, v->rrhs[j], &val[j]);
            if (ok) { for (size_t j = 0; j < v->nreset; j++) Ynew[v->ridx[j]] = val[j]; flags |= ND_EVF_RESET; }
            else ev_warn("evrs", "a WhenEvent state reset did not evaluate to a real number; the state is unchanged");
            free(val);
        }
        if (v->stop) flags |= ND_EVF_STOP;
        if (v->remove) v->active = false;
    }
    /* [discont] every other switch agrees with the post-event state */
    if (E->dc && !(flags & ND_EVF_STOP)) {
        bool* need = ev_switch_suspects(P, te, Ynew);
        if (nd_discont_reconcile(P, E->dc, v->sw1 ? (long)v->sw1 - 1 : -1, need, te, Ynew, E->dir))
            flags |= ND_EVF_RESET;
        free(need);
    }
    /* new node values at the post-event state */
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* w = &E->ev[i];
        if (!w->active) continue;
        double g; int tr;
        w->known = ev_value(P, w, te, Ynew, &g, &tr);
        if (!w->known) continue;
        w->gp = g; w->tp = tr;
        /* The fired zero-crossing event sits ON its surface: unless a reset
         * moved it off, its value there is rounding noise whose sign must not
         * register as a second crossing on the next step. */
        if ((int)i == k && w->kind == EVK_ZERO
            && fabs(g - w->groot) <= 1e-6 * w->gscale + DBL_MIN)
            w->gp = 0.0;
        /* [discont] a switch that changed sits on its surface: no sign yet
         * (unless it slides, when its function is the distance of the
         * sliding value from the branch values) */
        if (w->sw1) {
            size_t q = (size_t)(w->sw1 - 1);
            bool moved = nd_discont_take_touched(E->dc, q);
            if (w->gp < 0.0 || (moved && !(nd_discont_sliding(E->dc, q, Ynew) && w->gp > 0.0)))
                w->gp = 0.0;
        }
    }
    return flags;
}

/* ------------------------------------------------------------------ *
 *  Arbitrary precision (MPFR)                                         *
 * ------------------------------------------------------------------ */
#ifdef USE_MPFR

static void ev_bind_mp(NdProblem* P, const mpfr_t t, mpfr_t* Y) {
    nd_bind_set(&P->bind_t, expr_new_mpfr_copy(t));
    for (size_t i = 0; i < P->d; i++) nd_bind_set(&P->bind_y[i], expr_new_mpfr_copy(Y[i]));
    eval_clock_bump();
}

/* Evaluate a bound expression to a real mpfr value at `bits`. */
static bool ev_eval_mp(Expr* e, mpfr_t out, long bits) {
    arith_warnings_mute_push();
    Expr* raw = eval_and_free(expr_copy(e));
    arith_warnings_mute_pop();
    if (!raw) return false;
    NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits;
    Expr* num = numericalize(raw, spec);
    expr_free(raw);
    mpfr_t im; mpfr_init2(im, bits);
    bool inexact;
    bool ok = num && get_approx_mpfr(num, out, im, &inexact) && mpfr_number_p(out) && mpfr_zero_p(im);
    mpfr_clear(im);
    expr_free(num);
    return ok;
}

static bool ev_value_mp(NdProblem* P, NdEvent* v, const mpfr_t t, mpfr_t* Y, long bits,
                        mpfr_t g, int* truth) {
    size_t d = P->d;
    if (v->kind == EVK_BOOL) {
        ev_bind_mp(P, t, Y);
        arith_warnings_mute_push();
        Expr* r = eval_and_free(expr_copy(v->cond));
        arith_warnings_mute_pop();
        bool ok = r && r->type == EXPR_SYMBOL
                  && (r->data.symbol.name == SYM_True || r->data.symbol.name == SYM_False);
        if (ok) *truth = r->data.symbol.name == SYM_True;
        expr_free(r);
        return ok;
    }
    if (!v->acp_tried || v->acp_bits != bits) {
        if (v->acp) { autocompiled_free(v->acp); v->acp = NULL; }
        v->acp_tried = true; v->acp_bits = bits;
        if (!P->eval_monitor) {
            const Expr** vars = malloc(sizeof(Expr*) * (d + 1));
            for (size_t i = 0; i < d; i++) vars[i] = P->ysym[i];
            Expr* ts = expr_new_symbol(P->tvar);
            vars[d] = ts;
            v->acp = autocompile_new_prec(v->g, vars, d + 1, bits);
            expr_free(ts); free(vars);
        }
    }
    bool ok = false;
    if (v->acp) {
        Expr** xs = malloc(sizeof(Expr*) * (d + 1));
        for (size_t i = 0; i < d; i++) xs[i] = expr_new_mpfr_copy(Y[i]);
        xs[d] = expr_new_mpfr_copy(t);
        Expr* r = autocompiled_eval_mpfr(v->acp, (const Expr* const*)xs);
        mpfr_t im; mpfr_init2(im, bits);
        bool inexact;
        ok = r && get_approx_mpfr(r, g, im, &inexact) && mpfr_number_p(g) && mpfr_zero_p(im);
        mpfr_clear(im);
        expr_free(r);
        for (size_t i = 0; i <= d; i++) expr_free(xs[i]);
        free(xs);
    }
    if (!ok) { ev_bind_mp(P, t, Y); ok = ev_eval_mp(v->g, g, bits); }
    if (ok) *truth = v->strict ? (mpfr_sgn(g) > 0) : (mpfr_sgn(g) >= 0);
    return ok;
}

static void ev_mp_ensure(NdEvent* v, long bits) {
    if (v->mp_init && mpfr_get_prec(v->gp_mp) == (mpfr_prec_t)bits) return;
    if (v->mp_init) { mpfr_clear(v->gp_mp); mpfr_clear(v->groot_mp); mpfr_clear(v->gscale_mp); }
    mpfr_init2(v->gp_mp, bits); mpfr_init2(v->groot_mp, bits); mpfr_init2(v->gscale_mp, bits);
    mpfr_set_zero(v->gp_mp, 1); mpfr_set_zero(v->groot_mp, 1); mpfr_set_zero(v->gscale_mp, 1);
    v->mp_init = true;
}

void nd_events_begin_mp(NdProblem* P, const mpfr_t t0, mpfr_t* Y0, long bits) {
    struct NdEvents* E = P->events;
    if (!E) return;
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        ev_mp_ensure(v, bits);
        v->active = true;
        v->known = ev_value_mp(P, v, t0, Y0, bits, v->gp_mp, &v->tp);
        if (!v->known && !v->sw1)
            mth_message("NDSolve", "evnum",
                        "the event condition of WhenEvent did not evaluate to %s at the initial point",
                        v->kind == EVK_BOOL ? "True or False" : "a real number");
    }
}

static bool ev_fired_side_mp(const NdEvent* v, const mpfr_t g, int truth, int sb) {
    if (v->kind == EVK_ZERO) return mpfr_zero_p(g) || (mpfr_sgn(g) > 0 ? 1 : -1) == sb;
    return truth != 0;
}

/* MPFR twin of ev_solve; the located (fired-side) time is written to b. */
static void ev_solve_mp(NdProblem* P, NdEvent* v, mpfr_t a, mpfr_t fa, mpfr_t b, mpfr_t fb,
                        int sb, NdEvAdvanceMp adv, void* ctx, mpfr_t* Ys, long bits, long ubits,
                        int* nadv, bool* jump) {
    int last = 0;
    bool bisect = (v->kind == EVK_BOOL);
    bool certain = true;
    mpfr_t c, gc, w, tol, num, den, w4, ga, gb;
    mpfr_inits2(bits, c, gc, w, tol, num, den, w4, ga, gb, (mpfr_ptr)0);
    mpfr_set(ga, fa, MPFR_RNDN); mpfr_set(gb, fb, MPFR_RNDN);
    mpfr_sub(w4, b, a, MPFR_RNDN); mpfr_abs(w4, w4, MPFR_RNDN);
    int maxit = 8 * (int)ubits + 64;
    for (int it = 0; it < maxit; it++) {
        mpfr_sub(w, b, a, MPFR_RNDN); mpfr_abs(w, w, MPFR_RNDN);
        if (mpfr_cmpabs(a, b) > 0) mpfr_abs(tol, a, MPFR_RNDN); else mpfr_abs(tol, b, MPFR_RNDN);
        mpfr_mul_2si(tol, tol, -(long)ubits + 1, MPFR_RNDN);
        if (mpfr_cmp(w, tol) <= 0) break;
        bool mid = bisect || mpfr_equal_p(fb, fa);
        if (!mid) {
            mpfr_sub(den, fb, fa, MPFR_RNDN);
            mpfr_sub(num, b, a, MPFR_RNDN);
            mpfr_mul(num, num, fb, MPFR_RNDN);
            mpfr_div(num, num, den, MPFR_RNDN);
            mpfr_sub(c, b, num, MPFR_RNDN);
            /* strictly inside (a, b)? */
            bool inside = mpfr_number_p(c)
                && ((mpfr_cmp(c, a) > 0 && mpfr_cmp(c, b) < 0) || (mpfr_cmp(c, a) < 0 && mpfr_cmp(c, b) > 0));
            if (!inside) mid = true;
        }
        if (mid) { mpfr_add(c, a, b, MPFR_RNDN); mpfr_div_2ui(c, c, 1, MPFR_RNDN); }
        if (mpfr_equal_p(c, a) || mpfr_equal_p(c, b)) break;
        int tc = 0;
        (*nadv)++;
        if (!adv(ctx, c, Ys) || !ev_value_mp(P, v, c, Ys, bits, gc, &tc)) {
            mpfr_set(b, c, MPFR_RNDN); mpfr_div_2ui(fb, fb, 1, MPFR_RNDN); bisect = true;
            certain = false; continue;
        }
        if (v->kind == EVK_ZERO && mpfr_zero_p(gc)) { mpfr_set(b, c, MPFR_RNDN); mpfr_set_zero(gb, 1); break; }
        if (ev_fired_side_mp(v, gc, tc, sb)) {
            mpfr_set(b, c, MPFR_RNDN); mpfr_set(fb, gc, MPFR_RNDN); mpfr_set(gb, gc, MPFR_RNDN);
            if (last == 1) mpfr_div_2ui(fa, fa, 1, MPFR_RNDN);
            last = 1;
        } else {
            mpfr_set(a, c, MPFR_RNDN); mpfr_set(fa, gc, MPFR_RNDN); mpfr_set(ga, gc, MPFR_RNDN);
            if (last == -1) mpfr_div_2ui(fb, fb, 1, MPFR_RNDN);
            last = -1;
        }
        if (!bisect && (it & 3) == 3) {
            mpfr_sub(w, b, a, MPFR_RNDN); mpfr_abs(w, w, MPFR_RNDN);
            mpfr_div_2ui(w4, w4, 1, MPFR_RNDN);
            if (mpfr_cmp(w, w4) > 0) { /* slow progress: one bisection */
                mpfr_add(c, a, b, MPFR_RNDN); mpfr_div_2ui(c, c, 1, MPFR_RNDN);
                (*nadv)++;
                if (adv(ctx, c, Ys) && ev_value_mp(P, v, c, Ys, bits, gc, &tc)) {
                    if (ev_fired_side_mp(v, gc, tc, sb)) { mpfr_set(b, c, MPFR_RNDN); mpfr_set(fb, gc, MPFR_RNDN); mpfr_set(gb, gc, MPFR_RNDN); }
                    else { mpfr_set(a, c, MPFR_RNDN); mpfr_set(fa, gc, MPFR_RNDN); mpfr_set(ga, gc, MPFR_RNDN); }
                } else certain = false;
                mpfr_sub(w, b, a, MPFR_RNDN); mpfr_abs(w, w, MPFR_RNDN);
            }
            mpfr_set(w4, w, MPFR_RNDN);
        }
    }
    /* WhenEvent#1: a jump, not a root (see ev_solve). */
    *jump = false;
    if (v->kind == EVK_ZERO && certain) {
        if (mpfr_cmpabs(ga, gb) > 0) mpfr_abs(w, gb, MPFR_RNDN); else mpfr_abs(w, ga, MPFR_RNDN);
        mpfr_div_2ui(tol, v->gscale_mp, 10, MPFR_RNDN);          /* ~1e-3 */
        *jump = mpfr_cmp(w, tol) > 0;
    }
    mpfr_clears(c, gc, w, tol, num, den, w4, ga, gb, (mpfr_ptr)0);
}

/* [discont] the MPFR confirmation for ev_switch_scan: the method's state at
 * the (double) time s, at the working precision */
typedef struct { NdProblem* P; NdEvent* v; NdEvAdvanceMp adv; void* ctx; mpfr_t* Ys; long bits; int* nadv; } EvConfMp;
static bool ev_conf_mp(void* c, double s, double* E) {
    EvConfMp* C = (EvConfMp*)c;
    mpfr_t sm, g; mpfr_init2(sm, C->bits); mpfr_init2(g, C->bits);
    mpfr_set_d(sm, s, MPFR_RNDN);
    int tr;
    (*C->nadv)++;
    bool ok = C->adv(C->ctx, sm, C->Ys) && ev_value_mp(C->P, C->v, sm, C->Ys, C->bits, g, &tr);
    if (ok) *E = mpfr_get_d(g, MPFR_RNDN);
    mpfr_clear(sm); mpfr_clear(g);
    return ok;
}

int nd_events_locate_mp(NdProblem* P, const mpfr_t ta, mpfr_t* Ya,
                        const mpfr_t tb, mpfr_t* Yb,
                        NdEvAdvanceMp adv, void* ctx, mpfr_t te, mpfr_t* Ye,
                        long bits, long ubits) {
    struct NdEvents* E = P->events;
    if (!E) return -1;
    (void)Ya;
    size_t d = P->d;
    mpfr_t* gb = malloc(sizeof(mpfr_t) * E->n);
    int* tbv = malloc(sizeof(int) * E->n);
    bool* okb = malloc(sizeof(bool) * E->n);
    mpfr_t* Ys = malloc(sizeof(mpfr_t) * d);
    for (size_t i = 0; i < d; i++) mpfr_init2(Ys[i], bits);
    mpfr_t a, fa, b, fb, tbest;
    mpfr_inits2(bits, a, fa, b, fb, tbest, (mpfr_ptr)0);
    mpfr_set(tbest, tb, MPFR_RNDN);
    int best = -1, nadv = 0;
    int dir = mpfr_cmp(tb, ta) > 0 ? 1 : -1;
    E->dir = dir;
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        ev_mp_ensure(v, bits);
        mpfr_init2(gb[i], bits);
        okb[i] = v->active && ev_value_mp(P, v, tb, Yb, bits, gb[i], &tbv[i]);
    }
    /* [discont] the switch scan runs on the step rounded to doubles; its
     * bracket is confirmed on the method's own states at the precision */
    double* dYa = NULL; double* dYb = NULL; double* dfab = NULL; double* dYs = NULL;
    bool dslopes = false;
    if (E->dc) {
        dYa = malloc(sizeof(double) * d); dYb = malloc(sizeof(double) * d);
        dYs = malloc(sizeof(double) * d); dfab = malloc(sizeof(double) * 2 * d);
        for (size_t c = 0; c < d; c++) { dYa[c] = mpfr_get_d(Ya[c], MPFR_RNDN); dYb[c] = mpfr_get_d(Yb[c], MPFR_RNDN); }
        dslopes = !P->eval_monitor && nd_rhs_real(P, mpfr_get_d(ta, MPFR_RNDN), dYa, dfab)
                  && nd_rhs_real(P, mpfr_get_d(tb, MPFR_RNDN), dYb, dfab + d);
    }
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* v = &E->ev[i];
        if (!okb[i] || !v->known) continue;
        bool fire;
        int sb = 0;
        bool bracket = false;
        if (v->sw1) {
            double s1, g1, s2, g2;
            EvConfMp cc = { P, v, adv, ctx, Ys, bits, &nadv };
            fire = ev_switch_scan(P, v, mpfr_get_d(ta, MPFR_RNDN), dYa, mpfr_get_d(v->gp_mp, MPFR_RNDN),
                                  mpfr_get_d(tb, MPFR_RNDN), dYb, mpfr_get_d(gb[i], MPFR_RNDN),
                                  dslopes ? dfab : NULL, dslopes ? dfab + d : NULL, ev_conf_mp, &cc, dYs,
                                  &s1, &g1, &s2, &g2);
            if (fire) {
                /* the bracket's ends on the method's states */
                int tr;
                bool ok = true;
                if (s1 == mpfr_get_d(ta, MPFR_RNDN)) { mpfr_set(a, ta, MPFR_RNDN); mpfr_set(fa, v->gp_mp, MPFR_RNDN); }
                else {
                    mpfr_set_d(a, s1, MPFR_RNDN); nadv++;
                    ok = adv(ctx, a, Ys) && ev_value_mp(P, v, a, Ys, bits, fa, &tr);
                }
                if (ok && s2 == mpfr_get_d(tb, MPFR_RNDN)) { mpfr_set(b, tb, MPFR_RNDN); mpfr_set(fb, gb[i], MPFR_RNDN); }
                else if (ok) {
                    mpfr_set_d(b, s2, MPFR_RNDN); nadv++;
                    ok = adv(ctx, b, Ys) && ev_value_mp(P, v, b, Ys, bits, fb, &tr);
                }
                int sa = mpfr_sgn(fa);
                sb = mpfr_sgn(fb);
                fire = ok && sa != 0 && (sb == 0 || (sa > 0) != (sb > 0));
                if (sb == 0) sb = sa > 0 ? -1 : 1;
                bracket = true;
            }
        } else if (v->kind == EVK_ZERO) {
            sb = mpfr_sgn(gb[i]);
            int sp = mpfr_sgn(v->gp_mp);
            fire = sp != 0 && (sb == 0 || (sp > 0) != (sb > 0));
            if (sb == 0) sb = sp > 0 ? -1 : 1;
        } else fire = !v->tp && tbv[i];
        if (!fire) continue;
        if (bracket && mpfr_zero_p(fb)) { /* b is the root */ }
        else if (!bracket && v->kind == EVK_ZERO && mpfr_zero_p(gb[i])) mpfr_set(b, tb, MPFR_RNDN);
        else {
            if (!bracket) {
                mpfr_set(a, ta, MPFR_RNDN); mpfr_set(fa, v->gp_mp, MPFR_RNDN);
                mpfr_set(b, tb, MPFR_RNDN); mpfr_set(fb, gb[i], MPFR_RNDN);
            }
            mpfr_abs(v->gscale_mp, fa, MPFR_RNDN);
            {
                mpfr_t tmpa; mpfr_init2(tmpa, bits);
                mpfr_abs(tmpa, fb, MPFR_RNDN);
                mpfr_add(v->gscale_mp, v->gscale_mp, tmpa, MPFR_RNDN);
                mpfr_clear(tmpa);
            }
            bool jump = false;
            ev_solve_mp(P, v, a, fa, b, fb, sb, adv, ctx, Ys, bits, ubits, &nadv, &jump);
            if (jump) continue;          /* a discontinuity, not an event */
        }
        mpfr_sub(fa, b, tbest, MPFR_RNDN);
        if (best < 0 || mpfr_sgn(fa) * dir < 0) { best = (int)i; mpfr_set(tbest, b, MPFR_RNDN); }
    }
    if (best >= 0) {
        mpfr_set(te, tbest, MPFR_RNDN);
        if (mpfr_equal_p(tbest, tb) && nadv == 0) for (size_t i = 0; i < d; i++) mpfr_set(Ye[i], Yb[i], MPFR_RNDN);
        else if (!adv(ctx, tbest, Ye)) best = -1;
        if (best >= 0) {
            NdEvent* v = &E->ev[best];
            int tr;
            if (v->kind == EVK_ZERO && !ev_value_mp(P, v, tbest, Ye, bits, v->groot_mp, &tr))
                mpfr_set_zero(v->groot_mp, 1);
        }
    }
    if (best < 0) {
        for (size_t i = 0; i < E->n; i++) {
            NdEvent* v = &E->ev[i];
            if (!v->active) continue;
            v->known = okb[i];
            if (okb[i]) { mpfr_set(v->gp_mp, gb[i], MPFR_RNDN); v->tp = tbv[i]; }
        }
    }
    for (size_t i = 0; i < E->n; i++) mpfr_clear(gb[i]);
    for (size_t i = 0; i < d; i++) mpfr_clear(Ys[i]);
    free(gb); free(tbv); free(okb); free(Ys);
    free(dYa); free(dYb); free(dYs); free(dfab);
    mpfr_clears(a, fa, b, fb, tbest, (mpfr_ptr)0);
    return best;
}

unsigned nd_events_fire_mp(NdProblem* P, int k, const mpfr_t te, mpfr_t* Ye,
                           mpfr_t* Ynew, long bits) {
    struct NdEvents* E = P->events;
    size_t d = P->d;
    for (size_t i = 0; i < d; i++) mpfr_set(Ynew[i], Ye[i], MPFR_RNDN);
    if (!E || k < 0 || (size_t)k >= E->n) return 0;
    NdEvent* v = &E->ev[k];
    unsigned flags = 0;
    if (v->sw1 && ev_at_end(P, mpfr_get_d(te, MPFR_RNDN), E->dir)) return 0;
    if (v->sw1) {
        /* [discont] a switching surface (see nd_events_fire) */
        flags |= ND_EVF_RESET;
    } else {
        /* The actions see the event point at the WorkingPrecision the user asked
         * for, not at the integrator's working width: `bits` carries 64 guard bits
         * (ndsolve_mpfr.c, mp_resolution_bits), and a time handed over at that
         * width claimed ~49 digits at WorkingPrecision -> 30 although only the
         * requested 30 are resolved (audit WhenEvent#3). */
        {
            long ab = bits > 64 + 53 ? bits - 64 : 53;
            mpfr_t ta; mpfr_init2(ta, ab);
            mpfr_set(ta, te, MPFR_RNDN);
            mpfr_t* Ya = malloc(sizeof(mpfr_t) * (d ? d : 1));
            for (size_t i = 0; i < d; i++) { mpfr_init2(Ya[i], ab); mpfr_set(Ya[i], Ye[i], MPFR_RNDN); }
            ev_bind_mp(P, ta, Ya);
            ev_run_actions(v);
            for (size_t i = 0; i < d; i++) mpfr_clear(Ya[i]);
            free(Ya);
            mpfr_clear(ta);
        }
        if (v->nreset) {
            mpfr_t* val = malloc(sizeof(mpfr_t) * v->nreset);
            for (size_t j = 0; j < v->nreset; j++) mpfr_init2(val[j], bits);
            bool ok = true;
            ev_bind_mp(P, te, Ye);
            for (size_t j = 0; j < v->nreset && ok; j++) ok = ev_eval_mp(v->rrhs[j], val[j], bits);
            if (ok) { for (size_t j = 0; j < v->nreset; j++) mpfr_set(Ynew[v->ridx[j]], val[j], MPFR_RNDN); flags |= ND_EVF_RESET; }
            else ev_warn("evrs", "a WhenEvent state reset did not evaluate to a real number; the state is unchanged");
            for (size_t j = 0; j < v->nreset; j++) mpfr_clear(val[j]);
            free(val);
        }
        if (v->stop) flags |= ND_EVF_STOP;
        if (v->remove) v->active = false;
    }
    /* [discont] the branch decisions are sign tests: they are taken on the
     * state rounded to doubles, and only the branch components (small
     * integers, exact in either) are written back */
    if (E->dc && !(flags & ND_EVF_STOP)) {
        double* Yd = malloc(sizeof(double) * (d ? d : 1));
        double* Y0d = malloc(sizeof(double) * (d ? d : 1));
        for (size_t i = 0; i < d; i++) Y0d[i] = Yd[i] = mpfr_get_d(Ynew[i], MPFR_RNDN);
        double ted = mpfr_get_d(te, MPFR_RNDN);
        if (v->sw1) nd_discont_cross(P, E->dc, (size_t)(v->sw1 - 1), ted, Yd, E->dir);
        bool* need = ev_switch_suspects(P, ted, Yd);
        if (nd_discont_reconcile(P, E->dc, v->sw1 ? (long)v->sw1 - 1 : -1, need, ted, Yd, E->dir))
            flags |= ND_EVF_RESET;
        free(need);
        for (size_t i = 0; i < d; i++) if (Yd[i] != Y0d[i]) mpfr_set_d(Ynew[i], Yd[i], MPFR_RNDN);
        free(Yd); free(Y0d);
    }
    mpfr_t g, lim; mpfr_inits2(bits, g, lim, (mpfr_ptr)0);
    for (size_t i = 0; i < E->n; i++) {
        NdEvent* w = &E->ev[i];
        if (!w->active) continue;
        ev_mp_ensure(w, bits);
        int tr;
        w->known = ev_value_mp(P, w, te, Ynew, bits, g, &tr);
        if (!w->known) continue;
        mpfr_set(w->gp_mp, g, MPFR_RNDN); w->tp = tr;
        if ((int)i == k && w->kind == EVK_ZERO) {
            mpfr_sub(lim, g, w->groot_mp, MPFR_RNDN); mpfr_abs(lim, lim, MPFR_RNDN);
            mpfr_t sc; mpfr_init2(sc, bits);
            mpfr_mul_d(sc, w->gscale_mp, 1e-6, MPFR_RNDN);
            if (mpfr_cmp(lim, sc) <= 0) mpfr_set_zero(w->gp_mp, 1);
            mpfr_clear(sc);
        }
        if (w->sw1) {   /* [discont] see nd_events_fire */
            size_t q = (size_t)(w->sw1 - 1);
            bool moved = nd_discont_take_touched(E->dc, q);
            bool slides = false;
            if (moved) {
                double* Yd = malloc(sizeof(double) * (d ? d : 1));
                for (size_t c = 0; c < d; c++) Yd[c] = mpfr_get_d(Ynew[c], MPFR_RNDN);
                slides = nd_discont_sliding(E->dc, q, Yd);
                free(Yd);
            }
            if (mpfr_sgn(w->gp_mp) < 0 || (moved && !(slides && mpfr_sgn(w->gp_mp) > 0)))
                mpfr_set_zero(w->gp_mp, 1);
        }
    }
    mpfr_clears(g, lim, (mpfr_ptr)0);
    return flags;
}

#endif /* USE_MPFR */
