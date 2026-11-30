/* simp_stats.c -- per-stage counters and CPU time for Simplify; see simp_stats.h.
 *
 *   Internal`SimplifyStats[]          <|"Winner" -> stage, "PostMadeZero" -> bool,
 *                                       ["Open" -> {{stage, cpu so far}, ...},]
 *                                       stage -> {calls, wins, cpu seconds}, ...|>
 *                                     (stages with no calls are left out)
 *   Internal`SimplifyStatsReset[]     zero the counters (keeps the on/off state)
 *   Internal`SimplifyStatsReset[b]    zero them and switch collection on (True) or off */
#include "simp_stats.h"

#include <stdlib.h>
#include <string.h>

#include "assoc.h"
#include "expr.h"
#include "mtime.h"
#include "symtab.h"
#include "sym_names.h"
#include "attr.h"

bool g_simp_stats_on = false;

typedef struct {
    uint64_t calls, wins;
    double cpu;
} SimpStageStat;

static SimpStageStat g_stat[SS_COUNT];

/* The open entries, innermost last.  Entries opened and closed in LIFO order, so
 * a close pops back to its own entry (an abort that skipped inner closes leaves
 * them above it; they are dropped with it). */
#define SIMP_STATS_STACK 128
static struct { int stage; double t0; } g_open[SIMP_STATS_STACK];
static int g_nopen = 0;
static int g_winner = -1;
static bool g_post_zero = false;
static int g_core_depth = 0;

#define SIMP_STAGE_LABEL(id, label) label,
static const char* const STAGE_LABEL[SS_COUNT] = { SIMP_STAGES(SIMP_STAGE_LABEL) };
#undef SIMP_STAGE_LABEL

double simp_stats_t0(SimpStage s) {
    if (!g_simp_stats_on) return 0.0;
    double t = mth_cpu_seconds();
    if (g_nopen < SIMP_STATS_STACK) {
        g_open[g_nopen].stage = (int)s;
        g_open[g_nopen].t0 = t;
        g_nopen++;
    }
    return t;
}

void simp_stats_note(SimpStage s, double t0, bool won) {
    if (!g_simp_stats_on) return;
    for (int i = g_nopen - 1; i >= 0; i--)
        if (g_open[i].stage == (int)s && g_open[i].t0 == t0) { g_nopen = i; break; }
    g_stat[s].calls++;
    if (won) g_stat[s].wins++;
    g_stat[s].cpu += mth_cpu_seconds() - t0;
}

void simp_stats_winner(SimpStage s, bool post_made_zero) {
    if (!g_simp_stats_on || g_core_depth != 1) return;
    g_winner = (int)s;
    g_post_zero = post_made_zero;
}

int* simp_stats_depth_counter(void) { return &g_core_depth; }

static void stats_reset(void) {
    memset(g_stat, 0, sizeof g_stat);
    g_nopen = 0;
    g_winner = -1;
    g_post_zero = false;
}

static Expr* mk_rule(Expr* lhs, Expr* rhs) {
    return expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){lhs, rhs}, 2);
}

static Expr* builtin_simplify_stats(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    Expr* rules[SS_COUNT + 3];
    size_t n = 0;
    rules[n++] = mk_rule(expr_new_string("Winner"),
                         g_winner >= 0 ? expr_new_string(STAGE_LABEL[g_winner])
                                       : expr_new_symbol(SYM_None));
    rules[n++] = mk_rule(expr_new_string("PostMadeZero"),
                         expr_new_symbol(g_post_zero ? SYM_True : SYM_False));
    if (g_nopen > 0) {
        double now = mth_cpu_seconds();
        Expr** op = (Expr**)malloc(sizeof(Expr*) * (size_t)g_nopen);
        for (int i = 0; i < g_nopen; i++)
            op[i] = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
                expr_new_string(STAGE_LABEL[g_open[i].stage]), expr_new_real(now - g_open[i].t0)}, 2);
        rules[n++] = mk_rule(expr_new_string("Open"),
                             expr_new_function(expr_new_symbol(SYM_List), op, (size_t)g_nopen));
        free(op);
    }
    for (int s = 0; s < SS_COUNT; s++) {
        if (g_stat[s].calls == 0) continue;
        Expr* v = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
            expr_new_integer((int64_t)g_stat[s].calls),
            expr_new_integer((int64_t)g_stat[s].wins),
            expr_new_real(g_stat[s].cpu)}, 3);
        rules[n++] = mk_rule(expr_new_string(STAGE_LABEL[s]), v);
    }
    return assoc_from_rules(rules, n);
}

static Expr* builtin_simplify_stats_reset(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count > 1) return NULL;
    if (res->data.function.arg_count == 1) {
        Expr* a = res->data.function.args[0];
        if (a->type != EXPR_SYMBOL) return NULL;
        if (a->data.symbol.name == SYM_True) g_simp_stats_on = true;
        else if (a->data.symbol.name == SYM_False) g_simp_stats_on = false;
        else return NULL;
    }
    stats_reset();
    return expr_new_symbol(SYM_Null);
}

void simp_stats_init(void) {
    const char* env = getenv("MATHILDA_SIMP_STATS");
    g_simp_stats_on = env && env[0] && strcmp(env, "0") != 0;
    stats_reset();
    symtab_add_builtin("Internal`SimplifyStats", builtin_simplify_stats);
    symtab_get_def("Internal`SimplifyStats")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`SimplifyStats",
        "Internal`SimplifyStats[] is an Association of Simplify's per-stage counters since the last "
        "Internal`SimplifyStatsReset: \"Winner\" (the core-chain stage whose result the outermost "
        "Simplify returned), \"PostMadeZero\", \"Open\" (the stages still open, e.g. after an abort, "
        "with their CPU so far) and stage -> {calls, wins, inclusive CPU seconds}. "
        "Collected only when MATHILDA_SIMP_STATS=1 or after Internal`SimplifyStatsReset[True].");
    symtab_add_builtin("Internal`SimplifyStatsReset", builtin_simplify_stats_reset);
    symtab_get_def("Internal`SimplifyStatsReset")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`SimplifyStatsReset",
        "Internal`SimplifyStatsReset[] zeroes the counters of Internal`SimplifyStats; "
        "Internal`SimplifyStatsReset[True | False] also switches their collection on or off.");
}
