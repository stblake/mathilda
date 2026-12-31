/* A deliberately small grammar for session-local, bidirectional notation.
 * Declarations are data. No user function is called while matching input. */
#include "notation.h"
#include "common.h"
#include "attr.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "message.h"
#include "core.h"
#include "print.h"
#include "list/list_common.h"
#include "checked_alloc.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

NotationRule* notation_rules;

/* Notation is a property of TYPED input, not of the parser. Declarations are
 * honoured only while a user-facing reader has switched them on (the REPL and
 * Dialog line readers, -file scripts, the NDJSON pipe, ToExpression,
 * MakeExpression); every other parse -- library .m files loaded lazily by
 * Get/Needs, a user's own Get, and every C-side parse_expression that builds
 * internal rules -- reads plain syntax. Off by default, so a new parse site is
 * safe without doing anything. A reader brackets only the PARSE (never the
 * evaluation of what it read) with notation_set_reading(1) ... (prev), so a
 * load triggered while evaluating always sees it off; the flag is also
 * registered with the TimeConstrained unwind registry (notation_init). */
static int g_notation_reading;

int notation_set_reading(int on) {
    int prev = g_notation_reading;
    g_notation_reading = on != 0;
    return prev;
}

int notation_is_reading(void) { return g_notation_reading; }

const NotationRule* notation_read_rules(void) {
    return g_notation_reading ? notation_rules : NULL;
}

static void release_rule(NotationRule* r) {
    expr_free(r->declaration);
    free(r);
}

void notation_clear(void) {
    while (notation_rules) {
        NotationRule* r = notation_rules;
        notation_rules = r->next;
        release_rule(r);
    }
}

/* Block saves the list of declarations. Their immutable expression trees
 * are shared. Restoring is part of the normal and non-local unwind path. */
NotationRule* notation_save(void) {
    NotationRule* saved = NULL;
    NotationRule** tail = &saved;
    for (NotationRule* r = notation_rules; r; r = r->next) {
        *tail = mth_xmalloc(sizeof(**tail));
        **tail = *r;
        (*tail)->declaration = expr_copy(r->declaration);
        tail = &(*tail)->next;
    }
    return saved;
}

/* Block shares the immutable declaration trees. Removing just one
 * direction changes a flag without replacing its declaration. */
static bool same_declarations(const NotationRule* a, const NotationRule* b) {
    for (; a && b; a = a->next, b = b->next)
        if (a->declaration != b->declaration || a->read != b->read || a->write != b->write)
            return false;
    return !a && !b;
}

void notation_restore(NotationRule* saved) {
    if (!saved && !notation_rules) return;
    bool changed = !same_declarations(notation_rules, saved);
    notation_clear();
    notation_rules = saved;
    if (changed) eval_clock_bump();
}

const NotationRule* notation_reader(const char* token) {
    if (!g_notation_reading) return NULL;
    for (NotationRule* r = notation_rules; r; r = r->next)
        if (r->read && !strcmp(r->token,token)) return r;
    return NULL;
}

bool notation_grid_output(void) {
    for (NotationRule* r = notation_rules; r; r = r->next)
        if (r->kind == NOTATION_GRID && r->write) return true;
    return false;
}

const char* notation_binary(const char* token) {
    const NotationRule* r = notation_reader(token);
    return r && r->kind == NOTATION_NEIGHBOUR ? r->head : NULL;
}

const char* notation_script(const Expr* exponent) {
    if (exponent->type != EXPR_SYMBOL) return NULL;
    const NotationRule* r = notation_reader(exponent->data.symbol.name);
    return r && r->kind == NOTATION_SUPERSCRIPT ? r->head : NULL;
}

const char* notation_infix(const char* head) {
    if (!g_notation_reading) return head;
    for (NotationRule* r = notation_rules; r; r = r->next)
        if (r->read && r->kind == NOTATION_INFIX && !strcmp(r->operator_head,head))
            return r->head;
    return head;
}

const NotationRule* notation_writer(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    size_t n = e->data.function.arg_count;
    for (NotationRule* r = notation_rules; r; r = r->next) {
        if (!r->write || r->head != e->data.function.head->data.symbol.name) continue;
        switch (r->kind) {
        case NOTATION_ANGLE: if (n) return r; break;
        case NOTATION_PAREN: if (n >= 2) return r; break;
        case NOTATION_NEIGHBOUR:
        case NOTATION_INFIX: if (n == 2) return r; break;
        case NOTATION_SUPERSCRIPT: if (n == 1) return r; break;
        case NOTATION_GRID: break; /* Rectangular lists are formatted as a whole. */
        case NOTATION_COORDINATE:
            if (n == 1 && expr_eq(r->variables,e->data.function.args[0])) return r;
            break;
        case NOTATION_PREFIX:
            if (r->variables ? n == 2 && expr_eq(r->variables,e->data.function.args[1]) : n == 1)
                return r;
            break;
        }
    }
    return NULL;
}

Expr* notation_prefix(const NotationRule* r, Expr* arg) {
    Expr* a[] = {arg, r->variables ? expr_copy(r->variables) : NULL};
    return expr_new_function(expr_new_symbol(r->head),a,r->variables ? 2 : 1);
}

static bool named(const Expr* e, const char* h, size_t n) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           !strcmp(e->data.function.head->data.symbol.name,h) && e->data.function.arg_count == n;
}

static bool same_slot(Expr* a, Expr* b, const char* kind) {
    if (!named(b,"Pattern",2) || !named(b->data.function.args[1],kind,0)) return false;
    Expr* name = b->data.function.args[0];
    return name->type == EXPR_SYMBOL && (expr_eq(a,b) || expr_eq(a,name));
}

/* Bind one complete coordinate token to a unary call. The visual spelling
 * is either marker + coordinate, or the fraction marker/(marker + coordinate).
 * The second argument to Notation gives the exact fused text spelling. */
static bool coordinate_rule(Expr* boxes, Expr* expr, Expr* alias, NotationRule* r) {
    if (alias->type != EXPR_STRING || expr->type != EXPR_FUNCTION ||
        expr->data.function.head->type != EXPR_SYMBOL || expr->data.function.arg_count != 1 ||
        expr->data.function.args[0]->type != EXPR_SYMBOL) return false;
    bool fraction = named(boxes,"FractionBox",2);
    Expr* row = fraction ? boxes->data.function.args[1] : boxes;
    if (!named(row,"RowBox",1) || !named(row->data.function.args[0],"List",2)) return false;
    Expr** v = row->data.function.args[0]->data.function.args;
    if (v[0]->type != EXPR_STRING || v[1]->type != EXPR_STRING ||
        (fraction && !expr_eq(v[0],boxes->data.function.args[0]))) return false;
    const char* m = v[0]->data.string;
    const char* c = v[1]->data.string;
    const char* letters = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
    if (!*c || strspn(c,letters) != strlen(c) || strlen(c)>48 ||
        strcmp(c,expr->data.function.args[0]->data.symbol.name)) return false;
    /* A single letter or a mathematical partial marker. Never take an
     * arithmetic operator, bracket or arbitrary string as a prefix. */
    if (!(strlen(m) == 1 && strchr(letters,*m)) && strcmp(m,"∂")) return false;
    char text[64];
    if (fraction) snprintf(text,sizeof text,"%s/%s%s",m,m,c);
    else snprintf(text,sizeof text,"%s%s",m,c);
    if (strcmp(text,alias->data.string)) return false;
    r->kind = NOTATION_COORDINATE;
    r->head = expr->data.function.head->data.symbol.name;
    r->variables = expr->data.function.args[0];
    r->visual = boxes;
    r->token = alias->data.string;
    return true;
}

Expr* notation_coordinate(const NotationRule* r) {
    Expr* a[] = {expr_copy(r->variables)};
    return expr_new_function(expr_new_symbol(r->head),a,1);
}

static bool compile_pair(Expr* arrow, Expr* alias, NotationRule* r) {
    if (arrow->type != EXPR_FUNCTION || arrow->data.function.arg_count != 2 ||
        arrow->data.function.head->type != EXPR_SYMBOL) return false;
    const char* dir = arrow->data.function.head->data.symbol.name;
    bool both = !strcmp(dir,"DoubleLongLeftRightArrow") || !strcmp(dir,"LongLeftRightArrow");
    r->read = both || !strcmp(dir,"DoubleLongRightArrow") || !strcmp(dir,"LongRightArrow");
    r->write = both || !strcmp(dir,"DoubleLongLeftArrow") || !strcmp(dir,"LongLeftArrow");
    if (!r->read && !r->write) return false;
    Expr* boxes = arrow->data.function.args[0];
    Expr* expr = arrow->data.function.args[1];
    if (alias) return coordinate_rule(boxes,expr,alias,r);
    /* These two input patterns bind a course head before evaluation.
     * A literal Power[...] or Times[...] never uses this path. */
    if (named(boxes,"SuperscriptBox",2) &&
        expr->type == EXPR_FUNCTION && expr->data.function.head->type == EXPR_SYMBOL &&
        expr->data.function.arg_count == 1 && boxes->data.function.args[1]->type == EXPR_STRING &&
        same_slot(boxes->data.function.args[0],expr->data.function.args[0],"Blank")) {
        const char* s = boxes->data.function.args[1]->data.string;
        if (strlen(s) != 1 || !strchr("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ",s[0]))
            return false;
        r->token = s;
        r->head = expr->data.function.head->data.symbol.name;
        r->kind = NOTATION_SUPERSCRIPT;
        r->precedence = 6500;
        return true;
    }
    if (!named(boxes,"RowBox",1) || !head_is(boxes->data.function.args[0],SYM_List) ||
        expr->type != EXPR_FUNCTION || expr->data.function.head->type != EXPR_SYMBOL) return false;
    Expr* list = boxes->data.function.args[0];
    size_t n = list->data.function.arg_count, k = expr->data.function.arg_count;
    Expr** v = list->data.function.args;
    Expr** args = expr->data.function.args;
    if (n == 3 && v[0]->type == EXPR_STRING && !strcmp(v[0]->data.string,"[") &&
        v[2]->type == EXPR_STRING && !strcmp(v[2]->data.string,"]") &&
        named(v[1],"GridBox",1) && same_slot(v[1]->data.function.args[0],expr,"Blank")) {
        r->kind = NOTATION_GRID;
        r->token = "[";
        r->head = SYM_List;
        return true;
    }
    if (n == 3 && k == 2 && v[1]->type == EXPR_STRING &&
        (!strcmp(v[1]->data.string," ") || !strcmp(v[1]->data.string,".")) &&
        same_slot(v[0],args[0],"Blank") && same_slot(v[2],args[1],"Blank") &&
        !expr_eq(args[0],args[1])) {
        r->kind = NOTATION_NEIGHBOUR;
        r->precedence = v[1]->data.string[0] == '.' ? 5300 : 4500;
        r->token = v[1]->data.string;
        r->head = expr->data.function.head->data.symbol.name;
        return true;
    }
    if (!k || (n != 2 && n != 3) || v[0]->type != EXPR_STRING) return false;
    r->token = v[0]->data.string;
    r->head = expr->data.function.head->data.symbol.name;
    if (n == 3) {
        if (k != 1 || !same_slot(v[1],args[0],"BlankSequence") || v[2]->type != EXPR_STRING)
            return false;
        const char* close = v[2]->data.string;
        if (!strcmp(r->token,"<") && !strcmp(close,">")) r->kind = NOTATION_ANGLE;
        else if (!strcmp(r->token,"(") && !strcmp(close,")")) r->kind = NOTATION_PAREN;
        else return false;
        return true;
    }
    if (k > 2 || !same_slot(v[1],args[0],"Blank") ||
        (strcmp(r->token,"∇") && strcmp(r->token,"∇·") &&
         strcmp(r->token,"∇×") && strcmp(r->token,"∇²"))) return false;
    r->kind = NOTATION_PREFIX;
    r->precedence = 6200;
    if (k == 2) {
        if (!head_is(args[1],SYM_List) || !args[1]->data.function.arg_count) return false;
        for (size_t i = 0; i < args[1]->data.function.arg_count; i++)
            if (args[1]->data.function.args[i]->type != EXPR_SYMBOL) return false;
        r->variables = args[1];
    }
    return true;
}

static bool compile_infix(Expr** a, NotationRule* r) {
    if (a[0]->type != EXPR_STRING || a[1]->type != EXPR_SYMBOL) return false;
    const char* token = a[0]->data.string;
    r->operator_head = notation_operator(token,&r->precedence);
    if (!r->operator_head) return false;
    r->kind = NOTATION_INFIX;
    r->read = r->write = true;
    r->token = token;
    r->head = a[1]->data.symbol.name;
    return true;
}

static Expr* change_notation(Expr* call) {
    const char* name = call->data.function.head->data.symbol.name;
    bool remove = !strncmp(name,"Remove",6);
    bool infix = strstr(name,"Infix") != NULL;
    size_t n = call->data.function.arg_count;
    Expr** a = call->data.function.args;
    NotationRule rule = {0};
    if (!(infix ? n == 2 && compile_infix(a,&rule) : (n == 1 || n == 2) && compile_pair(a[0],n == 2 ? a[1] : NULL,&rule))) {
        mth_message(name,"syntax","Expected a supported literal box pattern and matching expression.");
        return expr_new_symbol(SYM_DollarFailed);
    }
    if (remove) {
        bool changed = false;
        NotationRule** link = &notation_rules;
        while (*link) {
            NotationRule* old = *link;
            if (old->head == rule.head && !strcmp(old->token,rule.token) &&
                expr_eq(old->variables,rule.variables)) {
                if (rule.read && old->read) { old->read = false; changed = true; }
                if (rule.write && old->write) { old->write = false; changed = true; }
                if (!old->read && !old->write) {
                    *link = old->next;
                    release_rule(old);
                    continue;
                }
            }
            link = &old->next;
        }
        if (!changed) {
            mth_message(name,"notdef","No matching declaration is in effect; nothing was removed.");
            return expr_new_symbol(SYM_DollarFailed);
        }
        eval_clock_bump();
        return expr_new_symbol(SYM_Null);
    }
    if (rule.kind == NOTATION_COORDINATE && rule.read) {
        SymbolDef* def = symtab_lookup(rule.token);
        if (def && (def->own_values || def->down_values || def->sub_values || def->builtin_func || def->attributes)) {
            mth_message(name,"conflict","The coordinate alias %s is already defined.",rule.token);
            return expr_new_symbol(SYM_DollarFailed);
        }
    }
    for (NotationRule* old = notation_rules; old; old = old->next) {
        bool same_input = !strcmp(rule.token,old->token) ||
            (rule.operator_head && old->operator_head && !strcmp(rule.operator_head,old->operator_head));
        bool overlap = !rule.variables || !old->variables || expr_eq(rule.variables,old->variables);
        if ((rule.read && old->read && same_input) ||
            (rule.write && old->write && rule.head == old->head && overlap)) {
            mth_message(name,"conflict","A declaration already uses this input or output pattern.");
            return expr_new_symbol(SYM_DollarFailed);
        }
    }
    NotationRule* r = mth_xmalloc(sizeof(*r));
    *r = rule;
    r->declaration = expr_copy(call);
    r->next = notation_rules;
    notation_rules = r;
    eval_clock_bump();
    return expr_new_symbol(SYM_Null);
}

/* A sign has direction and an endpoint convention. */
static int bound_sign(const char* h) {
    if (h == SYM_LessEqual) return 1;
    if (h == SYM_GreaterEqual) return -1;
    if (h == SYM_Less) return 2;
    if (h == SYM_Greater) return -2;
    return 0;
}

static bool range_symbol(Expr* e) {
    if (e->type != EXPR_SYMBOL) return false;
    const char* h = e->data.symbol.name;
    return h != SYM_Pi && h != SYM_E && h != SYM_I && h != SYM_True &&
           h != SYM_False && h != SYM_Null && h != SYM_Infinity &&
           h != SYM_ComplexInfinity && h != SYM_Indeterminate &&
           !(get_attributes(h) & ATTR_CONSTANT);
}

static bool range_variable(Expr* e) {
    if (range_symbol(e)) return true;
    if (e->type != EXPR_FUNCTION || !range_symbol(e->data.function.head)) return false;
    if (named(e,"Subscript",2)) return range_symbol(e->data.function.args[0]);
    return e->data.function.arg_count == 1 && e->data.function.args[0]->type == EXPR_INTEGER;
}

static void range_message(const char* h, Expr* e, int status) {
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    bool mixed = e->data.function.head->data.symbol.name == SYM_Inequality;
    int sign = bound_sign(e->data.function.head->data.symbol.name);
    if (mixed && n >= 2 && a[1]->type == EXPR_SYMBOL)
        sign = bound_sign(a[1]->data.symbol.name);
    Expr* var = NULL;
    if (sign && n >= 2) {
        var = a[mixed && n >= 3 ? 2 : 1];
        if (n == 2 && !range_variable(var)) var = a[0];
        if (named(var,"Times",2)) var = var->data.function.args[1];
    }
    char* x = var && range_variable(var) ? expr_to_string_outputform(var) : NULL;
    const char* v = x ? x : "x";
    if (status == -3) {
        char* lo = expr_to_string_outputform(a[sign > 0 ? 0 : n-1]);
        char* hi = expr_to_string_outputform(a[sign > 0 ? n-1 : 0]);
        mth_message(h,"range","Bounds are reversed. Write %s <= %s <= %s or use {%s, %s, %s} for descending bounds.",
                    hi,v,lo,v,lo,hi);
        free(lo);
        free(hi);
    } else if (status == -2) {
        mth_message(h,"range","Discrete ranges need closed bounds. Write a <= %s <= b or {%s, a, b, step}.",v,v);
    } else {
        mth_message(h,"range","A range needs a variable between two bounds. Write 0 <= %s <= 1 or {%s, 0, 1}.",v,v);
    }
    free(x);
}

/* Restrict comparisons to numeric literals. Evaluating a symbolic limit
 * here could run side effects twice or outside its iterator scope. */
static bool range_literal(Expr* e) {
    return expr_is_integer_like(e) || e->type == EXPR_REAL ||
           (named(e,"Rational",2) && expr_is_integer_like(e->data.function.args[0]) &&
            expr_is_integer_like(e->data.function.args[1]));
}

static bool infinite_bound(Expr* e, int direction) {
    if (e->type == EXPR_SYMBOL) return direction == 1 && e->data.symbol.name == SYM_Infinity;
    if (direction == -1 && named(e,"Times",2)) {
        Expr** a = e->data.function.args;
        return a[0]->type == EXPR_INTEGER && a[0]->data.integer == -1 &&
               infinite_bound(a[1],1);
    }
    if (!named(e,"DirectedInfinity",1)) return false;
    Expr* sign = e->data.function.args[0];
    return sign->type == EXPR_INTEGER && sign->data.integer == direction;
}

/* Zero leaves an ordinary argument alone. A malformed comparison must
 * be diagnosed before a value of the bound variable can evaluate it. */
static int read_bounds(Expr* e, bool discrete, bool series, Expr** range) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char* h = e->data.function.head->data.symbol.name;
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    int l = bound_sign(h), r = l;
    if (h == SYM_And || h == SYM_Or) return -1;
    if (h == SYM_Inequality) {
        if (n != 5 || a[1]->type != EXPR_SYMBOL || a[3]->type != EXPR_SYMBOL) return -1;
        l = bound_sign(a[1]->data.symbol.name);
        r = bound_sign(a[3]->data.symbol.name);
        if (l*r <= 0) return -1;
    } else if (!l) return 0;
    else if (n != 3) return -1;
    if (!range_variable(a[n/2])) return -1;
    /* A strict endpoint excludes no term at either infinite end. */
    if (discrete) {
        int dir = l > 0 ? 1 : -1;
        if ((abs(l) == 2 && !(series && infinite_bound(a[0],-dir))) ||
            (abs(r) == 2 && !(series && infinite_bound(a[n-1],dir)))) return -2;
    }
    Expr* lo = a[l > 0 ? 0 : n-1];
    Expr* hi = a[l > 0 ? n-1 : 0];
    if (range_literal(lo) && range_literal(hi)) {
        bool ok;
        if (list_numeric_cmp(lo,hi,&ok) > 0 && ok) return -3;
    }
    Expr* items[] = {expr_copy(a[n/2]), expr_copy(lo), expr_copy(hi)};
    *range = expr_new_function(expr_new_symbol(SYM_List),items,3);
    return 1;
}

/* Only iterator slots on opted-in heads participate. Never descend into
 * a body, a control list, an equation or an option value. */
Expr* notation_ranges(Expr* call, const char* h, bool display) {
    bool solver = h == SYM_DSolve || !strcmp(h,"NDSolve");
    bool series = h == SYM_Sum || h == SYM_Product;
    bool discrete = h == SYM_Table || h == SYM_Do || series;
    size_t first = solver ? 2 : 1, end = call->data.function.arg_count;
    if (solver || h == SYM_Plot || !strcmp(h,"PolarPlot")) {
        if (end > first+1) end = first+1;
    } else if (h == SYM_Plot3D || h == SYM_ParametricPlot || h == SYM_ParametricPlot3D ||
               h == SYM_ContourPlot || h == SYM_DensityPlot || h == SYM_VectorPlot ||
               h == SYM_StreamPlot || !strcmp(h,"RegionPlot")) {
        if (end > first+2) end = first+2;
    } else if (!discrete && h != SYM_Integrate && h != SYM_NIntegrate &&
               h != SYM_Animate && h != SYM_Manipulate) return NULL;

    Expr* rewritten = NULL;
    for (size_t i=first; i<end; i++) {
        Expr* a = call->data.function.args[i];
        if (named(a,"Rule",2) || named(a,"RuleDelayed",2)) break;
        Expr* range = NULL;
        int status = read_bounds(a,discrete,series,&range);
        if (status < 0) {
            expr_free(rewritten);
            if (display) return NULL;
            range_message(h,a,status);
            return expr_new_symbol(SYM_DollarFailed);
        }
        if (!status) continue;
        if (!rewritten) rewritten = expr_unshare(expr_copy(call));
        expr_free(rewritten->data.function.args[i]);
        rewritten->data.function.args[i] = range;
        expr_invalidate_hash(rewritten);
    }
    return rewritten;
}

void notation_init(void) {
    static const char* names[] = {"Notation","RemoveNotation","InfixNotation","RemoveInfixNotation"};
    static const char* docs[] = {
        "Notation[boxes ⟺ expr] declares a literal RowBox pattern and its expression.\n"
        "Use ⟹ for input only or ⟸ for output only. Example: Notation[RowBox[{\"<\",a__,\">\"}] ⟺ v[a__]].",
        "RemoveNotation[boxes ⟺ expr] removes the indicated directions of a declaration.",
        "InfixNotation[token, head] reads a named infix character as head[a,b] and prints it between a and b.",
        "RemoveInfixNotation[token, head] restores the original named infix character."
    };
    notation_clear();
    /* A parse can be abandoned by the stack guard (General::stack resumes the
     * innermost recovery frame) or a TimeConstrained unwind: either restores
     * the reading switch through the registry instead of leaving it on. */
    tc_register_unwind_counter(&g_notation_reading);
    for (size_t i = 0; i < sizeof names/sizeof names[0]; i++) {
        symtab_add_builtin(names[i],change_notation);
        symtab_set_docstring(names[i],docs[i]);
        set_attributes(names[i],ATTR_HOLDALLCOMPLETE | ATTR_PROTECTED);
    }
}
