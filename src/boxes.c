/* Box trees are ordinary expressions. Walk borrowed source nodes and return
 * owned trees. MakeBoxes always walks held input. */
#include "notation.h"
#include "boxes.h"
#include "eval.h"
#include "attr.h"
#include "hash_digest.h"
#include "ndarray.h"
#include "numberform.h"
#include "common.h"
#include "context.h"
#include "checked_alloc.h"
#include "sym_intern.h"
#include "arithmetic.h"
#include "message.h"
#include "print.h"
#include "stack_guard.h"
#include "sym_names.h"
#include "symtab.h"
#include "eval.h"
#include "utf8.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct {
    const char* form;
    bool traditional;
    bool evaluated;
    unsigned rewrites;
    bool held;
    bool evaluate_display;
    const NumberFormCtx* numbers;
} Layout;

typedef struct {
    const char* head;
    int precedence;
    size_t side; /* SIZE_MAX for a unary sign. */
} Parent;

static Expr* walk(Layout* l, Expr* e, const Parent* parent);
static Expr* operand(Layout* l, Expr* e, const char* head, int prec, size_t side) {
    Parent parent = {head, prec, side};
    return walk(l, e, &parent);
}


static bool integer(Expr* e, int64_t n) {
    return e->type == EXPR_INTEGER && e->data.integer == n;
}

/* The expression constructor adopts children and copies the pointer array. */
static Expr* node(const char* head, Expr** a, size_t n) {
    return expr_new_function(expr_new_symbol(head), a, n);
}
#define BOX(h, ...) node(h, (Expr*[]){__VA_ARGS__}, sizeof((Expr*[]){__VA_ARGS__})/sizeof(Expr*))
#define ROW(...) BOX(SYM_RowBox, BOX(SYM_List, __VA_ARGS__))

static Expr* text(const char* s) { return expr_new_string(s); }

static Expr* glyph(const char* name) {
    char b[5];
    long cp = u8_named_char(name, strlen(name));
    if (cp < 0) return text(name);
    return expr_new_string_n(b, u8_encode((uint32_t)cp, b));
}

static Expr* row(Expr** v, size_t n) {
    Expr* r = n == 1 ? v[0] : BOX(SYM_RowBox, node(SYM_List, v, n));
    free(v);
    return r;
}

static Expr* group(Expr* inside) {
    return ROW(text("("), inside, text(")"));
}

static Expr* commas(Layout* l, Expr** a, size_t n) {
    if (!n) return text("");
    Expr** v = mth_xmalloc((2*n-1) * sizeof(*v));
    for (size_t i = 0; i < n; i++) {
        if (i) v[2*i-1] = text(",");
        v[2*i] = walk(l, a[i], 0);
    }
    return row(v, 2*n-1);
}

static Expr* delimit(Layout* l, Expr* left, Expr** a, size_t n, Expr* right) {
    if (!n) return ROW(left, right);
    return ROW(left, commas(l, a, n), right);
}

/* InputForm supplies round-trip digits. Boxes use decimal exponents
 * outside [-5,5] and put a precision mark before any exponent. */
static Expr* machine_box(Expr* e) {
    char* input = expr_to_string_inputform_display(e);
    const char* p = input;
    bool negative = *p == '-';
    if (negative) p++;
    char digits[64], buf[96];
    int n = 0, point = -1;
    for (; *p && *p != '*'; p++) {
        if (*p == '.') point = n;
        else if (*p >= '0' && *p <= '9' && n < 63) digits[n++] = *p;
        else { free(input); return text("Indeterminate"); }
    }
    int power = (point < 0 ? n : point) - 1 + (*p ? atoi(p+2) : 0);
    free(input);
    int start = 0;
    while (start+1 < n && digits[start] == '0') { start++; power--; }
    while (n > start+1 && digits[n-1] == '0') n--;
    if (digits[start] == '0') power = 0;
    char* out = buf;
    bool scientific = power < -5 || power >= 6;
    int before = scientific ? 1 : power+1;
    if (before <= 0) *out++ = '0';
    for (int i = 0; i < before; i++)
        *out++ = start+i < n ? digits[start+i] : '0';
    *out++ = '.';
    for (int i = before; i < n-start; i++)
        *out++ = i < 0 ? '0' : digits[start+i];
    *out++ = 96;
    if (scientific) snprintf(out,sizeof(buf)-(size_t)(out-buf),"*^%d",power);
    else *out = 0;
    return negative ? ROW(text("-"),text(buf)) : text(buf);
}

static Expr* atom(Expr* e) {
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        if (s == SYM_Reals || s == SYM_Integers || s == SYM_Complexes ||
            s == SYM_Rationals || s == SYM_Primes)
            return BOX(SYM_TemplateBox,node(SYM_List,NULL,0),text(s));
        if (s == SYM_Pi) return glyph("Pi");
        if (s == SYM_E) return glyph("ExponentialE");
        if (s == SYM_I) return glyph("ImaginaryI");
        if (s == SYM_Infinity) return glyph("Infinity");
    }
    if (e->type == EXPR_REAL) return machine_box(e);
    char* s = print_box_atom(e);
    Expr* result;
    if (*s == '-' && e->type != EXPR_SYMBOL)
        result = ROW(text("-"), text(s+1));
    else result = text(s);
    free(s);
    return result;
}

static bool pure_imaginary(Expr* e) {
    return head_is(e,SYM_Complex) && e->data.function.arg_count == 2 &&
           integer(e->data.function.args[0],0);
}

/* Sort a separate pointer array. Ordering is display-only and must
 * never reorder the arguments of a held expression. */
static const char* traditional_name(Expr* h);

static bool imag_factor(Expr* e) {
    if (pure_imaginary(e)) return true;
    if (head_is(e,SYM_Times)) {
        MTH_STACK_CHECK();
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (imag_factor(e->data.function.args[i])) return true;
    }
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_I;
}

static Expr* monomial(Expr* e) {
    MTH_STACK_CHECK();
    if (head_is(e,SYM_Times) && e->data.function.arg_count > 1) {
        size_t n = e->data.function.arg_count;
        for (size_t i = 0; i+1 < n; i++)
            if (!expr_is_numeric_like(e->data.function.args[i])) return e;
        return monomial(e->data.function.args[n-1]);
    }
    return e;
}

static bool negative_term(Expr* e) {
    MTH_STACK_CHECK();
    if (head_is(e,SYM_Times) && e->data.function.arg_count)
        return negative_term(e->data.function.args[0]);
    Expr* positive = NULL;
    if (!print_extract_negative(e,&positive)) return false;
    expr_free(positive);
    return true;
}

static const U8CharInfo* named_infix(const char* h);
static int function_order(Expr* x, Expr* y, bool sum);

/* TraditionalForm orders monomials by variable, then descending exponent.
 * Calls with mathematical notation participate through the variable in
 * their arguments. Programming constructs retain an opaque sort key. */
static bool mathematical_head(const char* h, size_t n) {
    if (h == SYM_Function) return n == 2;
    if (h == SYM_Gamma || h == SYM_Beta || h == SYM_C || h == SYM_UnitStep || h == SYM_Zeta ||
        h == SYM_FresnelS || !strcmp(h,"SinIntegral") || !strcmp(h,"EllipticE") ||
        !strcmp(h,"BesselJ") || !strcmp(h,"ChebyshevT") || !strcmp(h,"LegendreP") ||
        !strcmp(h,"PolyLog") || !strcmp(h,"DiracDelta") || !strcmp(h,"HeavisideTheta") ||
        (n == 1 && !strncmp(h,"Arc",3))) return true;
    if (!strcmp(h,"ForAll") || !strcmp(h,"Exists")) return n == 2;
    if (h == SYM_Integrate || h == SYM_Limit || h == SYM_Dt || (h == SYM_D && n == 2) ||
        h == SYM_Binomial || h == SYM_Norm || h == SYM_Inverse || h == SYM_Det ||
        h == SYM_Floor || h == SYM_Ceiling) return true;
    if (h == SYM_Less || h == SYM_Greater) return false;
    if (h == SYM_Plus || h == SYM_Times || h == SYM_Divide || h == SYM_Power ||
        h == SYM_NonCommutativeMultiply || h == SYM_Dot || h == SYM_Part ||
        h == SYM_Repeated || h == SYM_RepeatedNull || h == SYM_RightComposition ||
        h == SYM_Increment || h == SYM_Decrement || h == SYM_PreIncrement ||
        h == SYM_PreDecrement || h == SYM_Not || h == SYM_And || h == SYM_Or ||
        h == SYM_Equal || h == SYM_Unequal || h == SYM_LessEqual || h == SYM_GreaterEqual ||
        h == SYM_Rule || h == SYM_RuleDelayed || h == SYM_TwoWayRule) return true;
    if (named_infix(h)) return true;
    long cp = u8_named_char(h,strlen(h));
    const U8CharInfo* ci = cp < 0 ? NULL : u8_char_class((uint32_t)cp);
    if (ci && (ci->cls == U8C_POSTFIX || !strcmp(h,"InvisiblePrefixScriptBase"))) return true;
    return ci && ci->cls == U8C_PREFIX && (h == SYM_CubeRoot || h == SYM_Sqrt ||
           !strcmp(h,"Del") || !strcmp(h,"Square") || !strcmp(h,"CapitalDifferentialD") ||
           !strcmp(h,"DifferentialD") || !strcmp(h,"ProbabilityPr") || !strcmp(h,"ExpectationE"));
}

static Expr* term_variable(Expr* e) {
    MTH_STACK_CHECK();
    if (e->type == EXPR_SYMBOL) return e;
    if (e->type != EXPR_FUNCTION) return NULL;
    Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (head_is(h,SYM_Inactive) || head_is(e,SYM_Max) || head_is(e,SYM_Min)) return NULL;
    if (head_is(e,SYM_Abs)) return h;
    if (head_is(e,SYM_D) && n == 2 && head_is(e->data.function.args[1],SYM_List) &&
        e->data.function.args[1]->data.function.arg_count == 1) return NULL;
    if ((head_is(e,SYM_Sum) || head_is(e,SYM_Product)) && n == 2) {
        Expr* body = e->data.function.args[0];
        if (e->data.function.args[1]->type == EXPR_SYMBOL) return term_variable(body);
        if (body->type == EXPR_FUNCTION && body->data.function.head->type == EXPR_SYMBOL) {
            const char* name = body->data.function.head->data.symbol.name;
            if (strcmp(context_home(name,symtab_lookup(name)),"System`")) return body->data.function.head;
        }
    }
    if (h->type == EXPR_SYMBOL && !traditional_name(h) &&
        !(h->data.symbol.name[0] >= 'a' && h->data.symbol.name[0] <= 'z') &&
        !mathematical_head(h->data.symbol.name,n)) return NULL;
    Expr* first = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* v = term_variable(e->data.function.args[i]);
        if (v && (!first || expr_compare(v,first) < 0)) first = v;
    }
    return first;
}

/* In TraditionalForm these wrappers sort like the visible token.
 * A formatted number is a quoted string, unlike a bare numeric token. */
static Expr* visible_term(Expr* e) {
    if (e->type != EXPR_FUNCTION || !e->data.function.arg_count) return e;
    Expr* first = e->data.function.args[0];
    if (head_is(e,intern_symbol("Interpretation"))) return first;
    if (head_is(e,intern_symbol("RawBoxes")) && first->type == EXPR_STRING &&
        !(first->data.string[0] >= '0' && first->data.string[0] <= '9')) return first;
    if ((head_is(e,SYM_NumberForm) || head_is(e,intern_symbol("PaddedForm")) ||
         head_is(e,intern_symbol("Tooltip"))) && first->type == EXPR_SYMBOL) return first;
    return e;
}

static bool display_term(Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    return !strcmp(h,"Overscript") || !strcmp(h,"Underscript") || !strcmp(h,"Underoverscript") ||
           !strcmp(h,"OverVector") || !strcmp(h,"OverHat") || !strcmp(h,"OverDot") ||
           !strcmp(h,"SuperStar") || !strcmp(h,"Quantity") ||
           h == SYM_Style || h == SYM_Row || !strcmp(h,"Grid") || !strcmp(h,"Column") ||
           !strcmp(h,"Invisible") || !strcmp(h,"Superscript") ||
           !strcmp(h,"MatrixForm") || !strcmp(h,"TableForm") ||
           !strcmp(h,"RawBoxes") || (!strcmp(h,"DisplayForm") &&
             e->data.function.arg_count && lb_is_box(e->data.function.args[0]));
}

static int term_order(const void* lhs, const void* rhs) {
    Expr* a = *(Expr* const*)lhs;
    Expr* b = *(Expr* const*)rhs;
    bool ia = imag_factor(a), ib = imag_factor(b);
    if (ia != ib) return ia ? 1 : -1;
    a = visible_term(monomial(a));
    b = visible_term(monomial(b));
    if (a->type == EXPR_STRING && b->type == EXPR_SYMBOL)
        return strcmp(a->data.string,b->data.symbol.name);
    if (b->type == EXPR_STRING && a->type == EXPR_SYMBOL)
        return strcmp(a->data.symbol.name,b->data.string);
    bool na = expr_is_numeric_like(a) || head_is(a,SYM_C);
    bool nb = expr_is_numeric_like(b) || head_is(b,SYM_C);
    if (na != nb) return na ? 1 : -1;
    if (na) return expr_compare(b,a);
    if (display_term(a) != display_term(b)) return display_term(a) ? 1 : -1;
    bool ap = head_is(a,SYM_Power) && a->data.function.arg_count == 2;
    bool bp = head_is(b,SYM_Power) && b->data.function.arg_count == 2;
    Expr* x = ap ? a->data.function.args[0] : a;
    Expr* y = bp ? b->data.function.args[0] : b;
    Expr* vx = term_variable(x);
    Expr* vy = term_variable(y);
    if (!vx || !vy) {
        if (vx != vy) return vx ? 1 : -1;
    } else {
        int cmp = expr_compare(vx,vy);
        if (cmp) return cmp;
    }
    bool fx = x->type == EXPR_FUNCTION && traditional_name(x->data.function.head);
    bool fy = y->type == EXPR_FUNCTION && traditional_name(y->data.function.head);
    if (fx != fy) return fx ? 1 : -1;
    if (x->type != y->type && (x->type == EXPR_SYMBOL || y->type == EXPR_SYMBOL))
        return x->type == EXPR_SYMBOL ? 1 : -1;
    int cmp = function_order(x,y,true);
    if (cmp) return cmp;
    if (ap != bp) return ap ? -1 : 1;
    return expr_compare(b,a);
}

/* A styled numeric coefficient still precedes variables. A held fraction
 * can contain a product and an inverse even before evaluation. */
static bool numeric_content(Expr* e) {
    MTH_STACK_CHECK();
    if (expr_is_numeric_like(e)) return true;
    if (head_is(e,SYM_Style) && e->data.function.arg_count)
        return numeric_content(e->data.function.args[0]);
    if (!head_is(e,SYM_Times) && !head_is(e,SYM_Power) && !head_is(e,SYM_Divide)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!numeric_content(e->data.function.args[i])) return false;
    return e->data.function.arg_count != 0;
}

static bool numeric_factor(Expr* e) {
    if (head_is(e,SYM_Style)) return numeric_content(e);
    if (expr_is_numeric_like(e) || imag_factor(e)) return true;
    if (!head_is(e,SYM_Plus) || !e->data.function.arg_count) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* term = e->data.function.args[i];
        if (!expr_is_numeric_like(term) && !imag_factor(term)) return false;
    }
    return true;
}

static bool placeholder(Expr* e) {
    return head_is(e,SYM_Blank) || head_is(e,SYM_BlankSequence) ||
           head_is(e,SYM_BlankNullSequence) || head_is(e,SYM_Slot) || head_is(e,SYM_SlotSequence);
}

/* A power with a sum or product in its exponent follows simple powers
 * and coefficients, as in x^k Binomial[n,k] y^(n-k). */
static bool compound_exponent(Expr* e) {
    if (!head_is(e,SYM_Power) || e->data.function.arg_count != 2) return false;
    Expr* exp = e->data.function.args[1];
    return head_is(exp,SYM_Plus) || (head_is(exp,SYM_Times) &&
           !(exp->data.function.arg_count == 2 && integer(exp->data.function.args[0],-1)));
}

static int factor_order(const void* lhs, const void* rhs) {
    Expr* a = *(Expr* const*)lhs;
    Expr* b = *(Expr* const*)rhs;
    bool na = numeric_factor(a);
    bool nb = numeric_factor(b);
    if (na != nb) return na ? -1 : 1;
    if (compound_exponent(a) != compound_exponent(b)) return compound_exponent(a) ? 1 : -1;
    if (head_is(a,SYM_D) != head_is(b,SYM_D)) return head_is(a,SYM_D) ? 1 : -1;
    if (placeholder(a) != placeholder(b)) return placeholder(a) ? -1 : 1;
    bool sa = head_is(monomial(a),SYM_Plus), sb = head_is(monomial(b),SYM_Plus);
    if (sa != sb) return sa ? 1 : -1;
    if (head_is(a,SYM_Times) != head_is(b,SYM_Times))
        return head_is(a,SYM_Times) ? 1 : -1;
    return function_order(a,b,false);
}

/* A symbolic power participates through its variables. A coefficient
 * such as a[n] also contributes the function symbol a. Numeric powers
 * retain the ordinary product order. */
static int series_key(Expr* e, Expr** var) {
    *var = NULL;
    if (e->type != EXPR_FUNCTION || numeric_factor(e) || placeholder(e) || head_is(e,SYM_Exp))
        return 0;
    if (compound_exponent(e)) return 3;
    if (head_is(e,SYM_Power)) {
        *var = term_variable(e);
    } else if (e->data.function.arg_count == 1) {
        Expr* name = e->data.function.head;
        *var = term_variable(e);
        if (name->type == EXPR_SYMBOL) {
            const char* h = name->data.symbol.name;
            if (strcmp(context_home(h,symtab_lookup(h)),"System`") &&
                (!*var || expr_compare(name,*var) < 0)) *var = name;
        }
    }
    return *var ? 1 : 2;
}

static bool symbolic_power(Expr* e) {
    return head_is(e,SYM_Power) && e->data.function.arg_count == 2 &&
           e->data.function.args[1]->type == EXPR_SYMBOL;
}

static int series_order(const void* lhs, const void* rhs) {
    Expr* a = *(Expr* const*)lhs;
    Expr* b = *(Expr* const*)rhs;
    Expr *x, *y;
    int ka = series_key(a,&x), kb = series_key(b,&y);
    if (ka != kb) return ka < kb ? -1 : 1;
    if (x && y) {
        int cmp = expr_compare(x,y);
        if (cmp) return cmp;
        if (symbolic_power(a) != symbolic_power(b)) return symbolic_power(a) ? 1 : -1;
    }
    return factor_order(lhs,rhs);
}

static Expr* derivative_base(Expr* h, Expr** order);

/* In products of composed functions a derivative adds a level, just
 * like a nested argument. Thus f[x[t]] precedes x'[t], but g'[x]
 * precedes f'[g[x]]. Use one comparison for the whole product. */
static int nested_order(const void* lhs, const void* rhs) {
    Expr* x = *(Expr* const*)lhs;
    Expr* y = *(Expr* const*)rhs;
    if (x->type == EXPR_FUNCTION && y->type == EXPR_FUNCTION &&
        x->data.function.arg_count == 1 && y->data.function.arg_count == 1) {
        Expr *dx = NULL, *dy = NULL;
        Expr* a = derivative_base(x->data.function.head,&dx);
        Expr* b = derivative_base(y->data.function.head,&dy);
        int kx = (x->data.function.args[0]->type == EXPR_FUNCTION) + (dx != NULL);
        int ky = (y->data.function.args[0]->type == EXPR_FUNCTION) + (dy != NULL);
        if (kx != ky) return kx < ky ? -1 : 1;
        if (kx) {
            int cmp = expr_compare(a,b);
            if (cmp) return cmp;
        }
    }
    return factor_order(lhs,rhs);
}

static void sort_factors(Expr** factors, size_t n) {
    if (n < 2) return;
    bool nested = false;
    for (size_t i = 0; i < n; i++) {
        Expr* term = factors[i];
        if (symbolic_power(term)) {
            qsort(factors,n,sizeof(*factors),series_order);
            return;
        }
        if (term->type == EXPR_FUNCTION && term->data.function.arg_count == 1 &&
            term->data.function.args[0]->type == EXPR_FUNCTION) nested = true;
    }
    qsort(factors,n,sizeof(*factors),nested ? nested_order : factor_order);
}

static Expr* sum(Layout* l, Expr** a, size_t n, int prec) {
    if (n == 1) return ROW(text("+"), operand(l,a[0],SYM_Plus,prec,SIZE_MAX));
    Expr** v = mth_xmalloc((2*n-1)*sizeof(*v));
    Expr* first = NULL;
    if (l->traditional && print_extract_negative(a[0],&first)) {
        Expr* part = walk(l,first,0);
        v[0] = ROW(text("-"),head_is(part,SYM_RowBox) ? part : ROW(part));
    } else v[0] = operand(l, a[0], SYM_Plus, prec, 0);
    if (first) expr_free(first);
    for (size_t i = 1; i < n; i++) {
        Expr* pos = NULL;
        bool minus = print_extract_negative(a[i], &pos);
        /* A negative coefficient can itself be a held product. Subtract
         * its positive part before choosing the width of a fraction. */
        if (!minus && head_is(a[i],SYM_Times) && a[i]->data.function.arg_count > 1) {
            Expr* leading = NULL;
            Expr* c = a[i]->data.function.args[0];
            if (pure_imaginary(c) && print_extract_negative(c->data.function.args[1],&leading))
                leading = BOX(SYM_Complex,expr_new_integer(0),leading);
            if (leading || print_extract_negative(c, &leading)) {
                pos = expr_unshare(expr_copy(a[i]));
                expr_free(pos->data.function.args[0]);
                pos->data.function.args[0] = leading;
                minus = true;
            }
        }
        v[2*i-1] = text(minus ? "-" : "+");
        v[2*i] = operand(l, minus ? pos : a[i], SYM_Plus, prec, i);
        if (minus && l->traditional && n > 2 && head_is(v[2*i],SYM_SuperscriptBox))
            v[2*i] = ROW(v[2*i]);
        if (minus) expr_free(pos);
    }
    return row(v, 2*n-1);
}

static Expr* reciprocal_base(Expr* e) {
    if (head_is(e,SYM_Power) && e->data.function.arg_count == 2 &&
        integer(e->data.function.args[1],-1)) return e->data.function.args[0];
    return NULL;
}

/* Recognize held Times[a,Power[b,-1]] and evaluated Rational[a,b]. */
static Expr* quotient_denominator(Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return NULL;
    Expr* rhs = e->data.function.args[1];
    if (head_is(e,SYM_Rational) || head_is(e,SYM_Divide)) return rhs;
    return head_is(e,SYM_Times) ? reciprocal_base(rhs) : NULL;
}

static Expr* root_index(Expr* e) {
    Expr* den = quotient_denominator(e);
    return den && integer(e->data.function.args[0],1) ? den : NULL;
}

/* Traditional function names whose argument is shown in parentheses. */
static const struct { const char* head; const char* name; } names[] = {
        {"Sin","sin"},{"Cos","cos"},{"Tan","tan"},{"Cot","cot"},{"Sec","sec"},{"Csc","csc"},
        {"Sinh","sinh"},{"Cosh","cosh"},{"Tanh","tanh"},{"Coth","coth"},
        {"Log","log"},{"Exp","exp"},{"Erf","erf"},{"Erfc","erfc"},{"Max","max"},{"Min","min"}
    };

static size_t function_rank(Expr* h) {
    size_t n = sizeof names / sizeof names[0];
    if (h->type == EXPR_SYMBOL)
        for (size_t i = 0; i < n; i++)
            if (!strcmp(h->data.symbol.name,names[i].head)) return i;
    return n;
}

/* In sums group derivatives with their function, highest order first.
 * Products retain the ordinary order of the factors. */
static Expr* derivative_base(Expr* h, Expr** order) {
    if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1 &&
        head_is(h->data.function.head,SYM_Derivative) &&
        h->data.function.head->data.function.arg_count == 1) {
        *order = h->data.function.head->data.function.args[0];
        return h->data.function.args[0];
    }
    return h;
}

static int function_order(Expr* x, Expr* y, bool sum) {
    if (x->type == EXPR_FUNCTION && y->type == EXPR_FUNCTION &&
        x->data.function.arg_count == 1 && y->data.function.arg_count == 1) {
        Expr* ax = x->data.function.args[0];
        Expr* ay = y->data.function.args[0];
        bool fx = ax->type == EXPR_FUNCTION, fy = ay->type == EXPR_FUNCTION;
        if (fx != fy) return fx ? 1 : -1;
        int cmp = expr_compare(ax,ay);
        if (cmp) return cmp;
        Expr* hx = x->data.function.head;
        Expr* hy = y->data.function.head;
        Expr *dx = NULL, *dy = NULL;
        if (sum) {
            hx = derivative_base(hx,&dx);
            hy = derivative_base(hy,&dy);
        }
        size_t rx = function_rank(hx), ry = function_rank(hy);
        if (rx != ry) return rx < ry ? -1 : 1;
        if (dx || dy) {
            cmp = expr_compare(hx,hy);
            if (cmp) return cmp;
            if (!dx || !dy) return dx ? -1 : 1;
            return expr_compare(dy,dx);
        }
    }
    return expr_compare(x,y);
}

const char* box_traditional_head(const char* spelling) {
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
        if (!strcmp(spelling,names[i].name)) return names[i].head;
    return NULL;
}

static const char* traditional_name(Expr* h) {
    if (h->type != EXPR_SYMBOL) return NULL;
    const char* name = h->data.symbol.name;
    for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
        if (!strcmp(name,names[i].head)) return names[i].name;
    return NULL;
}

static Expr* power(Layout* l, Expr* base, Expr* exp, int prec) {
    Expr* index = root_index(exp);
    if (index && integer(index, 2)) return BOX(SYM_SqrtBox, walk(l, base, 0));
    if (index && l->traditional && index->type == EXPR_INTEGER && index->data.integer > 2)
        return BOX(SYM_RadicalBox, walk(l, base, 0), walk(l, index, 0));
    Expr* den = quotient_denominator(exp);
    Expr* num = den ? exp->data.function.args[0] : NULL;
    if (den && integer(den,2) && integer(num,-1))
        return BOX(SYM_FractionBox,text("1"),BOX(SYM_SqrtBox,walk(l,base,0)));
    Expr* pos = NULL;
    if ((!den || l->evaluated) && expr_is_numeric_like(exp) && print_extract_negative(exp, &pos)) {
        Expr* divisor = integer(pos, 1) ? walk(l, base, 0) : power(l, base, pos, prec);
        expr_free(pos);
        return BOX(SYM_FractionBox, text("1"), divisor);
    }
    if (head_is(exp,SYM_Times) && exp->data.function.arg_count == 2) {
        Expr* coefficient = exp->data.function.args[0];
        Expr* term = exp->data.function.args[1];
        if (head_is(coefficient,SYM_Rational) && coefficient->data.function.arg_count == 2 &&
            term->type != EXPR_FUNCTION) {
            Expr** args = coefficient->data.function.args;
            if (integer(args[0],1) || integer(args[0],-1)) {
                Expr* top = walk(l,term,0);
                if (integer(args[0],-1)) top = ROW(text("-"),top);
                return BOX(SYM_SuperscriptBox,operand(l,base,SYM_Power,prec,0),
                           ROW(top,text("/"),walk(l,args[1],0)));
            }
        }
    }
    /* Simple fractions in a superscript use a slash. */
    Expr* sup = den && !head_is(exp,SYM_Divide) && num->type != EXPR_FUNCTION && den->type != EXPR_FUNCTION
        ? ROW(walk(l,num,0),text("/"),walk(l,den,0)) : walk(l,exp,0);
    const char* fn = l->traditional && base->type == EXPR_FUNCTION
        ? traditional_name(base->data.function.head) : NULL;
    if (l->traditional && head_is(base,SYM_Log) && base->data.function.arg_count == 2) {
        Expr** args = base->data.function.args;
        return ROW(BOX(SYM_SubsuperscriptBox,text("log"),walk(l,args[0],0),sup),
                   text("("),walk(l,args[1],0),text(")"));
    }
    if (fn && strcmp(fn,"erf") && strcmp(fn,"erfc") && base->data.function.arg_count == 1)
        return ROW(BOX(SYM_SuperscriptBox, text(fn), sup), text("("),
                   walk(l, base->data.function.args[0], 0), text(")"));
    if (head_is(base, SYM_Subscript) && base->data.function.arg_count == 2) {
        Expr** a = base->data.function.args;
        return BOX(SYM_SubsuperscriptBox, walk(l, a[0], 0), walk(l, a[1], 0), sup);
    }
    return BOX(SYM_SuperscriptBox, operand(l, base, SYM_Power, prec, 0), sup);
}

/* Split products before layout: a horizontal bar groups either side and
 * absorbs numeric denominators. Keep a held negative factor distinct from
 * a leading minus on an evaluated product. */
typedef struct {
    Expr** v;
    size_t n, cap;
    Expr* last;
} Factors;

static void append_factor(Factors* f, Expr* value) {
    if (f->n == f->cap) {
        f->cap = f->cap ? 2*f->cap : 4;
        f->v = mth_xrealloc(f->v, f->cap*sizeof(*f->v));
    }
    f->v[f->n++] = value;
}

/* A nested product contributes at most one factor on each side. In
 * (a/b/c)/d the denominator is (b c) d, not a flat list of three. */
static void append_product(Factors* to, Factors* part) {
    if (!part->n) return;
    append_factor(to,part->n == 1 ? part->v[0] : node(SYM_Times,part->v,part->n));
    free(part->v);
}

static void collect_factors(Expr* f, Factors* num, Factors* den) {
    MTH_STACK_CHECK();
    if (head_is(f,SYM_Times) && f->data.function.arg_count > 1) {
        Factors top = {0}, bottom = {0};
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            Expr* child = f->data.function.args[i];
            Expr* divisor = reciprocal_base(child);
            if (divisor && integer(divisor,1)) continue;
            collect_factors(child,&top,&bottom);
        }
        append_product(num,&top);
        append_product(den,&bottom);
        return;
    }
    if (pure_imaginary(f) && head_is(f->data.function.args[1],SYM_Rational) &&
        is_rational_like(f->data.function.args[1])) {
        collect_factors(f->data.function.args[1],num,den);
        append_factor(num,expr_new_symbol(SYM_I));
        return;
    }
    if (head_is(f,SYM_Rational) && is_rational_like(f)) {
        collect_factors(f->data.function.args[0],num,den);
        append_factor(den,expr_copy(f->data.function.args[1]));
        return;
    }
    if (head_is(f,SYM_Power) && f->data.function.arg_count == 2) {
        Expr** a = f->data.function.args;
        Expr* pos = NULL;
        if (!integer(a[0],1) && expr_is_numeric_like(a[1]) && print_extract_negative(a[1],&pos)) {
            if (integer(pos,1)) {
                expr_free(pos);
                append_factor(den,expr_copy(a[0]));
            } else append_factor(den,BOX(SYM_Power,expr_copy(a[0]),pos));
            return;
        }
    }
    if (!integer(f,1)) append_factor(num,expr_copy(f));
}

static int open_precedence(Layout* l, Expr* e);

static Expr* factor_row(Layout* l, Factors* factors, int prec, bool minus) {
    size_t n = factors->n;
    if (!n) {
        free(factors->v);
        if (!l->numbers) return text("1");
        Expr* one = expr_new_integer(1);
        Expr* result = walk(l,one,NULL);
        expr_free(one);
        return result;
    }
    Expr** v = mth_xmalloc((2*n-1)*sizeof(*v));
    for (size_t i = 0; i < n; i++) {
        if (i) v[2*i-1] = text(" ");
        Expr* f = factors->v[i];
        bool isolated = (n == 1 && !minus) || (!i && (pure_imaginary(f) || (l->traditional && imag_factor(f))));
        size_t side = i + (minus && !i);
        /* Sorting for display does not change which factor was last. */
        if (!isolated && factors->last && open_precedence(l,f)) side = expr_eq(f,factors->last);
        if (minus && n == 1) side = SIZE_MAX;
        v[2*i] = isolated ? walk(l,f,0) : operand(l,f,SYM_Times,prec,side);
        if (!i && minus) v[0] = ROW(text("-"),v[0]);
        expr_free(f);
    }
    free(factors->v);
    return row(v,2*n-1);
}

static bool scripted(Expr* f) {
    return head_is(f,SYM_Subscript) || head_is(f,intern_symbol("Superscript"));
}

/* A numeric coefficient stays beside a long numerator. Short sums and
 * single calls fit above the bar. Powers and roots group their arguments. */
static bool wide_factor(Expr* f) {
    MTH_STACK_CHECK();
    if (f->type != EXPR_FUNCTION) return false;
    Expr** a = f->data.function.args;
    size_t n = f->data.function.arg_count;
    if (head_is(f,SYM_Plus)) {
        if (n != 2 || a[0]->type == EXPR_FUNCTION) return true;
        Expr* second = a[1];
        if (head_is(second,SYM_Times) && second->data.function.arg_count == 2 &&
            integer(second->data.function.args[0],-1)) second = second->data.function.args[1];
        return second->type == EXPR_FUNCTION;
    }
    if (head_is(f,SYM_Power) && n == 2) {
        if (root_index(a[1])) return head_is(a[0],SYM_Plus) && a[0]->data.function.arg_count > 2;
        return head_is(a[0], SYM_Plus) || head_is(a[0], SYM_Times) || wide_factor(a[0]);
    }
    if (head_is(f,SYM_Times) || head_is(f,SYM_Sqrt) || scripted(f))
        return false;
    return n > 1 || (n == 1 && a[0]->type == EXPR_FUNCTION);
}

static Expr* product(Layout* l, Expr* e, int prec) {
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    Factors num = {0}, den = {0};
    if (head_is(e,SYM_Rational)) collect_factors(e,&num,&den);
    else for (size_t i = 0; i < n; i++) collect_factors(a[i],&num,&den);
    if (den.n && num.n == 1 && head_is(num.v[0],SYM_Times)) {
        Expr* top = num.v[0];
        num.n = 0;
        for (size_t i = 0; i < top->data.function.arg_count; i++)
            append_factor(&num,expr_copy(top->data.function.args[i]));
        expr_free(top);
    }
    if (!den.n && num.n < 2) {
        for (size_t i = 0; i < num.n; i++) expr_free(num.v[i]);
        num.n = 0;
        if (!l->evaluated && n == 2 && integer(a[0],-1) && head_is(a[1],SYM_Times)) {
            free(num.v);
            return ROW(text("-"),operand(l,a[1],SYM_Times,prec,1));
        }
        /* Keep explicit ones if dropping them would erase the Times head. */
        size_t nonunit = 0;
        for (size_t i = 0; i < n; i++) nonunit += !integer(a[i],1);
        for (size_t i = 0; i < n; i++)
            if (nonunit < 2 || !integer(a[i],1)) append_factor(&num,expr_copy(a[i]));
    }
    Expr* top = NULL;
    Expr* bottom = NULL;
    bool neg_top = num.n && !head_is(num.v[0],SYM_Times) && print_extract_negative(num.v[0],&top);
    bool neg_bottom = den.n == 1 && print_extract_negative(den.v[0],&bottom);
    bool minus = neg_top != neg_bottom;
    if (neg_top && neg_bottom) {
        expr_free(top);
        expr_free(bottom);
    } else if (neg_bottom) {
        expr_free(den.v[0]);
        den.v[0] = bottom;
    } else if (neg_top) {
        expr_free(num.v[0]);
        num.v[0] = top;
        if (integer(top,1) && num.n > 1) {
            expr_free(top);
            num.n--;
            memmove(num.v,num.v+1,num.n*sizeof(*num.v));
        }
    }
    /* Only small integer denominators split off as coefficients. */
    if (den.n == 1 && den.v[0]->type == EXPR_INTEGER &&
        den.v[0]->data.integer > 0 && den.v[0]->data.integer < 999 && num.n) {
        size_t start = expr_is_integer_like(num.v[0]) ? 1 : 0;
        size_t count = num.n - start;
        bool wide = count > 3;
        for (size_t i = start; i < num.n; i++) {
            Expr* f = num.v[i];
            if (l->traditional && head_is(f,SYM_Det) && f->data.function.arg_count == 1) continue;
            wide |= wide_factor(f) || (minus && (head_is(f,SYM_Plus) || head_is(f,SYM_Times)));
            if (count >= 2 && f->type == EXPR_FUNCTION &&
                !scripted(f) && !(count == 2 && head_is(f,SYM_Power) && f->data.function.arg_count == 2 &&
                    !head_is(f->data.function.args[1],SYM_Times)))
                wide = true;
        }
        if (wide) {
            Expr* numerator = text("1");
            if (num.n > 1 && expr_is_integer_like(num.v[0])) {
                expr_free(numerator);
                numerator = walk(l,num.v[0],0);
                expr_free(num.v[0]);
                num.n--;
                memmove(num.v,num.v+1,num.n*sizeof(*num.v));
            }
            Expr* coeff = BOX(SYM_FractionBox,numerator,factor_row(l,&den,prec,false));
            Expr** v = mth_xmalloc((2*num.n+1)*sizeof(*v));
            v[0] = minus ? ROW(text("-"),coeff) : coeff;
            for (size_t i = 0; i < num.n; i++) {
                v[2*i+1] = text(" ");
                v[2*i+2] = operand(l,num.v[i],SYM_Times,prec,i+1);
                expr_free(num.v[i]);
            }
            free(num.v);
            return row(v,2*num.n+1);
        }
    }
    if (den.n && !minus && num.n && head_is(num.v[0],SYM_Times)) {
        Expr* pos = NULL;
        if (print_extract_negative(num.v[0],&pos)) {
            expr_free(num.v[0]);
            num.v[0] = pos;
            minus = true;
        }
    }
    if (num.n) num.last = expr_copy(num.v[num.n-1]);
    if (l->traditional && !l->held) {
        sort_factors(num.v,num.n);
        sort_factors(den.v,den.n);
    }
    top = factor_row(l,&num,prec,minus && !den.n);
    expr_free(num.last);
    if (!den.n) return top;
    Expr* fraction = BOX(SYM_FractionBox,top,factor_row(l,&den,prec,false));
    return minus ? ROW(text("-"),fraction) : fraction;
}

/* Display spelling only. The ordinary printer and parser own precedence
 * and associativity. A leading backslash denotes a named character. */
typedef struct {
    const char** head;
    const char* standard;
    const char* traditional;
    bool binary;
} BoxOperator;

static const BoxOperator operators[] = {
    {&SYM_Dot, ".", NULL, false},
    {&SYM_StringExpression, "~~", NULL, false},
    {&SYM_Composition, "@*", NULL, false}, {&SYM_RightComposition, "/*", NULL, false},
    {&SYM_TwoWayRule, "\\TwoWayRule", NULL, true},
#if UP_VALUES
    {&SYM_UpSet, "^=", NULL, true}, {&SYM_UpSetDelayed, "^:=", NULL, true},
#endif
    {&SYM_Less, "<", NULL, false}, {&SYM_Greater, ">", NULL, false},
    {&SYM_Equal, "\\Equal", "\\LongEqual", false},
    {&SYM_Unequal, "\\NotEqual", NULL, false},
    {&SYM_LessEqual, "\\LessEqual", NULL, false},
    {&SYM_GreaterEqual, "\\GreaterEqual", NULL, false},
    {&SYM_Rule, "\\Rule", NULL, true}, {&SYM_RuleDelayed, "\\RuleDelayed", NULL, true},
    {&SYM_And, "&&", "\\And", false}, {&SYM_Or, "||", "\\Or", false},
    {&SYM_Alternatives, "|", NULL, false}, {&SYM_Condition, "/;", NULL, true},
    {&SYM_Set, "=", NULL, true}, {&SYM_SetDelayed, ":=", NULL, true},
    {&SYM_CompoundExpression, ";", NULL, false},
    {&SYM_Apply, "@@", NULL, true}, {&SYM_Map, "/@", NULL, true},
    {&SYM_MapAll, "//@", NULL, true}, {&SYM_ReplaceAll, "/.", NULL, true},
    {&SYM_ReplaceRepeated, "//.", NULL, true}, {&SYM_StringJoin, "<>", NULL, false},
    {&SYM_AddTo, "+=", NULL, true}, {&SYM_SubtractFrom, "-=", NULL, true},
    {&SYM_TimesBy, "*=", NULL, true}, {&SYM_DivideBy, "/=", NULL, true},
    {&SYM_NonCommutativeMultiply, "**", NULL, false}, {&SYM_PatternTest, "?", NULL, true},
    {&SYM_Span, ";;", NULL, false}, {&SYM_SameQ, "===", NULL, false},
    {&SYM_UnsameQ, "=!=", NULL, false}
};

/* Resolve named operators against the lexer table. A letter or alias
 * with the same spelling as a function is not an operator. */
static const U8CharInfo* named_infix(const char* h) {
    if (!h || !*h || *h < 'A' || *h > 'Z' || !strcmp(h,"RoundImplies")) return NULL;
    long cp = u8_named_char(h,strlen(h));
    if (cp < 0) return NULL;
    const U8CharInfo* ci = u8_char_class((uint32_t)cp);
    return ci && ci->cls == U8C_INFIX && ci->head && !strcmp(h,ci->head) ? ci : NULL;
}

bool box_named_flat(const char* h) {
    const U8CharInfo* ci = named_infix(h);
    return ci && ci->assoc == U8A_FLAT;
}

static const struct { const char** head; const char* token; bool prefix; } unary[] = {
    {&SYM_PreIncrement,"++",true}, {&SYM_PreDecrement,"--",true},
    {&SYM_Increment,"++",false}, {&SYM_Decrement,"--",false},
    {&SYM_Factorial,"!",false}, {&SYM_Factorial2,"!!",false},
    {&SYM_Unset,"=.",false}, {&SYM_Repeated,"..",false},
    {&SYM_RepeatedNull,"...",false}, {&SYM_Function,"&",false}
};

const char* box_unary_head(const char* token, bool prefix) {
    for (size_t i = 0; i < sizeof unary / sizeof unary[0]; i++)
        if (unary[i].prefix == prefix && !strcmp(token,unary[i].token)) return *unary[i].head;
    return NULL;
}

bool box_has_infix(const char* h) {
    if (h == SYM_Plus || h == SYM_Times || h == SYM_Power || h == SYM_Divide ||
        !strcmp(h,"ApplyTo") || named_infix(h)) return true;
    for (size_t i = 0; i < sizeof operators / sizeof operators[0]; i++)
        if (h == *operators[i].head) return true;
    return false;
}

static Expr* op_token(Layout* l, const char* h, size_t count) {
    for (size_t i = 0; i < sizeof operators / sizeof operators[0]; i++) {
        const BoxOperator* op = &operators[i];
        if (h != *op->head || (op->binary && count != 2)) continue;
        const char* s = l->traditional && op->traditional ? op->traditional : op->standard;
        return *s == '\\' ? glyph(s+1) : text(s);
    }
    if (count == 2 && !strcmp(h,"ApplyTo")) return text("//=");
    const U8CharInfo* ci = named_infix(h);
    if (h != SYM_Function && ci && (count == 2 || ci->assoc == U8A_FLAT)) return glyph(h);
    return NULL;
}

static Expr* pattern_box(Expr* e) {
    const char* prefix = "";
    if (head_is(e, SYM_Pattern) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL) {
        prefix = e->data.function.args[0]->data.symbol.name;
        e = e->data.function.args[1];
    }
    const char* blank = head_is(e,SYM_Blank) ? "_" : head_is(e,SYM_BlankSequence) ? "__" :
                        head_is(e,SYM_BlankNullSequence) ? "___" : NULL;
    if (!blank || e->data.function.arg_count > 1) return NULL;
    const char* suffix = "";
    if (e->data.function.arg_count) {
        if (e->data.function.args[0]->type != EXPR_SYMBOL) return NULL;
        suffix = e->data.function.args[0]->data.symbol.name;
    }
    size_t size = strlen(prefix)+strlen(blank)+strlen(suffix)+1;
    char* s = malloc(size);
    if (!s) return NULL;
    snprintf(s,size,"%s%s%s",prefix,blank,suffix);
    return expr_new_string_adopt(s);
}

static Expr* inequality(Layout* l, Expr** a, size_t n, int prec) {
    if (n < 3 || !(n%2)) return NULL;
    Expr** v = mth_xmalloc(n*sizeof(*v));
    for (size_t i = 0; i < n; i++) {
        if (!(i%2)) v[i] = operand(l, a[i], SYM_Inequality, prec, i);
        else if (a[i]->type != EXPR_SYMBOL || !(v[i] = op_token(l,a[i]->data.symbol.name,2))) {
            while (i) expr_free(v[--i]);
            free(v);
            return NULL;
        }
    }
    return row(v,n);
}

static Expr* derivative(Layout* l, Expr* head, Expr* f) {
    Expr** orders = head->data.function.args;
    size_t n = head->data.function.arg_count;
    Expr* mark;
    if (n == 1 && (integer(orders[0], 1) || integer(orders[0], 2)))
        mark = integer(orders[0], 1) ? glyph("Prime") : text("\u2032\u2032");
    else mark = BOX(SYM_TagBox, group(commas(l, orders, n)), expr_new_symbol(SYM_Derivative));
    const char* fn = l->traditional ? traditional_name(f) : NULL;
    return BOX(SYM_SuperscriptBox, fn ? text(fn) : operand(l,f,SYM_Derivative,print_expr_precedence(head),0), mark,
               BOX(SYM_Rule, expr_new_symbol(SYM_MultilineFunction), expr_new_symbol(SYM_None)));
}

static bool square_brackets(Expr* name) {
    if (name->type != EXPR_SYMBOL)
        return head_is(name,SYM_Style) || head_is(name,intern_symbol("AngleBracket")) ||
               ((head_is(name,intern_symbol("ForAll")) || head_is(name,intern_symbol("Exists"))) &&
                name->data.function.arg_count == 1);
    const char* h = name->data.symbol.name;
    /* Ordinary system calls use brackets regardless of Hold or Flat.
     * User functions and conventional mathematical notation use parentheses. */
    if (!strcmp(h,"Superscript") || !strcmp(h,"Invisible")) return true;
    if (strcmp(context_home(h,symtab_lookup(h)),"System`") || traditional_name(name)) return false;
    /* Invisible script bases are typesetting characters, not system calls. */
    if (!strcmp(h,"InvisiblePrefixScriptBase") || !strcmp(h,"InvisiblePostfixScriptBase")) return false;
    static const char* const math[] = {
        "AiryAi","AiryBi","Arg","Conjugate","CosIntegral","CoshIntegral","Csch",
        "Degree","E","Erf","Erfc","Erfi","ExpIntegralEi","FractionalPart","GCD",
        "Gudermannian","Haversine","I","Im","Infinity","LCM","LogGamma","LogIntegral",
        "Max","Min","O","Pi","Re","Residue","Sech","Sign","SinIntegral","Sinc","SinhIntegral"
    };
    for (size_t i = 0; i < sizeof math / sizeof math[0]; i++)
        if (!strcmp(h,math[i])) return false;
    return true;
}

static bool decorated_name(Expr* name, Expr* fn) {
    if (head_is(name,intern_symbol("RawBoxes")) || head_is(name,intern_symbol("Interpretation"))) {
        Expr* token = visible_term(name);
        return token->type == EXPR_SYMBOL || token->type == EXPR_STRING;
    }
    return head_is(name,SYM_NumberForm) ||
           head_is(name,intern_symbol("PaddedForm")) || head_is(name,intern_symbol("DisplayForm")) ||
           (head_is(name,SYM_Style) && head_is(fn,intern_symbol("StyleBox"))) ||
           head_is(fn,SYM_OverscriptBox) || head_is(fn,intern_symbol("UnderscriptBox")) ||
           head_is(fn,intern_symbol("UnderoverscriptBox")) || head_is(name,intern_symbol("SuperStar"));
}

static Expr* call(Layout* l, Expr* name, Expr** a, size_t n, int prec) {
    Expr* fn = operand(l, name, NULL, prec, 0);
    if (l->traditional && decorated_name(name,fn))
        return n ? ROW(fn,text("("),commas(l,a,n),text(")")) : ROW(fn,text("("),text(")"));
    if (l->traditional && !head_is(name, SYM_Derivative) && !square_brackets(name)) {
        if (name->type == EXPR_FUNCTION &&
            (!head_is(name->data.function.head, SYM_Derivative) ||
             (name->data.function.arg_count && name->data.function.args[0]->type == EXPR_FUNCTION)))
            return ROW(fn, glyph("InvisibleApplication"), delimit(l,text("("),a,n,text(")")));
        const char* display = traditional_name(name);
        if (display && (n == 1 || name->data.symbol.name == SYM_Max || name->data.symbol.name == SYM_Min)) {
            expr_free(fn);
            fn = text(display);
        }
        if (!n) return ROW(fn, text("("), text(")"));
        return ROW(fn, text("("), commas(l, a, n), text(")"));
    }
    if (!n) return ROW(fn, text("["), text("]"));
    return ROW(fn, text("["), commas(l, a, n), text("]"));
}

static Expr* option(const char* name, Expr* value) {
    return BOX(SYM_Rule,expr_new_symbol(name),value);
}

static Expr* boxed_list(Layout* l, Expr** a, size_t n) {
    Expr** items = n ? mth_xmalloc(n*sizeof(*items)) : NULL;
    for (size_t i = 0; i < n; i++) items[i] = walk(l,a[i],0);
    Expr* result = node(SYM_List,items,n);
    free(items);
    return result;
}

/* Common option lookup. Grid and Column emit options in table order.
 * The display wrappers retain the original rules in their tags. */
enum GridSetting {
    G_ALIGN, G_BACKGROUND, G_DIVIDERS, G_FRAME, G_SIZE, G_STYLE, G_SPACING,
    G_COUNT, T_HEADINGS = G_COUNT, T_DIRECTION, T_COUNT
};
static const struct {
    const char* name;
    const char* box_name;
    bool both;
    const char* table_name;
} grid_options[T_COUNT] = {
    {"Alignment",  "GridBoxAlignment",  false, "TableAlignments"},
    {"Background", "GridBoxBackground", false, NULL},
    {"Dividers",   "GridBoxDividers",   true,  NULL},
    {"Frame",      "GridBoxFrame",      true,  NULL},
    {"ItemSize",   "GridBoxItemSize",   false, NULL},
    {"ItemStyle",  "GridBoxItemStyle",  true,  NULL},
    {"Spacings",   "GridBoxSpacings",   false, "TableSpacing"},
    {NULL, NULL, false, "TableHeadings"},
    {NULL, NULL, false, "TableDirections"}
};

static bool symbol_named(Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && !strcmp(e->data.symbol.name,name);
}

static bool list_size(Expr* e, size_t n) {
    return head_is(e,SYM_List) && e->data.function.arg_count == n;
}

static bool layout_settings(Expr** args, size_t count, Expr** settings, bool display, bool column) {
    for (size_t i = 1; i < count; i++) {
        Expr* rule = args[i];
        if (!head_is(rule,SYM_Rule) || rule->data.function.arg_count != 2) {
            if (!column || i != 1) return false;
            settings[G_ALIGN] = rule;
            continue;
        }
        int k = 0;
        for (; k < (display ? T_COUNT : G_COUNT); k++) {
            const char* name = display ? grid_options[k].table_name : grid_options[k].name;
            if (name && symbol_named(rule->data.function.args[0],name)) {
                if (!settings[k]) settings[k] = rule->data.function.args[1];
                break;
            }
        }
        if (display && k == T_COUNT) return false;
    }
    return true;
}

static Expr* grid_item(Layout* l, Expr* x) {
    if (symbol_named(x,"SpanFromLeft") || symbol_named(x,"SpanFromAbove") ||
        symbol_named(x,"SpanFromBoth")) return glyph(x->data.symbol.name);
    return walk(l,x,0);
}

/* Keep the raw list structure. Walking the whole list in TraditionalForm
 * would introduce a second pair of matrix delimiters. */
typedef enum { RECTANGLE, TRANSPOSED, AS_COLUMN, PAD_GRID, PAD_TABLE } GridShape;

typedef enum { MATRIX_OUTER, MATRIX_NESTED, MATRIX_BARE } MatrixLevel;
static Expr* matrix(Layout* l, Expr** a, size_t n, bool table, bool vector, MatrixLevel level, Expr** settings);

static Expr* grid_cells(Layout* l, Expr** a, size_t n, GridShape shape, bool table) {
    size_t cols = 0;
    if (shape != AS_COLUMN) {
        for (size_t i = 0; i < n; i++) {
            bool list = head_is(a[i],SYM_List);
            if (!list && shape != PAD_TABLE) return NULL;
            size_t width = list ? a[i]->data.function.arg_count : 1;
            if ((shape == RECTANGLE || shape == TRANSPOSED) && i && width != cols) return NULL;
            if (width > cols) cols = width;
        }
        if (!cols) return NULL;
    }
    size_t height = shape == TRANSPOSED ? cols : n;
    size_t width = shape == TRANSPOSED ? n : cols;
    Expr** rows = mth_xmalloc(height*sizeof(*rows));
    for (size_t i = 0; i < height; i++) {
        if (shape == AS_COLUMN) rows[i] = BOX(SYM_List,grid_item(l,a[i]));
        else {
            Expr** cells = mth_xmalloc(width*sizeof(*cells));
            for (size_t j = 0; j < width; j++) {
                Expr* row = a[shape == TRANSPOSED ? j : i];
                size_t col = shape == TRANSPOSED ? i : j;
                bool list = head_is(row,SYM_List);
                if (col >= (list ? row->data.function.arg_count : 1)) {
                    cells[j] = text(shape == PAD_TABLE ? "\"\"" : "");
                    continue;
                }
                Expr* x = list ? row->data.function.args[col] : row;
                Expr* cell = NULL;
                if ((shape == RECTANGLE || shape == TRANSPOSED) &&
                    head_is(x,SYM_List) && x->data.function.arg_count) {
                    Expr** sub = x->data.function.args;
                    size_t len = x->data.function.arg_count;
                    cell = matrix(l,sub,len,table,false,MATRIX_NESTED,NULL);
                    if (!cell) cell = matrix(l,sub,len,table,true,MATRIX_NESTED,NULL);
                }
                cells[j] = cell ? cell : grid_item(l,x);
            }
            rows[i] = node(SYM_List,cells,width);
            free(cells);
        }
    }
    Expr* result = node(SYM_List,rows,height);
    free(rows);
    return result;
}

static bool is_automatic(Expr* e) {
    return e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Automatic;
}

static Expr* grid_axis(const char* axis, const char* value) {
    return BOX(SYM_Rule,text(axis),BOX(SYM_List,BOX(SYM_List,expr_new_symbol(value))));
}

static Expr* label_box(Layout* l, Expr* labels, size_t i) {
    if (is_automatic(labels)) {
        Expr* index = expr_new_integer((int64_t)i+1);
        Expr* result = atom(index);
        expr_free(index);
        return result;
    }
    if (i < labels->data.function.arg_count)
        return BOX(SYM_TagBox,walk(l,labels->data.function.args[i],0),expr_new_symbol(SYM_HoldForm));
    Expr* blank = BOX("StyleBox",text("\"\uF3A0\""),option("ShowStringCharacters",expr_new_symbol(SYM_False)));
    return BOX(SYM_TagBox,blank,BOX(SYM_Function,BOX("StyleForm",BOX(SYM_Slot,expr_new_integer(1)),
        option("ShowStringCharacters",expr_new_symbol(SYM_False)))));
}

static Expr* heading_divider(const char* axis, bool labels, bool vector) {
    if (!labels) return grid_axis(axis,SYM_False);
    Expr* lines = vector
        ? BOX(SYM_List,expr_new_symbol(SYM_False),BOX(SYM_List,expr_new_symbol(SYM_True)),expr_new_symbol(SYM_False))
        : BOX(SYM_List,expr_new_symbol(SYM_False),expr_new_symbol(SYM_True),
              BOX(SYM_List,expr_new_symbol(SYM_False)),expr_new_symbol(SYM_False));
    return BOX(SYM_Rule,text(axis),lines);
}

/* Headings occupy display cells only. A headed grid records the axes so
 * the reader can discard labels without interpreting them as data. */
static Expr* add_headings(Layout* l, Expr* rows, Expr* left, Expr* top) {
    size_t n = rows->data.function.arg_count;
    size_t cols = rows->data.function.args[0]->data.function.arg_count;
    size_t width = cols+(left != NULL);
    Expr** v = mth_xmalloc((n+1)*sizeof(*v));
    Expr** cells = mth_xmalloc(width*sizeof(*cells));
    if (top) {
        if (left) cells[0] = BOX("StyleBox",glyph("Null"),option("ShowStringCharacters",expr_new_symbol(SYM_False)));
        for (size_t j = 0; j < cols; j++) cells[j+(left != NULL)] = label_box(l,top,j);
        v[0] = node(SYM_List,cells,width);
    }
    for (size_t i = 0; i < n; i++) {
        Expr* r = rows->data.function.args[i];
        if (left) cells[0] = label_box(l,left,i);
        for (size_t j = 0; j < cols; j++) cells[j+(left != NULL)] = expr_copy(r->data.function.args[j]);
        v[i+(top != NULL)] = node(SYM_List,cells,width);
    }
    Expr* result = node(SYM_List,v,n+(top != NULL));
    expr_free(rows);
    free(cells);
    free(v);
    return result;
}

static Expr* axis_labels(Expr* headings, size_t index) {
    if (!headings) return NULL;
    if (is_automatic(headings)) return headings;
    if (!head_is(headings,SYM_List) || index >= headings->data.function.arg_count) return NULL;
    Expr* value = headings->data.function.args[index];
    return is_automatic(value) || head_is(value,SYM_List) ? value : NULL;
}

static Expr* matrix(Layout* l, Expr** a, size_t n, bool table, bool vector, MatrixLevel level, Expr** settings) {
    MTH_STACK_CHECK();
    if (!n) return NULL;
    Expr* headings = settings ? settings[T_HEADINGS] : NULL;
    Expr* dir = settings ? settings[T_DIRECTION] : NULL;
    if (dir && head_is(dir,SYM_List) && dir->data.function.arg_count) dir = dir->data.function.args[0];
    bool flip = symbol_named(dir,"Row");
    GridShape shape = vector ? AS_COLUMN : (flip ? TRANSPOSED : RECTANGLE);
    Expr* rows = vector && flip ? BOX(SYM_List,boxed_list(l,a,n)) : grid_cells(l,a,n,shape,table);
    if (!rows) return NULL;
    Expr* left = axis_labels(headings,flip ? 1 : 0);
    Expr* top = vector && !flip ? NULL : axis_labels(headings,flip ? 0 : 1);
    if (left || top) rows = add_headings(l,rows,left,top);
    bool numeric = vector && !flip;
    for (size_t i = 0; numeric && i < n; i++) numeric = expr_is_numeric_like(a[i]);
    const char* align = table || (vector && flip) ? "Left" : "Center";
    const char* baseline = "Baseline";
    Expr* spacing[2] = {NULL,NULL};
    if (settings) {
        Expr* spec = settings[G_ALIGN];
        bool pair = spec && list_size(spec,2);
        Expr* x = pair ? spec->data.function.args[flip] : spec;
        Expr* y = pair ? spec->data.function.args[!flip] : spec;
        if (symbol_named(x,"Left") || symbol_named(x,"Right") || symbol_named(x,"Center"))
            align = x->data.symbol.name;
        if (symbol_named(y,"Top") || symbol_named(y,"Bottom") || (pair && symbol_named(y,"Center")))
            baseline = y->data.symbol.name;
        spec = settings[G_SPACING];
        for (size_t i = 0; i < 2; i++) {
            Expr* value = spec && list_size(spec,2) ? spec->data.function.args[i] : (i ? NULL : spec);
            if (value && expr_is_numeric_like(value)) spacing[i] = value;
        }
    }
    Expr* v[7];
    size_t k = 0;
    v[k++] = rows;
    if (numeric) v[k++] = option("ColumnAlignments",expr_new_symbol(align));
    if (!vector || !flip)
        v[k++] = option("RowSpacings",spacing[flip] ? expr_copy(spacing[flip]) :
            (table && level == MATRIX_NESTED && !flip ? expr_new_real(0.5) : expr_new_integer(table && flip ? 3 : 1)));
    if (!vector || flip) {
        v[k++] = option("ColumnSpacings",spacing[!flip] ? expr_copy(spacing[!flip]) :
                        expr_new_integer(table && !flip ? 3 : 1));
        v[k++] = option("RowAlignments",expr_new_symbol(baseline));
    }
    if (!numeric) v[k++] = option("ColumnAlignments",expr_new_symbol(align));
    if (left || top)
        v[k++] = option("GridBoxDividers",BOX(SYM_List,heading_divider("Columns",left != NULL,vector),
                                             heading_divider("Rows",top != NULL,vector)));
    if ((vector && !flip) || left || top) v[k++] = option("ColumnAlignments",expr_new_symbol("Left"));
    Expr* grid = node(SYM_GridBox,v,k);
    if (vector && flip) grid = BOX(SYM_TagBox,grid,expr_new_symbol(SYM_Row));
    else if (vector) grid = BOX(SYM_TagBox,grid,expr_new_symbol(left ? "OutputFormsDump`HeadedColumn" : "Column"));
    else if (left || top) grid = BOX(SYM_TagBox,grid,BOX(SYM_List,
        expr_new_symbol(left ? "OutputFormsDump`HeadedRows" : SYM_None),
        expr_new_symbol(top ? "OutputFormsDump`HeadedColumns" : SYM_None)));
    if (table || level == MATRIX_BARE) return grid;
    return ROW(text("("),glyph("NoBreak"),grid,glyph("NoBreak"),text(")"));
}

static Expr* display_form(Layout* l, const char* h, Expr** args, size_t count) {
    Expr* settings[T_COUNT] = {0};
    if (!layout_settings(args,count,settings,true,false)) return NULL;
    Expr* list = args[0];
    bool array = head_is(list,SYM_List);
    Expr** a = array ? list->data.function.args : NULL;
    size_t n = array ? list->data.function.arg_count : 0;
    bool vector = true;
    for (size_t i = 0; i < n; i++)
        if (head_is(a[i],SYM_List)) { vector = false; break; }
    bool table = !strcmp(h,"TableForm");
    Expr* body = matrix(l,a,n,table,vector,MATRIX_OUTER,settings);
    if (!body && n && !vector) {
        if (!table) body = matrix(l,a,n,false,true,MATRIX_OUTER,settings);
        else {
            Expr* rows = grid_cells(l,a,n,PAD_TABLE,true);
            if (rows) {
                /* Empty string padding would lose the original row lengths. */
                Expr* grid = BOX(SYM_GridBox,rows,
                    option("RowAlignments",expr_new_symbol("Baseline")),
                    option("ColumnAlignments",expr_new_symbol("Left")),
                    option("RowSpacings",expr_new_integer(1)),
                    option("ColumnSpacings",expr_new_integer(3)));
                return BOX("InterpretationBox",grid,BOX(h,expr_copy(list)));
            }
        }
    }
    if (!body) body = walk(l,list,0);
    Expr* var = expr_new_symbol("BoxForm`e$");
    Expr** v = mth_xmalloc(count*sizeof(*v));
    v[0] = expr_copy(var);
    for (size_t i = 1; i < count; i++) v[i] = expr_copy(args[i]);
    Expr* wrapper = node(h,v,count);
    free(v);
    return BOX(SYM_TagBox,body,BOX(SYM_Function,var,wrapper));
}

static Expr* axis_value(enum GridSetting k, Expr* v) {
    if (head_is(v,SYM_List)) return expr_copy(v);
    if (k == G_DIVIDERS || k == G_FRAME) {
        if (symbol_named(v,"All")) return BOX(SYM_List,BOX(SYM_List,expr_new_symbol(SYM_True)));
        if (symbol_named(v,"Center"))
            return BOX(SYM_List,expr_new_symbol(SYM_False),BOX(SYM_List,expr_new_symbol(SYM_True)),
                       expr_new_symbol(SYM_False));
        if (symbol_named(v,"True"))
            return BOX(SYM_List,expr_new_symbol(SYM_True),node(SYM_List,NULL,0),expr_new_symbol(SYM_True));
        if (k == G_FRAME && (symbol_named(v,"None") || symbol_named(v,"False"))) return expr_copy(v);
    }
    if (k == G_SIZE && symbol_named(v,"Full")) return BOX(SYM_List,BOX(SYM_List,expr_new_symbol("All")));
    return BOX(SYM_List,BOX(SYM_List,expr_copy(v)));
}

static Expr* grid_setting(enum GridSetting k, Expr* spec, bool column) {
    if (k == G_FRAME && (symbol_named(spec,"True") || is_automatic(spec))) {
        Expr* span = BOX(SYM_List,expr_new_integer(1),expr_new_integer(-1));
        Expr* corners = BOX(SYM_List,span,expr_copy(span));
        return BOX(SYM_List,BOX(SYM_Rule,text("ColumnsIndexed"),
            BOX(SYM_List,BOX(SYM_Rule,corners,expr_copy(spec)))));
    }
    Expr* x = spec;
    Expr* y = NULL;
    if (k == G_ALIGN && list_size(spec,1)) {
        x = spec->data.function.args[0];
    } else if (list_size(spec,2)) {
        x = spec->data.function.args[0];
        y = spec->data.function.args[1];
    } else if (column && k == G_SPACING) {
        x = NULL;
        y = spec;
    } else if (grid_options[k].both ||
               (k == G_SIZE && (is_automatic(spec) || symbol_named(spec,"Full")))) y = spec;
    Expr* c = x ? BOX(SYM_Rule,text("Columns"),axis_value(k,x)) : grid_axis("Columns","Automatic");
    if (!y || symbol_named(y,"Inherited")) return BOX(SYM_List,c);
    return BOX(SYM_List,c,BOX(SYM_Rule,text("Rows"),axis_value(k,y)));
}

static Expr* grid_layout(Layout* l, Expr** args, size_t count, bool column) {
    Expr* settings[G_COUNT] = {0};
    if (!layout_settings(args,count,settings,false,column)) return NULL;
    Expr* list = args[0];
    size_t n = list->data.function.arg_count;
    Expr* rows = n ? grid_cells(l,list->data.function.args,n,column ? AS_COLUMN : PAD_GRID,false)
                   : BOX(SYM_List,BOX(SYM_List,text("")));
    if (!rows) return NULL;
    Expr** v = mth_xmalloc((count+G_COUNT+2)*sizeof(*v));
    size_t len = 0;
    v[len++] = rows;
    for (int k = 0; k < G_COUNT; k++) {
        if (k == G_BACKGROUND && !column) v[len++] = option("AutoDelete",expr_new_symbol(SYM_False));
        if (k == G_DIVIDERS && column) v[len++] = option("DefaultBaseStyle",text("Column"));
        Expr* value = NULL;
        if (settings[k]) value = grid_setting(k,settings[k],column);
        else if (k == G_ALIGN && column) value = BOX(SYM_List,grid_axis("Columns","Left"));
        else if (k == G_SIZE) value = BOX(SYM_List,grid_axis("Columns","Automatic"),grid_axis("Rows","Automatic"));
        if (value) v[len++] = option(grid_options[k].box_name,value);
    }
    /* Pass through unrecognized rules rather than discarding the grid. */
    for (size_t i = 1; i < count; i++) {
        Expr* rule = args[i];
        if (!head_is(rule,SYM_Rule) || rule->data.function.arg_count != 2) continue;
        int k = 0;
        while (k < G_COUNT && !symbol_named(rule->data.function.args[0],grid_options[k].name)) k++;
        if (k == G_COUNT) v[len++] = expr_copy(rule);
    }
    const char* tag = column ? "Column" : "Grid";
    Expr* result = BOX(SYM_TagBox,node(SYM_GridBox,v,len),text(tag));
    free(v);
    return n ? result : BOX("InterpretationBox",result,BOX(tag,expr_copy(list)));
}

static Expr* read_axis(enum GridSetting k, Expr* x) {
    if (list_size(x,1) && list_size(x->data.function.args[0],1)) {
        Expr* value = x->data.function.args[0]->data.function.args[0];
        if (k == G_DIVIDERS || k == G_FRAME) {
            if (symbol_named(value,"True")) return expr_new_symbol("All");
            return expr_copy(x);
        }
        if (k == G_SIZE && symbol_named(value,"All")) return expr_new_symbol("Full");
        return expr_copy(value);
    }
    if ((k == G_DIVIDERS || k == G_FRAME) && list_size(x,3)) {
        Expr** a = x->data.function.args;
        if (symbol_named(a[0],"False") && symbol_named(a[2],"False") &&
            list_size(a[1],1) && symbol_named(a[1]->data.function.args[0],"True"))
            return expr_new_symbol("Center");
        if (symbol_named(a[0],"True") && symbol_named(a[2],"True") && list_size(a[1],0))
            return expr_new_symbol(SYM_True);
    }
    return expr_copy(x);
}

static Expr* read_setting(enum GridSetting k, Expr* spec) {
    if (!head_is(spec,SYM_List)) return NULL;
    Expr *x = NULL, *y = NULL;
    for (size_t i = 0; i < spec->data.function.arg_count; i++) {
        Expr* rule = spec->data.function.args[i];
        if (!head_is(rule,SYM_Rule) || rule->data.function.arg_count != 2) return NULL;
        Expr** a = rule->data.function.args;
        if (a[0]->type != EXPR_STRING) return NULL;
        const char* axis = a[0]->data.string;
        if (!strcmp(axis,"Columns")) x = a[1];
        else if (!strcmp(axis,"Rows")) y = a[1];
        else if (k == G_FRAME && !strcmp(axis,"ColumnsIndexed") && list_size(a[1],1)) {
            Expr* edge = a[1]->data.function.args[0];
            if (!head_is(edge,SYM_Rule) || edge->data.function.arg_count != 2) return NULL;
            Expr* v = edge->data.function.args[1];
            return symbol_named(v,"True") || is_automatic(v) ? expr_copy(v) : NULL;
        }
    }
    if (!x && !y) return NULL;
    Expr* c = x ? read_axis(k,x) : expr_new_symbol("Inherited");
    if (!y && k != G_SPACING && k != G_SIZE && !(k == G_ALIGN && head_is(c,SYM_List))) return c;
    Expr* r = y ? read_axis(k,y) : expr_new_symbol("Inherited");
    if (k == G_ALIGN && symbol_named(c,"Left") && symbol_named(r,"Top")) {
        expr_free(c);
        return r;
    }
    if (k != G_SIZE && k != G_SPACING && expr_eq(c,r)) {
        expr_free(r);
        return c;
    }
    return BOX(SYM_List,c,r);
}

/* Adopt the decoded cells. Options are inspected as data only. */
Expr* box_grid_expression(Expr* grid, Expr* data, bool column) {
    Expr* settings[G_COUNT] = {0};
    for (size_t i = 1; i < grid->data.function.arg_count; i++) {
        Expr* rule = grid->data.function.args[i];
        if (!head_is(rule,SYM_Rule) || rule->data.function.arg_count != 2) continue;
        for (int k = 0; k < G_COUNT; k++)
            if (symbol_named(rule->data.function.args[0],grid_options[k].box_name) && !settings[k])
                settings[k] = rule->data.function.args[1];
    }
    Expr* v[1+G_COUNT];
    size_t n = 1;
    v[0] = data;
    for (int k = 0; k < G_COUNT; k++) {
        Expr* value = NULL;
        if (settings[k]) {
            value = read_setting(k,settings[k]);
            if (!value) {
                while (n) expr_free(v[--n]);
                return NULL;
            }
        } else if (k == G_SIZE)
            value = BOX(SYM_List,expr_new_symbol("Inherited"),expr_new_symbol("Inherited"));
        if (column && k == G_ALIGN && symbol_named(value,"Left")) expr_free(value);
        else if (value) v[n++] = option(grid_options[k].name,value);
    }
    return node(column ? "Column" : "Grid",v,n);
}

static Expr* row_template(Layout* l, Expr* list, Expr* sep) {
    Expr** a = list->data.function.args;
    size_t n = list->data.function.arg_count;
    if (!sep || (sep->type == EXPR_STRING && !*sep->data.string))
        return BOX(SYM_TemplateBox,boxed_list(l,a,n),text("RowDefault"));
    bool string = sep->type == EXPR_STRING;
    size_t offset = string ? 2 : 1;
    Expr** v = mth_xmalloc((n+offset)*sizeof(*v));
    if (string) v[0] = !strcmp(sep->data.string," ") ? glyph("ThinSpace") : expr_copy(sep);
    v[offset-1] = walk(l,sep,0);
    for (size_t i = 0; i < n; i++) v[i+offset] = walk(l,a[i],0);
    Expr* items = node(SYM_List,v,n+offset);
    free(v);
    return BOX(SYM_TemplateBox,items,text(string ? "RowWithSeparators" : "RowWithSeparator"));
}

static Expr* style_layout(Layout* l, Expr** a, size_t n) {
    /* A held colour name is still a symbol. Only literal directives can
     * be used without evaluating a Style argument. */
    for (size_t i = 1; i < n; i++) {
        Expr* e = a[i];
        if (e->type == EXPR_STRING || expr_is_numeric_like(e) ||
            head_is(e,SYM_Rule) || head_is(e,SYM_RGBColor) || head_is(e,SYM_GrayLevel) ||
            head_is(e,SYM_Hue) || head_is(e,SYM_CMYKColor) ||
            head_is(e,SYM_Opacity)) continue;
        if (e->type != EXPR_SYMBOL) return NULL;
        const char* h = e->data.symbol.name;
        if (strcmp(h,"Bold") && strcmp(h,"Italic") && strcmp(h,"Underlined") &&
            strcmp(h,"Plain") && strcmp(h,"Small") && strcmp(h,"Large")) return NULL;
    }
    Expr** v = mth_xmalloc((n+1)*sizeof(*v));
    v[0] = walk(l,a[0],0);
    for (size_t i = 1; i < n; i++) v[i] = expr_copy(a[i]);
    v[n] = option("StripOnInput",expr_new_symbol(SYM_False));
    Expr* result = node("StyleBox",v,n+1);
    free(v);
    return result;
}

static Expr* piecewise_layout(Layout* l, Expr* branches, Expr* fallback) {
    size_t n = branches->data.function.arg_count;
    Expr** a = branches->data.function.args;
    if (!n) return NULL;
    for (size_t i = 0; i < n; i++)
        if (!head_is(a[i],SYM_List) || a[i]->data.function.arg_count != 2) return NULL;
    Expr** rows = mth_xmalloc((n+1)*sizeof(*rows));
    for (size_t i = 0; i < n; i++)
        rows[i] = boxed_list(l,a[i]->data.function.args,2);
    /* TraditionalForm elides exact zero after two or more branches,
     * even for independent conditions. */
    if (fallback && !(l->traditional && n > 1 && integer(fallback,0)))
        rows[n++] = BOX(SYM_List,walk(l,fallback,0),
            BOX(SYM_TagBox,text("True"),text("PiecewiseDefault"),option("AutoDelete",expr_new_symbol(SYM_True))));
    Expr* cells = node(SYM_List,rows,n);
    free(rows);
    Expr* grid = BOX(SYM_GridBox,cells,
        option("ColumnAlignments",BOX(SYM_List,expr_new_symbol("Left"))),
        option("ColumnSpacings",expr_new_real(1.2)),
        option("ColumnWidths",expr_new_symbol(SYM_Automatic)),
        option("AllowedDimensions",BOX(SYM_List,expr_new_integer(2),expr_new_symbol(SYM_Automatic))),
        option("Selectable",expr_new_symbol(SYM_True)),option("Editable",expr_new_symbol(SYM_True)));
    Expr* outer = BOX(SYM_GridBox,BOX(SYM_List,BOX(SYM_List,glyph("Piecewise"),grid)),
        option("ColumnAlignments",BOX(SYM_List,expr_new_symbol("Left"))),
        option("ColumnSpacings",expr_new_real(0.5)),option("ColumnWidths",expr_new_symbol(SYM_Automatic)));
    return BOX(SYM_TagBox,outer,text("Piecewise"),option("SyntaxForm",expr_new_symbol(SYM_Equal)),
        option("SelectWithContents",expr_new_symbol(SYM_True)),
        option("StripWrapperBoxes",expr_new_symbol(SYM_True)),
        option("Selectable",expr_new_symbol(SYM_False)),option("Editable",expr_new_symbol(SYM_False)),
        option("DeleteWithContents",expr_new_symbol(SYM_True)));
}

/* The arity belongs to the expression. Sequence templates carry one
 * comma row even when the function has only one argument. */
static const struct {
    const char* head;
    const char* tag;
    size_t arity;
    bool traditional;
    const char* syntax;
} templates[] = {
    {"Zeta","Zeta",1,true,NULL}, {"C","CTraditional",1,true,NULL}, {"C","C",1,false,NULL},
    {"Abs","Abs",1,true,NULL}, {"Mod","Mod",2,true,NULL},
    {"Floor","Floor",1,true,NULL}, {"Ceiling","Ceiling",1,true,NULL},
    {"Binomial","Binomial",2,true,NULL}, {"Det","Det",1,true,NULL},
    {"Norm","Norm",1,false,NULL}, {"Norm","Norm2",2,false,NULL},
    {"Gamma","Gamma",1,true,NULL}, {"Gamma","Gamma2",2,true,NULL},
    {"Beta","Beta",2,true,NULL}, {"BesselJ","BesselJ",2,true,NULL},
    {"ChebyshevT","ChebyshevT",2,true,NULL}, {"EllipticE","EllipticE",1,true,NULL},
    {"FresnelS","FresnelS",1,true,NULL}, {"LegendreP","LegendreP",2,true,NULL},
    {"PolyLog","PolyLog",2,true,NULL}, {"SinIntegral","SinIntegral",1,true,NULL},
    {"DiracDelta","DiracDeltaSeq",0,true,NULL}, {"UnitStep","UnitStepSeq",0,true,NULL},
    {"HeavisideTheta","HeavisideThetaSeq",0,true,NULL},
    {"KroneckerDelta","KroneckerDeltaSeq",0,false,NULL},
    {"Grad","Grad",2,false,"Del"}, {"Div","Div",2,false,"CenterDot"},
    {"Curl","Curl",2,false,"Cross"}, {"Laplacian","Laplacian",2,false,"Del"},
    {"Superscript","Superscript",2,false,"SuperscriptBox"},
    {"Inverse","Inverse",1,false,"SuperscriptBox"}
};

const char* box_template_head(const char* tag, size_t n, bool* sequence) {
    for (size_t i = 0; i < sizeof templates / sizeof templates[0]; i++) {
        size_t arity = templates[i].arity;
        if (n == (arity ? arity : 1) && !strcmp(templates[i].tag,tag)) {
            *sequence = !arity;
            return templates[i].head;
        }
    }
    return NULL;
}

static const struct { const char* head; const char* box; const char* mark; } accents[] = {
    {"OverBar","OverscriptBox","_"}, {"OverHat","OverscriptBox","^"},
    {"OverVector","OverscriptBox","\u21C0"}, {"OverTilde","OverscriptBox","~"},
    {"OverDot","OverscriptBox","."}, {"UnderBar","UnderscriptBox","_"},
    {"SuperStar","SuperscriptBox","*"}
};

const char* box_accent_head(const char* box, const char* mark) {
    for (size_t i = 0; i < sizeof accents / sizeof accents[0]; i++)
        if (!strcmp(box,accents[i].box) && !strcmp(mark,accents[i].mark)) return accents[i].head;
    return NULL;
}

static Expr* comma_row(Layout* l, Expr** a, size_t n) {
    return n == 1 ? ROW(walk(l,a[0],0)) : commas(l,a,n);
}

static Expr* named_template(Layout* l, const char* h, Expr** a, size_t n) {
    for (size_t i = 0; i < sizeof templates / sizeof templates[0]; i++) {
        if ((templates[i].traditional && !l->traditional) ||
            (templates[i].arity && templates[i].arity != n) || strcmp(h,templates[i].head)) continue;
        const char* syntax = templates[i].syntax;
        Expr* items = NULL;
        if (!templates[i].arity) items = BOX(SYM_List,comma_row(l,a,n));
        else if (syntax && n == 2 && strcmp(h,"Superscript"))
            items = BOX(SYM_List,operand(l,a[0],h,6200,0),walk(l,a[1],0));
        else if (!strcmp(h,"Det") && head_is(a[0],SYM_List)) {
            Expr* m = matrix(l,a[0]->data.function.args,a[0]->data.function.arg_count,false,false,MATRIX_BARE,NULL);
            if (m) items = BOX(SYM_List,m);
        }
        if (h == SYM_Inverse) items = BOX(SYM_List,operand(l,a[0],SYM_SuperscriptBox,7700,0));
        if (!items) items = boxed_list(l,a,n);
        Expr* tag = text(templates[i].tag);
        if (!syntax) return BOX(SYM_TemplateBox,items,tag);
        return BOX(SYM_TemplateBox,items,tag,option("SyntaxForm",expr_new_symbol(syntax)));
    }
    if (n == 1) {
        for (size_t i = 0; i < sizeof accents / sizeof accents[0]; i++)
            if (!strcmp(h,accents[i].head))
                return BOX(accents[i].box,!strcmp(h,"SuperStar") ? operand(l,a[0],SYM_SuperscriptBox,7700,0) : walk(l,a[0],0),text(accents[i].mark));
    }
    if (n == 2 && (!strcmp(h,"Overscript") || !strcmp(h,"Underscript")))
        return BOX(h[0] == 'O' ? "OverscriptBox" : "UnderscriptBox",walk(l,a[0],0),walk(l,a[1],0));
    if (n == 3 && !strcmp(h,"Underoverscript"))
        return BOX("UnderoverscriptBox",walk(l,a[0],0),walk(l,a[1],0),walk(l,a[2],0));
    if ((n == 2 || n == 3) && (!strcmp(h,"ForAll") || !strcmp(h,"Exists"))) {
        Expr* bound = n == 2 ? walk(l,a[0],0) : commas(l,a,2);
        return ROW(BOX(SYM_SubscriptBox,glyph(h),bound),operand(l,a[n-1],h,3033,0));
    }
    if (n == 3 && l->traditional && (!strcmp(h,"FourierTransform") || !strcmp(h,"LaplaceTransform"))) {
        Expr* letter = glyph(*h == 'F' ? "ScriptCapitalF" : "ScriptCapitalL");
        Expr* op = BOX(SYM_SubscriptBox,letter,walk(l,a[1],0));
        return ROW(ROW(op,text("["),walk(l,a[0],0),text("]")),group(walk(l,a[2],0)));
    }
    if (!strcmp(h,"AngleBracket"))
        return delimit(l,glyph("LeftAngleBracket"),a,n,glyph("RightAngleBracket"));
    return NULL;
}

/* Only units with a known literal display can be written without a unit
 * resolver. Keep the original unit in the fourth field for input. */
static Expr* quantity_template(Layout* l, Expr* value, Expr* unit) {
    static const struct { const char* name; const char* abbreviation; const char* singular; } units[] = {
        {"Meters","\"m\"","meter"}, {"Seconds","\"s\"","second"}, {"Kilograms","\"kg\"","kilogram"},
        {"Centimeters","\"cm\"","centimeter"}, {"Kilometers","\"km\"","kilometer"}
    };
    if (unit->type != EXPR_STRING) return NULL;
    for (size_t i = 0; i < sizeof units / sizeof units[0]; i++) {
        if (strcmp(unit->data.string,units[i].name)) continue;
        char label[32];
        snprintf(label,sizeof label,"%s%s",units[i].singular,integer(value,1) ? "" : "s");
        return BOX(SYM_TemplateBox,BOX(SYM_List,operand(l,value,"Quantity",4500,0),text(units[i].abbreviation),
                   text(label),walk(l,unit,0)),text(l->traditional ? "QuantityTF" : "Quantity"),
                   option("SyntaxForm",expr_new_symbol(SYM_Mod)));
    }
    return NULL;
}

static Expr* differential(Expr* x) {
    return ROW(glyph("DifferentialD"),x);
}

/* The leftmost range has the outermost sign and the last differential. */
static Expr* iterator_boxes(Layout* l, const char* h, Expr** a, size_t n) {
    bool integral = h == SYM_Integrate;
    for (size_t i = 1; i < n; i++)
        if (a[i]->type != EXPR_SYMBOL && !list_size(a[i],3) &&
            !(!integral && list_size(a[i],2))) return NULL;
    Expr* body = operand(l,a[0],h,integral ? 4500 : h == SYM_Product ? 4278 : 3611,0);
    if (integral) {
        Expr** v = mth_xmalloc(n*sizeof(*v));
        v[0] = body;
        for (size_t i = 1; i < n; i++) {
            Expr* range = a[n-i];
            Expr* var = range->type == EXPR_SYMBOL ? range : range->data.function.args[0];
            v[i] = differential(walk(l,var,0));
        }
        body = row(v,n);
    }
    for (size_t i = n-1; i > 0; i--) {
        Expr* sign = glyph(integral ? "Integral" : h);
        if (head_is(a[i],SYM_List)) {
            Expr** r = a[i]->data.function.args;
            if (integral) sign = BOX(SYM_SubsuperscriptBox,sign,walk(l,r[1],0),walk(l,r[2],0));
            else {
                Expr* lower = walk(l,r[0],0);
                size_t last = a[i]->data.function.arg_count-1;
                if (last == 2) lower = ROW(lower,text("="),walk(l,r[1],0));
                sign = BOX("UnderoverscriptBox",sign,lower,walk(l,r[last],0));
            }
        }
        if (!integral && a[i]->type == EXPR_SYMBOL) sign = BOX("UnderscriptBox",sign,walk(l,a[i],0));
        body = ROW(sign,body);
    }
    return body;
}

static Expr* limit_boxes(Layout* l, Expr** a, size_t n) {
    if (!head_is(a[1],SYM_Rule) || a[1]->data.function.arg_count != 2) return NULL;
    const char* direction = NULL;
    if (n == 3) {
        if (!head_is(a[2],SYM_Rule) || a[2]->data.function.arg_count != 2 ||
            !symbol_named(a[2]->data.function.args[0],"Direction")) return NULL;
        Expr* d = a[2]->data.function.args[1];
        if (d->type != EXPR_STRING) return NULL;
        if (!strcmp(d->data.string,"FromAbove")) direction = "+";
        else if (!strcmp(d->data.string,"FromBelow")) direction = "-";
        else return NULL;
    }
    Expr* body = operand(l,a[0],SYM_Limit,3611,0);
    Expr* var = walk(l,a[1]->data.function.args[0],0);
    Expr* value = operand(l,a[1]->data.function.args[1],direction ? SYM_SuperscriptBox : SYM_Limit,direction ? 7700 : 1500,1);
    if (l->traditional) {
        Expr* items = direction ? BOX(SYM_List,body,var,value,walk(l,a[2]->data.function.args[1],0),text(direction))
                                : BOX(SYM_List,body,var,value);
        return BOX(SYM_TemplateBox,items,text(direction ? "LimitWithSuperscript" : "Limit2Arg"),
                   option("SyntaxForm",expr_new_symbol(SYM_Limit)));
    }
    if (direction) value = BOX(SYM_SuperscriptBox,value,text(direction));
    Expr* rule = ROW(var,glyph("Rule"),value);
    if (direction) rule = BOX(SYM_TagBox,rule,text("AlternateLimitDirection"));
    return ROW(BOX("UnderscriptBox",glyph("Limit"),rule),body);
}

static Expr* differentiation(Layout* l, const char* h, Expr** a, size_t n) {
    const char* sign = h == SYM_D ? "PartialD" : "DifferentialD";
    if (!l->traditional) {
        if (h == SYM_Dt || n < 2) return NULL;
        return ROW(BOX(SYM_SubscriptBox,glyph(sign),comma_row(l,a+1,n-1)),operand(l,a[0],h,6200,0));
    }
    if (l->held && h == SYM_D && n == 2 && head_is(a[0],SYM_Integrate) && !head_is(a[1],SYM_List)) {
        Expr* d = BOX(SYM_FractionBox,glyph(sign),ROW(glyph(sign),walk(l,a[1],0)));
        return BOX(SYM_TagBox,ROW(d,group(walk(l,a[0],0))),expr_new_symbol(SYM_D));
    }
    if (n == 1)
        return h == SYM_Dt ? ROW(BOX(SYM_TagBox,glyph(sign),expr_new_symbol(h)),operand(l,a[0],h,6200,0)) : NULL;
    int64_t order = 0;
    Expr* symbolic = NULL;
    for (size_t i = 1; i < n; i++) {
        if (!head_is(a[i],SYM_List)) {
            if (order == INT64_MAX) return NULL;
            order++;
            continue;
        }
        if (list_size(a[i],1)) {
            if (order == INT64_MAX) return NULL;
            order++;
            continue;
        }
        if (!list_size(a[i],2)) return NULL;
        Expr* k = a[i]->data.function.args[1];
        if (k->type != EXPR_INTEGER) {
            if (n != 2) return NULL;
            symbolic = k;
        } else {
            if (k->data.integer <= 0 || k->data.integer > INT64_MAX-order) return NULL;
            order += k->data.integer;
        }
    }
    Expr* op = glyph(sign);
    if (symbolic || order > 1) {
        Expr* degree = symbolic ? expr_copy(symbolic) : expr_new_integer(order);
        op = BOX(SYM_SuperscriptBox,op,walk(l,degree,0));
        expr_free(degree);
    }
    Expr** v = mth_xmalloc((2*n-3)*sizeof(*v));
    size_t len = 0;
    for (size_t i = 1; i < n; i++) {
        if (i > 1) v[len++] = glyph("ThinSpace");
        Expr* var = a[i];
        Expr* base;
        if (head_is(var,SYM_List)) {
            Expr** p = var->data.function.args;
            base = list_size(var,1) ? walk(l,p[0],0) :
                   BOX(SYM_SuperscriptBox,walk(l,p[0],0),walk(l,p[1],0));
        } else base = walk(l,var,0);
        v[len++] = ROW(glyph(sign),base);
    }
    return BOX(SYM_FractionBox,ROW(op,operand(l,a[0],h,6200,0)),row(v,len),
               option("MultilineFunction",expr_new_symbol(SYM_None)));
}

static Expr* box_slot(int i) { return BOX(SYM_Slot,expr_new_integer(i)); }

/* These functions are inert layout data. The reader recognizes the named
 * template directly without executing either supplied function. */
static Expr* inactive_iterator(Layout* l, Expr* name, Expr* body, Expr* range) {
    bool integral = symbol_named(name,"Integrate");
    if ((!integral && !symbol_named(name,"Sum")) || !list_size(range,3)) return NULL;
    Expr** r = range->data.function.args;
    Expr* items = BOX(SYM_List,operand(l,body,integral ? SYM_Integrate : SYM_Sum,integral ? 3667 : 3611,0),
                      walk(l,r[0],0),walk(l,r[1],0),walk(l,r[2],0));
    const char* style = l->traditional ? "InactiveTraditional" : "Inactive";
    Expr* sign = BOX("StyleBox",glyph(integral ? "Integral" : "Sum"),text(style));
    Expr* display;
    if (integral) {
        Expr* dx = ROW(BOX("StyleBox",glyph("DifferentialD"),text(style)),box_slot(2));
        display = ROW(BOX(SYM_SubsuperscriptBox,sign,box_slot(3),box_slot(4)),ROW(box_slot(1),dx));
    } else {
        Expr* start = ROW(box_slot(2),text("="),box_slot(3));
        display = ROW(BOX("UnderoverscriptBox",sign,start,box_slot(4)),box_slot(1));
    }
    Expr* spec = ROW(text("{"),ROW(box_slot(2),text(","),box_slot(3),text(","),box_slot(4)),text("}"));
    Expr* head = ROW(text("Inactive"),text("["),text(name->data.symbol.name),text("]"));
    Expr* input = ROW(head,text("["),ROW(box_slot(1),text(","),spec),text("]"));
    Expr* show = option("DisplayFunction",BOX(SYM_Function,display));
    Expr* read = option("InterpretationFunction",BOX(SYM_Function,input));
    if (integral) return BOX(SYM_TemplateBox,items,text("InactiveIntegrate"),show,read);
    return BOX(SYM_TemplateBox,items,text("InactiveSum"),show,read,option("SyntaxForm",expr_new_symbol(SYM_Sum)));
}

/* A template is data. Substitute slots under literal box constructors,
 * without evaluating the function, its arguments or any symbol values. */
static Expr* fill_box(Expr* e, Expr** slots, size_t n, unsigned depth) {
    MTH_STACK_CHECK();
    if (depth >= FORMAT_DEPTH_LIMIT) return NULL;
    if (e->type == EXPR_STRING) return expr_copy(e);
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    Expr** args = e->data.function.args;
    size_t count = e->data.function.arg_count;
    if (h == SYM_Slot && count == 1 && args[0]->type == EXPR_INTEGER) {
        int64_t k = args[0]->data.integer;
        return k > 0 && (uint64_t)k <= n ? expr_copy(slots[k-1]) : NULL;
    }
    if (h != SYM_List && h != SYM_RowBox && h != SYM_FractionBox && h != SYM_SqrtBox &&
        h != SYM_SuperscriptBox && h != SYM_SubscriptBox && h != SYM_SubsuperscriptBox &&
        h != SYM_RadicalBox && h != SYM_OverscriptBox && strcmp(h,"UnderscriptBox") &&
        strcmp(h,"UnderoverscriptBox")) return NULL;
    Expr** v = count ? mth_xmalloc(count*sizeof(*v)) : NULL;
    for (size_t i = 0; i < count; i++) {
        v[i] = fill_box(args[i],slots,n,depth+1);
        if (!v[i]) {
            while (i) expr_free(v[--i]);
            free(v);
            return NULL;
        }
    }
    Expr* result = node(h,v,count);
    free(v);
    return result;
}

Expr* box_fill_slots(Expr* fn, Expr* list) {
    if (!head_is(list,SYM_List) || !head_is(fn,SYM_Function) || fn->data.function.arg_count != 1) return NULL;
    return fill_box(fn->data.function.args[0],list->data.function.args,list->data.function.arg_count,0);
}

/* Interpretation holds both arguments. Only ToBoxes needs to evaluate
 * the display, and the semantic value never participates in layout. */
static Expr* interpretation_boxes(Layout* l, Expr* display, Expr* value) {
    Expr* shown = l->evaluate_display ? evaluate(display) : expr_copy(display);
    Expr* boxes;
    if (head_is(shown,intern_symbol("Interpretation")))
        boxes = call(l,shown->data.function.head,shown->data.function.args,
                     shown->data.function.arg_count,print_expr_precedence(shown));
    else boxes = walk(l,shown,0);
    expr_free(shown);
    return BOX("InterpretationBox",boxes,expr_copy(value));
}

static Expr* tooltip_boxes(Layout* l, Expr** a, size_t n) {
    for (size_t i = 2; i < n; i++)
        if (!head_is(a[i],SYM_Rule) && !head_is(a[i],SYM_RuleDelayed)) return NULL;
    Expr* tip = n == 1 ? a[0] : a[1];
    Expr* base = walk(l,a[0],0);
    size_t count = n == 1 ? 2 : n;
    Expr** v = mth_xmalloc((count+1)*sizeof(*v));
    v[0] = base;
    v[1] = n == 1 ? expr_copy(base) : walk(l,tip,0);
    for (size_t i = 2; i < n; i++) v[i] = expr_copy(a[i]);
    if (tip->type == EXPR_STRING) v[count++] = option("TooltipStyle",text("TextStyling"));
    Expr* display = node("TooltipBox",v,count);
    free(v);
    Expr* annotation = BOX("Annotation",box_slot(1),expr_copy(tip),text("Tooltip"));
    return BOX(SYM_TagBox,display,BOX(SYM_Function,annotation));
}

static Expr* quoted_digits(const char* s) {
    Expr* str = text(s);
    Expr* result = atom(str);
    expr_free(str);
    return result;
}

static Expr* number_box(Expr* e, const NumberFormCtx* ctx) {
    long exponent = 0;
    char* digits = numberform_box_digits(e,ctx,&exponent);
    if (!digits) return atom(e);
    Expr* mantissa = quoted_digits(digits);
    free(digits);
    if (exponent) {
        char power[32];
        snprintf(power,sizeof power,"%ld",exponent);
        mantissa = ROW(mantissa,!strcmp(ctx->mult,"*") ? glyph("Times") : text(ctx->mult),BOX(SYM_SuperscriptBox,text("10"),quoted_digits(power)));
    }
    Expr* styled = BOX("StyleBox",mantissa,option("ShowStringCharacters",expr_new_symbol(SYM_False)));
    Expr* edit = expr_is_integer_like(e) ? option("Editable",expr_new_symbol(SYM_False))
                                         : option("AutoDelete",expr_new_symbol(SYM_True));
    return BOX("InterpretationBox",styled,expr_copy(e),edit);
}

static Expr* number_form(Layout* l, Expr* form) {
    NumberFormCtx ctx;
    if (!numberform_box_ctx(form,&ctx)) return NULL;
    Layout inner = *l;
    inner.numbers = &ctx;
    Expr** args = form->data.function.args;
    Expr* tag = expr_copy(form->data.function.head);
    if (form->data.function.arg_count > 1) {
        expr_free(tag);
        Expr* spec = expr_unshare(expr_copy(form));
        expr_free(spec->data.function.args[0]);
        spec->data.function.args[0] = box_slot(1);
        tag = BOX(SYM_Function,spec);
    }
    return BOX(SYM_TagBox,walk(&inner,args[0],NULL),tag);
}

static Expr* with_original(Expr*, Expr*, bool, const char*);

static Expr* function_box(Layout* l, Expr* e, int prec) {
    /* An outer hold must not turn formatting into an evaluation of a
     * nested Interpretation display. Leave ordinary layout rules alone. */
    Layout inner;
    if (l->evaluate_display && !head_is(e,intern_symbol("Interpretation")) &&
        (call_head_attributes(e) & (ATTR_HOLDALL | ATTR_HOLDALLCOMPLETE))) {
        inner = *l;
        inner.evaluate_display = false;
        l = &inner;
    }
    Expr* head = e->data.function.head;
    Expr** a = e->data.function.args;
    size_t n = e->data.function.arg_count;
    if (head->type != EXPR_SYMBOL) {
        if (n == 2 && head_is(head,SYM_Inactive) && head->data.function.arg_count == 1) {
            Expr* inactive = inactive_iterator(l,head->data.function.args[0],a[0],a[1]);
            if (inactive) return inactive;
        }
        if (n == 1 && head_is(head, SYM_Derivative) && head->data.function.arg_count)
            return derivative(l, head, a[0]);
        return call(l, head, a, n, prec);
    }
    const char* h = head->data.symbol.name;
    if (n && (h == SYM_NumberForm || !strcmp(h,"PaddedForm"))) {
        Expr* formatted = number_form(l,e);
        if (formatted) return formatted;
    }
    if (n >= 2 && !strcmp(h,"Interpretation")) {
        size_t i = 2;
        while (i < n && (head_is(a[i],SYM_Rule) || head_is(a[i],SYM_RuleDelayed))) i++;
        if (i == n) return interpretation_boxes(l,a[0],a[1]);
    }
    if (n && !strcmp(h,"Tooltip")) {
        Expr* tooltip = tooltip_boxes(l,a,n);
        if (tooltip) return tooltip;
    }
    if (n == 1 && !strcmp(h,"RawBoxes")) return expr_copy(a[0]);
    if (n == 1 && !strcmp(h,"DisplayForm"))
        return BOX(SYM_TagBox,lb_is_box(a[0]) ? expr_copy(a[0]) : walk(l,a[0],0),expr_new_symbol(h));
    if (n && (!strcmp(h,"MatrixForm") || !strcmp(h,"TableForm"))) {
        Expr* layout = display_form(l,h,a,n);
        if (layout) return layout;
    }
    if (n && h[0] >= 'A' && h[0] <= 'Z') {
        Expr* layout = NULL;
        if (n >= 2 && (h == SYM_Integrate || h == SYM_Sum || h == SYM_Product)) {
            Expr* ranged = (call_head_attributes(e) & ATTR_BOOK_RANGES)
                ? notation_ranges(e,h,true) : NULL;
            layout = iterator_boxes(l,h,ranged ? ranged->data.function.args : a,n);
            if (ranged && layout) layout = with_original(layout,e,l->traditional,"MakeBoxes");
            expr_free(ranged);
        }
        else if ((n == 2 || n == 3) && h == SYM_Limit)
            layout = limit_boxes(l,a,n);
        else if (h == SYM_D || h == SYM_Dt) layout = differentiation(l,h,a,n);
        else if (n == 2 && !strcmp(h,"Quantity")) layout = quantity_template(l,a[0],a[1]);
        else layout = named_template(l,h,a,n);
        if (layout) return layout;
    }
    if (n == 1 && !strcmp(h,"Invisible"))
        return BOX("StyleBox",walk(l,a[0],0),option("ShowContents",expr_new_symbol(SYM_False)),
                   option("StripOnInput",expr_new_symbol(SYM_False)));
    if (n && head_is(a[0],SYM_List)) {
        if (!strcmp(h,"Grid") || !strcmp(h,"Column")) {
            Expr* grid = grid_layout(l,a,n,!strcmp(h,"Column"));
            if (grid) return grid;
        }
        if (h == SYM_Row && n <= 2) return row_template(l,a[0],n == 2 ? a[1] : NULL);
        if (h == SYM_Piecewise && n <= 2) {
            Expr* pw = piecewise_layout(l,a[0],n == 2 ? a[1] : NULL);
            if (pw) return pw;
        }
    }
    if (h == SYM_Style && n) {
        Expr* style = style_layout(l,a,n);
        if (style) return style;
    }
    if (h == SYM_Pattern || h == SYM_Blank || h == SYM_BlankSequence || h == SYM_BlankNullSequence) {
        Expr* pattern = pattern_box(e);
        if (pattern) return pattern;
    }
    if (h == SYM_Inequality) {
        Expr* parts = inequality(l,a,n,prec);
        if (parts) return parts;
    }
    if (h == SYM_Function && n == 2 && l->traditional)
        return ROW(walk(l,a[0],0),glyph("Function"),walk(l,a[1],0));
    if (l->traditional && h == SYM_Log && n == 2)
        return ROW(BOX(SYM_SubscriptBox,text("log"),walk(l,a[0],0)),text("("),walk(l,a[1],0),text(")"));
    if (l->traditional && (n == 1 || (n == 2 && h == SYM_ArcTan)) && !strncmp(h,"Arc",3)) {
        for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
            if (!strcmp(names[i].head,h+3) && strcmp(h+3,"Exp") && strcmp(h+3,"Log"))
                return ROW(BOX(SYM_SuperscriptBox,text(names[i].name),ROW(text("-"),text("1"))),
                           text("("),n == 1 ? walk(l,a[0],0) : commas(l,a,n),text(")"));
    }
    if (h == SYM_List && n && notation_rules && notation_grid_output()) {
        /* A list of matrices still has an outer list. Flat and ragged
         * input retain their ordinary delimiters. */
        bool matrix = true;
        for (size_t i = 0; i < n && matrix; i++) {
            if (!head_is(a[i],SYM_List)) { matrix = false; break; }
            for (size_t j = 0; j < a[i]->data.function.arg_count; j++)
                if (head_is(a[i]->data.function.args[j],SYM_List)) { matrix = false; break; }
        }
        Expr* rows = matrix ? grid_cells(l,a,n,RECTANGLE,false) : NULL;
        if (rows) return ROW(text("["),BOX(SYM_GridBox,rows),text("]"));
    }
    if (h == SYM_List && l->traditional) {
        Expr* grid = matrix(l,a,n,false,false,MATRIX_OUTER,NULL);
        if (grid) return grid;
    }
    if (h == SYM_List) return delimit(l, text("{"), a, n, text("}"));
    if (h == SYM_Association && l->evaluated)
        return delimit(l, glyph("LeftAssociation"), a, n, glyph("RightAssociation"));
    if (h == SYM_Plus && l->traditional && !l->held && n > 1) {
        Expr** terms = mth_xmalloc(n*sizeof(*terms));
        memcpy(terms,a,n*sizeof(*terms));
        bool numeric = true;
        for (size_t i = 0; i < n; i++) numeric &= expr_is_numeric_like(a[i]);
        if (numeric) {
            free(terms);
            return sum(l,a,n,prec);
        }
        if (n == 2 && negative_term(terms[0]) != negative_term(terms[1])) {
            if (negative_term(terms[0])) { terms[0] = a[1]; terms[1] = a[0]; }
        } else qsort(terms,n,sizeof(*terms),term_order);
        Expr* result = sum(l,terms,n,prec);
        free(terms);
        return result;
    }
    if (h == SYM_Plus && n) return sum(l, a, n, prec);
    if (h == SYM_Times && n > 1) return product(l,e,prec);
    if (h == SYM_Rational && is_rational_like(e)) return product(l,e,prec);
    if (h == SYM_Power && n == 2) return power(l, a[0], a[1], prec);
    if ((h == SYM_Rational || h == SYM_Divide) && n == 2) {
        Expr* top = NULL;
        Expr* bottom = NULL;
        bool negative = print_extract_negative(a[0],&top) != print_extract_negative(a[1],&bottom);
        Expr* fraction = BOX(SYM_FractionBox,walk(l,negative && top ? top : a[0],0),
                            walk(l,negative && bottom ? bottom : a[1],0));
        if (top) expr_free(top);
        if (bottom) expr_free(bottom);
        return negative ? ROW(text("-"),fraction) : fraction;
    }
    if (h == SYM_Sqrt && n == 1) return BOX(SYM_SqrtBox, walk(l, a[0], 0));
    if (h == SYM_DirectedInfinity && n == 1 && integer(a[0], 1)) return glyph("Infinity");
    if (h == SYM_Complex && n == 2) {
        Expr* im;
        Expr* abs = NULL;
        bool minus = print_extract_negative(a[1], &abs);
        Expr* c = minus ? abs : a[1];
        if (head_is(c,SYM_Rational) && is_rational_like(c)) {
            Expr* term = BOX(SYM_Times,expr_copy(c),expr_new_symbol(SYM_I));
            im = product(l,term,print_expr_precedence(term));
            expr_free(term);
            if (minus && integer(a[0],0)) im = ROW(text("-"),im);
        } else {
            im = glyph("ImaginaryI");
            if (!integer(c, 1))
                im = ROW(walk(l,integer(a[0],0) ? a[1] : c,0),text(" "),im);
            else if (minus && integer(a[0],0)) im = ROW(text("-"),im);
        }
        if (minus) expr_free(abs);
        if (integer(a[0],0)) return im;
        Expr* real = walk(l,a[0],0);
        if (a[0]->type == EXPR_REAL) real = ROW(real,glyph("VeryThinSpace"));
        return ROW(real,text(minus ? "-" : "+"),im);
    }
    if (h == SYM_Not && n == 1)
        return ROW(l->traditional ? glyph("Not") : text("!"), operand(l, a[0], h, prec, 0));
    if (n == 1) {
        for (size_t i = 0; i < sizeof unary / sizeof unary[0]; i++) {
            if (h != *unary[i].head) continue;
            Expr* arg = operand(l, a[0], h, prec, 0);
            return unary[i].prefix ? ROW(text(unary[i].token),arg) : ROW(arg,text(unary[i].token));
        }
        if (!strcmp(h,"Del") || !strcmp(h,"Square") || !strcmp(h,"DifferentialD") ||
            !strcmp(h,"CapitalDifferentialD") || !strcmp(h,"ProbabilityPr") || !strcmp(h,"ExpectationE"))
            return ROW(glyph(h),operand(l,a[0],h,prec,0));
        if (h == SYM_Transpose || h == SYM_ConjugateTranspose || (l->traditional && h == SYM_Conjugate))
            return BOX(SYM_TemplateBox, BOX(SYM_List,operand(l,a[0],h,prec,0)), text(h),
                       BOX(SYM_Rule,expr_new_symbol(SYM_SyntaxForm),expr_new_symbol(SYM_SuperscriptBox)));
        if (h == SYM_CubeRoot) {
            Expr* three = expr_new_integer(3);
            Expr* index = walk(l,three,NULL);
            expr_free(three);
            return BOX(SYM_RadicalBox,walk(l,a[0],0),index,
                       BOX(SYM_Rule,expr_new_symbol("SurdForm"),expr_new_symbol("True")),
                       BOX(SYM_Rule,expr_new_symbol(SYM_MultilineFunction),expr_new_symbol(SYM_None)));
        }
    }
    if (n == 2 && (h == SYM_Put || h == SYM_PutAppend)) {
        /* Keep the file expression held even if its display loses syntax. */
        Expr* file = walk(l,a[1],0);
        if (a[1]->type != EXPR_STRING)
            file = BOX("InterpretationBox",file,expr_copy(a[1]),
                       BOX(SYM_Rule,expr_new_symbol("Editable"),expr_new_symbol("False")));
        return ROW(walk(l,a[0],0),text(h == SYM_Put ? ">>" : ">>>"),file);
    }
    if (n == 2 && h == SYM_Pattern && a[0]->type == EXPR_SYMBOL)
        return ROW(walk(l,a[0],0),text(":"),walk(l,a[1],0));
    if (n == 2 && h == SYM_Optional &&
        (placeholder(a[0]) || (head_is(a[0],SYM_Pattern) && a[0]->data.function.arg_count == 2 &&
         a[0]->data.function.args[0]->type == EXPR_SYMBOL)))
        return ROW(walk(l,a[0],0),text(":"),walk(l,a[1],0));
    if (n == 2 && h == SYM_MessageName && a[0]->type == EXPR_SYMBOL && a[1]->type == EXPR_STRING)
        return BOX("StyleBox",ROW(walk(l,a[0],0),text("::"),expr_copy(a[1])),text("MessageName"));
#if UP_VALUES
    if (n == 3 && (h == SYM_TagSet || h == SYM_TagSetDelayed))
        return ROW(walk(l,a[0],0),text("/:"),walk(l,a[1],0),
                   text(h == SYM_TagSet ? "=" : ":="),walk(l,a[2],0));
    if (n == 2 && h == SYM_TagUnset)
        return ROW(walk(l,a[0],0),text("/:"),walk(l,a[1],0),text("=."));
#endif
    if (h == SYM_HoldForm && n == 1) {
        Layout held = *l;
        held.held = true;
        return BOX(SYM_TagBox,walk(&held,a[0],0),expr_new_symbol(SYM_HoldForm));
    }
    if (!l->numbers && (h == SYM_Slot || h == SYM_SlotSequence) && n == 1 && a[0]->type == EXPR_INTEGER) {
        char buf[32];
        snprintf(buf, sizeof(buf), h == SYM_Slot ? "#%lld" : "##%lld", (long long)a[0]->data.integer);
        return text(buf);
    }
    if (h == SYM_Part && n > 1)
        return ROW(operand(l, a[0], h, prec, 0), glyph("LeftDoubleBracket"),
                   commas(l, a+1, n-1), glyph("RightDoubleBracket"));
    if (h == SYM_Subscript && n >= 2)
        return BOX(SYM_SubscriptBox, walk(l, a[0], 0), commas(l, a+1, n-1));
    if (h == SYM_Subsuperscript && n == 3)
        return BOX(SYM_TemplateBox, BOX(SYM_List, walk(l,a[0],0), walk(l,a[1],0), walk(l,a[2],0)),
                   text("Subsuperscript"),
                   BOX(SYM_Rule, expr_new_symbol(SYM_SyntaxForm), expr_new_symbol(SYM_SubsuperscriptBox)));
    if (n >= 2) {
        Expr* op = op_token(l,h,n);
        if (op && (h == SYM_ReplaceRepeated || h == SYM_ReplaceAll))
            return ROW(operand(l,a[0],h,prec,0),op,glyph("VeryThinSpace"),operand(l,a[1],h,prec,1));
        if (op) {
            Expr** v = mth_xmalloc((2*n-1)*sizeof(*v));
            for (size_t i = 0; i < n; i++) {
                if (i) v[2*i-1] = expr_copy(op);
                v[2*i] = operand(l, a[i], h, prec, i);
            }
            expr_free(op);
            return row(v, 2*n-1);
        }
    }
    return call(l, head, a, n, prec);
}

/* Grouping depends on the parent and on which operand is being printed.
 * A row's visual boundaries alone do not disambiguate repeated postfix
 * operators, a nested comparison, or a left-nested right-associative rule. */
/* Prefix notation has an open right side. A tighter following operator
 * could absorb the next operand. At the end of a product no operand
 * follows, so a sum or an integral there can remain unparenthesized. */
static int open_precedence(Layout* l, Expr* e) {
    if (e->type != EXPR_FUNCTION || !e->data.function.arg_count) return 0;
    Expr* name = e->data.function.head;
    if (head_is(name,SYM_Inactive) && name->data.function.arg_count == 1)
        return symbol_named(name->data.function.args[0],"Sum") ? 3611 : 0;
    if (name->type != EXPR_SYMBOL) return 0;
    const char* h = name->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Dt && l->traditional && n == 1) return 6200;
    if (n < 2) return 0;
    if ((n == 2 || n == 3) && (!strcmp(h,"ForAll") || !strcmp(h,"Exists"))) return 3033;
    if (h == SYM_Sum || h == SYM_Limit) return 3611;
    if (h == SYM_Integrate) return 3667;
    if (h == SYM_Product) return 4278;
    if (h == SYM_Div) return 4571;
    if (h == SYM_Curl) return 5600;
    if (h == SYM_Grad || h == SYM_Laplacian || (h == SYM_D && !l->traditional)) return 6200;
    return 0;
}

static bool probability_sign(const char* h) {
    return h && (!strcmp(h,"ExpectationE") || !strcmp(h,"ProbabilityPr"));
}

static bool differential_sign(const char* h) {
    return h && (!strcmp(h,"Del") || !strcmp(h,"Square") || !strcmp(h,"DifferentialD") ||
                 !strcmp(h,"CapitalDifferentialD"));
}

static bool needs_parentheses(Layout* l, Expr* e, int prec, const Parent* parent) {
    if (!parent) return false;
    const char* h = parent->head;
    int open = open_precedence(l,e);
    bool prefix = h == SYM_Sum || h == SYM_Product || h == SYM_Integrate || h == SYM_Limit ||
                  h == SYM_Grad || h == SYM_Div || h == SYM_Curl || h == SYM_Laplacian ||
                  h == SYM_D || h == SYM_Dt || (h && (!strcmp(h,"ForAll") || !strcmp(h,"Exists")));
    bool script = h == SYM_SuperscriptBox;
    bool fraction = l->traditional && (h == SYM_D || h == SYM_Dt);
    bool quantity = h && !strcmp(h,"Quantity");
    const char* child = e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        ? e->data.function.head->data.symbol.name : NULL;
    if ((prefix || script || quantity) && e->type == EXPR_FUNCTION) {
        if (script && (child == SYM_Factorial || child == SYM_Factorial2 || child == SYM_PatternTest)) return true;
        if ((script || fraction) && differential_sign(child)) return true;
        if ((script || fraction || quantity || h == SYM_Integrate) && probability_sign(child)) return true;
        if (parent->precedence == 3033 && (child == SYM_DirectedEdge || child == SYM_UndirectedEdge)) return false;
        if (child == SYM_Put || child == SYM_PutAppend || child == SYM_Optional)
            return !(child == SYM_Optional && h == SYM_Limit && parent->side);
        if (head_is(e,SYM_Function) && !l->traditional && e->data.function.arg_count == 2) return false;
        if (parent->precedence >= 6200 && (head_is(e,SYM_Unset) ||
            head_is(e,SYM_Composition) || head_is(e,SYM_RightComposition))) return true;
        if (parent->precedence <= 4500 && (head_is(e,SYM_Span) ||
            (head_is(e,SYM_Plus) && e->data.function.arg_count == 1))) return false;
        if (prefix && child == SYM_Not && !fraction) return h == SYM_Integrate || (h == SYM_Limit && !parent->side);
        if (prefix && parent->precedence == 6200 && head_is(e,SYM_Divide)) return false;
    }
    if (open) {
        if (open == 3033) {
            if (parent->precedence == 3033 || (l->traditional && h == SYM_Plus &&
                e->data.function.arg_count == 3)) return false;
            if (h == SYM_Equal) return l->traditional || !parent->side;
            if (parent->side && (h == SYM_SameQ || h == SYM_UnsameQ || h == SYM_Unequal ||
                                 h == SYM_Less || h == SYM_Greater)) return false;
        }
        if (open == 4571 && parent->side == SIZE_MAX) return true;
        if (parent->side && h && open != 4571 && open != 5600 &&
            (h == SYM_Times || h == SYM_Dot || h == SYM_Plus || h == SYM_StringJoin ||
            h == SYM_Composition || h == SYM_RightComposition || h == SYM_NonCommutativeMultiply ||
            (named_infix(h) && strcmp(h,"Application") && strcmp(h,"CircleMinus") && strcmp(h,"Intersection") &&
             strcmp(h,"Union") && h != SYM_DirectedEdge && h != SYM_UndirectedEdge))) return false;
        if (h == SYM_Sum || h == SYM_Product) return open == parent->precedence;
        if (h == SYM_Integrate || h == SYM_Limit) return parent->precedence >= open;
        if (h == SYM_PreIncrement || h == SYM_PreDecrement || differential_sign(h))
            return open == 4571 || open == 5600;
        if (probability_sign(h)) return open == 3667;
        if (parent->precedence == 6200 && !fraction)
            return open == 4571 || open == 5600;
        if (open == 3033 && (h == SYM_DirectedEdge || h == SYM_UndirectedEdge)) return true;
        return parent->precedence >= open;
    }
    if (child && (!strcmp(child,"Quantity") || (l->traditional &&
        (!strcmp(child,"FourierTransform") || !strcmp(child,"LaplaceTransform"))))) {
        if (probability_sign(h)) return false;
        if ((quantity || h == SYM_Integrate) && strcmp(child,"Quantity")) return false;
        return parent->precedence >= 4500 || parent->side == SIZE_MAX;
    }
    if (h == SYM_Or && head_is(e, SYM_And)) return true;
    if (h == SYM_Not && head_is(e, SYM_Not)) return l->traditional;
    if ((h == SYM_Factorial || h == SYM_Factorial2) &&
        (head_is(e,SYM_Factorial) || head_is(e,SYM_Factorial2))) return true;
    if ((h == SYM_Power || h == SYM_Factorial || h == SYM_Factorial2) &&
        head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* idx = root_index(e->data.function.args[1]);
        if (idx && integer(idx,2)) return false;
    }
    if (h == SYM_Times || h == SYM_Power || h == SYM_Factorial || h == SYM_Part ||
        h == SYM_Derivative || !h) {
        Expr* pos = NULL;
        if (print_extract_negative(e, &pos)) {
            expr_free(pos);
            return h != SYM_Times || parent->side != 0 || l->traditional;
        }
    }
    if (prec != parent->precedence) return prec < parent->precedence;
    if (h && head_is(e,SYM_Plus) && named_infix(h)) return true;
    if (h == SYM_Rule || h == SYM_RuleDelayed || h == SYM_Set || h == SYM_SetDelayed)
        return parent->side == 0;
    if (h == SYM_Plus || (h && head_is(e,h) && (h == SYM_CompoundExpression ||
        h == SYM_And || h == SYM_Or || h == SYM_Alternatives || h == SYM_StringJoin ||
        h == SYM_NonCommutativeMultiply || box_named_flat(h)))) return true;
    return h == SYM_Power || h == SYM_Dot || h == SYM_Times ||
           h == SYM_Equal || h == SYM_Unequal || h == SYM_Less || h == SYM_Greater ||
           h == SYM_LessEqual || h == SYM_GreaterEqual || h == SYM_Inequality;
}

static int box_precedence(Expr* e) {
    int prec = print_expr_precedence(e);
    if (prec == 9500 && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (!strcmp(h,"ApplyTo")) return 500;
        const U8CharInfo* ci = named_infix(h);
        if (ci) prec = ci->prec;
    }
    return prec;
}

/* Boxes written by a user rule. A row may contain an infix operator at any
 * precedence, and a script or fraction raised to a power needs a boundary. */
static Expr* custom_operand(Expr* custom, const Parent* parent) {
    if (!parent) return custom;
    bool base = parent->head == SYM_Power && parent->side == 0;
    return head_is(custom,SYM_RowBox) ||
           (base && (head_is(custom,SYM_SuperscriptBox) || head_is(custom,SYM_SubsuperscriptBox) ||
                     head_is(custom,SYM_FractionBox))) ? group(custom) : custom;
}

/* The boxes a user's MakeBoxes or Format rule gives e, or NULL when no rule
 * applies and the built-in layout stands. */
static Expr* user_boxes(Layout* l, Expr* e, const Parent* parent) {
    if (symtab_format_value_count && l->rewrites == FORMAT_DEPTH_LIMIT)
        mth_message("Format", "forml", "Recursion depth limit $RecursionLimit exceeded while formatting output.");
    if (symtab_format_value_count && l->rewrites < FORMAT_DEPTH_LIMIT) {
        Expr* request = BOX(SYM_MakeBoxes, expr_copy(e), expr_new_symbol(l->form));
        Expr* custom = print_box_rule(request);
        expr_free(request);
        if (custom) return custom_operand(custom,parent);
        Expr* replacement = print_form_format_rewrite(e, l->form);
        if (!replacement) replacement = print_form_format_rewrite(e, NULL);
        if (replacement) {
            if (!expr_eq(e, replacement)) {
                l->rewrites++;
                Expr* b = walk(l, replacement, parent);
                l->rewrites--;
                expr_free(replacement);
                return b;
            }
            mth_message("Format", "forml", "The format rule returned its input.");
            expr_free(replacement);
        }
    }
    /* An untagged MakeBoxes[lhs, form] := boxes is a DownValue of MakeBoxes.
     * It supplies the boxes for e wherever e occurs, as a tagged rule does,
     * and for the one-argument MakeBoxes[e] (form StandardForm). */
    if (l->rewrites < FORMAT_DEPTH_LIMIT && symtab_get_down_values(SYM_MakeBoxes)) {
        Expr* request = BOX(SYM_MakeBoxes, expr_copy(e), expr_new_symbol(l->form));
        int library = g_eval_library;
        Expr* rewritten = apply_down_values(request);
        expr_free(request);
        if (rewritten) {
            Expr* custom = evaluate(rewritten);
            g_eval_library = library;
            expr_free(rewritten);
            return custom_operand(custom,parent);
        }
    }
    return NULL;
}

static Expr* walk(Layout* l, Expr* e, const Parent* parent) {
    MTH_STACK_CHECK();
    Expr* custom = user_boxes(l,e,parent);
    if (custom) return custom;
    const NotationRule* notation = notation_rules ? notation_writer(e) : NULL;
    if (notation && notation->kind == NOTATION_COORDINATE)
        return expr_copy(notation->visual);
    if (notation) {
        Expr** a = e->data.function.args;
        const char* h = notation->head;
        int p = notation->precedence;
        Expr* token = text(notation->token);
        Expr* result;
        if (notation->kind == NOTATION_PREFIX) {
            result = ROW(token,operand(l,a[0],h,p,1));
        } else if (notation->kind == NOTATION_SUPERSCRIPT) {
            result = BOX(SYM_SuperscriptBox,operand(l,a[0],h,p+1,0),token);
        } else if (notation->kind == NOTATION_INFIX || notation->kind == NOTATION_NEIGHBOUR) {
            result = ROW(operand(l,a[0],h,p,0),token,operand(l,a[1],h,p+1,1));
        } else {
            return delimit(l,token,a,e->data.function.arg_count,
                           text(notation->kind == NOTATION_ANGLE ? ">" : ")"));
        }
        return parent && parent->precedence > p ? group(result) : result;
    }
    int prec = box_precedence(e);
    Expr* b = e->type == EXPR_FUNCTION ? function_box(l,e,prec) :
              l->numbers ? number_box(e,l->numbers) : atom(e);
    /* Wrap the complete tag or style, using the visible content for
     * grouping. A held, unrecognized directive still prints as a call. */
    Expr* visible = b;
    while (parent && e->type == EXPR_FUNCTION && e->data.function.arg_count &&
           visible->type == EXPR_FUNCTION && visible->data.function.arg_count &&
           (((head_is(e,SYM_HoldForm) || head_is(e,SYM_NumberForm) ||
                        head_is(e,intern_symbol("PaddedForm")) || head_is(e,intern_symbol("DisplayForm"))) &&
                       head_is(visible,SYM_TagBox)) ||
                      ((head_is(e,SYM_Style) || head_is(e,intern_symbol("Invisible"))) &&
                       head_is(visible,intern_symbol("StyleBox"))))) {
        e = e->data.function.args[0];
        visible = visible->data.function.args[0];
        prec = box_precedence(e);
    }
    if (visible != b && head_is(visible,SYM_FractionBox) && head_is(b,intern_symbol("StyleBox")))
        return b;
    if (parent && head_is(e,intern_symbol("Interpretation")) &&
        head_is(visible,intern_symbol("InterpretationBox")) && e->data.function.arg_count >= 2) {
        Expr* display = e->data.function.args[0];
        return needs_parentheses(l,display,box_precedence(display),parent) ? group(b) : b;
    }
    if (parent && (parent->head == SYM_PatternTest || parent->head == SYM_Unset) &&
        head_is(visible,SYM_RowBox) && prec == 9500 && e->type == EXPR_FUNCTION) return group(b);
    bool script_base = parent && (parent->head == SYM_Power || parent->head == SYM_Conjugate ||
                        parent->head == SYM_Transpose || parent->head == SYM_ConjugateTranspose ||
                        parent->head == SYM_SuperscriptBox);
    if (parent && head_is(e,intern_symbol("Tooltip")) && head_is(visible,SYM_TagBox) &&
        (!parent->head || parent->head == SYM_Part || parent->head == SYM_PatternTest ||
         parent->head == SYM_Unset)) return group(b);
    if (parent && (head_is(e,intern_symbol("RawBoxes")) || lb_is_box(e))) {
        if (script_base && (head_is(visible,SYM_FractionBox) || head_is(visible,SYM_SuperscriptBox)))
            return group(b);
        if (head_is(visible,SYM_RowBox) && parent->precedence >= 4500) return group(b);
    }
    /* A script on the function name, as in log_b^n(x), leaves the
     * application free of an outer exponent. */
    if (parent && parent->head != SYM_Unset && parent->head != SYM_PatternTest &&
        head_is(e,SYM_Power) && e->data.function.arg_count == 2) {
        if (head_is(visible,SYM_SuperscriptBox) && !script_base) return b;
        if (l->traditional && head_is(visible,SYM_RowBox) && visible->data.function.arg_count == 1) {
            Expr* list = visible->data.function.args[0];
            if (list_size(list,4) && (head_is(list->data.function.args[0],SYM_SubsuperscriptBox) ||
                                      head_is(list->data.function.args[0],SYM_SuperscriptBox))) return b;
        }
    }
    if (script_base &&
        (head_is(e,intern_symbol("Superscript")) || head_is(e,SYM_Inverse) ||
         (head_is(e,SYM_Conjugate) && l->traditional) || head_is(e,SYM_Transpose) ||
         head_is(e,SYM_ConjugateTranspose) || head_is(e,intern_symbol("SuperStar")) ||
         (head_is(visible,SYM_FractionBox) && (head_is(e,SYM_D) || head_is(e,SYM_Dt))))) return group(b);
    /* The piecewise grid carries SyntaxForm -> Equal. Comparisons and
     * edge operators need a visible boundary on either side. */
    if (parent && head_is(e,SYM_Piecewise) && head_is(visible,SYM_TagBox)) {
        const char* h = parent->head;
        if (parent->precedence >= 3200 || h == SYM_DirectedEdge || h == SYM_UndirectedEdge)
            return group(b);
        return b;
    }
    return needs_parentheses(l, e, prec, parent) ? group(b) : b;
}

/* A second copy of the boxes would also be edited by ReplaceAll. Instead
 * record a portable digest of both trees and the form. This is an edit
 * detector only. It does not authenticate the source of a box. */
typedef struct {
    uint8_t* data;
    size_t len;
    size_t cap;
} BoxBytes;

static bool box_bytes(BoxBytes* b, const void* p, size_t n) {
    if (n > SIZE_MAX - b->len) return false;
    size_t end = b->len+n;
    if (end > b->cap) {
        size_t cap = b->cap ? b->cap : 256;
        while (cap < end && cap <= SIZE_MAX/2) cap *= 2;
        b->cap = cap < end ? end : cap;
        b->data = mth_xrealloc(b->data,b->cap);
    }
    memcpy(b->data+b->len,p,n);
    b->len = end;
    return true;
}

static bool box_word(BoxBytes* b, uint64_t u) {
    uint8_t bytes[8];
    for (int i = 7; i >= 0; i--, u >>= 8) bytes[i] = (uint8_t)u;
    return box_bytes(b,bytes,8);
}

static bool box_bigint(BoxBytes* b, const mpz_t z) {
    char* s = mpz_get_str(NULL,10,z);
    if (!s) return false;
    bool ok = box_bytes(b,s,strlen(s)+1);
    mth_gmp_str_free(s);
    return ok;
}

/* Version 1 uses one-byte type tags, NUL-terminated UTF-8 or decimal
 * integers, and big-endian 64-bit words. Never print or evaluate a node. */
static bool box_encode(BoxBytes* b, Expr* e) {
    MTH_STACK_CHECK();
    switch (e->type) {
    case EXPR_FUNCTION:
        if (!box_bytes(b,"F",1) || !box_word(b,e->data.function.arg_count) ||
            !box_encode(b,e->data.function.head)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!box_encode(b,e->data.function.args[i])) return false;
        return true;
    case EXPR_SYMBOL:
        return box_bytes(b,"S",1) && box_bytes(b,e->data.symbol.name,strlen(e->data.symbol.name)+1);
    case EXPR_STRING:
        return box_bytes(b,"T",1) && box_bytes(b,e->data.string,strlen(e->data.string)+1);
    case EXPR_INTEGER: {
        char s[32];
        snprintf(s,sizeof s,"%lld",(long long)e->data.integer);
        return box_bytes(b,"I",1) && box_bytes(b,s,strlen(s)+1);
    }
    case EXPR_BIGINT:
        return box_bytes(b,"I",1) && box_bigint(b,e->data.bigint);
    case EXPR_REAL: {
        uint64_t bits;
        if (sizeof bits != sizeof e->data.real) return false;
        memcpy(&bits,&e->data.real,sizeof bits);
        return box_bytes(b,"R",1) && box_word(b,bits);
    }
#ifdef USE_MPFR
    case EXPR_MPFR: {
        if (!mpfr_number_p(e->data.mpfr)) return false;
        mpz_t m;
        mpz_init(m);
        mpfr_exp_t exp = mpfr_get_z_2exp(m,e->data.mpfr);
        bool ok = box_bytes(b,mpfr_signbit(e->data.mpfr) ? "m" : "M",1) &&
                  box_word(b,(uint64_t)mpfr_get_prec(e->data.mpfr)) &&
                  box_word(b,mpz_sgn(m) ? (uint64_t)exp : 0) && box_bigint(b,m);
        mpz_clear(m);
        return ok;
    }
#endif
    case EXPR_NDARRAY: {
        if (!is_packed_list(e)) return false;
        Expr* list = ndarray_to_nested_list(e);
        bool ok = list && box_encode(b,list);
        expr_free(list);
        return ok;
    }
    default:
        return false;  /* Opaque and mutable objects have no stable encoding. */
    }
}

bool box_fingerprint(Expr* visible, Expr* source, bool traditional, char out[65]) {
    BoxBytes b = {0};
    uint8_t digest[HASH_DIGEST_MAX];
    bool ok = box_bytes(&b,traditional ? "B1T" : "B1S",3) &&
              box_encode(&b,visible) && box_encode(&b,source) &&
              hash_digest("SHA256",b.data,b.len,digest) == 32;
    free(b.data);
    if (!ok) return false;
    static const char hex[] = "0123456789abcdef";
    for (int i = 0; i < 32; i++) {
        out[2*i] = hex[digest[i] >> 4];
        out[2*i+1] = hex[digest[i] & 15];
    }
    out[64] = 0;
    return true;
}

static Expr* with_original(Expr* visible, Expr* original, bool traditional, const char* name) {
    char fingerprint[65];
    if (!box_fingerprint(visible,original,traditional,fingerprint)) {
        mth_message(name,"boxfmt","Cannot preserve an expression containing an unsupported object.");
        expr_free(visible);
        return NULL;
    }
    Expr* data = BOX("InterpretationBox",visible,expr_copy(original),
                     option("AutoDelete",expr_new_symbol(SYM_True)));
    return BOX(SYM_TagBox,data,BOX(BOX_ORIGINAL_TAG,text(fingerprint)));
}

static Expr* preservation_setting(Expr* rule) {
    if ((!head_is(rule,SYM_Rule) && !head_is(rule,SYM_RuleDelayed)) ||
        rule->data.function.arg_count != 2 ||
        !symbol_named(rule->data.function.args[0],BOX_KEEP_OPTION)) return NULL;
    return rule->data.function.args[1];
}

bool boxes_handles_layout(Expr* call) {
    size_t n = call->data.function.arg_count;
    Expr** a = call->data.function.args;
    if ((n == 2 || n == 3) && preservation_setting(a[n-1])) n--;
    return n == 1 || (n == 2 && (symbol_named(a[1],SYM_StandardForm) ||
                                 symbol_named(a[1],SYM_TraditionalForm)));
}

static Expr* layout(Expr* request, bool evaluated) {
    const char* name = evaluated ? "ToBoxes" : "MakeBoxes";
    size_t n = request->data.function.arg_count;
    Expr** a = request->data.function.args;
    Expr* setting = n == 2 || n == 3 ? preservation_setting(a[n-1]) : NULL;
    if (setting) n--;
    if (n != 1 && n != 2) {
        mth_message(name, "argt", "%s expects an expression, an optional form and an optional setting.", name);
        return NULL;
    }
    if (!setting) {
        Expr* opts = symtab_get_options(name);
        if (opts && list_size(opts,1)) setting = preservation_setting(opts->data.function.args[0]);
    }
    bool preserve = symbol_named(setting,SYM_True);
    if (setting && !preserve && !symbol_named(setting,SYM_False)) {
        mth_message(name, "opttf", "Expected True or False for " BOX_KEEP_OPTION ".");
        return NULL;
    }
    const char* form = n == 1 ? SYM_StandardForm :
        a[1]->type == EXPR_SYMBOL ? a[1]->data.symbol.name : NULL;
    if (form != SYM_StandardForm && form != SYM_TraditionalForm) {
        mth_message(evaluated ? "ToBoxes" : "MakeBoxes", "boxfmt",
                    "Expected StandardForm or TraditionalForm as the box format.");
        return NULL;
    }
    Layout l = {form, form == SYM_TraditionalForm, evaluated, 0, false, evaluated, NULL};
    Expr* b = walk(&l, a[0], 0);
    if (preserve) {
        b = with_original(b,a[0],l.traditional,name);
        if (!b) return NULL;
    }
    return evaluated && l.traditional ? BOX(SYM_FormBox, b, expr_new_symbol(form)) : b;
}

Expr* boxes_make(Expr* call) { return layout(call, false); }

Expr* boxes_user_display(const Expr* e, const char* form, BoxContext context) {
    if (e->type != EXPR_SYMBOL && e->type != EXPR_FUNCTION) return NULL;
    if (!symtab_format_value_count && !symtab_get_down_values(SYM_MakeBoxes)) return NULL;
    static const int prec[] = {0, 3500, 4500, 6500};
    const char* const heads[] = {NULL, SYM_Plus, SYM_Times, SYM_Power};
    Parent parent = {heads[context], prec[context], 0};
    Layout l = {form, form == SYM_TraditionalForm, true, 0, false, true, NULL};
    return user_boxes(&l,(Expr*)e,context == BOX_CONTEXT_NONE ? NULL : &parent);
}
Expr* builtin_toboxes(Expr* call) { return layout(call, true); }

Expr* builtin_makeexpression(Expr* call) {
    size_t n = call->data.function.arg_count;
    if (n != 1 && n != 2) return NULL;
    Expr** a = call->data.function.args;
    if (n == 2 && a[1]->type != EXPR_SYMBOL) return NULL;
    const char* form = n == 2 ? a[1]->data.symbol.name : SYM_StandardForm;
    if (form != SYM_StandardForm && form != SYM_TraditionalForm) return NULL;
    /* A formatted tag cannot be the upper mark of an OverscriptBox.
     * The diagnostic retains the script and the parsed base. */
    if (head_is(a[0],SYM_OverscriptBox) && a[0]->data.function.arg_count == 2) {
        Expr** pair = a[0]->data.function.args;
        if (head_is(pair[1],SYM_TagBox) && pair[1]->data.function.arg_count >= 2) {
            Expr* layout = pair[1]->data.function.args[0];
            if (head_is(pair[1]->data.function.args[1],SYM_Function) ||
                head_is(layout,SYM_GridBox) || head_is(layout,SYM_SuperscriptBox) ||
                (head_is(layout,SYM_RowBox) && layout->data.function.arg_count == 1 &&
                 list_size(layout->data.function.args[0],5) &&
                 head_is(layout->data.function.args[0]->data.function.args[2],SYM_GridBox))) {
                int reading = notation_set_reading(1);
                Expr* base = lb_read_boxes(pair[0],form,false);
                notation_set_reading(reading);
                if (base) return BOX(SYM_ErrorBox,BOX(SYM_OverscriptBox,base,expr_copy(pair[1])));
            }
        }
    }
    /* MakeExpression is a user-facing reader: it honours Notation. */
    int reading = notation_set_reading(1);
    Expr* diagnostic = NULL;
    Expr* result = lb_read_boxes_checked(a[0],form,false,&diagnostic);
    notation_set_reading(reading);
    if (!result) return BOX(SYM_ErrorBox,diagnostic);
    return BOX(SYM_HoldComplete, result);
}
