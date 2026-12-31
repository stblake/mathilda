/* linear_boxes.c -- linear box syntax, \!\( ... \), as input.
 *
 * The reference lets a box structure be written inline: \( ... \) groups box
 * text, \* introduces a box expression, and the optional \! in front asks for
 * the boxes to be read as the expression they display.  FeynCalc's tests use
 * it for powers and fractions copied out of a notebook:
 *
 *     \!\(\*SuperscriptBox[\(mb\), \(2\)]\) - \!\(\*FractionBox[\(1\), \(2\)]\)
 *
 * is mb^2 - 1/2.  Mathilda has no box language, so a group is lowered straight
 * to InputForm text, which the ordinary parser then reads:
 *   - plain text in a group is copied, and a nested \( X \) becomes ( X );
 *   - \*Box[...] is parsed as an expression whose \( X \) arguments are box
 *     strings, and is lowered by box_to_text;
 *   - the infix box escapes build the same boxes inline and are lowered to
 *     the expressions those boxes stand for:
 *         a\^b     SuperscriptBox     a^b
 *         a\_b     SubscriptBox       Subscript[a, b]
 *         a\_b\%c  SubsuperscriptBox  Subscript[a, b]^c   (also a\^c\%b)
 *         a\&b     OverscriptBox      Overscript[a, b]
 *         a\+b     UnderscriptBox     Underscript[a, b]
 *         a\+b\%c  UnderoverscriptBox Underoverscript[a, b, c]  (a\&c\%b)
 *         a\/b     FractionBox        a/b
 *         \@a      SqrtBox            Sqrt[a]
 *         \@a\%n   RadicalBox         a^(1/n)
 * The lowering is recursive, so a box inside a box inside a group works.
 *
 * The escapes are operators over box OPERANDS: one primary token (a symbol,
 * number, string, slot, bracketed or \( \) group, \*Box) together with its
 * postfix forms (f[x], x[[1]], x', x!, f@x).  Tightest first:
 *     \& \+   then  \_   then  \^   then  \@ (prefix)   then  \/
 * The script operators group to the right (a\^b\^c is a^(b^c)), \/ to the
 * left (a\/b\/c is (a/b)/c), and every one is tighter than the ordinary
 * operators around it: a b\/c d is a (b/c) d, -x\^2 is -(x^2).  A right
 * operand may carry a sign (x\^-1, x\/-y, \@-x).  An operand that is a bare
 * \( \) group contributes its contents (x\_\(i,j\) is Subscript[x, i, j]).
 */

#include "notation.h"
#include "linear_boxes.h"
#include "boxes.h"
#include "stack_guard.h"
#include "common.h"
#include "parse.h"
#include "expr.h"
#include "print.h"
#include "utf8.h"
#include "sym_names.h"
#include "sym_intern.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

/* The box control escapes and their private-use code points (the reference's
 * ToCharacterCode["\!\(\)\*\@\^\&\%\+\/\_\`"]). */
static const struct { char c; uint32_t cp; const char* esc; } LB_ESC[] = {
    { '!', 0xF7C1, "\\!" }, { '(', 0xF7C9, "\\(" }, { ')', 0xF7C0, "\\)" },
    { '*', 0xF7C8, "\\*" }, { '@', 0xF7C2, "\\@" }, { '^', 0xF7C6, "\\^" },
    { '&', 0xF7C7, "\\&" }, { '%', 0xF7C5, "\\%" }, { '+', 0xF7CB, "\\+" },
    { '/', 0xF7CC, "\\/" }, { '_', 0xF7CA, "\\_" }, { '`', 0xF7CD, "\\`" },
};
#define LB_NESC (sizeof LB_ESC / sizeof LB_ESC[0])

uint32_t lb_escape_cp(char c) {
    for (size_t i = 0; i < LB_NESC; i++) if (LB_ESC[i].c == c) return LB_ESC[i].cp;
    return 0;
}

const char* lb_cp_escape(uint32_t cp) {
    for (size_t i = 0; i < LB_NESC; i++) if (LB_ESC[i].cp == cp) return LB_ESC[i].esc;
    return NULL;
}

/* The box control character at p, in either spelling: its ASCII letter
 * ('(' for \( or U+F7C9, ...) with its length in *len; 0 otherwise. */
static char lb_ctl(const char* p, size_t* len) {
    if (p[0] == '\\' && p[1]) {
        for (size_t i = 0; i < LB_NESC; i++)
            if (LB_ESC[i].c == p[1]) { *len = 2; return p[1]; }
        return 0;
    }
    if ((unsigned char)p[0] == 0xEF) {           /* U+F7xx is EF 9E/9F xx */
        size_t n = 0, i = 0;
        while (n < 3 && p[n]) n++;
        uint32_t cp = u8_decode(p, n, &i);
        for (size_t k = 0; k < LB_NESC; k++)
            if (LB_ESC[k].cp == cp) { *len = i; return LB_ESC[k].c; }
    }
    return 0;
}

size_t lb_group_open(const char* p) {
    size_t a = 0, b = 0;
    char c = lb_ctl(p, &a);
    if (c == '(') return a;
    if (c == '!' && lb_ctl(p + a, &b) == '(') return a + b;
    return 0;
}

/* ---- a growable text buffer ---- */
typedef struct { char* s; size_t n, cap; bool oom; } Buf;

static void buf_add(Buf* b, const char* s, size_t n) {
    if (b->oom) return;
    if (b->n + n + 1 > b->cap) {
        size_t cap = b->cap ? b->cap : 64;
        while (cap < b->n + n + 1) cap *= 2;
        char* t = realloc(b->s, cap);
        if (!t) { b->oom = true; return; }
        b->s = t; b->cap = cap;
    }
    memcpy(b->s + b->n, s, n);
    b->n += n;
    b->s[b->n] = '\0';
}
static void buf_str(Buf* b, const char* s) { buf_add(b, s, strlen(s)); }

/* Past the string literal opening at p (p[0] == '"'), or NULL if unclosed. */
static const char* skip_string(const char* p) {
    for (p++; *p; p++) {
        if (*p == '\\' && p[1]) { p++; continue; }
        if (*p == '"') return p + 1;
    }
    return NULL;
}

/* Past the \) matching the group whose content starts at p, with the content's
 * end in *cend; NULL if unbalanced. */
static const char* group_close(const char* p, const char** cend) {
    int depth = 1;
    while (*p) {
        size_t l = 0;
        char c = lb_ctl(p, &l);
        if (c == '(') { depth++; p += l; continue; }
        if (c == ')') {
            if (--depth == 0) { *cend = p; return p + l; }
            p += l; continue;
        }
        if (*p == '"') { p = skip_string(p); if (!p) return NULL; continue; }
        p++;
    }
    return NULL;
}

static bool group_text(const char* p, const char* end, Buf* out);

/* Direct box input: parse only individual leaves. RowBox boundaries carry
 * syntax (notably adjacent symbol tokens); joining the strings loses it.
 * Each successful read owns its result, which is still unevaluated. */
typedef struct {
    bool traditional;
    bool strip_style;
    Expr* parent;       /* Borrowed, only while its child is being read. */
    Expr** diagnostic;  /* Optional, owned marked copy of that parent. */
} ReadMode;

static Expr* read_box(Expr* box, ReadMode mode);
static Expr* read_operand(Expr* box, ReadMode mode, bool* callable);

static Expr* tree(const char* head, Expr** v, size_t n) {
    return expr_new_function(expr_new_symbol(head), v, n);
}
#define TREE(h, ...) tree(h, (Expr*[]){__VA_ARGS__}, sizeof((Expr*[]){__VA_ARGS__})/sizeof(Expr*))

static bool token(Expr* e, const char* s) {
    return e->type == EXPR_STRING && !strcmp(e->data.string, s);
}

static bool empty_token(Expr* e) {
    if (e->type != EXPR_STRING) return false;
    const char* s = e->data.string;
    return !s[strspn(s," \t\r\n")];
}

/* An empty string can be a missing expression. A typed space is layout. */
static bool row_space(Expr* e) {
    return e->type == EXPR_STRING && *e->data.string && empty_token(e);
}

static size_t prime_order(Expr* e) {
    if (e->type != EXPR_STRING || e->data.string[0] != '\'') return 0;
    size_t n = strspn(e->data.string,"'");
    return e->data.string[n] ? 0 : n;
}

static bool mark(Expr* e, const char* name) {
    if (e->type != EXPR_STRING) return false;
    size_t n = strlen(e->data.string), i = 0;
    if (!n) return false;
    uint32_t cp = u8_decode(e->data.string, n, &i);
    return i == n && (long)cp == u8_named_char(name, strlen(name));
}

static Expr* quotient(Expr* a, Expr* b) {
    Expr* inv = TREE(SYM_Power, b, expr_new_integer(-1));
    if (box_extend_row(&a, SYM_Times, inv)) return a;
    return TREE(SYM_Times, a, inv);
}

static Expr* negative(Expr* x) {
    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) {
        Expr* r = print_negate_integer(x);
        expr_free(x);
        return r;
    }
    if (x->type == EXPR_REAL) {
        Expr* r = expr_new_real(-x->data.real);
        expr_free(x);
        return r;
    }
#ifdef USE_MPFR
    if (x->type == EXPR_MPFR) {
        Expr* r = expr_new_mpfr_bits(mpfr_get_prec(x->data.mpfr));
        mpfr_neg(r->data.mpfr,x->data.mpfr,MPFR_RNDN);
        expr_free(x);
        return r;
    }
#endif
    return TREE(SYM_Times, expr_new_integer(-1), x);
}

static Expr* list_contents(Expr* e) {
    if (!head_is(e, SYM_RowBox) || e->data.function.arg_count != 1) return NULL;
    Expr* list = e->data.function.args[0];
    return head_is(list, SYM_List) ? list : NULL;
}

static void release_args(Expr** a, size_t n) {
    for (size_t i = 0; i < n; i++) expr_free(a[i]);
    free(a);
}

/* Apply an owned head to a possibly nested comma row. The optional first
 * argument belongs to Part and Subscript, whose base sits outside the row. */
static Expr* application(Expr* head, Expr* first, Expr** v, size_t n, ReadMode mode) {
    Expr* list = n == 1 ? list_contents(v[0]) : NULL;
    if (list && list->data.function.arg_count > 1) {
        Expr** items = list->data.function.args;
        size_t len = list->data.function.arg_count, i = 1;
        while (i < len && row_space(items[i])) i++;
        if (i < len && token(items[i], ",")) {
            n = len;
            v = items;
        }
    }
    /* A sole blank between delimiters means no arguments. Between
     * commas the same token denotes a missing argument instead. */
    if (n == 1 && empty_token(v[0]) && mode.parent && head_is(mode.parent,SYM_RowBox))
        n = 0;
    Expr** args = malloc((n+1)*sizeof(*args));
    if (!args) {
        expr_free(head);
        if (first) expr_free(first);
        return NULL;
    }
    size_t count = 0;
    if (first) args[count++] = first;
    for (size_t i = 0; i < n;) {
        /* A trailing slot after a comma is still an argument. */
        while (i+1 < n && row_space(v[i])) i++;
        Expr* arg = empty_token(v[i]) ? expr_new_symbol(SYM_Null) : read_box(v[i], mode);
        if (!arg) goto fail;
        args[count++] = arg;
        i++;
        while (i < n && row_space(v[i])) i++;
        if (i == n) break;
        if (!token(v[i],",") || ++i == n) goto fail;
    }
    Expr* result = expr_new_function(head, args, count);
    free(args);
    return result;
fail:
    expr_free(head);
    release_args(args, count);
    return NULL;
}

typedef struct {
    Expr** tokens;
    size_t n, pos;
    ReadMode mode;
    bool callable; /* A nested row must distinguish f[x] from a product or sum. */
} RowReader;

/* Whitespace and two adjacent operands both denote a product. */
static const char* infix(Expr* e, int* prec, bool* right) {
    if (mark(e,"RightArrow")) {
        const U8CharInfo* ci = u8_char_class(0x2192);
        *prec = ci->prec;
        *right = ci->assoc == U8A_RIGHT;
        return intern_symbol(ci->head);
    }
    if (mark(e, "LongEqual") || mark(e, "Equal")) return box_operator("==", prec, right);
    if (mark(e, "NotEqual")) return box_operator("!=", prec, right);
    if (mark(e, "And")) return box_operator("&&", prec, right);
    if (mark(e, "Or")) return box_operator("||", prec, right);
    if (mark(e, "LessEqual")) return box_operator("<=", prec, right);
    if (mark(e, "GreaterEqual")) return box_operator(">=", prec, right);
    if (mark(e, "Rule")) return box_operator("->", prec, right);
    if (mark(e, "RuleDelayed")) return box_operator(":>", prec, right);
    if (row_space(e)) return box_operator("*", prec, right);
    return e->type == EXPR_STRING ? box_operator(e->data.string, prec, right) : NULL;
}

static Expr* read_infix(RowReader* r, int limit);

static bool take_token(RowReader* r, const char* s) {
    if (r->pos == r->n || !token(r->tokens[r->pos],s)) return false;
    r->pos++;
    return true;
}

static bool row_end(Expr* e) {
    return token(e,",") || token(e,")") || token(e,"]") || token(e,"]]") ||
           token(e,"}") || token(e,"|>");
}

/* The formatter normally groups each argument. An edited row can instead
 * contain a complete sequence of delimiter tokens. The current group owns
 * its commas and closing token, even inside another call or product. */
static Expr* read_group(RowReader* r, Expr* head, Expr* first, const char* close) {
    size_t n = 0, cap = 4;
    Expr** args = malloc(cap * sizeof(*args));
    if (!args) {
        expr_free(head);
        if (first) expr_free(first);
        return NULL;
    }
    if (first) args[n++] = first;
    if (r->pos+1 < r->n && empty_token(r->tokens[r->pos]) &&
        token(r->tokens[r->pos+1],close)) r->pos++;
    if (!take_token(r,close)) {
        for (;;) {
            if (r->pos == r->n) goto fail;
            if (n == cap) {
                cap *= 2;
                Expr** more = realloc(args,cap * sizeof(*args));
                if (!more) goto fail;
                args = more;
            }
            if (empty_token(r->tokens[r->pos]) && r->pos+1 < r->n &&
                (token(r->tokens[r->pos+1],",") || token(r->tokens[r->pos+1],close))) r->pos++;
            Expr* t = r->tokens[r->pos];
            Expr* item = token(t,",") || token(t,close)
                       ? expr_new_symbol(SYM_Null) : read_infix(r,0);
            if (!item) goto fail;
            args[n++] = item;
            if (take_token(r,close)) break;
            if (!take_token(r,",")) goto fail;
        }
    }
    Expr* result = expr_new_function(head,args,n);
    free(args);
    return result;
fail:
    expr_free(head);
    release_args(args,n);
    return NULL;
}

/* Leave pre-grouped calls and traditional display conventions alone. */
static bool grouped_arguments(Expr** v, size_t n) {
    if (n && !(n % 2)) return false;
    for (size_t i = 0; i < n; ++i) {
        if (i % 2) {
            if (!token(v[i],",")) return false;
        } else if (row_end(v[i]) || token(v[i],"(") || token(v[i],"[") ||
                   token(v[i],"{") || token(v[i],"<|")) return false;
    }
    return true;
}

/* Only bracketed grids need this restriction. A plain GridBox can
 * still carry ragged display rows. Check the boxes before reading cells. */
static bool rectangular_grid(const Expr* grid) {
    if (!head_is(grid,SYM_GridBox) || !grid->data.function.arg_count) return false;
    const Expr* rows = grid->data.function.args[0];
    if (!head_is(rows,SYM_List) || !rows->data.function.arg_count) return false;
    size_t width = 0;
    for (size_t i = 0; i < rows->data.function.arg_count; i++) {
        const Expr* row = rows->data.function.args[i];
        if (!head_is(row,SYM_List) || !row->data.function.arg_count) return false;
        if (i && row->data.function.arg_count != width) return false;
        width = row->data.function.arg_count;
    }
    return true;
}

/* Also used before spaces inside the brackets have been removed. */
static bool bracketed_grid(Expr** v, size_t n) {
    if (!notation_read_rules() || n < 3 || !token(v[0],"[") || !notation_reader("[")) return false;
    size_t i = 1;
    while (i < n && row_space(v[i])) i++;
    if (i == n || !head_is(v[i],SYM_GridBox)) return false;
    i++;
    while (i < n && row_space(v[i])) i++;
    return i < n && token(v[i],"]");
}

static Expr* read_infix(RowReader* r, int limit) {
    MTH_STACK_CHECK();
    if (r->pos == r->n) return NULL;
    size_t start = r->pos++;
    Expr* token0 = r->tokens[start];
    Expr* left;
    bool callable = false;
    if (bracketed_grid(r->tokens+start,r->n-start)) {
        if (!rectangular_grid(r->tokens[r->pos])) return NULL;
        left = read_box(r->tokens[r->pos],r->mode);
        r->pos += 2;
    } else if (token(token0, "-") || token(token0, "!") || mark(token0, "Not")) {
        int prec;
        bool right;
        bool neg = token(token0, "-");
        box_operator(neg ? "*" : "&&", &prec, &right);
        left = read_infix(r, prec+1);
        if (!left) return NULL;
        left = neg ? negative(left) : TREE(SYM_Not, left);
    } else if (token(token0,"(")) {
        left = read_infix(r,0);
        if (!left) return NULL;
        if (!take_token(r,")")) { expr_free(left); return NULL; }
    } else if (token(token0,"{")) {
        left = read_group(r,expr_new_symbol(SYM_List),NULL,"}");
    } else if (token(token0,"<|")) {
        left = read_group(r,expr_new_symbol(SYM_Association),NULL,"|>");
    } else if (row_end(token0) || token(token0,"[") || token(token0,"[[")) return NULL;
    else left = read_operand(token0, r->mode, &callable);
    if (!left) return NULL;
    bool bare = false;
    while (r->pos < r->n) {
        int prec;
        bool right;
        Expr* tok = r->tokens[r->pos];
        if (row_end(tok)) break;
        size_t primes = prime_order(tok);
        if (primes) {
            size_t order = 0;
            do {
                order += primes;
                r->pos++;
            } while (r->pos < r->n && (primes = prime_order(r->tokens[r->pos])));
            Expr* d = TREE(SYM_Derivative,expr_new_integer(order));
            left = expr_new_function(d,&left,1);
            bare = false;
            callable = true;
            continue;
        }
        /* Traditional calls are complete, grouped rows (see read_row).
         * Inside a flat expression a parenthesis starts another factor. */
        bool part = token(tok,"[[");
        /* A grid after a factor starts an implicit product. A typed
         * space is already an explicit separator, even after a name. */
        bool factor = !callable && bracketed_grid(r->tokens+r->pos,r->n-r->pos);
        if (part || (token(tok,"[") && !factor)) {
            r->pos++;
            if (part) left = read_group(r,expr_new_symbol(SYM_Part),left,"]]");
            /* In f[[grid]], the inner brackets can start the first
             * argument. A single "[[" token always means Part. */
            else if (!bracketed_grid(r->tokens+r->pos,r->n-r->pos) && take_token(r,"[")) {
                left = read_group(r,expr_new_symbol(SYM_Part),left,"]");
                if (!left) return NULL;
                if (!take_token(r,"]")) { expr_free(left); return NULL; }
            } else left = read_group(r,left,NULL,"]");
            if (!left) return NULL;
            bare = false;
            callable = true;
            continue;
        }
        const char* h = infix(tok, &prec, &right);
        bool implicit = !h;
        if (implicit) h = box_operator("*", &prec, &right);
        if (prec < limit) break;
        callable = false;
        if (!implicit) r->pos++;
        /* Factorials bind to a single factor. The lower precedence of
         * & lets the entire body accumulate before wrapping it. */
        if (h == SYM_Factorial || h == SYM_Factorial2 || token(tok,"&")) {
            left = TREE(h,left);
            bare = false;
            continue;
        }
        if (r->pos < r->n && mark(r->tokens[r->pos],"VeryThinSpace")) r->pos++;
        Expr* other = read_infix(r, prec + !right);
        if (!other) { expr_free(left); return NULL; }
        if (token(tok, "-")) other = negative(other);
        const char* ordered = NULL;
        if (notation_read_rules() && (implicit || row_space(tok) || token(tok,".")))
            ordered = notation_binary(token(tok,".") ? "." : " ");
        if (ordered) left = TREE(ordered,left,other);
        else if (token(tok,"@")) left = expr_new_function(left,&other,1);
        else if (token(tok,"//")) left = expr_new_function(other,&left,1);
        else if (h == SYM_Divide) left = quotient(left, other);
        else if (!bare || !box_extend_row(&left,h,other)) left = TREE(h, left, other);
        bare = !token(tok,"@") && !token(tok,"//");
    }
    r->callable = callable;
    return left;
}

static bool box_arity(Expr* e, const char* h, size_t n) {
    return head_is(e,h) && e->data.function.arg_count == n;
}

static Expr** row_items(Expr* e, size_t n) {
    Expr* list = list_contents(e);
    return list && list->data.function.arg_count == n ? list->data.function.args : NULL;
}

static bool integral_sign(Expr* b) {
    return mark(b,"Integral") || (box_arity(b,SYM_SubsuperscriptBox,3) &&
                                 mark(b->data.function.args[0],"Integral"));
}

/* A single row of differentials closes all the open integral signs in
 * reverse order. A separate inner integral stays inside the integrand. */
static Expr* read_integral(Expr* sign, Expr* body, ReadMode mode) {
    size_t count = 1;
    Expr* tail = body;
    Expr** pair;
    while ((pair = row_items(tail,2)) && integral_sign(pair[0])) {
        count++;
        tail = pair[1];
    }
    Expr* list = list_contents(tail);
    if (!list || list->data.function.arg_count <= count) return NULL;
    Expr** parts = list->data.function.args;
    size_t end = list->data.function.arg_count;
    Expr** first = row_items(parts[0],2);
    if (first && (mark(first[0],"DifferentialD") || mark(first[0],"CapitalDifferentialD"))) return NULL;
    Expr** v = calloc(count+1,sizeof(*v));
    if (!v) return NULL;
    v[0] = read_box(parts[0],mode);
    if (!v[0]) goto fail;
    for (size_t i = 1; i <= count; i++) {
        while (end > 1 && row_space(parts[end-1])) end--;
        if (end <= 1) goto fail;
        Expr** dx = row_items(parts[--end],2);
        if (!dx || !mark(dx[0],"DifferentialD")) goto fail;
        v[i] = read_box(dx[1],mode);
        if (!v[i]) goto fail;
        if (head_is(sign,SYM_SubsuperscriptBox)) {
            Expr* lo = read_box(sign->data.function.args[1],mode);
            Expr* hi = read_box(sign->data.function.args[2],mode);
            if (!lo || !hi) { expr_free(lo); expr_free(hi); goto fail; }
            v[i] = TREE(SYM_List,v[i],lo,hi);
        }
        if (i < count) {
            pair = row_items(body,2);
            sign = pair[0];
            body = pair[1];
        }
    }
    while (end > 1 && row_space(parts[end-1])) end--;
    if (end != 1) goto fail;
    Expr* result = tree(SYM_Integrate,v,count+1);
    free(v);
    return result;
fail:
    release_args(v,count+1);
    return NULL;
}

static bool iterator_sign(Expr* sign, const char* name) {
    return box_arity(sign,intern_symbol("UnderoverscriptBox"),3) &&
           mark(sign->data.function.args[0],name);
}

static Expr* read_iterator(Expr* sign, Expr* body, const char* name, ReadMode mode) {
    size_t count = 1;
    Expr** pair;
    Expr* tail = body;
    while ((pair = row_items(tail,2)) && iterator_sign(pair[0],name)) {
        count++;
        tail = pair[1];
    }
    Expr** v = calloc(count+1,sizeof(*v));
    if (!v) return NULL;
    v[0] = read_box(tail,mode);
    if (!v[0]) goto fail;
    for (size_t i = 1; i <= count; i++) {
        Expr** a = sign->data.function.args;
        Expr** bounds = row_items(a[1],3);
        bool lower = bounds && token(bounds[1],"=");
        Expr* var = read_box(lower ? bounds[0] : a[1],mode);
        Expr* lo = lower ? read_box(bounds[2],mode) : NULL;
        Expr* hi = read_box(a[2],mode);
        if (!var || (lower && !lo) || !hi) {
            expr_free(var); expr_free(lo); expr_free(hi); goto fail;
        }
        v[i] = lower ? TREE(SYM_List,var,lo,hi) : TREE(SYM_List,var,hi);
        if (i < count) {
            pair = row_items(body,2);
            sign = pair[0];
            body = pair[1];
        }
    }
    Expr* result = tree(name,v,count+1);
    free(v);
    return result;
fail:
    release_args(v,count+1);
    return NULL;
}

static Expr* read_limit(Expr* body, Expr* var, Expr* target, const char* direction, ReadMode mode) {
    Expr* f = read_box(body,mode);
    Expr* x = read_box(var,mode);
    Expr* y = read_box(target,mode);
    if (!f || !x || !y) { expr_free(f); expr_free(x); expr_free(y); return NULL; }
    Expr* rule = TREE(SYM_Rule,x,y);
    if (!direction) return TREE(SYM_Limit,f,rule);
    return TREE(SYM_Limit,f,rule,TREE(SYM_Rule,expr_new_symbol(SYM_Direction),expr_new_string(direction)));
}

static Expr* read_limit_row(Expr* rule, Expr* body, ReadMode mode) {
    bool directed = box_arity(rule,SYM_TagBox,2) && token(rule->data.function.args[1],"AlternateLimitDirection");
    Expr** r = row_items(directed ? rule->data.function.args[0] : rule,3);
    if (!r || !mark(r[1],"Rule")) return NULL;
    if (!directed) return read_limit(body,r[0],r[2],NULL,mode);
    if (!box_arity(r[2],SYM_SuperscriptBox,2)) return NULL;
    Expr** target = r[2]->data.function.args;
    const char* dir = token(target[1],"+") ? "FromAbove" : token(target[1],"-") ? "FromBelow" : NULL;
    return dir ? read_limit(body,r[0],target[0],dir,mode) : NULL;
}

/* Traditional fractions read a separate list for each differential.
 * A plain variable gives {x}, a power gives {x, order}. */
static Expr* read_d_fraction(Expr* num, Expr* den, ReadMode mode) {
    Expr** top = row_items(num,2);
    Expr* list = list_contents(den);
    if (!top || !list) return NULL;
    Expr* op = top[0];
    if (box_arity(op,SYM_SuperscriptBox,2)) op = op->data.function.args[0];
    const char* name = mark(op,"PartialD") ? "PartialD" : mark(op,"DifferentialD") ? "DifferentialD" : NULL;
    if (!name) return NULL;
    size_t n = list->data.function.arg_count;
    if (n < 2 || (n > 2 && !(n%2))) return NULL;
    size_t count = (n+1)/2;
    Expr** args = calloc(count+1,sizeof(*args));
    if (!args) return NULL;
    args[0] = read_box(top[1],mode);
    if (!args[0]) goto fail;
    for (size_t i = 0; i < count; i++) {
        Expr** parts = list->data.function.args;
        if (i && !mark(parts[2*i-1],"ThinSpace")) goto fail;
        Expr** term = row_items(n == 2 ? den : parts[2*i],2);
        if (!term || !mark(term[0],name)) goto fail;
        Expr* var = term[1];
        bool power = box_arity(var,SYM_SuperscriptBox,2);
        Expr* x = read_box(power ? var->data.function.args[0] : var,mode);
        if (!x) goto fail;
        if (power) {
            Expr* k = read_box(var->data.function.args[1],mode);
            if (!k) { expr_free(x); goto fail; }
            args[i+1] = TREE(SYM_List,x,k);
        } else args[i+1] = TREE(SYM_List,x);
    }
    Expr* result = tree(mark(op,"PartialD") ? SYM_D : SYM_Dt,args,count+1);
    free(args);
    return result;
fail:
    release_args(args,count+1);
    return NULL;
}

static Expr* read_row(Expr** v, size_t n, ReadMode mode, bool* callable) {
    if (!n) return NULL;
    Expr* last = v[n-1];
    if (n == 1) return read_operand(v[0],mode,callable);
    if (notation_read_rules() && v[0]->type == EXPR_STRING) {
        const NotationRule* r = notation_reader(v[0]->data.string);
        if (r && r->kind == NOTATION_PREFIX && n == 2) {
            Expr* arg = read_box(last,mode);
            return arg ? notation_prefix(r,arg) : NULL;
        }
        if (r && r->kind == NOTATION_ANGLE && n >= 3 && token(last,">"))
            return application(expr_new_symbol(r->head),NULL,v+1,n-2,mode);
        if (r && r->kind == NOTATION_PAREN && n >= 3 && token(last,")")) {
            Expr* inner = n == 3 ? list_contents(v[1]) : NULL;
            if ((n > 3 && token(v[2],",")) ||
                (inner && inner->data.function.arg_count >= 3 && token(inner->data.function.args[1],",")))
                return application(expr_new_symbol(r->head),NULL,v+1,n-2,mode);
        }
    }
    if (notation_read_rules() && n == 3 && v[1]->type == EXPR_STRING) {
        const NotationRule* r = notation_reader(v[1]->data.string);
        if (r && r->kind == NOTATION_INFIX) {
            Expr* x = read_box(v[0],mode);
            Expr* y = read_box(v[2],mode);
            if (x && y) return TREE(r->head,x,y);
            expr_free(x);
            expr_free(y);
            return NULL;
        }
    }
    if (mark(v[0],"LeftAngleBracket") && mark(last,"RightAngleBracket"))
        return application(expr_new_symbol("AngleBracket"),NULL,v+1,n-2,mode);
    if (n == 2) {
        Expr* sign = v[0];
        if (integral_sign(sign)) return read_integral(sign,last,mode);
        if (box_arity(sign,SYM_SubscriptBox,2) || box_arity(sign,intern_symbol("UnderscriptBox"),2)) {
            Expr** op = sign->data.function.args;
            bool sub = head_is(sign,SYM_SubscriptBox);
            const char* name = sub ? (mark(op[0],"ForAll") ? "ForAll" : mark(op[0],"Exists") ? "Exists" : NULL)
                                   : (mark(op[0],"Sum") ? SYM_Sum : mark(op[0],"Product") ? SYM_Product : NULL);
            if (name) {
                Expr** pair = sub ? row_items(op[1],3) : NULL;
                if (pair && token(pair[1],",")) {
                    Expr* args[] = {pair[0],pair[1],pair[2],pair[1],last};
                    return application(expr_new_symbol(name),NULL,args,5,mode);
                }
                Expr* x = read_box(op[1],mode);
                Expr* body = read_box(last,mode);
                if (x && body) return sub ? TREE(name,x,body) : TREE(name,body,x);
                expr_free(x); expr_free(body);
                return NULL;
            }
        }
        Expr** fn = mode.traditional ? row_items(sign,4) : NULL;
        if (fn && box_arity(fn[0],SYM_SubscriptBox,2) && token(fn[1],"[") && token(fn[3],"]")) {
            Expr** op = fn[0]->data.function.args;
            const char* name = mark(op[0],"ScriptCapitalF") ? "FourierTransform" :
                               mark(op[0],"ScriptCapitalL") ? "LaplaceTransform" : NULL;
            Expr** at = row_items(last,3);
            if (name && at && token(at[0],"(") && token(at[2],")")) {
                Expr* f = read_box(fn[2],mode);
                Expr* x = read_box(op[1],mode);
                Expr* y = read_box(at[1],mode);
                if (f && x && y) return TREE(name,f,x,y);
                expr_free(f); expr_free(x); expr_free(y);
                return NULL;
            }
        }
        if (iterator_sign(sign,SYM_Sum)) return read_iterator(sign,last,SYM_Sum,mode);
        if (iterator_sign(sign,SYM_Product)) return read_iterator(sign,last,SYM_Product,mode);
        if (box_arity(sign,intern_symbol("UnderscriptBox"),2) && mark(sign->data.function.args[0],"Limit"))
            return read_limit_row(sign->data.function.args[1],last,mode);
        if (box_arity(sign,SYM_SubscriptBox,2) && mark(sign->data.function.args[0],"PartialD")) {
            Expr* args = list_contents(sign->data.function.args[1]);
            if (!args || !args->data.function.arg_count) return NULL;
            Expr* body = read_box(last,mode);
            return body ? application(expr_new_symbol(SYM_D),body,args->data.function.args,
                                      args->data.function.arg_count,mode) : NULL;
        }
        if (box_arity(sign,SYM_TagBox,2) && mark(sign->data.function.args[0],"DifferentialD") &&
            sign->data.function.args[1]->type == EXPR_SYMBOL && sign->data.function.args[1]->data.symbol.name == SYM_Dt) {
            Expr* body = read_box(last,mode);
            return body ? TREE(SYM_Dt,body) : NULL;
        }
    }
    if (n == 3 && token(v[0], "(") && token(last, ")")) return read_box(v[1], mode);
    if (n == 5 && token(v[0], "(") && token(last, ")") &&
        mark(v[1], "NoBreak") && mark(v[3], "NoBreak")) return read_box(v[2], mode);
    if (token(v[0], "{") && token(last, "}") && grouped_arguments(v+1,n-2))
        return application(expr_new_symbol(SYM_List), NULL, v+1, n-2, mode);
    if (mark(v[0], "LeftAssociation") && mark(last, "RightAssociation"))
        return application(expr_new_symbol(SYM_Association), NULL, v+1, n-2, mode);
    if (n == 2 && token(v[0], "+")) {
        Expr* arg = read_box(last,mode);
        return arg ? TREE(SYM_Plus,arg) : NULL;
    }
    if (n == 2) {
        const char* h = last->type == EXPR_STRING ? box_unary_head(last->data.string,false) : NULL;
        bool prefix = !h;
        if (!h && v[0]->type == EXPR_STRING) {
            h = box_unary_head(v[0]->data.string,true);
            if (!h) {
                size_t len = strlen(v[0]->data.string), pos = 0;
                if (len) {
                    const U8CharInfo* ci = u8_char_class(u8_decode(v[0]->data.string,len,&pos));
                    if (pos == len && ci && ci->cls == U8C_PREFIX && ci->head) h = ci->head;
                }
            }
        }
        if (h) {
            Expr* arg = read_box(prefix ? last : v[0],mode);
            return arg ? TREE(h,arg) : NULL;
        }
        if (mark(last,"VeryThinSpace")) return read_box(v[0],mode);
    }
    if (n == 3 && (token(v[1],":") || token(v[1],">>") || token(v[1],">>>"))) {
        Expr* left = read_box(v[0],mode);
        if (!left) return NULL;
        if (token(v[1],":")) {
            Expr* right = read_box(last,mode);
            if (!right) { expr_free(left); return NULL; }
            bool pattern = head_is(left,SYM_Pattern) || head_is(left,SYM_Blank) ||
                head_is(left,SYM_BlankSequence) || head_is(left,SYM_BlankNullSequence);
            return TREE(pattern ? SYM_Optional : SYM_Pattern,left,right);
        }
        /* The built-in file operator protects its own destination.
         * No general InterpretationBox or user callback is evaluated. */
        Expr* file = NULL;
        if (head_is(last,intern_symbol("InterpretationBox")) && last->data.function.arg_count == 3) {
            Expr** args = last->data.function.args;
            Expr* opt = args[2];
            if (head_is(opt,SYM_Rule) && opt->data.function.arg_count == 2 &&
                opt->data.function.args[0]->type == EXPR_SYMBOL &&
                !strcmp(opt->data.function.args[0]->data.symbol.name,"Editable") &&
                opt->data.function.args[1]->type == EXPR_SYMBOL &&
                opt->data.function.args[1]->data.symbol.name == SYM_False)
                file = read_box(last,mode);
        } else if (last->type == EXPR_STRING) file = read_box(last,mode);
        if (file) return TREE(token(v[1],">>") ? SYM_Put : SYM_PutAppend,left,file);
        expr_free(left);
        return NULL;
    }
#if UP_VALUES
    if ((n == 4 || n == 5) && token(v[1],"/:")) {
        const char* h = n == 4 && token(v[3],"=.") ? SYM_TagUnset :
                        n == 5 && token(v[3],"=") ? SYM_TagSet :
                        n == 5 && token(v[3],":=") ? SYM_TagSetDelayed : NULL;
        if (!h) return NULL;
        Expr* parts[3];
        size_t count = n == 4 ? 2 : 3;
        for (size_t i = 0; i < count; i++) {
            parts[i] = read_box(v[i*2],mode);
            if (!parts[i]) { while (i) expr_free(parts[--i]); return NULL; }
        }
        return tree(h,parts,count);
    }
#endif
    if (n == 3 && mark(v[1],"Function")) {
        Expr* args[] = {v[0],NULL,v[2]};
        args[1] = expr_new_string(",");
        Expr* result = application(expr_new_symbol(SYM_Function),NULL,args,3,mode);
        expr_free(args[1]);
        return result;
    }
    if (n == 3 && mode.traditional && mark(v[1],"InvisibleApplication")) {
        Expr* args = list_contents(v[2]);
        if (!args || args->data.function.arg_count < 2) return NULL;
        size_t count = args->data.function.arg_count;
        Expr** inner = args->data.function.args;
        if (!token(inner[0],"(") || !token(inner[count-1],")")) return NULL;
        Expr* head = read_box(v[0],mode);
        return head ? application(head,NULL,inner+1,count-2,mode) : NULL;
    }
    bool part = n >= 4 && mark(v[1], "LeftDoubleBracket") && mark(last, "RightDoubleBracket");
    bool call = n >= 3 && ((token(v[1],"[") && token(last,"]")) ||
                          (mode.traditional && n == 4 && token(v[1],"(") && token(last,")")));
    /* Let the flat reader distinguish 2[grid] and -[grid] from f[grid]. */
    bool grid_arg = n == 4 && bracketed_grid(v+1,n-1);
    if (grid_arg && mode.traditional && v[0]->type == EXPR_STRING && box_traditional_head(v[0]->data.string))
        grid_arg = false; /* Keep the built-in name mapping for sin, cos, ... */
    if (part || (call && !grid_arg && grouped_arguments(v+2,n-3))) {
        Expr* power = NULL;
        Expr* name = v[0];
        Expr* base = NULL;
        if (mode.traditional && !part && n == 4 && (box_arity(name,SYM_SubscriptBox,2) ||
            box_arity(name,SYM_SubsuperscriptBox,3)) && token(name->data.function.args[0],"log")) {
            base = read_box(name->data.function.args[1],mode);
            if (!base) return NULL;
            if (name->data.function.arg_count == 3) power = name->data.function.args[2];
            name = name->data.function.args[0];
        }
        if (mode.traditional && head_is(name,SYM_SuperscriptBox) && name->data.function.arg_count == 2 &&
            name->data.function.args[0]->type == EXPR_STRING &&
            box_traditional_head(name->data.function.args[0]->data.string)) {
            power = name->data.function.args[1];
            name = name->data.function.args[0];
        }
        const char* builtin = mode.traditional && name->type == EXPR_STRING ? box_traditional_head(name->data.string) : NULL;
        Expr* fn = builtin ? expr_new_symbol(builtin) : read_box(name,mode);
        if (!fn) return NULL;
        if (builtin && power && strcmp(builtin,"Exp") && strcmp(builtin,"Log")) {
            Expr* list = list_contents(power);
            if (list && list->data.function.arg_count == 2 && token(list->data.function.args[0],"-") &&
                token(list->data.function.args[1],"1")) {
                char inverse[32];
                snprintf(inverse,sizeof inverse,"Arc%s",builtin);
                expr_free(fn);
                fn = expr_new_symbol(inverse);
                power = NULL;
            }
        }
        Expr* result = part ? application(expr_new_symbol(SYM_Part), fn, v+2, n-3, mode)
                            : application(fn, base, v+2, n-3, mode);
        if (mode.traditional && result && head_is(result, SYM_Exp) && result->data.function.arg_count == 1) {
            Expr* exp = expr_copy(result->data.function.args[0]);
            expr_free(result);
            result = TREE(SYM_Power,expr_new_symbol(SYM_E),exp);
        }
        if (!power || !result) {
            if (callable) *callable = result != NULL;
            return result;
        }
        Expr* exponent = read_box(power,mode);
        if (!exponent) { expr_free(result); return NULL; }
        return TREE(SYM_Power,result,exponent);
    }
    RowReader r = {v,n,0,mode,false};
    Expr* result = read_infix(&r,0);
    if (result && r.pos != n) { expr_free(result); return NULL; }
    if (callable) *callable = r.callable;
    return result;
}

/* Leave the original row intact for ErrorBox. A space separates factors
 * only when neither neighbour already separates them. In particular
 * f (x) has an explicit product in TraditionalForm, unlike f(x). */
static bool product_gap(Expr* a, Expr** rest, size_t n) {
    Expr* b = rest[0];
    if (token(a,"(") || token(a,"[") || token(a,"[[") || token(a,"{") ||
        token(a,"<|") || token(a,",") || integral_sign(a) ||
        row_end(b) || (token(b,"[") && !bracketed_grid(rest,n)) ||
        token(b,"[[") || prime_order(b)) return false;
    if ((a->type == EXPR_STRING && box_unary_head(a->data.string,true)) ||
        (b->type == EXPR_STRING && box_unary_head(b->data.string,false))) return false;
    int prec;
    bool right;
    return !infix(a,&prec,&right) && !infix(b,&prec,&right);
}

static Expr* read_spaced_row(Expr** v, size_t n, ReadMode mode, bool* callable) {
    size_t start = 0;
    while (start < n && !row_space(v[start])) start++;
    if (start == n || n == 1) return read_row(v,n,mode,callable);
    Expr** items = malloc(n*sizeof(*items));
    if (!items) return NULL;
    memcpy(items,v,start*sizeof(*items));
    size_t count = start;
    for (size_t i = start; i < n; i++) {
        if (row_space(v[i]) && (!count || i+1 == n || row_space(v[i+1]) ||
            !product_gap(items[count-1],v+i+1,n-i-1))) continue;
        items[count++] = v[i];
    }
    Expr* result = read_row(items,count,mode,callable);
    free(items);
    return result;
}

static Expr* read_cell(Expr* cell, ReadMode mode) {
    if (token(cell,"")) return expr_new_symbol(SYM_Null);
    if (mark(cell,"SpanFromLeft")) return expr_new_symbol("SpanFromLeft");
    if (mark(cell,"SpanFromAbove")) return expr_new_symbol("SpanFromAbove");
    if (mark(cell,"SpanFromBoth")) return expr_new_symbol("SpanFromBoth");
    return read_box(cell,mode);
}

static Expr* read_grid(Expr* list, ReadMode mode, size_t top, size_t left) {
    if (!head_is(list,SYM_List)) return NULL;
    size_t n = list->data.function.arg_count;
    if (n < top) return NULL;
    n -= top;
    Expr** rows = malloc(n*sizeof(*rows));
    if (n && !rows) return NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* r = list->data.function.args[i+top];
        if (!head_is(r,SYM_List)) { release_args(rows,i); return NULL; }
        size_t cols = r->data.function.arg_count;
        if (cols < left) { release_args(rows,i); return NULL; }
        cols -= left;
        Expr** cells = malloc(cols*sizeof(*cells));
        if (cols && !cells) { release_args(rows,i); return NULL; }
        for (size_t j = 0; j < cols; j++) {
            Expr* cell = r->data.function.args[j+left];
            cells[j] = read_cell(cell,mode);
            if (!cells[j]) { release_args(cells,j); release_args(rows,i); return NULL; }
        }
        rows[i] = tree(SYM_List,cells,cols);
        free(cells);
    }
    Expr* result = tree(SYM_List,rows,n);
    free(rows);
    return result;
}

/* A box expression: a call whose head is one of the *Box symbols. */
bool lb_is_box(const Expr* b) {
    if (b->type != EXPR_FUNCTION || b->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = b->data.function.head->data.symbol.name;
    size_t n = strlen(h);
    return n > 3 && !strcmp(h + n - 3, "Box");
}

/* Read data from known box layouts. In particular never apply a function
 * from a TagBox to its contents. */
static bool named_symbol(Expr* e, const char* name) {
    return e->type == EXPR_SYMBOL && !strcmp(e->data.symbol.name,name);
}

static Expr* grid_data(Expr* grid) {
    if (!head_is(grid,SYM_GridBox) || !grid->data.function.arg_count) return NULL;
    Expr* rows = grid->data.function.args[0];
    return head_is(rows,SYM_List) ? rows : NULL;
}

static Expr* read_column(Expr* rows, ReadMode mode, size_t left) {
    size_t n = rows->data.function.arg_count;
    Expr** cells = malloc(n*sizeof(*cells));
    if (n && !cells) return NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* r = rows->data.function.args[i];
        if (!head_is(r,SYM_List) || r->data.function.arg_count != 1+left ||
            !(cells[i] = read_cell(r->data.function.args[left],mode))) {
            release_args(cells,i);
            return NULL;
        }
    }
    Expr* result = tree(SYM_List,cells,n);
    free(cells);
    return result;
}

static Expr* read_piecewise(Expr* outer, ReadMode mode) {
    if (outer->data.function.arg_count != 1) return NULL;
    Expr* row = outer->data.function.args[0];
    if (!head_is(row,SYM_List) || row->data.function.arg_count != 2 ||
        !mark(row->data.function.args[0],"Piecewise")) return NULL;
    Expr* rows = grid_data(row->data.function.args[1]);
    if (!rows || !rows->data.function.arg_count) return NULL;
    size_t n = rows->data.function.arg_count;
    Expr** v = malloc(n*sizeof(*v));
    if (!v) return NULL;
    Expr* fallback = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* pair = rows->data.function.args[i];
        if (!head_is(pair,SYM_List) || pair->data.function.arg_count != 2) {
            release_args(v,i);
            return NULL;
        }
        Expr** a = pair->data.function.args;
        Expr* value = read_box(a[0],mode);
        if (!value) { release_args(v,i); return NULL; }
        if (i && i+1 == n && head_is(a[1],SYM_TagBox) && a[1]->data.function.arg_count >= 2 &&
            token(a[1]->data.function.args[0],"True") &&
            token(a[1]->data.function.args[1],"PiecewiseDefault")) {
            fallback = value;
            n--;
            break;
        }
        Expr* condition = read_box(a[1],mode);
        if (!condition) { expr_free(value); release_args(v,i); return NULL; }
        v[i] = TREE(SYM_List,value,condition);
    }
    Expr* cases = tree(SYM_List,v,n);
    free(v);
    return fallback ? TREE(SYM_Piecewise,cases,fallback) : TREE(SYM_Piecewise,cases);
}

static Expr* read_tagged_grid(Expr* box, Expr* tag, ReadMode mode) {
    if (head_is(tag,SYM_Function) && tag->data.function.arg_count == 2) {
        Expr* var = tag->data.function.args[0];
        Expr* body = tag->data.function.args[1];
        if (var->type == EXPR_SYMBOL && body->type == EXPR_FUNCTION &&
            body->data.function.arg_count &&
            expr_eq(var,body->data.function.args[0]) &&
            (named_symbol(body->data.function.head,"MatrixForm") ||
             named_symbol(body->data.function.head,"TableForm")))
            return read_box(box,mode);
        return NULL;
    }
    Expr* rows = grid_data(box);
    if (!rows) return NULL;
    if (named_symbol(tag,"OutputFormsDump`HeadedColumn")) return read_column(rows,mode,1);
    if (head_is(tag,SYM_List) && tag->data.function.arg_count == 2) {
        Expr** axes = tag->data.function.args;
        bool left = named_symbol(axes[0],"OutputFormsDump`HeadedRows");
        bool top = named_symbol(axes[1],"OutputFormsDump`HeadedColumns");
        if ((!left && !named_symbol(axes[0],"None")) || (!top && !named_symbol(axes[1],"None")))
            return NULL;
        return read_grid(rows,mode,top,left);
    }
    if (named_symbol(tag,"Column")) return read_column(rows,mode,0);
    if (named_symbol(tag,"Row") && rows->data.function.arg_count == 1) {
        Expr* data = read_grid(rows,mode,0,0);
        if (!data) return NULL;
        Expr* row = expr_copy(data->data.function.args[0]);
        expr_free(data);
        return row;
    }
    if (token(tag,"Piecewise")) return read_piecewise(rows,mode);
    bool column = token(tag,"Column");
    if (!column && !token(tag,"Grid")) return NULL;
    Expr* data = column ? read_column(rows,mode,0) : read_grid(rows,mode,0,0);
    return data ? box_grid_expression(box,data,column) : NULL;
}

static Expr* read_row_template(Expr* list, size_t offset, ReadMode mode) {
    size_t n = list->data.function.arg_count;
    Expr** a = list->data.function.args;
    if (n < offset) return NULL;
    if (!n) return TREE(SYM_Row,TREE(SYM_List,expr_new_symbol("\uF528")));
    if (offset == 2 && a[0]->type != EXPR_STRING) return NULL;
    Expr** v = malloc((n-offset)*sizeof(*v));
    if (n > offset && !v) return NULL;
    for (size_t i = offset; i < n; i++) {
        v[i-offset] = read_box(a[i],mode);
        if (!v[i-offset]) { release_args(v,i-offset); return NULL; }
    }
    Expr* data = tree(SYM_List,v,n-offset);
    free(v);
    if (!offset) return TREE(SYM_Row,data);
    Expr* sep = read_box(a[offset-1],mode);
    if (!sep) { expr_free(data); return NULL; }
    return TREE(SYM_Row,data,sep);
}

static Expr* read_style(Expr** a, size_t n, ReadMode mode) {
    Expr* body = read_box(a[0],mode);
    if (!body || mode.strip_style) return body;
    size_t strip = 0;
    for (size_t i = 1; i < n; i++) {
        if (head_is(a[i],SYM_Rule) && a[i]->data.function.arg_count == 2 &&
            named_symbol(a[i]->data.function.args[0],"StripOnInput")) {
            if (!named_symbol(a[i]->data.function.args[1],"False")) return body;
            strip = i;
            break;
        }
    }
    if (!strip) return body;
    if (n == 3 && head_is(a[1],SYM_Rule) && a[1]->data.function.arg_count == 2 &&
        named_symbol(a[1]->data.function.args[0],"ShowContents") &&
        named_symbol(a[1]->data.function.args[1],"False"))
        return TREE("Invisible",body);
    Expr** v = malloc((n-1)*sizeof(*v));
    if (!v) { expr_free(body); return NULL; }
    v[0] = body;
    for (size_t i = 1; i < n; i++)
        if (i != strip) v[i-(i>strip)] = expr_copy(a[i]);
    Expr* result = tree(SYM_Style,v,n-1);
    free(v);
    return result;
}

const char* lb_box_symbol(Expr* b) {
    if (b->type != EXPR_STRING || (unsigned char)b->data.string[0] < 128) return NULL;
    if (mark(b,"Pi")) return SYM_Pi;
    if (mark(b,"ImaginaryI")) return SYM_I;
    if (mark(b,"ExponentialE")) return SYM_E;
    if (mark(b,"Infinity")) return SYM_Infinity;
    return NULL;
}

static Expr* read_tooltip(Expr** a, size_t n, ReadMode mode) {
    if (n < 2) return NULL;
    Expr* base = read_box(a[0],mode);
    if (!base) return NULL;
    if (n == 2 && expr_eq(a[0],a[1])) return TREE("Tooltip",base);
    Expr** args = malloc(n*sizeof(*args));
    if (!args) { expr_free(base); return NULL; }
    args[0] = base;
    args[1] = a[1]->type == EXPR_STRING || lb_is_box(a[1])
        ? read_box(a[1],mode) : expr_copy(a[1]);
    if (!args[1]) { release_args(args,1); return NULL; }
    for (size_t i = 2; i < n; i++) {
        if (!box_arity(a[i],SYM_Rule,2) && !box_arity(a[i],SYM_RuleDelayed,2)) {
            release_args(args,i); return NULL;
        }
        args[i] = expr_copy(a[i]);
    }
    Expr* result = tree("Tooltip",args,n);
    free(args);
    return result;
}

/* Never call a supplied reader. Only a pure structural substitution can
 * contribute syntax. Keep other templates intact for inspection. */
static Expr* read_user_template(Expr* b, ReadMode mode) {
    Expr** a = b->data.function.args;
    for (size_t i = 2; i < b->data.function.arg_count; i++) {
        Expr* opt = a[i];
        if (!box_arity(opt,SYM_Rule,2) && !box_arity(opt,SYM_RuleDelayed,2)) return expr_copy(b);
        if (named_symbol(opt->data.function.args[0],"InterpretationFunction")) {
            Expr* expanded = box_fill_slots(opt->data.function.args[1],a[0]);
            if (!expanded) return expr_copy(b);
            Expr* result = read_box(expanded,mode);
            expr_free(expanded);
            return result;
        }
    }
    const char* tag = a[1]->data.string;
    if (!*tag || !strchr("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ$",*tag)) return expr_copy(b);
    for (const char* p = tag+1; *p; p++)
        if (!strchr("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789$",*p)) return expr_copy(b);
    size_t count = a[0]->data.function.arg_count;
    Expr** args = count ? malloc(count*sizeof(*args)) : NULL;
    if (count && !args) return NULL;
    for (size_t i = 0; i < count; i++) {
        args[i] = read_box(a[0]->data.function.args[i],mode);
        if (!args[i]) { release_args(args,i); return NULL; }
    }
    Expr* result = tree(tag,args,count);
    free(args);
    return result;
}

/* Grid and template readers reach through intermediate lists. Rebuild
 * only that structural path, sharing all unaffected siblings. The caller
 * retains marked unless this function finds the original child. */
static Expr* mark_path(Expr* parent, Expr* child, Expr* marked) {
    MTH_STACK_CHECK();
    if (parent->type != EXPR_FUNCTION) return NULL;
    for (size_t i = 0; i < parent->data.function.arg_count; i++) {
        Expr* a = parent->data.function.args[i];
        Expr* replacement;
        if (a == child) replacement = marked ? marked : TREE(SYM_ErrorBox,expr_copy(a));
        else if (head_is(a,SYM_List) || head_is(a,SYM_GridBox) || head_is(a,SYM_RowBox)) {
            replacement = mark_path(a,child,marked);
            if (!replacement) continue;
        } else continue;
        Expr* copy = expr_unshare(expr_copy(parent));
        expr_free(copy->data.function.args[i]);
        copy->data.function.args[i] = replacement;
        return copy;
    }
    return NULL;
}

/* Row and Piecewise diagnostics expose the call that was being read. */
static Expr* diagnostic_row(const char* head, Expr** args, size_t n) {
    Expr** parts = malloc((2*n+3)*sizeof(*parts));
    if (!parts) return NULL;
    size_t count = 0;
    if (head) parts[count++] = expr_new_string(head);
    parts[count++] = expr_new_string(head ? "[" : "{");
    for (size_t i = 0; i < n; i++) {
        if (i) parts[count++] = expr_new_string(",");
        parts[count++] = expr_copy(args[i]);
    }
    parts[count++] = expr_new_string(head ? "]" : "}");
    Expr* row = TREE(SYM_RowBox,tree(SYM_List,parts,count));
    free(parts);
    return row;
}

static Expr* diagnostic_layout(Expr* copy, Expr* original) {
    Expr** a = copy->data.function.args;
    Expr* result = NULL;
    if (box_arity(copy,SYM_TemplateBox,2) && head_is(a[0],SYM_List) && a[1]->type == EXPR_STRING) {
        Expr** v = a[0]->data.function.args;
        size_t n = a[0]->data.function.arg_count;
        bool separator = token(a[1],"RowWithSeparator");
        if (token(a[1],"RowDefault") || (separator && n)) {
            Expr* list = diagnostic_row(NULL,v+separator,n-separator);
            if (list) {
                Expr* args[] = {list,separator ? v[0] : NULL};
                result = diagnostic_row("Row",args,1+separator);
                expr_free(list);
            }
        } else result = diagnostic_row(a[1]->data.string,v,n);
    } else if (box_arity(copy,SYM_TagBox,2) && token(a[1],"Piecewise")) {
        Expr* rows = grid_data(a[0]);
        if (rows && rows->data.function.arg_count == 1) {
            Expr* pair = rows->data.function.args[0];
            if (box_arity(pair,SYM_List,2))
                result = diagnostic_row("Piecewise",pair->data.function.args+1,1);
        }
    } else if (list_contents(copy)) {
        Expr* list = a[0];
        size_t n = list->data.function.arg_count;
        Expr** v = list->data.function.args;
        for (size_t i = 0; i < n; i++) {
            if (v[i] == list_contents(original)->data.function.args[i]) continue;
            Expr* inside = list_contents(v[i]);
            if (!inside || inside->data.function.arg_count < 2 ||
                !token(inside->data.function.args[1],",")) break;
            size_t m = inside->data.function.arg_count;
            Expr** flat = malloc((n-1+m)*sizeof(*flat));
            if (!flat) break;
            size_t k = 0;
            for (size_t j = 0; j < i; j++) flat[k++] = expr_copy(v[j]);
            for (size_t j = 0; j < m; j++) flat[k++] = expr_copy(inside->data.function.args[j]);
            for (size_t j = i+1; j < n; j++) flat[k++] = expr_copy(v[j]);
            result = TREE(SYM_RowBox,tree(SYM_List,flat,k));
            free(flat);
            break;
        }
    }
    if (!result) return copy;
    expr_free(copy);
    return result;
}

static Expr* read_one(Expr* b, ReadMode mode, bool* callable);

static Expr* read_box(Expr* b, ReadMode mode) {
    return read_operand(b,mode,NULL);
}

/* Copy only the path to the first bad child. A malformed operator or
 * string token belongs to the enclosing row. Never mark a temporary
 * box constructed by a reader or retain a failed speculative parse. */
static Expr* read_operand(Expr* b, ReadMode mode, bool* callable) {
    if (empty_token(b)) {
        Expr* row = mode.parent ? list_contents(mode.parent) : NULL;
        if (!row || row->data.function.arg_count == 1) return expr_new_symbol(SYM_Null);
    }
    Expr* parent = mode.parent;
    Expr** out = mode.diagnostic;
    Expr* marked = NULL;
    mode.parent = b;
    mode.diagnostic = out ? &marked : NULL;
    Expr* result = read_one(b,mode,callable);
    if (callable && result && !head_is(b,SYM_RowBox)) {
        *callable = result->type == EXPR_SYMBOL || head_is(result,SYM_Part) ||
                    (result->type == EXPR_FUNCTION && head_is(result->data.function.head,SYM_Derivative));
    }
    if (!result && out && !*out) {
        if (!parent) {
            *out = marked ? marked : TREE(SYM_ErrorBox,expr_copy(b));
            return NULL;
        }
        if (!list_contents(parent) || b->type != EXPR_STRING) {
            Expr* copy = mark_path(parent,b,marked);
            if (copy) {
                *out = diagnostic_layout(copy,parent);
                return NULL;
            }
        }
    }
    if (marked) expr_free(marked);
    return result;
}

static Expr* read_one(Expr* b, ReadMode mode, bool* callable) {
    MTH_STACK_CHECK();
    if (b->type == EXPR_FUNCTION)
        for (const NotationRule* r = notation_read_rules(); r; r = r->next)
            if (r->read && r->kind == NOTATION_COORDINATE && expr_eq(b,r->visual))
                return notation_coordinate(r);
    if (b->type == EXPR_STRING) {
        const char* symbol = lb_box_symbol(b);
        if (symbol) return expr_new_symbol(symbol);
        /* Quiet only around the parse: the walk itself can abandon to a
         * recovery frame (MTH_STACK_CHECK), which would leave it set. */
        int old = parse_set_quiet(1);
        Expr* leaf = parse_expression(b->data.string);
        parse_set_quiet(old);
        return leaf;
    }
    if (b->type != EXPR_FUNCTION || b->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = b->data.function.head->data.symbol.name;
    Expr** a = b->data.function.args;
    size_t n = b->data.function.arg_count;
    if (!n) return NULL;
    if (h == SYM_ErrorBox && n == 1) return read_box(a[0],mode);
    if (h == SYM_RowBox) {
        Expr* list = list_contents(b);
        return list ? read_spaced_row(list->data.function.args,list->data.function.arg_count,mode,callable) : NULL;
    }
    if (h == SYM_FormBox && n == 2 && a[1]->type == EXPR_SYMBOL) {
        const char* form = a[1]->data.symbol.name;
        if (form != SYM_TraditionalForm && form != SYM_StandardForm) return NULL;
        mode.traditional = form == SYM_TraditionalForm;
        return read_box(a[0],mode);
    }
    /* Compare before changing the reading mode. A stale fingerprint
     * discards the interpretation and reads only the edited display. */
    if (h == SYM_TagBox && n == 2 && head_is(a[1],intern_symbol(BOX_ORIGINAL_TAG))) {
        if (!head_is(a[0],intern_symbol("InterpretationBox"))) return read_box(a[0],mode);
        if (!a[0]->data.function.arg_count) return NULL;
        Expr** data = a[0]->data.function.args;
        if (a[0]->data.function.arg_count == 3 && a[1]->data.function.arg_count == 1) {
            Expr* saved = a[1]->data.function.args[0];
            char fingerprint[65];
            if (box_arity(data[2],SYM_Rule,2) && named_symbol(data[2]->data.function.args[0],"AutoDelete") &&
                named_symbol(data[2]->data.function.args[1],"True") && saved->type == EXPR_STRING &&
                box_fingerprint(data[0],data[1],mode.traditional,fingerprint) &&
                !strcmp(saved->data.string,fingerprint)) return expr_copy(data[1]);
        }
        return read_box(data[0],mode);
    }
    /* ToExpression strips wrappers in ordinary input. Structured display
     * tags and templates instead read their contents like MakeExpression.
     * Piecewise is syntax and therefore keeps the outer reading mode. */
    if (h == SYM_TemplateBox || (h == SYM_TagBox && n >= 2 && !token(a[1],"Piecewise")))
        mode.strip_style = false;
    if (h == SYM_GridBox) return read_grid(a[0],mode,0,0);
    if (!strcmp(h,"StyleBox") && n >= 2 && token(a[1],"MessageName")) {
        Expr* list = list_contents(a[0]);
        if (!list || list->data.function.arg_count != 3) return NULL;
        Expr** args = list->data.function.args;
        if (!token(args[1],"::") || args[2]->type != EXPR_STRING) return NULL;
        Expr* name = read_box(args[0],mode);
        return name ? TREE(SYM_MessageName,name,expr_copy(args[2])) : NULL;
    }
    if (!strcmp(h,"StyleBox")) return read_style(a,n,mode);
    if (h == SYM_TagBox && n == 2 && named_symbol(a[1],"D")) {
        Expr** row = row_items(a[0],2);
        if (!row || !box_arity(row[0],SYM_FractionBox,2)) return NULL;
        Expr** op = row[0]->data.function.args;
        if (!mark(op[0],"PartialD")) return NULL;
        Expr* top = TREE(SYM_RowBox,TREE(SYM_List,expr_copy(op[0]),expr_copy(row[1])));
        Expr* result = read_d_fraction(top,op[1],mode);
        expr_free(top);
        return result;
    }
    if (!strcmp(h,"TooltipBox")) return read_tooltip(a,n,mode);
    if (h == SYM_TagBox && n >= 2 && !named_symbol(a[1],"HoldForm")) {
        Expr* form = a[1];
        if (box_arity(form,SYM_Function,1)) {
            Expr* spec = form->data.function.args[0];
            if (spec->type == EXPR_FUNCTION) form = spec->data.function.head;
        }
        if (named_symbol(form,"NumberForm") || named_symbol(form,"PaddedForm") ||
            named_symbol(a[1],"DisplayForm") || head_is(a[0],intern_symbol("TooltipBox")))
            return read_box(a[0],mode);
        return read_tagged_grid(a[0],a[1],mode);
    }
    if (!strcmp(h,"InterpretationBox") && n >= 2) {
        Expr* value = a[1];
        while ((head_is(value,intern_symbol("MatrixForm")) || head_is(value,intern_symbol("TableForm")) ||
                head_is(value,intern_symbol("DisplayForm")) || head_is(value,SYM_NumberForm) ||
                head_is(value,intern_symbol("PaddedForm"))) && value->data.function.arg_count)
            value = value->data.function.args[0];
        return expr_copy(value);
    }
    if (h == SYM_TemplateBox && n >= 2 && head_is(a[0],SYM_List) && a[1]->type == EXPR_STRING) {
        size_t count = a[0]->data.function.arg_count;
        if (!count && (token(a[1],"Reals") || token(a[1],"Integers") || token(a[1],"Rationals") ||
                       token(a[1],"Primes") || token(a[1],"Complexes"))) return expr_new_symbol(a[1]->data.string);
        if (token(a[1],"RowDefault")) return read_row_template(a[0],0,mode);
        if (token(a[1],"RowWithSeparator")) return read_row_template(a[0],1,mode);
        if (token(a[1],"RowWithSeparators")) return read_row_template(a[0],2,mode);
        /* Never invoke a user template's interpretation function. */
        Expr** v = a[0]->data.function.args;
        if (count == 3 && token(a[1],"Limit2Arg")) return read_limit(v[0],v[1],v[2],NULL,mode);
        if (count == 5 && token(a[1],"LimitWithSuperscript")) {
            const char* dir = token(v[4],"+") ? "FromAbove" : token(v[4],"-") ? "FromBelow" : NULL;
            return dir ? read_limit(v[0],v[1],v[2],dir,mode) : NULL;
        }
        if (count == 4 && (token(a[1],"Quantity") || token(a[1],"QuantityTF"))) {
            Expr* x = read_box(v[0],mode);
            Expr* unit = read_box(v[3],mode);
            if (x && unit) return TREE("Quantity",x,unit);
            expr_free(x); expr_free(unit);
            return NULL;
        }
        bool inactive = count == 4 && (token(a[1],"InactiveIntegrate") || token(a[1],"InactiveSum"));
        bool sequence = false;
        const char* name = box_template_head(a[1]->data.string,count,&sequence);
        if (!name && ((count == 3 && token(a[1],"Subsuperscript")) ||
            (count == 1 && (token(a[1],"Conjugate") || token(a[1],"Transpose") ||
                            token(a[1],"ConjugateTranspose"))))) name = a[1]->data.string;
        if (!name && !inactive) return read_user_template(b,mode);
        if (sequence) {
            Expr* seq = list_contents(v[0]);
            if (!seq) return NULL;
            return application(expr_new_symbol(name),NULL,seq->data.function.args,seq->data.function.arg_count,mode);
        }
        Expr* args[4];
        if (count > 4) return NULL;
        for (size_t i = 0; i < count; i++) {
            args[i] = read_box(v[i],mode);
            if (!args[i]) { while (i) expr_free(args[--i]); return NULL; }
        }
        if (inactive) {
            Expr* op = expr_new_symbol(token(a[1],"InactiveIntegrate") ? SYM_Integrate : SYM_Sum);
            args[1] = tree(SYM_List,args+1,3);
            return expr_new_function(TREE(SYM_Inactive,op),args,2);
        }
        return tree(name,args,count);
    }
    if (h == SYM_FractionBox && n == 3 && box_arity(a[2],SYM_Rule,2) &&
        named_symbol(a[2]->data.function.args[0],"MultilineFunction") &&
        named_symbol(a[2]->data.function.args[1],"None"))
        return read_d_fraction(a[0],a[1],mode);
    Expr* x = read_box(a[0],mode);
    if (!x) return NULL;
    if (h == SYM_RadicalBox && n >= 3 && head_is(a[2],SYM_Rule) &&
        a[2]->data.function.arg_count == 2 && a[2]->data.function.args[0]->type == EXPR_SYMBOL &&
        !strcmp(a[2]->data.function.args[0]->data.symbol.name,"SurdForm") &&
        a[2]->data.function.args[1]->type == EXPR_SYMBOL && a[2]->data.function.args[1]->data.symbol.name == SYM_True) {
        Expr* index = read_box(a[1],mode);
        if (index) return TREE(SYM_Surd,x,index);
        expr_free(x);
        return NULL;
    }
    if (h == SYM_SqrtBox && n == 1) return TREE(SYM_Sqrt,x);
    if (h == SYM_TagBox && n >= 2 && a[1]->type == EXPR_SYMBOL && a[1]->data.symbol.name == SYM_HoldForm)
        return TREE(SYM_HoldForm,x);
    if (n < 2) { expr_free(x); return NULL; }
    if (n == 2 && (h == SYM_OverscriptBox || h == SYM_SuperscriptBox || !strcmp(h,"UnderscriptBox"))) {
        const char* name = a[1]->type == EXPR_STRING ? box_accent_head(h,a[1]->data.string) : NULL;
        if (name) return TREE(name,x);
        if (h != SYM_SuperscriptBox) {
            Expr* script = read_box(a[1],mode);
            if (script) return TREE(h == SYM_OverscriptBox ? "Overscript" : "Underscript",x,script);
            expr_free(x);
            return NULL;
        }
    }
    if (h == SYM_SubscriptBox) return application(expr_new_symbol(SYM_Subscript), x, a+1, 1, mode);
    if (h == SYM_SuperscriptBox) {
        Expr* d = NULL;
        if (mark(a[1],"Prime") || token(a[1],"\u2032\u2032"))
            d = TREE(SYM_Derivative,expr_new_integer(mark(a[1],"Prime") ? 1 : 2));
        if (head_is(a[1],SYM_TagBox) && a[1]->data.function.arg_count >= 2) {
            Expr** tag = a[1]->data.function.args;
            Expr* content = list_contents(tag[0]);
            if (tag[1]->type == EXPR_SYMBOL && tag[1]->data.symbol.name == SYM_Derivative &&
                content && content->data.function.arg_count == 3)
                d = application(expr_new_symbol(SYM_Derivative),NULL,content->data.function.args+1,1,mode);
        }
        if (d && mode.traditional && a[0]->type == EXPR_STRING) {
            const char* name = box_traditional_head(a[0]->data.string);
            if (name) { expr_free(x); x = expr_new_symbol(name); }
        }
        if (d) return expr_new_function(d,&x,1);
    }
    Expr* y = read_box(a[1],mode);
    if (!y) { expr_free(x); return NULL; }
    if (!strcmp(h,"UnderoverscriptBox") && n == 3) {
        Expr* z = read_box(a[2],mode);
        if (z) return TREE("Underoverscript",x,y,z);
    }
    if (h == SYM_FractionBox && n == 2) return quotient(x,y);
    if (h == SYM_RadicalBox && n == 2) return TREE(SYM_Power,x,quotient(expr_new_integer(1),y));
    if (h == SYM_SuperscriptBox) {
        const char* script = notation_read_rules() && a[1]->type == EXPR_STRING ? notation_script(y) : NULL;
        if (script && token(a[1],y->data.symbol.name)) {
            expr_free(y);
            return TREE(script,x);
        }
        return TREE(SYM_Power,x,y);
    }
    if (h == SYM_SubsuperscriptBox && n == 3) {
        Expr* z = read_box(a[2],mode);
        if (z) return TREE(SYM_Power,TREE(SYM_Subscript,x,y),z);
    }
    expr_free(x);
    expr_free(y);
    return NULL;
}

Expr* lb_read_boxes_checked(Expr* box, const char* form, bool strip_style, Expr** diagnostic) {
    if (diagnostic) *diagnostic = NULL;
    if (form != SYM_StandardForm && form != SYM_TraditionalForm) return NULL;
    Expr* result = read_box(box,(ReadMode){form == SYM_TraditionalForm,strip_style,NULL,diagnostic});
    if (result) parse_materialize_user_symbols(result);
    return result;
}

Expr* lb_read_boxes(Expr* box, const char* form, bool strip_style) {
    return lb_read_boxes_checked(box,form,strip_style,NULL);
}

/* Lower a parsed box expression to InputForm text for linear input. */
static bool box_to_text(const Expr* b, Buf* out) {
    if (b->type == EXPR_STRING) { buf_str(out, b->data.string); return true; }
    if (b->type != EXPR_FUNCTION || b->data.function.head->type != EXPR_SYMBOL) {
        char* t = expr_to_string_fullform((Expr*)b);   /* a number or symbol */
        if (!t) return false;
        buf_str(out, t);
        free(t);
        return true;
    }
    const char* h = b->data.function.head->data.symbol.name;
    size_t n = b->data.function.arg_count;
    Expr* const* A = b->data.function.args;
    const char* fn = NULL;
    if (h == SYM_SuperscriptBox && n == 2) fn = "Power";
    else if (h == SYM_SubscriptBox && n == 2) fn = "Subscript";
    else if (strcmp(h, "SqrtBox") == 0 && n == 1) fn = "Sqrt";
    else if (h == SYM_OverscriptBox && n == 2) fn = "Overscript";
    else if (strcmp(h, "UnderscriptBox") == 0 && n == 2) fn = "Underscript";
    else if (strcmp(h, "UnderoverscriptBox") == 0 && n == 3) fn = "Underoverscript";
    /* SubsuperscriptBox[a, b, c] displays (and so stands for) Subscript[a, b]^c,
     * RadicalBox[a, n] the n-th root a^(1/n). */
    if (h == SYM_SubsuperscriptBox && n == 3) {
        buf_str(out, "Power[Subscript[(");
        if (!box_to_text(A[0], out)) return false;
        buf_str(out, "), (");
        if (!box_to_text(A[1], out)) return false;
        buf_str(out, ")], (");
        if (!box_to_text(A[2], out)) return false;
        buf_str(out, ")]");
        return true;
    }
    if (strcmp(h, "FractionBox") == 0 && n == 2) {   /* (a)/(b) */
        buf_str(out, "((");
        if (!box_to_text(A[0], out)) return false;
        buf_str(out, ")/(");
        if (!box_to_text(A[1], out)) return false;
        buf_str(out, "))");
        return true;
    }
    if (strcmp(h, "RadicalBox") == 0 && n == 2) {
        buf_str(out, "Power[(");
        if (!box_to_text(A[0], out)) return false;
        buf_str(out, "), 1/(");
        if (!box_to_text(A[1], out)) return false;
        buf_str(out, ")]");
        return true;
    }
    if (fn) {
        buf_str(out, fn);
        buf_str(out, "[");
        for (size_t i = 0; i < n; i++) {
            if (i) buf_str(out, ", ");
            buf_str(out, "(");
            if (!box_to_text(A[i], out)) return false;
            buf_str(out, ")");
        }
        buf_str(out, "]");
        return true;
    }
    if (h == SYM_RowBox && n == 1 && A[0]->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < A[0]->data.function.arg_count; i++)
            if (!box_to_text(A[0]->data.function.args[i], out)) return false;
        return true;
    }
    /* Wrappers that display their first argument. */
    if (n >= 1 && (strcmp(h, "FormBox") == 0 || strcmp(h, "StyleBox") == 0 ||
                   h == SYM_TagBox || strcmp(h, "AdjustmentBox") == 0))
        return box_to_text(A[0], out);
    /* InterpretationBox[boxes, expr, ...] stands for expr. */
    if (strcmp(h, "InterpretationBox") == 0 && n >= 2) {
        char* t = expr_to_string_fullform(A[1]);
        if (!t) return false;
        buf_str(out, "(");
        buf_str(out, t);
        buf_str(out, ")");
        free(t);
        return true;
    }
    return false;
}

/* \*Box[...] at p (just past the \*): parse the box expression, its \( X \)
 * arguments read as the box strings "X", lower it, and return the position
 * after it; NULL on error. */
static const char* star_box(const char* p, Buf* out) {
    Buf src = {0};
    int depth = 0;
    const char* q = p;
    /* the head, then a balanced [...] */
    while (*q && *q != '[' && (*q == '`' || *q == '$' || (*q >= '0' && *q <= '9') ||
                               (*q >= 'A' && *q <= 'Z') || (*q >= 'a' && *q <= 'z'))) q++;
    if (*q != '[' || q == p) { free(src.s); return NULL; }
    buf_add(&src, p, (size_t)(q - p));
    while (*q) {
        size_t l = 0;
        char c = lb_ctl(q, &l);
        if (c == '(') {
            const char* cend = NULL;
            const char* after = group_close(q + l, &cend);
            if (!after) { free(src.s); return NULL; }
            Buf inner = {0};
            if (!group_text(q + l, cend, &inner)) { free(inner.s); free(src.s); return NULL; }
            buf_str(&src, "\"");
            for (size_t i = 0; i < inner.n; i++) {
                if (inner.s[i] == '"' || inner.s[i] == '\\') buf_add(&src, "\\", 1);
                buf_add(&src, inner.s + i, 1);
            }
            buf_str(&src, "\"");
            free(inner.s);
            q = after;
            continue;
        }
        if (c) { free(src.s); return NULL; }      /* a stray \) or \* */
        if (*q == '"') {
            const char* e = skip_string(q);
            if (!e) { free(src.s); return NULL; }
            buf_add(&src, q, (size_t)(e - q));
            q = e;
            continue;
        }
        if (*q == '[' || *q == '{') depth++;
        if (*q == ']' || *q == '}') depth--;
        buf_add(&src, q, 1);
        q++;
        if (depth == 0) break;
    }
    if (depth != 0 || src.oom) { free(src.s); return NULL; }
    Expr* box = parse_expression(src.s);
    free(src.s);
    if (!box) return NULL;
    buf_str(out, "(");
    bool ok = box_to_text(box, out);
    buf_str(out, ")");
    expr_free(box);
    return ok ? q : NULL;
}

/* ---- the infix box escapes ------------------------------------------------
 *
 * group_text tokenises the group content into box OPERANDS (already lowered to
 * InputForm text), box OPERATORS (the escapes), whitespace and the other
 * characters, then parses each run of operands and operators by the tiers in
 * the header comment and emits the expression they stand for as function-call
 * text, which carries its own grouping. Everything else is copied. */

enum { LT_UNIT, LT_OP, LT_WS, LT_CH };

typedef struct {
    int kind;
    char op;            /* LT_OP: '^' '_' '%' '&' '+' '/' '@' */
    char* text;         /* LT_UNIT / LT_WS / LT_CH: owned */
    char* inner;        /* LT_UNIT of a bare \( \) group: its contents, owned */
} LTok;

typedef struct { LTok* t; size_t n, cap; bool oom; } LToks;

static void ltoks_free(LToks* v) {
    for (size_t i = 0; i < v->n; i++) { free(v->t[i].text); free(v->t[i].inner); }
    free(v->t);
}

static void ltoks_push(LToks* v, int kind, char op, char* text, char* inner) {
    if (v->n == v->cap) {
        size_t cap = v->cap ? 2 * v->cap : 16;
        LTok* t = realloc(v->t, cap * sizeof(LTok));
        if (!t) { v->oom = true; free(text); free(inner); return; }
        v->t = t; v->cap = cap;
    }
    v->t[v->n].kind = kind; v->t[v->n].op = op;
    v->t[v->n].text = text; v->t[v->n].inner = inner;
    v->n++;
}

static char* dup_range(const char* p, size_t n) {
    char* d = malloc(n + 1);
    if (!d) return NULL;
    memcpy(d, p, n);
    d[n] = '\0';
    return d;
}

static bool lb_ident_char(unsigned char c) {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') ||
           c == '$' || c == '`' || c == '_' || c >= 0x80;
}

/* Past the bracket opening at p (one of ( [ {), its contents lowered between
 * the brackets into out; NULL if unbalanced. Strings and \( \) groups inside
 * are skipped over when matching. */
static const char* bracket_unit(const char* p, const char* end, Buf* out) {
    const char* q = p + 1;
    int depth = 1;
    while (q < end) {
        size_t l = 0;
        char c = lb_ctl(q, &l);
        if (c == '(') {
            const char* cend = NULL;
            q = group_close(q + l, &cend);
            if (!q || q > end) return NULL;
            continue;
        }
        if (c) { q += l; continue; }
        if (*q == '\\' && q + 1 < end) { q += 2; continue; }
        if (*q == '"') { q = skip_string(q); if (!q || q > end) return NULL; continue; }
        if (*q == '(' || *q == '[' || *q == '{') depth++;
        else if (*q == ')' || *q == ']' || *q == '}') {
            if (--depth == 0) break;
        }
        q++;
    }
    if (q >= end) return NULL;
    buf_add(out, p, 1);
    if (!group_text(p + 1, q, out)) return NULL;
    buf_add(out, q, 1);
    return q + 1;
}

/* One box operand at p, lowered into out: a primary and its postfix forms.
 * NULL when no operand starts at p (and nothing is written); *bad is set on a
 * malformed one. A bare \( \) group's contents go to *inner when it is the
 * whole operand. */
static const char* scan_unit(const char* p, const char* end, Buf* out, Buf* inner, bool* bad) {
    size_t l = 0;
    char c = lb_ctl(p, &l);
    const char* q = NULL;
    bool group = false;
    if (c == '(') {
        const char* cend = NULL;
        const char* after = group_close(p + l, &cend);
        if (!after || after > end) { *bad = true; return NULL; }
        Buf g = {0};
        if (!group_text(p + l, cend, &g)) { free(g.s); *bad = true; return NULL; }
        buf_str(out, "(");
        if (g.s) buf_str(out, g.s);
        buf_str(out, ")");
        if (inner && g.s) buf_str(inner, g.s);
        free(g.s);
        q = after;
        group = true;
    } else if (c == '*') {
        q = star_box(p + l, out);
        if (!q || q > end) { *bad = true; return NULL; }
    } else if (c) {
        return NULL;                              /* an operator escape */
    } else if (*p == '"') {
        q = skip_string(p);
        if (!q || q > end) { *bad = true; return NULL; }
        buf_add(out, p, (size_t)(q - p));
    } else if (*p == '(' || *p == '[' || *p == '{') {
        q = bracket_unit(p, end, out);
        if (!q) { *bad = true; return NULL; }
    } else if ((*p >= '0' && *p <= '9') || (*p == '.' && p + 1 < end && p[1] >= '0' && p[1] <= '9')) {
        q = p;                                    /* 12, 1.5, 2.5`20, 1.*^-3 */
        while (q < end && ((*q >= '0' && *q <= '9') || *q == '.')) q++;
        while (q < end && *q == '`') {
            q++;
            while (q < end && ((*q >= '0' && *q <= '9') || *q == '.' || *q == '`')) q++;
        }
        if (q + 1 < end && q[0] == '*' && q[1] == '^') {
            const char* r = q + 2;
            if (r < end && (*r == '-' || *r == '+')) r++;
            if (r < end && *r >= '0' && *r <= '9') {
                while (r < end && *r >= '0' && *r <= '9') r++;
                q = r;
            }
        }
        buf_add(out, p, (size_t)(q - p));
    } else if (*p == '#' || *p == '%') {          /* slots, Out */
        q = p + 1;
        while (q < end && (*q == *p || lb_ident_char((unsigned char)*q))) q++;
        buf_add(out, p, (size_t)(q - p));
    } else if (lb_ident_char((unsigned char)*p) || (*p == '\\' && p + 1 < end && p[1] == '[')) {
        q = p;                                    /* symbols, x_h, \[Alpha] */
        while (q < end) {
            if (*q == '\\' && q + 1 < end && q[1] == '[') {
                const char* r = q + 2;
                while (r < end && *r != ']') r++;
                if (r >= end) break;
                q = r + 1;
            } else if (lb_ident_char((unsigned char)*q) && !lb_ctl(q, &l)) {
                q++;
            } else break;
        }
        buf_add(out, p, (size_t)(q - p));
    } else {
        return NULL;
    }
    /* Postfix forms bind tighter than every box operator. */
    for (;;) {
        if (q < end && *q == '[') {
            q = bracket_unit(q, end, out);
            if (!q) { *bad = true; return NULL; }
        } else if (q < end && *q == '\'') {
            buf_add(out, q++, 1);
        } else if (q < end && *q == '!' && !(q + 1 < end && q[1] == '=')) {
            buf_add(out, q++, 1);
        } else if (q + 1 < end && *q == '@' && q[1] != '@' && q[1] != '*') {
            Buf rhs = {0};
            const char* r = scan_unit(q + 1, end, &rhs, NULL, bad);
            if (!r) { free(rhs.s); if (*bad) return NULL; break; }
            buf_str(out, "@");
            if (rhs.s) buf_str(out, rhs.s);
            free(rhs.s);
            q = r;
        } else break;
        group = false;
    }
    if (!group && inner) { free(inner->s); inner->s = NULL; inner->n = inner->cap = 0; }
    return q;
}

static bool lb_tokenize(const char* p, const char* end, LToks* v) {
    while (p < end && !v->oom) {
        size_t l = 0;
        char c = lb_ctl(p, &l);
        if (c == '!') { p += l; continue; }
        if (c == '^' || c == '_' || c == '%' || c == '&' || c == '+' || c == '/' || c == '@') {
            ltoks_push(v, LT_OP, c, NULL, NULL);
            p += l;
            continue;
        }
        if (c && c != '(' && c != '*') return false;   /* a stray \) or \` */
        /* "\ " is a space token in box text (p^\ 2 is RowBox[{p, ^, " ", 2}],
         * which reads as p^2): lower it to a plain space. */
        if (*p == '\\' && p + 1 < end && p[1] == ' ') {
            ltoks_push(v, LT_WS, 0, dup_range(" ", 1), NULL);
            p += 2;
            continue;
        }
        if (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r') {
            const char* q = p;
            while (q < end && (*q == ' ' || *q == '\t' || *q == '\n' || *q == '\r')) q++;
            ltoks_push(v, LT_WS, 0, dup_range(p, (size_t)(q - p)), NULL);
            p = q;
            continue;
        }
        Buf u = {0}, in = {0};
        bool bad = false;
        const char* q = scan_unit(p, end, &u, &in, &bad);
        if (bad || u.oom || in.oom) { free(u.s); free(in.s); return false; }
        if (q) {
            ltoks_push(v, LT_UNIT, 0, u.s ? u.s : dup_range("", 0), in.s);
            p = q;
            continue;
        }
        free(u.s); free(in.s);
        size_t n = (*p == '\\' && p + 1 < end) ? 2 : 1;   /* other text */
        ltoks_push(v, LT_CH, 0, dup_range(p, n), NULL);
        p += n;
    }
    return !v->oom;
}

typedef struct { const LToks* v; size_t i; bool fail; } LParse;

static size_t lp_skip_ws(const LParse* P, size_t i) {
    while (i < P->v->n && P->v->t[i].kind == LT_WS) i++;
    return i;
}

/* Consume the operator `op` if it is next (across whitespace). */
static bool lp_take(LParse* P, char op) {
    size_t j = lp_skip_ws(P, P->i);
    if (j < P->v->n && P->v->t[j].kind == LT_OP && P->v->t[j].op == op) { P->i = j + 1; return true; }
    return false;
}

typedef char* (*LTier)(LParse*);

static char* lp_frac(LParse* P);
static char* lp_sqrt(LParse* P);

/* A right operand: optional signs, then the tier. */
static char* lp_signed(LParse* P, LTier tier) {
    size_t j = lp_skip_ws(P, P->i);
    if (j < P->v->n && P->v->t[j].kind == LT_CH &&
        (strcmp(P->v->t[j].text, "-") == 0 || strcmp(P->v->t[j].text, "+") == 0)) {
        P->i = j + 1;
        char* r = lp_signed(P, tier);
        if (!r) return NULL;
        Buf b = {0};
        buf_str(&b, P->v->t[j].text[0] == '-' ? "(-" : "(+");
        buf_str(&b, r);
        buf_str(&b, ")");
        free(r);
        return b.oom ? (free(b.s), (char*)NULL) : b.s;
    }
    return tier(P);
}

/* "head[a, b]" or "head[a, b, c]" (c may be NULL); frees the arguments. */
static char* lp_call(const char* head, char* a, char* b, char* c) {
    Buf o = {0};
    if (a && b) {
        buf_str(&o, head); buf_str(&o, "[");
        buf_str(&o, a); buf_str(&o, ", "); buf_str(&o, b);
        if (c) { buf_str(&o, ", "); buf_str(&o, c); }
        buf_str(&o, "]");
    }
    bool ok = a && b && !o.oom;
    free(a); free(b); free(c);
    if (!ok) { free(o.s); return NULL; }
    return o.s;
}

/* The innermost operand: a unit (its contents, for a bare group). */
static char* lp_unit(LParse* P) {
    size_t j = lp_skip_ws(P, P->i);
    if (j < P->v->n && P->v->t[j].kind == LT_OP && P->v->t[j].op == '@') return lp_sqrt(P);
    if (j >= P->v->n || P->v->t[j].kind != LT_UNIT) { P->fail = true; return NULL; }
    P->i = j + 1;
    const LTok* t = &P->v->t[j];
    const char* txt = t->inner ? t->inner : t->text;
    return dup_range(txt, strlen(txt));
}

/* \& \+ (and their \% second script), grouping to the right. */
static char* lp_over(LParse* P) {
    char* b = lp_unit(P);
    if (!b) return NULL;
    char op = lp_take(P, '&') ? '&' : lp_take(P, '+') ? '+' : 0;
    if (!op) return b;
    char* r = lp_signed(P, lp_over);
    if (!r) { free(b); return NULL; }
    if (lp_take(P, '%')) {
        char* r2 = lp_signed(P, lp_over);
        if (!r2) { free(b); free(r); return NULL; }
        /* UnderoverscriptBox[base, under, over] */
        return op == '+' ? lp_call("Underoverscript", b, r, r2)
                         : lp_call("Underoverscript", b, r2, r);
    }
    return lp_call(op == '&' ? "Overscript" : "Underscript", b, r, NULL);
}

/* Subscript[base, sub]^sup: the SubsuperscriptBox reading. */
static char* lp_subsup(char* base, char* sub, char* sup) {
    char* s = lp_call("Subscript", base, sub, NULL);
    if (!s) { free(sup); return NULL; }
    return lp_call("Power", s, sup, NULL);
}

/* \_ (and \_ \% sup), grouping to the right. */
static char* lp_sub(LParse* P) {
    char* b = lp_over(P);
    if (!b || !lp_take(P, '_')) return b;
    char* r = lp_signed(P, lp_sub);
    if (!r) { free(b); return NULL; }
    if (lp_take(P, '%')) {
        char* r2 = lp_signed(P, lp_sub);
        if (!r2) { free(b); free(r); return NULL; }
        return lp_subsup(b, r, r2);
    }
    return lp_call("Subscript", b, r, NULL);
}

/* \^ (and \^ \% sub), grouping to the right; its operand may be a \@ root. */
static char* lp_sup(LParse* P) {
    char* b = lp_sub(P);
    if (!b || !lp_take(P, '^')) return b;
    char* r = lp_signed(P, lp_sqrt);
    if (!r) { free(b); return NULL; }
    if (lp_take(P, '%')) {
        char* r2 = lp_signed(P, lp_sub);
        if (!r2) { free(b); free(r); return NULL; }
        return lp_subsup(b, r2, r);
    }
    return lp_call("Power", b, r, NULL);
}

/* \@a (and \@a \% n), prefix; otherwise a script expression. */
static char* lp_sqrt(LParse* P) {
    if (!lp_take(P, '@')) return lp_sup(P);
    char* a = lp_signed(P, lp_sqrt);
    if (!a) return NULL;
    if (lp_take(P, '%')) {
        char* n = lp_signed(P, lp_sqrt);
        if (!n) { free(a); return NULL; }
        Buf inv = {0};
        buf_str(&inv, "1/(");
        buf_str(&inv, n);
        buf_str(&inv, ")");
        free(n);
        if (inv.oom) { free(a); free(inv.s); return NULL; }
        return lp_call("Power", a, inv.s, NULL);
    }
    Buf o = {0};
    buf_str(&o, "Sqrt[");
    buf_str(&o, a);
    buf_str(&o, "]");
    free(a);
    if (o.oom) { free(o.s); return NULL; }
    return o.s;
}

/* \/ , grouping to the left. */
static char* lp_frac(LParse* P) {
    char* l = lp_sqrt(P);
    while (l && lp_take(P, '/')) {
        char* r = lp_signed(P, lp_sqrt);
        if (!r) { free(l); return NULL; }
        /* (a)/(b), as a FractionBox reads (not a held Divide[a, b]). */
        Buf o = {0};
        buf_str(&o, "(("); buf_str(&o, l); buf_str(&o, ")/("); buf_str(&o, r); buf_str(&o, "))");
        free(l); free(r);
        if (o.oom) { free(o.s); return NULL; }
        l = o.s;
    }
    return l;
}

/* The InputForm text of the group content [p, end). */
static bool group_text(const char* p, const char* end, Buf* out) {
    LToks v = {0};
    if (!lb_tokenize(p, end, &v)) { ltoks_free(&v); return false; }
    LParse P = { &v, 0, false };
    bool ok = true;
    while (ok && P.i < v.n) {
        const LTok* t = &v.t[P.i];
        bool box = false;
        if (t->kind == LT_OP) {
            if (t->op != '@') { ok = false; break; }   /* no left operand */
            box = true;
        } else if (t->kind == LT_UNIT) {
            size_t j = lp_skip_ws(&P, P.i + 1);
            box = j < v.n && v.t[j].kind == LT_OP && v.t[j].op != '@';
        }
        if (!box) { buf_str(out, t->text); P.i++; continue; }
        char* e = lp_frac(&P);
        if (!e || P.fail) { free(e); ok = false; break; }
        /* Parenthesised, so the call text cannot fuse with its neighbours
         * (2x\^2 is 2 (x^2), a.b\^2 is a . (b^2)). */
        buf_str(out, "(");
        buf_str(out, e);
        buf_str(out, ")");
        free(e);
    }
    ltoks_free(&v);
    return ok && !out->oom;
}

char* lb_group_to_input(const char* p, const char** end) {
    size_t open = lb_group_open(p);
    if (!open) return NULL;
    const char* cend = NULL;
    const char* after = group_close(p + open, &cend);
    if (!after) return NULL;
    Buf out = {0};
    buf_str(&out, "(");
    if (!group_text(p + open, cend, &out)) { free(out.s); return NULL; }
    buf_str(&out, ")");
    if (out.oom) { free(out.s); return NULL; }
    *end = after;
    return out.s;
}
