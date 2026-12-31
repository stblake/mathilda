/* texttable.c -- see texttable.h. */

#include "texttable.h"

#include "eval.h"
#include "parse.h"
#include "sym_names.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static bool is_blank(char c) { return c == ' ' || c == '\t' || c == '\f' || c == '\v'; }
static bool is_digit(char c) { return c >= '0' && c <= '9'; }

/* A growing array of owned expressions. */
typedef struct { Expr** v; size_t n, cap; } Items;

static void items_push(Items* it, Expr* e)
{
    if (it->n == it->cap) {
        size_t cap = it->cap ? it->cap * 2 : 8;
        Expr** v = realloc(it->v, cap * sizeof *v);
        if (!v) { expr_free(e); return; }
        it->v = v;
        it->cap = cap;
    }
    it->v[it->n++] = e;
}

static Expr* items_list(Items* it)
{
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), it->n ? it->v : NULL, it->n);
    free(it->v);
    return l;
}

static Expr* string_of(const char* s, size_t n)
{
    char* t = malloc(n + 1);
    if (!t) return expr_new_string("");
    memcpy(t, s, n);
    t[n] = '\0';
    return expr_new_string_adopt(t);
}

/* The next field at *p (before end): sets [*b, *e) to its text and *quoted,
 * advances *p past it. False when only blanks are left. */
static bool next_field(const char** p, const char* end, const char** b, const char** e, bool* quoted)
{
    const char* s = *p;
    while (s < end && is_blank(*s)) s++;
    if (s == end) { *p = s; return false; }
    if (*s == '"') {
        const char* q = s + 1;
        while (q < end && *q != '"') q++;
        if (q < end && (q + 1 == end || is_blank(q[1]))) {
            *b = s + 1; *e = q; *quoted = true;
            *p = q + 1;
            return true;
        }
    }
    *b = s; *quoted = false;
    while (s < end && !is_blank(*s)) s++;
    *e = *p = s;
    return true;
}

/* The number a field spells, or NULL: an optional sign, an optional "$",
 * digits (grouped by commas in threes or not), an optional fraction and an
 * optional e / d exponent. */
static Expr* number_of(const char* s, size_t n)
{
    char small[64];
    char* t;
    size_t i = 0, w = 0, digits = 0, run = 0;
    bool grouped = false, real = false, bad = false;
    Expr* out;

    if (n == 0 || !(is_digit(s[0]) || strchr("+-.$", s[0]))) return NULL;
    t = n + 8 <= sizeof small ? small : malloc(n + 8);
    if (!t) return NULL;
    if (s[i] == '+' || s[i] == '-') { if (s[i] == '-') t[w++] = '-'; i++; }
    if (i < n && s[i] == '$') i++;
    for (; i < n && (is_digit(s[i]) || s[i] == ','); i++) {
        if (s[i] == ',') {
            if (digits == 0 || (grouped ? run != 3 : run > 3)) { bad = true; break; }
            grouped = true;
            run = 0;
        } else { t[w++] = s[i]; digits++; run++; }
    }
    if (grouped && run != 3) bad = true;
    if (digits == 0) t[w++] = '0';
    if (!bad && i < n && s[i] == '.') {
        real = true;
        t[w++] = '.';
        for (i++; i < n && is_digit(s[i]); i++) { t[w++] = s[i]; digits++; }
    }
    if (digits == 0) bad = true;
    if (!bad && i < n && strchr("eEdD", s[i])) {
        size_t x = 0;
        if (!real) t[w++] = '.';
        real = true;
        t[w++] = 'e';
        if (++i < n && (s[i] == '+' || s[i] == '-')) t[w++] = s[i++];
        for (; i < n && is_digit(s[i]); i++, x++) t[w++] = s[i];
        if (x == 0) bad = true;
    }
    t[w] = '\0';
    if (bad || i < n) out = NULL;
    else if (!real && digits <= 18) out = expr_new_integer(strtoll(t, NULL, 10));
    else {
        double d = real && digits <= 17 ? strtod(t, NULL) : 0.0;
        if (real && digits <= 17 && d - d == 0.0 && (d != 0.0 || !strchr(t, 'e')))
            out = expr_new_real(d);
        else {
            /* A big integer, more digits than a machine number holds, or an
             * exponent out of its range: the parser's numeral ("*^" for e). */
            char* u = malloc(w + 4);
            char* x = strchr(t, 'e');
            Expr* p = NULL;
            if (u && x) {
                memcpy(u, t, (size_t)(x - t));
                strcpy(u + (x - t), "*^");
                strcat(u, x + 1 + (x[1] == '+'));
            } else if (u) strcpy(u, t);
            if (u) p = parse_expression(u);
            free(u);
            out = p ? evaluate(p) : NULL;
            expr_free(p);
        }
    }
    if (t != small) free(t);
    return out;
}

Expr* text_table(const char* text, size_t len)
{
    Items rows = { NULL, 0, 0 };
    const char* p = text;
    const char* end = text + len;
    while (p < end) {
        const char* eol = memchr(p, '\n', (size_t)(end - p));
        const char *b, *e;
        bool quoted;
        Items row = { NULL, 0, 0 };
        if (!eol) eol = end;
        while (next_field(&p, eol, &b, &e, &quoted)) {
            Expr* v = quoted ? NULL : number_of(b, (size_t)(e - b));
            items_push(&row, v ? v : string_of(b, (size_t)(e - b)));
        }
        items_push(&rows, items_list(&row));
        p = eol + 1;
    }
    return items_list(&rows);
}

Expr* text_words(const char* text, size_t len)
{
    Items words = { NULL, 0, 0 };
    const char* p = text;
    const char* end = text + len;
    while (p < end) {
        const char* b;
        while (p < end && (is_blank(*p) || *p == '\n')) p++;
        b = p;
        while (p < end && !is_blank(*p) && *p != '\n') p++;
        if (p > b) items_push(&words, string_of(b, (size_t)(p - b)));
    }
    return items_list(&words);
}

bool text_is_tabular(const char* text, size_t len)
{
    const char* p = text;
    const char* end = text + len;
    size_t rows = 0, width = 0;
    bool closed = false;                 /* a blank line followed the block */
    while (p < end) {
        const char* eol = memchr(p, '\n', (size_t)(end - p));
        const char *b, *e;
        bool quoted;
        size_t n = 0;
        if (!eol) eol = end;
        while (next_field(&p, eol, &b, &e, &quoted)) n++;
        if (n == 0) closed = rows > 0;
        else if (closed || (rows > 0 && n != width)) return false;
        else { width = n; rows++; }
        p = eol + 1;
    }
    return rows >= 2;
}
