#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "print_latex.h"
#include "test_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

void test_print_basic() {
    // We can't easily capture stdout here without pipe/dup, 
    // but we can check if it returns Null.
    Expr* e = parse_expression("Print[1, \" \", x + y]");
    Expr* res = evaluate(e);
    ASSERT(res != NULL);
    ASSERT(res->type == EXPR_SYMBOL);
    ASSERT(strcmp(res->data.symbol.name, "Null") == 0);
    expr_free(e);
    expr_free(res);
}

void test_fullform_wrapper() {
    Expr* e = parse_expression("Print[FullForm[x + y]]");
    Expr* res = evaluate(e);
    ASSERT(res != NULL);
    ASSERT(strcmp(res->data.symbol.name, "Null") == 0);
    expr_free(e);
    expr_free(res);
}

void test_inputform_wrapper() {
    Expr* e = parse_expression("Print[InputForm[x + y]]");
    Expr* res = evaluate(e);
    ASSERT(res != NULL);
    ASSERT(strcmp(res->data.symbol.name, "Null") == 0);
    expr_free(e);
    expr_free(res);
}


/* Regression: a negative bigint term in a Plus must print as " - <abs>"
 * rather than " + -<abs>". This previously affected only bignum coefficients
 * (int64 terms were already handled). */
void test_negative_bigint_in_plus() {
    /* Top-level negative bigint term: x - Fibonacci[100] y. */
    Expr* e = parse_expression("x - Fibonacci[100] y");
    Expr* res = evaluate(e);
    char* str = expr_to_string(res);
    ASSERT(strstr(str, "+ -") == NULL);
    ASSERT(strstr(str, "- 354224848179261915075 y") != NULL);
    free(str);
    expr_free(e);
    expr_free(res);

    /* Bare negative bigint plus a symbol. */
    Expr* e2 = parse_expression("-Fibonacci[100] + x");
    Expr* res2 = evaluate(e2);
    char* str2 = expr_to_string(res2);
    ASSERT(strstr(str2, "+ -") == NULL);
    ASSERT(strncmp(str2, "-354224848179261915075", 22) == 0);
    free(str2);
    expr_free(e2);
    expr_free(res2);
}

/* A coefficient of exactly INT64_MIN: its negation does not fit an int64,
 * and the printer used to emit "--9223372036854775808". */
void test_int64_min_coefficient() {
    const char* in[3] = { "-9223372036854775808 x", "x - 9223372036854775808 y",
                          "-9223372036854775808 (1 + x)" };
    const char* out[3] = { "-9223372036854775808 x", "x - 9223372036854775808 y",
                           "-9223372036854775808 (1 + x)" };
    for (int i = 0; i < 3; i++) {
        Expr* e = parse_expression(in[i]);
        Expr* res = evaluate(e);
        char* str = expr_to_string(res);
        ASSERT_STR_EQ(out[i], str);
        free(str);
        expr_free(e);
        expr_free(res);
    }
}

void test_holdform() {
    Expr* e = parse_expression("HoldForm[1 + 1]");
    Expr* res = evaluate(e);
    
    char* str = expr_to_string(res);
    ASSERT(strcmp(str, "1 + 1") == 0);
    free(str);
    
    char* full = expr_to_string_fullform(res);
    ASSERT(strcmp(full, "HoldForm[Plus[1, 1]]") == 0);
    free(full);

    /* HoldForm must be transparent in LaTeX too (notebook rendering), not leak
     * "HoldForm[...]". This is what makes Trace[]'s HoldForm-wrapped steps
     * render cleanly in the notebook. */
    char* tex = expr_to_latex(res);
    ASSERT(strcmp(tex, "1+1") == 0);
    free(tex);

    expr_free(e);
    expr_free(res);
}

void test_series_latex() {
    /* SeriesData must render as the series it represents in LaTeX (notebook),
     * not as the raw SeriesData[...] container — matching the plain printer.
     * Regression for gh #22. Also checks negative rational coefficients show
     * as subtraction (x - 1/6 x^3), not "+ -1/6". */
    Expr* e = parse_expression("Series[Sin[x], {x, 0, 5}]");
    Expr* res = evaluate(e);

    char* str = expr_to_string(res);
    ASSERT(strcmp(str, "x - 1/6 x^3 + 1/120 x^5 + O[x]^6") == 0);
    free(str);

    char* tex = expr_to_latex(res);
    ASSERT(strcmp(tex, "x-\\frac{1}{6}\\,x^{3}+\\frac{1}{120}\\,x^{5}+O[x]^{6}") == 0);
    free(tex);

    expr_free(e);
    expr_free(res);
}

void test_operator_latex() {
    /* Every infix head used to fall through the LaTeX printer's generic
     * `Head[a, b]` arm, so the notebook typeset a DSolve answer as
     * `Rule[y[x], ...]` -- FullForm dressed up as mathematics, and the most
     * visible output in the application, since every Solve/DSolve/Reduce result
     * is built from these heads.
     *
     * Parsed and NOT evaluated: the printer is what is under test, and
     * evaluation would answer the comparisons instead of printing them. */
    static const struct { const char* in; const char* tex; } cases[] = {
        {"a -> b",        "a\\to b"},
        /* A delayed rule is a different object; one glyph for both would make
           `a -> b` and `a :> b` indistinguishable once typeset. */
        {"a :> b",        "a:\\to b"},
        {"x == 1",        "x=1"},
        {"x == -1",       "x=-1"},                 /* an atom stays bare: not (-1) */
        {"a != b",        "a\\neq b"},
        {"a <= b",        "a\\leq b"},
        {"a >= b",        "a\\geq b"},
        {"a && b",        "a\\land b"},
        {"a && b || c",   "a\\land b\\lor c"},      /* && binds tighter: no parens */
        {"(a || b) && c", "\\left(a\\lor b\\right)\\land c"},
        {"!a",            "\\neg a"},
        {"1 < x < 2",     "1<x<2"},                 /* the Inequality chain */
        {"{a -> 1}",      "\\{a\\to 1\\}"},
        {"(a -> b)^2",    "(a\\to b)^{2}"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        char* tex = expr_to_latex(e);
        if (!tex || strcmp(tex, cases[i].tex) != 0)
            printf("  %s -> \"%s\", expected \"%s\"\n",
                   cases[i].in, tex ? tex : "(null)", cases[i].tex);
        ASSERT(tex && strcmp(tex, cases[i].tex) == 0);
        free(tex);
        expr_free(e);
    }

    /* True/False/Null are words: math mode would set `False` as a product of
     * five italic variables. */
    Expr* f = parse_expression("False");
    char* tex = expr_to_latex(f);
    ASSERT(tex && strcmp(tex, "\\text{False}") == 0);
    free(tex);
    expr_free(f);
}

void test_standardform_latex() {
    /* StandardForm is the notebook's default display: Mathilda's own names
     * typeset (Sin[x], not \sin(x)), upright symbols, the language's operator
     * spellings (==, &&), and E/I as the double-struck ⅇ/ⅈ. Fractions, powers
     * and Sqrt stay two-dimensional. TraditionalForm (expr_to_latex) must be
     * untouched by any of it -- test_operator_latex pins that side.
     *
     * Parsed, not evaluated, except where noted, so the printer is what is
     * under test. */
    static const struct { const char* in; const char* tex; } cases[] = {
        {"Sin[x]",        "\\mathrm{Sin}{\\left[\\mathrm{x}\\right]}"},
        {"Log[2, z]",     "\\mathrm{Log}{\\left[2, \\mathrm{z}\\right]}"},
        {"Abs[q]",        "\\mathrm{Abs}{\\left[\\mathrm{q}\\right]}"},
        {"E^x",           "\xe2\x85\x87^{\\mathrm{x}}"},
        {"Sqrt[y]",       "\\sqrt{\\mathrm{y}}"},
        {"x^(1/3)",       "\\mathrm{x}^{\\frac{1}{3}}"},   /* no surd */
        {"x == 1",        "\\mathrm{x}\\mathrel{==}1"},
        {"a && b || c",   "\\mathrm{a}\\mathrel{\\&\\&}\\mathrm{b}\\mathrel{||}\\mathrm{c}"},
        {"!a",            "!\\mathrm{a}"},
        {"a === b",       "\\mathrm{a}\\mathrel{===}\\mathrm{b}"},
        {"a -> b",        "\\mathrm{a}\\to \\mathrm{b}"},
        {"Alpha",         "\\mathrm{Alpha}"},     /* a NAME, not the letter */
        {"Pi",            "\\pi"},
        {"C[1]",          "\\mathrm{C}{\\left[1\\right]}"},
        {"$Version",      "\\mathrm{\\$Version}"},
        {"Binomial[n, k]","\\mathrm{Binomial}{\\left[\\mathrm{n}, \\mathrm{k}\\right]}"},
        /* The display wrappers switch notation for their subtree only. */
        {"{Sin[x], TraditionalForm[Cos[x]]}",
         "\\{\\mathrm{Sin}{\\left[\\mathrm{x}\\right]}, \\cos\\left(x\\right)\\}"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        char* tex = expr_to_latex_form(e, LATEX_FORM_STANDARD);
        if (!tex || strcmp(tex, cases[i].tex) != 0)
            printf("  %s -> \"%s\", expected \"%s\"\n",
                   cases[i].in, tex ? tex : "(null)", cases[i].tex);
        ASSERT(tex && strcmp(tex, cases[i].tex) == 0);
        free(tex);
        expr_free(e);
    }

    /* Complex numbers carry ⅈ (evaluated: Complex[3, 4] is an atom-like head). */
    Expr* c_in = parse_expression("3 + 4 I");
    Expr* c = evaluate(c_in);   /* evaluate borrows its argument */
    expr_free(c_in);
    char* ctex = expr_to_latex_form(c, LATEX_FORM_STANDARD);
    ASSERT(ctex && strcmp(ctex, "3+4\\,\xe2\x85\x88") == 0);
    free(ctex);
    expr_free(c);

    /* An outermost TraditionalForm asks for that notation outright: there is
     * no StandardForm rendering ("" -- the consumer shows the Traditional one),
     * while the TraditionalForm LaTeX is the wrapped expression's. */
    Expr* t = parse_expression("TraditionalForm[Sin[x]]");
    char* st = expr_to_latex_form(t, LATEX_FORM_STANDARD);
    char* tt = expr_to_latex(t);
    ASSERT(st && st[0] == '\0');
    ASSERT(tt && strcmp(tt, "\\sin\\left(x\\right)") == 0);
    free(st); free(tt);
    expr_free(t);

    /* ...and StandardForm inside TraditionalForm switches back. */
    Expr* s = parse_expression("StandardForm[Sin[x]]");
    char* ts = expr_to_latex(s);
    ASSERT(ts && strcmp(ts, "\\mathrm{Sin}{\\left[\\mathrm{x}\\right]}") == 0);
    free(ts);
    expr_free(s);

    /* A printer directive still has no typeset form in either notation. */
    Expr* d = parse_expression("InputForm[Sin[x]]");
    char* dt = expr_to_latex_form(d, LATEX_FORM_STANDARD);
    ASSERT(dt && dt[0] == '\0');
    free(dt);
    expr_free(d);

    /* As text the display wrappers are invisible -- except under InputForm. */
    Expr* p_in = parse_expression("TraditionalForm[Sin[x]^2]");
    Expr* p = evaluate(p_in);   /* evaluate borrows its argument */
    expr_free(p_in);
    char* ps = expr_to_string(p);
    ASSERT(ps && strcmp(ps, "Sin[x]^2") == 0);
    free(ps);
    expr_free(p);
    Expr* q_in = parse_expression("InputForm[Hold[StandardForm[x]]]");
    Expr* q = evaluate(q_in);   /* evaluate borrows its argument */
    expr_free(q_in);
    char* qs = expr_to_string(q);
    ASSERT(qs && strcmp(qs, "Hold[StandardForm[x]]") == 0);
    free(qs);
    expr_free(q);
}

void test_selectable_standardform() {
    /* The notebook's StandardForm is SELECTABLE: every rendered subexpression
     * is wrapped in \htmlData{mp=K}{...} and parts.text[K] is its InputForm,
     * which is what a reader copies after selecting part of a result. */
    Expr* in = parse_expression("(1 + x)/Sqrt[2 + y] + Sin[a b]");
    Expr* e = evaluate(in);              /* evaluate borrows its argument */
    expr_free(in);
    LatexParts parts;
    char* tex = expr_to_latex_selectable(e, &parts);
    ASSERT(tex != NULL);
    ASSERT(parts.count > 0);

    /* Part 0 is the whole result, and equals the plain text payload. */
    char* whole = expr_to_string(e);
    ASSERT(strcmp(parts.text[0], whole) == 0);
    free(whole);

    /* Every subexpression is a part -- including the reciprocal in the
     * denominator, which is drawn as one radical and so must select as one. */
    static const char* want[] = { "Sin[a b]", "a b", "(1 + x)/Sqrt[2 + y]",
                                  "1 + x", "Sqrt[2 + y]", "2 + y", "x", "y" };
    for (size_t w = 0; w < sizeof(want) / sizeof(want[0]); w++) {
        int found = 0;
        for (size_t k = 0; k < parts.count; k++)
            if (strcmp(parts.text[k], want[w]) == 0) { found = 1; break; }
        if (!found) printf("  missing part \"%s\"\n", want[w]);
        ASSERT(found);
    }

    /* One tag per part, numbered 0..count-1. */
    for (size_t k = 0; k < parts.count; k++) {
        char tag[48];
        snprintf(tag, sizeof(tag), "\\htmlData{mp=%zu}{", k);
        ASSERT(strstr(tex, tag) != NULL);
    }
    ASSERT(strstr(tex, "\\htmlData{mp=" ) == tex);   /* the whole is outermost */
    free(tex);
    latex_parts_free(&parts);
    ASSERT(parts.count == 0 && parts.text == NULL);

    /* An outer TraditionalForm has no StandardForm, so nothing is selectable. */
    Expr* t = parse_expression("TraditionalForm[Sin[x]]");
    char* tt = expr_to_latex_selectable(t, &parts);
    ASSERT(tt && tt[0] == '\0' && parts.count == 0);
    free(tt);
    expr_free(t);

    /* Over budget: plain untagged StandardForm, no parts. */
    Expr* big_in = parse_expression("Range[10000]");
    Expr* big = evaluate(big_in);
    expr_free(big_in);
    char* bt = expr_to_latex_selectable(big, &parts);
    ASSERT(bt && !strstr(bt, "htmlData") && parts.count == 0);
    free(bt);
    expr_free(big);
    expr_free(e);
}

void test_radical_body_unbracketed() {
    /* A radical groups its body: Sqrt[1 + x] is drawn as the radical over
     * 1+x, never over a bracketed (1+x). Both notations. */
    Expr* in = parse_expression("{Sqrt[1 + x], (1 + x)^(1/3)}");
    Expr* e = evaluate(in);
    expr_free(in);
    char* tt = expr_to_latex(e);
    ASSERT(tt && strcmp(tt, "\\{\\sqrt{1+x}, \\sqrt[3]{1+x}\\}") == 0);
    char* st = expr_to_latex_form(e, LATEX_FORM_STANDARD);
    ASSERT(st && strstr(st, "\\sqrt{1+\\mathrm{x}}") != NULL);
    free(tt); free(st);
    expr_free(e);
}

void test_printer_directive_has_no_latex() {
    /* InputForm, FullForm, TeXForm and NumberForm ask the printer for a
     * notation that is NOT StandardForm, and typesetting has only StandardForm
     * to offer. expr_to_latex must therefore answer with the empty string, the
     * signal both the notebook and the FFI read as "use the text payload".
     *
     * Before this, the wrapper leaked into the LaTeX -- `InputForm[\frac{1}
     * {2}]` -- and because the notebook prefers `latex` over the payload
     * whenever it is non-empty, `expr // InputForm` typeset the StandardForm
     * the reader had just asked not to see. The directive was, in effect,
     * ignored everywhere except the terminal REPL.
     *
     * Each case is checked BOTH ways: the plain printer still honours the
     * directive (that half always worked and must stay working), and the LaTeX
     * writer declines. The nested cases are the reason the check is a scan of
     * the whole tree rather than a look at the outermost head. */
    static const struct { const char* in; const char* text; } cases[] = {
        {"InputForm[1/2]",        "1/2"},
        {"FullForm[a + b]",       "Plus[a, b]"},
        {"TeXForm[a/b]",          "\\frac{a}{b}"},
        {"NumberForm[1.5, 2]",    "1.5"},
        {"Hold[InputForm[x]]",    "Hold[x]"},      /* nested, not at the top */
        {"{InputForm[1/2], 3}",   "{1/2, 3}"},     /* one directive in a list  */
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e   = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);

        char* str = expr_to_string(res);
        if (!str || strcmp(str, cases[i].text) != 0)
            printf("  %s -> text \"%s\", expected \"%s\"\n",
                   cases[i].in, str ? str : "(null)", cases[i].text);
        ASSERT(str && strcmp(str, cases[i].text) == 0);
        free(str);

        char* tex = expr_to_latex(res);
        if (!tex || tex[0] != '\0')
            printf("  %s -> latex \"%s\", expected \"\"\n",
                   cases[i].in, tex ? tex : "(null)");
        ASSERT(tex && tex[0] == '\0');
        free(tex);

        expr_free(e);
        expr_free(res);
    }

    /* The scan must not cost an ordinary expression its typesetting: a result
     * with no directive anywhere still renders. */
    Expr* plain = parse_expression("{1/2, Sqrt[x]}");
    char* ptex = expr_to_latex(plain);
    ASSERT(ptex && ptex[0] != '\0');
    free(ptex);
    expr_free(plain);
}

/* A factor inside a \frac slot must keep its parentheses whenever the slot
 * holds more than one factor: they are juxtaposed by implicit multiplication,
 * so a Plus among them that loses its brackets makes the typeset output state a
 * DIFFERENT expression.  Every factor was being rendered at precedence 0
 * ("never parenthesise"), which is right only for a slot's sole occupant, so
 * `a/(b (c + d))` came out as \frac{a}{b c+d}, i.e. (bc+d)/… — a wrong answer
 * in the typeset form, and the shape every third-kind elliptic answer has. */
void test_texform_fraction_parenthesisation() {
    static const struct { const char* in; const char* tex; } cases[] = {
        /* the bug: two or more factors in a slot */
        {"TeXForm[a/(b (c + d))]",   "\\frac{a}{b \\left(c+d\\right)}"},
        {"TeXForm[1/(x (1 + x))]",   "\\frac{1}{x \\left(1+x\\right)}"},
        {"TeXForm[x/((a + b) (c + d))]",
         "\\frac{x}{\\left(a+b\\right) \\left(c+d\\right)}"},
        {"TeXForm[(x + 1) (x + 2)/((x + 3) (x + 4))]",
         "\\frac{\\left(1+x\\right) \\left(2+x\\right)}"
         "{\\left(3+x\\right) \\left(4+x\\right)}"},
        /* a lone factor must NOT gain gratuitous brackets */
        {"TeXForm[1/(1 + x)]",       "\\frac{1}{1+x}"},
        {"TeXForm[(a + b)/(c + d)]", "\\frac{a+b}{c+d}"},
        {"TeXForm[a/b]",             "\\frac{a}{b}"},
        /* several atoms in a slot need none either */
        {"TeXForm[1/(x y z)]",       "\\frac{1}{x y z}"},
        {"TeXForm[(a + b)/(x y)]",   "\\frac{a+b}{x y}"},
        /* a parenthesised base already carried its own brackets */
        {"TeXForm[1/(x^2 (1 + x)^3)]",
         "\\frac{1}{x^{2} \\left(1+x\\right)^{3}}"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);
        char* str = expr_to_string(res);
        if (!str || strcmp(str, cases[i].tex) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   cases[i].in, str ? str : "(null)", cases[i].tex);
        ASSERT(str && strcmp(str, cases[i].tex) == 0);
        free(str);
        expr_free(res);
    }
    printf("PASS: TeXForm parenthesises juxtaposed factors in a fraction\n");
}

/* Pure functions typeset in the language's own notation: Slot[n] is \#n and
 * Function[body] is body\& (they printed as \text{Function}(\text{Slot}(1)...),
 * which is how every Root and RootSum of an Integrate answer read). */
void test_texform_pure_functions() {
    static const struct { const char* in; const char* tex; } cases[] = {
        {"TeXForm[Root[#^3 + 2 &, 1]]",        "\\text{Root}(\\#1^{3}+2\\&,1)"},
        {"TeXForm[f[#1, #2] &]",                "f(\\#1,\\#2)\\&"},
        {"TeXForm[#name + ##2 &]",              "\\#\\text{name}+\\#\\#2\\&"},
        {"TeXForm[(#^2 &)^2]",                  "\\left(\\#1^{2}\\&\\right)^{2}"},
        {"TeXForm[Function[{u}, u^2]]",         "\\text{Function}(\\{u\\},u^{2})"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);
        char* str = expr_to_string(res);
        if (!str || strcmp(str, cases[i].tex) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   cases[i].in, str ? str : "(null)", cases[i].tex);
        ASSERT(str && strcmp(str, cases[i].tex) == 0);
        free(str);
        expr_free(res);
    }
    printf("PASS: TeXForm typesets pure functions as #n and &\n");
}

/* Issue #238: derivatives typeset as f', f'', f^{(n)} (n >= 3) and
 * f^{(n1,n2,...)}, then the call's arguments in each printer's own brackets --
 * in the notebook LaTeX (TraditionalForm `latex`, StandardForm `slatex`) and in
 * TeXForm alike, which share latex_derivative_mark. The LaTeX used to be the
 * FullForm `Derivative[1][y][x]`, and TeXForm left partial derivatives and the
 * bare pure derivative as \text{Derivative}(1,0)(f)(x,y).
 *
 * `eval` = 0 rows are parsed only, so held shapes (Derivative[0][f], a nested
 * Derivative, a non-symbol function) reach the printer as written. */
void test_derivative_latex() {
    static const struct { const char* in; int eval; const char* trad; const char* std; } cases[] = {
        /* the issue's first table */
        {"y'[x]", 1, "y'[x]", "\\mathrm{y}'{\\left[\\mathrm{x}\\right]}"},
        {"y''[x] + 3 y'[x]", 1, "3\\,y'[x]+y''[x]",
         "3\\,\\mathrm{y}'{\\left[\\mathrm{x}\\right]}+\\mathrm{y}''{\\left[\\mathrm{x}\\right]}"},
        {"Derivative[1][f]", 1, "f'", "\\mathrm{f}'"},
        {"D[f[x, y], x, y]", 1, "f^{(1,1)}[x, y]",
         "\\mathrm{f}^{(1,1)}{\\left[\\mathrm{x}, \\mathrm{y}\\right]}"},
        {"D[f[x[t], y[t]], t] /. t -> 0.8", 1,
         "y'[0.8]\\,f^{(0,1)}[x[0.8], y[0.8]]+x'[0.8]\\,f^{(1,0)}[x[0.8], y[0.8]]", NULL},
        /* the order rule: primes to two, then a superscript */
        {"Derivative[3][y][x]", 1, "y^{(3)}[x]", NULL},
        {"Derivative[4][y][x]", 1, "y^{(4)}[x]", "\\mathrm{y}^{(4)}{\\left[\\mathrm{x}\\right]}"},
        {"D[f[x, y], x]", 1, "f^{(1,0)}[x, y]", NULL},
        {"Derivative[1, 2, 0][g][a, b, c]", 1, "g^{(1,2,0)}[a, b, c]", NULL},
        /* Greek and multi-letter function names */
        {"Derivative[1][\\[Alpha]][t]", 1, "\xce\xb1'[t]",
         "\\mathrm{\xce\xb1}'{\\left[\\mathrm{t}\\right]}"},
        {"Derivative[1][Alpha][t]", 1, "\\alpha'[t]", "\\mathrm{Alpha}'{\\left[\\mathrm{t}\\right]}"},
        {"Derivative[2][myFun][t]", 1, "myFun''[t]", NULL},
        /* edge cases, held */
        {"Derivative[0][f]", 0, "f", "\\mathrm{f}"},
        {"Derivative[0][f][x]", 0, "f[x]", NULL},
        {"Derivative[1][f[a]][x]", 0, "\\left(f[a]\\right)'[x]", NULL},
        {"Derivative[1][#^2 &]", 0, "\\left(Function[Slot[1]^{2}]\\right)'", NULL},
        {"Derivative[1][Derivative[1][f]][x]", 0, "\\left(f'\\right)'[x]", NULL},
        {"Derivative[3][f]^2", 0, "\\left(f^{(3)}\\right)^{2}", NULL},
        {"Derivative[1][f][x]^2", 0, "f'[x]^{2}", NULL},
        /* not typeset as a derivative: symbolic, negative or no orders */
        {"Derivative[n][f][x]", 0, "Derivative[n][f][x]", NULL},
        {"Derivative[-1][f][x]", 0, "Derivative[-1][f][x]", NULL},
        {"Derivative[][f]", 0, "Derivative[][f]", NULL},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* in = parse_expression(cases[i].in);
        ASSERT(in != NULL);
        Expr* e = in;
        if (cases[i].eval) { e = evaluate(in); expr_free(in); }   /* evaluate borrows */
        char* tt = expr_to_latex(e);
        char* st = expr_to_latex_form(e, LATEX_FORM_STANDARD);
        LatexParts parts;
        char* sel = expr_to_latex_selectable(e, &parts);
        if (!tt || strcmp(tt, cases[i].trad) != 0)
            printf("  latex of %s: got %s, expected %s\n",
                   cases[i].in, tt ? tt : "(null)", cases[i].trad);
        ASSERT(tt && strcmp(tt, cases[i].trad) == 0);
        if (cases[i].std) {
            if (!st || strcmp(st, cases[i].std) != 0)
                printf("  slatex of %s: got %s, expected %s\n",
                       cases[i].in, st ? st : "(null)", cases[i].std);
            ASSERT(st && strcmp(st, cases[i].std) == 0);
        }
        ASSERT(sel != NULL);
        free(tt); free(st); free(sel);
        latex_parts_free(&parts);
        expr_free(e);
    }

    /* TeXForm: the issue's second table, the same edge cases, and the
     * ordinary derivatives it already set right (which must not move). */
    static const struct { const char* in; const char* tex; } tex_cases[] = {
        {"TeXForm[y'[x]]",                       "y'(x)"},
        {"TeXForm[Derivative[4][y][x]]",         "y^{(4)}(x)"},
        {"TeXForm[D[f[x, y], x]]",               "f^{(1,0)}(x,y)"},
        {"TeXForm[D[f[x, y], x, y]]",            "f^{(1,1)}(x,y)"},
        {"TeXForm[Derivative[1][f]]",            "f'"},
        {"TeXForm[y''[x] + 3 y'[x]]",            "3 y'(x)+y''(x)"},
        {"TeXForm[Derivative[3][y][x]]",         "y^{(3)}(x)"},
        {"TeXForm[Derivative[1, 2, 0][g][a, b, c]]", "g^{(1,2,0)}(a,b,c)"},
        {"TeXForm[D[f[x[t], y[t]], t] /. t -> 0.8]",
         "y'(0.8) f^{(0,1)}(x(0.8),y(0.8))+x'(0.8) f^{(1,0)}(x(0.8),y(0.8))"},
        {"TeXForm[Derivative[1][\\[Alpha]][t]]", "\\alpha '(t)"},
        {"TeXForm[Derivative[2][myFun][t]]",     "\\text{myFun}''(t)"},
        {"TeXForm[HoldForm[Derivative[0][f][x]]]", "f(x)"},
        {"TeXForm[HoldForm[Derivative[1][f[a]][x]]]", "\\left(f(a)\\right)'(x)"},
        {"TeXForm[HoldForm[Derivative[1][#^2 &]]]", "\\left(\\#1^{2}\\&\\right)'"},
        {"TeXForm[HoldForm[Derivative[1][Derivative[1][f]][x]]]", "\\left(f'\\right)'(x)"},
        {"TeXForm[Derivative[3][f]^2]",          "\\left(f^{(3)}\\right)^{2}"},
        {"TeXForm[HoldForm[Derivative[-1][f][x]]]", "\\text{Derivative}(-1)(f)(x)"},
    };
    for (size_t i = 0; i < sizeof(tex_cases) / sizeof(tex_cases[0]); i++) {
        Expr* in = parse_expression(tex_cases[i].in);
        ASSERT(in != NULL);
        Expr* res = evaluate(in);
        char* str = expr_to_string(res);
        if (!str || strcmp(str, tex_cases[i].tex) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   tex_cases[i].in, str ? str : "(null)", tex_cases[i].tex);
        ASSERT(str && strcmp(str, tex_cases[i].tex) == 0);
        free(str);
        expr_free(res);
        expr_free(in);
    }
    printf("PASS: derivatives typeset as f', f^{(n)}, f^{(n1,n2)} (issue #238)\n");
}

/* A denominator is the right operand of a left-associative `/`: a factor
 * that itself prints as a quotient (a negative Power, a Rational) must be
 * parenthesised, or the text re-reads as a different value -- "1/1/x" is
 * (1/1)/x = 1/x, not x. */
/* InputForm / ToString[_, InputForm] print machine reals with the shortest
 * digits that read back to the same double (a 17-digit mantissa carries the
 * machine mark `), and *^ literals parse with one correct rounding, so a
 * printed expression re-reads to an identical one. */
void test_inputform_real_roundtrip() {
    static const struct { const char* in; const char* out; } cases[] = {
        {"ToString[{-1.8954942670339809, 2.123456789123, 0.1, 3.}, InputForm]",
         "{-1.895494267033981, 2.123456789123, 0.1, 3.0}"},
        {"ToString[{N[Pi], 1/3., 1.5*^-5, 6.02*^23}, InputForm]",
         "{3.141592653589793, 0.3333333333333333, 1.5*^-5, 6.02*^23}"},
        {"ToString[0.33333333333333337, InputForm]", "0.33333333333333337"},
        {"With[{v = {N[Pi], 1/3., 0.1, 1.2345678901234567*^-5, 2.^70, N[E]^-40}}, "
         "ToExpression[ToString[v, InputForm]] === v]", "True"},
        {"1.5*^-5 == 0.000015 && 6.02*^23 === 6.02`*^23 && 6.02*^23 == 6.02*10^23", "True"},
        {"ToString[{2.5, \"a\\\"b\"}, InputForm]", "{2.5, \"a\\\"b\"}"},
        {"ToString[{1.5, N[Pi]}]", "{1.5, 3.14159}"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);
        char* str = (res->type == EXPR_STRING) ? strdup(res->data.string) : expr_to_string(res);
        if (!str || strcmp(str, cases[i].out) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   cases[i].in, str ? str : "(null)", cases[i].out);
        ASSERT(str && strcmp(str, cases[i].out) == 0);
        free(str);
        expr_free(e);
        expr_free(res);
    }
    printf("PASS: InputForm machine reals round-trip\n");
}

#ifdef USE_MPFR
/* Arbitrary-precision reals print every digit their precision carries
 * (trailing zeros included), positionally when -5 <= e < 6 and e < n, else
 * as d.ddd*^XX; InputForm carries the precision mark (and *^e outside
 * -5..5) so ToExpression gives back the same value and precision. */
void test_mpfr_display_digits() {
    static const struct { const char* in; const char* out; } cases[] = {
        {"ToString[N[1, 30]]", "1.00000000000000000000000000000"},
        {"ToString[N[1/4, 20]]", "0.25000000000000000000"},
        {"ToString[N[10^50, 30]]", "1.00000000000000000000000000000*^50"},
        {"ToString[N[10^-5, 6]]", "0.0000100000"},
        {"ToString[N[123456, 10]]", "123456.0000"},
        {"ToString[N[1234567, 5]]", "1.2346*^6"},
        {"ToString[12.`2]", "12."},
        {"ToString[123.`2]", "1.2*^2"},
        {"ToString[-N[Pi, 20]]", "-3.1415926535897932385"},
        {"ToString[N[1 + 2 I, 25]]",
         "1.000000000000000000000000 + 2.000000000000000000000000*I"},
        {"ToString[0``30]", "0.*^-30"},
        {"ToString[{1.0, 0.25, 1.64438}]", "{1.0, 0.25, 1.64438}"},
        {"ToString[N[1, 30], InputForm]", "1.`30."},
        {"ToString[N[1/4, 20], InputForm]", "0.25`20."},
        /* 10^50 lies halfway between two 116-bit values (5^50 has 117 bits):
         * ties to even gives 10^50 - 2^50, written with all 36 digits */
        {"ToString[N[10^50, 30], InputForm]",
         "9.99999999999999999999999999999999989`30.*^49"},
        {"ToString[N[1 + 2 I, 25], InputForm]", "1.`25. + 2.`25.*I"},
        {"ToString[0``30, InputForm]", "0``30."},
        {"ToString[TeXForm[N[10^50, 30]]]",
         "1.00000000000000000000000000000\\times 10^{50}"},
        /* A fractional precision p shows n = floor(L) - floor(L - p) digits,
         * L = log10|x|: the digits above the uncertainty |x| 10^-p. 55 bits
         * (the literal mark 16.5) is p = 16.557 (Precision[] reports it). */
        {"ToString[1.`16.5]", "1.0000000000000000"},                 /* 17 */
        {"ToString[9.`16.5]", "9.000000000000000"},                  /* 16 */
        {"ToString[1.`20.5]", "1.00000000000000000000"},              /* 21 */
        {"ToString[N[Pi, 10.2]]", "3.141592654"},                   /* 10 */
        {"ToString[N[Pi, 10.5]]", "3.1415926536"},                  /* 11 */
        {"ToString[SetPrecision[123456, 6.5]]", "123456.0"},
        /* 53 bits (a machine computation that left the double range) is
         * machine precision and prints as a machine real (numeric-tower
         * review C9b); SetPrecision[x, $MachinePrecision] is not 53 bits and
         * keeps the digit count of its precision, p = 15.954589770191003. */
        {"ToString[N[10^400/3]]", "3.33333*^399"},
        {"ToString[1.7 10.^400]", "1.7*^400"},
        {"ToString[2.^2000]", "1.14813*^602"},
        {"ToString[2.^2000, InputForm]", "1.1481306952742545*^602"},   /* shortest re-reading digits */
        {"ToString[SetPrecision[95/100, $MachinePrecision]]",
         "0.950000000000000"},                                       /* 15 */
        {"ToString[SetPrecision[89/100, $MachinePrecision]]",
         "0.8900000000000000"},                                      /* 16 */
        /* The count is decided before rounding: a value just below a power
         * of ten keeps the shorter count when it rounds up to it. */
        {"ToString[SetPrecision[10^400 - 10^383, $MachinePrecision]]",
         "1.00000000000000*^400"},                                   /* 15 */
        {"ToString[SetPrecision[10^400 + 10^384, $MachinePrecision]]",
         "1.000000000000000*^400"},                                  /* 16 */
        {"ToString[SetPrecision[99999996/10^7, 7.5]]", "10.00000"},
        /* An inexact zero has no sign. */
        {"ToString[-1 * 0``20]", "0.*^-20"},
        {"ToString[-1 * 0``20, InputForm]", "0``20."},
        {"With[{v = {N[10^50, 30], N[Pi, 40], -N[E, 17]*10^-61, N[0, 30], "
         "N[1/3, 100]*10^60}}, With[{w = ToExpression[ToString[v, InputForm]]}, "
         "w === v && Precision /@ w === Precision /@ v]]", "True"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);
        char* str = (res->type == EXPR_STRING) ? strdup(res->data.string) : expr_to_string(res);
        if (!str || strcmp(str, cases[i].out) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   cases[i].in, str ? str : "(null)", cases[i].out);
        ASSERT(str && strcmp(str, cases[i].out) == 0);
        free(str);
        expr_free(e);
        expr_free(res);
    }
    printf("PASS: arbitrary-precision reals print their precision's digits\n");
}
#endif

void test_quotient_denominator_parenthesised() {
    static const struct { const char* in; const char* out; } cases[] = {
        {"HoldForm[Power[Power[x, -1], -1]]",          "1/(1/x)"},
        {"HoldForm[Times[a, Power[Power[x, -1], -1]]]", "a/(1/x)"},
        {"HoldForm[Power[Rational[2, 3], -1]]",         "1/(2/3)"},
        {"HoldForm[Power[Power[x, -1], -2]]",           "1/(1/x)^2"},
        {"1/(2 x)",                                     "1/(2 x)"},
        {"a/b^2",                                       "a/b^2"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);
        char* str = expr_to_string(res);
        if (!str || strcmp(str, cases[i].out) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   cases[i].in, str ? str : "(null)", cases[i].out);
        ASSERT(str && strcmp(str, cases[i].out) == 0);
        free(str);
        expr_free(e);
        expr_free(res);
    }
    printf("PASS: quotient-valued denominators are parenthesised\n");
}

/* Dot prints infix, `a . b`, at the parser's Dot level: tighter than Times
 * and Divide, looser than Power. Parenthesisation follows the reference
 * system's InputForm (Times renders as juxtaposition here). Every form must
 * re-parse to the same expression. */
static void test_dot_infix(void) {
    static const struct { const char* in; const char* out; } cases[] = {
        { "a . b",                 "a . b" },
        { "Dot[a, b, c]",          "a . b . c" },
        { "(a + b) . c",           "(a + b) . c" },
        { "Dot[a^2, b]",           "a^2 . b" },
        { "Dot[a, b]^2",           "(a . b)^2" },
        { "-a . b",                "-a . b" },
        { "Dot[-a, b]",            "(-a) . b" },
        { "Dot[a, -b]",            "a . (-b)" },
        { "Dot[a b, c]",           "(a b) . c" },
        { "Dot[1/2, a]",           "(1/2) . a" },
        { "f[a . b]",              "f[a . b]" },
        { "Dot[a, b] + c",         "c + a . b" },
        { "Dot[a, b] -> c",        "a . b -> c" },
        { "Dot[a, b][x]",          "(a . b)[x]" },
        { "Dot[a]",                "a" },
        { "Hold[Dot[a]]",          "Hold[Dot[a]]" },
        { "{1, 2} . {c, d}",       "c + 2 d" },
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* e = parse_expression(cases[i].in);
        ASSERT(e != NULL);
        Expr* res = evaluate(e);
        char* str = expr_to_string(res);
        if (!str || strcmp(str, cases[i].out) != 0)
            printf("  %s\n    got      %s\n    expected %s\n",
                   cases[i].in, str ? str : "(null)", cases[i].out);
        ASSERT(str && strcmp(str, cases[i].out) == 0);
        /* Round trip: the printed form parses back to the same tree. */
        Expr* back = parse_expression(str);
        ASSERT(back != NULL);
        Expr* back_ev = evaluate(back);
        ASSERT(expr_eq(back_ev, res));
        expr_free(back);
        expr_free(back_ev);
        free(str);
        expr_free(e);
        expr_free(res);
    }
    assert_eval_eq("Dot[a, b]", "Dot[a, b]", 1);   /* FullForm unchanged */
    printf("PASS: Dot prints infix with precedence-aware parentheses\n");
}

/* PatternTest[p, test] prints infix as p?test, at the parser's PatternTest
 * level: a compound pattern or test is parenthesised and the text reads back
 * to the same tree (in both OutputForm and InputForm). */
/* A unary minus followed by a factor whose text begins with '-' is
 * parenthesised: "--a" reads back as Decrement[a] (review W22). */
static void test_unary_minus_of_negative(void) {
    assert_eval_eq("ToString[Hold[-(-a)]]", "\"Hold[-(-a)]\"", 0);
    assert_eval_eq("Hold[-(-2)]", "Hold[-(-2)]", 0);
    assert_eval_eq("ToExpression[ToString[Hold[-(-a)/b]]] === Hold[-(-a)/b]", "True", 0);
    assert_eval_eq("ToExpression[ToString[Hold[-(-a)]]] === Hold[-(-a)]", "True", 0);
    assert_eval_eq("ToExpression[ToString[InputForm[Hold[-(-a)]]]] === Hold[-(-a)]", "True", 0);
    assert_eval_eq("Hold[-a b]", "Hold[-a b]", 0);
}

static void test_patterntest_infix(void) {
    assert_eval_eq("k[x_?EvenQ] := 1; DownValues[k]", "{HoldPattern[k[x_?EvenQ]] :> 1}", 0);
    assert_eval_eq("ToString[DownValues[k], InputForm]",
                   "\"{HoldPattern[k[x_?EvenQ]] :> 1}\"", 0);
    assert_eval_eq("Hold[x_?(# > 0 &)]", "Hold[x_?(#1 > 0 &)]", 0);
    assert_eval_eq("Hold[_?NumericQ]", "Hold[_?NumericQ]", 0);
    assert_eval_eq("Hold[(a | b)?f]", "Hold[(a | b)?f]", 0);
    assert_eval_eq("PatternTest[x_, EvenQ]", "PatternTest[Pattern[x, Blank[]], EvenQ]", 1);
    static const char* pats[] = {
        "x_?EvenQ", "x_?(# > 0 &)", "_?NumericQ", "x:_?EvenQ", "(x_?EvenQ)?OddQ",
        "x_Integer?Positive", "f[x_?EvenQ, y__?(Length[{##}] > 1 &)]", "x_?g[1]",
        "(a | b)?f", "PatternTest[x_, a | b]", "PatternTest[a + b, f]",
        "PatternTest[x_, a -> b]", "PatternTest[x_, a b]", "PatternTest[-x, f]",
        "PatternTest[x^2, f]", "PatternTest[x_, -f]", "x__?EvenQ /; True",
    };
    for (size_t i = 0; i < sizeof(pats) / sizeof(pats[0]); i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "With[{p = Hold[%s]}, ToExpression[ToString[p, InputForm]] === p]", pats[i]);
        assert_eval_eq(buf, "True", 0);
    }
    printf("PASS: PatternTest prints infix and round-trips\n");
}

/* A Rational's numerator and denominator are exact in the LaTeX forms,
 * whatever their size: RootApproximant[7.1947934857234, 2] is
 * 137942876/19172597, and the notebook showed \frac{1.37943e+08}{19172597}
 * (the numerator went through a double and %g). Negative BigInt numerators
 * also take the subtraction sign in both printers. */
static void check_tex(const char* in, const char* want_tex, const char* want_str) {
    Expr* e = parse_expression(in);
    Expr* res = evaluate(e);
    char* tex = expr_to_latex(res);
    if (strcmp(tex, want_tex) != 0) printf("  latex of %s: got %s\n", in, tex);
    ASSERT(strcmp(tex, want_tex) == 0);
    free(tex);
    if (want_str) {
        char* str = expr_to_string(res);
        if (strcmp(str, want_str) != 0) printf("  string of %s: got %s\n", in, str);
        ASSERT(strcmp(str, want_str) == 0);
        free(str);
    }
    expr_free(e);
    expr_free(res);
}

void test_latex_rational_exact() {
    check_tex("RootApproximant[7.1947934857234, 2]", "\\frac{137942876}{19172597}", "137942876/19172597");
    check_tex("-137942876/19172597", "\\frac{-137942876}{19172597}", NULL);
    check_tex("(2^70 + 1)/3^50", "\\frac{1180591620717411303425}{717897987691852588770249}", NULL);
    check_tex("x^(123456789/1000000007)", "x^{\\frac{123456789}{1000000007}}", NULL);
    check_tex("1 - 98765432109876543210/7 x", "1-\\frac{98765432109876543210}{7}\\,x",
              "1 - 98765432109876543210/7 x");
    check_tex("a - 9223372036854775808/5", "\\frac{-9223372036854775808}{5}+a",
              "-9223372036854775808/5 + a");
}

/* Issue #304: the notebook's typeset forms had no arm for an arbitrary-
 * precision real, so Hypergeometric2F1[1, 1, 2, 2.0`11] = a - b I showed as
 * "+i" (both parts EMPTY); a negative imaginary part printed "a+-b i", and a
 * machine exponent %g's "e-25". */
void test_latex_complex_and_mpfr() {
    check_tex("1.5`11", "1.5000000000", NULL);
    check_tex("x - 1.5`11", "-1.5000000000+x", NULL);
    check_tex("x - 1.5`11 y", "x-1.5000000000\\,y", NULL);
    check_tex("x^2.5`11", "x^{2.5000000000}", NULL);
    check_tex("1.5`11 - 2.5`11 I", "1.5000000000-2.5000000000i", NULL);
    check_tex("Hypergeometric2F1[1, 1, 2, 2.0`11]",
              "-5.5825834521\\times 10^{-25}-1.5707963268i", NULL);
    check_tex("1.5 - 2.5 I", "1.5-2.5i", NULL);
    check_tex("1.5*^-25 + 2.5 I", "1.5\\times 10^{-25}+2.5i", NULL);
    check_tex("{3.5*^30, 2.5*^7}", "\\{3.5\\times 10^{30}, 2.5\\times 10^7\\}", NULL);
    check_tex("1 - I/2", "1-\\frac{1}{2}i", NULL);
    check_tex("3 - I", "3-i", NULL);
    check_tex("-I", "-i", NULL);
    check_tex("(1 + 2 I) x", "(1+2i)\\,x", NULL);
    check_tex("2 I x", "2i\\,x", NULL);
    check_tex("(2 I)^x", "(2i)^{x}", NULL);
    check_tex("x^-1.5", "x^{-1.5}", NULL);
}

void test_latex_integer_coefficient_over_denominator() {
    /* gh #143: Simplify[4 Cos[4x]^2/(1 - Sin[4x])^2 - 4 Sin[4x]/(1 - Sin[4x])]
     * is -4/(-1 + Sin[4 x]) = Times[-4, Power[-1 + Sin[4 x], -1]]. The
     * fraction builder wrote |-4| as the numerator's leading coefficient and
     * then, finding no other numerator factor, ALSO wrote the empty-numerator
     * "1": the notebook showed -\frac{41}{...}, a different number. Every form
     * built on print_latex.c (TraditionalForm/TeX, StandardForm, the
     * selectable StandardForm) shares the code, so all three are pinned, with
     * the sibling coefficients: positive/negative integer and rational, -1, a
     * bigint, a symbol numerator, and a fraction nested in the denominator.
     * Inputs are evaluated: the evaluator's canonical Times is what the
     * notebook is handed. */
    static const struct { const char* in; const char* trad; const char* std; } cases[] = {
        {"Simplify[(4 Cos[4 x]^2)/(1 - Sin[4 x])^2 - (4 Sin[4 x])/(1 - Sin[4 x])]",
         "-\\frac{4}{-1+\\sin\\left(4\\,x\\right)}",
         "-\\frac{4}{-1+\\mathrm{Sin}{\\left[4\\,\\mathrm{x}\\right]}}"},
        {"-4/(-1 + Sin[4 x])", "-\\frac{4}{-1+\\sin\\left(4\\,x\\right)}",
         "-\\frac{4}{-1+\\mathrm{Sin}{\\left[4\\,\\mathrm{x}\\right]}}"},
        {"-4/(a + b)",   "-\\frac{4}{a+b}",   "-\\frac{4}{\\mathrm{a}+\\mathrm{b}}"},
        {"4/(a + b)",    "\\frac{4}{a+b}",    "\\frac{4}{\\mathrm{a}+\\mathrm{b}}"},
        {"3/(x + 1)",    "\\frac{3}{1+x}",    "\\frac{3}{1+\\mathrm{x}}"},
        {"-4/a",         "-\\frac{4}{a}",     "-\\frac{4}{\\mathrm{a}}"},
        {"-1/(a + b)",   "-\\frac{1}{a+b}",   "-\\frac{1}{\\mathrm{a}+\\mathrm{b}}"},
        {"1/(a + b)",    "\\frac{1}{a+b}",    "\\frac{1}{\\mathrm{a}+\\mathrm{b}}"},
        {"-x/(a + b)",   "-\\frac{x}{a+b}",   "-\\frac{\\mathrm{x}}{\\mathrm{a}+\\mathrm{b}}"},
        {"-4 x/(a + b)", "-\\frac{4 x}{a+b}", "-\\frac{4 \\mathrm{x}}{\\mathrm{a}+\\mathrm{b}}"},
        {"-3/(2 (a + b))", "-\\frac{3}{2 (a+b)}", "-\\frac{3}{2 (\\mathrm{a}+\\mathrm{b})}"},
        {"3/(2 (a + b))",  "\\frac{3}{2 (a+b)}",  "\\frac{3}{2 (\\mathrm{a}+\\mathrm{b})}"},
        {"-1/(2 (a + b))", "-\\frac{1}{2 (a+b)}", "-\\frac{1}{2 (\\mathrm{a}+\\mathrm{b})}"},
        {"-12345678901234567890/(a + b)", "-\\frac{12345678901234567890}{a+b}",
         "-\\frac{12345678901234567890}{\\mathrm{a}+\\mathrm{b}}"},
        {"-4/(1 + 1/(a + b))", "-\\frac{4}{1+\\frac{1}{a+b}}",
         "-\\frac{4}{1+\\frac{1}{\\mathrm{a}+\\mathrm{b}}}"},
        {"2 - 4/(a + b)", "2-\\frac{4}{a+b}", "2-\\frac{4}{\\mathrm{a}+\\mathrm{b}}"},
        /* A sole factor in either slot is grouped by the brace; several
         * factors side by side keep their brackets. */
        {"(a + b)/(c + d)", "\\frac{a+b}{c+d}", NULL},
        {"a/(b (c + d))",   "\\frac{a}{b (c+d)}", NULL},
        {"(a + b) x/(c + d)", "\\frac{(a+b) x}{c+d}", NULL},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        Expr* in = parse_expression(cases[i].in);
        ASSERT(in != NULL);
        Expr* e = evaluate(in);
        expr_free(in);
        char* tt = expr_to_latex(e);
        char* st = expr_to_latex_form(e, LATEX_FORM_STANDARD);
        LatexParts parts;
        char* sel = expr_to_latex_selectable(e, &parts);
        /* No form may glue a coefficient to the empty numerator's 1. */
        ASSERT(tt && !strstr(tt, "{41}") && !strstr(tt, "{31}") && !strstr(tt, "{21}"));
        ASSERT(st && !strstr(st, "{41}") && !strstr(st, "{31}") && !strstr(st, "{21}"));
        ASSERT(sel && !strstr(sel, "41}") && !strstr(sel, "31}") && !strstr(sel, "21}"));
        if (strcmp(tt, cases[i].trad) != 0) printf("  expected trad %s\n", cases[i].trad);
        ASSERT(strcmp(tt, cases[i].trad) == 0);
        if (cases[i].std) ASSERT(strcmp(st, cases[i].std) == 0);
        free(tt); free(st); free(sel);
        latex_parts_free(&parts);
        expr_free(e);
    }
}

/* review_2 section 8: the input-syntax operators print as they are typed,
 * not in functional form, and read back to the same expression; a
 * CompoundExpression body keeps its parentheses in Definition. */
static void test_operator_forms(void) {
    assert_eval_eq("ToString[Hold[f /@ x]]", "\"Hold[f /@ x]\"", 0);
    assert_eval_eq("ToString[Hold[f @@ x]]", "\"Hold[f @@ x]\"", 0);
    assert_eval_eq("ToString[Hold[f //@ x]]", "\"Hold[f //@ x]\"", 0);
    assert_eval_eq("ToString[Hold[x /. a -> b]]", "\"Hold[x /. a -> b]\"", 0);
    assert_eval_eq("ToString[Hold[x //. a -> b]]", "\"Hold[x //. a -> b]\"", 0);
    assert_eval_eq("ToString[Hold[a; b]]", "\"Hold[a; b]\"", 0);
    assert_eval_eq("ToString[Hold[a; b;]]", "\"Hold[a; b;]\"", 0);
    assert_eval_eq("ToString[Hold[i++, i--, ++i, --i]]", "\"Hold[i++, i--, ++i, --i]\"", 0);
    assert_eval_eq("ToString[Hold[i += 2, i -= 2, i *= 2, i /= 2]]",
                   "\"Hold[i += 2, i -= 2, i *= 2, i /= 2]\"", 0);
    assert_eval_eq("ToString[Hold[x[[1;;2]], x[[1;;-1;;2]]]]", "\"Hold[x[[1;;2]], x[[1;;-1;;2]]]\"", 0);
    assert_eval_eq("ToString[InputForm[Hold[\"a\" <> s]]]", "\"Hold[\\\"a\\\" <> s]\"", 0);
    /* precedence: operands parenthesise only where the parser needs it */
    assert_eval_eq("ToString[Hold[(#+1&) /@ x]]", "\"Hold[(#1 + 1 &) /@ x]\"", 0);
    assert_eval_eq("ToString[Hold[f /@ g /@ x]]", "\"Hold[f /@ g /@ x]\"", 0);
    assert_eval_eq("ToString[Hold[(a; b) + c]]", "\"Hold[(a; b) + c]\"", 0);
    assert_eval_eq("ToString[Hold[(x /. a -> b) /. c -> d]]", "\"Hold[x /. a -> b /. c -> d]\"", 0);
    /* every one reads back as the same expression */
    assert_eval_eq("h = Hold[f /@ x; g @@ y; x /. r; i++; ++j; k += 1; x[[1;;2]]; s <> t]; "
                   "ToExpression[ToString[h, InputForm]] === h", "True", 0);
    /* Definition: a compound body keeps its parentheses */
    assert_eval_eq("ClearAll[gdef]; gdef[x_] := (y = x; y^2); ToString[Definition[gdef]]",
                   "\"gdef[x_] := (y = x; y^2)\"", 0);
    assert_eval_eq("ClearAll[hdef]; hdef[x_] := f /@ x; ToString[Definition[hdef]]",
                   "\"hdef[x_] := f /@ x\"", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_print_basic);
    TEST(test_operator_forms);
    TEST(test_fullform_wrapper);
    TEST(test_inputform_wrapper);
    TEST(test_negative_bigint_in_plus);
    TEST(test_int64_min_coefficient);
    TEST(test_holdform);
    TEST(test_series_latex);
    TEST(test_operator_latex);
    TEST(test_printer_directive_has_no_latex);
    TEST(test_standardform_latex);
    TEST(test_selectable_standardform);
    TEST(test_latex_integer_coefficient_over_denominator);
    TEST(test_latex_rational_exact);
    TEST(test_latex_complex_and_mpfr);
    TEST(test_radical_body_unbracketed);
    TEST(test_texform_fraction_parenthesisation);
    TEST(test_texform_pure_functions);
    TEST(test_derivative_latex);
    TEST(test_quotient_denominator_parenthesised);
    TEST(test_inputform_real_roundtrip);
    TEST(test_dot_infix);
    TEST(test_patterntest_infix);
    TEST(test_unary_minus_of_negative);
#ifdef USE_MPFR
    TEST(test_mpfr_display_digits);
#endif

    printf("All print tests passed!\n");
    return 0;
}
