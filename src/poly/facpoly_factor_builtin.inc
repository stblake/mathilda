/* ---- Gaussian content ----------------------------------------------------
 *
 * A polynomial with Gaussian-integer coefficients, at least one of them not
 * real, has its content taken over Z[i], as in the reference:
 * Factor[(1 + I) a + 2 b] is (1 + I) (a + (1 - I) b), and when what is left
 * is purely imaginary the unit I goes into the content too:
 * Factor[4 I a - 4 I b] is (4 I) (a - b), Factor[I x^2 - I] is
 * I (-1 + x) (1 + x).  The content is the gcd's associate in the first
 * quadrant (re > 0, im >= 0); the remaining sign is the ordinary real-content
 * sign of the primitive part.  p = g (p/g) whatever p is, so the rewrite is
 * value-preserving; it declines (NULL) on anything that is not a sum of terms
 * with Gaussian-integer coefficients and no denominators, and when the
 * content is 1 (a real integer content is the classical path's). */
static bool gc_coeff(const Expr* t, mpz_t re, mpz_t im) {
    const Expr* c = t;
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times && t->data.function.arg_count >= 1) {
        for (size_t i = 1; i < t->data.function.arg_count; i++) {
            const Expr* f = t->data.function.args[i];
            if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                f->data.function.head->data.symbol.name == SYM_Power && f->data.function.arg_count == 2) {
                const Expr* ex = f->data.function.args[1];
                if (!(ex->type == EXPR_INTEGER && ex->data.integer > 0)) return false;
            } else if (expr_is_numeric_like(f)) return false;
        }
        c = t->data.function.args[0];
    } else if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
               t->data.function.head->data.symbol.name == SYM_Power) {
        const Expr* ex = t->data.function.args[1];
        if (!(t->data.function.arg_count == 2 && ex->type == EXPR_INTEGER && ex->data.integer > 0)) return false;
    }
    if (expr_is_integer_like(c)) {
        mpz_t v; expr_to_mpz(c, v); mpz_set(re, v); mpz_clear(v); mpz_set_ui(im, 0);
        return true;
    }
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
        c->data.function.head->data.symbol.name == SYM_Complex && c->data.function.arg_count == 2 &&
        expr_is_integer_like(c->data.function.args[0]) && expr_is_integer_like(c->data.function.args[1])) {
        mpz_t v;
        expr_to_mpz(c->data.function.args[0], v); mpz_set(re, v); mpz_clear(v);
        expr_to_mpz(c->data.function.args[1], v); mpz_set(im, v); mpz_clear(v);
        return true;
    }
    if (expr_is_numeric_like(c)) return false;   /* a rational, real or radical coefficient */
    mpz_set_ui(re, 1); mpz_set_ui(im, 0);        /* a bare monomial */
    return true;
}

/* q = round(n / d) componentwise, d > 0 */
static void gc_round_div(mpz_t q, const mpz_t n, const mpz_t d) {
    mpz_t t; mpz_init(t);
    mpz_mul_2exp(t, n, 1); mpz_add(t, t, d);     /* floor((2n + d) / 2d) */
    mpz_mul_2exp(q, d, 1);
    mpz_fdiv_q(q, t, q);
    mpz_clear(t);
}

/* (ar + ai i) <- gcd over Z[i] of itself and (br + bi i); b is clobbered */
static void gc_gcd(mpz_t ar, mpz_t ai, mpz_t br, mpz_t bi) {
    mpz_t nr, ni, N, qr, qi, t;
    mpz_inits(nr, ni, N, qr, qi, t, NULL);
    while (mpz_sgn(br) || mpz_sgn(bi)) {
        /* q = round(a conj(b) / |b|^2) */
        mpz_mul(nr, ar, br); mpz_addmul(nr, ai, bi);
        mpz_mul(ni, ai, br); mpz_submul(ni, ar, bi);
        mpz_mul(N, br, br); mpz_addmul(N, bi, bi);
        gc_round_div(qr, nr, N); gc_round_div(qi, ni, N);
        /* r = a - q b; a <- b; b <- r */
        mpz_mul(t, qr, br); mpz_submul(t, qi, bi); mpz_sub(nr, ar, t);
        mpz_mul(t, qr, bi); mpz_addmul(t, qi, br); mpz_sub(ni, ai, t);
        mpz_swap(ar, br); mpz_swap(ai, bi);
        mpz_swap(br, nr); mpz_swap(bi, ni);
    }
    mpz_clears(nr, ni, N, qr, qi, t, NULL);
}

static Expr* gc_number(const mpz_t re, const mpz_t im) {
    Expr* r = expr_bigint_normalize(expr_new_bigint_from_mpz(re));
    if (mpz_sgn(im) == 0) return r;
    return expr_new_function(expr_new_symbol(SYM_Complex),
        (Expr*[]){ r, expr_bigint_normalize(expr_new_bigint_from_mpz(im)) }, 2);
}

static Expr* factor_gaussian_content(const Expr* arg) {
    /* a sum, or a product that expands to one: Factor[-(16 I) (56 - 30 D +
     * 3 D^2) a b] otherwise went to the classical path expanded, and came
     * back 16 a b (-56 I + (30 I) D - (3 I) D^2) */
    if (arg->type != EXPR_FUNCTION || arg->data.function.head->type != EXPR_SYMBOL ||
        (arg->data.function.head->data.symbol.name != SYM_Plus &&
         arg->data.function.head->data.symbol.name != SYM_Times)) return NULL;
    /* A product with a non-real Gaussian-integer coefficient keeps it as its
     * content and factors the rest, as the reference does: Factor of
     * -(4 I) (a b - c d + ...) leaves the sum's orientation alone (taking the
     * content of the expansion, 4 I, would flip it). */
    if (arg->data.function.head->data.symbol.name == SYM_Times) {
        const Expr* c = arg->data.function.args[0];
        if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
            c->data.function.head->data.symbol.name == SYM_Complex &&
            expr_is_integer_like(c->data.function.args[0]) &&
            expr_is_integer_like(c->data.function.args[1])) {
            size_t n = arg->data.function.arg_count;
            Expr** rest = malloc(sizeof(Expr*) * (n - 1));
            for (size_t i = 1; i < n; i++) rest[i - 1] = expr_copy(arg->data.function.args[i]);
            Expr* r = n - 1 == 1 ? rest[0] : expr_new_function(expr_new_symbol(SYM_Times), rest, n - 1);
            free(rest);
            Expr* fr = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor), (Expr*[]){ r }, 1));
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_copy((Expr*)c), fr }, 2));
        }
    }
    Expr* e = expr_expand((Expr*)arg);
    Expr* out = NULL;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Plus) {
        size_t n = e->data.function.arg_count;
        mpz_t gr, gi, cr, ci;
        mpz_inits(gr, gi, cr, ci, NULL);
        bool ok = true, any_complex = false, all_imag = true;
        for (size_t i = 0; i < n && ok; i++) {
            ok = gc_coeff(e->data.function.args[i], cr, ci);
            if (!ok) break;
            if (mpz_sgn(ci)) any_complex = true;
            gc_gcd(gr, gi, cr, ci);
        }
        if (ok && any_complex && (mpz_sgn(gr) || mpz_sgn(gi))) {
            /* first-quadrant associate: multiply by i until re > 0, im >= 0 */
            for (int k = 0; k < 4 && !(mpz_sgn(gr) > 0 && mpz_sgn(gi) >= 0); k++) {
                mpz_neg(gr, gr); mpz_swap(gr, gi);   /* (r + i m) i = -m + i r */
            }
            /* purely imaginary remainder: every c / g has a zero real part */
            mpz_t N, nr; mpz_inits(N, nr, NULL);
            mpz_mul(N, gr, gr); mpz_addmul(N, gi, gi);
            for (size_t i = 0; i < n && all_imag; i++) {
                gc_coeff(e->data.function.args[i], cr, ci);
                mpz_mul(nr, cr, gr); mpz_addmul(nr, ci, gi);   /* Re(c conj(g)) */
                if (mpz_sgn(nr)) all_imag = false;
            }
            mpz_clears(N, nr, NULL);
            if (all_imag) { mpz_neg(gi, gi); mpz_swap(gr, gi); }   /* g <- g i */
            if (!(mpz_cmp_ui(gr, 1) == 0 && mpz_sgn(gi) == 0)) {
                Expr* g = gc_number(gr, gi);
                Expr* prim = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                    (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power),
                                       (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2),
                                   expr_copy(e) }, 2)) }, 1));
                /* the sign FactorList gives the primitive part goes into the
                 * content, so -I a + I b is -I (a - b), not I (-a + b).  Only
                 * in at most two variables, where the reference's sign is the
                 * lex one FactorList uses; over more it follows no monomial
                 * order (it keeps (4 I) (-SP[t, z] LC[c, d, k, p] + ...)), and
                 * the input's own orientation is what it keeps there. */
                size_t nv = 0, vcap = 4;
                Expr** vs = malloc(sizeof(Expr*) * vcap);
                collect_variables(prim, &vs, &nv, &vcap);
                for (size_t k = 0; k < nv; k++) expr_free(vs[k]);
                free(vs);
                Expr* fl = nv > 2 ? expr_new_symbol(SYM_Null)
                    : eval_and_free(expr_new_function(expr_new_symbol(SYM_FactorList),
                        (Expr*[]){ expr_copy(prim) }, 1));
                if (fl->type == EXPR_FUNCTION && fl->data.function.arg_count >= 1) {
                    const Expr* c0 = fl->data.function.args[0];
                    if (c0->type == EXPR_FUNCTION && c0->data.function.arg_count == 2) {
                        const Expr* c = c0->data.function.args[0];
                        bool neg = (c->type == EXPR_INTEGER && c->data.integer < 0) ||
                                   (c->type == EXPR_BIGINT && mpz_sgn(c->data.bigint) < 0);
                        if (neg) {
                            g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                    (Expr*[]){ expr_new_integer(-1), g }, 2));
                            prim = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                                    (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                        (Expr*[]){ expr_new_integer(-1), prim }, 2)) }, 1));
                        }
                    }
                }
                expr_free(fl);
                Expr* fp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                    (Expr*[]){ prim }, 1));
                out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ g, fp }, 2));
            }
        }
        mpz_clears(gr, gi, cr, ci, NULL);
    }
    expr_free(e);
    return out;
}

/* ---- factoring over an algebraic extension (flint_trager.c) ----------------
 *
 * Extension -> alpha | {alpha1, ...} | Automatic and GaussianIntegers -> True
 * all name a number field K; flint_factor_over_field factors over K joined
 * with the input's own algebraic coefficients, in any number of variables. */

/* The generators the options name: every element of an Extension list (or the
 * single value), Automatic and None dropped, and I for GaussianIntegers ->
 * True.  Owned copies; *n receives the count. */
static Expr** fext_gens(const FactorOpts* fo, size_t* n) {
    size_t cap = 4, k = 0;
    Expr** g = malloc(sizeof(Expr*) * cap);
    const Expr* ext = fo->extension;
    const Expr* const* items = &ext;
    size_t ni = ext ? 1 : 0;
    if (ext && ext->type == EXPR_FUNCTION && ext->data.function.head->type == EXPR_SYMBOL &&
        ext->data.function.head->data.symbol.name == SYM_List) {
        items = (const Expr* const*)ext->data.function.args;
        ni = ext->data.function.arg_count;
    }
    for (size_t i = 0; i < ni + 1; i++) {
        Expr* a;
        if (i < ni) {
            const Expr* it = items[i];
            if (it->type == EXPR_SYMBOL &&
                (it->data.symbol.name == SYM_Automatic || it->data.symbol.name == SYM_None)) continue;
            a = expr_copy((Expr*)it);
        } else {
            if (!fo->gaussian) break;
            a = expr_new_function(expr_new_symbol(SYM_Complex),
                                  (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
        }
        if (k == cap) { cap *= 2; g = realloc(g, sizeof(Expr*) * cap); }
        g[k++] = a;
    }
    *n = k;
    return g;
}

static void fext_gens_free(Expr** g, size_t n) {
    for (size_t i = 0; i < n; i++) expr_free(g[i]);
    free(g);
}

/* List[c, List[f, e], ...] (flint_factor_over_field) -> {{c, 1}, {f, e}, ...}.
 * Consumes L. */
static Expr* fext_to_pairs(Expr* L) {
    size_t n = L->data.function.arg_count;
    Expr** items = malloc(sizeof(Expr*) * n);
    items[0] = expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_copy(L->data.function.args[0]), expr_new_integer(1) }, 2);
    for (size_t i = 1; i < n; i++) items[i] = expr_copy(L->data.function.args[i]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, n);
    free(items);
    expr_free(L);
    return out;
}

/* The factored form over the extension, or NULL to decline (nothing algebraic
 * in play, or not a polynomial / rational function the engine can take). */
static Expr* fext_factor(const Expr* arg, Expr* const* gens, size_t ng) {
    Expr* L = flint_factor_over_field(arg, gens, ng);
    if (L) {
        Expr* pairs = fext_to_pairs(L);
        Expr* out = fo_pairs_to_product(pairs);
        expr_free(pairs);
        return out;
    }
    if (!factor_has_leftover_denominator(arg)) return NULL;
    /* A rational function: each side of its reduced form on its own. */
    Expr* tog = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                                                (Expr*[]){ expr_copy((Expr*)arg) }, 1));
    Expr* num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Numerator),
                                                (Expr*[]){ expr_copy(tog) }, 1));
    Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Denominator),
                                                (Expr*[]){ expr_copy(tog) }, 1));
    expr_free(tog);
    Expr* out = NULL;
    if (!factor_has_leftover_denominator(num) && !factor_has_leftover_denominator(den) &&
        !(den->type == EXPR_INTEGER && den->data.integer == 1)) {
        Expr* fn = fext_factor(num, gens, ng);
        Expr* fd = fext_factor(den, gens, ng);
        if (fn || fd) {
            if (!fn) fn = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                                                          (Expr*[]){ expr_copy(num) }, 1));
            if (!fd) fd = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                                                          (Expr*[]){ expr_copy(den) }, 1));
            out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ fn, expr_new_function(expr_new_symbol(SYM_Power),
                                                 (Expr*[]){ fd, expr_new_integer(-1) }, 2) }, 2));
        }
    }
    expr_free(num); expr_free(den);
    return out;
}

/* FactorList[poly, opts] over the extension the options name: the pairs
 * {{c, 1}, {f, e}, ...}, or NULL when the options name none or the engine
 * declines (the caller then lists Factor's answer). */
Expr* factor_extension_pairs(Expr* res, const char* head) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    const char* const allowed[] = { SYM_Extension, SYM_GaussianIntegers, SYM_Modulus, SYM_Trig, NULL };
    FactorOpts fo;
    if (!factor_parse_options(res, head, allowed, &fo)) return NULL;
    Expr* out = NULL;
    if (!fo.modulus && (fo.extension || fo.gaussian)) {
        size_t ng = 0;
        Expr** gens = fext_gens(&fo, &ng);
        Expr* L = flint_factor_over_field(res->data.function.args[0], gens, ng);
        if (L) out = fext_to_pairs(L);
        fext_gens_free(gens, ng);
    }
    factor_opts_free(&fo);
    return out;
}

/* Is every number in `e` a Gaussian rational, with no other algebraic number
 * (radical, Root, ...) and no head beyond Plus, Times and integer Power? */
static bool factor_has_only_gaussian_numbers(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_SYMBOL) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return true;
    if (h == SYM_Complex)
        return e->data.function.arg_count == 2 &&
               factor_has_only_gaussian_numbers(e->data.function.args[0]) &&
               factor_has_only_gaussian_numbers(e->data.function.args[1]) &&
               e->data.function.args[0]->type != EXPR_SYMBOL &&
               e->data.function.args[1]->type != EXPR_SYMBOL;
    if (h == SYM_Power) {
        if (e->data.function.arg_count != 2 || e->data.function.args[1]->type != EXPR_INTEGER) return false;
        return factor_has_only_gaussian_numbers(e->data.function.args[0]);
    }
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!factor_has_only_gaussian_numbers(e->data.function.args[i])) return false;
    return true;
}

/* Default Factor of a polynomial with Gaussian-rational coefficients and no
 * other algebraic number: over Q(i) (Factor[x^2 + 2 I x - 1] is (I + x)^2).
 * Multivariate too: Factor[(2 - I x + x^2)(1 + y)] expanded is
 * (-2 I + x) (I + x) (1 + y), as with GaussianIntegers -> True (audit
 * Factor#1: the Gaussian factor of the primitive part was missed).  In two or
 * more variables the Q(i) factorisation is taken only when it splits (below);
 * an irreducible input keeps the classical path's orientation, as the
 * reference does.  Three variables used to be refused outright, and the
 * classical path does not split there: a product of four Gaussian factors in
 * x, y, z came back as two (66 leaves against the reference's 37). */
/* Raised while the classical factorisation is computed for comparison (a
 * TimeConstrained unwind restores it). */
static int g_factor_gauss_off = 0;

/* Non-numeric factor bases of a product, counted with multiplicity. */
static int64_t factor_count_bases(const Expr* f) {
    int64_t nf = 0;
    size_t nfa = head_is((Expr*)f, SYM_Times) ? f->data.function.arg_count : 1;
    for (size_t i = 0; i < nfa; i++) {
        const Expr* g = head_is((Expr*)f, SYM_Times) ? f->data.function.args[i] : f;
        if (expr_is_numeric_quantity(g)) continue;
        if (head_is((Expr*)g, SYM_Power) && g->data.function.args[1]->type == EXPR_INTEGER)
            nf += g->data.function.args[1]->data.integer;
        else nf++;
    }
    return nf;
}

static Expr* factor_univariate_gaussian(const Expr* arg) {
    if (!flint_trager_has_complex(arg) || !factor_has_only_gaussian_numbers(arg)) return NULL;
    size_t nv = 0, vcap = 4;
    Expr** vs = malloc(sizeof(Expr*) * vcap);
    collect_variables((Expr*)arg, &vs, &nv, &vcap);
    for (size_t k = 0; k < nv; k++) expr_free(vs[k]);
    free(vs);
    if (nv < 1 || g_factor_gauss_off > 0) return NULL;
    Expr* iu = expr_new_function(expr_new_symbol(SYM_Complex),
                                 (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
    Expr* out = fext_factor(arg, &iu, 1);
    expr_free(iu);
    /* In two variables the Q(i) factorisation is taken only when it splits:
     * an irreducible one (I a + b, 2 I a + 4 b) keeps the classical path's
     * orientation and content, as the reference does. */
    int64_t nf = out ? factor_count_bases(out) : 0;
    if (out && nv == 2 && nf < 2) { expr_free(out); return NULL; }
    /* In three or more it is taken only when it splits FURTHER than the
     * classical path, which keeps the reference's orientation where both
     * agree (Factor[-4 (I x - y) z] is 4 (-I x + y) z). */
    if (out && nv >= 3) {
        static int registered = 0;
        if (!registered) { tc_register_unwind_counter(&g_factor_gauss_off); registered = 1; }
        g_factor_gauss_off++;
        Expr* cl = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                                                   (Expr*[]){ expr_copy((Expr*)arg) }, 1));
        g_factor_gauss_off--;
        if (cl && factor_count_bases(cl) >= nf) { expr_free(out); return cl; }
        if (cl) expr_free(cl);
    }
    return out;
}

#ifdef USE_FLINT
/* One side (numerator or denominator) of a reduced fraction through FLINT:
 * fmpz_poly for a univariate integer polynomial, fmpq_mpoly otherwise.  NULL
 * when neither applies (not a polynomial over Q in symbol generators). */
static Expr* factor_flint_side(Expr* p) {
    if (p->type == EXPR_INTEGER || p->type == EXPR_BIGINT) return NULL;
    Expr* r = flint_univariate_factor_auto(p);
    if (!r) r = flint_polynomial_factor(p);
    return r;
}
#endif

/* An exponent at or past this bound on a variable is refused (Factor::lrgexp)
 * rather than handed to a polynomial kernel: x^(2^32 + 2) used to be read
 * through an int degree and silently lost its leading term. */
#define FACTOR_MAX_EXPONENT ((int64_t)1 << 20)

/* Sentinel return of factor_fast_entry: the call stays unevaluated. */
static Expr factor_lrgexp_sentinel;
#define FACTOR_LRGEXP (&factor_lrgexp_sentinel)

#ifdef USE_FLINT     /* its one caller is the FLINT fast entry */
/* 1 when `e` is a polynomial over Q in plain symbols: numbers (Integer,
 * BigInt, Rational), symbols that are not numeric constants, and Plus /
 * Times / nonnegative integer powers of those.  2 when it is, except that
 * a variable carries an exponent of FACTOR_MAX_EXPONENT or more. */
static int factor_plain_poly(const Expr* e) {
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_BIGINT:
            return 1;
        case EXPR_SYMBOL:
            return expr_is_numeric_quantity(e) ? 0 : 1;
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            if (h->type != EXPR_SYMBOL) return 0;
            const char* hn = h->data.symbol.name;
            size_t n = e->data.function.arg_count;
            if (hn == SYM_Rational) return n == 2 ? 1 : 0;
            if (hn == SYM_Power) {
                if (n != 2) return 0;
                const Expr* k = e->data.function.args[1];
                if (k->type != EXPR_INTEGER || k->data.integer < 0) return 0;
                int b = factor_plain_poly(e->data.function.args[0]);
                if (b == 1 && e->data.function.args[0]->type == EXPR_SYMBOL
                    && k->data.integer >= FACTOR_MAX_EXPONENT) return 2;
                return b;
            }
            if (hn == SYM_Plus || hn == SYM_Times) {
                int worst = 1;
                for (size_t i = 0; i < n; i++) {
                    int r = factor_plain_poly(e->data.function.args[i]);
                    if (r == 0) return 0;
                    if (r > worst) worst = r;
                }
                return worst;
            }
            return 0;
        }
        default:
            return 0;
    }
}
#endif

/* Any variable raised to FACTOR_MAX_EXPONENT or more, anywhere in `e`. */
static bool factor_has_large_exponent(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer >= FACTOR_MAX_EXPONENT)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (factor_has_large_exponent(e->data.function.args[i])) return true;
    return false;
}

/* The common cases, ahead of the stage cascade:
 *  - a product or an integer power factors base by base -- factoring is
 *    multiplicative, and equal factors merge in Times -- so (x + 1)^1000
 *    (x - 1) is never expanded (3.4 s before, through the expansion);
 *  - a plain polynomial goes straight to FLINT, skipping the scans and the
 *    expansion of the pre-stages (the Gaussian-content stage alone expanded
 *    every input).
 * NULL to continue with the full cascade; FACTOR_LRGEXP when an exponent is
 * out of bounds (message emitted). */
/* Does a sum carry a non-real numeric coefficient (I x - y)? */
static bool factor_sum_has_complex_coeff(const Expr* p) {
    if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL ||
        p->data.function.head->data.symbol.name != SYM_Plus) return false;
    for (size_t i = 0; i < p->data.function.arg_count; i++) {
        const Expr* t = p->data.function.args[i];
        const Expr* c = t;
        if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
            t->data.function.head->data.symbol.name == SYM_Times && t->data.function.arg_count >= 1)
            c = t->data.function.args[0];
        if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
            c->data.function.head->data.symbol.name == SYM_Complex) return true;
    }
    return false;
}

/* A product with a negative real numeric coefficient and a sum factor with
 * Gaussian coefficients, and no power of a sum: Factor[-2 (I x - y)].  The
 * reference decides the sign on the expansion -- it gives 2 (-I x + y), as
 * Factor[-2 I x + 2 y] does -- so such a product is not factored factor by
 * factor (which kept -2 (I x - y), and left two equal traces that did not
 * cancel: DiracTrace in the BMHV scheme). */
static bool factor_negative_real_times_gaussian_sum(const Expr* arg) {
    size_t n = arg->data.function.arg_count;
    if (n < 2) return false;
    const Expr* c = arg->data.function.args[0];
    bool neg = (c->type == EXPR_INTEGER && c->data.integer < 0) ||
               (c->type == EXPR_BIGINT && mpz_sgn(c->data.bigint) < 0) ||
               (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
                c->data.function.head->data.symbol.name == SYM_Rational &&
                c->data.function.arg_count == 2 &&
                ((c->data.function.args[0]->type == EXPR_INTEGER && c->data.function.args[0]->data.integer < 0) ||
                 (c->data.function.args[0]->type == EXPR_BIGINT && mpz_sgn(c->data.function.args[0]->data.bigint) < 0)));
    if (!neg) return false;
    bool gauss = false;
    for (size_t i = 1; i < n; i++) {
        const Expr* f = arg->data.function.args[i];
        if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
            f->data.function.head->data.symbol.name == SYM_Power &&
            f->data.function.arg_count == 2 && f->data.function.args[0]->type == EXPR_FUNCTION &&
            f->data.function.args[0]->data.function.head->type == EXPR_SYMBOL &&
            f->data.function.args[0]->data.function.head->data.symbol.name == SYM_Plus) return false;
        if (factor_sum_has_complex_coeff(f)) gauss = true;
    }
    return gauss;
}

static Expr* factor_fast_entry(Expr* arg) {
    if (factor_has_large_exponent(arg)) {
        mth_message("Factor", "lrgexp", "Exponent is out of bounds for function Factor.");
        return FACTOR_LRGEXP;
    }
    if (arg->type != EXPR_FUNCTION || arg->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    const char* h = arg->data.function.head->data.symbol.name;
    size_t n = arg->data.function.arg_count;
    if (h == SYM_Times && factor_negative_real_times_gaussian_sum(arg))
        return NULL;   /* the Gaussian-content stage decides the sign on the expansion */
    if (h == SYM_Times || (h == SYM_Power && n == 2
                           && arg->data.function.args[1]->type == EXPR_INTEGER)) {
        size_t nb = h == SYM_Times ? n : 1;
        Expr** parts = malloc(sizeof(Expr*) * (nb + 1));
        for (size_t i = 0; i < nb; i++)
            parts[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                (Expr*[]){ expr_copy(arg->data.function.args[i]) }, 1));
        Expr* out = h == SYM_Times
            ? expr_new_function(expr_new_symbol(SYM_Times), parts, nb)
            : expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){ parts[0], expr_copy(arg->data.function.args[1]) }, 2);
        free(parts);
        return eval_and_free(out);
    }
#ifdef USE_FLINT
    if (h == SYM_Plus && factor_plain_poly(arg) == 1) return factor_flint_side(arg);
#endif
    return NULL;
}

/* ------------------------------------------------------------------ */
/*  Sign convention of the factors                                     */
/* ------------------------------------------------------------------ */

/* The reference writes every factor with a positive leading coefficient,
 * "leading" meaning lexicographic over the factor's variables in canonical
 * order, the first variable most significant, and puts the sign into the
 * numeric content: Factor[(1 - 4 x)(1 + 3 y)] = -((-1 + 4 x)(1 + 3 y)),
 * Factor[(3 - D) s] = -((-3 + D) s), Factor[12 - 16 eps] = -4 (-3 + 4 eps).
 * A lone irreducible factor of unit content keeps the form it came in
 * (Factor[1 - x] = 1 - x, Factor[-a - b] = -a - b). */

/* Sign of the lex-leading coefficient of polynomial `f`: +1, -1, or 0 when
 * it cannot be read (a coefficient that is not a real number, a term that is
 * not a monomial in the variables). */
/* The variables of `e` in order of first appearance, depth first through
 * Plus, Times and integer powers of its canonical form -- the order the
 * reference's Variables[] reports and its Factor ranks them in
 * (Factor[-2 a c + 2 b] = 2 (b - a c): b comes first in b - a c). */
typedef struct { Expr** v; size_t n, cap; } FactorVarOrder;

static void factor_collect_order(const Expr* e, FactorVarOrder* o) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL
        || e->type == EXPR_STRING) return;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Plus || h == SYM_Times) {
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                factor_collect_order(e->data.function.args[i], o);
            return;
        }
        if (h == SYM_Power && e->data.function.arg_count == 2
            && e->data.function.args[1]->type == EXPR_INTEGER) {
            factor_collect_order(e->data.function.args[0], o);
            return;
        }
        if (h == SYM_Rational || h == SYM_Complex) return;
    }
    if (expr_is_numeric_quantity(e)) return;
    for (size_t i = 0; i < o->n; i++) if (expr_eq(o->v[i], (Expr*)e)) return;
    if (o->n == o->cap) {
        o->cap = o->cap ? 2 * o->cap : 8;
        o->v = realloc(o->v, sizeof(Expr*) * o->cap);
    }
    o->v[o->n++] = (Expr*)e;                      /* borrowed */
}

static int factor_lead_sign(const Expr* f, const FactorVarOrder* order) {
    /* the factor's own variables, ranked by the input's order; one that the
     * input does not show (it can't, but be safe) goes last */
    FactorVarOrder own = { NULL, 0, 0 };
    factor_collect_order(f, &own);
    size_t nv = own.n;
    if (nv == 0) { free(own.v); return 0; }
    Expr** vars = malloc(sizeof(Expr*) * nv);
    size_t k = 0;
    for (size_t i = 0; i < order->n; i++)
        for (size_t j = 0; j < own.n; j++)
            if (own.v[j] && expr_eq(order->v[i], own.v[j])) { vars[k++] = own.v[j]; own.v[j] = NULL; }
    for (size_t j = 0; j < own.n; j++) if (own.v[j]) vars[k++] = own.v[j];
    free(own.v);
    Expr* ex = eval_and_free(internal_expand((Expr*[]){ expr_copy((Expr*)f) }, 1));
    size_t nt = 1;
    Expr* const* terms = &ex;
    if (ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL
        && ex->data.function.head->data.symbol.name == SYM_Plus) {
        nt = ex->data.function.arg_count;
        terms = ex->data.function.args;
    }
    int64_t* best = calloc(nv, sizeof(int64_t));
    int64_t* cur = calloc(nv, sizeof(int64_t));
    int sign = 0;
    bool have = false, ok = true;
    for (size_t t = 0; t < nt && ok; t++) {
        const Expr* term = terms[t];
        size_t nf = 1;
        const Expr* const* fs = &term;
        if (term->type == EXPR_FUNCTION && term->data.function.head->type == EXPR_SYMBOL
            && term->data.function.head->data.symbol.name == SYM_Times) {
            nf = term->data.function.arg_count;
            fs = (const Expr* const*)term->data.function.args;
        }
        for (size_t v = 0; v < nv; v++) cur[v] = 0;
        int s = 1;
        for (size_t i = 0; i < nf && ok; i++) {
            const Expr* x = fs[i];
            const Expr* base = x;
            int64_t e = 1;
            if (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL
                && x->data.function.head->data.symbol.name == SYM_Power
                && x->data.function.arg_count == 2
                && x->data.function.args[1]->type == EXPR_INTEGER) {
                base = x->data.function.args[0];
                e = x->data.function.args[1]->data.integer;
            }
            size_t v = 0;
            while (v < nv && !expr_eq((Expr*)base, vars[v])) v++;
            if (v < nv) { cur[v] += e; continue; }
            /* a rational or real coefficient; anything else declines */
            bool rat = x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || x->type == EXPR_REAL
                || (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL
                    && x->data.function.head->data.symbol.name == SYM_Rational);
            int sg = rat ? expr_numeric_sign((Expr*)x) : 0;
            if (sg == 0) ok = false;
            else s *= sg;
        }
        if (!ok) break;
        bool greater = !have;
        for (size_t v = 0; v < nv && !greater; v++) {
            if (cur[v] != best[v]) { greater = cur[v] > best[v]; break; }
        }
        if (greater) {
            for (size_t v = 0; v < nv; v++) best[v] = cur[v];
            sign = s; have = true;
        }
    }
    free(best); free(cur); free(vars);
    expr_free(ex);
    return ok ? sign : 0;
}

/* Is `e` a Plus that depends on some non-numeric atom (a polynomial factor)? */
static bool factor_is_poly_factor(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Plus
        && !expr_is_numeric_quantity(e);
}

static Expr* factor_normalise_signs(Expr* r, const Expr* input) {
    if (!r) return r;
    size_t nf = 1;
    Expr* const* fs = &r;
    bool is_times = r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
        && r->data.function.head->data.symbol.name == SYM_Times;
    if (is_times) { nf = r->data.function.arg_count; fs = r->data.function.args; }
    /* the lone-irreducible case: one polynomial factor to the first power,
     * unit numeric content */
    size_t npoly = 0, npow1 = 0;
    bool unit = true;
    for (size_t i = 0; i < nf; i++) {
        const Expr* x = fs[i];
        if (factor_is_poly_factor(x)) { npoly++; npow1++; continue; }
        if (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL
            && x->data.function.head->data.symbol.name == SYM_Power
            && factor_is_poly_factor(x->data.function.args[0])) { npoly++; continue; }
        if (expr_is_numeric_quantity(x)) {
            if (!(x->type == EXPR_INTEGER && (x->data.integer == 1 || x->data.integer == -1)))
                unit = false;
        } else {
            unit = false;                          /* a monomial factor */
        }
    }
    if (npoly == 0 || (npoly == 1 && npow1 == 1 && unit)) return r;

    FactorVarOrder order = { NULL, 0, 0 };
    if (input) factor_collect_order(input, &order);
    Expr** out = malloc(sizeof(Expr*) * (nf + 1));
    size_t no = 0;
    int flips = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* x = fs[i];
        Expr* base = x; Expr* ex = NULL;
        if (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL
            && x->data.function.head->data.symbol.name == SYM_Power
            && x->data.function.args[1]->type == EXPR_INTEGER) {
            base = x->data.function.args[0]; ex = x->data.function.args[1];
        }
        if (factor_is_poly_factor(base) && factor_lead_sign(base, &order) < 0) {
            Expr* neg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_new_integer(-1), expr_copy(base) }, 2));
            if (ex) {
                if (ex->data.integer % 2 != 0) flips++;
                out[no++] = expr_new_function(expr_new_symbol(SYM_Power),
                                (Expr*[]){ neg, expr_copy(ex) }, 2);
            } else {
                flips++;
                out[no++] = neg;
            }
        } else {
            out[no++] = expr_copy(x);
        }
    }
    free(order.v);
    if (flips % 2) out[no++] = expr_new_integer(-1);
    Expr* nr = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), out, no));
    free(out);
    expr_free(r);
    return nr;
}

/* Sign of `f`'s leading coefficient in the variable order of `input` (see
 * factor_collect_order); 0 when it cannot be read.  FactorList's. */
int facpoly_lead_sign_in(const Expr* f, const Expr* input) {
    FactorVarOrder order = { NULL, 0, 0 };
    if (input) factor_collect_order(input, &order);
    int s = factor_lead_sign(f, &order);
    free(order.v);
    return s;
}

static Expr* builtin_factor_core(Expr* res);

static Expr* fm_fn1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(h), args, 1);
}
static Expr* fm_fn2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), args, 2);
}

/* A factor base made monic: b / lc, where lc is b's coefficient on its
 * lexicographically leading monomial (CoefficientRules' first rule), with lc
 * returned through *lc_out.  NULL (and *lc_out untouched) when b is not a sum
 * or lc is not an exact number other than 1. */
static Expr* factor_monic_base(const Expr* b, Expr** lc_out) {
    if (!head_is(b, SYM_Plus) || b->data.function.arg_count < 2) return NULL;
    Expr* rules = eval_and_free(fm_fn1(SYM_CoefficientRules, expr_copy((Expr*)b)));
    Expr* lc = NULL;
    if (head_is(rules, SYM_List) && rules->data.function.arg_count > 0) {
        const Expr* r0 = rules->data.function.args[0];
        if (head_is(r0, SYM_Rule) && r0->data.function.arg_count == 2)
            lc = expr_copy(r0->data.function.args[1]);
    }
    expr_free(rules);
    int64_t n, d;
    /* A Gaussian-rational leading coefficient too: Factor of a sum with
     * approximate complex coefficients otherwise kept the round trip's
     * 10^48-sized integers and a 10^-50 content (issue #228). */
    bool exact_num = lc && (expr_is_integer_like(lc) || is_rational(lc, &n, &d)
                            || head_is(lc, SYM_Rational)
                            || (head_is(lc, SYM_Complex) && !internal_contains_inexact(lc)));
    if (!exact_num || (lc->type == EXPR_INTEGER && lc->data.integer == 1)) {
        expr_free(lc);
        return NULL;
    }
    Expr* q = eval_and_free(fm_fn1(SYM_Expand,
                  fm_fn2(SYM_Times, expr_copy((Expr*)b),
                         fm_fn2(SYM_Power, expr_copy(lc), expr_new_integer(-1)))));
    *lc_out = lc;
    return q;
}

/* Post pass for an approximate Factor (internal_rationalize_then_numericalize
 * _post): write every polynomial factor monic in its leading monomial and
 * gather the leading coefficients into the numeric content, as the reference
 * writes an approximate factorisation -- Factor[2.5 x + 1] is
 * 2.5 (0.4 + x), not 0.5 (2. + 5. x), and Factor[N[Pi, 50] x + 1] is
 * Pi (1/Pi + x) to 50 digits rather than the round trip's rational
 * 1/q (q + p x) with a 25-digit q (issue #124). */
static Expr* factor_inexact_monic(Expr* exact) {
    if (!exact) return NULL;
    bool is_times = head_is(exact, SYM_Times);
    size_t m = is_times ? exact->data.function.arg_count : 1;
    Expr** fs = is_times ? exact->data.function.args : &exact;
    Expr** out = malloc(sizeof(Expr*) * (m + 1));
    Expr* content = expr_new_integer(1);
    bool changed = false;
    for (size_t i = 0; i < m; i++) {
        const Expr* f = fs[i];
        const Expr* b = f;
        const Expr* e = NULL;
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2
            && f->data.function.args[1]->type == EXPR_INTEGER) {
            b = f->data.function.args[0];
            e = f->data.function.args[1];
        }
        Expr* lc = NULL;
        Expr* mb = factor_monic_base(b, &lc);
        if (!mb) { out[i] = expr_copy((Expr*)f); continue; }
        changed = true;
        out[i] = e ? fm_fn2(SYM_Power, mb, expr_copy((Expr*)e)) : mb;
        content = fm_fn2(SYM_Times, content,
                         e ? fm_fn2(SYM_Power, lc, expr_copy((Expr*)e)) : lc);
    }
    if (!changed) {
        for (size_t i = 0; i < m; i++) expr_free(out[i]);
        free(out);
        expr_free(content);
        return exact;
    }
    out[m] = content;
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), out, m + 1));
    free(out);
    expr_free(exact);
    return r;
}

Expr* builtin_factor(Expr* res) {
    Expr* r = builtin_factor_core(res);
    const Expr* input = (res && res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1)
        ? res->data.function.args[0] : NULL;
    return factor_normalise_signs(r, input);
}

static Expr* builtin_factor_core(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;

    /* A Rule, relation or logical connective threads, keeping the options:
     * Factor[x -> a^2 - 1] is x -> (-1 + a) (1 + a), as in the reference. */
    {
        Expr* t = alg_thread_call(res);
        if (t) return t;
    }

    /* Options, parsed once.  Modulus -> p factors over GF(p) and is done
     * here; a call whose options are all at their defaults is the plain
     * one-argument form, re-dispatched so every fast path below applies
     * (they are gated on the one-argument form). */
    const char* const factor_allowed[] = { SYM_Extension, SYM_GaussianIntegers,
                                           SYM_Modulus, SYM_Trig, NULL };
    FactorOpts fo;
    if (!factor_parse_options(res, "Factor", factor_allowed, &fo)) return NULL;
    if (fo.modulus) {
        Expr* out = factor_modular("Factor", res->data.function.args[0], fo.modulus, 0);
        factor_opts_free(&fo);
        return out;
    }
    if (!fo.extension && !fo.gaussian && res->data.function.arg_count >= 2) {
        /* Trig -> True is accepted; the trigonometric rewriting it asks
         * for is not done, and the ordinary factorisation is returned. */
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
            (Expr*[]){ expr_copy(res->data.function.args[0]) }, 1));
    }

    if (res->data.function.arg_count == 1) {
        Expr* fast = factor_fast_entry(res->data.function.args[0]);
        if (fast == FACTOR_LRGEXP) return NULL;
        if (fast) return fast;
    }

    /* x^(2 + e) - x^e factors as (-1 + x) x^e (1 + x): powers with a symbolic
     * exponent factor over their generators b^t (expsplit.c), as in the
     * reference, and are put back together afterwards. */
    {
        ExpSplitTab st = {0};
        Expr* split = expsplit_abstract(res->data.function.args[0], &st);
        if (split) {
            size_t n = res->data.function.arg_count;
            Expr** fa = malloc(n * sizeof(Expr*));
            fa[0] = split;
            for (size_t i = 1; i < n; i++) fa[i] = expr_copy(res->data.function.args[i]);
            Expr* f = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor), fa, n));
            free(fa);
            Expr* out = f ? expsplit_restore(f, &st) : NULL;
            expsplit_free(&st);
            if (out) return out;
        }
    }

#ifdef USE_FLINT
    /* Parametric radical field Q(t..)(sqrt k), k a free symbol: factor over the
     * field via FLINT (sqrt(k) -> S collapse -> multivariate factoring over Q).
     * The classical algebraic-factoring path (qafactor/Trager) is built for
     * constant radicands and blows up / hangs on a symbolic radicand — this is
     * the Apart/Factor blocker in the parametric rational integrator. Only fires
     * when a Sqrt[symbol] is actually present, matching WL's default of factoring
     * over the field the input's radicals generate. */
    if (res->data.function.arg_count == 1) {
        Expr* pf = flint_parametric_sqrt_factor(res->data.function.args[0]);
        if (pf) return pf;
    }
#endif

    /* Phase G5: Extension -> α option.  Walk trailing args looking for
     * Rule[Extension, α] / RuleDelayed[Extension, α].  When present,
     * dispatch to the algebraic-factoring path in qafactor.c (Trager).
     *
     * Phase G9: when α is the symbol `Automatic`, run extension_autodetect
     * on the polynomial argument and use the resulting (tier-1) single
     * generator's surface form as α.
     *
     * The memo is bypassed for this branch: the cache key is the
     * polynomial alone, but the result depends on the extension too. */
    if (fo.extension || fo.gaussian) {
        /* The FLINT engine: any number of variables, any number of
         * generators, the input's own algebraic coefficients joined in. */
        {
            size_t ng = 0;
            Expr** gens = fext_gens(&fo, &ng);
            Expr* r = fext_factor(res->data.function.args[0], gens, ng);
            fext_gens_free(gens, ng);
            if (r) return r;
        }
        /* GaussianIntegers -> True adds I to the extension. */
        Expr* gauss_ext = NULL;
        Expr* alpha_expr = (Expr*)fo.extension;
        if (fo.gaussian) {
            Expr* ii = expr_new_function(expr_new_symbol(SYM_Complex),
                                         (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
            if (!alpha_expr) {
                gauss_ext = ii;
            } else if (alpha_expr->type == EXPR_FUNCTION
                       && alpha_expr->data.function.head->type == EXPR_SYMBOL
                       && alpha_expr->data.function.head->data.symbol.name == SYM_List) {
                size_t n = alpha_expr->data.function.arg_count;
                Expr** a = malloc((n + 1) * sizeof(Expr*));
                for (size_t k = 0; k < n; k++) a[k] = expr_copy(alpha_expr->data.function.args[k]);
                a[n] = ii;
                gauss_ext = expr_new_function(expr_new_symbol(SYM_List), a, n + 1);
                free(a);
            } else {
                gauss_ext = expr_new_function(expr_new_symbol(SYM_List),
                                              (Expr*[]){ expr_copy(alpha_expr), ii }, 2);
            }
            alpha_expr = gauss_ext;
        }
        /* Auto-detect when the user passed Extension -> Automatic. */
        Expr* alpha_auto = NULL;
        QATower* auto_tower = NULL;
        if (alpha_expr && alpha_expr->type == EXPR_SYMBOL
            && alpha_expr->data.symbol.name
            && alpha_expr->data.symbol.name == SYM_Automatic) {
            auto_tower = extension_autodetect(res->data.function.args[0]);
            if (auto_tower && auto_tower->n == 1) {
                alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
                alpha_expr = alpha_auto;
            } else if (auto_tower && auto_tower->n >= 2) {
                /* Several generators: the whole tower, not just one. */
                Expr** a = malloc(sizeof(Expr*) * (size_t)auto_tower->n);
                for (int k = 0; k < auto_tower->n; k++) a[k] = expr_copy(auto_tower->alpha_renders[k]);
                alpha_auto = expr_new_function(expr_new_symbol(SYM_List), a, (size_t)auto_tower->n);
                free(a);
                alpha_expr = alpha_auto;
            } else {
                /* No detectable generator: fall through to plain Factor. */
                alpha_expr = NULL;
            }
        }
        /* Skip the qa-factor path when alpha_expr resolves to a no-op
         * sentinel (None or Automatic-with-no-detect). */
        if (alpha_expr && alpha_expr->type == EXPR_SYMBOL
            && alpha_expr->data.symbol.name
            && alpha_expr->data.symbol.name == SYM_None) {
            alpha_expr = NULL;
        }
        if (alpha_expr) {
            Expr* poly = res->data.function.args[0];

            /* Phase G6: when α is a List[α_1, α_2, ...], dispatch
             * to the tower-of-extensions path.  Otherwise (G5) treat
             * it as a single algebraic generator. */
            Expr** alpha_list = NULL;
            int n_alphas = 0;
            bool is_tower = false;
            if (alpha_expr->type == EXPR_FUNCTION
                && alpha_expr->data.function.head
                && alpha_expr->data.function.head->type == EXPR_SYMBOL
                && alpha_expr->data.function.head->data.symbol.name == SYM_List) {
                is_tower = true;
                n_alphas = (int)alpha_expr->data.function.arg_count;
                alpha_list = alpha_expr->data.function.args;  /* borrowed */
            }

            /* Pick the polynomial variable.  Q(α)-factoring works in a
             * single indeterminate; we collect the free symbols of poly
             * and require exactly one (after stripping α's surface
             * form).  Multivariate algebraic factoring is out of MVP
             * scope. */
            Expr** vars = NULL;
            size_t vc = 0, vcap = 8;
            vars = (Expr**)malloc(sizeof(Expr*) * vcap);
            collect_variables(poly, &vars, &vc, &vcap);

            Expr* poly_var = NULL;
            size_t live = 0;
            for (size_t i = 0; i < vc; i++) {
                bool is_alpha = false;
                if (is_tower) {
                    for (int k = 0; k < n_alphas; k++) {
                        if (expr_eq(vars[i], alpha_list[k])) {
                            is_alpha = true;
                            break;
                        }
                    }
                } else if (expr_eq(vars[i], alpha_expr)) {
                    is_alpha = true;
                }
                if (is_alpha) continue;
                poly_var = vars[i];
                live++;
            }
            if (live == 1 && poly_var) {
                Expr* result;
                if (is_tower) {
                    result = qa_factor_with_extension_tower(
                        poly, alpha_list, n_alphas, poly_var);
                } else {
                    result = qa_factor_with_extension(poly, alpha_expr, poly_var);
                }
                for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
                free(vars);
                if (result) {
                    if (alpha_auto) expr_free(alpha_auto);
                    if (auto_tower) qa_tower_free(auto_tower);
                    if (gauss_ext) expr_free(gauss_ext);
                    return result;
                }
                /* Fall through to plain Factor on failure. */
            } else {
                for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
                free(vars);
            }
        }
        if (alpha_auto) expr_free(alpha_auto);
        if (auto_tower) qa_tower_free(auto_tower);
        if (gauss_ext) expr_free(gauss_ext);
        /* Nothing factors over the extension that does not already factor
         * over Q (or the extension engine declined): the plain form. */
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
            (Expr*[]){ expr_copy(res->data.function.args[0]) }, 1));
    }

    /* Memo lookup: if a Simplify call has installed a Factor memo and
     * we've already factored this exact input, return the cached copy.
     * Note: builtin_factor follows the convention that the evaluator
     * owns `res` (we do not call expr_free(res) anywhere in this
     * function), so the hit path simply returns a fresh copy of the
     * cached value without touching `res`. */
    FactorMemo* memo = factor_memo_top();
    if (memo) {
        const Expr* hit = factor_memo_get(memo, res);
        if (hit) {
            return expr_copy((Expr*)hit);
        }
    }
    Expr* memo_key = memo ? expr_copy(res) : NULL;

    /* Berlekamp–Zassenhaus and the heuristic multivariate paths assume
     * integer (rational) coefficients; route inexact inputs through the
     * standard rationalise / numericalise round-trip.  We don't cache
     * inexact results -- they go through their own evaluation path. */
    if (internal_args_contain_inexact_coefficient(res)) {
        if (memo_key) expr_free(memo_key);
        return internal_rationalize_then_numericalize_algebraic(res, builtin_factor,
                                                                factor_inexact_monic);
    }


    Expr* arg = res->data.function.args[0];

    /* Algebraic-generator (radical) pass.  When the input contains a
     * sub-expression u with a fractional rational exponent (u^(p/q),
     * q != 1) — e.g. r^(1/5), Log[r]^(2/3), (x+1)^(1/2) — substitute
     * u -> g^m where m is the lcm of all such q's, factor as a polynomial
     * in g, then back-substitute g -> u^(1/m).  The result is fed back
     * through evaluate() so that any residual fractional bases get
     * processed recursively (each level picks a fresh generator name to
     * avoid colliding with previously-introduced ones). */
    {
        Expr* base = NULL;
        Expr* atom = NULL;
        int64_t m = 1;
        if (poly_find_radical_gen(arg, &base, &atom, &m)) {
            char* gen = poly_make_fresh_gen(arg);
            Expr* substituted = poly_subst_radical_to_gen(arg, base, atom, m, gen);
            Expr* call = expr_new_function(expr_new_symbol(SYM_Factor),
                          (Expr*[]){substituted}, 1);
            Expr* result_in_g = evaluate(call);
            expr_free(call);
            Expr* final = poly_subst_radical_from_gen(result_in_g, base, atom, m, gen);
            expr_free(result_in_g);
            expr_free(base);
            expr_free(atom);
            free(gen);
            if (memo_key) {
                factor_memo_put(memo, memo_key, final);
                expr_free(memo_key);
            }
            return final;
        }
    }

    /* Opaque-kernel pass.  Every non-symbol generator (BesselJ[1/3, x], Log[x],
     * f[x], E^x) is an independent indeterminate to the factoriser, so make it
     * a real one: factor with each kernel replaced by a fresh symbol, then
     * restore.  Without this, the multivariate paths specialise a symbol
     * generator by ReplaceAll (facpoly_z_split.inc's x -> 0, the
     * eval_others_at_alpha probes), which also rewrites the x INSIDE the
     * kernels -- not a specialisation of the polynomial, and for BesselJ[-2/3, x]
     * a 0*ComplexInfinity that leaked Infinity::indet out of Factor and
     * Simplify.  It also lets the FLINT multivariate fast path, which declines
     * on unknown heads, take these inputs.  Runs after the radical pass, whose
     * u^(p/q) generators may themselves be kernels; the recursive Factor call
     * sees symbols only, so this fires at most once per call. */
    {
        PolyKernelMap kmap;
        Expr* kerned = poly_kernels_to_symbols(arg, &kmap);
        if (kerned) {
            size_t n = res->data.function.arg_count;
            Expr** cargs = malloc(sizeof(Expr*) * n);
            cargs[0] = kerned;
            for (size_t i = 1; i < n; i++) cargs[i] = expr_copy(res->data.function.args[i]);
            Expr* in_syms = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor), cargs, n));
            free(cargs);
            Expr* final = eval_and_free(poly_symbols_to_kernels(in_syms, &kmap));
            expr_free(in_syms);
            poly_kernel_map_free(&kmap);
            if (memo_key) {
                factor_memo_put(memo, memo_key, final);
                expr_free(memo_key);
            }
            return final;
        }
    }

    if (res->data.function.arg_count == 1) {
        Expr* ug = factor_univariate_gaussian(arg);
        if (ug) {
            if (memo_key) {
                factor_memo_put(memo, memo_key, ug);
                expr_free(memo_key);
            }
            return ug;
        }
    }

    if (res->data.function.arg_count == 1) {
        Expr* gf = factor_gaussian_content(arg);
        if (gf) {
            if (memo_key) {
                factor_memo_put(memo, memo_key, gf);
                expr_free(memo_key);
            }
            return gf;
        }
    }

#ifdef USE_FLINT
    /* Univariate integer-polynomial fast path via FLINT (fmpz_poly_factor):
     * fast, and bignum-safe. It must run BEFORE the Together / collect_variables
     * machinery below, which misclassifies a bignum coefficient as a variable
     * (is_number omits EXPR_BIGINT) and routes a univariate bignum polynomial
     * into the multivariate path, dropping its constant term and returning it
     * unfactored. flint_univariate_factor_auto self-detects the single variable
     * with a bignum-safe scan and emits Mathematica's primitive-positive-leading
     * factor convention. Returns NULL for anything that is not a univariate
     * polynomial over Z (multivariate, rational/symbolic coefficients, a
     * denominator), which then takes the classical path unchanged. */
    {
        Expr* uf = flint_univariate_factor_auto(arg);
        if (uf) {
            if (memo_key) {
                factor_memo_put(memo, memo_key, uf);
                expr_free(memo_key);
            }
            return uf;
        }
    }

    /* Multivariate integer/rational-polynomial fast path via FLINT
     * (fmpq_mpoly_factor).  The classical heuristic multivariate factorer is
     * exponential in the number of variables and stalls badly on inputs like
     * x^99 - y^99 (>20 s), while FLINT returns in milliseconds.  Only fires for
     * the plain single-argument form (no Extension / GaussianIntegers / Modulus
     * option), so algebraic-field factoring is untouched.  flint_polynomial_factor
     * returns NULL for anything that is not a genuine multivariate polynomial
     * over Q (a denominator, a fractional or symbolic exponent, a non-polynomial
     * head such as Sqrt / Sin / Complex) — those fall through to the classical
     * path below unchanged.  The emitted form is FLINT's primitive, positive-
     * leading-coefficient factor convention with a separated rational content,
     * which matches Mathematica's (and the classical path's) output for
     * factorable polynomials; the sole systematic difference is that a globally
     * negative leading term is pulled out as an explicit -1 (e.g. y^2 - x^2 ->
     * -(x - y)(x + y)), which is Mathematica's convention and more canonical
     * than the classical (x + y)(-x + y).  The evaluator re-sorts the Orderless
     * Times afterwards, so factor ordering is independent of FLINT. */
    if (res->data.function.arg_count == 1) {
        Expr* mf = flint_polynomial_factor(arg);
        if (mf) {
            if (memo_key) {
                factor_memo_put(memo, memo_key, mf);
                expr_free(memo_key);
            }
            return mf;
        }
    }
#endif

    Expr* together = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together), (Expr*[]){expr_copy(arg)}, 1));
    Expr* n_call = expr_new_function(expr_new_symbol(SYM_Numerator), (Expr*[]){expr_copy(together)}, 1);
    Expr* num = evaluate(n_call);
    expr_free(n_call);

    Expr* d_call = expr_new_function(expr_new_symbol(SYM_Denominator), (Expr*[]){expr_copy(together)}, 1);
    Expr* den = evaluate(d_call);
    expr_free(d_call);

    /* Correctness guard: the polynomial factorer below assumes num and den are
     * genuine polynomials (Together, above, is contracted to return a single
     * reduced fraction).  When Together declines to combine -- e.g. it bails on
     * a sum of fractions whose numerators share >=2 dependent trig/hyperbolic
     * kernels over Q(i), to avoid a GCD blow-up -- Numerator returns the whole
     * uncombined sum, which still carries Power[linear, -1] denominators.
     * Factoring that non-polynomial treats 1/(x-I) as an indeterminate and
     * returns a NON-EQUIVALENT result (Factor[(Cosh[x]+Sinh[x])/(-I+x) +
     * (Cosh[x]+Sinh[x])/(I+x)] collapsed to 0, which then propagated a wrong
     * Simplify answer).  Factor must be equivalence-preserving, so decline
     * cleanly: return the input unchanged rather than a false factorisation. */
    if (factor_has_leftover_denominator(num) ||
        factor_has_leftover_denominator(den)) {
        Expr* out = expr_copy(arg);
        expr_free(together);
        expr_free(num);
        expr_free(den);
        if (memo_key) {
            factor_memo_put(memo, memo_key, out);
            expr_free(memo_key);
        }
        return out;
    }

    /* Scope discipline: when called from inside Simplify (where a
     * Factor memo is active), use the SHARED-scope behavior -- both
     * numerator and denominator use the variable list collected from
     * the numerator.  This is conservative: a denominator with extra
     * variables won't have those variables in its factoring scope and
     * may end up unfactored.  But it preserves the historical
     * Simplify behavior, which has the property that some downstream
     * TrigRoundtrip paths only converge when intermediate factors
     * remain in their non-fully-factored form.  See docs/notes/plans/FACTOR_PLAN.md
     * cleanup C4.
     *
     * For direct user Factor calls (no memo active), use the SEPARATE-
     * scope behavior: each of num and den is factored with its own
     * variable list.  This gives the correct fully-factored result
     * for inputs like Factor[(x^3+2x^2)/(x^2-4y^2) - (x+2)/(x^2-4y^2)]
     * where the denominator x^2-4y^2 has variables not in the
     * numerator. */
    bool inside_simplify = (factor_memo_top() != NULL);

    size_t num_vc = 0, num_vcap = 16;
    Expr** num_vars = malloc(sizeof(Expr*) * num_vcap);
    collect_variables(num, &num_vars, &num_vc, &num_vcap);

    Expr** den_vars = NULL;
    size_t den_vc = 0;
    if (!inside_simplify) {
        size_t den_vcap = 16;
        den_vars = malloc(sizeof(Expr*) * den_vcap);
        collect_variables(den, &den_vars, &den_vc, &den_vcap);
    }

    Expr* f_num = NULL;
#ifdef USE_FLINT
    /* The numerator and denominator are genuine polynomials now, so the FLINT
     * multivariate factoriser that a direct Factor[poly] uses applies to each:
     * Factor of a large rational expression in 7 variables spent ~50 s in the
     * classical FactorSquareFree / heuristic path below, where Together plus
     * the two FLINT factorisations take ~1 s (FeynCalc's FactorList2). Plain
     * single-argument form only, as for the fast path above. */
    /* Each side is tried on its own, whatever its variable count: a
     * univariate side used to take the int64 Berlekamp-Zassenhaus path
     * below, which hangs (1/(x^43 - 1)), crashes (1/(x^6001 + x + 1)) or
     * leaves the side unfactored once a coefficient outgrows a machine word. */
    Expr* flint_den = NULL;
    if (res->data.function.arg_count == 1) {
        if (num_vc >= 1) f_num = factor_flint_side(num);
        if (den_vc >= 1 || inside_simplify) flint_den = factor_flint_side(den);
        if (!f_num && num_vc == 0) f_num = expr_copy(num);
    }
    if (f_num) {
        /* fall through to the denominator below with flint_den set */
    } else
#endif
    if (num_vc == 1) {
        f_num = bz_factor_to_expr(num, num_vars[0]);
    } else if (num_vc == 2) {
        /* Fast path for squarefree bivariate inputs: try the
         * bivariate Hensel directly without first running
         * FactorSquareFree.  The Hensel orchestrator skips alphas
         * where the image is not squarefree, so for inputs with
         * repeated factors it will fail and we fall back to the
         * generic FactorSquareFree + heuristic_factor pipeline.
         * For already-squarefree inputs (the common case), this
         * skips ~100+ ms of wasted FactorSquareFree work and the
         * is_likely_irreducible probe. */
        Expr* via_hensel = factor_bivariate_via_hensel(num, num_vars);
        if (via_hensel) {
            f_num = via_hensel;
        } else {
            Expr* sq_num = eval_and_free(expr_new_function(expr_new_symbol(SYM_FactorSquareFree), (Expr*[]){expr_copy(num)}, 1));
            f_num = heuristic_factor(sq_num);
            expr_free(sq_num);
        }
    } else {
        /* For n >= 3, run FactorSquareFree first.  It usually does
         * most of the work for inputs with separable factors (e.g.,
         * (1-x^12)(1+x-y^13)(1-y-z^14) -> Times[squarefree pieces]),
         * after which heuristic_factor's Times-recursion factors
         * each piece independently as a smaller problem. */
        Expr* sq_num = eval_and_free(expr_new_function(expr_new_symbol(SYM_FactorSquareFree), (Expr*[]){expr_copy(num)}, 1));
        f_num = heuristic_factor(sq_num);
        expr_free(sq_num);
    }

    /* Choose den's variable list:
     *  - Simplify-context: reuse num's list (legacy shared scope).
     *  - Direct call: use the den-specific list. */
    Expr** den_eff_vars = inside_simplify ? num_vars : den_vars;
    size_t den_eff_vc   = inside_simplify ? num_vc   : den_vc;

    Expr* f_den = NULL;
#ifdef USE_FLINT
    if (flint_den) f_den = flint_den;
    else
#endif
    if (den_eff_vc == 0) {
        f_den = expr_copy(den);
    } else if (den_eff_vc == 1) {
        f_den = bz_factor_to_expr(den, den_eff_vars[0]);
    } else {
        Expr* sq_den = eval_and_free(expr_new_function(expr_new_symbol(SYM_FactorSquareFree), (Expr*[]){expr_copy(den)}, 1));
        f_den = heuristic_factor(sq_den);
        expr_free(sq_den);
    }

    for(size_t i=0; i<num_vc; i++) expr_free(num_vars[i]);
    free(num_vars);
    if (den_vars) {
        for(size_t i=0; i<den_vc; i++) expr_free(den_vars[i]);
        free(den_vars);
    }

    /* Whether anything had to go over a common denominator; read before `den` is
     * freed, and used by the product guard below. */
    bool no_denominator = (den->type == EXPR_INTEGER && den->data.integer == 1);

    Expr* result;
    if (f_den->type == EXPR_INTEGER && f_den->data.integer == 1) {
        result = f_num;
        expr_free(f_den);
    } else {
        Expr* inv_den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){f_den, expr_new_integer(-1)}, 2));
        result = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){f_num, inv_den}, 2));
    }

    expr_free(together);
    expr_free(num);
    expr_free(den);

    /* A PRODUCT MUST NOT COME BACK AS A SUM.
     *
     * The classical path normalises through Together, and Together expands a
     * multivariate product: Together[E^x (x^2 - 1)] is -E^x + x^2 E^x. The
     * expansion is then not a polynomial in the single variable
     * collect_variables finds (x) — its coefficients carry E^x — so
     * bz_factor_to_expr has nothing to work with and hands the expansion straight
     * back. Factor[E^x (x^2 - 1)] returned -E^x + x^2 E^x: LESS factored than the
     * input it was given, which no call to Factor should ever be.
     *
     * Factoring is multiplicative, so a product's answer is the product of its
     * factors' answers. That rewrite is only valid when nothing had to be put
     * over a common denominator: Factor[(x^2 - 1)/(x - 1)] is legitimately the
     * sum 1 + x, and threading over that Times would hand back an uncancelled
     * (x - 1)(x + 1)/(x - 1) — hence no_denominator. Under that guard this fires
     * ONLY where the classical path has already failed to factor, so nothing
     * that factors today takes this route.
     *
     * The root defect is Together's expansion, which is deliberately left alone:
     * a great deal of the integrator, DSolve and Simplify is tuned around the
     * shape it returns, so changing it is its own piece of work with its own
     * corpus runs, not a rider on this one. */
    if (no_denominator
        && arg->type == EXPR_FUNCTION && arg->data.function.head
        && arg->data.function.head->type == EXPR_SYMBOL
        && arg->data.function.head->data.symbol.name == SYM_Times
        && arg->data.function.arg_count >= 2
        && result->type == EXPR_FUNCTION && result->data.function.head
        && result->data.function.head->type == EXPR_SYMBOL
        && result->data.function.head->data.symbol.name == SYM_Plus) {
        size_t nf = arg->data.function.arg_count;
        Expr** parts = (Expr**)malloc(sizeof(Expr*) * nf);
        if (parts) {
            for (size_t i = 0; i < nf; i++) {
                /* Each factor is a strict sub-expression and cannot itself be a
                 * Times (Times is Flat), so this recursion is one level deep. */
                parts[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                             (Expr*[]){expr_copy(arg->data.function.args[i])}, 1));
            }
            Expr* threaded = eval_and_free(
                expr_new_function(expr_new_symbol(SYM_Times), parts, nf));
            free(parts);
            expr_free(result);
            result = threaded;
        }
    }

    /* Cache the (input, output) pair for the duration of the current
     * Simplify call.  memo_key holds a deep copy of the original input
     * we made before computation; we hand it off into the memo here. */
    if (memo_key) {
        factor_memo_put(memo, memo_key, result);
        expr_free(memo_key);
    }

    return result;
}
