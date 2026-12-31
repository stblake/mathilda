/* Mathilda — Compile[]: comparison and boolean-logic head lowering.
 *
 * The comparison heads (Less..Unequal), Order, the n-ary And/Or/Xor and Not.
 * One of emit_node's per-category dispatch functions: returns 1 if `h` is one
 * of these heads (result in *out, valid iff c->ok), -1 if it is one but could
 * not be lowered, and 0 if `h` belongs to another category. */
#include "compile_emit.h"
#include "../arithmetic.h"
#include "../symtab.h"
#include <string.h>

int emit_logic(Ctx* c, const char* h, const Expr* e, Expr** A, size_t na, Val* out) {
    /* comparisons (2-arg) -> Bool */
    struct { const char* name; uint16_t oi, orr, oc; } CMP[] = {
        { "Less", OP_LT_I, OP_LT_R, 0 }, { "LessEqual", OP_LE_I, OP_LE_R, 0 },
        { "Greater", OP_GT_I, OP_GT_R, 0 }, { "GreaterEqual", OP_GE_I, OP_GE_R, 0 },
        { "Equal", OP_EQ_I, OP_EQ_R, OP_EQ_C }, { "Unequal", OP_NE_I, OP_NE_R, OP_NE_C },
    };
    for (size_t k = 0; k < sizeof(CMP) / sizeof(CMP[0]); k++) {
        if (strcmp(h, CMP[k].name) == 0 && na == 2) {
            Val a, b; if (!emit(c, A[0], &a) || !emit(c, A[1], &b)) return -1;
            CompileType t = num_common(a.type, b.type); if ((int)t < 0) { c->ok = false; return -1; }
            coerce(c, &a, t); coerce(c, &b, t);
            uint16_t op = t == CT_COMPLEX ? CMP[k].oc : t == CT_INT ? CMP[k].oi : CMP[k].orr;
            if (!op) { c->ok = false; return -1; }   /* ordering of complex */
            *out = binop(c, op, a, b, CT_BOOL); return c->ok ? 1 : -1;
        }
    }
    /* The sign predicates Positive / Negative / NonNegative / NonPositive: one
     * comparison against zero for a real or integer operand.  The interpreter
     * leaves a complex number's sign unanswered (False only for a genuinely
     * complex value, which a complex REGISTER cannot promise) and a symbol
     * unevaluated, so only Integer and Real lower.  A rank-1 array applies the
     * scalar arm per element into a bool buffer -- the interpreter's packed
     * answer, element for element. */
    if (na == 1 && (strcmp(h, "Positive") == 0 || strcmp(h, "Negative") == 0
                    || strcmp(h, "NonNegative") == 0 || strcmp(h, "NonPositive") == 0)) {
        CompileType ta;
        if (!infer_type(c, A[0], &ta)) { c->ok = false; return -1; }
        if (CT_IS_ARRAY(ta)) return emit_elementwise_over_array(c, h, e, A[0], out);
        if (ta != CT_INT && ta != CT_REAL) { c->ok = false; return -1; }
        bool pos = h[0] == 'P', neg = h[0] == 'N' && h[1] == 'e';
        bool nonneg = strcmp(h, "NonNegative") == 0;
        /* x > 0, x < 0, x >= 0, x <= 0 */
        uint16_t oi = pos ? OP_GT_I : neg ? OP_LT_I : nonneg ? OP_GE_I : OP_LE_I;
        uint16_t orr = pos ? OP_GT_R : neg ? OP_LT_R : nonneg ? OP_GE_R : OP_LE_R;
        Val a; if (!emit(c, A[0], &a)) return -1;
        Slot zz; memset(&zz, 0, sizeof zz);
        if (a.type == CT_REAL) zz.r = 0.0; else zz.i = 0;
        Val zv = emit_const(c, zz, a.type);
        *out = binop(c, a.type == CT_INT ? oi : orr, a, zv, CT_BOOL);
        return c->ok ? 1 : -1;
    }
    /* KroneckerDelta[x1, ..., xn] -> Boole[And over i < j of xi == xj] (n = 1:
     * x1 == 0), the interpreter's pairwise Equal test (same tolerance: EQ_*
     * read equal_tol.h).  A truth value already lives in the integer slot as
     * 0/1, so the conjunction is retyped to CT_INT, as Boole does.  Scalars
     * only -- see compile_infer.c. */
    if (strcmp(h, "KroneckerDelta") == 0 && na >= 1 && na <= 8) {
        Val acc; memset(&acc, 0, sizeof acc); bool have = false;
        size_t m = na == 1 ? 2 : na;
        for (size_t i = 0; i < m; i++) {
            for (size_t j = i + 1; j < m; j++) {
                Val a, b;
                if (!emit(c, A[i], &a)) return -1;
                if (na == 1) { Slot z; memset(&z, 0, sizeof z); b = emit_const(c, z, CT_INT); }
                else if (!emit(c, A[j], &b)) return -1;
                if (CT_IS_ARRAY(a.type) || CT_IS_ARRAY(b.type)
                    || a.type == CT_BOOL || b.type == CT_BOOL) { c->ok = false; return -1; }
                CompileType t = num_common(a.type, b.type);
                if ((int)t < 0) { c->ok = false; return -1; }
                coerce(c, &a, t); coerce(c, &b, t);
                uint16_t op = t == CT_COMPLEX ? OP_EQ_C : t == CT_INT ? OP_EQ_I : OP_EQ_R;
                Val eq = binop(c, op, a, b, CT_BOOL);
                acc = have ? binop(c, OP_AND, acc, eq, CT_BOOL) : eq;
                have = true;
            }
        }
        if (!c->ok) return -1;
        *out = unop(c, OP_MOVE, acc, CT_INT);
        return c->ok ? 1 : -1;
    }
    /* Order[a,b] -> Sign[b - a]: +1 when a sorts before b (a < b), -1 when after,
     * 0 when equal.  Built from the existing SUB + SIGN opcodes; SIGN_* writes
     * the integer slot, so the result is the Integer {-1,0,1} that the
     * interpreter's Order returns (result-HEAD parity).  Mixed int/real args
     * unify to real; complex/array/bool args are rejected above in infer_type
     * and here, sending the call to the interpreter. */
    if (strcmp(h, "Order") == 0 && na == 2) {
        Val a, b; if (!emit(c, A[0], &a) || !emit(c, A[1], &b)) return -1;
        CompileType t = num_common(a.type, b.type);
        if ((int)t < 0 || t == CT_COMPLEX || CT_IS_ARRAY(t)) { c->ok = false; return -1; }
        coerce(c, &a, t); coerce(c, &b, t);
        Val d = binop(c, t == CT_INT ? OP_SUB_I : OP_SUB_R, b, a, t);   /* b - a */
        *out = unop(c, t == CT_INT ? OP_SIGN_I : OP_SIGN_R, d, CT_INT);
        return c->ok ? 1 : -1;
    }
    /* boolean logic */
    /* And / Or short-circuit, as the interpreter's do: an operand after the
     * first False (True) is never evaluated.  Not only a saving: a skipped
     * operand may divide by zero or take Log of a negative, and the IEEE flag
     * it raised sent the whole run to the interpreter (x > 0 && Log[x] < 0 at
     * every negative x).  The result register holds the value so far; each
     * further operand is reached only while it can still change it. */
    if ((strcmp(h, "And") == 0 || strcmp(h, "Or") == 0) && na >= 2) {
        bool is_and = h[0] == 'A';
        Slot z; memset(&z, 0, sizeof z);
        Val acc; if (!emit(c, A[0], &acc)) return -1;
        if (acc.type != CT_BOOL) { c->ok = false; return -1; }
        int r = acc.reg;
        if (!acc.tmp) { r = alloc_temp(c); ins(c, OP_MOVE, (uint32_t)r, (uint32_t)acc.reg, 0, z); }
        size_t jumps[64];
        if (na > 64) { c->ok = false; return -1; }
        size_t nj = 0;
        for (size_t i = 1; i < na; i++) {
            if (is_and) {
                jumps[nj++] = c->n; ins(c, OP_JZ, 0, (uint32_t)r, 0, z);
            } else {
                int t = alloc_temp(c);
                ins(c, OP_NOT, (uint32_t)t, (uint32_t)r, 0, z);
                jumps[nj++] = c->n; ins(c, OP_JZ, 0, (uint32_t)t, 0, z);
                c->temp_top--;
            }
            Val b; if (!emit(c, A[i], &b)) return -1;
            if (b.type != CT_BOOL) { c->ok = false; return -1; }
            ins(c, OP_MOVE, (uint32_t)r, (uint32_t)b.reg, 0, z);
            free_if_tmp(c, b);
        }
        if (c->ok) for (size_t k = 0; k < nj; k++) c->code[jumps[k]].b = (uint32_t)c->n;
        out->reg = r; out->tmp = true; out->type = CT_BOOL; out->built = false;
        return c->ok ? 1 : -1;
    }
    if ((strcmp(h, "And") == 0 || strcmp(h, "Or") == 0 || strcmp(h, "Xor") == 0) && na >= 1) {
        uint16_t op = h[0] == 'A' ? OP_AND : h[0] == 'O' ? OP_OR : OP_XOR;
        Val acc; if (!emit(c, A[0], &acc)) return -1;
        if (acc.type != CT_BOOL) { c->ok = false; return -1; }
        for (size_t i = 1; i < na; i++) {
            Val b; if (!emit(c, A[i], &b)) return -1;
            if (b.type != CT_BOOL) { c->ok = false; return -1; }
            acc = binop(c, op, acc, b, CT_BOOL);
        }
        *out = acc; return c->ok ? 1 : -1;
    }
    if (strcmp(h, "Not") == 0 && na == 1) {
        Val a; if (!emit(c, A[0], &a)) return -1;
        if (a.type != CT_BOOL) { c->ok = false; return -1; }
        *out = unop(c, OP_NOT, a, CT_BOOL); return c->ok ? 1 : -1;
    }
    return 0;
}
