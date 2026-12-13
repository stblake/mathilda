/*
 * ac_perm.c
 * ---------
 * Permutations of {0, ..., n-1} stored as uint32_t image arrays, for the
 * monodromy and homology kernels.  Composition convention (matches
 * PermutationProduct): ac_perm_mul(r, a, b) applies a FIRST, then b.
 * Cycles[] output is 1-based, as the reference system prints it.
 */
#include "ac_internal.h"

#include <stdlib.h>
#include <string.h>

#include "sym_names.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

void ac_perm_mul(uint32_t* r, const uint32_t* a, const uint32_t* b, uint32_t n) {
    for (uint32_t i = 0; i < n; i++) r[i] = b[a[i]];
}

void ac_perm_inv(uint32_t* r, const uint32_t* a, uint32_t n) {
    for (uint32_t i = 0; i < n; i++) r[a[i]] = i;
}

int ac_perm_is_identity(const uint32_t* a, uint32_t n) {
    for (uint32_t i = 0; i < n; i++)
        if (a[i] != i) return 0;
    return 1;
}

int ac_perm_is_valid(const uint32_t* a, uint32_t n) {
    if (n == 0) return 1;
    unsigned char* seen = mth_xcalloc(n, 1);
    if (!seen) return 0;
    int ok = 1;
    for (uint32_t i = 0; i < n && ok; i++) {
        if (a[i] >= n || seen[a[i]]) ok = 0;
        else seen[a[i]] = 1;
    }
    free(seen);
    return ok;
}

int ac_perm_group_transitive(const uint32_t* const* gens, size_t k, uint32_t n) {
    if (n <= 1) return 1;
    unsigned char* seen = mth_xcalloc(n, 1);
    uint32_t* queue = mth_xmalloc(n * sizeof(uint32_t));
    if (!seen || !queue) { free(seen); free(queue); return 0; }
    uint32_t head = 0, tail = 0, count = 1;
    seen[0] = 1;
    queue[tail++] = 0;
    while (head < tail) {
        uint32_t p = queue[head++];
        for (size_t g = 0; g < k; g++) {
            uint32_t q = gens[g][p];
            if (!seen[q]) { seen[q] = 1; queue[tail++] = q; count++; }
        }
    }
    free(seen);
    free(queue);
    return count == n;
}

uint32_t ac_perm_cycle_count(const uint32_t* a, uint32_t n) {
    if (n == 0) return 0;
    unsigned char* seen = mth_xcalloc(n, 1);
    if (!seen) return 0;
    uint32_t cycles = 0;
    for (uint32_t i = 0; i < n; i++) {
        if (seen[i]) continue;
        cycles++;
        for (uint32_t j = i; !seen[j]; j = a[j]) seen[j] = 1;
    }
    free(seen);
    return cycles;
}

Expr* ac_perm_to_cycles(const uint32_t* a, uint32_t n) {
    unsigned char* seen = n ? mth_xcalloc(n, 1) : NULL;
    Expr** cyc = n ? mth_xmalloc(n * sizeof(Expr*)) : NULL;
    Expr** pts = n ? mth_xmalloc(n * sizeof(Expr*)) : NULL;
    size_t nc = 0;
    for (uint32_t i = 0; i < n; i++) {
        if (seen[i] || a[i] == i) { seen[i] = 1; continue; }
        size_t np = 0;
        for (uint32_t j = i; !seen[j]; j = a[j]) {
            seen[j] = 1;
            pts[np++] = expr_new_integer((int64_t)j + 1);
        }
        cyc[nc++] = ac_list(pts, np);
    }
    Expr* r = ac_fn(SYM_Cycles, 1, ac_list(cyc, nc));
    free(seen);
    free(cyc);
    free(pts);
    return r;
}

int ac_perm_from_cycles(const Expr* e, uint32_t* a, uint32_t n) {
    for (uint32_t i = 0; i < n; i++) a[i] = i;
    if (!ac_is_head(e, SYM_Cycles) || e->data.function.arg_count != 1) return 0;
    const Expr* L = e->data.function.args[0];
    if (!ac_is_head(L, SYM_List)) return 0;
    for (size_t c = 0; c < L->data.function.arg_count; c++) {
        const Expr* C = L->data.function.args[c];
        if (!ac_is_head(C, SYM_List)) return 0;
        size_t m = C->data.function.arg_count;
        for (size_t k = 0; k < m; k++) {
            const Expr* p = C->data.function.args[k];
            const Expr* q = C->data.function.args[(k + 1) % m];
            if (p->type != EXPR_INTEGER || q->type != EXPR_INTEGER) return 0;
            int64_t pv = p->data.integer, qv = q->data.integer;
            if (pv < 1 || qv < 1 || pv > (int64_t)n || qv > (int64_t)n) return 0;
            a[pv - 1] = (uint32_t)(qv - 1);
        }
    }
    return ac_perm_is_valid(a, n);
}
