/*
 * checked_alloc.c -- allocations whose size a user chose.  See checked_alloc.h.
 */
#include "checked_alloc.h"

#include <limits.h>
#include <stdlib.h>
#include <gmp.h>

#include "checked_int.h"
#include "expr.h"
#include "memacct.h"
#include "meminfo.h"
#include "message.h"
#include "sym_names.h"

/* Physical memory in bytes, read once; 0 until read, UINT64_MAX when the
 * platform cannot say (then only overflow and MemoryConstrained limit). */
static uint64_t g_phys_bytes = 0;

static uint64_t phys_bytes(void) {
    if (g_phys_bytes == 0) {
        uint64_t b = 0;
        g_phys_bytes = (meminfo_physical(&b) && b > 0) ? b : UINT64_MAX;
    }
    return g_phys_bytes;
}

bool mth_count_mul(int64_t a, int64_t b, int64_t* out) {
    int64_t r = 0;
    if (a < 0 || b < 0) return false;
    if (ci_mul_i64(a, b, &r)) return false;     /* true = overflow */
    if (out) *out = r;
    return true;
}

bool mth_alloc_ok(int64_t count, size_t elsize, size_t* bytes) {
    int64_t n = 0;
    if (count < 0 || elsize == 0) return false;
    if ((uint64_t)elsize > (uint64_t)INT64_MAX) return false;
    if (!mth_count_mul(count, (int64_t)elsize, &n)) return false;
    if ((uint64_t)n > phys_bytes()) return false;
    if ((uint64_t)n > (uint64_t)SIZE_MAX) return false;
    if (!mth_mem_request((size_t)n)) return false;
    if (bytes) *bytes = (size_t)n;
    return true;
}

bool mth_alloc2_ok(int64_t a, int64_t b, size_t elsize) {
    int64_t n = 0;
    return mth_count_mul(a, b, &n) && mth_alloc_ok(n, elsize, NULL);
}

bool mth_shape_cells(const int64_t* dims, size_t n, int64_t* cells) {
    int64_t level = 1, total = 0;
    for (size_t k = 0; k < n; k++) {
        if (!mth_count_mul(level, dims[k], &level)) return false;
        if (ci_add_i64(total, level, &total)) return false;
        if (level == 0) break;               /* nothing below an empty level */
    }
    if (cells) *cells = total;
    return true;
}

bool mth_bigint_bits_ok(double bits) {
    if (!(bits >= 0.0)) return false;                 /* NaN, negative */
    if (bits > (double)INT_MAX * (double)GMP_NUMB_BITS) return false;
    return mth_alloc_ok((int64_t)(bits / 8.0) + 1, 1, NULL);
}

Expr* mth_overflow_result(void) {
    mth_message(SYM_General, "ovfl", "Overflow occurred in computation.");
    return expr_new_function(expr_new_symbol(SYM_Overflow), NULL, 0);
}

bool mth_exact_result_bits_ok(double bits) {
    return bits <= MTH_EXACT_RESULT_MAX_BITS && mth_bigint_bits_ok(bits);
}

void mth_nomem_message(void) {
    mth_message(SYM_General, "nomem",
                "The current computation was aborted because there was "
                "insufficient memory available to complete the computation.");
}

/* An open MemoryConstrained owns an allocation no memory can satisfy: any
 * such request is over its budget too.  Trip it (its abort, not the
 * exception, ends the body: MemoryConstrained[SetPrecision[1, 10^15], 10^6,
 * "mf"] is "mf" in the reference, with no General::nomem).  False when no
 * frame is open, or when an AbortProtect inside it defers the abort. */
static bool nomem_owned_by_constraint(void) {
    return g_mth_mem_active && !mth_mem_request(SIZE_MAX);
}

static Expr* nomem_throw(void) {
    Expr* name = expr_new_string("MemoryAllocationFailure");
    Expr* value = expr_new_function(expr_new_symbol(SYM_SystemException), &name, 1);
    Expr* targs[2] = { expr_new_string("MemoryAllocationFailure"),
                       expr_new_function(expr_new_symbol(SYM_List), NULL, 0) };
    Expr* tag = expr_new_function(expr_new_symbol(SYM_SystemException), targs, 2);
    Expr* thr[2] = { value, tag };
    return expr_new_function(expr_new_symbol(SYM_Throw), thr, 2);
}

Expr* mth_nomem_exception(void) {
    if (nomem_owned_by_constraint())
        return expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    return nomem_throw();
}

Expr* mth_nomem_abort(void) {
    if (nomem_owned_by_constraint())
        return expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    mth_nomem_message();
    return nomem_throw();
}

static void* alloc_n(int64_t count, size_t elsize, bool zero) {
    size_t bytes = 0;
    void* p;
    if (!mth_alloc_ok(count, elsize, &bytes)) {
        if (!nomem_owned_by_constraint()) mth_nomem_message();
        return NULL;
    }
    if (bytes == 0) bytes = 1;
    p = zero ? calloc(1, bytes) : malloc(bytes);
    if (!p) mth_nomem_message();
    return p;
}

void* mth_malloc_n(int64_t count, size_t elsize) { return alloc_n(count, elsize, false); }
void* mth_calloc_n(int64_t count, size_t elsize) { return alloc_n(count, elsize, true); }

/* Fixed-size internal buffers (see checked_alloc.h): never return NULL. */
static void xalloc_fail(void) {
    mth_nomem_message();
    abort();
}

void* mth_xmalloc(size_t bytes) {
    void* p = malloc(bytes ? bytes : 1);
    if (!p) xalloc_fail();
    return p;
}

void* mth_xcalloc(size_t count, size_t elsize) {
    void* p = calloc(count ? count : 1, elsize ? elsize : 1);
    if (!p) xalloc_fail();
    return p;
}

void* mth_xrealloc(void* ptr, size_t bytes) {
    void* p = realloc(ptr, bytes ? bytes : 1);
    if (!p) xalloc_fail();
    return p;
}
