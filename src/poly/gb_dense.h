/* gb_dense.h -- the dense row update of the GF(p) D block (gb_dense.c). */
#ifndef GB_DENSE_H
#define GB_DENSE_H

#include <stdint.h>

/* acc[j] -= x * piv[j] for j in [0, n): acc entries in [0, p2) with p2 = p^2,
 * p < 2^31, x < p, piv entries < p; the result stays in [0, p2).  AVX2 when
 * the CPU has it (chosen once), else scalar; the results are identical. */
void gb_dense_axpy(uint64_t* acc, const uint32_t* piv, int64_t n, uint64_t x, uint64_t p2);

/* "avx2" or "scalar": the kernel gb_dense_axpy uses (MATHILDA_GB_KERNEL=scalar
 * forces scalar). */
const char* gb_dense_kernel_name(void);

/* Choose again at the next call (tests: after changing MATHILDA_GB_KERNEL). */
void gb_dense_kernel_reset(void);

#endif /* GB_DENSE_H */
