/* FactorialPower[x, n] and FactorialPower[x, n, h] at machine precision: one
 * helper (factorialpower_machine) behind the scalar call, the binary and n-ary
 * kernels and Compile[], bit for bit; the exact forms unchanged. */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include "test_nd_surfaces.h"

#include <stdio.h>

static void test_fp_exact(void) {
    assert_eval_eq("FactorialPower[5, 3]", "60", 0);
    assert_eval_eq("FactorialPower[n, 3]", "(-2 + n) (-1 + n) n", 0);
    assert_eval_eq("FactorialPower[2.5, 0]", "1", 0);
    assert_eval_eq("FactorialPower[2.5, 1.5, -1.]", "0.0", 0);
}

static void test_fp_surfaces(void) {
    nd_surfaces_install();
    const char* xs = "{0.3, -1.7, 2.5, 4.25, -3.5, 7., 0.}";
    assert_nd_surfaces("FactorialPower[#, 2] &", xs);
    assert_nd_surfaces("FactorialPower[#, -3] &", "{0.3, 2.5, 4.25, -3.5, 7.}");
    assert_nd_surfaces("FactorialPower[#, 2.5] &", "{0.3, 2.5, 4.25, 7.}");
    assert_nd_surfaces("FactorialPower[3.7, #] &", "{0.3, 2.5, 4.25, 3., -2.}");
    assert_nd_surfaces("FactorialPower[#, 3, 0.5] &", xs);
    assert_nd_surfaces("FactorialPower[#, 2.5, 0.5] &", "{0.3, 2.5, 4.25, 7.}");
    assert_nd_surfaces("FactorialPower[2.5, 3, #] &", "{0.3, 2.5, 4.25, 7., -1.}");
    assert_eval_eq("Normal[FactorialPower[NDArray[{0.3, 0.7}], 2]] === {FactorialPower[0.3, 2], FactorialPower[0.7, 2]}",
                   "True", 0);
    assert_eval_eq("Abs[FactorialPower[3.7, 2.5] / N[FactorialPower[SetPrecision[3.7, Infinity], 5/2], 30] - 1]"
                   " < 4*10^-16", "True", 0);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_fp_exact);
    TEST(test_fp_surfaces);
    printf("All FactorialPower tests passed.\\n");
    return 0;
}
