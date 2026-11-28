/* Tests for StieltjesGamma[n], the inert Stieltjes constants.
 *
 * Covers the StieltjesGamma[0] -> EulerGamma reduction, inert (symbolic)
 * behaviour for higher indices, Listable threading, and attributes. */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include "test_nd_surfaces.h"

#include <stdio.h>

void test_stieltjes_zero_is_eulergamma() {
    assert_eval_eq("StieltjesGamma[0]", "EulerGamma", 0);
}

void test_stieltjes_inert() {
    /* Higher indices have no elementary closed form -> stay symbolic. */
    assert_eval_eq("StieltjesGamma[1]", "StieltjesGamma[1]", 0);
    assert_eval_eq("StieltjesGamma[2]", "StieltjesGamma[2]", 0);
    assert_eval_eq("StieltjesGamma[n]", "StieltjesGamma[n]", 0);
}

void test_stieltjes_listable() {
    assert_eval_eq("StieltjesGamma[{0, 1, 2}]",
                   "{EulerGamma, StieltjesGamma[1], StieltjesGamma[2]}", 0);
}

void test_stieltjes_attributes() {
    SymbolDef* d = symtab_get_def("StieltjesGamma");
    ASSERT(d != NULL);
    ASSERT_MSG((d->attributes & ATTR_LISTABLE) != 0, "StieltjesGamma must be Listable");
    ASSERT_MSG((d->attributes & ATTR_PROTECTED) != 0, "StieltjesGamma must be Protected");
}

/* StieltjesGamma[n, a] at machine precision: sf_machine_stieltjes on every
 * surface (a visible NDArray stayed unevaluated; arb took ~115 us a value). */
static void test_stieltjes_machine(void) {
    nd_surfaces_install();
    const char* xs = "{0.3, 0.7, 2.5, 40.25, 1.*^-3}";
    assert_nd_surfaces("StieltjesGamma[1, #] &", xs);
    assert_nd_surfaces("StieltjesGamma[5, #] &", xs);
    assert_nd_surfaces("StieltjesGamma[20, #] &", xs);
    assert_eval_eq("StieltjesGamma[1, 1.] === N[StieltjesGamma[1]]", "True", 0);
    assert_eval_eq("Module[{n = 12, a = 0.37}, Abs[StieltjesGamma[n, a] / N[StieltjesGamma[n, "
                   "SetPrecision[a, Infinity]], 30] - 1] < 3*10^-16]", "True", 0);
    assert_eval_eq("Abs[StieltjesGamma[24, 2.] / N[StieltjesGamma[24, 2], 30] - 1] < 10^-15", "True", 0);
    /* the declines keep arb's answers */
    assert_eval_eq("Head[StieltjesGamma[2, -1.5]]", "Complex", 0);
    assert_eval_eq("StieltjesGamma[1, 0.]", "ComplexInfinity", 0);
    assert_eval_eq("Abs[StieltjesGamma[40, 2.] / N[StieltjesGamma[40, 2], 30] - 1] < 10^-15", "True", 0);
    /* a Real index is StieltjesGamma::intnm on every surface: the kernel takes
     * only an exact Integer index (NDBinaryKernel.a0_exact_int) */
    assert_eval_eq("Quiet[StieltjesGamma[1., ToPackedArray[{0.3, 0.5}]]]",
                   "{StieltjesGamma[1.0, 0.3], StieltjesGamma[1.0, 0.5]}", 0);
    assert_eval_eq("Quiet[StieltjesGamma[NDArray[{1., 2.}], 0.3]]",
                   "{StieltjesGamma[1.0, 0.3], StieltjesGamma[2.0, 0.3]}", 0);
    assert_eval_eq("Lookup[CompileDiagnostics[{{x, _Real}, {y, _Real}}, StieltjesGamma[x, y]], \"Compiled\"]",
                   "False", 0);
    assert_eval_eq("Lookup[CompileDiagnostics[{{k, _Integer}, {y, _Real}}, StieltjesGamma[k, y]], \"Compiled\"]",
                   "True", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_stieltjes_zero_is_eulergamma);
    TEST(test_stieltjes_inert);
    TEST(test_stieltjes_listable);
    TEST(test_stieltjes_attributes);
    TEST(test_stieltjes_machine);

    printf("All StieltjesGamma tests passed.\n");
    return 0;
}
