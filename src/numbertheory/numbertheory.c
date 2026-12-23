/* numbertheory.c -- registration hub for the number-theory subsystem.
 *
 * The individual builtins live one-per-file under src/numbertheory/
 * (mirroring src/linalg/); cross-cutting private helpers are in
 * numbertheory_internal.h.  This file owns only numbertheory_init(), which
 * registers the builtins, sets their attributes, and installs docstrings.
 * Called from core_init() alongside the other subsystem initialisers. */

#include "numbertheory.h"
#include "symtab.h"
#include "attr.h"
#include "cyclotomic.h"

void numbertheory_init(void) {
    symtab_add_builtin("GCD", builtin_gcd);
    symtab_add_builtin("LCM", builtin_lcm);
    symtab_add_builtin("ExtendedGCD", builtin_extendedgcd);
    symtab_add_builtin("ChineseRemainder", builtin_chineseremainder);
    symtab_add_builtin("PowerMod", builtin_powermod);
    symtab_add_builtin("PrimitiveRoot", builtin_primitiveroot);
    symtab_add_builtin("PrimitiveRootList", builtin_primitiverootlist);
    symtab_add_builtin("MultiplicativeOrder", builtin_multiplicativeorder);
    symtab_add_builtin("JacobiSymbol", builtin_jacobisymbol);
    symtab_add_builtin("KroneckerSymbol", builtin_kroneckersymbol);
    symtab_add_builtin("ModularInverse", builtin_modularinverse);
    symtab_add_builtin("Factorial", builtin_factorial);
    symtab_add_builtin("Factorial2", builtin_factorial2);
    symtab_add_builtin("FactorialPower", builtin_factorialpower);
    symtab_add_builtin("Binomial", builtin_binomial);
    symtab_add_builtin("Multinomial", builtin_multinomial);
    symtab_add_builtin("Divisible", builtin_divisible);
    symtab_add_builtin("CoprimeQ", builtin_coprimeq);
    symtab_add_builtin("Divisors", builtin_divisors);
    symtab_add_builtin("DivisorSigma", builtin_divisorsigma);
    symtab_add_builtin("MoebiusMu", builtin_moebiusmu);
    symtab_add_builtin("LiouvilleLambda", builtin_liouvillelambda);
    symtab_add_builtin("PrimeOmega", builtin_primeomega);
    symtab_add_builtin("PrimeNu", builtin_primenu);
    symtab_add_builtin("Prime", builtin_prime);
    symtab_add_builtin("PrimePi", builtin_primepi);

    /* No NumericFunction: GCD and LCM do not carry it. */
    symtab_get_def("GCD")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE | ATTR_FLAT | ATTR_ORDERLESS | ATTR_ONEIDENTITY);
    symtab_get_def("LCM")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE | ATTR_FLAT | ATTR_ORDERLESS | ATTR_ONEIDENTITY);
    symtab_get_def("ExtendedGCD")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("ChineseRemainder")->attributes |= ATTR_PROTECTED;
    symtab_get_def("PowerMod")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_get_def("PrimitiveRoot")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_get_def("PrimitiveRootList")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_get_def("MultiplicativeOrder")->attributes |= ATTR_PROTECTED;
    symtab_get_def("JacobiSymbol")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("KroneckerSymbol")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    /* Not Listable, as in the reference: a list draws ModularInverse::minv. */
    symtab_get_def("ModularInverse")->attributes |= ATTR_PROTECTED;
    symtab_get_def("Factorial")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Factorial2")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("FactorialPower")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_set_docstring("FactorialPower",
        "FactorialPower[n, k]\n\tThe falling factorial n (n - 1) (n - 2) ... (n - k + 1).\n\tFor non-negative integer k, expands to a product of k linear factors;\n\tequivalent to n! / (n - k)! when both are non-negative integers.\n\tFor a negative integer k and numeric n, 1/((n + 1) ... (n + |k|)).\n\tFor a non-integer numeric k (under N), Gamma[n+1]/Gamma[n-k+1].\nFactorialPower[x, n, h]\n\tThe falling factorial with step h, x (x - h) ... (x - (n - 1) h);\n\th^n Gamma[x/h + 1]/Gamma[x/h - n + 1] for a non-integer n.\n\tEvaluated for numeric x and h; symbolic arguments stay unevaluated.");
    symtab_get_def("Binomial")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Multinomial")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE | ATTR_ORDERLESS);
    symtab_set_docstring("Multinomial",
        "Multinomial[n1, n2, ...]\n\tThe multinomial coefficient (n1 + n2 + ...)! / (n1! n2! ...).\n\tTwo arguments give Binomial[n1 + n2, n2]; more give the product of\n\tbinomials over the partial sums when at most one argument is\n\tsymbolic. Exact zeros drop out; Multinomial[] and Multinomial[n] are 1.");
    symtab_get_def("Divisible")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("CoprimeQ")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE | ATTR_ORDERLESS);
    symtab_get_def("Divisors")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("DivisorSigma")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE | ATTR_NHOLDALL);
    symtab_get_def("MoebiusMu")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("LiouvilleLambda")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("PrimeOmega")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("PrimeNu")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("Prime")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    symtab_get_def("PrimePi")->attributes |= (ATTR_PROTECTED | ATTR_LISTABLE);
    mangoldtlambda_init();
    combinatorial_init();
    cyclotomic_init();
}
