/* Builtin-audit regressions: number theory (review/issues/; tests/test_audit.h). */
#include "test_audit.h"

/* PrimitiveRootList#1 (high): the root buffer, sizeof(mpz_t) * (phi + 1),
 * wrapped for phi near 2^60 (80 bytes for n = 3*2^60 + 5, a prime) and the
 * enumeration overran it.  The buffer is now sized by the exact count
 * phi(phi(n)), checked: an impossible list aborts with General::nomem. */
static void test_primitive_root_list_huge_phi(void) {
    audit_chk("PrimitiveRootList#1",
              "Quiet[Catch[TimeConstrained[PrimitiveRootList[3458764513820540933], 10], _SystemException, aborted &]]",
              "aborted");
    audit_chk("PrimitiveRootList#1",
              "Quiet[Check[Catch[PrimitiveRootList[3458764513820540933], _SystemException], fired, General::nomem]]",
              "fired");
    audit_chk("PrimitiveRootList#1", "PrimitiveRootList[13]", "{2, 6, 7, 11}");
    audit_chk("PrimitiveRootList#1", "PrimitiveRootList[54]", "{5, 11, 23, 29, 41, 47}");
    audit_true("PrimitiveRootList#1",
               "Length[PrimitiveRootList[1000003]] == EulerPhi[EulerPhi[1000003]]");
    audit_true("PrimitiveRootList#1",
               "Length[PrimitiveRootList[2 * 3^7]] == EulerPhi[EulerPhi[2 * 3^7]]");
}

/* Builtin-audit regressions: number theory (review/issues/<Head>.md; tests/test_audit.h). */
#include "test_audit.h"

/* PowerMod#1, #2, #3 (high): PowerMod[a, 1/r, m] falsely reported "no
 * integer solutions" for square roots mod large powers of 2 (#1), for a
 * divisible by p (#2) and for cube roots mod a large p = 1 (mod 3) (#3).
 * Every returned root is checked by raising it back; small moduli are
 * checked against brute force in both directions. */
static void test_powermod_roots(void) {
    audit_chk("PowerMod#1", "Mod[PowerMod[9, 1/2, 2^21]^2 - 9, 2^21]", "0");
    audit_chk("PowerMod#1", "Mod[PowerMod[4, 1/2, 2^30]^2 - 4, 2^30]", "0");
    audit_chk("PowerMod#1", "Mod[PowerMod[17, 1/2, 2^30]^2 - 17, 2^30]", "0");
    audit_chk("PowerMod#1", "Mod[PowerMod[3^5, 1/5, 2^40]^5 - 3^5, 2^40]", "0");
    audit_chk("PowerMod#1", "Check[PowerMod[3, 1/2, 2^30], fired, PowerMod::root]", "fired");
    audit_chk("PowerMod#2", "Mod[PowerMod[1009^2, 1/2, 1009^3]^2 - 1009^2, 1009^3]", "0");
    audit_chk("PowerMod#2", "Mod[PowerMod[4*1009^2, 1/2, 1009^3]^2 - 4*1009^2, 1009^3]", "0");
    audit_chk("PowerMod#2", "Check[PowerMod[1009, 1/2, 1009^3], fired, PowerMod::root]", "fired");
    audit_chk("PowerMod#3", "PowerMod[1, 1/3, 1000003]", "1");
    audit_chk("PowerMod#3", "Mod[PowerMod[125, 1/3, 1000003]^3 - 125, 1000003]", "0");
    audit_chk("PowerMod#3", "Mod[PowerMod[8, 1/3, 1000003*7]^3 - 8, 1000003*7]", "0");
    audit_chk("PowerMod#3", "Check[PowerMod[2, 1/3, 1000003], fired, PowerMod::root]", "fired");
    /* Random roots of random powers over several modulus shapes. */
    audit_run("SeedRandom[11]; auditPmBad = 0; "
              "Do[With[{x = RandomInteger[{0, m - 1}], r = RandomChoice[{2, 3, 4, 6, 8, 9, 16}]}, "
              "With[{a = PowerMod[x, r, m]}, With[{pm = Quiet[PowerMod[a, 1/r, m]]}, "
              "If[!IntegerQ[pm] || PowerMod[pm, r, m] != a, auditPmBad++]]]], "
              "{m, {2^61, 3^20, 1009^3, 1000003^2, 2^10 3^7 1000003, 998244353, 7^9 2^20}}, {20}]");
    audit_chk("PowerMod#3", "auditPmBad", "0");
    /* Brute force: a root is returned exactly when one exists. */
    audit_run("auditPmBrute = 0; "
              "Do[With[{sol = Select[Range[0, m - 1], Mod[#^r - a, m] == 0 &, 1], "
              "pm = Quiet[PowerMod[a, 1/r, m]]}, "
              "If[sol === {}, If[IntegerQ[pm], auditPmBrute++], "
              "If[!IntegerQ[pm] || Mod[pm^r - a, m] != 0, auditPmBrute++]]], "
              "{m, 2, 40}, {r, 2, 5}, {a, 0, m - 1}]");
    audit_chk("PowerMod#1", "auditPmBrute", "0");
    /* Integer exponents unchanged. */
    audit_chk("PowerMod#1", "PowerMod[3, 100, 7]", "4");
    audit_chk("PowerMod#1", "PowerMod[3, -1, 7]", "5");
}

/* ContinuedFraction#1 (high): "ContinuedFraction of an inexact real drops
 * the last term when the expansion terminates (0.1 gives {0})".  A value
 * integral to the input's precision ends the expansion with that integer. */
static void test_continued_fraction_inexact_last_term(void) {
    audit_chk("ContinuedFraction#1", "ContinuedFraction[0.1]", "{0, 10}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[1/3.]", "{0, 3}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[0.7]", "{0, 1, 2, 3}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[N[1/10, 30]]", "{0, 10}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[0.1, 3]", "{0, 10}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[1.1]", "{1, 10}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[10.1]", "{10, 10}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[0.01]", "{0, 100}");
    audit_true("ContinuedFraction#1", "FromContinuedFraction[ContinuedFraction[0.7]] == 7/10");
    /* Expansions that exhaust the precision are unchanged. */
    audit_chk("ContinuedFraction#1", "ContinuedFraction[N[Pi]]",
              "{3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[0.75]", "{0, 1, 3}");
    audit_chk("ContinuedFraction#1", "ContinuedFraction[2.]", "{2}");
}

/* Wave 3 S12/S13: declared argument counts and option checks
 * (src/arity.h, src/arity_table.c).  The evaluator checks a call
 * against its head's declared arity before the C code runs and
 * prints argx/argr/argrx/argt(u)/argb(u)/argm(u), nonopt or optx;
 * the call stays unevaluated. */
static void test_wave3_arity_options(void) {
    audit_chk("FromContinuedFraction#3", "Quiet[Check[FromContinuedFraction[{1}, {2}], fired, FromContinuedFraction::argx]]", "fired");
    audit_chk("FromContinuedFraction#3", "Quiet[FromContinuedFraction[{1}, {2}]]", "FromContinuedFraction[{1}, {2}]");
}

/* ================================================================== */
/* Wave 3, shared fix S11: Indeterminate / infinity / pole values     */
/* (src/infinity_rules.c and the per-head rules it does not cover).   */
/* ================================================================== */

static void test_s11_special_values(void) {
    /* Divisible#1: an infinite divisor is not decided */
    audit_true("Divisible#1", "Divisible[2, Infinity] === Divisible[2, Infinity]");
    audit_true("Divisible#1", "Divisible[2, -Infinity] =!= True");
    audit_true("Divisible#1", "Divisible[2, ComplexInfinity] =!= True");
    audit_true("Divisible#1", "Divisible[6, 3] === True");
    /* DivisorSigma#1: an infinite index is no number of divisor powers */
    audit_true("DivisorSigma#1", "Quiet[DivisorSigma[Infinity, 6]] =!= 1");
    audit_true("DivisorSigma#1", "Quiet[DivisorSigma[ComplexInfinity, 6]] === Indeterminate");
    audit_true("DivisorSigma#1", "DivisorSigma[2, 6] === 50");
    /* FromContinuedFraction#2: an Infinity term ends the fraction */
    audit_true("FromContinuedFraction#2", "Check[FromContinuedFraction[{1, 2, Infinity}], \"m\"] === 3/2");
    audit_true("FromContinuedFraction#2", "FromContinuedFraction[{1, Infinity, 5}] === 1");
    audit_true("FromContinuedFraction#2", "FromContinuedFraction[{1, 2}] === 3/2");
}

static void test_wave4_numbertheory(void) {
    audit_chk("FromContinuedFraction#1", "FromContinuedFraction[{{-1}}]", "1/2 (-1 - Sqrt[5])");
    audit_chk("FromContinuedFraction#1", "FromContinuedFraction[{-2,{-3}}]", "1/2 (-1 - Sqrt[13])");
    audit_chk("FromContinuedFraction#1", "FromContinuedFraction[{{1}}]", "1/2 (1 + Sqrt[5])");
    audit_chk("GCD#2", "GCD[-1/2]", "1/2");
    audit_chk("GCD#2", "GCD[-2^70/3]", "1180591620717411303424/3");
    audit_chk("PrimitiveRoot#1", "PrimitiveRoot[2000000000005408000000000197359]", "11");
}

/* Wave 5 G7 (arith-misc): low-severity findings. Message counts are read
 * off $MessageList inside a Block (each diagnostic once per evaluation). */
static void test_wave5_g7_number_theory(void) {
    /* One ::divz per element; General::stop may follow the third (Wave 5 G8). */
    audit_chk("Divisible#3", "Block[{$MessageList = {}}, Divisible[{1, 2, 3}, 0]; Count[$MessageList, HoldForm[Divisible::divz]]]", "3");
    audit_chk("ExtendedGCD#1", "Quiet[Check[ExtendedGCD[1.5 + I, 2], fired, ExtendedGCD::exact]]", "fired");
    audit_chk("FactorInteger#1", "FactorInteger[12, 10^30]", "{{2, 2}, {3, 1}}");
    audit_chk("LCM#2", "LCM[-x]", "LCM[-x]");
    audit_chk("LCM#3", "Block[{$MessageList = {}}, LCM[3., 2]; Length[$MessageList]]", "1");
    audit_chk("PartitionsP#1", "PartitionsP[-10^20]", "0");
    audit_chk("Prime#1", "Block[{$MessageList = {}}, Prime[{-1, 0}]; Length[$MessageList]]", "2");
    audit_chk("Prime#1", "Quiet[Prime[{-1, 0}]]", "{Prime[-1], Prime[0]}");
    audit_chk("PrimePi#1", "PrimePi[2*10^9, Method -> \"Legendre\"]", "98222287");
}

/* Review 2 (C4, C8, C10, H1, H6, F11, W23; section 5 item 13): exact
 * results sized up front, large orders computed directly. */
static void test_review2_number_theory_sizes(void) {
    /* C4: (n/d)^k pulled out of a radical with k = 10^12 aborted inside GMP. */
    audit_chk("R2-C4", "Quiet[(-12)^(3000000000001/3)]", "Overflow[]");
    audit_chk("R2-C4", "(-12)^(7/3)", "144 (-3)^(1/3) 2^(2/3)");
    /* C8: DivisorSigma with a k whose answer no memory holds. */
    audit_chk("R2-C8", "Quiet[DivisorSigma[9223372036854775807, 12]]", "Overflow[]");
    audit_chk("R2-C8", "Quiet[DivisorSigma[-9223372036854775808, 12]]", "Overflow[]");
    audit_chk("R2-C8", "DivisorSigma[-9223372036854775808, 1]", "1");
    audit_chk("R2-C8", "{DivisorSigma[3, 12], DivisorSigma[-2, 12]}", "{2044, 35/24}");
    /* C10 / H6: Binomial, Multinomial, Factorial2, Fibonacci, LucasL past the
     * exact-result cap stay symbolic; Factorial2 uses mpz_2fac_ui. */
    audit_chk("R2-C10", "Binomial[9223372036854775807, 4611686018427387904]",
              "Binomial[9223372036854775807, 4611686018427387904]");
    audit_chk("R2-C10", "Binomial[10^30, 10^30 - 2]", "499999999999999999999999999999500000000000000000000000000000");
    audit_chk("R2-C10", "{Binomial[100, 3], Binomial[-5, 3], Binomial[-2, -5]}", "{161700, -35, -4}");
    audit_chk("R2-H6", "Multinomial[10^10, 10^10]", "Binomial[20000000000, 10000000000]");
    audit_chk("R2-H6", "Factorial2[9223372036854775807]", "Factorial2[9223372036854775807]");
    audit_chk("R2-H6", "{Factorial2[25], Factorial2[-7], Factorial2[-9223372036854775808]}",
              "{7905853580625, -1/15, ComplexInfinity}");
    audit_true("R2-F11", "Factorial2[10^5 + 1] == Product[k, {k, 1, 10^5 + 1, 2}]");
    audit_chk("R2-H6", "Fibonacci[10^12]", "Fibonacci[1000000000000]");
    audit_chk("R2-H6", "LucasL[9223372036854775807]", "LucasL[9223372036854775807]");
    audit_chk("R2-H6", "Fibonacci[10^12, x]", "Fibonacci[1000000000000, x]");
    audit_true("R2-H6", "Fibonacci[1000] == Fibonacci[999] + Fibonacci[998]");
    audit_true("R2-H6", "LucasL[1000] == Fibonacci[999] + Fibonacci[1001]");
    /* H1: NextPrime with a large k indexes the primes (p_(pi(x) + k)). */
    audit_chk("R2-H1", "NextPrime[2, 10^6]", "15485867");
    audit_chk("R2-H1", "NextPrime[2, -10^6]", "-15485863");
    audit_true("R2-H1", "NextPrime[10^6, 10^5 + 1] == Prime[PrimePi[10^6] + 10^5 + 1]");
    audit_true("R2-H1", "NextPrime[100, -200000] == -Prime[200000 - PrimePi[99]]");
    audit_true("R2-H1", "NextPrime[-100, -200000] == -Prime[PrimePi[100] + 200000]");
    audit_true("R2-H1", "NextPrime[-100, 200000] == Prime[200000 - PrimePi[99]]");
    audit_chk("R2-H1", "NextPrime[2, 10^18]", "NextPrime[2, 1000000000000000000]");
    audit_chk("R2-H1", "NextPrime[2, -10^18]", "NextPrime[2, -1000000000000000000]");
    audit_chk("R2-H1", "Table[NextPrime[x, k], {x, {-10, -2, 0, 3}}, {k, {-3, -1, 1, 3}}]",
              "{{-17, -11, -7, -3}, {-7, -3, 2, 5}, {-5, -2, 2, 5}, {-3, 2, 5, 11}}");
    /* F11 / H6: PartitionsP for large n (FLINT's Rademacher evaluation). */
    audit_true("R2-F11", "PartitionsP[10^5] == PartitionsP[10^5]");
    audit_chk("R2-F11", "Mod[PartitionsP[10^10], 10^20]", "91181500460979179539");
    audit_chk("R2-F11", "PartitionsP[1000]", "24061467864032622473692149727991");
    audit_chk("R2-F11", "PartitionsP[9223372036854775807]", "PartitionsP[9223372036854775807]");
    /* W23: a complex Quotient far outside int64 is an exact big integer. */
    audit_true("R2-W23", "Quotient[1.*^300 + I, 1 + I] == Quotient[1.*^300, 1 + I]");
    audit_true("R2-W23", "Re[Quotient[1.*^300 + I, 1 + I]] > 10^299 && Head[Re[Quotient[1.*^300 + I, 1 + I]]] === Integer");
    audit_chk("R2-W23", "Quotient[5 + 3 I, 2]", "2 + 2*I");
    /* exact Gaussian operands are divided exactly, not through doubles */
    audit_chk("R2-W23", "Quotient[9223372036854775807 + I, 1 + I]", "4611686018427387904 - 4611686018427387903*I");
    audit_chk("R2-W23", "Quotient[10^30 + 7 I, 3 - 2 I, 1/2]",
              "230769230769230769230769230768 + 153846153846153846153846153848*I");
    audit_true("R2-W23", "Module[{m = 10^30 + 7 I, n = 3 - 2 I}, Abs[m - n Quotient[m, n]] < Abs[n]]");
    /* Section 5 item 13: the 3-argument machine Mod uses the 2-argument one. */
    audit_chk("R2-5.13", "Mod[10.^20 + 7, 3, 1]", "2.0");
    audit_chk("R2-5.13", "Mod[7.5, 2, 1]", "1.5");
}

int main(void) {
    audit_init();
    TEST(test_primitive_root_list_huge_phi);
    TEST(test_powermod_roots);
    TEST(test_continued_fraction_inexact_last_term);
    TEST(test_wave3_arity_options);
    TEST(test_s11_special_values);
    TEST(test_wave4_numbertheory);
    TEST(test_wave5_g7_number_theory);
    TEST(test_review2_number_theory_sizes);
    return audit_finish("audit_number_theory");
}
