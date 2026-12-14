#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include <string.h>
#include <stdlib.h>
#include "print.h"

void run_test(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* res_str = expr_to_string_fullform(res);
    if (strcmp(res_str, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, res_str);
        ASSERT_STR_EQ(res_str, expected);
    }
    free(res_str);
    expr_free(e);
    expr_free(res);
}

void test_block() {
    Expr* te = parse_expression("x = 1");
    Expr* tr = evaluate(te);
    expr_free(te); expr_free(tr);
    
    Expr* e1 = parse_expression("Block[{x = 2}, x + 1]");
    Expr* res1 = evaluate(e1);
    ASSERT(res1->type == EXPR_INTEGER);
    ASSERT(res1->data.integer == 3);
    
    Expr* e2 = parse_expression("x");
    Expr* res2 = evaluate(e2);
    ASSERT(res2->data.integer == 1);
    
    expr_free(e1); expr_free(res1); 
    expr_free(e2); expr_free(res2);
}

void test_module() {
    Expr* te = parse_expression("x = 1");
    Expr* tr = evaluate(te);
    expr_free(te); expr_free(tr);

    // Module should rename local x and not affect global x
    Expr* e1 = parse_expression("Module[{x = 10}, x + 5]");
    Expr* res1 = evaluate(e1);
    ASSERT(res1->data.integer == 15);
    
    Expr* e2 = parse_expression("x");
    Expr* res2 = evaluate(e2);
    ASSERT(res2->data.integer == 1);
    
    expr_free(e1); expr_free(res1);
    expr_free(e2); expr_free(res2);
}

void test_with() {
    Expr* te = parse_expression("x = 1");
    Expr* tr = evaluate(te);
    expr_free(te); expr_free(tr);

    Expr* e1 = parse_expression("With[{x = 100}, x / 2]");
    Expr* res1 = evaluate(e1);
    ASSERT(res1->data.integer == 50);
    
    Expr* e2 = parse_expression("x");
    Expr* res2 = evaluate(e2);
    ASSERT(res2->data.integer == 1);
    
    expr_free(e1); expr_free(res1);
    expr_free(e2); expr_free(res2);
}

void test_powermod() {
    run_test("PowerMod[2, 10, 3]", "1");
    run_test("PowerMod[3, 2, 7]", "2");
    run_test("PowerMod[3, -2, 7]", "4");
    run_test("PowerMod[2, {10, 11, 12, 13, 14}, 5]", "List[4, 3, 1, 2, 4]");
    run_test("PowerMod[3, -1, 7]", "5");
    run_test("PowerMod[3, -1, 6]", "PowerMod[3, -1, 6]"); // no inverse
}

/* Integer-exponent identities and edge cases that should hold for any modulus
 * and don't depend on a hard-coded reference value. */
void test_powermod_identities() {
    run_test("PowerMod[5, 0, 7]", "1");                 // a^0 = 1 (mod m)
    run_test("PowerMod[5, 0, 1]", "0");                 // mod 1 everything is 0
    run_test("PowerMod[7, 1, 11]", "7");                // a^1 = a (mod m)
    run_test("PowerMod[0, 5, 7]", "0");                 // 0^positive = 0
    run_test("PowerMod[123, 1, 100]", "23");            // reduction without power
    run_test("PowerMod[-5, 2, 7]", "4");                // negative base reduces correctly
    run_test("PowerMod[5, 2, -7]", "PowerMod[5, 2, -7]");  // a negative modulus stays unevaluated
    /* The modulus 0 case has no sensible value; PowerMod stays unevaluated. */
    run_test("PowerMod[3, 2, 0]", "PowerMod[3, 2, 0]");
    /* Modular inverse path. */
    run_test("PowerMod[2, -1, 7]", "4");                // 2*4 = 8 ≡ 1 (mod 7)
    run_test("PowerMod[1, -1, 10]", "1");
    run_test("PowerMod[3, -1, 6]", "PowerMod[3, -1, 6]"); // gcd(3,6)=3, no inverse
}

/* Bignum integer-exponent inputs: a, b, m may each be far beyond int64.
 * Reference values were precomputed from the same algorithm in Mathematica /
 * Python's pow().  These exercise GMP's mpz_powm fast path. */
void test_powermod_bignum() {
    /* Bignum modulus, bignum base, bignum exponent — Fermat: a^(p-1) ≡ 1 */
    run_test("PowerMod[2, 10^18 + 8, 10^18 + 9]", "1");
    run_test("PowerMod[3, 10^18 + 8, 10^18 + 9]", "1");
    /* Bignum base mod bignum prime. */
    run_test("PowerMod[10^100, 2, 10^30 + 7]",
             "11764900000000000000000000");
    /* Very large modulus, moderate exponent. */
    run_test("PowerMod[2, 1000, 10^50 + 1]",
             "20435445070522076575670377779817606475351265541240");
    /* Bignum exponent with int64-fitting modulus — bignum exponent path. */
    run_test("PowerMod[2, 10^9, 10^18 + 9]", "904186674203936980");
    /* Mersenne-prime exponent of 2 — classical result mod the prime. */
    run_test("PowerMod[2, 2^31 - 1, 2^31 - 1]", "2");
    /* Bignum modular inverse: 12345678901234567890 mod (10^30 + 7). */
    run_test("PowerMod[12345678901234567890, -1, 10^30 + 7]",
             "973526894364094738699762122176");
    /* Negative bignum exponent (computes inverse, then powers it). */
    run_test("PowerMod[2, -10^9, 10^18 + 9]", "728548850360544027");
    /* Round-trip identity: PowerMod[PowerMod[a,b,m], 1, m] == a^b mod m. */
    run_test("PowerMod[PowerMod[7, 1234, 10^20 + 39], 1, 10^20 + 39]",
             "10656971757803551315");
}

/* Modular-root case (rational exponent p/q): PowerMod[a, p/q, m] returns an
 * x with x^q ≡ a^p (mod m) when one exists; otherwise stays unevaluated. */
void test_powermod_modular_root() {
    /* The bug from the original report. */
    run_test("PowerMod[3, 1/2, 2]", "1");

    /* Square roots mod small primes. */
    run_test("PowerMod[4, 1/2, 7]", "2");                   // 2^2 = 4
    run_test("PowerMod[2, 1/2, 7]", "3");                   // 3^2 ≡ 2 (mod 7)
    run_test("PowerMod[1, 1/2, 7]", "1");
    run_test("PowerMod[0, 1/2, 7]", "0");
    /* No square root: 3 is a QNR mod 7. */
    run_test("PowerMod[3, 1/2, 7]", "PowerMod[3, Rational[1, 2], 7]");

    /* Cube roots — coprime-exponent closed form (gcd(3, p-1) = 1). */
    run_test("PowerMod[2, 1/3, 5]", "3");                   // 3^3 = 27 ≡ 2 (mod 5)
    run_test("PowerMod[2, 1/3, 31]", "4");                  // 4^3 = 64 ≡ 2 (mod 31)
    /* Higher roots. */
    run_test("PowerMod[16, 1/4, 17]", "2");                 // 2^4 = 16 (mod 17)

    /* Composite modulus, square root via CRT. */
    run_test("PowerMod[100, 1/2, 17 * 19 * 23]", "10");     // 10^2 = 100 (mod 7429)
    run_test("PowerMod[4, 1/2, 6]", "2");                   // 2^2 = 4 (mod 6)
    /* 2 has no square root mod 19, so no root mod 17*19 either. */
    run_test("PowerMod[2, 1/2, 17 * 19]", "PowerMod[2, Rational[1, 2], 323]");

    /* Cube root mod a composite. */
    run_test("PowerMod[7, 1/3, 2 * 3 * 5 * 7 * 11]", "1183");

    /* Prime-power modulus (Hensel lift). */
    run_test("PowerMod[16, 1/4, 81]", "2");                 // 2^4 = 16 (mod 3^4)

    /* Tonelli-Shanks branch with p ≡ 1 (mod 4): 1000000007 ≡ 3 (mod 4) so
     * the p ≡ 3 (mod 4) shortcut is used; 4 has root 2 (and p-2). */
    run_test("PowerMod[4, 1/2, 1000000007]", "2");
    run_test("PowerMod[9, 1/2, 1000000007]", "3");

    /* Bignum modulus: square root mod a large prime via Tonelli-Shanks. */
    run_test("PowerMod[123, 1/2, 2^31 - 1]", "681925776");
    /* sqrt(2) mod (10^18 + 9): result was verified by squaring back. */
    run_test("PowerMod[2, 1/2, 10^18 + 9]", "742174169206529574");

    /* Rational exponent p/q with p != 1. */
    run_test("PowerMod[2, 3/2, 7]", "1");                   // sqrt(2^3=8 ≡ 1) = 1
    run_test("PowerMod[3, 2/3, 11]", "4");                  // cbrt(9) ≡ 4 (mod 11)

    /* Negative numerator: -1/2 means modular inverse, then square root. */
    run_test("PowerMod[4, -1/2, 11]", "5");                 // sqrt(4^-1 = 3) = 5

    /* Symbolic base or modulus: unevaluated. */
    run_test("PowerMod[a, 1/2, 5]", "PowerMod[a, Rational[1, 2], 5]");
    run_test("PowerMod[2, 1/2, m]", "PowerMod[2, Rational[1, 2], m]");

    /* m = 0 with rational exponent: unevaluated. */
    run_test("PowerMod[2, 1/2, 0]", "PowerMod[2, Rational[1, 2], 0]");

    /* Verification: PowerMod[PowerMod[a, 1/2, p], 2, p] == a (mod p). */
    run_test("PowerMod[PowerMod[2, 1/2, 7] ^ 2, 1, 7]", "2");
}

/* Listable threading: PowerMod has the Listable attribute, so list args
 * thread element-wise. */
void test_powermod_listable() {
    run_test("PowerMod[2, {1, 2, 3, 4}, 7]",
             "List[2, 4, 1, 2]");
    run_test("PowerMod[{2, 3, 5}, 2, 7]",
             "List[4, 2, 4]");
    run_test("PowerMod[2, 1, {3, 5, 7}]",
             "List[2, 2, 2]");
    /* Mixed integer / rational exponent in a list. */
    run_test("PowerMod[{4, 9, 16}, 1/2, 17]",
             "List[2, 3, 4]");
}

/* A Slot-form pure function -- Function[body], the internal form of
 * `(... ) &` -- has no parameter list: its single argument IS the body.
 * Scoping substitution used to treat argument 0 of every Function as a
 * binding spec and copy it verbatim, so enclosing locals stayed free
 * inside `&` bodies. `Module[{c = 0}, Scan[(c = c + 1) &, Range[4]]; c]`
 * then incremented the *global* c -- self-referentially, blowing
 * $RecursionLimit -- and returned the untouched local 0 instead of 4. */
void test_slot_function_scoping() {
    /* The reported bug, and the same shape through Map. */
    run_test("Module[{c = 0}, Scan[(c = c + 1) &, Range[4]]; c]", "4");
    run_test("Module[{c = 0}, Map[(c = c + 1) &, Range[4]]; c]", "4");
    /* Slots and locals coexist in one body. */
    run_test("Module[{c = 0}, Scan[(c = c + #) &, Range[4]]; c]", "10");
    run_test("Module[{a = 2}, Map[(a #) &, {1, 2, 3}]]", "List[2, 4, 6]");

    /* The local must be renamed inside the held body, not left free. */
    run_test("Module[{c = 0}, Map[(c + 1) &, {10}]]", "List[1]");
    /* With and Block substitute the value in the same position. */
    run_test("With[{c = 7}, ((c + 1) &)[0]]", "8");
    run_test("Block[{c = 7}, ((c + 1) &)[0]]", "8");

    /* Nest / Fold drive the same body repeatedly. */
    run_test("Module[{c = 0}, Nest[(c = c + 1; # + 1) &, 0, 3]; c]", "3");
    run_test("Module[{s = 0}, Fold[(s = s + #2; #1 + #2) &, 0, {1, 2, 3}]; s]", "6");

    /* Function[params, body] is unaffected: arg 0 really is the parameter
     * spec there, and both the List and bare-symbol forms bind (and so
     * shadow an enclosing local of the same name). */
    run_test("Module[{c = 0}, Scan[Function[Null, c = c + 1], Range[4]]; c]", "4");
    run_test("Module[{c = 0}, Function[{}, c = c + 1][]; c]", "1");
    run_test("Module[{x = 5}, Function[{x}, x + 1][10]]", "11");
    run_test("Module[{x = 5}, Function[x, x + 1][10]]", "11");
}

/* Module locals are Temporary: removed once nothing refers to them, as in the
 * reference.  They used to stay for the session (+548 bytes and a symbol per
 * local per call; +111,005 symbols after one issue #112 trace).  A local that
 * escapes -- into a closure, a rule, an UpValue, a held or returned value --
 * must survive, and is reclaimed once that reference is gone. */
void test_module_locals_reclaimed() {
    run_test("rcn0 = 0; rck = 0; rkeep = 0; Null", "Null");
    run_test("rcn0 = Length[Names[\"*\"]]; Null", "Null");
    run_test("Do[Module[{a = rck, b}, a + 1], {rck, 1000}]", "Null");
    run_test("Length[Names[\"*\"]] - rcn0", "0");
    /* escaped, then dropped: reclaimed when the statement ends */
    run_test("Do[Module[{a}, a], {rck, 1000}]", "Null");
    run_test("Length[Names[\"*\"]] - rcn0", "0");
    /* held: kept while referenced, reclaimed after */
    run_test("rkeep = Table[Module[{a}, a], {3}]; Length[rkeep]", "3");
    run_test("Length[Names[\"*\"]] - rcn0", "3");
    run_test("rkeep = 0", "0");       /* reclaimed when this statement ends */
    run_test("Length[Names[\"*\"]] - rcn0", "0");
    /* escaped and dropped INSIDE one long evaluation: swept as the queue fills
     * (it used to grow to all 40000 until the statement ended).  Count only
     * Module locals (name$N): the statement also defines globals. */
    run_test("rlocals[] := Length[Select[Names[\"*\"], "
             "StringContainsQ[#, \"$\"] && !StringStartsQ[#, \"$\"] &]]; Null", "Null");
    run_test("rcl0 = rlocals[]; Null", "Null");
    run_test("(Do[rkeep = Module[{a, b = rck}, a + b], {rck, 20000}]; rlocals[] - rcl0 < 10000)",
             "True");
    run_test("rkeep = 0", "0");
    run_test("rlocals[] - rcl0", "0");
    /* a Compile parameter named only in the argspec stays alive with the
     * CompiledFunction (its name is printed and bound by the fallback) */
    run_test("rkeep = Module[{x}, Compile[{{x, _Real}}, 2.0]]; "
             "Do[Module[{w}, w], {rck, 2000}]", "Null");
    run_test("rlocals[] - rcl0", "1");
    run_test("{rkeep[3.], StringTake[ToString[rkeep, InputForm], 20]}",
             "List[2.0, \"CompiledFunction[{x$\"]");
    run_test("rkeep = 0", "0");
    run_test("rlocals[] - rcl0", "0");

    /* escapes that must keep working */
    run_test("rcnt = Module[{c = 0}, Function[c++]]; {rcnt[], rcnt[], rcnt[]}", "List[0, 1, 2]");
    run_test("Module[{x}, rgx[y_] := x + y; x = 5]; rgx[1]", "6");
    run_test("Module[{x}, x /: rhx[x] := 77; rhx[x]]", "77");
    run_test("rmk[] := Module[{f}, f[x_] := x^3; f]; rff = rmk[]; rff[2]", "8");
    run_test("Module[{a, b}, a = {b}; b = 2; a]", "List[2]");
    run_test("Module[{t}, ClearAttributes[t, Temporary]; rkept = t; t = 9]; rkept", "9");
    run_test("rfib[n_] := Module[{a = n}, If[a < 2, a, rfib[a - 1] + rfib[a - 2]]]; rfib[15]", "610");
    run_test("Clear[rlocals, rcl0, rcn0, rck, rkeep, rcnt, rgx, rhx, rmk, rff, rkept, rfib]", "Null");
}

/* Table / Do / Sum / Product scope their iterator dynamically (like Block), so a
 * rule substitutes an argument that mentions the iterator into the body as is,
 * and the iterator then binds it; an enclosing With neither renames nor shadows
 * it.  Every expected value here is the reference's. */
void test_iterator_heads_not_lexical() {
    run_test("itg[f_] := Sum[f, {k, 1, 3}]; itg[1/k]", "Rational[11, 6]");
    run_test("ith[f_] := Table[f, {k, 1, 3}]; ith[k^2]", "List[1, 4, 9]");
    run_test("itl[f_] := Sum[f, {k, 1, 3}]; itl[k]", "6");
    run_test("itp[f_] := Product[f, {k, 1, 3}]; itp[k]", "6");
    run_test("itd[v_] := Module[{s = 0}, Do[s += v, {k, 2}]; s]; itd[k]", "3");
    run_test("it2[f_] := Table[f, {k, 1, 3}, {j, 1, 2}]; it2[k + j]",
             "List[List[2, 3], List[3, 4], List[4, 5]]");
    run_test("it3[f_] := Table[f, {k, {a, b}}]; it3[k]", "List[a, b]");
    run_test("it4[f_, n_] := Sum[f, {k, 1, n}]; it4[k^2, 3]", "14");
    run_test("ReplaceAll[itq[1/k], itq[f_] :> Sum[f, {k, 1, 3}]]", "Rational[11, 6]");
    run_test("itf[x_] := Hold[Table[x, {k, 3}]]; itf[k]", "Hold[Table[k, List[k, 3]]]");
    run_test("Quiet[With[{k = 2}, Hold[Table[k, {k, 3}]]]]", "Hold[Table[2, List[2, 3]]]");
    run_test("Quiet[Function[k, Hold[Table[k, {k, 3}]]][7]]", "Hold[Table[7, List[7, 3]]]");
    /* still lexical: Module renames, With and Function substitute */
    run_test("itm[f_] := Module[{k}, Sum[f, {k, 1, 3}]]; itm[k]", "Times[3, k]");
    run_test("With[{f = 1/k}, Sum[f, {k, 1, 3}]]", "Rational[11, 6]");
    run_test("With[{n = 3}, Table[itx, {n}]]", "List[itx, itx, itx]");
    run_test("Clear[itg, ith, itl, itp, itd, it2, it3, it4, itf, itm]", "Null");
}

/* Internal`InheritedBlock (issue #127): like Block, but the locals keep their
 * definitions inside; reference values. */
static void test_inherited_block(void) {
    assert_eval_eq("ibx = 1; Internal`InheritedBlock[{ibx}, ibx = ibx + 1; ibx]", "2", 0);
    assert_eval_eq("ibx", "1", 0);
    assert_eval_eq("ibf[1] = 1; Internal`InheritedBlock[{ibf}, ibf[2] = 2; DownValues[ibf]]",
                   "{HoldPattern[ibf[1]] :> 1, HoldPattern[ibf[2]] :> 2}", 0);
    assert_eval_eq("DownValues[ibf]", "{HoldPattern[ibf[1]] :> 1}", 0);
    assert_eval_eq("ibg[1] = 1; Attributes[ibg] = {Listable}; "
                   "Internal`InheritedBlock[{ibg}, Attributes[ibg]]", "{Listable}", 0);
    assert_eval_eq("Internal`InheritedBlock[{iby = 3}, iby]", "3", 0);
    assert_eval_eq("Internal`InheritedBlock[{Plus}, Unprotect[Plus]; Plus[ibz_, ibz_] := 7; a + a]", "7", 0);
    assert_eval_eq("a + a", "2 a", 0);
    assert_eval_eq("Internal`InheritedBlock[{Sin}, Sin[0]]", "0", 0);
    assert_eval_eq("Attributes[Internal`InheritedBlock]", "{HoldAll, Protected}", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_block);
    TEST(test_module);
    TEST(test_with);
    TEST(test_slot_function_scoping);
    TEST(test_iterator_heads_not_lexical);
    TEST(test_module_locals_reclaimed);
    TEST(test_powermod);
    TEST(test_powermod_identities);
    TEST(test_powermod_bignum);
    TEST(test_powermod_modular_root);
    TEST(test_powermod_listable);
    TEST(test_inherited_block);

    printf("All modular tests passed!\n");
    return 0;
}
