# ExtendedGCD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ExtendedGCD[n1, n2, ...]`**

gives the extended GCD {g, {r1, r2, ...}}: g == GCD\[n1, n2, ...\] and g == r1 n1 + r2 n2 + ... (Bezout's identity; it yields modular inverses). Integers: the cofactors are GMP's minimal ones, |r1| \< |n2|/(2 g), folded pairwise. Gaussian integers: a nearest-rounding Euclid in Z\[i\] with g first-quadrant normalised -- ExtendedGCD\[3 + I, 2\] is {1 + I, {-I, 2 I}}; the cofactors are always a valid Bezout pair. A non-integer exact argument draws ExtendedGCD::egcd, an inexact one ExtendedGCD::exact. Listable.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Worked examples (2)

```mathematica
In[1]:= ExtendedGCD[3 + I, 2]
Out[1]= {1 + I, {-I, 2*I}}

In[2]:= ExtendedGCD[3, {5, 15}]
Out[2]= {{1, {2, -1}}, {3, {1, 0}}}
```

### Applications (5)

```mathematica
In[3]:= ExtendedGCD[12, 18]
Out[3]= {6, {-1, 1}}

In[4]:= ExtendedGCD[15, 25, 35]
Out[4]= {5, {2, -1, 0}}

In[5]:= ExtendedGCD[17, 100]
Out[5]= {1, {-47, 8}}

In[6]:= PowerMod[17, -1, 100]
Out[6]= 53

In[7]:= ExtendedGCD[2^64, 3^40]
Out[7]= {1, {3997565229372176830, -6065478849745282079}}
```

## Implementation notes

**Algorithm.** `builtin_extendedgcd` computes a multi-argument Bézout identity, returning `{g, {r1, ..., rN}}` with `g = GCD[n1, ...]` and `g = sum r_i n_i`. It folds GMP's `mpz_gcdext` pairwise: at each step `gcd(running_g, a_i) = s*running_g + t*a_i`, every previously accumulated cofactor is scaled by `s` and the new cofactor `t` is appended. `running_g` starts at `0`, so the first step yields `|a0|` with cofactor `sign(a0)`, and GMP normalises `g` non-negative throughout — matching the conventional sign. `ExtendedGCD[]` is `{0, {}}`.

**Data structures.** A heap array of `count` `mpz_t` cofactor accumulators plus scalar `mpz_t` registers for `gcdext`; results pass through `expr_bigint_normalize`. Integer-only — machine ints auto-promote via `expr_to_mpz`. Inexact (Real/MPFR) arguments emit `ExtendedGCD::exact`; exact-but-non-integer rationals emit `ExtendedGCD::egcd`; both return `NULL`.

**Complexity / limits.** Dominated by the `gcdext` chain, `O(N · M(d) log d)` for `d`-digit inputs (`M` = GMP's multiplication cost).

- Integers: both machine integers and GMP bigints are accepted, and cofactors demote back to machine integers when they fit. Two machine integers skip GMP entirely, and the int64 path reproduces `mpz_gcdext`'s unique cofactors exactly (checked against the GMP fold on 500 random 10¹⁵-sized pairs).
- **Gaussian integers** (any non-real Gaussian argument): a Euclidean algorithm in `Z[i]` that starts from the operand of larger norm and rounds each quotient component to the nearest integer, ties to even (the reference's `Round`). `g` is first-quadrant normalised. `ExtendedGCD[3 + I, 2]` → `{1 + I, {-I, 2 I}}`.
  - **Deliberate difference:** the cofactors match the reference's on 99% of random pairs (397 of 400 in one sample, 399 of 400 in another). The rest are different, equally valid Bézout pairs.
  - A non-integer Gaussian rational draws `ExtendedGCD::egcd`.
- Computed by folding GMP's `mpz_gcdext` pairwise: `gcd(running_g, n_i) = s·running_g + t·n_i`, scaling the accumulated cofactors by `s` and appending `t` each step. The running gcd stays non-negative, so `g` is exactly `GCD` and the sign convention is the conventional one.
- Threads element-wise over lists, e.g. `ExtendedGCD[3, {5, 15}]` → `{{1, {2, -1}}, {3, {1, 0}}}`.
- Edge cases: `ExtendedGCD[]` → `{0, {}}`; `ExtendedGCD[n]` → `{|n|, {±1}}`; zeros and negatives handled (`g` non-negative).
- Diagnostics: an inexact (Real) argument emits `ExtendedGCD::exact`; an exact non-integer (Rational) argument emits `ExtendedGCD::egcd`; symbolic arguments leave the call unevaluated silently.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/), [OneIdentity](../../expression-information/OneIdentity/), [Round](../../arithmetic/Round/), [GCD](../../number-theory/GCD/)

- D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed., Addison-Wesley, 1997 — the extended Euclidean algorithm and Bézout's identity (§4.5.2).
- H. Cohen, *A Course in Computational Algebraic Number Theory*, Springer, 1993 — extended GCD and modular inversion.
- D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed. (Addison-Wesley, 1997), §4.5.2.
- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_divisibility_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_divisibility_review.c)
- Tests: [`tests/test_extended_gcd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extended_gcd.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)

## Notes & additional examples

### Bézout's identity

`ExtendedGCD[a, b]` returns `{g, {s, t}}` with `s a + t b = g = GCD[a, b]` — a *Bézout
certificate*. The coefficients `s, t` are exactly what invert one integer modulo another
(`s` is `a`'s inverse mod `b` when `g = 1`), which is why the extended Euclidean algorithm
sits underneath `PowerMod[a, -1, m]` and the Chinese Remainder Theorem.

### Notes

`ExtendedGCD[n1, ...]` returns `{g, {r1, r2, ...}}` where `g == GCD[n1, ...]` and `g == r1 n1 + r2 n2 + ...`. For Out[1], `6 == (-1)(12) + (1)(18)`; the multi-argument form folds `mpz_gcdext` pairwise. The Bezout coefficient gives the modular inverse: since `17 (-47) == 1 (mod 100)` and `-47 == 53 (mod 100)`, it matches `PowerMod[17, -1, 100]`. BigInt inputs such as `2^64` and `3^40` are handled exactly.
