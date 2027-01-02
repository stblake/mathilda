# PowerMod

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PowerMod[a, b, m]`**

gives a^b mod m, by square-and-multiply.

**`PowerMod[a, -1, m]`**

the modular inverse of a (PowerMod::ninv when gcd(a, m) != 1).

**`PowerMod[a, 1/r, m]`**

a modular r-th root of a (PowerMod::root when none exists). a and m may be Gaussian integers (integer b), reduced with Mod's nearest quotient. A zero modulus draws PowerMod::divz, an inexact or ill-typed argument PowerMod::pmod; a negative integer modulus stays unevaluated. Listable.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= PowerMod[2, 10, 3]
Out[1]= 1

In[2]:= PowerMod[3, -2, 7]
Out[2]= 4

In[3]:= PowerMod[3, 1/2, 2]
Out[3]= 1

In[4]:= PowerMod[2, {10, 11, 12, 13, 14}, 5]
Out[4]= {4, 3, 1, 2, 4}

In[5]:= PowerMod[100, 1/2, 17 * 19 * 23]
Out[5]= 10

In[6]:= PowerMod[2, 1/2, 10^18 + 9]
Out[6]= 742174169206529574
```

### Worked examples (2)

```mathematica
In[7]:= PowerMod[1 + I, 3, 5]
Out[7]= -2 + 2*I

In[8]:= PowerMod[2, 10, 2 + I]
Out[8]= -1
```

### Applications (6)

```mathematica
In[9]:= PowerMod[3, 1000000, 7]
Out[9]= 4

In[10]:= PowerMod[2, 100, 101]
Out[10]= 1

In[11]:= PowerMod[7, -1, 11]
Out[11]= 8

In[12]:= PowerMod[2, -1, 4]
Out[12]= PowerMod[2, -1, 4]

In[13]:= PowerMod[2, 1/2, 7]
Out[13]= 3

In[14]:= PowerMod[17, -1, 10^9 + 7]
Out[14]= 352941179
```

## Options & behaviour

> **Packed arrays.** `PowerMod[list, e, m]` over an `int64` buffer is
> square-and-multiply on the machine words, with no GMP allocation per
> element. Taken for a non-negative `e` and a modulus small enough that the
> squaring step cannot overflow; a negative exponent is a modular inverse,
> which exists only for some elements, and takes the ordinary path.

## Implementation notes

**Algorithm.** `builtin_powermod` computes `PowerMod[a, b, m]` on integer-like `a`, `m` (any sign on `m`; reduced to `|m|`). Two cases.

*Integer/BigInt exponent (GMP fast path).* For `b ≥ 0`, `mpz_powm(r, a, b, m)`. For `b < 0`, it first inverts `a` modulo `m` with `mpz_invert` (returning NULL/unevaluated if no inverse exists, i.e. `gcd(a,m) ≠ 1`), then raises the inverse to `-b`.

*Rational exponent `p/q` (modular root).* This asks for `x` with `x^q ≡ a^p (mod m)`. It first forms `c = a^p mod m` (inverting `a` when `p < 0`), then calls `modular_root(root, c, q, m)`, since GMP has no primitive modular r-th root. `modular_root` (1) brute-forces for tiny moduli (`m ≤ 1000000`, `modroot_brute`); (2) otherwise factors `m` via `internal_factorinteger`, (3) for each prime power `p^e` solves `x_0^r ≡ c (mod p)` — Tonelli-Shanks when `r = 2` (`tonelli_shanks`, with the `p ≡ 3 mod 4` shortcut), the closed form `x = c^(r^{-1} mod p-1)` when `gcd(r, p-1) = 1`, or brute force for small primes — then Hensel-lifts `x_0` to `mod p^e`, and (4) combines the per-prime-power roots by CRT. Any unsupported/no-solution case returns 0, leaving the surface `PowerMod[...]` echoed back unevaluated.

**Data structures.** All-`mpz_t` GMP integers throughout; results normalised back to `EXPR_INTEGER`/`EXPR_BIGINT` via `expr_bigint_normalize`.

**Complexity / limits.** Integer case is GMP's modular exponentiation, `O(log b)` modular multiplies. The modular-root case is bounded by `FactorInteger` on `m` plus Tonelli-Shanks (`O(log^2 p)` per prime) and Hensel lifting; the brute-force fast path is capped at `m ≤ 10^6`.

- `Protected`, `Listable`.
- Evaluates much more efficiently than `Mod[a^b, m]`.
- Integer-exponent path uses GMP `mpz_powm` / `mpz_invert`; `a`, `b`, `m`
  may all be arbitrary-precision bignums.
- Rational-exponent path `PowerMod[a, p/q, m]` solves the modular `q`-th
  root of `a^p` completely: per prime power `p^e` of `m`, the `p`-part of
  `a^p` is split off (a root needs `q` to divide its valuation), and the unit
  root is taken in the cyclic unit group (for `p = 2`, `{±1} x <5>`) by
  reducing `q` to `gcd(q, N)` and taking one Adleman–Manders–Miller step per
  prime factor; the roots are combined by CRT and the result is checked by
  raising it back. A modulus up to 10^6 answers with its smallest root.
  `PowerMod::root` is issued only when no root exists (it was issued for the
  solvable `PowerMod[9, 1/2, 2^21]`, `PowerMod[1009^2, 1/2, 1009^3]` and
  `PowerMod[1, 1/3, 1000003]`; PowerMod#1–#3); a root degree with a prime
  factor above 2^20 that needs a discrete log leaves the call unevaluated
  without a message.
- Messages, as in the reference (each leaves the call unevaluated):
  - `PowerMod::ninv` when the base is not invertible;
  - `PowerMod::root` when no modular root exists;
  - `PowerMod::divz` for a zero modulus;
  - `PowerMod::pmod` for an inexact argument, a non-integer base or modulus, or a non-rational exponent;
  - `PowerMod::argr` / `::argrx` for a wrong argument count.
- **A negative integer modulus** stays unevaluated, as in the reference. It used to be read as `|m|`. The packed path declines it, and `Compile` already bailed.
- **Gaussian integers** (integer exponent): a Gaussian base and/or modulus is reduced with `Mod`'s nearest quotient after every product (`gi_powmod`): `PowerMod[1 + I, 3, 5]` → `-2 + 2 I`, `PowerMod[2, 10, 2 + I]` → `-1`.
  - This agrees with the reference on 399 of 400 random cases. The remaining one is a rounding tie in the final reduction, with an equally valid representative.
  - A machine route covers modulus components below 2¹⁶.
  - **Deliberate difference:** the reference leaves a few invertible Gaussian bases unevaluated under a negative exponent; Mathilda answers them.
- Machine fast path: a machine base, a non-negative exponent and a modulus below 2³² square-and-multiply in `uint64`. The `Do`-loop of 10^5 calls went from 0.050 s to 0.022 s (the reference 0.034 s).
- `Compile`: the scalar form lowers to `OP_POWMOD_I`, and the array form `PowerMod[v, e, m]` delegates to `ndint_powermod` through `A_NDFN`. That takes it out of the coverage BASELINE.
- Allows threading over lists natively.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Compile](../../control-flow/Compile/), [Mod](../../arithmetic/Mod/), [Do](../../control-flow/Do/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on modular exponentiation and modular inverses.
- von zur Gathen & Gerhard, "Modern Computer Algebra", on the extended Euclidean algorithm.
- A. Tonelli, "Bemerkung über die Auflösung quadratischer Congruenzen", Göttinger Nachrichten, 1891; D. Shanks, "Five number-theoretic algorithms", 1973.
- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_bigint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bigint.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

`PowerMod[a, b, m]` computes `a^b mod m` using binary modular exponentiation, so a
huge exponent like `PowerMod[3, 1000000, 7] = 4` is evaluated without forming the
full power. `PowerMod[2, 100, 101] = 1` illustrates Fermat's little theorem, since
`101` is prime and `2^100 ≡ 1 (mod 101)`. A negative exponent computes the modular
inverse via the extended Euclidean algorithm: `PowerMod[7, -1, 11] = 8` because
`7*8 = 56 ≡ 1 (mod 11)`. When the inverse does not exist (the base shares a factor
with the modulus, as with `2` and `4`), the call returns unevaluated rather than
producing a spurious result. A rational exponent `1/r` requests a modular
`r`-th root, and inverses are computed with the extended Euclidean algorithm,
which stays cheap even for cryptographic-size prime moduli.
