# PolynomialMod

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PolynomialMod[poly, m]`**

reduces poly modulo m.  If m is an integer, each coefficient of poly is reduced to a canonical residue in {0, ..., m-1}.  If m is a polynomial, multiples of m are subtracted without ever dividing: a step needs the leading coefficient of m to divide the term's coefficient (unlike PolynomialRemainder), so PolynomialMod\[x^3, 2x - 1\] is x^3.

**`PolynomialMod[poly, {m1, m2, ...}]`**

reduces modulo each mi in turn.  Attributes: Protected (not Listable, so a List of moduli is one modulus set); a List, equation or logical combination as poly is threaded over.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= PolynomialMod[3x^2+2x+1,2]
Out[1]= 1 + x^2

In[2]:= PolynomialMod[3x^2+2x+1,x^2+1]
Out[2]= -2 + 2 x

In[3]:= PolynomialMod[35x^3+21x^2 y^2-17x y^3+55z-123,19]
Out[3]= 10 + 16 x^3 + 2 x^2 y^2 + 2 x y^3 + 17 z

In[4]:= PolynomialMod[3x^3+21x^2 y^2-7x y^3+55,{2x^2-7,x y-3, 9}]
Out[4]= 1 + 7 x + x^3 + 4 y^2
```

### Applications (3)

```mathematica
In[5]:= PolynomialMod[7 x^2 + 5 x + 3, 3]
Out[5]= 2 x + x^2

In[6]:= PolynomialMod[x^4, x^2 + 1]
Out[6]= 1

In[7]:= PolynomialMod[x^5 + x^3 + x, x^2 - 2]
Out[7]= 7 x
```

## Implementation notes

**Algorithm.** `builtin_polynomialmod` reduces a polynomial modulo `m`, where `m` may be an
integer (reduce each coefficient mod m, into the symmetric/least-residue range), a polynomial
(polynomial remainder), or a `List` of moduli applied successively. It threads over structural
heads (`List`, `Equal`, `Less`, `And`, `Not`, …) by recursing into each argument. The actual
reduction is done by `polynomial_mod_single`; when `m` is a list with an integer member the
integer reduction is applied alongside the polynomial reductions. Unlike `PolynomialRemainder`,
`PolynomialMod` performs no leading-coefficient division — coefficients are reduced rather than
divided — so it stays within the coefficient ring (the modular-arithmetic analogue of `Mod` on
integers, lifted coefficientwise).

**Data structures.** Ordinary `Expr` polynomial trees; integer coefficient reduction uses the
standard integer/bigint arithmetic helpers.

- `Protected` only, not `Listable`: a List second argument is a set of moduli,
  each reduced by in turn, so threading over it would change the answer. A List,
  equation, inequality or logical combination as the first argument is threaded
  over explicitly (`PolynomialMod[{x^2, x^3}, x - 1]` is `{1, 1}`).
- Reduces a polynomial modulo an integer, another polynomial, or a list of integers/polynomials.
- A polynomial modulus is reduced by without dividing: a step subtracts
  `q x^k m` with `q` the integer part (toward zero) of the term's coefficient
  over the leading coefficient of `m` (or the exact quotient when it needs no
  new denominator), so `PolynomialMod[x^3, 2x - 1]` is `x^3`,
  `PolynomialMod[2x^2 + 1, 2x + 1]` is `1 - x` and
  `PolynomialMod[3x^3 + 21x^2 - 7x + 55, 2x^2 - 7]` is `125 + x^2 + x^3` (they
  were `1/8`, `3/2` and `257/2 + 7/2 x`, the remainders over Q).
- The integer modulus may be a bignum: `PolynomialMod[10^25 x + 3, 10^20 + 3]`
  is `3 + 99999999999999700003 x` (a bignum modulus used to be ignored).
- Rational coefficients reduce through the modular inverse, including each
  part of a Gaussian coefficient: `PolynomialMod[3/2 + 3 I, 5]` is `4 + 3 I`.
- Always gives a result with minimal degree and leading coefficients.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/)

- Source: [`src/poly/poly.c`](https://github.com/stblake/mathilda/blob/main/src/poly/poly.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_groebner.c`](https://github.com/stblake/mathilda/blob/main/tests/test_groebner.c)
- Tests: [`tests/test_groebner_methods.c`](https://github.com/stblake/mathilda/blob/main/tests/test_groebner_methods.c)

## Notes & additional examples

### Notes

`PolynomialMod` has two modes. With an integer modulus each coefficient is
reduced to its canonical residue in `{0, ..., m-1}`, so `7 x^2 + 5 x + 3`
modulo `3` becomes `x^2 + 2 x` (the constant `3` vanishes). With a polynomial
modulus the input is reduced as a polynomial: working in `Q[x]/(x^2+1)` the
relation `x^2 ≡ -1` gives `x^4 ≡ 1`, and in `Q[x]/(x^2-2)` the relation
`x^2 ≡ 2` collapses `x^5 + x^3 + x = 4x + 2x + x = 7 x`. Unlike
`PolynomialRemainder`, the leading coefficient of the polynomial modulus is
not normalised to one.
