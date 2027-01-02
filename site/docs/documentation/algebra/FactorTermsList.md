# FactorTermsList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FactorTermsList[poly]`**

gives {c, rest}: the overall numerical factor c (rational, signed so that rest has a positive leading term, including the integer content of a denominator) and poly / c.  FactorTermsList\[0\] is {1, 0}.

**`FactorTermsList[poly, {x1, x2, ...}]`**

gives {c, f0, f1, ..., rest}: c numerical, f0 free of all the xi, and each further factor depending on progressively more of them.

<details>
<summary>Notes</summary>

Modulus -\> p reduces the coefficients mod p first.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= FactorTermsList[3 + 6 x + 3 x^2]
Out[1]= {3, 1 + 2 x + x^2}

In[2]:= FactorTermsList[14 x + 21 y + 35 x y + 63]
Out[2]= {7, 9 + 2 x + 3 y + 5 x y}

In[3]:= FactorTermsList[3 + 3 a + 6 a x + 6 x + 12 a x^2 + 12 x^2, x]
Out[3]= {3, 1 + a, 1 + 2 x + 4 x^2}

In[4]:= FactorTermsList[-6 y - 6 a y + 2 x^2 y + 2 a x^2 y + 4 a y^2 + 4 a^2 y^2, {x, y}]
Out[4]= {2, 1 + a, y, -3 + x^2 + 2 a y}

In[5]:= Times @@ FactorTermsList[14 x + 21 y + 35 x y + 63]
Out[5]= 7 (9 + 2 x + 3 y + 5 x y)
```

### Applications (4)

```mathematica
In[6]:= FactorTermsList[6 x^2 + 4 x]
Out[6]= {2, 2 x + 3 x^2}

In[7]:= FactorTermsList[2 x^2 + 4 x + 2]
Out[7]= {2, 1 + 2 x + x^2}

In[8]:= FactorTermsList[a b x^2 + a b c x, {x}]
Out[8]= {1, a b, c x + x^2}

In[9]:= FactorTermsList[12 x^3 y + 18 x^2 y, {x, y}]
Out[9]= {6, 1, y, 3 x^2 + 2 x^3}
```

## Implementation notes

**Algorithm.** `builtin_factortermslist` (in `src/poly/facpoly_factorterms.inc`) is the list-returning sibling of `FactorTerms`. It calls the same engine `ft_compute_list` but returns the factor `List` directly instead of multiplying it out: `{c_0, c_1, …, c_k, residue}`, where `c_0` is the numerical content, `c_1..c_k` are the contents extracted with respect to progressively smaller subsets of the requested variables, and `residue` is the remaining polynomial part. Unlike `FactorTerms` it does not auto-thread (its result shape is already a list). See `FactorTerms` for the content-extraction algorithm.

**Data structures.** `Expr*` factors gathered into a single `List`; content computation uses the recursive multivariate-GCD helper `ft_content_wrt_set`.

- `Protected`.
- The product of the returned list always reproduces the input (after
  Together-normalisation), so `Apply[Times, FactorTermsList[poly]]` is a
  faithful round-trip.
- A power of a numeric constant to a non-constant exponent (`E^x`, `2^x`) is a
  generator like `a^x` or `Sin[x]`: `FactorTermsList[2 E^x + 4]` is
  `{2, 2 + E^x}` (it put the whole sum in the numerical-factor slot).
- Variables in the second argument that do not actually appear in `poly`
  are filtered out, so the output never contains spurious trailing `1`s.
- The numerical factor (v0.6066) is rational and signed: `FactorTermsList[-6 x^2 - 12 x y]` is `{-6, x^2 + 2 x y}`, `FactorTermsList[3/4 x + 3/2]` is `{3/4, 2 + x}` (the integer content of a denominator belongs to it: `FactorTermsList[(4 x + 4)/(6 y)]` is `{2/3, 1/y + x/y}`), and `FactorTermsList[0]` is `{1, 0}`.  A list argument is `General::poly`.  `Modulus -> p` reduces the coefficients first.
- **The numerical factor alone is one pass over the terms (2026-12-29).** For
  an expanded polynomial with rational coefficients and no variable in a
  denominator, `FactorTermsList[poly]` reads the factor as the gcd of the
  numerators over the lcm of the denominators and divides it out term by term.
  Before, a full Together, a content recursion over every variable and degree,
  and a multivariate exact division took 0.5 s on a 6700-leaf polynomial in
  six variables; this takes 0.014 s. Other inputs (a denominator, a complex
  coefficient, a fractional power, named variables) take the general path.

**Attributes:** `Protected`.

## References

**See also:** [FactorTerms](../../algebra/FactorTerms/), [Protected](../../expression-information/Protected/)

- Source: [`src/poly/facpoly_factorterms.inc`](https://github.com/stblake/mathilda/blob/main/src/poly/facpoly_factorterms.inc)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_factor_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_options.c)
- Tests: [`tests/test_factor_terms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_terms.c)

## Notes & additional examples

### Notes

`FactorTermsList[poly]` returns `{overall numerical factor, polynomial with that factor removed}`. The numerical content (here 2) is pulled out, leaving the primitive part; it does not factor the remaining polynomial further. Given a variable list `{x1, ..., xn}`, it stratifies the polynomial: the first element is the numeric content, the second is the factor depending on none of the variables, and the later elements depend on progressively more of them. In the last example `12 x^3 y + 18 x^2 y` separates as `6 · 1 · y · (3 x^2 + 2 x^3)`, isolating the variable-free numeric content `6`, the `y`-only factor, and finally the `x`-dependent remainder.
