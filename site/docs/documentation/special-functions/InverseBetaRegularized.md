# InverseBetaRegularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseBetaRegularized[s, a, b]`**

gives the x in \[0, 1\] with BetaRegularized\[x, a, b\] == s (the inverse of the regularized incomplete beta function in x; the beta-distribution quantile), a, b \> 0.

**`InverseBetaRegularized[z0, s, a, b]`**

gives the x with BetaRegularized\[z0, x, a, b\] == s.

<details>
<summary>Notes</summary>

Exact for rational s with integer a, b \<= 50 (a Root object), a = b = 1/2 (Sin\[Pi s/2\]^2), and one of a, b = 1/2 with the other an integer. Numeric at machine and arbitrary precision; threads over packed arrays and compiles.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= InverseBetaRegularized[0.3, 2, 3]
Out[1]= 0.272384

In[2]:= BetaRegularized[InverseBetaRegularized[0.3, 2, 3], 2, 3]
Out[2]= 0.3
```

The quantile of the beta distribution

```mathematica
In[3]:= Quantile[BetaDistribution[2, 3], 0.3]
Out[3]= 0.272384
```

The arcsine law has an exact inverse

```mathematica
In[4]:= InverseBetaRegularized[1/3, 1/2, 1/2]
Out[4]= 1/4
```

Integer parameters give algebraic numbers

```mathematica
In[5]:= InverseBetaRegularized[1/3, 1, 2]
Out[5]= 1/6 (6 - 2 Sqrt[6])
```

As a Root object when there is no simpler form

```mathematica
In[6]:= InverseBetaRegularized[1/3, 2, 2]
Out[6]= Root[1 - 9 #1^2 + 6 #1^3 &, 2]
```

Four arguments: the point that leaves a probability 0.3 above z0 = 0.2

```mathematica
In[7]:= x = InverseBetaRegularized[0.2, 0.3, 2, 3]
Out[7]= 0.374772
```

```mathematica
In[8]:= BetaRegularized[x, 2, 3] - BetaRegularized[0.2, 2, 3]
Out[8]= 0.3

In[9]:= N[InverseBetaRegularized[1/10, 2, 5], 30]
Out[9]= 0.0925952589131287491685374908287

In[10]:= InverseBetaRegularized[{0.1, 0.5, 0.9}, 2, 3]
Out[10]= {0.142559, 0.385728, 0.679539}

In[11]:= {InverseBetaRegularized[0, 3, 4], InverseBetaRegularized[1, 3, 4]}
Out[11]= {0, 1}
```

Lower 95% confidence limit for a proportion after 7 successes in 10 trials

```mathematica
In[12]:= InverseBetaRegularized[0.025, 7, 4]
Out[12]= 0.347547
```

## Algorithm

Mathilda -- InverseBetaRegularized, the inverse of BetaRegularized in its (first, resp. second) argument.

```text
  InverseBetaRegularized[s, a, b]      the x in [0, 1] with BetaRegularized[x, a, b] == s
                                       (the quantile of a beta distribution);
  InverseBetaRegularized[z0, s, a, b]  the x with BetaRegularized[z0, x, a, b] == s,
                                       i.e. I_x(a, b) = I_z0(a, b) + s.
```

Exact values (the reference system's), for exact rational targets in (0, 1):

```text
  a = b = 1/2              Sin[Pi s/2]^2  (InverseBetaRegularized[1/3, 1/2, 1/2] = 1/4);
  positive integers a, b <= 50
                           the root in (0, 1) of the polynomial
                           den(s) I_x(a, b) - num(s), as a Root object (which
                           reduces itself to radicals or a rational where it
                           can: InverseBetaRegularized[1/3, 1, 2] = (3 - Sqrt[6])/3);
  a = 1/2, b = n <= 50     (1 - 2 y)^2, y = InverseBetaRegularized[(1 - s)/2, n, n];
  a = n, b = 1/2           4 y (1 - y), y = InverseBetaRegularized[s/2, n, n];
  s = 0, 1                 0, 1 (numeric a, b > 0);
  [z0, s, a, b]            InverseBetaRegularized[I_z0(a, b) + s, a, b] where that
                           target is an exact rational in [0, 1] and closes.
```

Anything else exact stays unevaluated, as do complex arguments, parameters <= 0, and targets outside [0, 1].

Numerics -- one helper per surface, shared by the scalar builtin, the packed / NDArray kernels and Compile[]:

```text
  machine:              sf_ibeta_inv / sf_ibeta_inv4 (sf_machine_incbeta.c);
  arbitrary precision:  flint_num_inverse_betareg (Newton in ln x on arb's
                        regularized incomplete beta, the precision doubled at
                        each step from the machine solution).
```

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_inversebetaregularized` sends real machine arguments to `sf_ibeta_inv` (three arguments) or `sf_ibeta_inv4` (four). The start is the approximation 26.5.22 of Abramowitz and Stegun, or a power-law estimate near an end of the interval. Halley steps on the logarithm of the smaller tail follow, inside a bracket that always contains the root.

Arbitrary precision uses `flint_num_inverse_betareg`: Newton steps on Arb values of the incomplete beta function.

Exact calls go to `ibr_exact`:

- `s = 0` and `s = 1` give 0 and 1;
- `a = b = 1/2` gives `Sin[Pi s/2]^2`;
- integers `a` and `b` up to 50 with a rational `s` give the root of a polynomial in `(0, 1)`, as a radical or a `Root` object;
- one parameter `1/2` and the other an integer gives an algebraic number too, by a square-root substitution.

Any other exact call stays symbolic.

**Data structures.** Doubles; Arb balls for arbitrary precision; a coefficient list for the polynomial case. Packed lists and `Compile[]` use the machine kernel.

**Complexity / limits.** A few evaluations of the incomplete beta function per value. Complex arguments are not supported, and no derivative is given. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Root](../../solutions-of-equations/Root/)

- M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions*, 26.5.22 (approximate inverse of the incomplete beta function).
- Source: [`src/special_functions/invbetareg.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/invbetareg.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_simp_sf_gamma.c`](https://github.com/stblake/mathilda/blob/main/tests/test_simp_sf_gamma.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)

## Notes & additional examples

### Notes

`InverseBetaRegularized[s, a, b]` is the `z` with `BetaRegularized[z, a, b] == s`. `InverseBetaRegularized[z0, s, a, b]` is the `z` with `BetaRegularized[z, a, b] - BetaRegularized[z0, a, b] == s`.

- The probability `s` comes first and the two shape parameters last.
- For `a > 0` and `b > 0` the value of `s` must lie in `[0, 1]`, and the result lies in `[0, 1]`. Other calls, and complex arguments, stay unevaluated.
- Quantiles of the Student t, F and binomial distributions can be written with this function.
- See also: `BetaRegularized`, `Quantile`, `BetaDistribution`, `InverseGammaRegularized`.
