# GammaRegularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GammaRegularized[a, z]`**

gives the regularized incomplete gamma function Q(a, z) = Gamma\[a, z\]/Gamma\[a\].

**`GammaRegularized[a, z0, z1]`**

gives Q(a, z0) - Q(a, z1); GammaRegularized\[a, 0, z\] is the lower function P(a, z).

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. Q(a, 0) = 1 (Re a \> 0), Q(a, Infinity) = 0, Q(1, z) = E^-z, Q(a, z) = 0 for a non-positive integer a.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= GammaRegularized[2.5, 1.3]
Out[1]= 0.761365
```

The definition: the upper incomplete function divided by the complete one

```mathematica
In[2]:= Gamma[2.5, 1.3]/Gamma[2.5]
Out[2]= 0.761365
```

A positive integer first argument gives a finite sum

```mathematica
In[3]:= GammaRegularized[3, 2]
Out[3]= 5/E^2
```

```mathematica
In[4]:= GammaRegularized[1, z]
Out[4]= E^(-z)
```

Falls from 1 to 0

```mathematica
In[5]:= {GammaRegularized[5/2, 0], GammaRegularized[5/2, Infinity]}
Out[5]= {1, 0}
```

Three arguments: the part between two limits, here the lower function P

```mathematica
In[6]:= GammaRegularized[2.5, 0, 1.3]
Out[6]= 0.238635
```

```mathematica
In[7]:= NIntegrate[t^1.5 Exp[-t], {t, 0, 1.3}]/Gamma[2.5]
Out[7]= 0.238635
```

The complementary error function is the case a = 1/2

```mathematica
In[8]:= N[GammaRegularized[1/2, 1], 30] - N[Erfc[1], 30]
Out[8]= 0.*^-30
```

```mathematica
In[9]:= GammaRegularized[2.5, {0.5, 1., 2.}]
Out[9]= {0.962566, 0.849145, 0.549416}

In[10]:= GammaRegularized[1.5, 1. + I]
Out[10]= 0.447412 - 0.418994*I

In[11]:= D[GammaRegularized[a, z], z]
Out[11]= -z^(-1 + a)/(E^z Gamma[a])
```

Probability of at most 3 events when 2.5 are expected

```mathematica
In[12]:= {GammaRegularized[4, 2.5], Sum[2.5^k Exp[-2.5]/k!, {k, 0, 3}]}
Out[12]= {0.757576, 0.757576}
```

## Algorithm

Mathilda -- GammaRegularized: the regularized incomplete gamma function.

```text
  GammaRegularized[a, z]       Q(a, z) = Gamma(a, z)/Gamma(a)
  GammaRegularized[a, z0, z1]  Q(a, z0) - Q(a, z1)  (= P(a, z1) - P(a, z0);
                               GammaRegularized[a, 0, z] is the lower P(a, z))
```

Exact and symbolic values (the reference system's):

```text
  Q(a, Infinity) = 0;  Q(a, z) = 0 for a a non-positive integer (1/Gamma(a) = 0);
  Q(1, z) = E^-z;  Q(n, z) = E^-z sum_{k<n} z^k/k! for a positive integer n and a
  rational z (Q(2, 3/2) = 5/(2 E^(3/2))); Q(a, 0) = 1 for a numeric a with
  Re a > 0 (ComplexInfinity for Re a < 0, Indeterminate on Re a = 0);
  [a, z, z] = 0;  [a, z0, Infinity] = Q(a, z0);  [1, z0, z1] = E^-z0 - E^-z1.
  Anything else exact stays unevaluated (Q(1/2, 1), Q(2, Pi), [3, 1, 2]).
```

Numerics, by surface -- one helper each, shared by the scalar builtin, the packed / NDArray element kernels (ndkernels.c) and Compile[]:

```text
  machine real a > 0, z >= 0:   sf_igamma_pq / sf_igamma_diff
                                (sf_machine_incgamma.c: Temme's uniform
                                expansion, the series, Legendre's fraction);
  machine complex:              sf_igamma_q_complex (Legendre's fraction or the
                                series of P in (re, im) arithmetic), then
                                sfx_gamma_regularized_c (sf_extra.c: Gamma(a, z)/
                                Gamma(a), arb at 53 bits) where it declines and
                                for real a < 0 or z < 0;
  arbitrary precision:          flint_num_gammareg (arb's regularized P/Q,
                                acb's for complex arguments, on the
                                precision ladder).
```

The machine helper declines (to the arbitrary-precision path, at 53 bits) where the answer is not a normal double.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_gammaregularized` sends machine arguments to compiled kernels first:

- Real `a > 0`, `z >= 0`: `sf_igamma_pq` returns `P` and `Q` together, each computed without forming `1 - p` from the other when that would lose digits. It chooses between the power series, a continued fraction, and Temme's uniform expansion for large `a` with `z` near `a`.
- Three arguments: `sf_igamma_diff`, which subtracts the smaller pair of tails.
- Complex arguments: `sf_igamma_q_complex`.

Arbitrary precision, and machine points the kernels decline, go to Arb through `flint_num_gammareg`.

Exact rules: `a = 1` gives `Exp[-z]`; a positive integer `a` up to 1000 with a rational `z` gives `Exp[-z] Sum[z^k/k!]`; a non-positive integer `a` gives 0; `z = 0` gives 1 for `a > 0`; `z = Infinity` gives 0. Any other exact call stays symbolic.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` use the same kernels.

**Complexity / limits.** Bounded time at machine precision, also for large `a`. `D` in `z` gives `-Exp[-z] z^(a - 1)/Gamma[a]`. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- NIST DLMF, §8.2 and §8.4 (incomplete gamma functions) and §8.12 (uniform asymptotic expansions).
- Source: [`src/special_functions/gammaregularized.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/gammaregularized.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_invgammareg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_invgammareg.c)
- Tests: [`tests/test_limit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_limit.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)

## Notes & additional examples

### Notes

`GammaRegularized[a, z]` is the regularized **upper** incomplete gamma function `Q(a, z) = Gamma[a, z]/Gamma[a]`. `GammaRegularized[a, z0, z1]` is `Q(a, z0) - Q(a, z1)`, so the lower function `P(a, z)` is `GammaRegularized[a, 0, z]`.

- For `a > 0` and `z >= 0` it is a probability. The cumulative distributions of the gamma, chi-square and Poisson distributions are values of it.
- It is 0 when `a` is 0 or a negative integer, because `1/Gamma[a]` vanishes there.
- Use the three-argument form for a small `P`. It is computed directly and not as `1 - Q`.
- See also: `InverseGammaRegularized`, `Gamma`, `Erfc`.
