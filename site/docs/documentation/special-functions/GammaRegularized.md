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

## Examples

_No verified examples yet for this function._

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

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/special_functions/gammaregularized.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/gammaregularized.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_invgammareg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_invgammareg.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
