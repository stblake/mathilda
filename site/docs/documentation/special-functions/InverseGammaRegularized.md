# InverseGammaRegularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseGammaRegularized[a, s]`**

gives the x with GammaRegularized\[a, x\] == s (the inverse of the upper regularized incomplete gamma function Q(a, x) in x), for a \> 0, 0 \<= s \<= 1.

**`InverseGammaRegularized[a, z0, s]`**

gives the x with GammaRegularized\[a, z0, x\] == s; InverseGammaRegularized\[a, 0, p\] inverts the lower function P(a, x) = p (the gamma-distribution quantile).

<details>
<summary>Notes</summary>

\[a, 0\] = Infinity, \[a, 1\] = 0, \[1, s\] = -Log\[s\], \[a, Infinity, s\] = \[a, -s\]. Numeric at machine and arbitrary precision; threads over packed arrays and compiles.

</details>

## Examples

_No verified examples yet for this function._

## Algorithm

Mathilda -- InverseGammaRegularized, the inverse of GammaRegularized in its (last) argument.

```text
  InverseGammaRegularized[a, s]      the x >= 0 with GammaRegularized[a, x] == s,
                                     i.e. Q(a, x) = s (the upper function);
  InverseGammaRegularized[a, z0, s]  the x with GammaRegularized[a, z0, x] == s,
                                     i.e. Q(a, x) = Q(a, z0) - s.  z0 = 0 inverts
                                     the lower function P(a, x) = s (the quantile
                                     of a gamma distribution).
```

Exact and symbolic values (the reference system's):

```text
  [a, Infinity, s] = InverseGammaRegularized[a, -s] for every s;
  [a, 0] = Infinity and [a, 1] = 0 for a numeric a > 0, and likewise
  [a, 0, 1] = Infinity, [a, 0, 0] = 0;  [1, s] = -Log[s] for an exact numeric s.
  Anything else exact stays unevaluated (InverseGammaRegularized[2, 1/3]); so
  does a complex argument, a non-positive a, and a target outside [0, 1].
```

Numerics -- one helper per surface, shared by the scalar builtin, the packed / NDArray kernels and Compile[]:

```text
  machine:              sf_igamma_inv / sf_igamma_inv3 (sf_machine_incgamma.c:
                        DiDonato-Morris initial approximation, Halley's method
                        on ln(F/t), safeguarded by a bracket);
  arbitrary precision:  flint_num_inverse_gammareg (Newton in ln x on arb's
                        regularized functions, the precision doubled at each
                        step from the machine solution).
```

A machine answer that leaves the normal double range declines to the arbitrary-precision path at 53 bits.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- Source: [`src/special_functions/invgammareg.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/invgammareg.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_invgammareg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_invgammareg.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)
