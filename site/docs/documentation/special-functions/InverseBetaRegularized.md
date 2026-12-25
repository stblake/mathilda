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

## Examples

_No verified examples yet for this function._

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

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Root](../../solutions-of-equations/Root/)

- Source: [`src/special_functions/invbetareg.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/invbetareg.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)
