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

\[a, 0\] = Infinity, \[a, 1\] = 0, \[1, s\] = -Log\[s\], \[a, Infinity, s\] = \[a, -s\]. Complex a, z0 or s: the principal-branch x that continues the real inverse from the real segment (unevaluated where that leaves the principal sheet). Numeric at machine and arbitrary precision; threads over packed arrays and compiles.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= InverseGammaRegularized[2.5, 0.4]
Out[1]= 2.56593

In[2]:= GammaRegularized[2.5, InverseGammaRegularized[2.5, 0.4]]
Out[2]= 0.4
```

For a = 1 the inverse is a logarithm

```mathematica
In[3]:= InverseGammaRegularized[1, 1/3]
Out[3]= Log[3]
```

The upper tail is 0 at infinity and 1 at 0

```mathematica
In[4]:= {InverseGammaRegularized[3, 0], InverseGammaRegularized[3, 1]}
Out[4]= {Infinity, 0}
```

Three arguments with z0 = 0 invert the lower function: the chi-square quantile

```mathematica
In[5]:= 2 InverseGammaRegularized[5/2, 0, 0.95]
Out[5]= 11.0705
```

```mathematica
In[6]:= Quantile[ChiSquareDistribution[5], 0.95]
Out[6]= 11.0705
```

The point that leaves a probability 0.2 above z0 = 1

```mathematica
In[7]:= x = InverseGammaRegularized[2., 1., 0.2]
Out[7]= 1.56669
```

```mathematica
In[8]:= GammaRegularized[2., 1., x]
Out[8]= 0.2
```

Median of the gamma distribution with shape 2

```mathematica
In[9]:= N[InverseGammaRegularized[2, 1/2], 30]
Out[9]= 1.67834699001666065341288451209
```

```mathematica
In[10]:= InverseGammaRegularized[2., {0.1, 0.5, 0.9}]
Out[10]= {3.88972, 1.67835, 0.531812}
```

Complex arguments

```mathematica
In[11]:= GammaRegularized[2., InverseGammaRegularized[2., 0.3 + 0.1 I]]
Out[11]= 0.3 + 0.1*I
```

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
  does a real a <= 0, and a real target outside [0, 1].
```

Complex arguments (an extension; the reference leaves them unevaluated): the x with Q(a, x) = T (T = s, or Q(a, z0) - s) on the principal branch that is the analytic continuation of the real inverse along the straight path from a real

```text
base point -- see sf_igamma_inv_complex.  It stays unevaluated where the path
```

leaves the principal sheet.

Numerics -- one helper per surface, shared by the scalar builtin, the packed / NDArray kernels and Compile[]:

```text
  machine:              sf_igamma_inv / sf_igamma_inv3 (sf_machine_incgamma.c:
                        DiDonato-Morris initial approximation, Halley's method
                        on ln(F/t), safeguarded by a bracket);
  machine complex:      sf_igamma_inv_complex / sf_igamma_inv3_complex (the
                        continuation, Newton in ln x on the smaller side);
  arbitrary precision:  flint_num_inverse_gammareg (Newton in ln x on arb's
                        regularized functions -- acb for complex arguments --
                        the precision doubled at each step from the machine
                        solution).
```

A machine answer that leaves the normal double range declines to the arbitrary-precision path at 53 bits.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_inversegammaregularized` sends real machine arguments to `sf_igamma_inv`. It takes a starting value from DiDonato and Morris and refines it by Halley steps on the logarithm of the smaller of the two tails, inside a bracket that always contains the root. Working with the smaller tail and its logarithm keeps the accuracy for extreme probabilities. The three-argument form first moves `s` by the value at `z0`, again on the smaller tail.

Complex arguments use `sf_igamma_inv_complex`, which follows the root from a real problem to the wanted one. Arbitrary precision uses `flint_num_inverse_gammareg`: Newton steps on Arb values, with the precision doubled at each step.

Exact rules: `s = 0` gives `Infinity`, `s = 1` gives 0, and `a = 1` gives `-Log[s]`. Other exact calls stay symbolic.

**Data structures.** Doubles; Arb balls for arbitrary precision. Packed lists, `NDArray`s and `Compile[]` use the same kernels.

**Complexity / limits.** A few evaluations of the incomplete gamma function per value. A real `s` outside `[0, 1]` is not evaluated, and no derivative is given. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Infinity](../../mathematical-constants/Infinity/), [GammaRegularized](../../special-functions/GammaRegularized/)

- A. R. DiDonato and A. H. Morris, *Computation of the incomplete gamma function ratios and their inverse*, ACM Trans. Math. Software 12 (1986) 377-393.
- Source: [`src/special_functions/invgammareg.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/invgammareg.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_invgammareg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_invgammareg.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)
- Tests: [`tests/test_simp_sf_gamma.c`](https://github.com/stblake/mathilda/blob/main/tests/test_simp_sf_gamma.c)

## Notes & additional examples

### Notes

`InverseGammaRegularized[a, s]` is the `z` with `GammaRegularized[a, z] == s`. `InverseGammaRegularized[a, z0, s]` is the `z` with `GammaRegularized[a, z0, z] == s`.

- The two-argument form inverts the **upper** function `Q`. To get the quantile of a gamma distribution for a lower probability `p`, use `InverseGammaRegularized[a, 0, p]`.
- For real `a > 0` the value of `s` must lie in `[0, 1]`. Outside it a real call stays unevaluated.
- Most exact calls stay symbolic. Use `N`.
- See also: `GammaRegularized`, `Quantile`, `GammaDistribution`, `InverseBetaRegularized`.
