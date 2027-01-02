# BetaRegularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BetaRegularized[z, a, b]`**

gives the regularized incomplete beta function I\_z(a, b) = Beta\[z, a, b\]/Beta\[a, b\].

**`BetaRegularized[z0, z1, a, b]`**

gives I\_z1(a, b) - I\_z0(a, b).

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex (analytic continuation through z^a/a 2F1(a, 1-b; a+1; z)); threads over packed arrays and compiles. D\[BetaRegularized\[z, a, b\], z\] = z^(a-1) (1-z)^(b-1)/Beta\[a, b\].

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= BetaRegularized[0.3, 2.5, 3.7]
Out[1]= 0.319003

In[2]:= BetaRegularized[1/2, 2, 3]
Out[2]= 11/16

In[3]:= BetaRegularized[z, a, 1]
Out[3]= -0^a + z^a
```

### Applications (8)

Positive integer parameters give a terminating binomial sum

```mathematica
In[4]:= BetaRegularized[1/2, 2, 3]
Out[4]= 11/16
```

The case a = 1 is elementary

```mathematica
In[5]:= BetaRegularized[z, 1, b]
Out[5]= 1 - (1 - z)^b
```

Arbitrary precision

```mathematica
In[6]:= N[BetaRegularized[1/3, 1/2, 5/2], 30]
Out[6]= 0.825312185735880562919655169707
```

A machine-real list threads through the packed kernel

```mathematica
In[7]:= BetaRegularized[{0.1, 0.5, 0.9}, 2.5, 3.5]
Out[7]= {0.0285757, 0.669765, 0.997826}
```

The four-argument form is I_z1(a, b) - I_z0(a, b)

```mathematica
In[8]:= BetaRegularized[0.2, 0.5, 2.0, 3.0]
Out[8]= 0.5067
```

A complex z

```mathematica
In[9]:= BetaRegularized[0.5 + 0.5 I, 2.0, 3.0]
Out[9]= 1.25 + 1.0*I
```

Huge symmetric parameters still give exactly one half

```mathematica
In[10]:= BetaRegularized[0.5, 1.*^6, 1.*^6]
Out[10]= 0.5
```

The z-derivative is the beta density

```mathematica
In[11]:= D[BetaRegularized[z, a, b], z]
Out[11]= ((1 - z)^(-1 + b) z^(-1 + a))/Beta[a, b]
```

## Algorithm

Mathilda -- the regularized incomplete beta function (DLMF 8.17):

```text
  BetaRegularized[z, a, b]       = I_z(a, b) = B(z; a, b) / B(a, b),
                                   B(z; a, b) = z^a/a 2F1(a, 1 - b; a + 1; z)
  BetaRegularized[z0, z1, a, b]  = I_z1(a, b) - I_z0(a, b)
```

Exact rules (the reference system's): a a non-positive integer gives 1, b a non-positive integer 0; a = 1 gives 1 - (1 - z)^b and b = 1 gives z^a - 0^a; an exact numeric z with positive integer a, b the terminating binomial sum Sum[Binomial[a + b - 1, j] z^j (1 - z)^(a + b - 1 - j), {j, a, a + b - 1}] (BetaRegularized[1/2, 2, 3] = 11/16); anything else exact stays unevaluated. D in z (and z0, z1): z^(a-1) (1-z)^(b-1)/Beta[a, b]; in a and b the closed forms through HypergeometricPFQ[{a, a, 1-b}, {a+1, a+1}, z] and PolyGamma.

Machine kernel sf_machine_betareg (scalar, NDArray / packed through the n-ary map, Compile[]): for 0 <= z <= 1, a, b > 0, the continued fraction (modified Lentz, DLMF 8.17.22) on whichever of I_z(a, b) and 1 - I_(1-z)(b, a) converges (z against (a + 1)/(a + b + 2)), times the prefactor z^a (1-z)^b / (a B(a, b)) -- from pow (within an ulp whatever the exponent) and the shared machine Beta for small parameters, from the Stirling form with a log1p exponent for a, b >= 10 -- with 1 - z carried as a double-double. A complement that cancels below 1/8, a fraction that does not converge in 600 steps, a prefactor outside the double range, and every complex or out-of-range argument are answered by arb in the kernel (acb_hypgeom_beta_lower, regularized, at 53 bits), so the buffer and Compile[] answers bit-match the scalar one. Arbitrary precision: the same arb function on the shared precision ladder.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_betaregularized` handles three or four arguments. When every argument is a number and at least one is inexact, the machine kernel `sf_machine_betareg` (or `sf_machine_betareg4` for `I_z1 - I_z0`) runs. For `0 <= z <= 1` and `a, b > 0`, `br_real` evaluates the continued fraction DLMF 8.17.22 with modified Lentz (`br_cf`). It applies the fraction to `I_z(a, b)` or to `1 - I_(1-z)(b, a)`, whichever converges, choosing by comparing `z` with `(a+1)/(a+b+2)`. The result is multiplied by the prefactor `z^a (1-z)^b/(a B(a,b))`. `br_pref` computes the prefactor with `pow`, or with a Stirling/`log1p` form once `a, b >= 10` (`br_large`). A fraction that needs more than 64 levels, a cancelling complement, an out-of-range prefactor, and every complex or out-of-domain argument are answered by arb inside the kernel (`acb_hypgeom_beta_lower`, regularized). Exact arguments go to `br_exact`. If `a` is a non-positive integer the result is 1, and if `b` is, 0. The case `a = 1` gives `1 - (1-z)^b`, and `b = 1` gives `z^a - 0^a`. Positive integer `a, b` with exact numeric `z` give the terminating binomial sum.

**Data structures.** `double` values, with `1 - z` carried as a double-double (`sdd`). On the arb path, `acb_t` balls. The kernel is the one the n-ary NDArray map and `Compile[]` call.

**Complexity / limits.** At most 64 continued-fraction levels on the machine path. Near the transition point at large parameters, the result comes from arb, which takes 20–30 ms at `a = b = 10^6`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [NDArray](../../linear-algebra/NDArray/), [InverseBetaRegularized](../../special-functions/InverseBetaRegularized/), [I](../../mathematical-constants/I/), [Beta](../../special-functions/Beta/), [D](../../calculus/D/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST Digital Library of Mathematical Functions, §8.17 (incomplete beta function), continued fraction 8.17.22.
- Source: [`src/special_functions/betaregularized.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/betaregularized.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_betaregularized.c`](https://github.com/stblake/mathilda/blob/main/tests/test_betaregularized.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)

## Notes & additional examples

### Notes

- `BetaRegularized[z, a, b]` is I_z(a, b) = `Beta[z, a, b]/Beta[a, b]`, the CDF of the beta distribution for 0 ≤ z ≤ 1.
- Exact rules: a non-positive integer a gives 1, a non-positive integer b gives 0, a = 1 gives 1 − (1 − z)^b, and b = 1 gives z^a − 0^a. Other exact calls stay unevaluated.
- For real 0 ≤ z ≤ 1 and positive a, b, the machine kernel uses a continued fraction. arb takes over inside the same kernel wherever the fraction would lose accuracy, so scalar, packed and `Compile[]` results agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
