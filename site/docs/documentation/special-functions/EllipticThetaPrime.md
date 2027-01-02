# EllipticThetaPrime

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EllipticThetaPrime[a, u, q]`**

gives the derivative of EllipticTheta\[a, u, q\] with respect to u.

**`EllipticThetaPrime[a, q]`**

gives the derivative at u = 0.

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= EllipticTheta[1, 0.7, 0.3]
Out[1]= 0.838179

In[2]:= EllipticTheta[1, 0, q]
Out[2]= ConditionalExpression[0, Abs[q] < 1]

In[3]:= D[EllipticTheta[3, u, q], u]
Out[3]= EllipticThetaPrime[3, u, q]
```

### Applications (6)

Every derivative is 0 at nome 0

```mathematica
In[4]:= EllipticThetaPrime[1, 0, 0]
Out[4]= 0
```

The derivatives of theta_2, theta_3 and theta_4 vanish at u = 0

```mathematica
In[5]:= EllipticThetaPrime[3, 0, q]
Out[5]= ConditionalExpression[0, Abs[q] < 1]
```

The two-argument form is the derivative at u = 0

```mathematica
In[6]:= EllipticThetaPrime[1, 0.3]
Out[6]= 1.08591
```

Arbitrary precision

```mathematica
In[7]:= N[EllipticThetaPrime[3, 1/3, 1/5], 30]
Out[7]= -0.507142234364578924110669401456
```

A machine-real list of u values

```mathematica
In[8]:= EllipticThetaPrime[2, {0., 0.5, 1.0}, 0.3]
Out[8]= {0.0, -1.1115, -1.29674}
```

A complex u

```mathematica
In[9]:= EllipticThetaPrime[4, 0.5 + 0.2 I, 0.3]
Out[9]= 1.01288 + 0.289913*I
```

## Algorithm

Mathilda -- EllipticTheta[a, u, q] and EllipticThetaPrime[a, u, q], the Jacobi theta functions of NOME q (|q| < 1) and their u-derivatives (DLMF 20.2):

```text
  theta_1 = 2 Sum_{n>=0} (-1)^n q^((n+1/2)^2) sin((2n+1) u)
  theta_2 = 2 Sum_{n>=0}        q^((n+1/2)^2) cos((2n+1) u)
  theta_3 = 1 + 2 Sum_{n>=1}        q^(n^2) cos(2 n u)
  theta_4 = 1 + 2 Sum_{n>=1} (-1)^n q^(n^2) cos(2 n u)
```

with q^(1/4) principal; EllipticTheta[a, q] = EllipticTheta[a, 0, q].

Exact rules (the reference system's): q = 0 gives 0, 0, 1, 1 (and 0 for every derivative); the vanishing values theta_1(0, q), theta'_2(0, q), theta'_3(0, q), theta'_4(0, q) are ConditionalExpression[0, Abs[q] < 1]; any other exact call stays unevaluated; a first argument other than 1..4 gives EllipticTheta::etype. D in u: EllipticTheta -> EllipticThetaPrime; the other derivatives stay inert.

Numerics. Machine kernel sf_machine_theta (scalar, NDArray / packed map, Compile[]): the q-series in double complex arithmetic for |q| <= 0.98 with q^(n(n+1)) and q^(n^2) built by recurrence; it declines when the series cancels by more than 2^8 (theta_4 near |q| = 1 is exponentially small) or the terms grow (large |Im u|), and arb answers in the kernel: acb_modular_theta / acb_modular_theta_jet at tau = log(q)/(i pi), z = u/pi, which reduces tau to the fundamental domain (the modular transformation) and so is uniform up to

```text
|q| -> 1. Arbitrary precision: the same arb route.
```

Attributes: Listable, NHoldFirst, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_elliptic_theta_prime` calls `th_builtin(res, 1)`, the routine `EllipticTheta` uses, with the derivative flag set. `theta_series` differentiates the same q-series term by term in `u` (`sin` and `cos` swap and each term picks up its frequency factor). Declines go to arb's `acb_modular_theta_jet`, which takes the first-order jet. The two-argument form is the derivative at `u = 0`. Exact rules: at `q = 0` every derivative is 0. `theta'_2`, `theta'_3` and `theta'_4` at `u = 0` are `ConditionalExpression[0, Abs[q] < 1]`. `D[EllipticTheta[a, u, q], u]` rewrites to this head, and its own higher derivatives stay inert.

**Data structures.** As for `EllipticTheta`: `tcx` double re/im pairs, and `acb_t` balls on the arb path. `sf_machine_theta` with `prime = 1` is the kernel shared with the packed map and `Compile[]`.

**Complexity / limits.** Same convergence and fallback thresholds as `EllipticTheta`. Attributes are `Listable`, `NHoldFirst`, `NumericFunction` and `Protected`.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [EllipticTheta](../../special-functions/EllipticTheta/), [Cos](../../elementary-functions/Cos/), [NDArray](../../linear-algebra/NDArray/), [Pi](../../mathematical-constants/Pi/), [Real](../../expression-information/Real/), [Derivative](../../calculus/Derivative/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/)

- NIST Digital Library of Mathematical Functions, §20.2 (Jacobi theta functions).
- Source: [`src/special_functions/elliptic_theta.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/elliptic_theta.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_elliptic_theta.c`](https://github.com/stblake/mathilda/blob/main/tests/test_elliptic_theta.c)

## Notes & additional examples

### Notes

- `EllipticThetaPrime[a, u, q]` is ∂θₐ(u, q)/∂u, the target of `D[EllipticTheta[a, u, q], u]`.
- Values come from the same q-series, differentiated term by term. arb's theta jet is used near |q| = 1.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
