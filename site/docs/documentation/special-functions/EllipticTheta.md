# EllipticTheta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EllipticTheta[a, u, q]`**

gives the Jacobi theta function theta\_a(u, q), a = 1, 2, 3, 4, of nome q: theta\_1 = 2 Sum (-1)^n q^((n+1/2)^2) Sin\[(2n+1) u\], theta\_2 the same without (-1)^n and with Cos, theta\_3 = 1 + 2 Sum q^(n^2) Cos\[2 n u\], theta\_4 with (-1)^n.

**`EllipticTheta[a, q]`**

gives theta\_a(0, q).

**`D[EllipticTheta[a, u, q], u] = EllipticThetaPrime[a, u, q].`**

<details>
<summary>Notes</summary>

Numeric at machine and arbitrary precision, real and complex (arb's modular reduction near |q| = 1); threads over packed arrays and compiles.

</details>

## Examples (11)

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

### Applications (8)

At nome 0, theta_3 and theta_4 equal 1

```mathematica
In[4]:= EllipticTheta[3, 0, 0]
Out[4]= 1
```

The first theta function vanishes at u = 0 inside the unit disc

```mathematica
In[5]:= EllipticTheta[1, 0, q]
Out[5]= ConditionalExpression[0, Abs[q] < 1]
```

A machine value

```mathematica
In[6]:= EllipticTheta[3, 0.5, 0.1]
Out[6]= 1.10798
```

Arbitrary precision

```mathematica
In[7]:= N[EllipticTheta[2, 1/3, 1/5], 30]
Out[7]= 1.29275914963954108039545327907
```

A machine-real list of u values

```mathematica
In[8]:= EllipticTheta[4, {0., 0.5, 1.0}, 0.3]
Out[8]= {0.416161, 0.669116, 1.23906}
```

A complex u

```mathematica
In[9]:= EllipticTheta[1, 0.5 + 0.2 I, 0.3]
Out[9]= 0.56734 + 0.254515*I
```

The two-argument form at u = 0, close to |q| = 1

```mathematica
In[10]:= EllipticTheta[3, 0.99]
Out[10]= 17.6801
```

The u-derivative is EllipticThetaPrime

```mathematica
In[11]:= D[EllipticTheta[2, u, q], u]
Out[11]= EllipticThetaPrime[2, u, q]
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

**Algorithm.** `builtin_elliptic_theta` calls `th_builtin(res, 0)`. The two-argument form re-evaluates as `EllipticTheta[a, 0, q]` and stays in its own form if that result is unevaluated. A first argument outside 1..4 emits `EllipticTheta::etype`. Machine scalars go to `sf_machine_theta`, where `theta_series` sums the q-series in double-complex arithmetic for `|q| <= 0.98`. It builds `q^(n^2)` and `q^(n(n+1))` by recurrence and takes `q^(1/4)` on the principal branch (`tqrt4`). The kernel declines when the series cancels by more than `2^8`, or when the terms grow (large `|Im u|`). arb then answers through `acb_modular_theta` at `tau = log(q)/(i pi)`, `z = u/pi`, which reduces `tau` to the fundamental domain. Exact rules: `q = 0` gives 0, 0, 1, 1. The values `theta_1(0, q)` and the derivative zeros are `ConditionalExpression[0, Abs[q] < 1]` (`th_cond_zero`). Any other exact call stays unevaluated.

**Data structures.** A small `tcx` struct of `double` re/im with hand-written `sin`/`cos`/`mul`, without `<complex.h>`. `acb_t` on the arb path (`flint_num_theta`).

**Complexity / limits.** The series needs `O(sqrt(p / -log|q|))` terms. Near `|q| = 1` the modular transformation keeps the arb route uniform. The head is `NHoldFirst`, so `N` never turns the integer index into a real.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [EllipticThetaPrime](../../special-functions/EllipticThetaPrime/), [Cos](../../elementary-functions/Cos/), [NDArray](../../linear-algebra/NDArray/), [Pi](../../mathematical-constants/Pi/), [Real](../../expression-information/Real/), [Derivative](../../calculus/Derivative/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/)

- NIST Digital Library of Mathematical Functions, §20.2 (Jacobi theta functions).
- Source: [`src/special_functions/elliptic_theta.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/elliptic_theta.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_elliptic_theta.c`](https://github.com/stblake/mathilda/blob/main/tests/test_elliptic_theta.c)
- Tests: [`tests/test_sum.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sum.c)

## Notes & additional examples

### Notes

- `EllipticTheta[a, u, q]` is the Jacobi theta function θₐ(u, q), for a = 1, 2, 3, 4 and nome |q| < 1. `EllipticTheta[a, q]` is θₐ(0, q).
- The q-series is summed in double precision for |q| ≤ 0.98. Near |q| = 1, arb's modular reduction gives uniform accuracy.
- A first argument other than 1–4 emits `EllipticTheta::etype` and leaves the call unevaluated.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`. The machine kernel is shared with packed arrays and `Compile[]`.
