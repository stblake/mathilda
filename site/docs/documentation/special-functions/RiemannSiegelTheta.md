# RiemannSiegelTheta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RiemannSiegelTheta[t]`**

**`RiemannSiegelZ[t] = Exp[I theta(t)] Zeta[1/2 + I t] real. Odd;`**

**`RiemannSiegelTheta[0] = 0. Machine, arbitrary-precision and complex`**

<details>
<summary>Notes</summary>

The Riemann-Siegel theta function: Im LogGamma\[1/4 + I t/2\] - t Log\[Pi\]/2 for real t (analytically continued to complex t), the phase that makes arguments; fast paths over packed arrays and in Compile\[\].

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= RiemannSiegelZ[{1., 20.5}]
Out[1]= {-0.736305, 0.599329}

In[2]:= RiemannSiegelTheta[10.]
Out[2]= -3.06707
```

### Applications (5)

The function is odd, so it is 0 at the origin

```mathematica
In[3]:= RiemannSiegelTheta[0]
Out[3]= 0
```

A symbolic argument stays unevaluated

```mathematica
In[4]:= RiemannSiegelTheta[t]
Out[4]= RiemannSiegelTheta[t]
```

Arbitrary precision

```mathematica
In[5]:= N[RiemannSiegelTheta[10], 30]
Out[5]= -3.06707439628989529170201353481
```

A machine-real list; theta passes through 0 near t = 17.8456

```mathematica
In[6]:= RiemannSiegelTheta[{-10., 10., 17.8455995}]
Out[6]= {3.06707, -3.06707, -2.10894*^-8}
```

A complex argument

```mathematica
In[7]:= RiemannSiegelTheta[1.0 + 2.0 I]
Out[7]= -2.49077 - 1.48743*I
```

## Algorithm

Mathilda -- RiemannSiegelZ and RiemannSiegelTheta (see riemann_siegel.h).

```text
  theta(t) = (LogGamma(1/4 + i t/2) - LogGamma(1/4 - i t/2)) / (2 i) - t Log(Pi)/2
           = Im LogGamma(1/4 + i t/2) - t Log(Pi)/2           (real t)
  Z(t)     = Exp(i theta(t)) Zeta(1/2 + i t)
```

theta is the continuous phase that makes Z real on the real line, so the zeros of Zeta on the critical line are the real zeros of Z (the 10th is at

```text
t = 49.7738324776723021819...).  theta is odd, Z even.
```

Evaluation:

```text
  t exact 0                      theta = 0, Z = Zeta[1/2]
  other exact t                  stays symbolic
  machine real / complex t       sf_machine_riemann_siegel_*: arb's
                                 acb_dirichlet_hardy_z / _theta at a 53-bit
                                 target behind the precision ladder of
                                 flint_num_bridge.c, rounded to doubles -- the
                                 helper the NDArray kernels and Compile[] call
  arbitrary precision            the same arb kernels at the argument's
                                 precision (flint_num_hardy)
  no FLINT                       the defining expressions over LogGamma and
                                 Zeta, evaluated numerically
```

A real t answers a real number (the imaginary part of Z is zero by construction; only the real part of the ball is kept).

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_riemann_siegel_theta` calls `rs_eval(res, 1)`. An exact `0` gives `0`, and any other exact argument stays symbolic. A machine real or complex `t` goes to `sf_machine_riemann_siegel_theta` (or its `_c` variant). These call `flint_hardy_d(1, ...)`, which runs arb's `acb_dirichlet_hardy_theta` at a 53-bit target behind the precision ladder of `flint_num_bridge.c` and rounds the result to doubles. This helper is the one the NDArray kernels and `Compile[]` call. Arbitrary precision uses the same arb function at the argument's precision (`flint_num_hardy`). For a real `t`, only the real part of the ball is kept (`rs_real_part`). A build without FLINT evaluates the defining expression `(LogGamma[1/4 + I t/2] - LogGamma[1/4 - I t/2])/(2 I) - t Log[Pi]/2` (`rs_theta_expr`) numerically.

**Data structures.** `acb_t` balls inside arb, and raw `double` re/im at the machine boundary.

**Complexity / limits.** The cost is that of a log-gamma evaluation, so it is cheap at any height. The function is odd. For complex `t` it is the analytic continuation of the defining expression.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [RiemannSiegelZ](../../special-functions/RiemannSiegelZ/), [Zeta](../../special-functions/Zeta/), [NDArray](../../linear-algebra/NDArray/), [LogGamma](../../special-functions/LogGamma/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST Digital Library of Mathematical Functions, §25.10 (Riemann–Siegel theta function).
- Source: [`src/special_functions/riemann_siegel.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/riemann_siegel.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_special_roots.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_roots.c)

## Notes & additional examples

### Notes

- `RiemannSiegelTheta[t]` is Im log Γ(1/4 + i t/2) − t log(π)/2 for real t, continued analytically to complex t. It is the phase that makes `RiemannSiegelZ` real.
- Values come from arb's `acb_dirichlet_hardy_theta`, rounded to machine precision for machine input. The same helper serves packed arrays and `Compile[]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
