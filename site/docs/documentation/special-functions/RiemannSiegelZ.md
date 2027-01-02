# RiemannSiegelZ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RiemannSiegelZ[t]`**

<details>
<summary>Notes</summary>

Hardy's function Z(t) = Exp\[I RiemannSiegelTheta\[t\]\] Zeta\[1/2 + I t\]: real for real t, even, with |Z(t)| = |Zeta\[1/2 + I t\]|, so its real zeros are the zeros of Zeta on the critical line. RiemannSiegelZ\[0\] = Zeta\[1/2\]. Machine, arbitrary-precision and complex arguments; fast paths over packed arrays and in Compile\[\].

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= RiemannSiegelZ[{1., 20.5}]
Out[1]= {-0.736305, 0.599329}

In[2]:= RiemannSiegelTheta[10.]
Out[2]= -3.06707
```

### Applications (6)

The value at 0 is Zeta[1/2]

```mathematica
In[3]:= RiemannSiegelZ[0]
Out[3]= Zeta[1/2]
```

Arbitrary precision

```mathematica
In[4]:= N[RiemannSiegelZ[1], 30]
Out[4]= -0.736305462867317734677899828926
```

A machine-real list; the middle point is the first zeta zero

```mathematica
In[5]:= RiemannSiegelZ[{10., 14.134725141734693, 20.}]
Out[5]= {-1.54919, -7.42117*^-16, 1.14784}
```

The function is even

```mathematica
In[6]:= RiemannSiegelZ[-10.] == RiemannSiegelZ[10.]
Out[6]= True
```

The modulus matches zeta on the critical line

```mathematica
In[7]:= Abs[RiemannSiegelZ[25.]] - Abs[Zeta[1/2 + 25. I]]
Out[7]= 0.0
```

A complex argument

```mathematica
In[8]:= RiemannSiegelZ[1.0 + 0.5 I]
Out[8]= -0.650837 + 0.184665*I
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

**Algorithm.** `builtin_riemann_siegel_z` calls `rs_eval(res, 0)`. An exact `0` gives `Zeta[1/2]`, and any other exact argument stays symbolic. A machine `t` goes to `sf_machine_riemann_siegel_z` (or `_z_c`), which calls `flint_hardy_d(0, ...)`, that is, arb's `acb_dirichlet_hardy_z` at a 53-bit target, rounded to doubles. This helper is the one the NDArray kernels and `Compile[]` share. Arbitrary precision uses `flint_num_hardy` at the argument's precision. A real `t` keeps only the real part, since `Im Z` is zero by construction. If arb cannot certify the value, the call stays unevaluated, and so does a machine call whose ball has fewer than 50 correct bits. The defining expression would only repeat the computation without an error bound. A build without FLINT uses `Exp[I theta] Zeta[1/2 + I t]` (`rs_z_expr`).

**Data structures.** `acb_t` balls inside arb, and `double` re/im at the boundary.

**Complexity / limits.** The Riemann–Siegel sum needs about `Sqrt[t/(2 Pi)]` terms. Past `|t| = 10^18` (`RS_Z_MAX_T`), the call stays unevaluated rather than returning an uncertified number.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [RiemannSiegelTheta](../../special-functions/RiemannSiegelTheta/), [Zeta](../../special-functions/Zeta/), [NDArray](../../linear-algebra/NDArray/), [LogGamma](../../special-functions/LogGamma/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST Digital Library of Mathematical Functions, §25.10 (Riemann–Siegel formula, Hardy's Z function).
- Source: [`src/special_functions/riemann_siegel.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/riemann_siegel.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_special_roots.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_roots.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

- `RiemannSiegelZ[t]` is Hardy's function exp(i θ(t)) ζ(1/2 + i t). It is real for real t, and its real zeros are the zeta zeros on the critical line.
- Values come from arb's `acb_dirichlet_hardy_z`. A value arb cannot certify (for example |t| > 10^18) stays unevaluated rather than returning an unreliable number.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine helper is shared with packed arrays and `Compile[]`.
