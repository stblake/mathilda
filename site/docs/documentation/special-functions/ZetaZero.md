# ZetaZero

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ZetaZero[k]`**

**`ZetaZero[k, t]`**

The k-th nontrivial zero 1/2 + I t of the Riemann zeta function above the real axis (k \> 0), or the |k|-th below it (k \< 0). Symbolic for an exact k; N gives the value at any precision, with the index certified (Gram/Rosser isolation and Turing's method). ZetaZero\[k, t\] is the k-th zero above height t.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= N[ZetaZero[1]]
Out[1]= 0.5 + 14.1347*I

In[2]:= N[Im[ZetaZero[1000]], 30]
Out[2]= 1419.42248094599568646598903808

In[3]:= N[ZetaZero[10^6]]
Out[3]= 0.5 + 600270.0*I
```

### Applications (6)

An exact index stays symbolic

```mathematica
In[4]:= ZetaZero[1]
Out[4]= ZetaZero[1]
```

The first nontrivial zero to 40 digits

```mathematica
In[5]:= N[ZetaZero[1], 40]
Out[5]= 0.5000000000000000000000000000000000000000 + 14.13472514173469379045725198356247027078*I
```

A negative index gives the conjugate zero below the axis

```mathematica
In[6]:= N[ZetaZero[-2]]
Out[6]= 0.5 - 21.022*I
```

Threads over a list of indices

```mathematica
In[7]:= N[ZetaZero[{1, 2, 3, 4}]]
Out[7]= {0.5 + 14.1347*I, 0.5 + 21.022*I, 0.5 + 25.0109*I, 0.5 + 30.4249*I}
```

The first zero above height 100

```mathematica
In[8]:= N[ZetaZero[1, 100]]
Out[8]= 0.5 + 101.318*I
```

The gap between the 9th and 10th zeros

```mathematica
In[9]:= Im[N[ZetaZero[10], 25]] - Im[N[ZetaZero[9], 25]]
Out[9]= 1.768681596505142453974312
```

## Algorithm

Mathilda -- ZetaZero[k], the k-th nontrivial zero of the Riemann zeta function: 1/2 + I t_k, t_k the k-th positive zero of the Hardy function RiemannSiegelZ (on the critical line; every zero computed so far lies on it). ZetaZero[-k] is the conjugate, the k-th zero below the real axis.

The index is the whole argument, so an exact ZetaZero[k] stays symbolic and N gives its value: the head is NHoldFirst (N must not turn k into a Real, which is not an index), and N reaches the value through numeric_register_held_value. ZetaZero[x] for a number x that is not a nonzero integer (0, 2.5, 1.) emits ZetaZero::intnz and stays unevaluated.

Numerics: flint_num_zeta_zero (arb's acb_dirichlet_hardy_z_zero), which certifies the index -- the zeros are separated by Gram / Rosser blocks and counted with Turing's method, so the k-th zero is the k-th and not merely a zero near the Gram-point estimate -- and refines the zero at the requested precision. A machine request is computed at 53 bits and lowered to a machine Complex. Without FLINT the call stays unevaluated under N.

Surfaces: no machine-number argument exists (the index is an exact integer, and a Real index is an error), so there is no element-wise NDArray / packed / Compile[] kernel to provide; the audits' EXEMPT entries record this.

Memory contract: builtins take ownership of res but never free it; they return NULL (unevaluated) or an owned result.

## Implementation notes

**Algorithm.** `builtin_zetazero` never evaluates an exact index. It returns `NULL`, so `ZetaZero[k]` stays symbolic. For a number that is not a nonzero integer (`0`, `2.5`, `1.`), it first emits `ZetaZero::intnz`. The head is `NHoldFirst`, and `N` reaches the value through `numeric_register_held_value("ZetaZero", zz_numeric)`. `zz_numeric` calls `flint_num_zeta_zero`, which wraps arb's `acb_dirichlet_hardy_z_zero`. arb isolates the zeros in Gram/Rosser blocks and counts them with Turing's method, so the k-th zero is certified to be the k-th, then refines it to the requested precision. A machine request is computed at 53 bits and lowered to a machine `Complex`. A negative index gives the conjugate. `ZetaZero[k, t]` (`zz_numeric_above`) estimates the index of the first zero above `t` from the Riemann–von Mangoldt count `theta(t)/pi + 1`. It corrects that estimate against certified zeros with `zz_im_above` and then returns `ZetaZero[j + k - 1]`.

**Data structures.** `Expr` integers for the index, and `acb_t` inside arb.

**Complexity / limits.** The index is an exact integer, so no machine-number argument exists and there is no element-wise NDArray, packed or `Compile[]` kernel. The audit tools' `EXEMPT` lists record this. Without FLINT, the call stays unevaluated under `N`.

**Attributes:** `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.

## References

**See also:** [RiemannSiegelZ](../../special-functions/RiemannSiegelZ/), [N](../../arithmetic/N/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- F. Johansson et al., Arb: `acb_dirichlet_hardy_z_zero` (Gram/Rosser block isolation and Turing's method).
- Source: [`src/special_functions/zetazero.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/zetazero.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)
- Tests: [`tests/test_special_zeros.c`](https://github.com/stblake/mathilda/blob/main/tests/test_special_zeros.c)

## Notes & additional examples

### Notes

- `ZetaZero[k]` is the k-th nontrivial zero 1/2 + i tₖ of `Zeta` above the real axis. `ZetaZero[-k]` is its conjugate, and `ZetaZero[k, t]` is the k-th zero above height t.
- The head is `NHoldFirst`, so `N` never turns the index into a real. The index is certified by arb's Gram/Rosser isolation and Turing's method, so the k-th zero returned really is the k-th.
- A number that is not a nonzero integer (`ZetaZero[0]`, `ZetaZero[2.5]`) emits `ZetaZero::intnz` and stays unevaluated.
- There is no packed or `Compile[]` form, because the argument is always an exact integer. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
