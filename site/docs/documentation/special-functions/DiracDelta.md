# DiracDelta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DiracDelta[x]`**

is the Dirac delta distribution: zero for real x other than 0, with integral 1 over any interval that contains 0 in its interior.

**`DiracDelta[x1, x2, ...]`**

is the product of the deltas of the xi.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Zero away from the origin

```mathematica
In[1]:= DiracDelta[{-1, 2, 0.5}]
Out[1]= {0, 0, 0}
```

No value at the origin

```mathematica
In[2]:= DiracDelta[0]
Out[2]= DiracDelta[0]
```

The defining property

```mathematica
In[3]:= Integrate[DiracDelta[x - 2] Cos[x], {x, -Infinity, Infinity}]
Out[3]= Cos[2]
```

```mathematica
In[4]:= Integrate[DiracDelta[x - a] f[x], {x, -Infinity, Infinity}]
Out[4]= f[a]
```

Zero when the point is outside the range

```mathematica
In[5]:= Integrate[DiracDelta[x - 2] Cos[x], {x, 3, 5}]
Out[5]= 0
```

Scaling divides by Abs of the slope

```mathematica
In[6]:= Integrate[DiracDelta[2 x], {x, -Infinity, Infinity}]
Out[6]= 1/2
```

One contribution from each root

```mathematica
In[7]:= Integrate[DiracDelta[x^2 - 4] x^2, {x, -Infinity, Infinity}]
Out[7]= 2
```

The derivative picks out minus the slope

```mathematica
In[8]:= Integrate[DiracDelta'[x] Exp[3 x], {x, -Infinity, Infinity}]
Out[8]= -3
```

```mathematica
In[9]:= Integrate[DiracDelta[x], x]
Out[9]= HeavisideTheta[x]

In[10]:= LaplaceTransform[DiracDelta[t - 3], t, s]
Out[10]= E^(-3 s)
```

Even, so a canonical sign is chosen

```mathematica
In[11]:= DiracDelta[1 - x]
Out[11]= DiracDelta[-1 + x]
```

An oscillator struck at t = 1

```mathematica
In[12]:= DSolve[{y''[t] + y[t] == DiracDelta[t - 1], y[0] == 0, y'[0] == 0}, y[t], t]
Out[12]= {{y[t] -> HeavisideTheta[-1 + t] Sin[-1 + t]}}
```

## Implementation notes

**Algorithm.** `DiracDelta` is defined by rules in `distributions.m`. A nonzero real argument gives 0, and so does a product with one such factor. An argument with a visible minus sign is flipped, since the impulse is even, and a numeric factor `c` is taken out as `1/Abs[c]`. The derivatives are 0 away from the origin.

Integration is done in C by `integrate_dirac_try` (`calculus/integrate_dirac.c`), which runs before the other methods:

1. The roots `r` of the argument `g(x)` inside the range are found.
2. Each root adds the other factor at `r` divided by `Abs[g'(r)]`. A root at an end of the range counts half.
3. For a derivative of order `n` of the impulse, the other factor is differentiated `n` times with the sign `(-1)^n`.
4. Without limits the result is a `HeavisideTheta`.

`D[HeavisideTheta[x], x]` produces it, and the Laplace and Fourier transforms and `DSolve` accept it.

**Data structures.** Rules on ordinary expressions; there is no array or compiled kernel, because the head has no numeric value at its support.

**Complexity / limits.** The roots of the argument must be found exactly; otherwise the integral stays unevaluated. Products of impulses at the same point have no meaning and are not checked. Attributes: `Listable`, `Orderless`, `Protected`.

**Attributes:** `Listable`, `Orderless`, `Protected`.

## References

**See also:** [HeavisideTheta](../../special-functions/HeavisideTheta/), [Refine](../../simplification/Refine/), [Simplify](../../simplification/Simplify/), [UnitStep](../../elementary-functions/UnitStep/), [Limit](../../calculus/Limit/), [Integrate](../../calculus/Integrate/)

- Source: [`src/internal/distributions.m`](https://github.com/stblake/mathilda/blob/main/src/internal/distributions.m)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_diracdelta_normal.c`](https://github.com/stblake/mathilda/blob/main/tests/test_diracdelta_normal.c)
- Tests: [`tests/test_dsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve.c)

## Notes & additional examples

### Notes

`DiracDelta[x]` is the Dirac delta, a unit impulse at 0. It is a generalised function: it is 0 for every nonzero real argument, and `Integrate[DiracDelta[x - a] f[x], {x, -Infinity, Infinity}]` is `f[a]`. `DiracDelta[x1, x2, ...]` is the product of one-dimensional impulses.

- `DiracDelta[0]` has no value and stays unevaluated.
- It acts only under exact `Integrate`, the transforms and `DSolve`. Numerical integration samples points and does not see it.
- An impulse exactly at an end of the integration range counts half.
- `DiracDelta'[x]`, `DiracDelta''[x]` and so on are its derivatives.
- See also: `HeavisideTheta`, `KroneckerDelta`, `Integrate`.
