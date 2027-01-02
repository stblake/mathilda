# HeavisideTheta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HeavisideTheta[x]`**

represents the Heaviside theta function, 0 for x \< 0 and 1 for x \> 0; HeavisideTheta\[0\] has no value and stays unevaluated. HeavisideTheta\[x1, x2, ...\] is the multidimensional theta function, 1 only when every xi is positive. D\[HeavisideTheta\[x\], x\] = DiracDelta\[x\].

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= HeavisideTheta[{-2, 3, 0.5}]
Out[1]= {0, 1, 1}
```

No value at the jump, unlike UnitStep

```mathematica
In[2]:= {HeavisideTheta[0], UnitStep[0]}
Out[2]= {HeavisideTheta[0], 1}
```

Several arguments give a product, here 0

```mathematica
In[3]:= HeavisideTheta[1, -2, x]
Out[3]= 0
```

Arguments known to be positive drop out

```mathematica
In[4]:= HeavisideTheta[3, x]
Out[4]= HeavisideTheta[x]
```

The derivative is an impulse

```mathematica
In[5]:= D[HeavisideTheta[x], x]
Out[5]= DiracDelta[x]
```

```mathematica
In[6]:= Integrate[HeavisideTheta[x - 1] Exp[-x], {x, -Infinity, Infinity}]
Out[6]= 1/E

In[7]:= LaplaceTransform[HeavisideTheta[t - 2], t, s]
Out[7]= 1/(E^(2 s) s)

In[8]:= InverseLaplaceTransform[Exp[-2 s]/s, s, t]
Out[8]= HeavisideTheta[-2 + t]

In[9]:= Refine[HeavisideTheta[x], x > 0]
Out[9]= 1

In[10]:= Integrate[DiracDelta[x], x]
Out[10]= HeavisideTheta[x]
```

A switch closed at t = 1

```mathematica
In[11]:= DSolve[{y'[t] + y[t] == HeavisideTheta[t - 1], y[0] == 0}, y[t], t]
Out[11]= {{y[t] -> (1 - E^(1 - t)) HeavisideTheta[-1 + t]}}
```

## Implementation notes

**Algorithm.** `HeavisideTheta` is defined by rules in `distributions.m`. A positive real argument, exact or approximate, gives 1 and a negative one gives 0. An argument of 0 matches no rule. With several arguments, positive ones are removed and a negative one makes the product 0.

The calculus functions know it from C code:

- `D` gives `DiracDelta` times the derivative of the argument (`calculus/deriv.c`).
- `Integrate` finds the points where the argument changes sign and splits the range there.
- The Laplace and Fourier transforms and `DSolve` accept it and return it for delayed terms.

**Data structures.** Rules on ordinary expressions. Machine numbers in packed lists, `NDArray`s and `Compile[]` use the kernel `heavisidetheta_machine_r`, which declines at 0.

**Complexity / limits.** Constant time per argument. Products of steps in the same variable are not merged by the evaluator. Complex arguments stay unevaluated. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Orderless`, `Protected`.

## References

**See also:** [DiracDelta](../../special-functions/DiracDelta/), [Refine](../../simplification/Refine/), [Simplify](../../simplification/Simplify/), [UnitStep](../../elementary-functions/UnitStep/), [Limit](../../calculus/Limit/), [Integrate](../../calculus/Integrate/)

- Source: [`src/internal/distributions.m`](https://github.com/stblake/mathilda/blob/main/src/internal/distributions.m)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_diracdelta_normal.c`](https://github.com/stblake/mathilda/blob/main/tests/test_diracdelta_normal.c)

## Notes & additional examples

### Notes

`HeavisideTheta[x]` is 1 for `x > 0` and 0 for `x < 0`. `HeavisideTheta[x1, x2, ...]` is 1 when every argument is positive and 0 when one is negative.

- At `x = 0` it has no value and stays unevaluated. It is a generalised function whose derivative is `DiracDelta`. `UnitStep` is the ordinary step function, with the value 1 at 0 and derivative 0 away from it.
- Use it to switch terms on in differential equations and transforms.
- Use `Refine` or `Assuming` with the sign of a symbolic argument.
- See also: `DiracDelta`, `UnitStep`, `HeavisidePi`.
