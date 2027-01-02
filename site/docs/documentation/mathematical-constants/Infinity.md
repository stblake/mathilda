# Infinity

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Infinity`**

is a positive infinite quantity, represented as DirectedInfinity\[1\]. It can be a limit of integration, summation or iteration, a level specification, or a value of arithmetic such as 1/Infinity.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

As a limit of integration

```mathematica
In[1]:= Integrate[Exp[-x^2], {x, -Infinity, Infinity}]
Out[1]= Sqrt[Pi]
```

As a limit of summation

```mathematica
In[2]:= Sum[1/k^2, {k, 1, Infinity}]
Out[2]= 1/6 Pi^2
```

```mathematica
In[3]:= Limit[(1 + 1/n)^n, n -> Infinity]
Out[3]= E

In[4]:= {1/Infinity, Infinity + 10^100, -3 Infinity}
Out[4]= {0, Infinity, -Infinity}
```

Undefined combinations give Indeterminate

```mathematica
In[5]:= Infinity - Infinity
Out[5]= Indeterminate
```

Limiting values of functions

```mathematica
In[6]:= {Exp[-Infinity], ArcTan[Infinity], Log[Infinity]}
Out[6]= {0, 1/2 Pi, Infinity}
```

```mathematica
In[7]:= FullForm[Infinity]
Out[7]= DirectedInfinity[1]
```

To any depth, as a level specification

```mathematica
In[8]:= Flatten[{1, {2, {3, {4}}}}, Infinity]
Out[8]= {1, 2, 3, 4}
```

```mathematica
In[9]:= {Infinity > 10^1000, Max[3, Infinity]}
Out[9]= {True, Infinity}
```

## Implementation notes

**Algorithm.** `Infinity` is a symbol with no definition of its own. `builtin_directedinfinity` turns `DirectedInfinity[1]` into it, and `FullForm` prints it back in that form. Its meaning is in the functions that receive it. `Plus`, `Times` and `Power` have rules for infinite operands: finite terms are absorbed, signs are multiplied, and undefined combinations give `Indeterminate` with a message. Elementary and special functions return their limits, for example `ArcTan[Infinity] = Pi/2`. Integration, summation and limits treat it as an end point.

**Data structures.** One interned symbol; a negative infinity is the product `-1 Infinity`. A machine array cannot hold it: `NDArray[{1., Infinity}]` stays unevaluated.

**Complexity / limits.** Constant time. It is distinct from the result of a machine overflow, which is `Overflow[]`. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/infinity_rules.c`](https://github.com/stblake/mathilda/blob/main/src/infinity_rules.c)
- Specification: [`docs/spec/builtins/mathematical-constants.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/mathematical-constants.md)

## Notes & additional examples

### Notes

`Infinity` is the positive infinite quantity. It is used as a limit in `Integrate`, `Sum`, `Product` and `Limit`, and as "no limit" in level specifications.

- It is stored as `DirectedInfinity[1]`. `-Infinity` is `DirectedInfinity[-1]`, and `ComplexInfinity` is an infinity without a direction.
- Arithmetic with it follows limits. `Infinity - Infinity` and `0 Infinity` are `Indeterminate` and give a message.
- It is not a number: `NumberQ[Infinity]` is `False`. The precision of an exact number is `Infinity`.
- See also: `ComplexInfinity`, `DirectedInfinity`, `Indeterminate`.
