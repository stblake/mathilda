# RatCanonPrototype

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RatCanonPrototype[expr] (Phase-1 prototype) reduces a rational function over the differential/algebraic tower of expr via one FLINT reduction.`**

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Cancels a common factor

```mathematica
In[1]:= RatCanonPrototype[(x^2 - 1)/(x - 1)]
Out[1]= 1 + x
```

Combines fractions

```mathematica
In[2]:= RatCanonPrototype[1/(x - y) - 1/(x + y)]
Out[2]= (2 y)/(x^2 - y^2)
```

```mathematica
In[3]:= RatCanonPrototype[x/(x + 1) + 1/(x + 1)]
Out[3]= 1
```

The exponential counts as one variable

```mathematica
In[4]:= RatCanonPrototype[(E^(2 x) - 1)/(E^x - 1)]
Out[4]= 1 + E^x
```

So does a logarithm

```mathematica
In[5]:= RatCanonPrototype[(Log[x]^2 - 1)/(Log[x] + 1)]
Out[5]= -1 + Log[x]
```

And an undefined function

```mathematica
In[6]:= RatCanonPrototype[(f[x]^2 - 1)/(f[x] - 1)]
Out[6]= 1 + f[x]
```

Sqrt[x] and x count as unrelated, so nothing cancels

```mathematica
In[7]:= RatCanonPrototype[(x - 1)/(Sqrt[x] - 1)]
Out[7]= (-1 + x)/(-1 + Sqrt[x])
```

The full version knows that Sqrt[x]^2 is x

```mathematica
In[8]:= RatCanonNormalize[(x - 1)/(Sqrt[x] - 1)]
Out[8]= 1 + Sqrt[x]
```

In the same way the factor x + I is not found

```mathematica
In[9]:= RatCanonPrototype[(x + I)/(x^2 + 1)]
Out[9]= (I + x)/(1 + x^2)
```

Sines and cosines are not supported: the input is returned

```mathematica
In[10]:= RatCanonPrototype[Sin[x]^2 + Cos[x]^2]
Out[10]= RatCanonPrototype[Cos[x]^2 + Sin[x]^2]
```

## Implementation notes

**Algorithm.** `builtin_ratcanon_prototype` makes a round trip through plain rational functions. `rcp_forward` walks the expression and replaces the imaginary unit, each logarithm or inverse trigonometric function, and each fractional power of a symbolic base by a fresh symbol. Their arguments are not examined. `flint_rational_together` then reduces the result over the rationals in one step. `rcp_backward` puts the functions back, and one evaluation applies relations such as `I^2 == -1` and `Sqrt[x]^2 == x`. If the reduction declines, the builtin returns `NULL` and the call stays unevaluated.

**Data structures.** An `RcpMap` lists pairs of function and fresh symbol. Equal functions share one symbol. Names already in the input are skipped.

**Complexity / limits.** The cost is one multivariate greatest common divisor in FLINT. Relations between the new symbols are unknown during the reduction, so a factor that depends on them is not cancelled. `RatCanonNormalize` in the same file handles such relations. There are no options. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/poly/ratcanon.c`](https://github.com/stblake/mathilda/blob/main/src/poly/ratcanon.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_ratcanon_spec.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ratcanon_spec.c)

## Notes & additional examples

### Notes

- `RatCanonPrototype[expr]` brings a rational expression in `x`, `E^x`, `Log[x]`, `Sqrt[x]` and similar functions to one reduced fraction.
- Each such function is replaced by a new variable. Relations between them are not used, so the result can keep a common factor.
- Input that the reduction does not accept stays unevaluated: a plain number, machine numbers, an equation, sines and cosines, or a radical of a number such as `1/(1 + Sqrt[2])`.
- It is an internal helper. In ordinary work use `Together`, `Cancel` or `Simplify`.
- See also `RatCanonNormalize`, `Together`, `Cancel`, `Simplify`.
