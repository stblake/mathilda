# NumericFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NumericFunction`**

is an attribute that says the value of f\[x1, x2, ...\] is a numeric quantity whenever every xi is one. NumericQ uses it.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Elementary functions have the attribute

```mathematica
In[1]:= MemberQ[Attributes[Sin], NumericFunction]
Out[1]= True
```

Numeric arguments make a numeric value

```mathematica
In[2]:= NumericQ[Sin[1]]
Out[2]= True
```

Nothing is known about a new symbol

```mathematica
In[3]:= NumericQ[f[1]]
Out[3]= False
```

Declare it; the argument must still be numeric

```mathematica
In[4]:= SetAttributes[f, NumericFunction]; {NumericQ[f[1]], NumericQ[f[x]]}
Out[4]= {True, False}
```

Which functions of a family have it?

```mathematica
In[5]:= Select[Names["Bessel*"], MemberQ[Attributes[#], NumericFunction] &]
Out[5]= {"BesselI", "BesselJ", "BesselJZero", "BesselK", "BesselY", "BesselYZero"}
```

## Implementation notes

**What it is.** An attribute name that `string_to_attribute` in `src/attr.c` maps to the flag
`ATTR_NUMERICFUNCTION`. Arithmetic, elementary and special functions receive it when their
modules register them.

**Where it is read.** `is_numeric_quantity` in `src/core.c`, the test behind `NumericQ`, accepts a call
if the head has the flag and every argument is numeric; `is_numeric_argument` also allows lists
of numbers, for functions with parameter lists. In `src/numeric.c` the flag decides whether an
approximate number in a sum or product makes the arguments of a neighbouring call approximate,
so `x[1]` keeps its exact index while `Sin[2]` becomes a number. The evaluator uses it to select
calls that can be evaluated in arbitrary precision and cached.

**Attributes:** none registered.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`NumericFunction` is an attribute. It states that `f[x1, x2, ...]` is a number whenever every `xi`
is a numeric quantity. `NumericQ` relies on it, without computing the value. Give it
to your own function if `N[f[...]]` gives a number for numeric arguments and the function should
be accepted where numeric quantities are required.

It does not make a function evaluate numerically; that needs a definition.
