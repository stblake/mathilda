# Integer

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Integer`**

is the head of integers of any size. \_Integer is a pattern for an integer.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The head of every integer

```mathematica
In[1]:= Head[42]
Out[1]= Integer
```

Large integers have the same head

```mathematica
In[2]:= Head[2^100]
Out[2]= Integer
```

Select the integers in a list

```mathematica
In[3]:= Cases[{1, 2.5, x, 3/2, -4}, _Integer]
Out[3]= {1, -4}
```

A definition for integers only

```mathematica
In[4]:= f[n_Integer] := n^2; {f[3], f[3.], f[x]}
Out[4]= {9, f[3.0], f[x]}
```

Replace integer powers only

```mathematica
In[5]:= x^3 + x^(1/2) /. x^n_Integer -> y[n]
Out[5]= Sqrt[x] + y[3]
```

The type of an argument of a compiled function

```mathematica
In[6]:= c = Compile[{{n, _Integer}}, n^2 + 1]; c[100]
Out[6]= 10001
```

## Implementation notes

**What it is.** The symbol that `Head` returns for an integer. It has the attribute `Protected`, no value and no function.

**Representation.** An integer that fits in 64 bits is stored as a node of type `EXPR_INTEGER`, a larger one as `EXPR_BIGINT`, a GMP number.
Both have the head `Integer`; `MachineIntegerQ` tells them apart. Results are normalised, so a value that fits in 64 bits is always
stored in the small form.

**Who reads it.** The pattern matcher compares the head of a number with the one in `Blank[Integer]` without building an expression.
`Compile` reads `_Integer` in an argument declaration as the type of a 64-bit integer register.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_rule_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rule_dispatch.c)

## Notes & additional examples

### Notes

`Integer` is the head of integers, whatever their size. It is used in patterns: `_Integer` matches an explicit integer. A symbol never matches, even
if it is assumed to be an integer. The domain of integers, for use in `Element` and `Solve`, is `Integers`.

To convert a number to an integer use `Round`, `Floor`, `Ceiling` or `IntegerPart`.
