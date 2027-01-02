# Real

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Real`**

is the head of approximate real numbers. As a type specification in Read and ReadList it reads a number, always returned as an approximate number (C/Fortran E notation is accepted).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The head of approximate numbers

```mathematica
In[1]:= Head[3.14]
Out[1]= Real
```

Arbitrary-precision numbers have the same head

```mathematica
In[2]:= Head[N[Pi, 30]]
Out[2]= Real
```

Select the approximate real numbers

```mathematica
In[3]:= Cases[{1, 2.5, x, 3/2, 1. + 2. I}, _Real]
Out[3]= {2.5}
```

A definition for approximate numbers only

```mathematica
In[4]:= f[x_Real] := "approximate"; f[_] := "other"; {f[2.], f[2], f[Pi]}
Out[4]= {"approximate", "other", "other"}
```

The type of an argument of a compiled function

```mathematica
In[5]:= c = Compile[{{x, _Real}}, x^2 + 1]; c[1.5]
Out[5]= 3.25
```

Read numbers from a file as approximate numbers

```mathematica
In[6]:= s = OpenWrite["/tmp/mathilda_real.txt"]; WriteString[s, "6.022e23 42"]; Close[s]; ReadList["/tmp/mathilda_real.txt", Real]
Out[6]= {6.022*^23, 42.0}
```

## Implementation notes

**What it is.** A symbol with two uses and no function of its own.

**Head.** `Head` returns `Real` for a machine number, stored as a `double` in a node of type `EXPR_REAL`, and for an arbitrary-precision
number, an MPFR value in a node of type `EXPR_MPFR`. The pattern `_Real` therefore matches both. `MachineNumberQ` tells
them apart. `Compile` reads `_Real` in an argument declaration as the type of a machine number.

**Type for reading.** `type_from_symbol` in `src/io/read.c` maps the symbol to the reader `RT_REAL` for `Read` and `ReadList`. It accepts an
optional sign, digits, a decimal point and an exponent written with `E` or `e`, and always gives an approximate number. The type `Number`
gives an integer if the text has neither a point nor an exponent.

**Attributes:** `Protected`.

## References

- Source: [`src/io/read.c`](https://github.com/stblake/mathilda/blob/main/src/io/read.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

`Real` is the head of approximate real numbers, both machine numbers and arbitrary-precision numbers. The pattern `_Real` matches them. It does
not match integers, fractions or exact constants such as `Pi`, although these are real numbers in the mathematical sense; the domain is
called `Reals`. A complex number has the head `Complex`.

In `Read` and `ReadList`, `Real` is a type: numbers are read as approximate numbers, even if they are written without a decimal
point, and the exponent notation `1.5e3` is accepted.
