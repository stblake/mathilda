# SetPrecision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SetPrecision[x, n]`**

Returns an expression equivalent to x with numeric values re-rounded or promoted to n decimal digits of precision. SetPrecision\[x, Infinity\] replaces each approximate number by its exact rational value. Requires a USE\_MPFR build for n \> MachinePrecision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= SetPrecision[1.5, 30]
Out[1]= 1.50000000000000000000000000000

In[2]:= Precision[SetPrecision[1.5, 30]]
Out[2]= 30.0

In[3]:= SetPrecision[Pi, 50]
Out[3]= 3.1415926535897932384626433832795028841971693993751

In[4]:= SetPrecision[1/3, 40]
Out[4]= 0.3333333333333333333333333333333333333333
```

The binary digits of the machine number 0.1, not those of 1/10

```mathematica
In[5]:= SetPrecision[0.1, 30]
Out[5]= 0.100000000000000005551115123126
```

Its exact value as a fraction

```mathematica
In[6]:= SetPrecision[0.1, Infinity]
Out[6]= 3602879701896397/36028797018963968
```

Back to a machine number

```mathematica
In[7]:= SetPrecision[N[Pi, 50], MachinePrecision]
Out[7]= 3.14159
```

Threads over lists

```mathematica
In[8]:= SetPrecision[{1/3, Sqrt[2]}, 20]
Out[8]= {0.33333333333333333333, 1.4142135623730950488}
```

Every number in a symbolic expression is converted

```mathematica
In[9]:= SetPrecision[x/3 + Pi, 10]
Out[9]= 3.141592654 + 0.3333333333 x
```

## Implementation notes

**Algorithm.** `builtin_set_precision` reads the second argument with `parse_prec_arg` into a `NumericSpec` and converts the first with `numericalize`, the engine behind `N`. A positive number of digits gives arbitrary-precision (MPFR) numbers of the matching bit width; `MachinePrecision` gives machine numbers; `Infinity` replaces each approximate number by its exact rational value (`internal_exact_value`). A machine number is extended with its own binary digits, so `SetPrecision[0.1, 30]` shows the difference between the machine number and 1/10.

**Complexity / limits.** The requested precision is kept between `$MinPrecision` and `$MaxPrecision`. Zero or a negative number gives `SetPrecision::precbd` and the call stays unevaluated. Precision is a fixed width: it does not shrink as errors accumulate. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

- Source: [`src/precision.c`](https://github.com/stblake/mathilda/blob/main/src/precision.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)

## Notes & additional examples

### Notes

`SetPrecision[x, n]` returns a value equal to `x` but carrying `n` digits of precision; the printed form may look unchanged while the internal precision is raised (confirm with `Precision`). Padding extra digits onto a machine-precision number introduces meaningless trailing bits, so only widen precision when the original value genuinely has them.
