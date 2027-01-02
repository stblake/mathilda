# SetAccuracy

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SetAccuracy[x, n]`**

Returns an expression equivalent to x with numeric values re-rounded or promoted to n decimal digits of accuracy; SetAccuracy\[x, Infinity\] gives exact values. Requires a USE\_MPFR build for high-accuracy outputs.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= SetAccuracy[1.5, 30]
Out[1]= 1.500000000000000000000000000000

In[2]:= Accuracy[SetAccuracy[1.5, 30]]
Out[2]= 30.8239

In[3]:= SetAccuracy[Pi, 30]
Out[3]= 3.141592653589793238462643383280

In[4]:= SetAccuracy[123.456, 20]
Out[4]= 123.45600000000000306954
```

Accuracy counts digits after the decimal point, so a larger number gets more digits in all

```mathematica
In[5]:= SetAccuracy[1000 Pi, 20]
Out[5]= 3141.59265358979323846264
```

Precision counts all digits

```mathematica
In[6]:= SetPrecision[1000 Pi, 20]
Out[6]= 3141.5926535897932385
```

Threads over lists

```mathematica
In[7]:= SetAccuracy[{1/3, 2/7}, 5]
Out[7]= {0.33333, 0.28571}
```

Infinite accuracy gives the exact value of the machine number

```mathematica
In[8]:= SetAccuracy[2.5, Infinity]
Out[8]= 5/2
```

Every number in a symbolic expression is converted

```mathematica
In[9]:= SetAccuracy[x/3 + 1000/7, 8]
Out[9]= 142.85714286 + 0.33333333 x
```

## Implementation notes

**Algorithm.** `builtin_set_accuracy` turns the accuracy `n`, digits after the decimal point, into a precision and converts with `numericalize`, the engine behind `N`. For a number `x` the precision is `n + log10(Abs[x])`, rounded up to a whole digit and at least 1; the logarithm comes from `value_log10_abs`, which works for numbers far outside the machine range. In a compound expression each number gets its own conversion at its own magnitude.

- `Infinity` gives the exact value of every approximate number (`internal_exact_value`).
- `MachinePrecision` converts to machine numbers.
- A number too small to have any digit at the requested accuracy becomes an arbitrary-precision zero.

**Complexity / limits.** Results are arbitrary-precision (MPFR) numbers with a fixed number of bits; the accuracy of later results is not tracked. Precision is kept in whole digits, so `Accuracy` of the result can exceed `n` by up to one digit. An accuracy of 0 or less is accepted only while it leaves at least a part of a digit, as for `SetAccuracy[12345.6, -2]`; otherwise the call stays unevaluated. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

- Source: [`src/precision.c`](https://github.com/stblake/mathilda/blob/main/src/precision.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_numeric.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric.c)
- Tests: [`tests/test_numeric_tower_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_review.c)
- Tests: [`tests/test_numeric_tower_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_stress.c)

## Notes & additional examples

### Notes

`SetAccuracy[x, n]` returns a value equal to `x` with `n` digits of accuracy (digits past the decimal point); use `Accuracy` to confirm, since the printed form often looks unchanged. It is the absolute-magnitude counterpart to `SetPrecision`.
