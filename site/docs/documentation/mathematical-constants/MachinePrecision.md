# MachinePrecision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MachinePrecision`**

is the precision of machine numbers, about 15.95 decimal digits. Precision gives it for a machine number; WorkingPrecision -\> MachinePrecision and N\[expr, MachinePrecision\] ask for machine arithmetic.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

As a number of decimal digits

```mathematica
In[1]:= N[MachinePrecision]
Out[1]= 15.9546
```

From the 53 binary digits of a double

```mathematica
In[2]:= N[53 Log10[2]]
Out[2]= 15.9546
```

The precision of a machine number

```mathematica
In[3]:= Precision[1.5]
Out[3]= MachinePrecision
```

```mathematica
In[4]:= {N[Pi, MachinePrecision], N[Pi, 30]}
Out[4]= {3.14159, 3.14159265358979323846264338328}

In[5]:= Map[Precision, {1, 1., N[1, 20]}]
Out[5]= {Infinity, MachinePrecision, 20.0}
```

One machine number makes the result one

```mathematica
In[6]:= Precision[N[Pi, 30] + 1.]
Out[6]= MachinePrecision
```

```mathematica
In[7]:= SetPrecision[1/3, MachinePrecision]
Out[7]= 0.333333

In[8]:= NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> MachinePrecision]
Out[8]= 0.746824
```

The default setting of numerical functions

```mathematica
In[9]:= Options[NIntegrate, WorkingPrecision]
Out[9]= {WorkingPrecision -> MachinePrecision}
```

## Implementation notes

**Algorithm.** `MachinePrecision` is an exact numeric constant. `N` gives it the value `53 Log10[2] = 15.9546`, from the constant table in `numeric.c`. Used as a precision argument, `parse_precision_arg` recognises the symbol before any value is taken and selects the machine path. That path works with doubles and calls the compiled kernels. A numeric precision selects arbitrary-precision numbers with the matching number of bits.

`Precision` returns the symbol for every machine real, and for an expression that contains one. The numerical functions have it as the default of `WorkingPrecision`.

**Data structures.** One interned symbol and one row in the constant table. A machine number is an IEEE double with 53 significant bits.

**Complexity / limits.** Constant time. Machine arithmetic has a limited range; results beyond it are kept as extended numbers with the same 53 bits. Attributes: `Constant`, `Protected`.

**Attributes:** `Constant`, `Protected`.

## References

- Source: [`src/numeric.c`](https://github.com/stblake/mathilda/blob/main/src/numeric.c)
- Specification: [`docs/spec/builtins/mathematical-constants.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/mathematical-constants.md)

## Notes & additional examples

### Notes

`MachinePrecision` stands for the precision of ordinary floating-point numbers, about 15.95 decimal digits. It can be used wherever a precision is asked for: in `N`, `SetPrecision` and the option `WorkingPrecision`.

- With `MachinePrecision` the calculation uses the processor's double-precision arithmetic, which is fast. A number, such as `WorkingPrecision -> 16`, asks for software arithmetic with that many digits instead.
- `Precision` returns the symbol itself and not its value. That separates machine numbers from others with nearly the same number of digits.
- See also: `Precision`, `N`, `SetPrecision`, `WorkingPrecision`, `$MachinePrecision`.
