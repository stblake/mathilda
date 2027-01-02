# $MachinePrecision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MachinePrecision`**

gives the number of decimal digits of precision used for machine-precision numbers.

<details>
<summary>Notes</summary>

Derived from the platform's DBL\_MANT\_DIG -- typically 53\*Log\[10,2\] (~ 15.9546) on IEEE 754 systems.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= $MachinePrecision
Out[1]= 15.9546

In[2]:= $MachineEpsilon
Out[2]= 2.22045*^-16

In[3]:= {$MinMachineNumber, $MaxMachineNumber}
Out[3]= {2.22507*^-308, 1.79769*^308}
```

MPFR, not machine

```mathematica
In[4]:= MachineNumberQ[$MaxNumber]
Out[4]= False
```

### Applications (5)

Decimal digits carried by a machine number

```mathematica
In[5]:= $MachinePrecision
Out[5]= 15.9546
```

A double has a 53-bit significand

```mathematica
In[6]:= $MachinePrecision == 53 Log[10., 2]
Out[6]= True
```

The precision of a machine number is shown as a symbol

```mathematica
In[7]:= Precision[1.5]
Out[7]= MachinePrecision
```

Its numerical value is this constant

```mathematica
In[8]:= N[MachinePrecision]
Out[8]= 15.9546
```

The symbol asks for a machine number

```mathematica
In[9]:= Precision[N[Pi, MachinePrecision]]
Out[9]= MachinePrecision
```

## Implementation notes

**What it is.** A read-only constant set by `system_constants_init` in `src/core.c` through
`register_system_constant`, which stores it as an OwnValue and sets `Protected`. The value
is `NUMERIC_MACHINE_PRECISION_DIGITS`, defined in `src/numeric.h` as `DBL_MANT_DIG` (53
bits) times `log10(2)`.

**Use.** The same macro is used by the C code that compares a requested number of digits
with machine precision, for example in `src/find_fit.c` and `src/random.c`. The user-level
symbol is not read back by that code: it only gives programs the value. The separate symbol
`MachinePrecision` is the one that `N`, `Precision` and the `WorkingPrecision` option
recognise.

**Attributes:** `Protected`.

## References

**See also:** [$MachineEpsilon](../../expression-information/$MachineEpsilon/), [$MinMachineNumber](../../expression-information/$MinMachineNumber/), [$MaxMachineNumber](../../expression-information/$MaxMachineNumber/), [$MaxNumber](../../expression-information/$MaxNumber/), [$MinNumber](../../expression-information/$MinNumber/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$MachinePrecision` is a number, `53 Log[10, 2]`, about 15.95. The symbol
`MachinePrecision`, without the dollar sign, is what `Precision` returns for a machine
number and what `WorkingPrecision` accepts as a request for machine arithmetic. Use the
symbol to choose machine arithmetic, and the number when you need to compute with the digit
count.
