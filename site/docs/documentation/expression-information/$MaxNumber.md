# $MaxNumber

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MaxNumber`**

gives the maximum arbitrary-precision number that can be represented on this computer system.

<details>
<summary>Notes</summary>

With USE\_MPFR builds, this is the largest finite value at machine precision under MPFR's current exponent range; otherwise it equals $MaxMachineNumber.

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

The largest number Mathilda can represent

```mathematica
In[5]:= $MaxNumber
Out[5]= 2.09858*^323228496
```

Far beyond the machine range

```mathematica
In[6]:= $MaxNumber > $MaxMachineNumber
Out[6]= True
```

An approximate number

```mathematica
In[7]:= Head[$MaxNumber]
Out[7]= Real
```

Its number of decimal digits before the point

```mathematica
In[8]:= Log[10, $MaxNumber]
Out[8]= 3.23228*^8
```

Too large for a machine number, but far inside this range

```mathematica
In[9]:= N[10^400] < $MaxNumber
Out[9]= True
```

## Implementation notes

**What it is.** A read-only constant computed at startup by `system_constants_init` in
`src/core.c`. With MPFR the code creates a 53-bit number, sets it to positive infinity with
`mpfr_set_inf` and steps down once with `mpfr_nextbelow`. The result is the largest finite
value at MPFR's current maximum exponent. It is stored with `expr_new_mpfr_move` as an
arbitrary-precision number.

**Without MPFR.** There is no wider type, so the constant is `DBL_MAX`, the same as
`$MaxMachineNumber`.

**Attributes.** `register_system_constant` adds the OwnValue and sets `Protected`. Because
the exponent range is read from MPFR, the value can differ between builds.

**Attributes:** `Protected`.

## References

**See also:** [$MachinePrecision](../../expression-information/$MachinePrecision/), [$MachineEpsilon](../../expression-information/$MachineEpsilon/), [$MinMachineNumber](../../expression-information/$MinMachineNumber/), [$MaxMachineNumber](../../expression-information/$MaxMachineNumber/), [$MinNumber](../../expression-information/$MinNumber/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$MaxNumber` is the largest finite number that the arbitrary-precision type can hold at
machine precision. Numbers between `$MaxMachineNumber` and `$MaxNumber` are
arbitrary-precision numbers. A computation that passes even `$MaxNumber` gives `Overflow[]`
with the message `General::ovfl`.

Exact integers are not limited by it; their size is bounded by memory. In a build without
MPFR, `$MaxNumber` equals `$MaxMachineNumber`.
