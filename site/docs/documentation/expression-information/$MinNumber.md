# $MinNumber

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MinNumber`**

gives the minimum positive arbitrary-precision number that can be represented on this computer system.

<details>
<summary>Notes</summary>

With USE\_MPFR builds, this is the smallest positive value at machine precision under MPFR's current exponent range; otherwise it equals $MinMachineNumber.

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

The smallest positive number Mathilda can represent

```mathematica
In[5]:= $MinNumber
Out[5]= 2.38256*^-323228497
```

Far below the machine range

```mathematica
In[6]:= 0 < $MinNumber < $MinMachineNumber
Out[6]= True
```

An approximate number

```mathematica
In[7]:= Head[$MinNumber]
Out[7]= Real
```

Its decimal exponent

```mathematica
In[8]:= Log[10, $MinNumber]
Out[8]= -3.23228*^8
```

Too small for a machine number, but far inside this range

```mathematica
In[9]:= N[10^-400] > $MinNumber
Out[9]= True
```

## Implementation notes

**What it is.** A read-only constant computed at startup by `system_constants_init` in
`src/core.c`. With MPFR the code creates a 53-bit number, sets it to positive zero with
`mpfr_set_zero` and steps up once with `mpfr_nextabove`. That gives the smallest positive
value at MPFR's current minimum exponent. `expr_new_mpfr_move` stores it as an
arbitrary-precision number.

**Without MPFR.** The constant is `DBL_MIN`, the same as `$MinMachineNumber`.

**Attributes.** `register_system_constant` adds the OwnValue and sets `Protected`. The
exponent range is the one MPFR reports, so the value can differ between builds.

**Attributes:** `Protected`.

## References

**See also:** [$MachinePrecision](../../expression-information/$MachinePrecision/), [$MachineEpsilon](../../expression-information/$MachineEpsilon/), [$MinMachineNumber](../../expression-information/$MinMachineNumber/), [$MaxMachineNumber](../../expression-information/$MaxMachineNumber/), [$MaxNumber](../../expression-information/$MaxNumber/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$MinNumber` is the smallest positive number that the arbitrary-precision type can hold at
machine precision. A nonzero result that is smaller in magnitude gives `Underflow[]` with the
message `General::unfl`; it is not replaced by zero. In a build without MPFR, `$MinNumber`
equals `$MinMachineNumber`.
