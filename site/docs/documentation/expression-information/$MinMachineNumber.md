# $MinMachineNumber

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MinMachineNumber`**

gives the smallest positive machine-precision number that can be represented in normalized form on this computer system.

<details>
<summary>Notes</summary>

Equals the platform's DBL\_MIN.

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

The smallest positive normalised machine number

```mathematica
In[5]:= $MinMachineNumber
Out[5]= 2.22507*^-308
```

A power of two

```mathematica
In[6]:= $MinMachineNumber == 2^-1022
Out[6]= True
```

Halving leaves the normalised range

```mathematica
In[7]:= MachineNumberQ /@ {$MinMachineNumber, $MinMachineNumber/2}
Out[7]= {True, False}
```

The quotient is not rounded to zero

```mathematica
In[8]:= $MinMachineNumber/2 > 0
Out[8]= True
```

Exp of anything smaller is not a machine number

```mathematica
In[9]:= Log[$MinMachineNumber]
Out[9]= -708.396
```

## Implementation notes

**What it is.** A read-only constant with the value `DBL_MIN` from `<float.h>`, the smallest
positive normalised `double`. `system_constants_init` in `src/core.c` passes it to
`register_system_constant`, which stores the OwnValue and sets the `Protected` attribute.

**Policy.** Mathilda regards a machine number as one with a 53-bit significand and a normal
exponent. IEEE subnormal numbers, which lie between zero and `DBL_MIN`, have fewer bits. An
arithmetic result in that range is therefore computed again with MPFR at 53 bits. The
symbol itself is not read by the C code; it only makes the limit available to programs.

**Attributes:** `Protected`.

## References

**See also:** [$MachinePrecision](../../expression-information/$MachinePrecision/), [$MachineEpsilon](../../expression-information/$MachineEpsilon/), [$MaxMachineNumber](../../expression-information/$MaxMachineNumber/), [$MaxNumber](../../expression-information/$MaxNumber/), [$MinNumber](../../expression-information/$MinNumber/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$MinMachineNumber` is the smallest positive double with a full 53-bit significand. A result
that is smaller is kept as an arbitrary-precision number with the same precision and a wider
exponent range, down to `$MinNumber`, so gradual loss of digits does not happen.
