# $MaxMachineNumber

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MaxMachineNumber`**

gives the largest machine-precision number that can be used on this computer system.

<details>
<summary>Notes</summary>

Equals the platform's DBL\_MAX.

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

The largest finite machine number

```mathematica
In[5]:= $MaxMachineNumber
Out[5]= 1.79769*^308
```

All 53 significand bits set, at the largest exponent

```mathematica
In[6]:= $MaxMachineNumber == (2 - 2^-52) 2^1023
Out[6]= True
```

Doubling leaves the machine range

```mathematica
In[7]:= MachineNumberQ /@ {$MaxMachineNumber, 2 $MaxMachineNumber}
Out[7]= {True, False}
```

The result is kept, as a number with a wider exponent

```mathematica
In[8]:= 2 $MaxMachineNumber
Out[8]= 3.59539*^308
```

Exp of anything larger is not a machine number

```mathematica
In[9]:= Log[$MaxMachineNumber]
Out[9]= 709.783
```

## Implementation notes

**What it is.** A read-only constant with the value `DBL_MAX` from `<float.h>`, stored as a
machine real. `system_constants_init` in `src/core.c` registers it with
`register_system_constant`, which adds the OwnValue and sets the `Protected` attribute.

**Use.** Nothing in the C code reads the symbol. Overflow is detected in the arithmetic
itself: when a machine operation leaves the range of a `double`, the result is recomputed
with MPFR at 53 bits, so it keeps machine precision and gains a wider exponent. In a build
without MPFR there is no wider type, and `$MaxNumber` then equals this constant.

**Attributes:** `Protected`.

## References

**See also:** [$MachinePrecision](../../expression-information/$MachinePrecision/), [$MachineEpsilon](../../expression-information/$MachineEpsilon/), [$MinMachineNumber](../../expression-information/$MinMachineNumber/), [$MaxNumber](../../expression-information/$MaxNumber/), [$MinNumber](../../expression-information/$MinNumber/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$MaxMachineNumber` is the largest finite IEEE double. A machine computation whose result is
larger does not become infinite: the result is stored as an arbitrary-precision number with
the same 53-bit precision and a much wider exponent range, up to `$MaxNumber`. Such a number
makes `MachineNumberQ` give `False` and no longer uses the fast machine arithmetic.
