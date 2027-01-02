# $MachineEpsilon

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MachineEpsilon`**

gives the difference between 1.0 and the next-nearest number representable as a machine-precision number.

<details>
<summary>Notes</summary>

Equals the platform's DBL\_EPSILON; measures the granularity of machine-precision numbers.

</details>

## Examples (10)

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

### Applications (6)

The gap between 1. and the next machine number

```mathematica
In[5]:= $MachineEpsilon
Out[5]= 2.22045*^-16
```

Exactly two to the power -52

```mathematica
In[6]:= $MachineEpsilon == 2^-52
Out[6]= True
```

The sum is a different number from 1.

```mathematica
In[7]:= (1. + $MachineEpsilon) - 1.
Out[7]= 2.22045*^-16
```

A smaller term is rounded away

```mathematica
In[8]:= (1. + $MachineEpsilon/4) - 1.
Out[8]= 0.0
```

Found by halving until the sum no longer changes

```mathematica
In[9]:= eps = 1.; While[(1. + eps/2) - 1. > 0, eps = eps/2]; eps
Out[9]= 2.22045*^-16
```

A double has 52 stored fraction bits

```mathematica
In[10]:= Log[2, $MachineEpsilon]
Out[10]= -52.0
```

## Implementation notes

**What it is.** A read-only constant. `system_constants_init` in `src/core.c` passes the
name and `expr_new_real(DBL_EPSILON)` to `register_system_constant`, which stores the value
as an OwnValue and sets the `Protected` attribute. `DBL_EPSILON` comes from `<float.h>`, so
the number is the one of the `double` type that Mathilda was compiled with.

**Use.** Evaluating the symbol is an ordinary OwnValue lookup; there is no builtin function
behind it. The C numeric code uses `DBL_EPSILON` directly rather than reading the symbol, so
the constant is for user programs only. An assignment to it is refused with `Set::wrsym`,
because the symbol is protected.

**Attributes:** `Protected`.

## References

**See also:** [$MachinePrecision](../../expression-information/$MachinePrecision/), [$MinMachineNumber](../../expression-information/$MinMachineNumber/), [$MaxMachineNumber](../../expression-information/$MaxMachineNumber/), [$MaxNumber](../../expression-information/$MaxNumber/), [$MinNumber](../../expression-information/$MinNumber/), [Protected](../../expression-information/Protected/), [Precision](../../arithmetic/Precision/), [MachinePrecision](../../mathematical-constants/MachinePrecision/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$MachineEpsilon` is the distance from `1.` to the next larger machine number, `2^-52`. It
is the natural unit for rounding errors in machine arithmetic: one rounded operation has a
relative error of at most half of it. A tolerance for comparing two computed values is
usually a small multiple of `$MachineEpsilon` times their size.

The symbol is `Protected`. It describes machine numbers only; an arbitrary-precision
number has an error set by its own `Precision`.
