# $MinPrecision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MinPrecision`**

gives the minimum number of digits of precision allowed in an arbitrary-precision number (default 0, no minimum). Every arbitrary- precision number -- a literal, the result of arithmetic, a function or N -- carries at least this precision; machine numbers are not affected. N\[x, p\] or SetPrecision\[x, p\] with p below it uses $MinPrecision (::precsm). Must be a real number \>= 0 and \<= $MaxPrecision. Block\[{$MinPrecision = $MaxPrecision = p}, ...\] makes every arbitrary-precision number p digits.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Block[{$MaxPrecision = 20}, Precision[Sqrt[2.`30]]]
Out[1]= 20.0
```

### Applications (6)

The default: no lower bound

```mathematica
In[2]:= $MinPrecision
Out[2]= 0
```

A request below the bound is raised to it

```mathematica
In[3]:= Block[{$MinPrecision = 40}, Precision[N[Pi, 10]]]
Out[3]= 40.0
```

Machine numbers are not affected

```mathematica
In[4]:= Block[{$MinPrecision = 30}, Precision[2.0]]
Out[4]= MachinePrecision
```

Pinning both bounds gives fixed-precision arithmetic

```mathematica
In[5]:= Block[{$MinPrecision = $MaxPrecision = 25}, Precision[N[Sqrt[2], 25] + N[1, 40]]]
Out[5]= 25.0
```

A negative value is refused with $MinPrecision::precset

```mathematica
In[6]:= Check[$MinPrecision = -1, "rejected"]
Out[6]= "rejected"
```

The failed assignment left the value unchanged

```mathematica
In[7]:= $MinPrecision
Out[7]= 0
```

## Implementation notes

**Algorithm.** `system_constants_init` installs the OwnValue `0`. `numeric_min_precision` (`src/numeric.c`) reads it through the cached `precision_bound_digits`. Every MPFR constructor then passes its bit width through `numeric_mpfr_prec_clamp`, which raises it to `numeric_digits_to_bits($MinPrecision)`. `numeric_bound_requested_precision` applies the same bound to a precision argument of `N` or `SetPrecision`, and emits `N::precsm` when it raises the request. An assignment is checked in `apply_assignment` (`src/eval.c`) by `precision_bound_valid`, which accepts a real `>= 0` and `<= $MaxPrecision`. Any other value emits `$MinPrecision::precset` and the old value stays.

**Data structures.** An ordinary (unprotected) OwnValue. The C readers cache the `SymbolDef` and a generation counter, so with the defaults each clamp costs only two OwnValue reads.

**Complexity / limits.** O(1) for each number constructed. Machine `double`s are never clamped. `Block[{$MinPrecision = $MaxPrecision = p}, ...]` turns every arbitrary-precision number into a fixed `p`-digit one. Precision itself is fixed-width MPFR, with no significance tracking.

- **One rule, everywhere.** Mathilda's arbitrary-precision numbers are fixed
  precision (the MPFR width is the precision), so the bounds bound that width.
  They are applied where every MPFR number is made (the constructors), so
  literals, arithmetic, functions, `N`, contagion, `SetPrecision` /
  `SetAccuracy` and `Compile`'s outputs all obey them.
- **Not machine numbers.** A machine double is not an arbitrary-precision
  number: `Block[{$MinPrecision = 30}, Precision[1.5 2.]]` is
  `MachinePrecision`. A 53-bit MPFR made by the machine-boundary policy (an
  overflowed machine result) is arbitrary precision and does obey them.
- **Requests are bounded** with a message: `N[x, p]` and `SetPrecision[x, p]`
  with `p > $MaxPrecision` use `$MaxPrecision` (`N::preclg`), with
  `p < $MinPrecision` use `$MinPrecision` (`N::precsm`).
- **Fixed-precision arithmetic.** `Block[{$MinPrecision = p, $MaxPrecision = p},
  ...]` makes every arbitrary-precision number exactly `p` digits.
- **N's extra precision** is bounded too: the adaptive re-evaluation never goes
  past `$MaxPrecision`.
- **Validation.** `$MinPrecision` must be a real `>= 0` and `<= $MaxPrecision`;
  `$MaxPrecision` a positive real or `Infinity` and `>= $MinPrecision`.
  Otherwise `::precset` is emitted and the old value kept. (`Block` sets the
  value without validation; an invalid value then acts as the default.)
- **When the bound applies.** A number is bounded when it is MADE. A literal is
  made when the input is parsed, so `Block[{$MaxPrecision = 20},
  Precision[1.5`40]]` is `40.` (the literal predates the Block), while
  `Block[{$MaxPrecision = 20}, Precision[1.5`40 + 0]]` is `20.`.
- An MPFR zero's width encodes its accuracy, so the bounds also bound a zero's
  accuracy.

**Attributes:** none registered.

## References

**See also:** [$MaxPrecision](../../expression-information/$MaxPrecision/), [Block](../../scoping-constructs/Block/), [N](../../arithmetic/N/), [SetPrecision](../../arithmetic/SetPrecision/), [SetAccuracy](../../arithmetic/SetAccuracy/), [Compile](../../control-flow/Compile/), [MachinePrecision](../../mathematical-constants/MachinePrecision/), [Infinity](../../mathematical-constants/Infinity/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$MinPrecision` (default `0`) is the least precision any arbitrary-precision number may carry. `N[x, p]` or `SetPrecision[x, p]` with `p` below it uses `$MinPrecision` and emits `N::precsm`.
- An assignment must be a real number `>= 0` and `<= $MaxPrecision`. Anything else emits `$MinPrecision::precset` and keeps the old value.
- `Block[{$MinPrecision = $MaxPrecision = p}, ...]` makes every arbitrary-precision number exactly `p` digits.
- Machine numbers are not affected.
