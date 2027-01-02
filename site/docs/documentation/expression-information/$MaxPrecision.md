# $MaxPrecision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MaxPrecision`**

gives the maximum number of digits of precision allowed in an arbitrary-precision number (default Infinity, no maximum). Every arbitrary-precision number -- a literal, the result of arithmetic, a function or N, including N's internal extra precision -- carries at most this precision; machine numbers are not affected. N\[x, p\] or SetPrecision\[x, p\] with p above it uses $MaxPrecision (::preclg). Must be a positive real number or Infinity, and \>= $MinPrecision.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Block[{$MaxPrecision = 20}, Precision[Sqrt[2.`30]]]
Out[1]= 20.0
```

### Applications (6)

The default: no upper bound

```mathematica
In[2]:= $MaxPrecision
Out[2]= Infinity
```

A request above the bound is clamped to it

```mathematica
In[3]:= Block[{$MaxPrecision = 20}, Precision[N[Pi, 50]]]
Out[3]= 20.0
```

Arithmetic results stay within the bound too

```mathematica
In[4]:= Block[{$MaxPrecision = 30}, Precision[N[Sqrt[2], 30] * N[E, 30]]]
Out[4]= 30.0
```

Pinning both bounds gives fixed-precision arithmetic

```mathematica
In[5]:= Block[{$MinPrecision = $MaxPrecision = 25}, Precision[N[Sqrt[2], 25] + N[1, 40]]]
Out[5]= 25.0
```

Machine numbers are not affected

```mathematica
In[6]:= Block[{$MaxPrecision = 20}, Precision[2.5]]
Out[6]= MachinePrecision
```

A non-positive value is refused with $MaxPrecision::precset

```mathematica
In[7]:= Check[$MaxPrecision = 0, "rejected"]
Out[7]= "rejected"
```

## Implementation notes

**Algorithm.** `system_constants_init` installs the OwnValue `Infinity`. `numeric_max_precision` (`src/numeric.c`) reads it, and `numeric_mpfr_prec_clamp` caps the bit width of every MPFR constructor at `numeric_digits_to_bits($MaxPrecision)` when the value is finite. The cap also applies to the working precision inside `N`, including its extra-precision loop. `numeric_bound_requested_precision` caps a requested precision and emits `N::preclg`. `apply_assignment` (`src/eval.c`) validates new values with `precision_bound_valid`, which accepts a positive real or `Infinity` that is at least `$MinPrecision`. Any other value emits `$MaxPrecision::precset` and keeps the old one.

**Data structures.** An unprotected OwnValue, read through a cached `SymbolDef` and a generation counter.

**Complexity / limits.** O(1) for each number constructed. Machine numbers are unaffected. A finite cap also bounds the extra working precision `N` can use internally.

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

**See also:** [$MinPrecision](../../expression-information/$MinPrecision/), [Block](../../scoping-constructs/Block/), [N](../../arithmetic/N/), [SetPrecision](../../arithmetic/SetPrecision/), [SetAccuracy](../../arithmetic/SetAccuracy/), [Compile](../../control-flow/Compile/), [MachinePrecision](../../mathematical-constants/MachinePrecision/), [Infinity](../../mathematical-constants/Infinity/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$MaxPrecision` (default `Infinity`) caps the precision of every arbitrary-precision number: literals, arithmetic results, function values and `N`, including the extra precision `N` uses internally.
- `N[x, p]` or `SetPrecision[x, p]` with `p` above the cap uses the cap and emits `N::preclg`.
- An assignment must be a positive real or `Infinity` and at least `$MinPrecision`. Anything else emits `$MaxPrecision::precset` and leaves the old value. Use `Block` to change it locally.
- Machine-precision numbers are never touched.
