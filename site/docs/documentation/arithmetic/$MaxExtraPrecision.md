# $MaxExtraPrecision

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$MaxExtraPrecision`**

gives the most decimal digits of working precision beyond the requested precision that N\[expr, n\] (and other adaptive numeric searches) may add to compensate for cancellation. Default 50.

**`Block[{$MaxExtraPrecision = 1000}, N[expr, 30]].`**

<details>
<summary>Notes</summary>

When n + $MaxExtraPrecision digits do not certify n correct digits, N issues N::meprec and returns what the last precision gave (a zero part as 0., another part at the digits it can claim). Settable, e.g.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= $MaxExtraPrecision
Out[1]= 50.0

In[2]:= N[Cos[10^-20] - 1, 20]
Out[2]= -5.0000000000000000000*^-41

In[3]:= Check[N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20], "meprec"]
Out[3]= "meprec"

In[4]:= Block[{$MaxExtraPrecision = 1000}, N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20]]
Out[4]= -1.0010005001667083417
```

### Applications (7)

The default bound, in digits

```mathematica
In[5]:= $MaxExtraPrecision
Out[5]= 50.0
```

The cancellation is recovered within the default bound

```mathematica
In[6]:= N[Cos[10^-20] - 1, 20]
Out[6]= -5.0000000000000000000*^-41
```

The cancellation needs more than 50 extra digits

```mathematica
In[7]:= N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20]
Out[7]= 0.*^-20
```

Reaching the bound issues N::meprec

```mathematica
In[8]:= Check[N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20], "meprec"]
Out[8]= "meprec"
```

A larger bound recovers -E^(1/1000)

```mathematica
In[9]:= Block[{$MaxExtraPrecision = 1000}, N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20]]
Out[9]= -1.0010005001667083417
```

The value Infinity is accepted

```mathematica
In[10]:= Block[{$MaxExtraPrecision = Infinity}, $MaxExtraPrecision]
Out[10]= Infinity
```

Not Protected: it is meant to be set

```mathematica
In[11]:= Attributes[$MaxExtraPrecision]
Out[11]= {}
```

## Implementation notes

**Algorithm.** Not a builtin: a settable system variable. `system_constants_init` (`src/core.c`) installs the OwnValue `$MaxExtraPrecision = 50.` and deliberately leaves it unprotected. `numeric_max_extra_bits` (`src/numeric.c`) reads it and converts digits to bits (`ceil(digits log2 10)`). `Infinity` means the internal cap of 100000 digits, and any exact or machine number is read by value. Three adaptive searches cap their working precision at `p + $MaxExtraPrecision` (plus a guard), where `p` is the requested precision:

1. **`N[expr, p]` on a cancelling sum.** The expression is re-evaluated at rising precision until two passes agree to `p` bits and no addition cancelled below `p`.
2. **The branch-cut side decider.** For an exact argument on a cut whose sign `qqbar` cannot settle, the argument alone is raised until its cut component separates from `0`.
3. **The analogous decider for the elliptic integrals.**

When the cap is reached without certification, `N` issues `N::meprec` through the message funnel and returns what the last pass gave.

**Data structures.** One OwnValue on the symbol. The cap is also clipped by `$MaxPrecision`. `LatticeReduce`'s precision search reads the same variable (`src/linalg/latticereduce.c`).

**Complexity / limits.** The bound controls cost: each extra pass re-evaluates the whole expression at a higher MPFR width. An exact zero that cancels to `0.` at every allowed width is reported with `N::meprec` instead of being invented. Use `Block[{$MaxExtraPrecision = n}, ...]` to raise the cap locally.

- A settable system variable, not `Protected`, meant for `Block`. `Infinity` means an internal cap of 100000 digits, and any real number is read by value. `$MaxPrecision` also clips the working precision.
- **Where it applies.** It is the bound in three places:
  - the adaptive re-evaluation of `N[expr, p]` on a cancelling sum, which raises the working precision until two passes agree to `p` bits and no addition cancelled below `p`;
  - the branch-cut side decision for an exact argument on a cut that the exact algebraic test cannot settle;
  - the same decision for the elliptic integrals.

  Each caps the working precision at `p + $MaxExtraPrecision` digits plus a guard.
- **Reaching the bound.** When the cap does not certify `p` correct digits, `N` issues `N::meprec` through the message funnel and returns what the last pass gave. An unresolved cancellation comes back as a zero with no correct digits, such as `0.*^-20`, rather than as an uncertified value.

**Attributes:** none registered.

## References

**See also:** [Protected](../../expression-information/Protected/), [Block](../../scoping-constructs/Block/), [Infinity](../../mathematical-constants/Infinity/), [$MaxPrecision](../../expression-information/$MaxPrecision/), [N](../../arithmetic/N/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)

## Notes & additional examples

### Notes

- `$MaxExtraPrecision` (default `50.`) bounds the extra decimal digits that `N[expr, p]` may add beyond `p` when the expression cancels. The same bound applies to the branch-cut side decision for exact arguments on a cut.
- When `p + $MaxExtraPrecision` digits do not certify `p` correct digits, `N` issues `N::meprec` and returns what the last pass gave. An unresolved cancellation is reported as a zero with no correct digits (`0.*^-20`), never as a confident wrong number.
- The variable is settable and unprotected, and is meant for `Block`. `Infinity` means an internal cap of 100000 digits. `$MaxPrecision` also clips the working precision.
