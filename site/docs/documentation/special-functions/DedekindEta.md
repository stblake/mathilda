# DedekindEta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DedekindEta[tau]`**

gives the Dedekind eta function q^(1/24) Product\[1 - q^n, {n, 1, Infinity}\], q = Exp\[2 Pi I tau\], Im tau \> 0.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The one exact value

```mathematica
In[1]:= DedekindEta[I]
Out[1]= Gamma[1/4]/(2 Pi^(3/4))
```

```mathematica
In[2]:= DedekindEta[1. I]
Out[2]= 0.768225
```

The defining product

```mathematica
In[3]:= With[{q = Exp[-2. Pi]}, q^(1/24) Product[1 - q^n, {n, 1, 40}]]
Out[3]= 0.768225
```

```mathematica
In[4]:= N[DedekindEta[2 I], 30]
Out[4]= 0.592382781332415885290363374492
```

The closed form at 2 I

```mathematica
In[5]:= N[Gamma[1/4]/(2^(11/8) Pi^(3/4)), 30]
Out[5]= 0.592382781332415885290363374492
```

```mathematica
In[6]:= DedekindEta[0.3 + 1. I]
Out[6]= 0.767845 + 0.0590611*I
```

A shift by 1 multiplies by a 24th root of unity

```mathematica
In[7]:= t = 0.3 + 1. I; DedekindEta[t + 1]/DedekindEta[t] - Exp[Pi I/12.] // Chop
Out[7]= 0
```

The inversion formula

```mathematica
In[8]:= DedekindEta[-1/t] - Sqrt[-I t] DedekindEta[t] // Chop
Out[8]= 0
```

```mathematica
In[9]:= DedekindEta[{0.5 I, 1. I, 2. I}]
Out[9]= {0.837756, 0.768225, 0.592383}
```

The reciprocal product generates the partition numbers

```mathematica
In[10]:= With[{q = Exp[-2. Pi]}, q^(1/24)/DedekindEta[1. I]]
Out[10]= 1.00187
```

```mathematica
In[11]:= With[{q = Exp[-2. Pi]}, Sum[PartitionsP[n] q^n, {n, 0, 10}]]
Out[11]= 1.00187
```

Symbolic arguments stay

```mathematica
In[12]:= DedekindEta[tau]
Out[12]= DedekindEta[tau]
```

## Implementation notes

**Algorithm.** `builtin_dedekindeta` returns `Gamma[1/4]/(2 Pi^(3/4))` at the exact point `I` and leaves every other exact argument unevaluated. Inexact arguments use the evaluation scheme `sx_unary`:

1. Machine numbers with `Im tau > 0` go to `sfx_dedekind_eta_c`. It multiplies the factors `1 - q^n`, `q = exp(2 Pi i tau)`, until `|q^n|` is below `10^-18`, and multiplies by `exp(i Pi tau/12)`. Taking the prefactor from `tau` and not from `q` fixes the 24th root.
2. Arbitrary-precision numbers are given to the template `Exp[Pi I t/12] QPochhammer[q, q]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** About `41/(2 Pi Im[tau])` factors are needed, so the product is short unless `tau` is near the real axis. The helper declines when 20000 factors are not enough and for `Im tau <= 0`. No modular transformation is used to speed up small `Im tau`. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [KleinInvariantJ](../../special-functions/KleinInvariantJ/), [QPochhammer](../../special-functions/QPochhammer/), [I](../../mathematical-constants/I/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §23.15 (modular functions: lambda, J and eta).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`DedekindEta[tau]` is `q^(1/24) Product[1 - q^n, {n, 1, Infinity}]` with `q = Exp[2 Pi I tau]` and `Im[tau] > 0`. The argument is the period ratio `tau`, and this `q` is the square of the elliptic nome `Exp[I Pi tau]`. The factor `q^(1/24)` means `Exp[Pi I tau/12]`.

- It is a modular form of weight 1/2. Its 24th power is the modular discriminant up to the factor `(2 Pi)^12`.
- Exact arguments other than `I` stay symbolic. Use `N` for the value.
- Use points in the upper half plane only.
- See also: `KleinInvariantJ`, `QPochhammer`, `PartitionsP`.
