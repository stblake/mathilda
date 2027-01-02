# RatCanonCancel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RatCanonCancel[expr]`**

cancels the common factors of the numerators and denominators in expr, term by term, the form Cancel gives (an internal test entry point of the rat\_canon engine).

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= RatCanonNormalize[1/(x - 1) - 1/(x + 1)]
Out[1]= 2/(-1 + x^2)

In[2]:= RatCanonNormalize[(E^(2 x) - 1)/(E^x - 1)]
Out[2]= 1 + E^x

In[3]:= RatCanonNormalize[1/(1 + I x) + 1/(1 - I x)]
Out[3]= 2/(1 + x^2)

In[4]:= RatCanonNormalize[(x^2 - 2)/(x - Sqrt[2])]
Out[4]= Sqrt[2] + x

In[5]:= RatCanonNormalize[x/(5 - x^2)]
Out[5]= -x/(-5 + x^2)
```

### Scope (4)

```mathematica
In[6]:= RatCanonCancel[(x^2 - 1)/(x - 1) + (y^2 - 4)/(y - 2)]
Out[6]= 3 + x + y

In[7]:= RatCanonCancel[1/x + 1/y]
Out[7]= 1/x + 1/y

In[8]:= RatCanonCancel[(y - 1)/(y^(1/3) - 1)]
Out[8]= 1 + y^(1/3) + y^(2/3)

In[9]:= RatCanonCancel[1 + Sin[x]/x]
Out[9]= RatCanonCancel[1 + Sin[x]/x]
```

### Applications (7)

Each term is cancelled separately

```mathematica
In[10]:= RatCanonCancel[(x^2 - 1)/(x - 1) + (y^2 - 4)/(y - 2)]
Out[10]= 3 + x + y
```

A sum of fractions is not combined

```mathematica
In[11]:= RatCanonCancel[1/x + 1/y]
Out[11]= 1/x + 1/y
```

A radical generator with relation g^3 = y

```mathematica
In[12]:= RatCanonCancel[(y - 1)/(y^(1/3) - 1)]
Out[12]= 1 + y^(1/3) + y^(2/3)
```

A constant radical cancelled by a number-field GCD

```mathematica
In[13]:= RatCanonCancel[(x^2 - 2)/(x - Sqrt[2])]
Out[13]= Sqrt[2] + x
```

An exponential tower

```mathematica
In[14]:= RatCanonCancel[(E^(2 x) - 1)/(E^x - 1)]
Out[14]= 1 + E^x
```

The user-level Cancel gives the same answer

```mathematica
In[15]:= Cancel[(x^2 - 1)/(x - 1) + (y^2 - 4)/(y - 2)]
Out[15]= 3 + x + y
```

Inexact input declines

```mathematica
In[16]:= RatCanonCancel[1.5/x]
Out[16]= RatCanonCancel[1.5/x]
```

## Implementation notes

**Algorithm.** An internal test entry point of the rat_canon engine. `builtin_ratcanon_cancel` (`src/poly/ratcanon.c`) calls `rat_canon_normalize(e, RCM_CANCEL)`, the same call `Cancel` makes on an exact single-argument input (`src/rat.c`). In Cancel mode a top-level `Plus` is mapped term by term: each term is normalised on its own and the results are re-added, so a sum of fractions is not combined. Each term goes through the same pipeline as `RatCanonNormalize`:

1. `rat_canon_build` builds the generator tower, with transcendental kernels free and algebraic generators carrying their minimal relation.
2. `rat_canon_reduce` calls `flint_tower_reduce`, which combines, reduces modulo the relation ideal and re-cancels.
3. `rat_canon_nf_complete` runs a number-field GCD when a radical is left in the denominator.
4. `rco_sign_normalize` applies the denominator-sign convention.

If any term declines, the whole call is unevaluated.

**Data structures.** The same `RatCanonForm` / `RcGen` tower IR and FLINT `fmpz_mpoly_q` arithmetic as `RatCanonNormalize`, with one temporary array of reduced terms for the Cancel split.

**Complexity / limits.** One reduction per top-level term. It declines on inexact input, on kernels the tower does not model (for example `Sin`), and on radical forms that only the classical path handles. `Cancel` then uses that classical path. This is a test hook for the engine, not a user-facing function: use `Cancel`.

- `Protected`.
- **Pipeline.** `rat_canon_build` turns `expr` into one generator tower. Transcendental kernels (`E^x`, `Log[x]`, ...) become free generators, with commensurate exponentials collapsed to one fundamental generator and logs never expanded. `I`, radicals and roots of unity become algebraic generators carrying their minimal relation. `rat_canon_reduce` then calls `flint_tower_reduce`: one combine over the free ring, a reduction modulo the relation ideal, and a re-cancel. A number-field GCD (`rat_canon_nf_complete`) completes a pre-formed cancellation when a radical is left in the denominator.
- **Output form.** The leading term of the denominator is made positive, and the denominator comes out expanded. `Together` can present the same fraction differently: `Together[1/(x - 1) - 1/(x + 1)]` keeps the denominator factored.
- **Declines.** The call stays unevaluated on inexact input, on kernels outside the tower (such as `Sin`), on any other argument count, and on radical forms that only the classical `Together`/`Cancel` cascade handles. That cascade is what `Together` and `Cancel` fall back to.

**Attributes:** `Protected`.

## References

**See also:** [RatCanonNormalize](../../algebra/RatCanonNormalize/), [Together](../../algebra/Together/), [Cancel](../../algebra/Cancel/), [RatCanonPrototype](../../calculus/RatCanonPrototype/), [Protected](../../expression-information/Protected/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/)

- Source: [`src/poly/ratcanon.c`](https://github.com/stblake/mathilda/blob/main/src/poly/ratcanon.c)
- Specification: [`docs/spec/builtins/algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebra.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)

## Notes & additional examples

### Notes

- This is an internal test entry point of the rat_canon engine in Cancel mode, the path `Cancel` tries first on exact input. Use `Cancel` in normal work.
- Each top-level term of a sum is reduced separately, and a sum of fractions is not combined.
- Radical generators (`y^(1/3)`, `Sqrt[2]`) carry their minimal relations, so pre-formed cancellations such as `(y - 1)/(y^(1/3) - 1)` close. A constant radical left in the denominator is cancelled by a number-field GCD.
- It declines and stays unevaluated on inexact input and on forms outside the tower. If any term declines, the whole call does.
- Attributes: `Protected`.
