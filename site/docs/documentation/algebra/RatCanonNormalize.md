# RatCanonNormalize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RatCanonNormalize[expr]`**

puts expr over a common denominator as one canonical rational function, the form Together gives (an internal test entry point of the rat\_canon engine).

## Examples (17)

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

### Applications (8)

Combined over one denominator

```mathematica
In[10]:= RatCanonNormalize[1/x + 1/y]
Out[10]= (x + y)/(x y)
```

The denominator comes out expanded

```mathematica
In[11]:= RatCanonNormalize[1/(x - 1) - 1/(x + 1)]
Out[11]= 2/(-1 + x^2)
```

The user-level Together keeps it factored

```mathematica
In[12]:= Together[1/(x - 1) - 1/(x + 1)]
Out[12]= 2/((-1 + x) (1 + x))
```

The power E^x is one transcendental generator

```mathematica
In[13]:= RatCanonNormalize[(E^(2 x) - 1)/(E^x - 1)]
Out[13]= 1 + E^x
```

A number-field GCD cancels the radical factor

```mathematica
In[14]:= RatCanonNormalize[(x^2 - 2)/(x - Sqrt[2])]
Out[14]= Sqrt[2] + x
```

The unit I is an algebraic generator with I^2 = -1

```mathematica
In[15]:= RatCanonNormalize[1/(1 + I x) + 1/(1 - I x)]
Out[15]= 2/(1 + x^2)
```

The denominator is sign-normalised

```mathematica
In[16]:= RatCanonNormalize[x/(5 - x^2)]
Out[16]= -x/(-5 + x^2)
```

The Sin kernel is outside the tower: the call declines

```mathematica
In[17]:= RatCanonNormalize[1 + Sin[x]/x]
Out[17]= RatCanonNormalize[1 + Sin[x]/x]
```

## Implementation notes

**Algorithm.** An internal test entry point of the rat_canon engine, the unified rational normaliser behind `Together` and `Cancel`. `builtin_ratcanon_normalize` (`src/poly/ratcanon.c`) calls `rat_canon_normalize(e, RCM_TOGETHER)`, the same call `Together` makes on an exact single-argument input (`src/rat.c`). The call has two phases.

`rat_canon_build` turns `e` into one generator tower:

1. `rt_expand_exp_sums` splits `E^(a + b)`, so commensurate exponentials share one fundamental generator.
2. Every transcendental kernel (`Log[...]`, `E^...`, `Tan[...]` and the like) becomes a free generator `$rcgN$`. Logs are never expanded, because that would be value-changing off the principal branch.
3. Every algebraic generator (`I`, a radical, a root of unity) becomes a generator with its minimal relation, for example `g^2 + 1` for `I`.
4. The algebraic generators are ordered first, so their relations form a Groebner basis.

`rat_canon_reduce` then hands the fraction to `flint_tower_reduce` (`src/poly/flint_bridge.c`). That function combines over the free ring (`fmpz_mpoly_q_canonicalise`), reduces the numerator and denominator modulo the relation ideal, and re-cancels. If a radical is left in the denominator, `rat_canon_nf_complete` runs a number-field GCD (`flint_extension_gcd`). Finally `rco_sign_normalize` makes the leading term of the denominator positive.

**Data structures.** A `RatCanonForm` holds an ordered `RcGen` array (the kernel, the generator name, the kind, and the relation or `NULL`), the numerator, the denominator and a heuristic main variable. The reduction runs in FLINT `fmpz_mpoly_q`.

**Complexity / limits.** One multivariate rational-function reduction plus an ideal reduction by the relations. The builtin returns `NULL`, leaving the call unevaluated, whenever the engine declines:

- inexact input;
- a kernel outside the tower's scope, such as `Sin`;
- a radical case that only the classical cascade handles.

`Together` falls back to its older cascade in exactly those cases. The output denominator is expanded and sign-normalised. `Together`'s user-level form can differ: `Together[1/(x - 1) - 1/(x + 1)]` keeps it factored. This is a test hook, not a user-facing function: use `Together`.

- `Protected`.
- **Pipeline.** `rat_canon_build` turns `expr` into one generator tower. Transcendental kernels (`E^x`, `Log[x]`, ...) become free generators, with commensurate exponentials collapsed to one fundamental generator and logs never expanded. `I`, radicals and roots of unity become algebraic generators carrying their minimal relation. `rat_canon_reduce` then calls `flint_tower_reduce`: one combine over the free ring, a reduction modulo the relation ideal, and a re-cancel. A number-field GCD (`rat_canon_nf_complete`) completes a pre-formed cancellation when a radical is left in the denominator.
- **Output form.** The leading term of the denominator is made positive, and the denominator comes out expanded. `Together` can present the same fraction differently: `Together[1/(x - 1) - 1/(x + 1)]` keeps the denominator factored.
- **Declines.** The call stays unevaluated on inexact input, on kernels outside the tower (such as `Sin`), on any other argument count, and on radical forms that only the classical `Together`/`Cancel` cascade handles. That cascade is what `Together` and `Cancel` fall back to.

**Attributes:** `Protected`.

## References

**See also:** [RatCanonCancel](../../algebra/RatCanonCancel/), [Together](../../algebra/Together/), [Cancel](../../algebra/Cancel/), [RatCanonPrototype](../../calculus/RatCanonPrototype/), [Protected](../../expression-information/Protected/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/)

- Source: [`src/poly/ratcanon.c`](https://github.com/stblake/mathilda/blob/main/src/poly/ratcanon.c)
- Specification: [`docs/spec/builtins/algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebra.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_integrate_adversarial_crash.c`](https://github.com/stblake/mathilda/blob/main/tests/test_integrate_adversarial_crash.c)

## Notes & additional examples

### Notes

- This is an internal test entry point of the rat_canon engine, the unified rational-function normaliser that `Together` tries first on exact input. It is exposed so the engine can be tested on its own. Use `Together` in normal work.
- It returns the engine's raw output: one fraction, with the denominator expanded and sign-normalised. `Together` can present the same fraction differently, keeping a factored denominator, as in the third example.
- It models transcendental kernels such as `E^x` and `Log[x]` as free generators, and `I` and radicals as algebraic generators with their minimal relations.
- It declines and stays unevaluated on inexact input, on kernels outside the tower such as `Sin`, and on radical cases that only `Together`'s classical path handles.
- Attributes: `Protected`.
