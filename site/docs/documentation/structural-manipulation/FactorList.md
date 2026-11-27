# FactorList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FactorList[poly]`**

gives the irreducible factors of poly with their exponents, as {{c, 1}, {f1, e1}, ...}.  The first entry is the numerical factor; a rational one p/q is listed as {p, 1}, {q, -1} ({p, 1} omitted when p is 1).  Denominator factors have negative exponents.  Takes Factor's options (Extension, GaussianIntegers, Modulus, Trig).  FactorList does not thread: a list or an equation is a single factor of itself.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= FactorList[x^2 - 1]
Out[1]= {{1, 1}, {-1 + x, 1}, {1 + x, 1}}

In[2]:= FactorList[2 x^3 + 2 x^2 - 2 x - 2]
Out[2]= {{2, 1}, {-1 + x, 1}, {1 + x, 2}}

In[3]:= FactorList[(x^3 + 2 x^2)/(x^2 - 4 y^2) - (x + 2)/(x^2 - 4 y^2)]
Out[3]= {{1, 1}, {-1 + x, 1}, {1 + x, 1}, {2 + x, 1}, {x - 2 y, -1}, {x + 2 y, -1}}
```

### Options (1)

```mathematica
In[4]:= FactorList[x^2 + 1, Extension -> I]
Out[4]= {{1, 1}, {-I + x, 1}, {I + x, 1}}
```

### Applications (3)

Each factor with its multiplicity

```mathematica
In[5]:= FactorList[x^2 - 1]
Out[5]= {{1, 1}, {-1 + x, 1}, {1 + x, 1}}
```

The overall numerical factor leads

```mathematica
In[6]:= FactorList[2 x^2 + 4 x + 2]
Out[6]= {{2, 1}, {1 + x, 2}}
```

Options are forwarded to Factor

```mathematica
In[7]:= FactorList[x^4 - 2, Extension -> Sqrt[2]]
Out[7]= {{-1, 1}, {Sqrt[2] - x^2, 1}, {Sqrt[2] + x^2, 1}}
```

## Algorithm

facpoly_list.c -- FactorList[poly] / FactorList[poly, opts].

A thin wrapper over Factor: factor `poly` via `Factor[poly, opts...]` (all options are forwarded verbatim -- GaussianIntegers, Extension, ...), then split the resulting product into {factor, exponent} pairs.

```text
  FactorList[x^2 - 1]              -> {{1, 1}, {-1 + x, 1}, {1 + x, 1}}
  FactorList[2 x^3 + 2 x^2 - ...]  -> {{2, 1}, {-1 + x, 1}, {1 + x, 2}}
  FactorList[x^4 - 2, Extension -> Sqrt[2]]
                                   -> {{1, 1}, {Sqrt[2] + x^2, 1}, {-Sqrt[2] + x^2, 1}}
```

The first element is always the overall numerical factor {c, 1} (which is

```text
{1, 1} when there is no numerical factor).  Denominator factors of a
```

rational function carry negative exponents.

Parsing rules on the Factor output R (a Times, a bare factor, or a number):

```text
  - a number literal (Integer / Rational / Real / Complex / ...) multiplies
    into the overall numerical factor `c`;
  - Power[base, e] with an *integer* e is the pair {base, e} (this is a
    factor raised to a multiplicity, positive or negative);
  - anything else -- including Power[base, 1/2] = Sqrt[base], which is an
    irreducible factor in its own right -- is the pair {factor, 1}.
```

## Performance

Against other systems, from the benchmark suite (same input, results cross-checked for agreement):

| case | Mathilda | Wolfram | Python |
|---|---:|---:|---:|
| Factor x^120 - 1 | 7.01 s | 0.044 s | 3.85 s |
| Factor dense degree 60 | 2.2 s | 0.599 s | 26.5 s |
| Factor product of 16 quadratics | 1.29 s | 0.722 s | 27.6 s |
| Factor sparse degree 60 | 0.532 s | 0.516 s | 9.48 s |
| Factor product of 8 quadratics | 0.46 s | 0.191 s | 3.31 s |
| Factor 5-var, 4 factors | 0.377 s | 0.415 s | 20 s |

## Implementation notes

**Algorithm.** `builtin_factorlist` is a thin wrapper over `Factor`. It forwards
every argument verbatim — the polynomial and any options (`GaussianIntegers`,
`Extension -> {a1, ...}`, ...) — to `Factor[poly, opts...]`, then calls the
shared `product_to_pair_list` to split the evaluated product into
`{factor, exponent}` pairs. Positions after the first must be option rules
(`Rule`/`RuleDelayed`); a non-rule there raises `FactorList::nonopt` and leaves
the call unevaluated.

**Data structures.** `product_to_pair_list` walks the `Times` (or the single
bare factor) returned by `Factor`. `absorb_factor` classifies each multiplicative
factor: a number literal (`Integer`, `Rational`, `Real`, `Complex`, MPFR) is
multiplied into a running overall numerical factor `c`; a `Power[base, e]` with
an *integer* `e` becomes the pair `{base, e}` (a multiplicity, positive or
negative — denominator factors of a rational function carry negative exponents);
anything else, including `Power[base, 1/2]` = `Sqrt[base]`, is an irreducible
factor `{factor, 1}`. Bases and exponents accumulate in parallel growable
`Expr**` arrays, assembled into `{{c, 1}, {base_i, exp_i}, ...}` — the leading
pair is always the numerical factor (`{1, 1}` when there is none).

**Complexity / limits.** All real cost is in `Factor`; the pair-split is a single
linear pass over its output. A symbolic structural head — no packed/NDArray or
`Compile[]` path. `Listable` and `Protected`.

- `Protected`; not `Listable` (v0.6066): `FactorList[{x^2 - 1, x}]` is `{{1, 1}, {{-1 + x^2, x}, 1}}` and an equation is likewise one factor of itself.  `Options[FactorList]` is `Factor`'s.
- **Sign convention** (v0.6132): each listed polynomial factor has a positive leading coefficient in the order the input's variables first appear, and the constant entry carries the sign, as in the reference: `FactorList[-2 a c + 2 b]` is `{{2, 1}, {b - a c, 1}}`, `FactorList[1 - x]` is `{{-1, 1}, {-1 + x, 1}}`.
- A thin wrapper over `Factor`: it validates the options under its own name (`FactorList::optx`, `::modp`, ...; it used to wrap an unevaluated `Factor[...]` as a factor), factors via `Factor[poly, opts...]` and splits the product into `{factor, exponent}` pairs.
- **A power with a symbolic exponent lists its generators** as the reference
  does: `FactorList[(x + y)^(-3 + 3 e)]` is
  `{{1, 1}, {(x + y)^e, 3}, {x + y, -3}}`, and `FactorList[x^(1 + e) y^(2 - e)]`
  is `{{1, 1}, {x^e, 1}, {y^e, -1}, {x, 1}, {y, 2}}`. The generators come right
  after the constant, in order of appearance, and the ordinary factors keep
  `FactorList`'s own order.
- The first element is the overall numerical factor `{c, 1}` — `{1, 1}` when there is none.  A rational factor `p/q` is listed as `{p, 1}, {q, -1}`, the `{p, 1}` dropped when `p` is 1 (v0.6061): `FactorList[-15/2 (x^2 - 1)]` is `{{-15, 1}, {2, -1}, {-1 + x, 1}, {1 + x, 1}}`, `FactorList[(x^2 - 1)/(6 x + 6)]` is `{{6, -1}, {-1 + x, 1}}`.
- Every factor has a positive leading coefficient (lexicographic, as `CoefficientRules` orders terms), its sign going into the numerical factor: `FactorList[-x - 1]` is `{{-1, 1}, {1 + x, 1}}`, `FactorList[y - x]` is `{{-1, 1}, {x - y, 1}}`. Needed since `-(1 + x)` itself evaluates to `-1 - x` (v0.591).
- Denominator factors of a rational function appear with negative exponents.
- `Times @@ Power @@@ FactorList[poly]` reconstructs `poly` (up to `Factor`'s normal form).
- Because it delegates to `Factor`, the factorisation depth and normal form (factor ordering, `Extension`/`GaussianIntegers` handling) are exactly `Factor`'s.

**Attributes:** `Protected`.

## References

**See also:** [Factor](../../algebra/Factor/), [CoefficientRules](../../structural-manipulation/CoefficientRules/)

- Source: [`src/poly/facpoly_list.c`](https://github.com/stblake/mathilda/blob/main/src/poly/facpoly_list.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_factor_baseline.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_baseline.c)
- Tests: [`tests/test_factor_extension.c`](https://github.com/stblake/mathilda/blob/main/tests/test_factor_extension.c)

## Notes & additional examples

### Notes

`FactorList[poly]` gives the irreducible factors of `poly` as `{factor,
exponent}` pairs. It is a thin wrapper over `Factor` — every option
(`GaussianIntegers -> True`, `Extension -> {a1, ...}`) is forwarded verbatim. The
first pair is always the overall numerical factor `{c, 1}` (it is `{1, 1}` when
there is none), and the denominator factors of a rational function appear with
negative exponents. An irreducible radical factor such as `Sqrt[base]` carries
exponent `1`, since only an integer `Power` exponent is read as a multiplicity.
