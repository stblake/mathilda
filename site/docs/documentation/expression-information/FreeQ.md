# FreeQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FreeQ[expr, form]`**

yields True if no subexpression of expr matches form, False otherwise.

**`FreeQ[expr, form, levelspec]`**

restricts the search to parts of expr at the levels specified by levelspec.

**`FreeQ[form]`**

is the operator form: FreeQ\[form\]\[expr\] == FreeQ\[expr, form\].

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= FreeQ[{1, 2, 4, 1, 0}, 0]
Out[1]= False

In[2]:= FreeQ[{a, b, b, a, a, a}, _Integer]
Out[2]= True

In[3]:= f[c_ x_, x_] := c f[x, x] /; FreeQ[c, x]

In[4]:= {f[3 x, x], f[a x, x], f[(1 + x) x, x]}
Out[4]= {3 f[x, x], a f[x, x], f[x (1 + x), x]}
```

### Applications (4)

```mathematica
In[5]:= FreeQ[x^2 + y^2, z]
Out[5]= True

In[6]:= FreeQ[x^2 + y^2, y]
Out[6]= False

In[7]:= FreeQ[D[Sin[x] Exp[x], x], Cos]
Out[7]= False

In[8]:= Select[Range[20], FreeQ[FactorInteger[#], {2, _}] &]
Out[8]= {1, 3, 5, 7, 9, 11, 13, 15, 17, 19}
```

## Implementation notes

`builtin_freeq` (`src/funcprog.c`) returns `True` iff no subexpression of the first argument matches the pattern `form`. `freeq_at_level` walks the tree depth-first, calling the pattern matcher `match` at each level permitted by the level spec (default `{0, Infinity}`), and short-circuits to `False` on the first match. `Rational`/`Complex` are treated as atomic; `Heads -> False` excludes function heads from the search.

- `Protected`.
- By default, explores levels `{0, Infinity}` and option `Heads -> True` is enabled (with an explicit level spec too).
- A level spec reads each bound on its own scale: a non-negative bound against the level, a negative one against minus the depth (v0.6139). `FreeQ[{f[0], 2}, 0, {0, 1}]` is `True`, as in the reference. Every node used to pass a `{0, n}` spec.
- `form` can be a structural pattern.
- A level spec takes `Infinity` in either slot (`{0, Infinity}`, `{2, Infinity}`), and a `Rule` in the third slot is an option, not a level spec: `FreeQ[f[g[a]], a, Heads -> False]` is `False` (v0.6081).
- A `Flat` call form is also found as a **subset** of a longer call on the same head, as `ReplaceAll` would rewrite it: `FreeQ[a f[1] f[2], x_f y_f]`, `FreeQ[a + b + c, a + b]` and `FreeQ[d ** a ** b ** c, a ** b]` are `False`; an ordered `Flat` head needs a contiguous run (`FreeQ[a && b && c, a && c]` is `True`). `MatchQ`, `MemberQ`, `Count`, `Cases` and `Position` stay whole-expression tests (v0.6081, issue #115).
- A `Rational` or `Complex` number is an atom whose head counts at the number's own level when heads are included, as in the reference: `FreeQ[I x, Complex]` and `FreeQ[f[1/2], Rational]` are `False`, `FreeQ[1/2, Rational, Heads -> False]` is `True`, and the number's parts are never visible (`FreeQ[f[1/2], 2]` is `True`). `MemberQ` with `Heads -> True` sees the head the same way. `Position`, `Count`, `Cases` and `DeleteCases` never see it (`Position[{I}, Complex]` is `{}`).
- A form that is an atom (a symbol, an integer or a string), a blank `_h` on a non-atomic head, or an `Alternatives` of those is searched at the default levels by a walk that compares interned names. No matcher call is made per node. `FreeQ[x, h1 | h2 | ...]` over a 300,000-node sum takes about 3 ms (50 ms before), and answers are unchanged. Every other form, and any level spec, uses the general walk (v0.6121).

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Infinity](../../mathematical-constants/Infinity/), [Rule](../../assignment-and-rules/Rule/), [Flat](../../expression-information/Flat/), [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [MatchQ](../../pattern-matching/MatchQ/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)

## Notes & additional examples

### Notes

`FreeQ[expr, form]` tests whether *no* subexpression of `expr` matches the
pattern `form`, searching at every level. `form` may be a literal symbol or
a full pattern: the third example confirms that differentiating
`Sin[x] Exp[x]` introduces a `Cos` term. The last example is a structural
sieve — keeping only integers whose `FactorInteger` output is free of any
`{2, _}` pair recovers the odd numbers, with `FreeQ` matching against the
`{prime, exponent}` factor structure rather than a numeric value.
