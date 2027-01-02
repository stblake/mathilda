# PowerExpand

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PowerExpand[expr]`**

expands (a b)^c to a^c b^c and (a^b)^c to a^(b c), and expands Log and Arg of products and powers.

**`PowerExpand[expr, {x1, x2, ...}]`**

expands only with respect to the listed variables.

<details>
<summary>Notes</summary>

The transformations are correct in general only when c is an integer or a and b are positive reals; PowerExpand otherwise disregards branch cuts. With the Assumptions option, Assumptions-\>True gives a universally-correct result and Assumptions-\>assum a result valid under assum. PowerExpand threads over lists, equations, inequalities, and logic functions.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= PowerExpand[Sqrt[x y]]
Out[1]= Sqrt[x] Sqrt[y]

In[2]:= PowerExpand[Log[(a b)^c]]
Out[2]= c (Log[a] + Log[b])

In[3]:= PowerExpand[Sqrt[a b] + Sqrt[c d], {a, b}]
Out[3]= Sqrt[a] Sqrt[b] + Sqrt[c d]
```

### Options (2)

```mathematica
In[4]:= PowerExpand[Sqrt[z^2], Assumptions -> z < 0]
Out[4]= -z

In[5]:= PowerExpand[Log[x y], Assumptions -> True]
Out[5]= (2*I) Pi Floor[1/2 - (Arg[x] + Arg[y])/(2 Pi)] + Log[x] + Log[y]
```

### Applications (5)

```mathematica
In[6]:= PowerExpand[Sqrt[a^2 b^2]]
Out[6]= a b

In[7]:= PowerExpand[Log[a b c]]
Out[7]= Log[a] + Log[b] + Log[c]

In[8]:= PowerExpand[Log[x^n]]
Out[8]= n Log[x]

In[9]:= PowerExpand[Sqrt[x^2], {x}]
Out[9]= x

In[10]:= PowerExpand[(a b)^n, Assumptions -> True]
Out[10]= a^n b^n E^((2*I) n Pi Floor[1/2 - (Arg[a] + Arg[b])/(2 Pi)])
```

## Options & behaviour

Limitations: in `Assumptions -> True` mode the nested-power correction is left
in `Im[...]` form rather than rewritten to `Arg[...]` (mathematically equal).

## Algorithm

expand_power.c -- PowerExpand.

PowerExpand distributes powers over products and collapses nested powers and logarithms:

```text
    (a b)^c   -> a^c b^c
    (a^b)^c   -> a^(b c)
    Log[a b]  -> Log[a] + Log[b]
    Log[a^b]  -> b Log[a]
    Arg[a b]  -> Arg[a] + Arg[b]
```

Sqrt is stored as Power[x, 1/2] and Log[1/z] as Log[Power[z, -1]], so the rules above cover Sqrt[x y] -> Sqrt[x] Sqrt[y], Sqrt[z^2] -> z and Log[1/z] -> -Log[z] without any special-casing.

The rewrites are applied top-down to a fixed point (mirroring Mathematica's ReplaceRepeated semantics): a rule fires at the outermost

```text
matching node and the transformed result is reprocessed.  This is why, e.g.
```

Log[(a b)^c] becomes c (Log[a] + Log[b]) rather than expanding the inner power first.

Three modes, selected by the Assumptions option:

```text
  - Automatic (default): the textbook transforms above.  Correct when the
    bases are positive reals (or the exponents integers); branch issues are
    ignored.
  - Assumptions -> True: emit the universally-correct formulas, attaching a
    branch-correction term built from Floor / Arg / Im / E / I / Pi.
  - Assumptions -> assum: emit the True-mode formula and then refine the
    correction terms under the assumptions (Arg / Im of known-sign reals,
    Floor over assumption-bounded intervals).  Faithful on the documented
    examples; where the assumptions fall outside this reasoning it degrades
    gracefully to the symbolic True-mode form rather than a wrong value.
```

PowerExpand threads over List, equations, inequalities and logic functions, and supports the variable-restricted form PowerExpand[expr, {x1, ...}].

## Implementation notes

**Algorithm.** `builtin_powerexpand` distributes powers over products and collapses nested
powers and logarithms, applying the rewrites `(a b)^c -> a^c b^c`, `(a^b)^c -> a^(b c)`,
`Log[a b] -> Log[a] + Log[b]`, `Log[a^b] -> b Log[a]`, and `Arg[a b] -> Arg[a] + Arg[b]`. Since
`Sqrt[x]` is stored as `Power[x, 1/2]` and `Log[1/z]` as `Log[Power[z, -1]]`, these cover
`Sqrt[x y]`, `Sqrt[z^2] -> z`, `Log[1/z] -> -Log[z]` with no special-casing. The transform
(`pe_rec`) is applied top-down to a fixed point, so an outermost rule fires first and the result
is reprocessed. Three modes are selected by the `Assumptions` option: **Automatic** (default,
the textbook transforms, valid for positive-real bases / integer exponents), **`-> True`** (emit
universally-correct formulas with a branch-correction term built from `Floor`/`Arg`/`Im`/`E`/
`I`/`Pi`), and **`-> assum`** (emit the True-mode formula then refine the correction terms under
the assumptions via `pe_refine`, degrading gracefully to the symbolic form where the reasoning
runs out). It threads over `List`, equations, inequalities, and logic heads, and supports the
variable-restricted form `PowerExpand[expr, {x1, …}]`.

- `Protected`.
- Applies `(a b)^c -> a^c b^c`, `(a^b)^c -> a^(b c)`, `Log[a b] -> Log[a] + Log[b]`,
  `Log[a^b] -> b Log[a]`, and `Arg[a b] -> Arg[a] + Arg[b]`. Because `Sqrt[x]` is
  `Power[x, 1/2]` and `Log[1/z]` is `Log[z^-1]`, these also give
  `Sqrt[x y] -> Sqrt[x] Sqrt[y]`, `Sqrt[z^2] -> z`, and `Log[1/z] -> -Log[z]`.
- **The log of a rational splits into prime logs** (v0.6131), as in the
  reference: `PowerExpand[Log[12]]` is `2 Log[2] + Log[3]`,
  `PowerExpand[Log[3/4]]` is `-2 Log[2] + Log[3]`, `PowerExpand[Log[-8]]` is
  `I Pi + 3 Log[2]`. This is exact on the principal branch, so it needs no
  assumption. `Log[7]` is left alone.
- Rules are applied top-down to a fixed point, so `Log[(a b)^c]` becomes
  `c (Log[a] + Log[b])` rather than expanding the inner power first.
- When a product raised to a non-integer (root) exponent carries a negative
  numeric coefficient together with a `Plus` factor, the sign is folded into
  that factor so the root stays real, e.g.
  `Sqrt[-4 Dt[u]^2 (-1 + u)] -> 2 Dt[u] Sqrt[1 - u]` rather than
  `2 I Dt[u] Sqrt[-1 + u]`. This is value-preserving since `(-1)^c p^c = (-p)^c`.
  The `Plus` may sit under an odd integer power (a reciprocal included), and the
  sign goes to the first such factor in canonical order, so a radicand and its
  reciprocal expand to the same root: `(-((-2 + x) (2 + x)))^(3/2)`,
  `(-1/((-2 + x) (2 + x)))^(3/2)` and `(-4/((-2 + x) (2 + x)))^(3/2)` all take
  `(2 - x)` (the last is `8 (2 - x)^(-3/2) (2 + x)^(-3/2)`; it was
  `-8 I (-2 + x)^(-3/2) (2 + x)^(-3/2)`, beside `(2 - x)^(3/2) (2 + x)^(3/2)` for
  the first). An even power cannot take the sign: `Sqrt[-4/(-1 + v)^2]` is
  `2 I/(-1 + v)`.
- `f^-1[f[x]] -> x` for the inverse-trig / inverse-hyperbolic pairs
  (`ArcTan[Tan[x]] -> x`, `ArcSin[Sin[x]] -> x`, …).
- The default `Assumptions -> Automatic` makes the textbook transforms, which
  are correct when the bases are positive reals or the exponents are integers;
  branch cuts are otherwise ignored.
- `Assumptions -> True` emits the universally-correct result, attaching a
  branch-correction term built from `Floor`, `Arg`, `Im`, `E`, `I`, and `Pi`.
- `Assumptions -> assum` emits the `True`-mode formula and then refines the
  correction terms under `assum` (resolving `Arg`/`Im` of known-sign reals and
  evaluating `Floor` over assumption-bounded intervals). This is faithful on
  the documented examples; for assumptions outside this reasoning it degrades
  to the symbolic `True`-mode form.
- `PowerExpand[expr, {x1, ...}]` expands only subexpressions that mention one
  of the listed variables.
- Threads over `List`, equations, inequalities, and logic functions.

**Attributes:** `Protected`.

## References

**See also:** [Log](../../elementary-functions/Log/), [Protected](../../expression-information/Protected/), [Plus](../../arithmetic/Plus/), [Floor](../../arithmetic/Floor/), [Arg](../../arithmetic/Arg/), [Im](../../arithmetic/Im/), [E](../../mathematical-constants/E/), [I](../../mathematical-constants/I/)

- Source: [`src/expand_power.c`](https://github.com/stblake/mathilda/blob/main/src/expand_power.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_cherry_dilog.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cherry_dilog.c)
- Tests: [`tests/test_cherry_dilog_exp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cherry_dilog_exp.c)
- Tests: [`tests/test_cherry_li.c`](https://github.com/stblake/mathilda/blob/main/tests/test_cherry_li.c)

## Notes & additional examples

### Notes

`PowerExpand[expr]` rewrites `(a b)^c` as `a^c b^c`, `(a^b)^c` as `a^(b c)`, and
expands `Log` and `Arg` of products and powers. These transformations are valid
in general only when `c` is an integer or `a, b` are positive reals; by default
`PowerExpand` disregards branch cuts. Use the variable-list form
`PowerExpand[expr, {x1, ...}]` to expand selectively, or
`Assumptions -> True` to obtain a branch-cut-correct result in which the
discarded `E^(2 Pi I Floor[...])` factor is made explicit.
