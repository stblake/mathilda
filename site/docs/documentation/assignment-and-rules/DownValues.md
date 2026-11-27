# DownValues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DownValues[s]`**

gives a list of down-value rules for s.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= f[x_] := x^2; DownValues[f]
Out[1]= {HoldPattern[f[x_]] :> x^2}

In[2]:= a = 5; OwnValues[a]
Out[2]= {HoldPattern[a] :> 5}
```

### Applications (3)

```mathematica
In[3]:= square[n_] := n*n

In[4]:= DownValues[square]
Out[4]= {HoldPattern[square[n_]] :> n n}

In[5]:= square[7]
Out[5]= 49
```

## Implementation notes

`builtin_down_values` (1-arg, symbol only) calls `symtab_get_down_values(sym)` to fetch the raw `Rule*` linked list held on the `SymbolDef`, then `rules_to_list` walks it, wrapping each node's `pattern`/`replacement` pair (deep-copied) in a `Rule[lhs, rhs]` and collecting them into a `List`. The rules are returned unevaluated — they are emitted as literal `RuleDelayed`-style `Rule` heads without re-evaluating the stored patterns. DownValues are stored newest-first, which is the traversal order here.

- Each rule is returned as `HoldPattern[lhs] :> rhs` (a `RuleDelayed` whose
  left-hand side is wrapped in `HoldPattern`), matching the reference. The
  `HoldPattern` keeps the stored pattern from re-matching its own definition, and
  the `RuleDelayed` keeps the right-hand side unevaluated, so the returned list is
  **inert**: querying `DownValues[f]` for a recursive `f` does not re-trigger the
  recursion, and a right-hand side such as `RandomInteger[...]` is shown held
  rather than evaluated afresh on each query.
- A guard written on the right of a delayed assignment lists on the right:
  after `q[x_, y_] := "g" /; x > y`, `DownValues[q]` is
  `{HoldPattern[q[x_, y_]] :> "g" /; x > y}`, while `q[x_, y_] /; x > y := "g"`
  lists as `{HoldPattern[q[x_, y_] /; x > y] :> "g"}`. Both match identically
  (the right-hand guard is stored hoisted onto the pattern; the rule records
  that it was written on the right). The same holds for UpValues, SubValues and
  `Definition` / `?q`, and assigning a listing back (`DownValues[q] =
  DownValues[q]`) re-installs the same rules.
- Returns `{}` for a symbol that carries no rules of the requested kind.
- **Order** (v0.6022, as in the reference). The list is ordered by pattern
  generality, not by a score.
  - **Pattern-free definitions** (`f[1]`, `f[g[a]]`) come first of all, in
    definition order. They are also kept in a per-symbol hash index (v0.6023),
    so looking one up or redefining it does not scan the other stored values.
    A memoised `f[n_] := f[n] = ...` over 20000 values takes ~0.03 s; it took
    ~38 s, because every call matched against every stored value. A `Flat` or
    `Orderless` head still scans, since a literal `f[a, b]` matches more than
    its equal there.
  - **Strictly more general.** A new pattern rule goes ahead of the first
    stored rule that matches everything it matches, and more. So `f[x_]`
    follows `f[x_Integer]`, `f[x_?EvenQ]` and `f[x_ /; x > 0]`, and
    `f[x__]` follows `f[x_, y_]`.
  - **Incomparable.** Two patterns, neither of which covers the other, keep
    definition order however specific either looks:
    `f[x_Integer]; f[x_?EvenQ]` and `f[h[x__, y_]]; f[h[x_, y__]]`. So does
    FeynCalc's `h[b___G, di_G, c__G] /; ..` before a later
    `h[b___, G[5], c:G[_[__]].., d___]`, which a score had once moved ahead.
  - **Mutual cover.** Of two patterns that cover each other the newer goes
    first: `x_` and `x_^n_.`, or `h[x___, y___]` and `h[z___]`. Two that are
    the same up to renaming are the exception: conditional definitions
    `f[x_] := a /; c` kept side by side stay in definition order.
  - **Guards** narrow a pattern but do not order it otherwise:
    `f[p[a_, a_]] := 1; f[p[a1_, b1_]] := 2 /; True` tries the first rule
    first, and `f[x_] := 1; f[x_ /; x > 0] := 2` gives `f[3]` = `2`.
  - The comparison is structural and conservative. It understands typed
    blanks, sequences, `Repeated` (`x:p..` is narrower than `x__`), defaults
    (`x_^n_.` also matches what `x_` matches), alternatives, tests and
    nonlinear patterns (`f[x_, x_]` is never taken as the more general).
    When it cannot tell, it keeps definition order.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [OwnValues](../../assignment-and-rules/OwnValues/), [RuleDelayed](../../assignment-and-rules/RuleDelayed/), [HoldPattern](../../pattern-matching/HoldPattern/), [Definition](../../expression-information/Definition/), [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/), [Repeated](../../pattern-matching/Repeated/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)

## Notes & additional examples

### Notes

`DownValues[s]` returns the pattern rules defined on `s` via `f[args] := ...`. Each entry is the stored `lhs -> rhs` rule the evaluator tries when `s` is called.
