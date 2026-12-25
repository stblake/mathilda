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
  - **Orderless and Flat heads** (issue #212). Inside a call on a head with
    these attributes (`Plus`, `Times`, or a user head, read from the
    symbol's attributes), the arguments are compared as the matcher matches
    them, not position by position:
    - *Orderless*: any assignment of the narrower pattern's arguments to the
      wider one's counts, so the canonical order the two were stored in does
      not matter. `u_/y_` is stored as `Times[u_, Power[y_, -1]]` and
      `u_/(a_ + b_)` as `Times[Power[Plus[a_, b_], -1], u_]`; the first now
      covers the second (`y -> a + b`). A sequence takes any subset.
    - *Flat*: a plain blank (`u_`: no type, test or default) takes a whole
      group of the narrower pattern's arguments, as it takes a run of
      operands. `u_/y_` covers `u_/(a_*b_)`, stored as
      `Times[Power[a_, -1], Power[b_, -1], u_]` (`u -> u a^-1`, `y -> b`).
      Under a non-Orderless Flat head the group is a contiguous run.
      Conversely, an argument that can itself take a group (a blank, an
      optional blank, an alternative) is covered only by one that takes the
      same groups -- never by `b_^n_.`, which under Flat takes one operand:
      `ff[c_, d_]` matches `ff[1, 2, 3]`, `ff[b_^n_., k_^m_.]` does not.
    - *Defaults*: an `x_.` can be left out only where its head has a
      `Default` (built in for `Plus`, `Times`, `Power`; `Default[h] = v` for
      a user head; or the explicit `x_:v`). `o[x_, y_.]` does not cover
      `o[a_]` when `o` has none, since `o[1]` does not match it.
    - *OneIdentity*: a pattern such as `c_. z_` also matches a lone `5`
      through its default; it is covered only by a pattern that can do the
      same (`r___ y_` cannot). Likewise `_Power` does not cover `y_^n_.`.
    - *Cost*: the element comparisons and the search are memoised; a cheap
      count of required arguments and a comparison of argument heads reject
      most pairs first. The Orderless search is exponential in the number of
      arguments, so beyond 10 arguments only the stored order is tried, and
      beyond 16 the answer is "no".
    So every row of the issue's table where the first pattern strictly covers
    the second now puts the specific rule first: `u_/(a_ + b_)`,
    `u_/(a_ + b_^2)`, `u_/(a_*b_)` and the two-argument forms, as well as the
    sums with `b_*x_` terms. `u_/y_` against `u_/y_^2` is incomparable
    (`z/w^2` does not match `u_/y_`) and keeps definition order. This differs
    from the reference implementation, which keeps `u_/y_` first in every
    quotient row: by its own documented principle it falls back to definition
    order only when it cannot establish that one rule is more general. A
    randomised harness, `tests/rule_order_soundness.m`, checks every cover
    the test claims against random instances.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [OwnValues](../../assignment-and-rules/OwnValues/), [RuleDelayed](../../assignment-and-rules/RuleDelayed/), [HoldPattern](../../pattern-matching/HoldPattern/), [Definition](../../expression-information/Definition/), [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/), [Repeated](../../pattern-matching/Repeated/), [Plus](../../arithmetic/Plus/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_clearall_remove_protect.c`](https://github.com/stblake/mathilda/blob/main/tests/test_clearall_remove_protect.c)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)

## Notes & additional examples

### Notes

`DownValues[s]` returns the pattern rules defined on `s` via `f[args] := ...`. Each entry is the stored `lhs -> rhs` rule the evaluator tries when `s` is called.
