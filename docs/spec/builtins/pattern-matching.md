# Pattern Matching

- **Width.** A call pattern may have any number of arguments: a leading run of
  elements with one way to match (a literal; `_`, `_h`, `x_`, `x_h` in an ordered,
  non-`Flat` head; a literal in an `Orderless` head) is matched in a loop, not one
  continuation level per argument, so `$RecursionLimit` bounds nesting depth only.
  Until v0.6081 `MatchQ[e, e]` was `False` for a sum of 512 or more terms (issue #116).
- `_`: `Blank[]`.
- `__`: `BlankSequence[]`.
- `___`: `BlankNullSequence[]`.
- `x_`: `Pattern[x, _]`.
- A literal symbol in a pattern is literal even when a pattern variable of the
  same name is bound (v0.6139): `{i, b}` matches `{b_, b}` with `b -> i`, and
  `{i, i}` does not, as in the reference. The literal used to be read as the
  binding, so FeynCalc's `FV[a, b_] FV[q, b_] + FV[b, c_] FV[q, c_]` never matched.
- `_h`: Matches expression with head `h`. Head-typed blanks cover the atomic
  numeric heads too: `_Rational` matches `1/2` (`Rational[1, 2]`), `_Complex`
  matches `3 + 4 I` (`Complex[3, 4]`), and `_Integer` matches an arbitrary-size
  bigint.
- `p ? test`: `PatternTest[p, test]`. On a sequence blank (`__?test`,
  `___?test`) the predicate is applied to every matched element.
- `lhs /; condition`: Conditional matching. Chained `/;` nests right, i.e.
  `p /; c1 /; c2` is `Condition[p, Condition[c1, c2]]`, and every leaf condition
  must hold (`Condition` is `HoldAll`, so the leaves are evaluated individually).
  A failing condition (or a failing later argument) **backtracks into nested
  patterns** — every assignment of a nested `Orderless` / `Flat` / sequence match is
  tried, as in the reference (v0.451): `MatchQ[g[z x^k], g[a_ f_] /; FreeQ[a, x]]` is
  `True` (`a -> z`), where the matcher previously committed to the nested match's
  first split (`a -> x^k`) and failed.
- `p1 | p2 | ...`: `Alternatives`, matches any one of the `pi`. A name that
  appears only in a branch that was not taken stays unbound during the match,
  and is bound to `Sequence[]` once the whole match succeeds, so it stands for
  nothing on the right-hand side: `1 /. (x_ | y_) :> {x, y}` is `{1}`. A later
  occurrence can still bind the name: `f[1, 2] /. f[x_ | y_, y_] :> {x, y}` is
  `{1, 2}` (v0.475).
- `sym:p`: `Pattern[sym, p]`. The `:` binds only the token just before it (see
  [Operators](../operators.md)), so `n_.*a:_g` is `n_. * (a:_g)`. The name is
  bound first and `p` is then matched with the rest of the match as its
  continuation, so a later failure backtracks into `p`'s other assignments:
  `ReplaceList[2 x, p:x_.*y_ :> {x, y}]` lists all three matches (v0.475).
- `Except[c]`, `Except[c, p]`: matches anything not matching `c` (and, in the
  two-argument form, also matching `p`).
- `HoldPattern[p]`: matches as `p` but keeps `p` unevaluated when the rule is
  formed (so e.g. `x_ + x_` is preserved as a sum pattern rather than
  collapsing to `2 x_`).
- `Literal[p]`: the obsolete System` synonym of `HoldPattern` (`HoldAll`,
  `Protected`), still used by old packages (`Dt[f] /. Literal[Dt[x_Symbol]] ->
  ...` in DifferentialForms). Every pattern consumer -- rules, assignments,
  `ReplaceAll`, `Cases`, `MatchQ` -- treats it exactly as `HoldPattern`, but it
  stays a distinct symbol: it prints as `Literal`, and `ReleaseHold` and `N`
  treat it as an ordinary head. In C, test pattern
  semantics with `SYM_IS_HOLDPATTERN(h)`, never `h == SYM_HoldPattern`.
- `Verbatim[expr]`: matches `expr` taken literally — the pattern constructs
  inside `expr` are not interpreted, so `Verbatim[x_]` matches only the literal
  `x_` (`Pattern[x, Blank[]]`).
- `PatternSequence[p1, ..., pm]`: matches a run of arguments each matching
  `p1..pm`; `PatternSequence[]` matches zero arguments, and `x:PatternSequence[
  ...]` binds `x` to the matched `Sequence`. A `Condition` may wrap it, named or
  not: `f[PatternSequence[x_, y_] /; x < y]` matches `f[1, 2]` (audit PatternSequence#1).
- `OrderlessPatternSequence[p1, ..., pm]`: matches a **contiguous run** of
  arguments at its own position, as any sequence element does, with the `pi`
  matching the run's elements in any order (even under a non-`Orderless` head).
  `f[2, 1, b]` matches `f[OrderlessPatternSequence[1, 2], ___]` but `f[1, b, 2]`
  does not. A `pi` may be a sequence pattern (`f[OrderlessPatternSequence[x__,
  c]]` matches `f[a, b, c]` with `x -> Sequence[a, b]`). Literal `pi` are placed
  first, on the first equal element. `x:OrderlessPatternSequence[...]` binds `x`
  to the run in its original order. Before v0.475 the `pi` could take any
  argument anywhere, which matched too much (`f[1, 2, 3]` matched
  `f[3, OrderlessPatternSequence[1, 2]]`).
- `Longest[p]` / `Shortest[p]`: prefer the longest / shortest match for a
  sequence pattern `p`; transparent at a non-sequence position.
- A sequence pattern used at the **top level** matches the single subject as a
  length-1 sequence: `MatchQ[a, a..]`, `MatchQ[a, (_)..]` and `MatchQ[a, a...]`
  are all `True` (as are `__`/`___` there). A `List` is one expression, so it
  is not decomposed against a bare top-level sequence pattern —
  `MatchQ[{a, b}, (a | b)..]` is `False` (use `{(a | b)..}`). Nested repeats
  such as `Repeated[RepeatedNull[a]]` (`(a...)..`) are matched by routing each
  repetition through this top-level rule.

The matcher's recursion depth is bounded by the same user-visible
`$RecursionLimit` the evaluator uses (default `1024`): a subject or pattern
nested deeper than that yields a graceful non-match rather than overflowing the
C stack. Raise `$RecursionLimit` to match deeper structures.

## Cases

- **Option lists** (v0.7031, issue #146): a trailing option argument — a rule,
  or a possibly empty, possibly nested list of rules, `OptionQ`'s test — is an
  option, never the level spec or the count: `Cases[{p}, p, {}]`,
  `Cases[{p}, p, Infinity, {}]` and `Cases[{p}, p, {{}}]` are `{p}`, and
  `Cases[f[p], _Symbol, Infinity, {Heads -> True}]` reads the list. The same
  holds for `Count`, `DeleteCases`, `Position`, `FreeQ`, `MemberQ`, `Level`
  (`Level[e, {1}, {}]` is not `{}[...]`), `FirstCase`, `Replace` and the `Map`
  family. Past the last positional slot of any head that takes options, the
  argument checker accepts such a list too (`Count[{p}, p, Infinity, {}]`).
- The count `n` (fourth argument) is a non-negative integer or `Infinity`; anything else is `Cases::innf` and the call stays unevaluated (audit Cases#2).
- `FirstCase[expr, patt, default, levelspec]` searches the levels of `levelspec` (it delegates to `Cases[expr, patt, levelspec, 1]`, so the walk stops at the first case; audit FirstCase#2).
Gives a list of elements that match a pattern.
- `Cases[{e1, e2, ...}, pattern]`
- `Cases[{e1, ...}, pattern -> rhs]`
- `Cases[expr, pattern, levelspec]`
- `Cases[expr, pattern -> rhs, levelspec]`
- `Cases[expr, pattern, levelspec, n]`
- `Cases[pattern]`

**Features**:
- Uses standard level specifications. A positive bound counts levels from the
  top and a negative bound `-k` counts by `Depth`. The two combine
  independently, so a mixed spec such as `{2, -1}` (level 2 down to the leaves)
  works in `Cases`, `Count`, `Position`, `DeleteCases`, `MemberQ` and `FreeQ`.
  Before v0.475 it matched nothing.
- Defaults to level `{1}`.
- A plain `_h` pattern is tested by comparing heads, skipping the matcher, on
  every compound node of a level traversal (v0.6052).
- Option `Heads -> True` includes heads of expressions.
- Operates in depth-first post-order traversal.
- `Cases[expr, p :> v /; test]` takes the guard as part of the match, as
  `ReplaceAll` does: `Cases[{1, 2, 3}, x_ :> (x^2 /; x > 1)]` is `{4, 9}` (v0.586).

## DeleteCases
Removes the elements of an expression that match a pattern.
- `DeleteCases[expr, pattern]`
- `DeleteCases[expr, pattern, levelspec]`
- `DeleteCases[expr, pattern, levelspec, n]`
- `DeleteCases[pattern]`

**Features**:
- Uses standard level specifications, defaulting to level `{1}`.
- Option `Heads -> True` tests heads as well; deleting a head is equivalent to applying `FlattenAt` at that point, splicing the remaining arguments into the parent.
- Traverses `expr` in depth-first post-order (leaves before roots) so that the `n` budget is spent on deeper matches before shallower ones.
- The match test is applied to the original subexpression (not the version with children already deleted), matching the reference semantics.

## Position
Gives a list of the positions at which objects matching a pattern appear.
- `Position[expr, pattern]`
- `Position[expr, pattern, levelspec]`
- `Position[expr, pattern, levelspec, n]`
- `Position[pattern]`

**Features**:
- Defaults to levels `{0, Infinity}` with `Heads -> True`.
- Yields lists of indices in lexicographic order.
- A fourth argument other than a non-negative integer or `Infinity` issues `Position::innf` and the call stays unevaluated (audit Position#2).

## FirstPosition

- A malformed level spec is `FirstPosition::level` (not `Position::level`) and the call stays unevaluated (audit FirstPosition#2).
Gives the position of the first element matching a pattern, in depth-first order.
- `FirstPosition[expr, pattern]` — the position, or `Missing["NotFound"]` if none matches.
- `FirstPosition[expr, pattern, default]` — `default` if no match is found.
- `FirstPosition[expr, pattern, default, levelspec]`

**Features**:
- Attributes `{HoldRest, Protected}`; `default` is evaluated only when it is returned.
- Same defaults as `Position`: levels `{0, Infinity}` with `Heads -> True`; a position of `{}` is the whole of `expr`.
- Over an association the position is a key, e.g. `{Key[k], ...}`.
- Delegates to `Position` (with the first-match cap), so traversal, level specs, the `Heads` option, and association handling match `Position` exactly.

```mathematica
In[1]:= FirstPosition[{a, b, c, b}, b]
Out[1]= {2}

In[2]:= FirstPosition[{{1, 2}, {3, 4}}, 4]
Out[2]= {2, 2}

In[3]:= FirstPosition[{1, 2, 3}, 5, None]
Out[3]= None
```

## Count

- `Count[expr, patt, -n]` counts levels 1 through `-n`, consistent with `Level` (`Count[{a, {b}}, _, -1]` is `3`; audit Count#1).
Gives the number of elements or subexpressions that match a pattern.
- `Count[list, pattern]`
- `Count[expr, pattern, levelspec]`
- `Count[pattern]`

**Features**:
- Uses standard level specifications, defaulting to level `{1}`.
- Option `Heads -> True` evaluates heads of expressions.
- Effectively returns the length of the list generated by `Cases` for the same arguments.
- `p:def`: `Optional[p, def]`, matches `p`, but if omitted defaults to `def`.
- `x_.`: `Optional[Pattern[x, _]]`, matches `x_`, but if omitted defaults to globally specified `Default` values.
  An `Optional` that is the whole pattern (not an argument slot) has nothing to be absent from and matches what its pattern matches: `MatchQ[2, x_:0]` is `True`, `Cases[{1, a, 2}, _Integer:0]` is `{1, 2}` (audit Optional#1).
- `p..`: `Repeated[p]`, matches a sequence of one or more expressions, each matching `p`.
- `p...`: `RepeatedNull[p]`, matches a sequence of zero or more expressions, each matching `p`.
- `Repeated[p, max]`, `Repeated[p, {min, max}]`, `Repeated[p, {n}]`: match sequences of length bounded by `max` or `{min, max}` (`max` may be `Infinity`). Equivalent properties exist for `RepeatedNull`. The bounds count *repetitions*, so they are argument counts only when `p` matches one argument at a time. A malformed spec (negative or non-integer count, `{min, max}` with `min > max`, `Repeated[p, 0]`) issues `Repeated::range` or `Repeated::order` and matches nothing. A bound too large for any argument list (`10^30`) acts as unbounded. `Repeated` and `RepeatedNull` are `Protected`.
- **Tokenization.** `..` and `...` are single tokens that take precedence over a decimal point: `0..` is `Repeated[0]`, `0...` is `RepeatedNull[0]`, and `1.5..` is `Repeated[1.5]`. After a headed or sequence blank the dots are the repeat operator (`_Integer..`, `x__..`). After a bare single blank `_.` is formed first, as in the reference, so `_...` is `(_.)..` and `_..` is a syntax error; write `(_)..` (that is also how it prints).
- **Unnamed sub-patterns** inside a repeat must bind the same value in every repetition: `{1, 1}` matches `{(x_ /; x > 0)..}`, `{1, 2}` does not. An unconstrained `x:p..` followed by more patterns takes the *shortest* run (`{1, 1, 2} /. {x:1.., y___} :> {{x}, {y}}` is `{{1}, {1, 2}}`); wrap it in `Longest` for the longest run.
- **Backtracking into units.** When the rest of the match fails, or
  `ReplaceList` asks for more matches, the unit search tries the next way to
  split the run: `ReplaceList[f[a, a], f[x__..] :> {x}]` is `{{a}, {a, a}}`
  (v0.475).
- **Multi-argument units.** The repeated pattern may span several arguments: `{a, b, a, b}` matches `{PatternSequence[a, b]..}`, `{c, a, b}` matches `{(PatternSequence[a, b] | c)..}`, and `{1, 2, 1, 2} /. {x__..} :> {x}` is `{1, 2}`. A unit of fixed width is checked in one linear pass. A variable-width unit is searched over its feasible widths without recursion, so a 40 000-argument subject stays linear even when the match fails.
- **Sequence alternatives.** An `Alternatives` whose branches span other than one argument matches as a sequence, named or not: `{a, b, d}` matches `{PatternSequence[a, b] | c, d}`, and `{a, b, d} /. {x:(PatternSequence[a, b] | c), y___} :> {{x}, {y}}` is `{{a, b}, {d}}`.

## Default Values
- `Default[f] = val`: Sets the default value for arguments of `f`.
- Built-in default values include `0` for `Plus` and `1` for `Times` and `Power`.
- Used automatically by the pattern matcher when `_.` is present in the pattern.
- `Default[Plus]` is `0`, `Default[Times]` is `1` and `Default[Power, 2]` is `1` (audit Default#1).
- `Default` is `Protected`; `Default[f] = v` is a definition for `f` and only `f`'s protection is
  consulted. `DefaultValues[f]` lists them as `{HoldPattern[Default[f]] :> v}`; `ClearAll[f]` and
  `Remove[f]` drop them, and `Definition[f]` shows them (audit Default#3, Default#4).

## Attributes in matching
- **Orderless.** Pattern arguments may take the subject's arguments in any
  order. A literal argument (no pattern construct) is matched to the first
  equal argument only, because every equal choice leaves the same bindings:
  `ReplaceList[o[a, a], o[a, x_] :> x]` is `{a}`.
- **Enumeration order** (which match `ReplaceList` lists first, and so which
  one `Replace` or a definition takes). For the arguments of one call, as in
  the reference, with three nested loops:
  1. Outermost, the Optional defaults of the level's slots. All matches with
     no slot defaulted come first, then those with the last Optional slot
     defaulted, and so on; the earliest Optional slot counts most.
     `ReplaceList[s[1] s[2] s[3], r_. q_. s[a_] :> {r, q, a}]` lists the six
     `{s[i], s[j], a}` first, then the three with `r -> 1`, then the three with
     `q -> 1`.
  2. Then which elements go to which slot. Slots are taken in canonical pattern
     order, with the leftover-takers last: sequences, Flat blanks, and an
     Optional wrapping one. `r_. s[a_]` enumerates `a = 1, 2, 3` with `r` the
     rest, as `r_ s[a_]` does. For an ordered head this loop is the sequence
     split.
  3. Innermost, for that assignment, each slot's own internal alternatives,
     slot by slot in slot order. These are the orientations of a nested
     `Orderless` call, a nested split, an `Alternatives` branch, or an inner
     Optional. With `Aa` Orderless, `ReplaceList[ch[e, j] ch[x, i] Aa[i, j],
     r_ ch[a_, ii_] Aa[ii_, jj_] :> {ii, r}]` is `{{j, ch[x, i]}, {i, ch[e, j]}}`:
     `Aa`'s second orientation is tried before `ch` moves on. A rule's
     condition is checked once the whole assignment is made, so it backtracks
     into the alternatives first.

  Before, step 3 ran outside step 2, and an Optional leftover-taker was
  enumerated first. Differs from the reference: a `/;` inside one slot of an
  `Orderless` product sees the bindings of the earlier slots in Mathilda, but
  of no other slot in the reference (`ReplaceList[f[1] g[1] g[2] h[3], f[i_]
  g[k_ /; k == i] r_ :> ...]` is `{}` there).
- **OneIdentity.** `f[p1, ..., pn]` matches a lone `x` as though it were
  `f[x]` only through **defaults**: some `pi` must be Optional, so that the
  others match `x` while it takes its default (`x` matches `Times[n_., x_]`
  with `n -> 1`). Without an Optional, `f[x_]` matches neither `x` nor
  `f[a, b]`, and `f[]` under Flat+OneIdentity does not match `f[x_]` (before
  v0.475 all three matched). Under Flat, a subject that already has head `f`
  is covered by the ordinary path, so its default match is listed once.
  A guarded form keeps this: `MatchQ[h[g], a_. h[b_] /; FreeQ[{a, b}, h]]` is
  `True` with `a -> 1` (before v0.586 the guard made a head mismatch final).
- **A call with a pattern head matches one operand of a Flat call**
  (v0.6020), as in the reference. `g_[y__]` and `_[x_]` never take a group
  `h[...]` of several operands: `ReplaceList[ff[a[1], b[2], c[3]],
  ff[g_[y__], c[3]] :> g]` is `{}` for a Flat, Orderless `ff`, and
  `ff[a[1], b[2], c[3]] /. ff[g_[y__], c[3]] :> {g, {y}}` is
  `ff[b[2], {a, {1}}]`. Before, `g` could bind `ff` over `a[1], b[2]`. In a
  product, the UpValue `q /: q[z_, x_] f_[y__] := ...` used to try
  `f -> Times` over all the other factors.
- **Flat without OneIdentity** differs from the reference in `ReplaceList` enumeration.
  The reference binds a one-operand slice both as `h[b]` and as `b` and repeats matches;
  Mathilda binds `b` once. These cases are recorded, report-only, in
  `tests/match_exhaustive_observe.m`.

## OptionsPattern
- **Against one expression** (v0.7031, issue #146), `OptionsPattern[]` matches
  an option argument by `OptionQ`'s test — a rule, or a list of rules nested to
  any depth, the empty list included — so `MatchQ[{}, OptionsPattern[{}]]`,
  `MatchQ[{a -> 1}, OptionsPattern[]]` and `{} /. OptionsPattern[] -> z` match,
  a name binds the whole expression (`{a -> 1} /. o:OptionsPattern[] :> {o}` is
  `{{a -> 1}}`), and `OptionsPattern[] /; c` works unnamed. It used to be
  compared structurally and never matched.
- `OptionsPattern[]` matches the trailing option arguments of a call — each a
  `name -> value` (or `name :> value`) rule, or a `List` of such rules, which is
  flattened. As the least-specific, variable-arity slot it greedily consumes the
  whole trailing option run; any remaining non-option argument makes the rule
  fail to match.
- Inside the rule's right-hand side, `OptionValue[name]` (and
  `OptionValue[f, name]`) read the matched options, falling back to the defaults
  registered with the head via `Options` (see
  [Assignment and Rules](assignment-and-rules.md)).
- `OptionsPattern[{name -> default, ...}]` (or a single rule) carries its own
  defaults, which `OptionValue` uses for an option that was not passed:
  `q[x_, OptionsPattern[{o -> 1}]] := OptionValue[o]` gives `q[1] == 1` and
  `q[1, o -> 2] == 2` (v0.475).
- Option lists may nest to any depth: `gg[x_, OptionsPattern[]]` matches
  `gg[1, {{a -> 5}}]` (v0.592).
- **Any position** (v0.6011). `OptionsPattern[]` need not be the last element.
  Before later elements it takes a leading run of option arguments, longest
  first and down to none, and the rest go to the later elements:
  `MatchQ[t[x], t[OptionsPattern[], a_]]` is `True`, and
  `t[a -> 1, x] /. t[o:OptionsPattern[], b_] :> {{o}, b}` is `{{a -> 1}, x}`.
  On an `Orderless` head the slot sorts first: `s[a__, OptionsPattern[]]`
  becomes `s[OptionsPattern[], a__]` and still matches `s[x]`.
- **Orderless heads** (v0.6147, #123). The arguments of an `Orderless` head are
  in canonical order too, so its options need not lead: after
  `SetAttributes[h, Orderless]`, `h[a_, OptionsPattern[]]` (stored as
  `h[OptionsPattern[], a_]`) is called as `h[1, o -> v]`. There the slot takes
  the option arguments wherever they sit, all of them first and then fewer,
  and the rest go to the other elements. A definition like
  `fun[a_, b_, c_, OptionsPattern[]] := r /; OptionValue[Explicit]` now fires
  whether `SetAttributes` comes before or after it, as in the reference.
- **Named and guarded.** `opts:OptionsPattern[]` binds `opts` to the option
  arguments as written: a list of rules stays a list (`f[x_, o:OptionsPattern[]]
  := {o}; f[1, {a -> 1}, b -> 2]` is `{{a -> 1}, b -> 2}`). A guard on it,
  `(opts:OptionsPattern[]) /; test`, is checked once the options are bound
  (`Isolate[ex_, (opts:OptionsPattern[]) /; opts =!= {}] := ...`); it used to
  never match (v0.591).

```mathematica
In[1]:= Options[g] = {a -> 1, b -> 2};
        g[OptionsPattern[]] := {OptionValue[a], OptionValue[b]}
        {g[], g[a -> 17], g[{a -> 3, b -> 4}]}
Out[1]= {{1, 2}, {17, 2}, {3, 4}}
```

## MatchQ

- The subject is not evaluated a second time: `MatchQ[Unevaluated[1 + 1], _Plus]` is `True` (audit MatchQ#2). `MatchQ[form][expr]` is the operator form (audit MatchQ#1).

## Longest

- `Longest[PatternSequence[...]]` (named or not) tries the longest run first (audit PatternSequence#2).

- **Priorities.** `Shortest[p, pri]` and `Longest[p, pri]` take a priority:
  the element with the highest priority gets its preferred width first, then
  the next, and the elements without one follow in position order (without
  priorities the leftmost element's width is the outermost choice).
  `{a, b, c, d} /. {Shortest[x__, 1], Shortest[y__, 2]} :> {{x}, {y}}` is
  `{{a, b, c}, {d}}` (y made shortest first), and with `Longest` in place of
  `Shortest` it is `{{a}, {b, c, d}}`. Not under an `Orderless` or `Flat` head,
  where the enumeration has its own order.

## OrderlessPatternSequence

- A `Condition` around it (`OrderlessPatternSequence[x_, y_] /; x < y`) is checked once the run is bound (audit OrderlessPatternSequence#1).

## Literal

- `Literal[expr]`: an obsolete synonym of `HoldPattern`. It is equivalent to
  `expr` for pattern matching and keeps `expr` unevaluated.

**Features**:
- Every pattern consumer treats it exactly as `HoldPattern`: the matcher's
  `SYM_IS_HOLDPATTERN` test accepts both heads, so rules, assignments,
  `ReplaceAll`, `Cases` and `MatchQ` look through it.
- It stays a distinct symbol: it prints as `Literal`, is not `SameQ` to the
  matching `HoldPattern`, and `ReleaseHold` does not remove it.
- Attributes `HoldAll`, `Protected`. New code should use `HoldPattern`.

```mathematica
In[1]:= Cases[{a + b, x^2, a + c}, Literal[_ + _]]
Out[1]= {a + b, a + c}

In[2]:= Hold[1 + 1, 2] /. Literal[1 + 1] -> two
Out[2]= Hold[two, 2]

In[3]:= ReleaseHold[Literal[1 + 1]]
Out[3]= Literal[1 + 1]
```
