# Pattern Matching

14 built-in function(s) in this category.

- [`Blank`](Blank.md) — _ or Blank[] represents any single expression.  _(Stable)_
- [`BlankNullSequence`](BlankNullSequence.md) — ___ or BlankNullSequence[] represents a sequence of zero or more expressions.  _(Stable)_
- [`BlankSequence`](BlankSequence.md) — __ or BlankSequence[] represents a sequence of one or more expressions.  _(Stable)_
- [`Default`](Default.md) — Default[f]  _(Stable)_
- [`FirstPosition`](FirstPosition.md) — FirstPosition[expr, pattern] gives the position of the first element in expr matching pattern (in depth-first order), or Missing["NotFound"] if no such element is found.  _(Stable)_
- [`HoldPattern`](HoldPattern.md) — HoldPattern[expr]  _(Stable)_
- [`Literal`](Literal.md) — Literal[expr]  _(Stable)_
- [`Longest`](Longest.md) — Longest[p] is a pattern object that matches the longest sequence consistent with the pattern p.  _(Stable)_
- [`MatchQ`](MatchQ.md) — MatchQ[expr, form]  _(Stable)_
- [`Optional`](Optional.md) — patt:def or Optional[patt, def]  _(Stable)_
- [`OrderlessPatternSequence`](OrderlessPatternSequence.md) — OrderlessPatternSequence[p1, p2, ...] is a pattern object that matches a sequence of arguments, in any order, that together match p1, p2, ....  _(Stable)_
- [`Repeated`](Repeated.md) — p.. or Repeated[p] is a pattern object that represents a sequence of one or more expressions, each matching p.  _(Stable)_
- [`RepeatedNull`](RepeatedNull.md) — p... or RepeatedNull[p] is a pattern object that represents a sequence of zero or more expressions, each matching p.  _(Stable)_
- [`Shortest`](Shortest.md) — Shortest[p] is a pattern object that matches the shortest sequence consistent with the pattern p.  _(Stable)_
