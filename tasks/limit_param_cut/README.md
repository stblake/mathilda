# Limit on a branch cut with a parametric argument

`Limit[Log[a + I x], x -> 0, Direction -> "FromAbove", Assumptions -> a < 0]`
returns `Log[a]` from both sides. The correct one-sided limits are
`Log[-a] + I Pi` (from above) and `Log[-a] - I Pi` (from below): the argument
crosses the negative real axis at `x = 0`.

The branch-cut layer `layer_branch_cut_side` in `src/calculus/limit.c` only
reads the side when the point value is numeric (`cut_numeric_sign`). The
numeric case `Log[-1/2 + I x]` is correct.

Fix direction: when the argument's value `c` at the point is symbolic, decide
`c < 0` under the Limit's assumptions (Refine) and the sign of the imaginary
part's derivative in the direction of approach, then take the side as the
numeric path does. When neither is decided, abstain instead of returning the
principal value.

Who it affected: Newton-Leibniz takes these one-sided limits at a cut point.
`Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0]` returned
`Log[a + I] - Log[a - I]`, which is off by `2 I Pi` (the truth is
`2 I ArcTan[1/a]`), once Solve over the Reals stopped returning the non-real
pole `x = I a`. NL now declines when the real part at a cut point is parametric
and not provably positive (`nl_collect_cuts`). Run `./Mathilda -file repro.m`.
