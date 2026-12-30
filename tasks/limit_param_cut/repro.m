(* One-sided Limit on a branch cut with a parametric argument (found by the
   defint campaign F7, 2026-12-30).  Expected values in the comments. *)
Print[InputForm[Limit[Log[a + I x], x -> 0, Direction -> "FromAbove", Assumptions -> a < 0]]];
(* expected: I Pi + Log[-a]    got: Log[a] *)
Print[InputForm[Limit[Log[a + I x], x -> 0, Direction -> "FromBelow", Assumptions -> a < 0]]];
(* expected: -I Pi + Log[-a]   got: Log[a] *)
Print[InputForm[Limit[Log[-1/2 + I x], x -> 0, Direction -> "FromAbove"]]];
(* numeric argument, correct: I Pi - Log[2] *)
