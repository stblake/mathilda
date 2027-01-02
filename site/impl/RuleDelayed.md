---
source:
  - src/replace.c
  - src/attr.c
---
**What it is.** `RuleDelayed[lhs, rhs]`, written `lhs :> rhs`, is an ordinary expression without a C handler. The attribute table gives it `HoldRest`, `SequenceHold` and `Protected`: the left-hand side is evaluated when the rule is built, and the right-hand side is not.

**What reads it.** The functions of `replace.c` recognise a rule by its head (`is_rule`) and remember whether it is delayed. They match the left-hand side with the pattern matcher. At each match a fresh copy of the right-hand side is made, in which the pattern names are replaced by the matched expressions. This copy is put in the place of the matched part and is evaluated as part of the result. For `Rule` the steps are the same, and the difference is only that its right-hand side had been evaluated before.

A right-hand side of the form `body /; test` is used only if the test gives `True` for the current match; otherwise the rule counts as not matching. Definitions made with `:=` are listed by `DownValues` as delayed rules.

**Limits.** The right-hand side is evaluated once per match, so an expensive constant should be computed beforehand. Attributes: `HoldRest`, `Protected`, `SequenceHold`.
