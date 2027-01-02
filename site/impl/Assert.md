---
source: src/funcutil.c
---
**Algorithm.** `builtin_assert` receives the test held. It evaluates a copy and compares the result with the symbol `True`. For any other result, including a comparison that stays symbolic, it converts the original, unevaluated test to text and issues the message `Assert::asrtf`, or `Assert::asrtfl` with the tag when there is a second argument. The messages go through `mth_message`, so `Quiet` silences them and `Check` sees them. The value is `Null` in both cases. With no argument or more than two, an argument-count message is issued and the call stays unevaluated.

**Data structures.** None beyond the printed form of the test.

**Complexity / limits.** The cost is that of evaluating the test, and it is paid every time. The function does not stop the evaluation that contains it. Because the test is held, the message shows the condition as written, for example `x >= 0`, and not the values that made it fail. Attributes: `HoldAll`, `Protected`.
