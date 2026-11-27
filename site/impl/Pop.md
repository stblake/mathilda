---
source: src/linkedlist.c
---
**Algorithm.** `builtin_pop` calls `pop_impl(res, false)`. The head is `HoldFirst`, and `stack_target_value` evaluates the target (`Pop::rvalue` for a symbol with no value). An empty LinkedList or List gives `Pop::empty` and stays unevaluated. A LinkedList gets `ll_pop_back`, which removes the last slot in place and returns its element. A typed slot is boxed back into an `Integer`, `Real` or `Complex`. For a variable holding a List, the result is `Last[v]` and the variable is reset to `Most[v]` with `Set`. Any other value gives `Pop::normal`.

**Data structures.** A pop decrements the back run's `end`. Once the back run is empty it takes from the inner end of the front run. Chunks wholly past the end, beyond one spare, are freed as the run shrinks.

**Complexity / limits.** `O(1)` on a LinkedList and `O(n)` on a List (`Most` copies). Pushing with `Push` and removing with `Pop` gives last-in first-out order.
