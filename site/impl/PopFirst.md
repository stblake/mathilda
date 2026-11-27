---
source: src/linkedlist.c
---
**Algorithm.** `builtin_popfirst` calls `pop_impl(res, true)`, the routine shared with `Pop`. The target is held and then evaluated (`PopFirst::rvalue` for a symbol with no value). An empty list gives `PopFirst::empty`. A LinkedList gets `ll_pop_front`, which removes the first element in place and returns it. For a variable holding a List, the result is `First[v]` and the variable is reset to `Rest[v]`. Any other value gives `PopFirst::normal`.

**Data structures.** The logical sequence is `reverse(front run) ++ back run`, so the first element is the front run's outer slot. When the front run is empty, the back run's `start` advances instead. A queue (push at the back, pop at the front) therefore builds a dead prefix in the back run. When the prefix is at least as large as the live part, the run is rebased: the live slots move down to `[0, n)`.

**Complexity / limits.** Amortised `O(1)` on a LinkedList, because a rebase costs `O(live)` after at least `live` pops. `O(n)` on a List (`Rest` copies). With `Push` it gives a first-in first-out queue.
