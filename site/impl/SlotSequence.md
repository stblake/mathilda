---
source: src/purefunc.c
---
**What it is.** `SlotSequence[n]` is a placeholder. `##` is read as `SlotSequence[1]` and `##n` as `SlotSequence[n]`. On its own it stays unevaluated.

**What reads it.** `apply_pure_function` in `purefunc.c` calls `substitute_slots` on the body when a pure function is applied. The worker `slots_rec` replaces `SlotSequence[n]` by `Sequence[...]` with copies of the arguments from the n-th to the last. The evaluator then splices this sequence into the surrounding call, as it does for every `Sequence`. For n one larger than the number of arguments the sequence is empty and disappears.

The worker does not enter a nested `Function` that uses slots, and it does enter one with named parameters, just as for `Slot`.

**Limits.** A head with the attribute `SequenceHold` keeps the `Sequence` as a visible argument. Attributes: `NHoldAll`, `Protected`.
