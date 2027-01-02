---
source: src/numberform.c
---
**Algorithm.** `PaddedForm` has no function; it stays unevaluated and is interpreted by the box builder. `function_box` in `src/boxes.c` calls `number_form`, which reads the digit counts and the options with
`numberform_box_ctx` in `src/numberform.c`. That function is the one used for `NumberForm`; for `PaddedForm` it adds a padding of spaces on the left and zeros on the right if no padding was
given. Every number inside the expression then goes through `number_box`, which formats the digits with `numberform_box_digits` and stores the original number in an
`InterpretationBox`. One extra place is reserved for the sign. The whole is wrapped in a `TagBox` with the form.

**Limits.** Settings that would call a user function while formatting, such as `NumberFormat`, are not applied in boxes. Counts above 1000000 are refused. The text printer does not
format `PaddedForm`.

**Attributes.** `NHoldRest`, so `N` does not change the digit counts, and `Protected`.
