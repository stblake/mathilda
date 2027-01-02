---
source: src/pack.c
---
**Algorithm.** `builtin_topackedarray` handles the two-argument form with the type `Integer`, `Real` or `Complex`, which selects `"int64"`, `"float64"` or `"complex64"`, and passes every other call to `builtin_tondarray`, the function behind `ToNDArray`. That function reads the `DataType` option (`pack_take_dtype`) and calls `pack_force_coerce`, which runs `pack_build` without a minimum size. `pack_sniff` walks the nested list once to check that it is rectangular and that every element is a machine number or a truth value, and to find the common element type; a second pass writes the values into the buffer.

**Data structures.** The result is an `EXPR_NDARRAY` node marked to present itself as a `List`, with its dimensions and one row-major buffer. Functions that know about buffers use it directly; for all others the evaluator converts it back to an ordinary list first.

**Complexity / limits.** Time and memory proportional to the number of elements. A list that is empty, ragged, symbolic, or outside the machine range is returned unchanged, as is a list of reals when integers are requested.
