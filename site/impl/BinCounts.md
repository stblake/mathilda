---
source: src/stats/means_extra.c
---
**Algorithm.** `builtin_bincounts` parses one specification per coordinate with `bc_parse_dim`, makes a flat array of counters and passes over the data once. `bc_bin` finds the bin of a value. Explicit edges are searched by bisection. Uniform bins are computed by division: in 64-bit integers when the data and the bins are exact, through `Floor` in exact arithmetic if that would overflow, and in `double` for machine data. In the last case the bin found is compared with the computed edges, so a value equal to an edge goes into the bin that this edge opens.

With a width alone, `bc_range` finds the smallest and largest value, and the bins run from `dx (Ceiling[min/dx] - 1)` to `dx (Floor[max/dx] + 1)`.

**Data structures.** One `BcDim` record per coordinate and an `int64_t` counter for each cell. Packed data is read from its buffer without making a list.

**Complexity / limits.** Time is linear in the number of points, with a factor `log m` for `m` explicit edges. At most 10^8 cells are allowed. Explicit edges and arbitrary-precision data are compared in machine precision. Messages: `BinCounts::bins`, `BinCounts::step`, `BinCounts::dims`. `Protected`.
