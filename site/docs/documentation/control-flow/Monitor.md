# Monitor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Monitor[expr, mon]`**

evaluates expr and returns its value, showing the current value of mon in the interactive REPL's status line while it runs (refreshed about ten times a second; messages from mon are suppressed). Elsewhere it simply evaluates expr. Attributes: HoldAll, Protected.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Monitor[Table[Pause[0.01]; Prime[k], {k, 300}], {k, Prime[k]}] // Length ⠼ Table 140/300 ▕████▋     ▏ 46% · {140, 809} · 1.4s · cpu 0.0s · mem 96 MB (0.6%)
Out[1]= 0.0[{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997, 1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069, 1087, 1091, 1093, 1097, 1103, 1109, 1117, 1123, 1129, 1151, 1153, 1163, 1171, 1181, 1187, 1193, 1201, 1213, 1217, 1223, 1229, 1231, 1237, 1249, 1259, 1277, 1279, 1283, 1289, 1291, 1297, 1301, 1303, 1307, 1319, 1321, 1327, 1361, 1367, 1373, 1381, 1399, 1409, 1423, 1427, 1429, 1433, 1439, 1447, 1451, 1453, 1459, 1471, 1481, 1483, 1487, 1489, 1493, 1499, 1511, 1523, 1531, 1543, 1549, 1553, 1559, 1567, 1571, 1579, 1583, 1597, 1601, 1607, 1609, 1613, 1619, 1621, 1627, 1637, 1657, 1663, 1667, 1669, 1693, 1697, 1699, 1709, 1721, 1723, 1733, 1741, 1747, 1753, 1759, 1777, 1783, 1787, 1789, 1801, 1811, 1823, 1831, 1847, 1861, 1867, 1871, 1873, 1877, 1879, 1889, 1901, 1907, 1913, 1931, 1933, 1949, 1951, 1973, 1979, 1987}]
```

### Applications (6)

The value of the first argument is returned

```mathematica
In[2]:= Monitor[Table[Prime[k], {k, 10}], k]
Out[2]= {2, 3, 5, 7, 11, 13, 17, 19, 23, 29}
```

```mathematica
In[3]:= Monitor[Sum[1/k^2, {k, 1, 1000}], k] // N
Out[3]= 1.64393
```

Here the monitor expression is never evaluated, so nothing prints

```mathematica
In[4]:= k = 99; Monitor[Do[s = k, {k, 3}], Print[k]]; {s, k}
Out[4]= {3, 99}
```

Nesting is allowed; the innermost monitor is shown

```mathematica
In[5]:= Monitor[Monitor[2 + 2, inner], outer]
Out[5]= 4
```

One argument is Monitor::argrx

```mathematica
In[6]:= Check[Monitor[x], "wrong argument count"]
Out[6]= "wrong argument count"
```

```mathematica
In[7]:= Attributes[Monitor]
Out[7]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_monitor` (`HoldAll`) pushes a copy of `mon` onto a small stack (`g_mon`, at most 16 deep), marks the monitor active (`mth_monitor_set_active`), evaluates `expr`, then pops back to the depth it saw on entry and returns the value of `expr` unchanged. The `mon` expression is evaluated only by `mth_monitor_tick`. The interactive status line requests a tick about ten times a second once an evaluation has run for 200 ms, and the main thread services it at a loop step or at the evaluator's periodic check. The tick evaluates the innermost `mon` with messages suppressed, flattens newlines and tabs, and publishes the text to the status line.

**Data structures.** A fixed array of 16 `Expr*` monitor expressions, a depth counter and a re-entrancy guard, both registered with the TimeConstrained unwind so a timeout cannot leave them raised.

**Complexity / limits.** The overhead is one copy of `mon` per call. Where nothing requests a tick (pipe mode, `-file` scripts, an embedding host, or an evaluation shorter than 200 ms), `mon` is never evaluated, so `Monitor[expr, mon]` is just `expr`. A wrong argument count is `Monitor::argrx`. `Monitor` does not lower in `Compile[]`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Do](../../control-flow/Do/), [Table](../../lists-and-iteration/Table/), [Sum](../../calculus/Sum/), [Product](../../calculus/Product/), [Nest](../../functional-programming/Nest/)

- Source: [`src/frontend.c`](https://github.com/stblake/mathilda/blob/main/src/frontend.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_term_menus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_term_menus.c)

## Notes & additional examples

### Notes

- `Monitor[expr, mon]` evaluates `expr` and returns its value. In the interactive REPL, once an evaluation has run for 200 ms, the status line shows the current value of `mon`, refreshed about ten times a second. `mon` is evaluated on the main thread at a loop step or at the evaluator's periodic check, with its messages suppressed.
- In pipe (notebook) mode, `-file` scripts and an embedding host, `mon` is never evaluated, so `Monitor[expr, mon]` is just `expr`. These examples run in pipe mode.
- Attributes: `HoldAll`, `Protected`. `Monitor` does not compile inside `Compile[]`.
- See also: `Echo`, `Print`, `PrintTemporary`, `TimeConstrained`.
