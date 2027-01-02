# SplitBy

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SplitBy[list, f]`**

splits list into runs of consecutive elements that give the same value of f\[element\]. Only adjacent elements are grouped (unlike GatherBy, which collects equal keys from anywhere in the list).

**`SplitBy[list, {f1, f2, ...}]`**

splits by f1, then splits each resulting run by f2, and so on, nesting one level deeper per function.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Runs of equal parity, adjacency only

```mathematica
In[1]:= SplitBy[{1, 3, 5, 2, 4, 7}, EvenQ]
Out[1]= {{1, 3, 5}, {2, 4}, {7}}
```

A new run starts each time the key changes

```mathematica
In[2]:= SplitBy[{1, 2, 4, 3, 5}, EvenQ]
Out[2]= {{1}, {2, 4}, {3, 5}}
```

Runs with the same integer part

```mathematica
In[3]:= SplitBy[{1.2, 1.7, 2.1, 2.9, 3.5}, Floor]
Out[3]= {{1.2, 1.7}, {2.1, 2.9}, {3.5}}
```

Two functions: split by the first, then split each run by the second

```mathematica
In[4]:= SplitBy[{1, 2, 3, 4, 5, 6}, {# > 3 &, OddQ}]
Out[4]= {{{1}, {2}, {3}}, {{4}, {5}, {6}}}
```

Separating letters from digits

```mathematica
In[5]:= StringJoin /@ SplitBy[Characters["ab12cd3"], DigitQ]
Out[5]= {"ab", "12", "cd", "3"}
```

Run-length encoding

```mathematica
In[6]:= {First[#], Length[#]} & /@ SplitBy[{a, a, b, a, a, a}, Identity]
Out[6]= {{a, 2}, {b, 1}, {a, 3}}
```

GatherBy collects equal keys from the whole list

```mathematica
In[7]:= GatherBy[{1, 3, 5, 2, 4, 7}, EvenQ]
Out[7]= {{1, 3, 5, 7}, {2, 4}}
```

The head of the expression is used for the runs too

```mathematica
In[8]:= SplitBy[h[1, 3, 2], OddQ]
Out[8]= h[h[1, 3], h[2]]
```

## Algorithm

SplitBy[list, f] — split a list into runs of *consecutive* elements that share the same value of f[element].

This is the key-function counterpart of Split (src/list/split.c): Split compares adjacent elements directly (or via a two-argument test), whereas SplitBy compares the evaluated keys f[e]. Only adjacent elements are ever grouped, which is what distinguishes SplitBy from GatherBy (src/assoc.c) — GatherBy collects *all* elements sharing a key, no matter where they sit.

```text
  SplitBy[{1, 3, 2, 4, 5}, EvenQ]     -> {{1, 3}, {2, 4}, {5}}
  SplitBy[{1, 2, 3, 4, 5, 6}, EvenQ]  -> {{1}, {2}, {3}, {4}, {5}, {6}}
  SplitBy[{1, 1, 2, 2, 3}, Identity]  -> {{1, 1}, {2, 2}, {3}}
```

The list form SplitBy[list, {f1, f2, ...}] splits by f1, then splits each resulting run by f2, and so on, nesting one level deeper per function:

```text
  SplitBy[{1, 3, 2, 4}, {EvenQ}]      -> {{1, 3}, {2, 4}}
```

Cost: f is evaluated exactly once per element per level, i.e. O(n) calls per function in the key spec, plus O(n) structural copying. Keys are compared with SameQ (expr_sameq: structural identity, machine reals within Internal`$SameQTolerance), so 0.1 + 0.2 and 0.3 are one key, and two adjacent elements whose keys stay unevaluated but identical still group together. Only one key is held live at a time (the previous element's), so peak overhead beyond the result itself is a single key plus the per-level run vector.

## Implementation notes

**Algorithm.** `SplitBy[list, f]` (`src/list/splitby.c`) walks `list` once, evaluating the
key `f[element]` for each element and starting a new run whenever the key differs from the
previous element's key. Only **adjacent** elements are ever grouped — this is the difference
from `GatherBy`, which collects equal keys from anywhere in the list, and from `Split`, which
compares adjacent elements (or a two-argument test) directly rather than through an evaluated
key. `SplitBy[list, {f1, f2, ...}]` splits by `f1`, then recursively splits each resulting
run by `f2`, nesting one level deeper per function.

**Data structures.** Ordinary `Expr` trees. The walk keeps the current run as a growing
`Expr**` vector and the previous key for the adjacency comparison; each completed run is
copied out under a fresh copy of the list's head (`splitby_make_run`). Keys are compared
structurally, so two adjacent elements whose keys evaluate to the same unevaluated form still
group together. The list's own head is preserved on the outer result and on each run.

**Complexity / limits.** `O(n)` key evaluations and comparisons for a single function; the
`{f1, ..., fk}` form multiplies by the nesting depth. `SplitBy` preserves element order
within every run (it never sorts), so the runs read left-to-right exactly as the input does.

**Attributes:** `Protected`.

## References

- Source: [`src/list/splitby.c`](https://github.com/stblake/mathilda/blob/main/src/list/splitby.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)
- Tests: [`tests/test_list.c`](https://github.com/stblake/mathilda/blob/main/tests/test_list.c)

## Notes & additional examples

### Notes

`SplitBy[list, f]` splits `list` into runs of consecutive elements that share the same value
of `f[element]`. Only **adjacent** elements are grouped: in the first example the leading
odds `{1, 3, 5}` form one run, the evens `{2, 4}` the next, and the trailing odd `7` its own
run — unlike `GatherBy`, which would collect all the odds together regardless of position.

It differs from `Split` in comparing the evaluated keys `f[e]` rather than the elements
themselves. `SplitBy[list, {f1, f2, ...}]` splits by `f1`, then splits each run by `f2`, and
so on, nesting one level deeper per function. Element order is preserved within every run.
