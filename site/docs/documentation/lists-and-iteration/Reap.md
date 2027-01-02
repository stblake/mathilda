# Reap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Reap[expr]`**

Evaluates expr and returns {value, {sown...}}, collecting every expression sown by Sow during the evaluation. Reap\[expr, patt\] reaps only tags matching patt; Reap\[expr, {p1, ...}\] makes one sublist per pattern; Reap\[expr, patt, f\] returns f\[tag, {e...}\] per tag.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

{final value, {sown values in order}}

```mathematica
In[1]:= Reap[Sow[1]; Sow[2]; 99]
Out[1]= {99, {{1, 2}}}
```

Do iterates faithfully, so Sow fires each step

```mathematica
In[2]:= Reap[Do[Sow[i^2], {i, 4}]]
Out[2]= {Null, {{1, 4, 9, 16}}}
```

Grouped by tag, in first-seen order

```mathematica
In[3]:= Reap[Sow[1, x]; Sow[2, y]; Sow[3, x], _]
Out[3]= {3, {{1, 3}, {2}}}
```

Nothing sown -> an empty collection

```mathematica
In[4]:= Reap[42]
Out[4]= {42, {}}
```

The third argument is applied to each tag and its list of values

```mathematica
In[5]:= Reap[Sow[1, x]; Sow[2, y]; Sow[3, x], _, f]
Out[5]= {3, {f[x, {1, 3}], f[y, {2}]}}
```

Sums of the numbers 1 to 10 by remainder modulo 3

```mathematica
In[6]:= Reap[Do[Sow[i, Mod[i, 3]], {i, 10}], _, #1 -> Total[#2] &][[2]]
Out[6]= {1 -> 22, 2 -> 15, 0 -> 18}
```

A list of patterns gives one result for each pattern

```mathematica
In[7]:= Reap[Sow[1, x]; Sow[2, y], {x, y}]
Out[7]= {2, {{{1}}, {{2}}}}
```

The inner Reap collects its own values

```mathematica
In[8]:= Reap[Sow[1]; Reap[Sow[2]]; Sow[3]]
Out[8]= {3, {{1, 3}}}
```

Recording the steps of the 3n+1 iteration from 6

```mathematica
In[9]:= Reap[NestWhile[If[EvenQ[#], Sow[#/2], Sow[3 # + 1]] &, 6, # > 1 &]][[2, 1]]
Out[9]= {3, 10, 5, 16, 8, 4, 2, 1}
```

## Algorithm

sowreap.c — Sow / Reap: dynamic-scope accumulation of intermediate results.

Mathematica semantics --------------------- Reap[expr] evaluates expr and returns {value, second}, where every value passed to Sow during that evaluation is collected. Sow[e] returns e and (as a side effect) records e in the nearest enclosing Reap that matches its tag. Because a single Reap may capture many Sows, this needs genuine dynamic state — a stack of active Reap "frames" — unlike Catch/Throw, whose first-throw-wins semantics let it work statelessly via an in-band sentinel.

Tags and patterns -----------------

```text
  Sow[e]                 -> tag None
  Sow[e, tag]            -> single tag
  Sow[e, {t1, t2, ...}]  -> one record per element (repeats allowed, so the
                            same value can appear several times)
```

A sown (tag, value) is routed to the innermost frame at least one of whose patterns matches tag; within that frame it is appended to every matching pattern-slot, grouped by structurally-identical tag in first-encounter order.

```text
Reap[expr]            == Reap[expr, _]      (single pattern _)
Reap[expr, patt]      single pattern; `second` is a flat list of entries
Reap[expr, {p1..pk}]  `second` has one slot per pattern (nesting one deeper)
Reap[expr, patt, f]   each entry is f[tag, {values}] instead of {values}
```

Data structures --------------- Per the design, values and tag-groups are singly linked lists of Expr, which give O(1) ordered append and preserve Sow order exactly. Each Reap frame lives on builtin_reap's C stack and is pushed onto a file-global array of frame pointers, so push/pop is a pointer write and the frame struct itself needs no heap allocation. The system is single-threaded. Every return path of builtin_reap pops its frame, keeping the stack strictly balanced (LIFO). The one exception is a TimeConstrained timeout, which siglongjmps past builtin_reap's pop: the depth is therefore a registered unwind counter, so the jump puts it back and the dead frames above it are never read (a linked list head would have been left pointing into the abandoned C stack, and the next Sow walked it).

## Implementation notes

**Algorithm.** `Reap[expr]` evaluates `expr` and returns `{value, {sown...}}`, collecting
every expression `Sow` deposits during that evaluation. `builtin_reap` (`src/sowreap.c`,
registered inline in `core_init`) mirrors `Catch`'s shell: it is `HoldFirst`, so it pushes a
fresh `ReapFrame` onto the file-global stack `g_reap_stack`, calls `evaluate` on the held body
(the body is *borrowed*, not copied), pops the frame, and then — if the result is an
in-flight `Throw` (`eval_is_inflight_throw`) — frees the collectors and propagates. `Sow`
routes each sown value to the innermost frame whose tag patterns match, grouping values by
`expr_eq` on the tag. `Reap[expr, patt]` reaps only matching tags; `Reap[expr, {p1, ...}]`
makes one sublist per pattern; `Reap[expr, patt, f]` returns `f[tag, {e...}]` per tag group.

**Data structures.** Each `ReapFrame` lives on `builtin_reap`'s own C stack; the file-global
array `g_reap_stack` holds pointers to the active frames, innermost last. Per-tag values
and the tag groups are singly linked lists of `Expr`, giving `O(1)` ordered append that
preserves exact `Sow` order. The output list is assembled by *moving* the value pointers out
of those lists (nulling each node) and then freeing the frame — no deep copy.

**Complexity / limits.** `O(n)` in the number of sown values, plus a linear search through
the tags seen so far for each `Sow`. Attributes: `HoldFirst`, `Protected`. Values are
collected only while `expr` is being evaluated, and a `Throw` that leaves the `Reap`
discards them.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/sowreap.c`](https://github.com/stblake/mathilda/blob/main/src/sowreap.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)

## Notes & additional examples

### Notes

`Reap[expr]` evaluates `expr` and returns `{value, {sown...}}`, where the second part
holds one list of values for each tag, in the order the tags were first used. Values
appear in the order in which they were sown.

- `Reap[expr, patt]` collects only values whose tag matches `patt`; the others go on to an enclosing `Reap`. `Sow[e]` without a tag uses the tag `None`.
- `Reap[expr, {p1, p2, ...}]` gives one collection for each pattern.
- `Reap[expr, patt, f]` gives `f[tag, {e1, ...}]` for each tag.
- When nothing was sown the result is `{value, {}}`, so `[[2, 1]]` fails; test for `{}` first when that can happen.
- Collecting with `Sow` takes time proportional to the number of values, unlike repeated `AppendTo`.
