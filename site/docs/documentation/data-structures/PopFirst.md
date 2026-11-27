# PopFirst

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PopFirst[ll]`**

Removes the first element of the linked list ll in place, in O(1), and returns it; Push with PopFirst gives a first-in first-out queue. PopFirst\[s\] for a variable s holding a List removes its first element and resets s (O(n)). An empty list gives PopFirst::empty and the call stays unevaluated.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Removes and returns the first element

```mathematica
In[1]:= q = LinkedList[{1, 2, 3}]; PopFirst[q]
Out[1]= 1
```

The list has shrunk in place

```mathematica
In[2]:= Normal[q]
Out[2]= {2, 3}
```

First in, first out

```mathematica
In[3]:= q2 = LinkedList[]; Do[Push[q2, i], {i, 5}]; Table[PopFirst[q2], {5}]
Out[3]= {1, 2, 3, 4, 5}
```

A variable holding a List is reset to Rest of it

```mathematica
In[4]:= u = {1, 2, 3}; {PopFirst[u], u}
Out[4]= {1, {2, 3}}
```

Each pop is amortized O(1)

```mathematica
In[5]:= big = LinkedList[Range[10^5]]; Do[PopFirst[big], {10^5 - 1}]; Normal[big]
Out[5]= {100000}
```

An empty list stays unevaluated

```mathematica
In[6]:= e = LinkedList[]; PopFirst[e]
Out[6]= PopFirst[e]
```

## Implementation notes

**Algorithm.** `builtin_popfirst` calls `pop_impl(res, true)`, the routine shared with `Pop`. The target is held and then evaluated (`PopFirst::rvalue` for a symbol with no value). An empty list gives `PopFirst::empty`. A LinkedList gets `ll_pop_front`, which removes the first element in place and returns it. For a variable holding a List, the result is `First[v]` and the variable is reset to `Rest[v]`. Any other value gives `PopFirst::normal`.

**Data structures.** The logical sequence is `reverse(front run) ++ back run`, so the first element is the front run's outer slot. When the front run is empty, the back run's `start` advances instead. A queue (push at the back, pop at the front) therefore builds a dead prefix in the back run. When the prefix is at least as large as the live part, the run is rebased: the live slots move down to `[0, n)`.

**Complexity / limits.** Amortised `O(1)` on a LinkedList, because a rebase costs `O(live)` after at least `live` pops. `O(n)` on a List (`Rest` copies). With `Push` it gives a first-in first-out queue.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [Pop](../../data-structures/Pop/), [Push](../../data-structures/Push/)

- Source: [`src/linkedlist.c`](https://github.com/stblake/mathilda/blob/main/src/linkedlist.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

- `PopFirst[ll]` removes and returns the first element of a LinkedList in place, in amortized `O(1)`. With `Push`, it gives a first-in first-out queue.
- For a variable holding a List, it returns `First` of the List and resets the variable to `Rest` of it (`O(n)`).
- An empty list gives `PopFirst::empty` and the call stays unevaluated. Attributes: `HoldFirst`, `Protected`.
