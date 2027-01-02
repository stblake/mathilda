# Push

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Push[ll, e]`**

Appends e to the end of the linked list ll in place, in O(1), and returns ll. Push\[s, e\] for a variable s holding a List appends e and resets s (as AppendTo, O(n)). With Pop, a last-in first-out stack; with PopFirst, a first-in first-out queue. Storing a linked list into itself, directly or through other lists, gives Push::llcyc.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Appends to the end of a linked list, in place

```mathematica
In[1]:= st = LinkedList[]; Push[st, 1]; Push[st, 2]; Normal[st]
Out[1]= {1, 2}
```

Returns the list itself

```mathematica
In[2]:= Head[Push[st, 3]]
Out[2]= LinkedList
```

With PopFirst, a first-in first-out queue

```mathematica
In[3]:= q = LinkedList[]; Do[Push[q, i], {i, 5}]; Table[PopFirst[q], {3}]
Out[3]= {1, 2, 3}
```

With Pop, a last-in first-out stack

```mathematica
In[4]:= s2 = LinkedList[]; Do[Push[s2, i], {i, 5}]; Table[Pop[s2], {3}]
Out[4]= {5, 4, 3}
```

A variable holding a List behaves like AppendTo

```mathematica
In[5]:= v = {1, 2, 3}; Push[v, 4]; v
Out[5]= {1, 2, 3, 4}
```

Storing a list into itself is refused

```mathematica
In[6]:= x = LinkedList[]; Push[x, x]
Out[6]= Push[x, LinkedList[<0>]]
```

It holds its first argument, so the target is changed in place

```mathematica
In[7]:= Attributes[Push]
Out[7]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `builtin_push` (attributes `HoldFirst`, `Protected`) takes exactly two arguments (`builtin_arg_error`). `stack_target_value` resolves the held first argument. A symbol with no value gives `Push::rvalue`. Anything else is evaluated. If the value is a LinkedList, `ll_would_cycle` first checks that storing `e` would not make the list contain itself (`Push::llcyc`). Then `ll_push_back` appends a copy of `e` in place, and the call returns the list. If the value is a plain or packed List (`stack_plain_list`), the call is rewritten as `AppendTo[target, e]`, which rebinds the variable. Any other value gives `Push::normal`.

**Data structures.** The LinkedList back run: one slot write into the last chunk, or a new chunk of twice the capacity when it is full. A typed list stays typed while `e` is a machine number of the same kind. Otherwise the list is converted to boxed slots once.

**Complexity / limits.** `O(1)` on a LinkedList. `O(n)` on a List, since `AppendTo` copies. With `Pop` it gives a last-in first-out stack, and with `PopFirst` a first-in first-out queue.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [AppendTo](../../structural-manipulation/AppendTo/), [Pop](../../data-structures/Pop/), [PopFirst](../../data-structures/PopFirst/)

- Source: [`src/linkedlist.c`](https://github.com/stblake/mathilda/blob/main/src/linkedlist.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

- `Push[ll, e]` appends `e` to a LinkedList in place in `O(1)` and returns the list. For a variable holding a List, it acts as `AppendTo` (`O(n)`).
- Attributes: `HoldFirst`, `Protected`. A symbol with no value gives `Push::rvalue`, and a non-list value gives `Push::normal`.
- Storing a linked list into itself, directly or through other lists, gives `Push::llcyc` and is refused.
- See also: `Pop`, `PopFirst`, `AppendTo`.
