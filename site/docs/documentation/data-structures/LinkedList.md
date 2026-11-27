# LinkedList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LinkedList[]`**

Creates an empty mutable linked list. LinkedList\[list\] creates one holding the elements of list (a List, packed array or NDArray); LinkedList\[ll\] returns an independent shallow copy of the linked list ll. Assignment and argument passing share the same list rather than copying it: AppendTo, PrependTo, Push, Pop, PopFirst and Part assignment change it in place. Every other function treats it as the List of its elements, working on the chunks directly (never converting it to a List): one that gives a List for a List (Take, Reverse, Map, Select, Sort, Partition, Sin\[ll\], ll + 1, ...) gives a new LinkedList, one that gives a number or record (Total, Mean, Position, Tally) gives the same as for the List; {i, ll} iterates in Table, Do, Sum and Product. ListQ\[ll\] is False. Normal\[ll\] gives the elements as a List. Prints as LinkedList\[\<n\>\]. It is not a cons list: the elements are stored in chunks whose sizes double, reached through a fixed table, so ll\[\[i\]\] and ll\[\[i\]\] = v are O(1), like an array, and appending, prepending and popping at either end are O(1) without ever moving the existing elements. Inserting or deleting in the middle copies the list (O(n)), as for a List. A list of machine integers, reals or complex numbers of one kind is stored unboxed, and numeric heads run the packed-array kernels on it.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A mutable list; it prints its length only

```mathematica
In[1]:= ll = LinkedList[{1, 2, 3}]
Out[1]= LinkedList[<3>]
```

Appending with Push works in place; Normal gives the elements as a List

```mathematica
In[2]:= Push[ll, 4]; Normal[ll]
Out[2]= {1, 2, 3, 4}
```

Assignment shares the list: both names see the change

```mathematica
In[3]:= ll2 = ll; Push[ll2, 99]; Normal[ll]
Out[3]= {1, 2, 3, 4, 99}
```

Copying with LinkedList[ll] gives an independent list

```mathematica
In[4]:= cp = LinkedList[ll]; Push[cp, 0]; {Normal[ll], Normal[cp]}
Out[4]= {{1, 2, 3, 4, 99}, {1, 2, 3, 4, 99, 0}}
```

Reading and assigning a part are O(1)

```mathematica
In[5]:= ll[[2]] = 7; {ll[[2]], Length[ll]}
Out[5]= {7, 5}
```

Prepending is O(1) too

```mathematica
In[6]:= PrependTo[ll, 0]; Normal[ll]
Out[6]= {0, 1, 7, 3, 4, 99}
```

Reductions answer as for a List; list-valued heads return a LinkedList

```mathematica
In[7]:= {Total[ll], Head[ll + 1], Head[Map[#^2 &, ll]]}
Out[7]= {114, LinkedList, LinkedList}
```

A LinkedList can be an iterator range

```mathematica
In[8]:= Table[i^2, {i, LinkedList[{1, 2, 3}]}]
Out[8]= {1, 4, 9}
```

It is not a List

```mathematica
In[9]:= ListQ[ll]
Out[9]= False
```

## Implementation notes

**Algorithm.** `builtin_linkedlist` has three forms. `LinkedList[]` gives `ll_new()`. `LinkedList[ll]` gives an independent shallow copy (`ll_copy`). `LinkedList[list]` (a List, packed List or `NDArray`) appends the elements with `ll_append_elements`. Any other argument gives `LinkedList::list`. The result is an `EXPR_LINKEDLIST` atom wrapping a reference-counted payload, so assignment and argument passing share one list. `AppendTo`, `PrependTo`, `Push`, `Pop`, `PopFirst` and Part assignment change it in place. Every other head reaches it through the `ROW_LINKEDLIST` row of the data-structure registry in `ds_ops.c`. Those heads read elements per slot (`ll_get`, `ll_seq_view` over an `ll_copy` snapshot) or gather raw machine buffers for numeric kernels (`ll_gather`). A head that gives a List for a List builds a new LinkedList directly (`ll_push_back_from`, `ll_append_range`). Only `Normal` builds a List, and `Internal`LinkedListConversionCount[]` counts every such conversion so that the surface audit can assert it.

**Data structures.** A deque of two runs. The front run grows on prepend, the back run grows on append, and the logical order is `reverse(front) ++ back`. Each run is a chain of chunks with doubling capacity: chunk `k` holds `LL_B << k` slots, with `LL_B = 8`. A directory finds slot `j` with one count-leading-zeros (`__builtin_clzll`), so there is no pointer chasing and elements never move when the list grows. While every element is a machine number of one kind, slots hold raw `int64_t`, `double` or `(re, im)` pairs (`LL_I64`, `LL_REAL`, `LL_CPLX`). The first element that does not fit converts the list to `LL_BOXED` once. A queue that pops at the front rebases its live slots when the dead prefix is at least as large as the live part, which keeps memory `O(live)`. `ll_would_cycle` rejects storing a list into itself (`::llcyc`) using an epoch-stamped iterative walk.

**Complexity / limits.** `ll[[i]]`, `ll[[i]] = v`, and append, prepend or pop at either end are `O(1)` (amortised for the rebase). Inserting or deleting in the middle is `O(n)`, as for a List. `ListQ[ll]` is `False`. It prints as `LinkedList[<n>]`.

**Attributes:** `Protected`.

## References

**See also:** [Insert](../../data-structures/Insert/), [Delete](../../data-structures/Delete/), [NDArray](../../linear-algebra/NDArray/), [SameQ](../../comparisons/SameQ/), [Total](../../arithmetic/Total/), [Plus](../../arithmetic/Plus/), [Part](../../data-structures/Part/), [MemberQ](../../expression-information/MemberQ/)

- Source: [`src/linkedlist.c`](https://github.com/stblake/mathilda/blob/main/src/linkedlist.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_compile_handles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_handles.c)
- Tests: [`tests/test_ds_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ds_ops.c)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)

## Notes & additional examples

### Notes

- A mutable sequence with reference semantics. Assignment and argument passing share one list, and `AppendTo`, `PrependTo`, `Push`, `Pop`, `PopFirst` and Part assignment change it in place. `LinkedList[ll]` gives an independent copy.
- Part access, Part assignment, and adding or removing at either end are `O(1)`. Inserting in the middle is `O(n)`, as for a List.
- Other functions treat it as the List of its elements without converting it. List-valued heads (`Map`, `Reverse`, arithmetic) return a new LinkedList. Reductions (`Total`, `Mean`) give the same answer as for the List.
- `ListQ[ll]` is `False`, and `Normal[ll]` gives the elements as a List. A non-list argument gives `LinkedList::list`. Attributes: `Protected`.
