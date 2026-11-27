# Pop

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Pop[ll]`**

Removes the last element of the linked list ll in place, in O(1), and returns it. Pop\[s\] for a variable s holding a List removes its last element and resets s (O(n)). An empty list gives Pop::empty and the call stays unevaluated.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Removes and returns the last element

```mathematica
In[1]:= st = LinkedList[{1, 2, 3}]; Pop[st]
Out[1]= 3
```

The list has shrunk in place

```mathematica
In[2]:= Normal[st]
Out[2]= {1, 2}
```

Last in, first out

```mathematica
In[3]:= s2 = LinkedList[]; Do[Push[s2, i], {i, 5}]; Table[Pop[s2], {5}]
Out[3]= {5, 4, 3, 2, 1}
```

A variable holding a List is reset to Most of it

```mathematica
In[4]:= w = {1, 2, 3}; {Pop[w], w}
Out[4]= {3, {1, 2}}
```

Popping an empty list stays unevaluated

```mathematica
In[5]:= e = LinkedList[]; Pop[e]
Out[5]= Pop[e]
```

A symbol with no value stays unevaluated

```mathematica
In[6]:= Pop[undefinedSymbol]
Out[6]= Pop[undefinedSymbol]
```

## Implementation notes

**Algorithm.** `builtin_pop` calls `pop_impl(res, false)`. The head is `HoldFirst`, and `stack_target_value` evaluates the target (`Pop::rvalue` for a symbol with no value). An empty LinkedList or List gives `Pop::empty` and stays unevaluated. A LinkedList gets `ll_pop_back`, which removes the last slot in place and returns its element. A typed slot is boxed back into an `Integer`, `Real` or `Complex`. For a variable holding a List, the result is `Last[v]` and the variable is reset to `Most[v]` with `Set`. Any other value gives `Pop::normal`.

**Data structures.** A pop decrements the back run's `end`. Once the back run is empty it takes from the inner end of the front run. Chunks wholly past the end, beyond one spare, are freed as the run shrinks.

**Complexity / limits.** `O(1)` on a LinkedList and `O(n)` on a List (`Most` copies). Pushing with `Push` and removing with `Pop` gives last-in first-out order.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [PopFirst](../../data-structures/PopFirst/), [Push](../../data-structures/Push/)

- Source: [`src/linkedlist.c`](https://github.com/stblake/mathilda/blob/main/src/linkedlist.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_compile_handles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_handles.c)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)

## Notes & additional examples

### Notes

- `Pop[ll]` removes and returns the last element of a LinkedList in place, in `O(1)`. With `Push`, it gives a last-in first-out stack.
- For a variable holding a List, it returns `Last` of the List and resets the variable to `Most` of it (`O(n)`).
- An empty list gives `Pop::empty`, and a symbol with no value gives `Pop::rvalue`. Both leave the call unevaluated. Attributes: `HoldFirst`, `Protected`.
