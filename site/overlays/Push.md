### Worked examples

```mathematica
In[1]:= st = LinkedList[]; Push[st, 1]; Push[st, 2]; Normal[st]  (* appends to the end of a linked list, in place *)
```

```mathematica
In[1]:= Head[Push[st, 3]]  (* returns the list itself *)
```

```mathematica
In[1]:= q = LinkedList[]; Do[Push[q, i], {i, 5}]; Table[PopFirst[q], {3}]  (* with PopFirst, a first-in first-out queue *)
```

```mathematica
In[1]:= s2 = LinkedList[]; Do[Push[s2, i], {i, 5}]; Table[Pop[s2], {3}]  (* with Pop, a last-in first-out stack *)
```

```mathematica
In[1]:= v = {1, 2, 3}; Push[v, 4]; v  (* a variable holding a List behaves like AppendTo *)
```

```mathematica
In[1]:= x = LinkedList[]; Push[x, x]  (* storing a list into itself is refused *)
```

```mathematica
In[1]:= Attributes[Push]  (* it holds its first argument, so the target is changed in place *)
```

### Notes

- `Push[ll, e]` appends `e` to a LinkedList in place in `O(1)` and returns the list. For a variable holding a List, it acts as `AppendTo` (`O(n)`).
- Attributes: `HoldFirst`, `Protected`. A symbol with no value gives `Push::rvalue`, and a non-list value gives `Push::normal`.
- Storing a linked list into itself, directly or through other lists, gives `Push::llcyc` and is refused.
- See also: `Pop`, `PopFirst`, `AppendTo`.
