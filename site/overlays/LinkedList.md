### Worked examples

```mathematica
In[1]:= ll = LinkedList[{1, 2, 3}]  (* a mutable list; it prints its length only *)
```

```mathematica
In[1]:= Push[ll, 4]; Normal[ll]  (* appending with Push works in place; Normal gives the elements as a List *)
```

```mathematica
In[1]:= ll2 = ll; Push[ll2, 99]; Normal[ll]  (* assignment shares the list: both names see the change *)
```

```mathematica
In[1]:= cp = LinkedList[ll]; Push[cp, 0]; {Normal[ll], Normal[cp]}  (* copying with LinkedList[ll] gives an independent list *)
```

```mathematica
In[1]:= ll[[2]] = 7; {ll[[2]], Length[ll]}  (* reading and assigning a part are O(1) *)
```

```mathematica
In[1]:= PrependTo[ll, 0]; Normal[ll]  (* prepending is O(1) too *)
```

```mathematica
In[1]:= {Total[ll], Head[ll + 1], Head[Map[#^2 &, ll]]}  (* reductions answer as for a List; list-valued heads return a LinkedList *)
```

```mathematica
In[1]:= Table[i^2, {i, LinkedList[{1, 2, 3}]}]  (* a LinkedList can be an iterator range *)
```

```mathematica
In[1]:= ListQ[ll]  (* it is not a List *)
```

### Notes

- A mutable sequence with reference semantics. Assignment and argument passing share one list, and `AppendTo`, `PrependTo`, `Push`, `Pop`, `PopFirst` and Part assignment change it in place. `LinkedList[ll]` gives an independent copy.
- Part access, Part assignment, and adding or removing at either end are `O(1)`. Inserting in the middle is `O(n)`, as for a List.
- Other functions treat it as the List of its elements without converting it. List-valued heads (`Map`, `Reverse`, arithmetic) return a new LinkedList. Reductions (`Total`, `Mean`) give the same answer as for the List.
- `ListQ[ll]` is `False`, and `Normal[ll]` gives the elements as a List. A non-list argument gives `LinkedList::list`. Attributes: `Protected`.
