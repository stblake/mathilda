### Worked examples

```mathematica
In[1]:= q = LinkedList[{1, 2, 3}]; PopFirst[q]  (* removes and returns the first element *)
```

```mathematica
In[1]:= Normal[q]  (* the list has shrunk in place *)
```

```mathematica
In[1]:= q2 = LinkedList[]; Do[Push[q2, i], {i, 5}]; Table[PopFirst[q2], {5}]  (* first in, first out *)
```

```mathematica
In[1]:= u = {1, 2, 3}; {PopFirst[u], u}  (* a variable holding a List is reset to Rest of it *)
```

```mathematica
In[1]:= big = LinkedList[Range[10^5]]; Do[PopFirst[big], {10^5 - 1}]; Normal[big]  (* each pop is amortized O(1) *)
```

```mathematica
In[1]:= e = LinkedList[]; PopFirst[e]  (* an empty list stays unevaluated *)
```

### Notes

- `PopFirst[ll]` removes and returns the first element of a LinkedList in place, in amortized `O(1)`. With `Push`, it gives a first-in first-out queue.
- For a variable holding a List, it returns `First` of the List and resets the variable to `Rest` of it (`O(n)`).
- An empty list gives `PopFirst::empty` and the call stays unevaluated. Attributes: `HoldFirst`, `Protected`.
