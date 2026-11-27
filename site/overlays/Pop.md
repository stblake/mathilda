### Worked examples

```mathematica
In[1]:= st = LinkedList[{1, 2, 3}]; Pop[st]  (* removes and returns the last element *)
```

```mathematica
In[1]:= Normal[st]  (* the list has shrunk in place *)
```

```mathematica
In[1]:= s2 = LinkedList[]; Do[Push[s2, i], {i, 5}]; Table[Pop[s2], {5}]  (* last in, first out *)
```

```mathematica
In[1]:= w = {1, 2, 3}; {Pop[w], w}  (* a variable holding a List is reset to Most of it *)
```

```mathematica
In[1]:= e = LinkedList[]; Pop[e]  (* popping an empty list stays unevaluated *)
```

```mathematica
In[1]:= Pop[undefinedSymbol]  (* a symbol with no value stays unevaluated *)
```

### Notes

- `Pop[ll]` removes and returns the last element of a LinkedList in place, in `O(1)`. With `Push`, it gives a last-in first-out stack.
- For a variable holding a List, it returns `Last` of the List and resets the variable to `Most` of it (`O(n)`).
- An empty list gives `Pop::empty`, and a symbol with no value gives `Pop::rvalue`. Both leave the call unevaluated. Attributes: `HoldFirst`, `Protected`.
