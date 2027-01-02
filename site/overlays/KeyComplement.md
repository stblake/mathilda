### Worked examples

```mathematica
In[1]:= KeyComplement[{<|a -> 1, b -> 2, c -> 3|>, <|b -> 9|>}]  (* keys of the first not in the rest *)
```

```mathematica
In[2]:= KeyComplement[{<|a -> 1, b -> 2, c -> 3, d -> 4|>, <|b -> 0|>, <|d -> 0|>}]  (* Absent from both of the others *)
In[3]:= KeyComplement[{<|a -> 1, b -> 2|>, {b -> 7}}]  (* A list of rules will do *)
In[4]:= KeyComplement[{<|a -> 1, b -> 2|>}]  (* Nothing to remove *)
In[5]:= KeyComplement[{<|a -> 1|>, <|a -> 1, b -> 2|>}]  (* Everything is removed *)
In[6]:= old = <|"host" -> "a", "port" -> 80|>; new = <|"port" -> 81, "user" -> "me"|>;
In[7]:= {KeyComplement[{new, old}], KeyComplement[{old, new}]}  (* Settings that were added and removed *)
In[8]:= KeyDrop[new, Keys[old]] === KeyComplement[{new, old}]
In[9]:= Keys[KeyComplement[{<|1 -> x, 2 -> y, 3 -> z|>, <|2 -> x|>}]] === Complement[{1, 2, 3}, {2}]
```

### Notes

`KeyComplement[{a1, a2, ...}]` returns the entries of the first association `a1`
whose key appears in *none* of the later associations — the set difference of key
sets, carrying `a1`'s values and preserving `a1`'s order. It is the association
counterpart of `Complement`, useful for finding the records present in a baseline
but absent from every comparison set. The argument must be a non-empty list of
associations (or rule lists); the sibling `KeyIntersection` keeps the common keys
instead.
