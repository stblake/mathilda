### Worked examples

```mathematica
In[1]:= KeyIntersection[{<|a -> 1, b -> 2, c -> 3|>, <|b -> 20, c -> 30, d -> 40|>}]
```

```mathematica
In[2]:= KeyIntersection[{<|a -> 1, b -> 2|>, <|b -> 3|>, <|b -> 4, c -> 5|>}]  (* Three associations *)
In[3]:= KeyIntersection[{<|a -> 1, b -> 2|>, <|b -> 3, a -> 4|>}]  (* All in the key order of the first *)
In[4]:= KeyIntersection[{{a -> 1, b -> 2}, <|b -> 3|>}]  (* A list of rules will do *)
In[5]:= KeyIntersection[{<|a -> 1|>, <|b -> 2|>}]  (* No common key *)
In[6]:= before = <|"ann" -> 50, "bob" -> 62, "cy" -> 71|>; after = <|"bob" -> 66, "cy" -> 70, "di" -> 58|>;
In[7]:= Merge[KeyIntersection[{before, after}], Apply[Subtract[#2, #1] &]]  (* The change for those present both times *)
In[8]:= Keys[First[KeyIntersection[{before, after}]]] === Intersection[Keys[before], Keys[after]]
```

### Notes

Each association is cut down to the keys shared by all of them, in the key order of
the *first*; the values come from each association unchanged, so the common keys can
differ in value across the result. `KeyComplement` is the complementary operation —
the first association's entries whose keys appear in none of the others.
