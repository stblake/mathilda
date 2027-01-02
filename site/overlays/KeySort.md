### Worked examples

```mathematica
In[1]:= KeySort[<|c -> 3, a -> 1, b -> 2|>]  (* canonical order of the keys *)
In[2]:= KeySort[<|3 -> x, 1 -> y, 2 -> z|>, Greater]  (* a custom ordering function *)
```

```mathematica
In[3]:= KeySort[<|"pear" -> 5, "apple" -> 3, "fig" -> 1|>]
In[4]:= KeySort[<|10 -> a, 9 -> b, 1/2 -> c|>]  (* Numbers by size *)
In[5]:= KeySort[<|"b" -> 1, 2 -> 2, a -> 3|>]  (* Mixed keys: numbers, then strings and symbols *)
In[6]:= KeySort[Counts[{3, 1, 2, 3, 1, 3}]]  (* A frequency table in order *)
In[7]:= KeySort[<|1 -> a, 2 -> b, 3 -> c|>, Abs[#1 - 2] <= Abs[#2 - 2] &]  (* Nearest to 2 first *)
In[8]:= KeySort[<|b -> 1, a -> 2|>] === KeySort[<|a -> 2, b -> 1|>]  (* A way to compare without regard to order *)
In[9]:= Sort[<|a -> 2, b -> 1|>]  (* Sort orders by value instead *)
In[10]:= KeySort[<||>]
```

### Notes

The one-argument form uses Mathilda's canonical order (`expr_compare`); because keys
are distinct it is a total order. `KeySort[assoc, p]` reuses `Sort`/`Ordering` with
the ordering function `p`, so an ordering `p` cannot decide — such as `Greater` on
symbolic keys — leaves those keys in their original order. Use `KeySortBy` to sort by
a function of each key.
