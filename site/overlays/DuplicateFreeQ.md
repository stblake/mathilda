### Worked examples

```mathematica
In[1]:= {DuplicateFreeQ[{1, 2, 3}], DuplicateFreeQ[{1, 2, 1}]}  (* the basic test *)
```

```mathematica
In[1]:= DuplicateFreeQ[{1, 1.0}]  (* the default test is SameQ, so 1 and 1.0 differ *)
```

```mathematica
In[1]:= DuplicateFreeQ[{1, 1.0}, Equal]  (* a custom test *)
```

```mathematica
In[1]:= DuplicateFreeQ[{1, 2, 4}, Abs[#1 - #2] < 2 &]  (* any pairwise test: 1 and 2 are close *)
```

```mathematica
In[1]:= DuplicateFreeQ[f[a, b, a]]  (* any head is accepted *)
```

```mathematica
In[1]:= DuplicateFreeQ[Range[10^6]]  (* a packed integer list is decided on its buffer *)
```

### Notes

- `DuplicateFreeQ[list]` is `True` when no two elements are `SameQ`; `DuplicateFreeQ[list, test]` uses `test[x, y] === True` instead.
- Any head is accepted; an atom gives `DuplicateFreeQ::normal`.
- The default test is one hash pass that stops at the first repeat; a custom test compares all pairs (O(n^2)). Packed and LinkedList integer data are deduplicated on the machine words.
- Attributes: `Protected`.
