### Worked examples

```mathematica
In[1]:= {Signature[{1, 2, 3}], Signature[{2, 1, 3}]}  (* even and odd permutations *)
```

```mathematica
In[1]:= Signature[{a, c, b}]  (* symbols are compared in canonical order *)
```

```mathematica
In[1]:= Signature[{1, 2, 1}]  (* a repeated element gives 0 *)
```

```mathematica
In[1]:= Table[Signature[p], {p, Permutations[{1, 2, 3}]}]  (* the signs of all of S3 *)
```

```mathematica
In[1]:= Signature[f[b, a]]  (* any head is accepted *)
```

```mathematica
In[1]:= Signature[Range[10^5, 1, -1]]  (* the reversal of 10^5 elements is even; O(n log n) *)
```

### Notes

- `Signature[list]` is the sign of the permutation that sorts `list` into canonical order: `1` for even, `-1` for odd, `0` when two elements are equal.
- Any head is accepted; an atom gives `Signature::normal`. The sort is O(n log n), and the parity is read from the cycle count.
- A packed or `NDArray` vector is answered on its buffer (`ndred_signature`), with the same result as the boxed path.
- Attributes: `Protected`.
