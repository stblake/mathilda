### Worked examples

```mathematica
In[1]:= IntersectingQ[{1, 2, 3}, {3, 4}]  (* a common element *)
```

```mathematica
In[1]:= IntersectingQ[{1, 2}, {3, 4}]  (* none in common *)
```

```mathematica
In[1]:= IntersectingQ[{1, 2}, {2.0}, SameTest -> Equal]  (* a custom test *)
```

```mathematica
In[1]:= IntersectingQ[{1, 2}, {2.0}]  (* the default test is SameQ *)
```

```mathematica
In[1]:= IntersectingQ[f[a, b], f[b, c]]  (* any head, as long as both are the same *)
```

```mathematica
In[1]:= IntersectingQ[Range[10^6], {-1, 10^6}]  (* packed integer lists intersect on the machine words *)
```

### Notes

- `IntersectingQ[a, b]` is `True` when `a` and `b` share an element; `SameTest -> f` changes the comparison.
- Both arguments must be non-atomic with the same head; different heads give `IntersectingQ::heads` and the call stays unevaluated.
- The default test hashes `b` and probes each element of `a`; a custom test compares all pairs. Packed int64 buffers are intersected directly.
- Attributes: `Protected`.
