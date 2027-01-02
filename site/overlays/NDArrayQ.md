### Worked examples

```mathematica
In[1]:= NDArrayQ[NDArray[{1, 2, 3}]]  (* a visible NDArray object *)
```

```mathematica
In[1]:= NDArrayQ[Range[10000]]  (* a big machine-number list packs transparently *)
```

```mathematica
In[1]:= NDArrayQ[{1, 2, 3}]  (* a small plain list was never packed *)
```

```mathematica
In[1]:= NDArrayQ[5]  (* a scalar is not an array *)
```

```mathematica
In[5]:= NDArrayQ[Sin[NDArray[{1., 2.}]]]  (* numeric functions of an array return an array *)
In[6]:= NDArrayQ[Total[NDArray[{1., 2.}]]]  (* a reduction to one number does not *)
In[7]:= NDArrayQ[Normal[NDArray[{1., 2.}]]]  (* Normal converts to an ordinary list *)
In[8]:= NDArrayQ[ToPackedArray[{1., 2., 3.}]]  (* a short list can be packed on request *)
In[9]:= a = NDArray[{1., 2.}]; {NDArrayQ[a], PackedArrayQ[a]}  (* PackedArrayQ is true only for packed lists *)
```

### Notes

`NDArrayQ[expr]` gives `True` when `expr` is an NDArray object, and `False` otherwise. It is
an `O(1)` representation test that recognises **both** packed-array surfaces: the visible
`NDArray[...]` head and a transparently packed `List` (the dense machine-number buffer
Mathilda builds behind an ordinary list head).

That dual recognition is what makes it the definitive way to see through the packing gate: a
packed list looks exactly like a plain `List` in every other respect, so only `NDArrayQ`
confirms a value is on the buffer fast path — hence `Range[10000]` is `True` while the small
`{1, 2, 3}` is `False`. Its sibling `PackedArrayQ` tests only the packed-`List` surface, so
it would answer `False` on a visible `NDArray[...]`.
