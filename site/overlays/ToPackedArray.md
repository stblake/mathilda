### Worked examples

```mathematica
In[1]:= ToPackedArray[{1., 2., 3., 4.}]  (* the result looks like the original list *)
In[2]:= {PackedArrayQ[{1., 2., 3.}], PackedArrayQ[ToPackedArray[{1., 2., 3.}]]}  (* only the way it is stored has changed *)
In[3]:= ToPackedArray[{1., 2., 3.}] === {1., 2., 3.}  (* the two are the same expression *)
In[4]:= {DataType[ToPackedArray[{1, 2, 3}]], DataType[ToPackedArray[{1, 2.5, 3}]]}  (* the element type follows the data; mixed integers and reals are stored as reals *)
In[5]:= DataType[ToPackedArray[{1, 2, 3}, DataType -> "float32"]]  (* choosing the element type *)
In[6]:= ToPackedArray[{1, 2, 3}, Real]  (* the second argument can be Integer, Real or Complex *)
In[7]:= Dimensions[ToPackedArray[{{1, 2}, {3, 4}, {5, 6}}]]  (* rectangular nested lists are packed as one block *)
In[8]:= {PackedArrayQ[ToPackedArray[{1, x, 3}]], PackedArrayQ[ToPackedArray[{{1, 2}, {3}}]]}  (* lists with symbols or unequal rows are returned as they are *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `DataType` | inferred | The element type: `"float64"`, `"float32"`, `"complex64"`, `"complex32"`, `"int64"` or `"bool"`. Without it integers give `"int64"`, reals or a mixture `"float64"`, complex numbers `"complex64"` and truth values `"bool"`. |

### Notes

`ToPackedArray[list]` stores a rectangular list of machine numbers as one dense block of
memory. Every function treats the result as the same list; numeric functions run faster
on it. It does the same as `ToNDArray`.

- Large numeric lists made by functions such as `Range` and `Table` are packed automatically. Use `ToPackedArray` for lists too short for that, or assembled by hand.
- A list that cannot be stored without loss is returned unchanged: one with symbols, exact fractions, integers beyond 64 bits, or rows of unequal length.
- See also `FromPackedArray`, `PackedArrayQ`, `NDArray`, `DataType`.
