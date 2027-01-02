### Worked examples

```mathematica
In[1]:= DataType[NDArray[{1.0, 2.0, 3.0}]]  (* the default packed element type *)
```

```mathematica
In[1]:= DataType[NDArray[{1, 2, 3}, DataType -> "float32"]]  (* DataType is also the option keyword that set it *)
```

```mathematica
In[1]:= DataType[{1, 2, 3}]  (* a plain list has no dtype, so this stays symbolic *)
```

```mathematica
In[1]:= Options[NDArray]  (* DataType is the one NDArray option, defaulting to float64 *)
```

```mathematica
In[5]:= DataType[NDArray[{1, 2, 3}, DataType -> "int64"]]  (* 64-bit integers, for exact integer arithmetic *)
In[6]:= DataType[NDArray[{1. + I, 2.}]]  (* complex entries are detected *)
In[7]:= DataType[Range[10000]]  (* a large list of machine numbers is packed automatically and has an element type too *)
In[8]:= DataType[NDArray[{1., 2.}] + I]  (* arithmetic promotes the type when the result needs it *)
In[9]:= DataType[ToPackedArray[{True, False}]]  (* truth values use one byte each *)
```

### Notes

`DataType` is both a function and an option. `DataType[a]` gives the element type of an
`NDArray` or of a packed list as a string; for anything else it stays unevaluated.
`DataType -> "type"` in `NDArray`, `ToNDArray` and `ToPackedArray` chooses the type.

| Type | Element | Bytes |
|---|---|---|
| `"float64"` | real machine number, the default of `NDArray` | 8 |
| `"float32"` | real number in single precision | 4 |
| `"complex64"` | complex number with two `float64` parts | 16 |
| `"complex32"` | complex number with two `float32` parts | 8 |
| `"int64"` | integer | 8 |
| `"bool"` | `True` or `False`; `"Boolean"` is accepted as an option value | 1 |

An unknown type name leaves the `NDArray` call unevaluated.
