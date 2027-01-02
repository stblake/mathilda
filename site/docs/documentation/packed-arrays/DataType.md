# DataType

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DataType[a]`**

gives the element data type of the NDArray a as a string: one of "float64", "float32", "complex64", "complex32", "int64" or "bool". Set the type when constructing with NDArray\[list, DataType -\> "float32"\]; the four floating types map onto BLAS's s/d/c/z precisions, "int64" holds machine integers and "bool" True/False. Returns unevaluated for a non-NDArray argument.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The default packed element type

```mathematica
In[1]:= DataType[NDArray[{1.0, 2.0, 3.0}]]
Out[1]= "float64"
```

DataType is also the option keyword that set it

```mathematica
In[2]:= DataType[NDArray[{1, 2, 3}, DataType -> "float32"]]
Out[2]= "float32"
```

A plain list has no dtype, so this stays symbolic

```mathematica
In[3]:= DataType[{1, 2, 3}]
Out[3]= DataType[{1, 2, 3}]
```

DataType is the one NDArray option, defaulting to float64

```mathematica
In[4]:= Options[NDArray]
Out[4]= {DataType -> "float64"}
```

64-bit integers, for exact integer arithmetic

```mathematica
In[5]:= DataType[NDArray[{1, 2, 3}, DataType -> "int64"]]
Out[5]= "int64"
```

Complex entries are detected

```mathematica
In[6]:= DataType[NDArray[{1. + I, 2.}]]
Out[6]= "complex64"
```

A large list of machine numbers is packed automatically and has an element type too

```mathematica
In[7]:= DataType[Range[10000]]
Out[7]= "int64"
```

Arithmetic promotes the type when the result needs it

```mathematica
In[8]:= DataType[NDArray[{1., 2.}] + I]
Out[8]= "complex64"
```

Truth values use one byte each

```mathematica
In[9]:= DataType[ToPackedArray[{True, False}]]
Out[9]= "bool"
```

## Implementation notes

**As a function.** `builtin_datatype` takes one argument and, when `is_ndarray` holds, returns the name of its element type from `ndt_to_string`. `is_ndarray` is true both for a visible `NDArray[...]` and for a packed list, so the function also works on large numeric lists that were packed automatically. For any other argument it returns nothing and the call stays symbolic.

**As an option.** `NDArray` reads `DataType -> "type"` in `extract_datatype_option`; `ToNDArray` and `ToPackedArray` read it in `pack_take_dtype` (`src/pack.c`). Both translate the name with `ndt_from_string`, which accepts the six names `"float64"`, `"float32"`, `"complex64"`, `"complex32"`, `"int64"`, `"bool"`, and `"Boolean"` for the last. The default of `NDArray` is `"float64"`; the packing functions infer the type from the elements.

**Data structures.** The type is a small tag (`NDType`) in the array's header. It fixes the size of each element and which numeric kernel is used. `ndt_promote` gives the type of a result with operands of two types.

**Complexity / limits.** Constant time: the elements are not read. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/ndarray.c`](https://github.com/stblake/mathilda/blob/main/src/ndarray.c)
- Specification: [`docs/spec/builtins/packed-arrays.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/packed-arrays.md)
- Tests: [`tests/test_audit_packed_arrays.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_packed_arrays.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_fourier.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fourier.c)

## Notes & additional examples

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
