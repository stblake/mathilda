# ToPackedArray

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToPackedArray[list]`**

is ToNDArray\[list\]: it returns list stored as a dense machine-precision buffer. The result is still a List -- same Head, same printed form, same elements -- but NDArrayQ gives True for it. Provided under Mathematica's name for the same operation; see ToNDArray.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= ToPackedArray[{1., 2., 3.}] === ToNDArray[{1., 2., 3.}]
Out[1]= True
```

### Applications (8)

The result looks like the original list

```mathematica
In[2]:= ToPackedArray[{1., 2., 3., 4.}]
Out[2]= {1.0, 2.0, 3.0, 4.0}
```

Only the way it is stored has changed

```mathematica
In[3]:= {PackedArrayQ[{1., 2., 3.}], PackedArrayQ[ToPackedArray[{1., 2., 3.}]]}
Out[3]= {False, True}
```

The two are the same expression

```mathematica
In[4]:= ToPackedArray[{1., 2., 3.}] === {1., 2., 3.}
Out[4]= True
```

The element type follows the data; mixed integers and reals are stored as reals

```mathematica
In[5]:= {DataType[ToPackedArray[{1, 2, 3}]], DataType[ToPackedArray[{1, 2.5, 3}]]}
Out[5]= {"int64", "float64"}
```

Choosing the element type

```mathematica
In[6]:= DataType[ToPackedArray[{1, 2, 3}, DataType -> "float32"]]
Out[6]= "float32"
```

The second argument can be Integer, Real or Complex

```mathematica
In[7]:= ToPackedArray[{1, 2, 3}, Real]
Out[7]= {1.0, 2.0, 3.0}
```

Rectangular nested lists are packed as one block

```mathematica
In[8]:= Dimensions[ToPackedArray[{{1, 2}, {3, 4}, {5, 6}}]]
Out[8]= {3, 2}
```

Lists with symbols or unequal rows are returned as they are

```mathematica
In[9]:= {PackedArrayQ[ToPackedArray[{1, x, 3}]], PackedArrayQ[ToPackedArray[{{1, 2}, {3}}]]}
Out[9]= {False, False}
```

## Implementation notes

**Algorithm.** `builtin_topackedarray` handles the two-argument form with the type `Integer`, `Real` or `Complex`, which selects `"int64"`, `"float64"` or `"complex64"`, and passes every other call to `builtin_tondarray`, the function behind `ToNDArray`. That function reads the `DataType` option (`pack_take_dtype`) and calls `pack_force_coerce`, which runs `pack_build` without a minimum size. `pack_sniff` walks the nested list once to check that it is rectangular and that every element is a machine number or a truth value, and to find the common element type; a second pass writes the values into the buffer.

**Data structures.** The result is an `EXPR_NDARRAY` node marked to present itself as a `List`, with its dimensions and one row-major buffer. Functions that know about buffers use it directly; for all others the evaluator converts it back to an ordinary list first.

**Complexity / limits.** Time and memory proportional to the number of elements. A list that is empty, ragged, symbolic, or outside the machine range is returned unchanged, as is a list of reals when integers are requested.

**Attributes:** `Protected`.

## References

**See also:** [ToNDArray](../../packed-arrays/ToNDArray/), [Integer](../../expression-information/Integer/), [Real](../../expression-information/Real/), [Complex](../../arithmetic/Complex/)

- Source: [`src/pack.c`](https://github.com/stblake/mathilda/blob/main/src/pack.c)
- Specification: [`docs/spec/builtins/packed-arrays.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/packed-arrays.md)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_audit_packed_arrays.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_packed_arrays.c)
- Tests: [`tests/test_audit_random_number_generation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_random_number_generation.c)

## Notes & additional examples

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
