---
source: src/ndarray.c
---
**As a function.** `builtin_datatype` takes one argument and, when `is_ndarray` holds, returns the name of its element type from `ndt_to_string`. `is_ndarray` is true both for a visible `NDArray[...]` and for a packed list, so the function also works on large numeric lists that were packed automatically. For any other argument it returns nothing and the call stays symbolic.

**As an option.** `NDArray` reads `DataType -> "type"` in `extract_datatype_option`; `ToNDArray` and `ToPackedArray` read it in `pack_take_dtype` (`src/pack.c`). Both translate the name with `ndt_from_string`, which accepts the six names `"float64"`, `"float32"`, `"complex64"`, `"complex32"`, `"int64"`, `"bool"`, and `"Boolean"` for the last. The default of `NDArray` is `"float64"`; the packing functions infer the type from the elements.

**Data structures.** The type is a small tag (`NDType`) in the array's header. It fixes the size of each element and which numeric kernel is used. `ndt_promote` gives the type of a result with operands of two types.

**Complexity / limits.** Constant time: the elements are not read. Attribute: `Protected`.
