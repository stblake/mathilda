# TensorProduct

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TensorProduct[t1, t2, ...]`**

gives the tensor product of the arrays t1, t2, ..., an array of rank r1 + r2 + ... (the outer product of all the elements).

**`TensorProduct[t]`**

is t and TensorProduct\[\] is 1.

<details>
<summary>Notes</summary>

A number multiplies; a symbol stays a formal factor; a SparseArray factor gives a SparseArray. Flat and OneIdentity:

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The outer product of two vectors

```mathematica
In[1]:= TensorProduct[{1, 2}, {3, 4}]
Out[1]= {{3, 4}, {6, 8}}
```

Ranks add: a vector times a matrix is rank 3

```mathematica
In[2]:= Dimensions[TensorProduct[{1, 2}, {{1, 0}, {0, 1}}]]
Out[2]= {2, 2, 2}
```

A number factor multiplies

```mathematica
In[3]:= TensorProduct[2, {1, 2}]
Out[3]= {2, 4}
```

A symbol stays a formal factor

```mathematica
In[4]:= TensorProduct[x, {1, 2}]
Out[4]= TensorProduct[x, {1, 2}]
```

One machine factor makes the result machine

```mathematica
In[5]:= TensorProduct[{1., 2.}, {3, 4}]
Out[5]= {{3.0, 4.0}, {6.0, 8.0}}
```

The empty product is 1; scalars just multiply

```mathematica
In[6]:= {TensorProduct[], TensorProduct[2, 3]}
Out[6]= {1, 6}
```

A sparse factor gives a SparseArray

```mathematica
In[7]:= Head[TensorProduct[SparseArray[{1 -> 1}, 3], {1, 2}]]
Out[7]= SparseArray
```

## Algorithm

TensorProduct[t1, t2, ...] -- the tensor product of arrays.

Reference semantics (probed): Flat, OneIdentity, Protected. For arrays the product is the full outer product, rank r1 + r2 + ... (TensorProduct[{1, 2}, {3, 4}] is {{3, 4}, {6, 8}}); a NUMBER multiplies (TensorProduct[2, {1, 2}] is {2, 4}, TensorProduct[Pi, {1, 2}] is {Pi, 2 Pi}, TensorProduct[2, 3] is 6); TensorProduct[t] is t and TensorProduct[] is 1; a symbol stays a formal factor (TensorProduct[x, {1, 2}] and TensorProduct[a, b] are left as they are). Any SparseArray factor makes the answer a SparseArray.

The outer product itself is Outer[Times, a, b] -- the buffer-aware, sparse-native Outer -- so a packed or SparseArray factor never round-trips through boxed Lists here. ndla_tensorproduct is the two-array entry used by the NDArray surface and by Compile (ND_FN2S, rank rule R2_OUTER).

## Implementation notes

**Algorithm.** `builtin_tensorproduct` handles the trivial cases first: `TensorProduct[]` is `1` and `TensorProduct[t]` is `t`. It then classifies each factor. `is_array` accepts a List, `NDArray`, SparseArray or LinkedList. `is_number` accepts a number or an exact numeric quantity such as `Pi`. Any other factor, such as a bare symbol, leaves the call unevaluated as a formal product. When every factor is a number, the result is their `Times`. Otherwise the numeric factors are multiplied into one scalar, and the arrays are folded left to right with `outer2`, which evaluates `Outer[Times, acc, next]`. The scalar is then applied with `Times`. If any factor was a SparseArray, the result is converted with `SparseArray`.

**Data structures.** No storage of its own: the outer product is the buffer-aware, sparse-native `Outer`. A packed or SparseArray factor therefore never goes through boxed Lists here. `ndla_tensorproduct` is the two-array entry used by the `NDArray` surface and by `Compile[]` (`ND_FN2S`, rank rule `R2_OUTER`).

**Complexity / limits.** The output has `Π size(t_i)` entries, with one multiply per entry. The rank is the sum of the factor ranks. The head is `Flat` and `OneIdentity`, so nested products flatten before the builtin sees them.

- `Flat`, `OneIdentity`, `Protected`. `TensorProduct[t]` is `t`; `TensorProduct[]` is `1`.
- A number factor multiplies (`TensorProduct[2, {1, 2}]` is `{2, 4}`). A symbol stays a formal factor (`TensorProduct[x, {1, 2}]` and `TensorProduct[a, b]` are left alone, as in the reference).
- The product is computed by the buffer-aware, sparse-native `Outer[Times, ...]`. Any SparseArray factor gives a SparseArray.
- `Compile` lowers `TensorProduct[a, b]` for two machine arrays (ND_FN2S row with the new rank rule `R2_OUTER`, rank `ra + rb`; an integer pair stays integer).

- An exact numeric quantity (`Pi`, `Sqrt[2]`) is a scalar factor (`TensorProduct[Pi, {1, 2}]` is `{Pi, 2 Pi}`), and a product of scalars only is their product (`TensorProduct[2, 3]` is `6`).

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [Compile](../../control-flow/Compile/), [Pi](../../mathematical-constants/Pi/)

- Source: [`src/linalg/tensorproduct.c`](https://github.com/stblake/mathilda/blob/main/src/linalg/tensorproduct.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_linkedlist_numeric.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_numeric.c)
- Tests: [`tests/test_projection_tensorproduct.c`](https://github.com/stblake/mathilda/blob/main/tests/test_projection_tensorproduct.c)

## Notes & additional examples

### Notes

- For arrays, the result is the full outer product, of rank `r1 + r2 + …`. Numbers (including exact constants such as `Pi`) multiply, and symbols stay formal factors.
- Attributes: `Flat`, `OneIdentity`, `Protected`. `TensorProduct[t]` is `t` and `TensorProduct[]` is `1`.
- The product is computed by `Outer[Times, …]`, so packed and sparse factors keep their representation. Any SparseArray factor gives a SparseArray.
- `Compile[]` lowers the two-array machine case. See also: `KroneckerProduct`, `Outer`.
