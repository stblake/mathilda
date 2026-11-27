# PVector

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PVector[]`**

An empty persistent vector. PVector\[list\] holds the elements of a List or packed array. A persistent vector is an immutable VALUE: Append, Prepend, Most, Rest, Part assignment v\[\[i\]\] = x and the rest return a new vector that shares all untouched storage with the old one, so keeping the old value is free. v\[\[i\]\] and Append\[v, x\] are O(log32 n) (effectively constant), as is v\[\[i\]\] = x; AppendTo\[v, x\] and Part assignment on a vector no one else holds update in place. Length, Dimensions, Part, First, Last, Most, Rest, Normal and pattern \_PVector work on it; Map, Select, Take, Drop, Join, Reverse, Sort and Listable functions (v + 1) return a PVector, and Total, Max, Count and the like answer as for the List. Storage is unboxed while every element is a machine integer or real. Prints as PVector\[\<n\>\]. Compile\[\] lowers it: a Module local, or an argument {v, \_PVector, \_Integer|\_Real}, with Length, Part, First, Last, Total, Normal, Append, AppendTo, Most and v\[\[i\]\] = x.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A persistent vector; it prints its length only

```mathematica
In[1]:= v = PVector[{1, 2, 3}]
Out[1]= PVector[<3>]
```

Appending returns a new vector; the old one is unchanged

```mathematica
In[2]:= w = Append[v, 4]; {Normal[v], Normal[w]}
Out[2]= {{1, 2, 3}, {1, 2, 3, 4}}
```

Assigning a part also leaves other holders untouched

```mathematica
In[3]:= u = v; u[[1]] = 100; {Normal[u], Normal[v]}
Out[3]= {{100, 2, 3}, {1, 2, 3}}
```

Reads and reductions answer as for a List

```mathematica
In[4]:= {v[[2]], Length[w], Total[w], Last[v]}
Out[4]= {2, 4, 10, 3}
```

Structural and Listable heads return a PVector

```mathematica
In[5]:= {Head[Map[#^2 &, w]], Head[w + 1], Head[Sort[w]]}
Out[5]= {PVector, PVector, PVector}
```

Repeated Append is O(log32 n) each

```mathematica
In[6]:= big = Fold[Append, PVector[], Range[1000]]; {Length[big], big[[777]]}
Out[6]= {1000, 777}
```

With AppendTo, the variable is rebound

```mathematica
In[7]:= p = PVector[{1, 2}]; AppendTo[p, 3]; Normal[p]
Out[7]= {1, 2, 3}
```

The empty vector; a non-list argument stays unevaluated

```mathematica
In[8]:= {PVector[], PVector[5]}
Out[8]= {PVector[<0>], PVector[5]}
```

## Implementation notes

**Algorithm.** `builtin_pvector` gives an empty vector for `PVector[]`. `PVector[v]` of a vector returns it unchanged, since a persistent vector is immutable. Otherwise it calls `pvec_make`, which builds a vector by `pv_push` from a List. A rank-1 `int64`/`float64` `NDArray` is copied into typed leaves (`pv_push_i64`, `pv_push_real`), and another packed List goes through its nested-List form. Any other argument stays unevaluated. Operations reach the vector in two ways. Native operations come through the `ROW_PVEC` registry row in `ds_ops.c` (`ds_native`): Part, Length, Append, Most, Rest, Part assignment and the rest, with no materialisation. Other heads go through `pvec_gate`. Structure-preserving heads in its table (`Map`, `Select`, `Take`, `Sort`, `Join`, …) and `Listable` arithmetic run on the List form and wrap the answer back into a `PVector` (`wrap_result`). Reductions and queries (`Total`, `Max`, `Count`, `Position`, …) answer as for the List.

**Data structures.** A 32-way trie (`PV_BITS = 5`, `PV_WIDTH = 32`): `PVec { count, shift, root, tail }`, with refcounted `PNode`s and the rightmost partial leaf kept outside the trie as `tail`, so an append touches one small array. Every slot is one 8-byte word (`int64_t`, `double`, `Expr*` or a child pointer). Storage stays unboxed (`PV_I64`, `PV_REAL`) while every element is a machine integer or real. Updates use path copying: a node with refcount 1 is edited in place, and a shared node is copied first. That makes an old version free to keep, and lets `AppendTo` on an unshared vector update in place.

**Complexity / limits.** `v[[i]]`, `Append[v, x]` and `v[[i]] = x` are `O(log32 n)`, effectively constant. `Map`, `Select`, `Sort` and similar heads pass through a List, so they are `O(n)`. It prints as `PVector[<n>]`. `Compile[]` lowers a `PVector` Module local or argument with `Length`, `Part`, `First`, `Last`, `Total`, `Normal`, `Append`, `AppendTo`, `Most` and `v[[i]] = x`.

**Attributes:** `Protected`.

## References

**See also:** [PVectorQ](../../data-structures/PVectorQ/), [List](../../other-advanced/List/), [Length](../../structural-manipulation/Length/), [Dimensions](../../structural-manipulation/Dimensions/), [Append](../../data-structures/Append/), [AppendTo](../../structural-manipulation/AppendTo/), [Most](../../data-structures/Most/), [Prepend](../../data-structures/Prepend/)

- P. Bagwell, Ideal hash trees, EPFL Technical Report (2001), and the persistent vector of Clojure (R. Hickey, 2007).
- Source: [`src/pvec_ops.c`](https://github.com/stblake/mathilda/blob/main/src/pvec_ops.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_compile_handles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_handles.c)
- Tests: [`tests/test_compile_pvec.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_pvec.c)
- Tests: [`tests/test_ds_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ds_ops.c)
- Tests: [`tests/test_pvector.c`](https://github.com/stblake/mathilda/blob/main/tests/test_pvector.c)

## Notes & additional examples

### Notes

- An immutable persistent vector. `Append`, `Prepend`, `Most`, `Rest` and Part assignment give a new vector that shares untouched storage with the old one, so keeping old versions costs nothing extra.
- Indexing, `Append` and Part assignment are `O(log32 n)`, which is effectively constant. Storage is unboxed while every element is a machine integer or real.
- Structural heads (`Map`, `Select`, `Sort`, `Take`, …) and `Listable` arithmetic return a `PVector`. Reductions (`Total`, `Max`, `Count`) give the same answer as for the List. `Normal` gives the List.
- A non-list argument stays unevaluated. It prints as `PVector[<n>]`. Attributes: `Protected`.
