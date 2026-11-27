### Worked examples

```mathematica
In[1]:= ParallelTable[i^2, {i, 5}]  (* the same result as Table *)
```

```mathematica
In[1]:= ParallelTable[i + j, {i, 2}, {j, 3}]  (* several iterators *)
```

```mathematica
In[1]:= ParallelTable[{i, j}, {i, 2}, {j, i}]  (* a later iterator may depend on an earlier one *)
```

```mathematica
In[1]:= ParallelTable[Prime[k], {k, 5}, Method -> "FinestGrained"]  (* options that steer subkernels are ignored *)
```

```mathematica
In[1]:= i = 7; ParallelTable[i, {i, 3}]  (* the iterator is local, as in Table *)
```

```mathematica
In[1]:= i
```

```mathematica
In[1]:= Attributes[ParallelTable]
```

### Notes

- Mathilda runs a single kernel, so `ParallelTable[body, iterators...]` is evaluated as `Table[body, iterators...]` and gives the same result, iterator scoping and fast paths included. Nothing runs in parallel.
- Trailing options such as `Method` and `DistributedContexts` only control how work would be split among subkernels, and they are dropped.
- Attributes: `HoldAll`, `Protected`.
- See also: `Table`, `ParallelMap`, `ParallelEvaluate`, `Kernels`.
