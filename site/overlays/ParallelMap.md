### Worked examples

```mathematica
In[1]:= ParallelMap[f, {1, 2, 3}]  (* the same result as Map *)
```

```mathematica
In[1]:= ParallelMap[#^2 &, Range[10]]
```

```mathematica
In[1]:= ParallelMap[f, {{1, 2}, {3, 4}}, {2}]  (* a level specification is passed on *)
```

```mathematica
In[1]:= ParallelMap[f, <|"a" -> 1, "b" -> 2|>]  (* any expression Map accepts, here an association *)
```

```mathematica
In[1]:= ParallelMap[f, a -> b]  (* the second argument is never an option, so this maps over the rule *)
```

```mathematica
In[1]:= ParallelMap[f, {1, 2}, DistributedContexts -> All]  (* trailing options are ignored *)
```

```mathematica
In[1]:= Attributes[ParallelMap]
```

### Notes

- Mathilda runs a single kernel, so `ParallelMap[f, expr]` and `ParallelMap[f, expr, levelspec]` are evaluated as the corresponding `Map` and give the same result. Nothing runs in parallel.
- Only arguments after the first two can be options. `Method` and `DistributedContexts` only steer subkernels and are dropped. With fewer than two arguments the call stays unevaluated.
- Attributes: `Protected`.
- See also: `Map`, `ParallelTable`, `ParallelEvaluate`, `DistributeDefinitions`.
