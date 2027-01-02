# ParallelMap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= ParallelMap[f, {{1, 2}, {3, 4}}, {2}]
Out[1]= {{f[1], f[2]}, {f[3], f[4]}}

In[2]:= ParallelMap[f, a -> b]
Out[2]= f[a] -> f[b]
```

### Options (1)

```mathematica
In[3]:= ParallelMap[#^2 &, Range[5], Method -> "CoarsestGrained"]
Out[3]= {1, 4, 9, 16, 25}
```

### Applications (7)

The same result as Map

```mathematica
In[4]:= ParallelMap[f, {1, 2, 3}]
Out[4]= {f[1], f[2], f[3]}
```

```mathematica
In[5]:= ParallelMap[#^2 &, Range[10]]
Out[5]= {1, 4, 9, 16, 25, 36, 49, 64, 81, 100}
```

A level specification is passed on

```mathematica
In[6]:= ParallelMap[f, {{1, 2}, {3, 4}}, {2}]
Out[6]= {{f[1], f[2]}, {f[3], f[4]}}
```

Any expression Map accepts, here an association

```mathematica
In[7]:= ParallelMap[f, <|"a" -> 1, "b" -> 2|>]
Out[7]= <|"a" -> f[1], "b" -> f[2]|>
```

The second argument is never an option, so this maps over the rule

```mathematica
In[8]:= ParallelMap[f, a -> b]
Out[8]= f[a] -> f[b]
```

Trailing options are ignored

```mathematica
In[9]:= ParallelMap[f, {1, 2}, DistributedContexts -> All]
Out[9]= {f[1], f[2]}
```

```mathematica
In[10]:= Attributes[ParallelMap]
Out[10]= {Protected}
```

## Implementation notes

**Algorithm.** Mathilda runs a single kernel with no subkernels (`$KernelCount` is `0`), so `builtin_parallelmap` gives `ParallelMap` its serial meaning. `rebuild_without_options` copies the call into `Map[f, expr]` or `Map[f, expr, levelspec]`, dropping trailing `Rule`/`RuleDelayed` options after the first two positional arguments. The evaluator then evaluates the `Map`. The first two arguments are always positional, so `ParallelMap[f, a -> b]` maps over the rule.

**Data structures.** A fresh `Map` node built from copies of the arguments, so the evaluator can release the original call.

**Complexity / limits.** Exactly the cost of `Map`, plus one shallow copy of the arguments. Options such as `DistributedContexts` and `Method -> "CoarsestGrained"` only steer how work would be split among subkernels, so they are ignored. A call with fewer than two arguments stays unevaluated. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Method](../../expression-information/Method/), [Protected](../../expression-information/Protected/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- Mathilda runs a single kernel, so `ParallelMap[f, expr]` and `ParallelMap[f, expr, levelspec]` are evaluated as the corresponding `Map` and give the same result. Nothing runs in parallel.
- Only arguments after the first two can be options. `Method` and `DistributedContexts` only steer subkernels and are dropped. With fewer than two arguments the call stays unevaluated.
- Attributes: `Protected`.
- See also: `Map`, `ParallelTable`, `ParallelEvaluate`, `DistributeDefinitions`.
