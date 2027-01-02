# ReplaceRepeated

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

expr //. rules or ReplaceRepeated\[expr, rules\] repeatedly applies ReplaceAll\[expr, rules\] until the result stops changing, then returns the fixed point.  Useful for chained rewrite systems; subject to the same recursion-limit guard as evaluator fixed-point iteration.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

One pass against passes until nothing changes

```mathematica
In[1]:= {x /. {x -> y, y -> z}, x //. {x -> y, y -> z}}
Out[1]= {y, z}
```

Each pass exposes the next product

```mathematica
In[2]:= Log[a b c] //. Log[u_ v_] :> Log[u] + Log[v]
Out[2]= Log[a] + Log[b] + Log[c]
```

```mathematica
In[3]:= (1 + 0) + (a*1) //. {x_ + 0 -> x, x_*1 -> x}
Out[3]= 1 + a
```

Sorting by exchanging neighbours

```mathematica
In[4]:= {10, 5, 3, 8} //. {a___, x_, y_, b___} /; x > y :> {a, y, x, b}
Out[4]= {3, 5, 8, 10}
```

The Collatz iteration; no rule fits 1, so it stops there

```mathematica
In[5]:= 6 //. {n_?EvenQ :> n/2, n_?OddQ /; n > 1 :> 3 n + 1}
Out[5]= 1
```

The operator form takes the rules first

```mathematica
In[6]:= ReplaceRepeated[{u -> v, v -> w}][{u, v}]
Out[6]= {w, w}
```

A list of rule lists gives one result for each

```mathematica
In[7]:= x //. {{x -> y, y -> z}, {x -> 0}}
Out[7]= {z, 0}
```

This rule can always be used again; the option ends it, with ReplaceRepeated::rrlim

```mathematica
In[8]:= Quiet[ReplaceRepeated[a, a -> f[a], MaxIterations -> 3]]
Out[8]= f[f[f[a]]]
```

Detecting that the limit was reached

```mathematica
In[9]:= Quiet[Check[ReplaceRepeated[a, a -> f[a], MaxIterations -> 3], "no fixed point"]]
Out[9]= "no fixed point"
```

One pass only

```mathematica
In[10]:= Quiet[ReplaceRepeated[x, x -> y, MaxIterations -> 1]]
Out[10]= y
```

```mathematica
In[11]:= Options[ReplaceRepeated]
Out[11]= {MaxIterations -> 65536}
```

## Implementation notes

**Algorithm.** `builtin_replace_repeated` reads the limit from `Options[ReplaceRepeated]` and then from an explicit `MaxIterations` rule (`rr_max_iterations`), checks the rules with `reps_check`, and calls `apply_replace_repeated_nested`. A list whose first element is not a rule is taken as a list of rule sets: each set is run separately on the original expression and the results are collected in a list. Otherwise it is a fixed-point loop: one `ReplaceAll` pass (`apply_replace_all_nested`), evaluation of the result, and comparison with the previous expression by `expr_eq`. It ends when the two are equal.

A `Throw`, `Abort` or `Return` raised by a right-hand side is returned at once, so the rules are never applied to the sentinel itself. When the limit is used up, `ReplaceRepeated::rrlim` is issued and the last expression is the result.

**Data structures.** Only the current and the next expression are kept. Rules prepared with `Dispatch` are unwrapped once, before the loop.

**Complexity / limits.** Each pass walks the whole expression. There is no detection of cycles: `{a -> b, b -> a}` runs until the limit. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [Infinity](../../mathematical-constants/Infinity/), [SetOptions](../../assignment-and-rules/SetOptions/), [Protected](../../expression-information/Protected/)

- Source: [`src/replace.c`](https://github.com/stblake/mathilda/blob/main/src/replace.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `MaxIterations` | `65536` | the largest number of passes: a non-negative integer, or `Infinity` for no limit. When it is used up before a pass leaves the expression unchanged, `ReplaceRepeated::rrlim` is issued and the last expression is returned. Another value gives `ReplaceRepeated::iopnf`. |

The option needs the long form `ReplaceRepeated[expr, rules, MaxIterations -> n]`. `SetOptions[ReplaceRepeated, MaxIterations -> n]` changes the default, also for `//.`.

### Notes

- `expr //. rules` applies `ReplaceAll` (`/.`) again and again, evaluating after each pass, until a pass changes nothing.
- The pass that finds no change counts too: `x //. x -> y` needs two passes, so the example with `MaxIterations -> 1` also issues the message although `y` is the final form.
- Within a pass the rules are tried in the order given, and the first that fits a subexpression is used.
- Attributes: `Protected`.
