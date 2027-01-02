# Dispatch

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Dispatch[{lhs1 -> rhs1, lhs2 -> rhs2, ...}]`**

generates an optimized dispatch table of rules: ReplaceAll (/.) and ReplaceRepeated (//.) index the rules by left-hand side, so each subexpression tries only the rules that could match it.  Replace, ReplaceList and ReplaceAt accept it too, and Normal\[Dispatch\[rules\]\] gives the rules.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Literal and pattern rules mixed in one table

```mathematica
In[1]:= d = Dispatch[{a -> 1, b -> 2, f[x_] :> x^2}]; {a, b, c, f[3]} /. d
Out[1]= {1, 2, c, 9}
```

A large literal table is looked up by hash, not scanned

```mathematica
In[2]:= tbl = Dispatch[Table[i -> i^2, {i, 1000}]]; Range[995, 1001] /. tbl
Out[2]= {990025, 992016, 994009, 996004, 998001, 1000000, 1001}
```

Replace accepts a dispatch table as the rules

```mathematica
In[3]:= Replace[b, d]
Out[3]= 2
```

Rule order is preserved, so every match is found in the original order

```mathematica
In[4]:= ReplaceList[a, Dispatch[{a -> 1, a -> 2, _ -> 3}]]
Out[4]= {1, 2, 3}
```

ReplaceRepeated also indexes the table

```mathematica
In[5]:= {x, y} //. Dispatch[{x -> y, y -> z}]
Out[5]= {z, z}
```

A single rule is normalised to a one-element list

```mathematica
In[6]:= Dispatch[a -> 1]
Out[6]= Dispatch[{a -> 1}]
```

Normal recovers the rule list

```mathematica
In[7]:= Normal[Dispatch[{a -> 1, b -> 2}]]
Out[7]= {a -> 1, b -> 2}
```

## Implementation notes

**Algorithm.** `builtin_dispatch` only normalises: `Dispatch[Dispatch[r]]` to `Dispatch[r]`, a single rule to `Dispatch[{rule}]`, and leaves anything else alone. The work happens in the replacement engine: `dispatch_unwrap` marks a rule set as indexed, and `ReplaceAll`/`ReplaceRepeated` then build a `RuleIndex` with `rule_index_build`. Each rule is classified `RK_ATOM` (a literal atom), `RK_LIT` (a pattern-free compound left-hand side, keyed by the whole expression via `expr_hash`/`expr_eq`), `RK_HEAD` (a literal symbol head) or `RK_WILD` (pattern constructs, Flat/Orderless or Optional cases). At each node `do_replace_all_idx` merges the node's bucket candidates with the wild rules in original rule order, so the first match equals what the linear scan would find.

**Data structures.** An open-addressing hash table of `RuleBucket`s (power-of-two capacity), each holding ascending rule indices, plus a separate ascending array of wild-rule indices. The index is rebuilt per replacement call.

**Complexity / limits.** Replacement drops from O(nodes x rules) to roughly O(nodes x (bucket + wild)) for literal-heavy tables. `Replace`, `ReplaceList` and `ReplaceAt` accept a table but scan its rules linearly.

**Attributes:** `Protected`.

## References

**See also:** [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [ReplaceRepeated](../../assignment-and-rules/ReplaceRepeated/), [Replace](../../assignment-and-rules/Replace/), [ReplaceList](../../assignment-and-rules/ReplaceList/), [ReplaceAt](../../assignment-and-rules/ReplaceAt/), [Protected](../../expression-information/Protected/), [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/)

- Source: [`src/replace.c`](https://github.com/stblake/mathilda/blob/main/src/replace.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_patterns.c`](https://github.com/stblake/mathilda/blob/main/tests/test_patterns.c)
- Tests: [`tests/test_replace.c`](https://github.com/stblake/mathilda/blob/main/tests/test_replace.c)

## Notes & additional examples

### Notes

- `Dispatch[rules]` is a dispatch table. `ReplaceAll` and `ReplaceRepeated` hash its rules by what their left-hand side can match (a literal atom, a whole pattern-free expression, or a head), and try only the candidates at each node plus the wild-pattern rules.
- Candidates are merged in the original rule order, so the first matching rule is the same one a linear scan would find; `Replace`, `ReplaceList` and `ReplaceAt` accept the table as their rules.
- Normalisation only: `Dispatch[rule]` becomes `Dispatch[{rule}]` and `Dispatch[Dispatch[r]]` becomes `Dispatch[r]`; anything that is not rules stays unevaluated. `Normal` gives back the list.
- Attributes: `Protected`.
