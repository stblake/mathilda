# SubValues

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SubValues[f]`**

gives the list of transformation rules for f\[x\]\[y\]-style calls -- definitions whose left-hand side has a compound head with innermost symbol f, such as f\[x\_\]\[y\_\] := ... or f\[a\]\[b\] = v.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A definition whose head is the compound f[a_]

```mathematica
In[1]:= f[a_][b_] := a + b
```

The rule is stored under the innermost head symbol f

```mathematica
In[2]:= SubValues[f]
Out[2]= {HoldPattern[f[a_][b_]] :> a + b}
```

It is not a DownValue

```mathematica
In[3]:= DownValues[f]
Out[3]= {}
```

A specific value added alongside the general rule

```mathematica
In[4]:= f[1][2] = 7;
```

The more specific rule is listed first

```mathematica
In[5]:= SubValues[f]
Out[5]= {HoldPattern[f[1][2]] :> 7, HoldPattern[f[a_][b_]] :> a + b}
```

The specific rule wins where it applies

```mathematica
In[6]:= {f[1][2], f[2][3]}
Out[6]= {7, 5}
```

Any depth of compound head is keyed on the innermost symbol

```mathematica
In[7]:= g[x_][y_][z_] := x y z; SubValues[g]
Out[7]= {HoldPattern[g[x_][y_][z_]] :> x y z}
```

A string name is accepted too

```mathematica
In[8]:= SubValues["f"]
Out[8]= {HoldPattern[f[1][2]] :> 7, HoldPattern[f[a_][b_]] :> a + b}
```

## Implementation notes

**Algorithm.** `builtin_sub_values` (`src/core.c`) takes a symbol, or a string looked up through `symtab_lookup`. It converts the symbol's `sub_values` rule list to `{HoldPattern[lhs] :> rhs, ...}` with `rules_to_list`. When a call's head is compound, `apply_assignment` (`src/eval.c`) files the rule under the innermost head symbol. During evaluation such a call has its head evaluated first, then the UpValues of its arguments are tried, then `apply_sub_values` (`src/symtab.c`) on the innermost symbol's `SymbolDef`. `SubValues[f] = {...}` is handled in `apply_assignment` by `symtab_set_sub_values`.

**Data structures.** A linked list of `Rule` on the `SymbolDef` (`sub_values`), separate from `own_values` and `down_values`. More specific rules come first.

**Complexity / limits.** A lookup is linear in the number of rules on the symbol, with a pattern match per rule. A DownValue of the inner call `f[1]` is applied first, so `f[1][y]` only reaches SubValues when `f[1]` does not rewrite. `HoldAll` keeps the symbol argument from evaluating.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [SetDelayed](../../assignment-and-rules/SetDelayed/), [Set](../../assignment-and-rules/Set/), [TagSet](../../assignment-and-rules/TagSet/), [Clear](../../assignment-and-rules/Clear/), [ClearAll](../../assignment-and-rules/ClearAll/), [Remove](../../assignment-and-rules/Remove/), [Definition](../../expression-information/Definition/), [HoldAll](../../expression-information/HoldAll/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_subvalues.c`](https://github.com/stblake/mathilda/blob/main/tests/test_subvalues.c)
- Tests: [`tests/test_zeta.c`](https://github.com/stblake/mathilda/blob/main/tests/test_zeta.c)

## Notes & additional examples

### Notes

- `SubValues[f]` lists `HoldPattern[lhs] :> rhs` for every rule whose left side has a compound head with innermost symbol `f`, for example `f[x_][y_]` or `f[a][b][c]`.
- During evaluation, the head of a compound-head call is evaluated first, then the arguments' UpValues are tried, then the SubValues of the innermost symbol. A DownValue of `f[1]` therefore takes priority over a SubValue of `f[1][y]`.
- `Clear`, `ClearAll` and `Remove` delete them, and `Definition` shows them. `SubValues[f] = {...}` replaces the whole list.
- Attributes: `HoldAll`, `Protected`.
