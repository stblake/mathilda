# Clear

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Clear[s1, s2, ...]`**

clears all OwnValues and DownValues attached to the named symbols, leaving attributes and the symbol itself intact.

<details>
<summary>Notes</summary>

Clear has attribute HoldAll; Protected symbols are skipped with a diagnostic.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= x = 5; x + 1
Out[1]= 6
```

The value is gone, so x stands for itself again

```mathematica
In[2]:= Clear[x]; x + 1
Out[2]= 1 + x
```

```mathematica
In[3]:= f[x_] := x^2; f[0] = "zero"; {f[3], f[0]}
Out[3]= {9, "zero"}
```

All rules of f go at once

```mathematica
In[4]:= Clear[f]; {f[3], f[0], DownValues[f]}
Out[4]= {f[3], f[0], {}}
```

To remove one rule only, use Unset

```mathematica
In[5]:= g[1] = 10; g[2] = 20; g[1] =.; {g[1], g[2]}
Out[5]= {g[1], 20}
```

Attributes are kept: h still threads over the list

```mathematica
In[6]:= SetAttributes[h, Listable]; h[x_] := x + 1; Clear[h]; {h[{1, 2}], Attributes[h]}
Out[6]= {{h[1], h[2]}, {Listable}}
```

ClearAll removes the attributes too

```mathematica
In[7]:= ClearAll[h]; {h[{1, 2}], Attributes[h]}
Out[7]= {h[{1, 2}], {}}
```

A string is a name pattern

```mathematica
In[8]:= a1 = 1; a2 = 2; b1 = 3; Clear["a*"]; {a1, a2, b1}
Out[8]= {a1, a2, 3}
```

Clear::wrsym is issued and Sin keeps its definition

```mathematica
In[9]:= Quiet[Check[Clear[Sin], "Sin is protected"]]
Out[9]= "Sin is protected"
```

HoldAll, so Clear[x] sees the symbol and not its value

```mathematica
In[10]:= Attributes[Clear]
Out[10]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_clear` walks its held arguments in order. A symbol is checked for `ATTR_PROTECTED`: if it is set, `Clear::wrsym` is issued and the symbol is skipped, otherwise `symtab_clear_symbol` removes its rules. A string is a name pattern: `core_apply_one_spec` runs `core_clear_values_one` on every matching symbol, and protected ones are skipped silently. Any other argument issues `Clear::ssym`. The result is always `Null`.

**Data structures.** `symtab_clear_symbol` frees the `own_values`, `down_values`, `sub_values` and `up_values` lists of the symbol's `SymbolDef` and drops the index that finds rules with literal arguments. It does not touch the attribute bits, the options, the docstring or a builtin C handler.

**Complexity / limits.** Linear in the number of rules removed; a string pattern also scans the symbol table once. Each cleared symbol advances the evaluator's rule epoch, so results that were cached while the old rules held are not reused. Attributes: `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)

## Notes & additional examples

### Notes

- `Clear[s1, s2, ...]` removes the values of each symbol: OwnValues (`x = 5`), DownValues (`f[x_] := ...`), SubValues (`f[a][b] = ...`) and UpValues. The symbol, its attributes, options and messages stay.
- A string argument is a name pattern in which `*` stands for any characters. Protected symbols that match it are skipped without a message.
- A `Protected` symbol given by name issues `Clear::wrsym` and is left alone. An argument that is neither a symbol nor a string issues `Clear::ssym`.
- `x =.` removes a single rule, `ClearAll` also removes attributes, options and messages, and `Remove` removes the symbol itself.
- Attributes: `HoldAll`, `Protected`.
