# ReplacePart

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ReplacePart[expr, i -> new]`**

gives expr with its i-th part replaced by new.

**`ReplacePart[expr, {i, j, ...} -> new]`**

replaces the part at position {i, j, ...}.

**`ReplacePart[expr, {{i1, ...}, {i2, ...}, ...} -> new]`**

replaces the parts at several positions.

**`ReplacePart[expr, {rule1, rule2, ...}]`**

applies several rules; a position may be a pattern (i\_?EvenQ -\> 0) and RuleDelayed evaluates the replacement per position.

**`ReplacePart[expr, new, pos] / ReplacePart[expr, new, pos, npos]`**

the positional forms.

<details>
<summary>Notes</summary>

Negative indices count from the end; positions that do not exist are left alone. On a LinkedList (rule forms) it gives a new LinkedList: with literal positions only the named elements are visited and the rest is copied a chunk at a time.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= ReplacePart[{a, b, c, d}, 2 -> x]
Out[1]= {a, x, c, d}

In[2]:= ReplacePart[{a, b, c, d, e, f, g}, -3 -> xxx]
Out[2]= {a, b, c, d, xxx, f, g}

In[3]:= ReplacePart[{a, b, c, d, e, f, g}, Except[1 | 3 | 5] -> xxx]
Out[3]= {a, xxx, c, xxx, e, xxx, xxx}

In[4]:= ReplacePart[f[x], 0 -> g]
Out[4]= g[x]
```

### Applications (8)

Negative positions count from the end

```mathematica
In[5]:= ReplacePart[{a, b, c, d}, {1 -> x, -1 -> y}]
Out[5]= {x, b, c, y}
```

A position list reaches deeper levels

```mathematica
In[6]:= ReplacePart[{{1, 2}, {3, 4}}, {2, 1} -> 0]
Out[6]= {{1, 2}, {0, 4}}
```

A position may be a pattern

```mathematica
In[7]:= ReplacePart[{{1, 2}, {3, 4}}, {_, 2} -> 0]
Out[7]= {{1, 0}, {3, 0}}
```

A delayed rule sees the matched index

```mathematica
In[8]:= ReplacePart[{a, b, c}, i_ :> i^2]
Out[8]= {1, 4, 9}
```

Position 0 is the head

```mathematica
In[9]:= ReplacePart[f[a, b, c], 0 -> g]
Out[9]= g[a, b, c]
```

An association is addressed by key

```mathematica
In[10]:= ReplacePart[<|"x" -> 1, "y" -> 2|>, "y" -> 20]
Out[10]= <|"x" -> 1, "y" -> 20|>
```

Of two rules for one position the first wins

```mathematica
In[11]:= ReplacePart[Range[5], {2 -> 0, 2 -> 9}]
Out[11]= {1, 0, 3, 4, 5}
```

The operator form

```mathematica
In[12]:= ReplacePart[2 -> x][{a, b, c}]
Out[12]= {a, x, c}
```

## Options & behaviour

- A position may go through a head into its parts (`ReplacePart[f[a][b], {0, 1} -> z]` is `f[z][b]`), and `Heads -> v` is accepted as an option (audit ReplacePart#2/#3).

## Implementation notes

**Algorithm.** `builtin_replace_part` dispatches by shape. With two arguments it parses the rules (`parse_single_rule`) into `RawRule`s and runs `replace_part_rec`, which walks the expression keeping the current position path (both the positive and negative index at each level), calls `check_match` at each node to find the first rule whose position spec matches the path (integers, position lists, or patterns), and substitutes the replacement, evaluating it when the rule is delayed. Index 0 is tried only when a rule targets the head. An association is rebuilt by key (`assoc_entry_with_value`, recursing for key paths). The three- and four-argument legacy forms go through `replace_part_legacy`, and a LinkedList through `ll_replace_part`, which copies untouched spans chunk-wise when every position is literal.

**Data structures.** A dynamic array of `RawRule {pos_spec, replacement, delayed}` and a heap `PathElement` array per recursion level; results are rebuilt nodes sharing untouched children by refcount.

**Complexity / limits.** O(nodes x rules) for pattern positions; a literal-position LinkedList is O(copy + rules). A non-existent position is ignored rather than reported, and numbers (`Rational`, `Complex`) are atoms returned unchanged.

- `Protected`.
- Supports negative indices: `-1` is the last element, `-2` is second-to-last, etc.
- Supports mixed positive/negative indices in nested position specs (e.g., `{2, -1}`).
- Default `Heads -> False`: pattern-based position specs do not match the head (index 0). Use an explicit `0 -> new` rule to replace the head.
- Supports `Rule` (`->`) and `RuleDelayed` (`:>`).
- In the positional forms, a position that does not exist is an error, unlike the rule form: `ReplacePart::partw`, and the call stays unevaluated. A malformed position gives `ReplacePart::psl`. They are translated to one `position -> value` rule per position, so both forms share one engine.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Rule](../../assignment-and-rules/Rule/), [RuleDelayed](../../assignment-and-rules/RuleDelayed/)

- Source: [`src/replace.c`](https://github.com/stblake/mathilda/blob/main/src/replace.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)

## Notes & additional examples

### Notes

- `ReplacePart[expr, pos -> new]` and lists of such rules; positions may be integers (negative from the end, 0 the head), position lists, lists of position lists, or patterns. With `:>` the replacement is evaluated per match and sees the bound index.
- A position that does not exist is ignored; the first of several rules for one position wins. An association is addressed by key, and replacement there is replace-only (absent keys are not added).
- The legacy `ReplacePart[expr, new, pos]` and `ReplacePart[expr, new, pos, npos]` forms and the operator form `ReplacePart[rules][expr]` are supported. A LinkedList gives a new LinkedList, copying the untouched elements in chunks.
- Attributes: `Protected`.
