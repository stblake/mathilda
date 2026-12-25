# OptionQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OptionQ[e]`**

gives True if e is a rule or delayed rule with a symbol or string name, or a possibly nested list of such rules ({} included), and False otherwise. Typical use: f\[x\_, opts\_\_\_?OptionQ\] := ...

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A rule or delayed rule with a symbol or string name

```mathematica
In[1]:= {OptionQ[a -> 1], OptionQ[b :> 2], OptionQ["s" -> 2]}
Out[1]= {True, True, True}
```

Nested lists of option rules, and the empty list, qualify

```mathematica
In[2]:= {OptionQ[{a -> 1, b -> 2}], OptionQ[{{a -> 1}, b -> 2}], OptionQ[{}]}
Out[2]= {True, True, True}
```

A bare symbol, a numeric left-hand side or a stray element do not

```mathematica
In[3]:= {OptionQ[x], OptionQ[1 -> 2], OptionQ[{a -> 1, 3}]}
Out[3]= {False, False, False}
```

The classic use: a trailing option sequence in a definition

```mathematica
In[4]:= fo[x_, opts___?OptionQ] := {x, {opts}}; {fo[1, a -> 2, b -> 3], fo[1, 2]}
Out[4]= {{1, {a -> 2, b -> 3}}, fo[1, 2]}
```

## Implementation notes

**Algorithm.** `builtin_optionq` calls the recursive `is_option_item`: `True` if the argument passes `is_option_rule` (a `Rule`/`RuleDelayed` with a symbol or string name), or is a `List` every element of which is itself an option item (so nested and empty lists qualify). Anything else is `False`. A wrong argument count goes through `builtin_arg_error`.

**Data structures.** No allocation beyond the result symbol; the walk reads the argument in place.

**Complexity / limits.** O(size of the argument), recursive in the list nesting depth.

**Attributes:** `Protected`.

## References

**See also:** [Rule](../../assignment-and-rules/Rule/), [RuleDelayed](../../assignment-and-rules/RuleDelayed/), [Cases](../../data-structures/Cases/), [Level](../../structural-manipulation/Level/), [Count](../../data-structures/Count/), [Association](../../data-structures/Association/)

- Source: [`src/options_builtin.c`](https://github.com/stblake/mathilda/blob/main/src/options_builtin.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_issue_146.c`](https://github.com/stblake/mathilda/blob/main/tests/test_issue_146.c)
- Tests: [`tests/test_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_options.c)

## Notes & additional examples

### Notes

- `OptionQ[e]` is `True` for a `Rule` or `RuleDelayed` whose name is a symbol or string, and for a list (nested to any depth, empty included) of such rules; otherwise `False`.
- It is the usual test in `opts___?OptionQ`. For new code, `OptionsPattern[]` with `OptionValue` is the richer mechanism.
- Attributes: `Protected`.
