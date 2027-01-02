# OptionQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OptionQ[e]`**

gives True if e is a rule or delayed rule with a symbol or string name, or a possibly nested list of such rules ({} included), and False otherwise. Typical use: f\[x\_, opts\_\_\_?OptionQ\] := ...

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A rule or delayed rule whose name is a symbol or a string

```mathematica
In[1]:= {OptionQ[a -> 1], OptionQ[b :> 2], OptionQ["s" -> 2]}
Out[1]= {True, True, True}
```

Lists of such rules, nested lists and the empty list qualify

```mathematica
In[2]:= {OptionQ[{a -> 1, b -> 2}], OptionQ[{{a -> 1}, b -> 2}], OptionQ[{}]}
Out[2]= {True, True, True}
```

A bare symbol, a numeric name or a stray element does not

```mathematica
In[3]:= {OptionQ[x], OptionQ[1 -> 2], OptionQ[{a -> 1, 3}]}
Out[3]= {False, False, False}
```

Picking the options out of mixed arguments

```mathematica
In[4]:= Select[{a -> 1, 2, {b :> 3}, c}, OptionQ]
Out[4]= {a -> 1, {b :> 3}}
```

The usual place: the second call does not match

```mathematica
In[5]:= fo[x_, opts___?OptionQ] := {x, {opts}}; {fo[1, a -> 2, b -> 3], fo[1, 2]}
Out[5]= {{1, {a -> 2, b -> 3}}, fo[1, 2]}
```

The argument is evaluated first, so this is the rule 3 -> 1

```mathematica
In[6]:= size = 3; OptionQ[size -> 1]
Out[6]= False
```

```mathematica
In[7]:= OptionQ[Options[NIntegrate]]
Out[7]= True
```

An association is not a list of rules

```mathematica
In[8]:= OptionQ[<|a -> 1|>]
Out[8]= False
```

Defaults supplied by a second replacement

```mathematica
In[9]:= plotSize[opts___?OptionQ] := "Size" /. {opts} /. {"Size" -> 10}; {plotSize[], plotSize["Size" -> 20]}
Out[9]= {10, 20}
```

## Implementation notes

**Algorithm.** `builtin_optionq` asks `options_is_option_arg` about its argument, which has been evaluated in the usual way. A `Rule` or `RuleDelayed` passes if its left-hand side is a symbol or a string. A `List` passes if every element passes, so nested lists and the empty list qualify. Everything else, including an association, gives `False`. With a number of arguments other than one a message about the argument count is issued and the call stays unevaluated.

Only the form of the expression is checked. Whether a function knows an option of that name is not looked up.

**Data structures.** None: the argument is read in place.

**Complexity / limits.** Linear in the number of rules, and recursive in the depth of nested lists. Because the argument is evaluated first, a symbol with a value as an option name is replaced by this value; a rule with a number on the left is then no option. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Rule](../../assignment-and-rules/Rule/), [RuleDelayed](../../assignment-and-rules/RuleDelayed/), [Cases](../../data-structures/Cases/), [Level](../../structural-manipulation/Level/), [Count](../../data-structures/Count/), [Association](../../data-structures/Association/)

- Source: [`src/options_builtin.c`](https://github.com/stblake/mathilda/blob/main/src/options_builtin.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_issue_146.c`](https://github.com/stblake/mathilda/blob/main/tests/test_issue_146.c)
- Tests: [`tests/test_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_options.c)

## Notes & additional examples

### Notes

- `OptionQ[e]` is `True` for a `Rule` or `RuleDelayed` whose left-hand side is a symbol or a string, and for a list, nested to any depth and possibly empty, of such rules. Otherwise it is `False`.
- It is the usual test in `opts___?OptionQ`. In new code `OptionsPattern[]` with `OptionValue` does the same job and looks up the defaults as well.
- Attributes: `Protected`.
