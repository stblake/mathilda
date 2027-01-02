# HoldPattern

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HoldPattern[expr]`**

is equivalent to expr for pattern matching, but maintains expr in an unevaluated form.

<details>
<summary>Notes</summary>

HoldPattern has attributes {HoldAll, Protected}. The left-hand sides of rules and assignments are normally evaluated before being used for matching; wrap the LHS in HoldPattern to stop that evaluation (e.g. HoldPattern\[\_+\_\] -\> 0 matches any two-term sum, whereas \_+\_ -\> 0 would match a pattern simplified by Plus before the rule is applied). HoldPattern is removed by one layer of ReleaseHold.

</details>

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= HoldPattern[_+_] -> 0
Out[1]= HoldPattern[_ + _] -> 0

In[2]:= a + b /. HoldPattern[_+_] -> 0
Out[2]= 0

In[3]:= Cases[{a -> b, c -> d}, HoldPattern[a -> _]]
Out[3]= {a -> b}

In[4]:= MatchQ[a + b, HoldPattern[_+_]]
Out[4]= True
```

### Applications (10)

The argument is not evaluated

```mathematica
In[5]:= HoldPattern[1 + 1]
Out[5]= HoldPattern[1 + 1]
```

So a pattern can describe an unevaluated expression

```mathematica
In[6]:= Hold[1 + 1, 2] /. HoldPattern[1 + 1] -> x
Out[6]= Hold[x, 2]
```

A pattern is an expression too: this one evaluates to 2 _

```mathematica
In[7]:= {_ + _, HoldPattern[_ + _]}
Out[7]= {2 _, HoldPattern[_ + _]}
```

That is why only the held pattern matches a sum

```mathematica
In[8]:= {MatchQ[a + b, _ + _], MatchQ[a + b, HoldPattern[_ + _]]}
Out[8]= {False, True}
```

```mathematica
In[9]:= {a + b, c + d} /. HoldPattern[u_ + v_] -> u*v
Out[9]= {a b, c d}
```

Without HoldPattern the integral in the pattern would be evaluated

```mathematica
In[10]:= Integrate[f[x], x] /. HoldPattern[Integrate[e_, _]] :> e
Out[10]= f[x]
```

Definitions are stored with it

```mathematica
In[11]:= g[x_] := x^2; DownValues[g]
Out[11]= {HoldPattern[g[x_]] :> x^2}
```

ReleaseHold removes the wrapper

```mathematica
In[12]:= k = 7; {HoldPattern[k], ReleaseHold[HoldPattern[k]]}
Out[12]= {HoldPattern[k], 7}
```

```mathematica
In[13]:= Cases[Hold[If[a, 1], If[b, 2]], HoldPattern[If[c_, _]] :> c]
Out[13]= {a, b}

In[14]:= Attributes[HoldPattern]
Out[14]= {HoldAll, Protected}
```

## Implementation notes

**What it is.** `HoldPattern` is a wrapper without a C handler. The attribute table in `attr.c` gives it `HoldAll` and `Protected`; the first is all that is needed to keep the argument unevaluated.

**What reads it.** The matcher in `match.c` ignores the wrapper: a pattern `HoldPattern[p]` is matched as `p`. In an argument list `match_args_internal` removes the wrappers before it determines how many arguments each pattern can take, so a sequence such as `HoldPattern[__]` still matches several arguments.

`DownValues`, `OwnValues` and the related functions wrap the left-hand sides they return in `HoldPattern`, so that the rules can be looked at without being applied. An assignment to `DownValues[f]` accepts rules in this form. `ReleaseHold` treats it like `Hold`.

**Limits.** It is transparent only as part of a pattern. In the expression that is being matched it is an ordinary head. Attributes: `HoldAll`, `Protected`.

- Attributes: `{HoldAll, Protected}`.
- `HoldPattern[p]` is equivalent to `p` in the pattern matcher; the matcher transparently unwraps a single-argument `HoldPattern` before matching, including for the width of an argument (v0.6137): `{HoldPattern[__]}` matches `{1, 2}` and `{HoldPattern[({1} | {-1})..]}` matches `{{1}, {1}}`, as in the reference.
- Useful on the left-hand side of rules and assignments, because those positions are normally evaluated before being used for matching. Wrapping in `HoldPattern` stops that evaluation and preserves the literal pattern shape.
- `HoldPattern` is removed by one layer of `ReleaseHold`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [ReleaseHold](../../expression-information/ReleaseHold/)

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_assignment_and_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_assignment_and_rules.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)

## Notes & additional examples

### Notes

- `HoldPattern[patt]` matches the same expressions as `patt`, and keeps `patt` from being evaluated.
- It is needed on the left-hand side of a rule when the pattern would change by evaluation: `_ + _`, a call of a function with a definition, or a symbol with a value.
- In a definition it is rarely needed: `f[_ + _] := ...` keeps the pattern as it is written.
- `Verbatim` also turns off the meaning of `_`; `HoldPattern` does not.
- Attributes: `HoldAll`, `Protected`.
