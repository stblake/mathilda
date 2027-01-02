# RuleDelayed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

lhs :\> rhs or RuleDelayed\[lhs, rhs\] represents a delayed rewrite rule: rhs is held and evaluated only each time the rule fires, after the pattern bindings on lhs are substituted into rhs.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The right-hand side is computed for each match

```mathematica
In[1]:= {1, 2, 3} /. n_Integer :> n^2
Out[1]= {1, 4, 9}
```

It is evaluated again every time the rule is used

```mathematica
In[2]:= k = 0; {x, x, x} /. x :> ++k
Out[2]= {1, 2, 3}
```

With -> it was evaluated once, when the rule was made

```mathematica
In[3]:= k = 0; {x, x, x} /. x -> ++k
Out[3]= {1, 1, 1}
```

The unevaluated right-hand side goes into a held expression as it is

```mathematica
In[4]:= {Hold[a] /. a -> 1 + 1, Hold[a] /. a :> 1 + 1}
Out[4]= {Hold[2], Hold[1 + 1]}
```

A value of the pattern name spoils -> but not :>

```mathematica
In[5]:= n = 5; {{2, 3} /. n_ -> n + 1, {2, 3} /. n_ :> n + 1}
Out[5]= {6, {3, 4}}
```

```mathematica
In[6]:= {f[1], f[2], f[3]} /. f[m_] :> m!
Out[6]= {1, 2, 6}
```

In a list of rules the first that fits is used

```mathematica
In[7]:= {f[1], f[2]} /. {f[m_] /; m > 1 :> "big", f[m_] :> m}
Out[7]= {1, "big"}
```

The constant 1 is not a power of x and stays

```mathematica
In[8]:= x^4 + 3 x^2 + 1 /. x^p_ :> x^(p + 1)/(p + 1)
Out[8]= 1 + x^3 + 1/5 x^5
```

```mathematica
In[9]:= "abc" /. s_String :> StringReverse[s]
Out[9]= "cba"
```

Other functions take delayed rules too

```mathematica
In[10]:= Cases[{{1, 2}, {3, 4}}, {a_, b_} :> a + b]
Out[10]= {3, 7}
```

```mathematica
In[11]:= FullForm[a :> b]
Out[11]= RuleDelayed[a, b]

In[12]:= Attributes[RuleDelayed]
Out[12]= {HoldRest, Protected, SequenceHold}
```

## Implementation notes

**What it is.** `RuleDelayed[lhs, rhs]`, written `lhs :> rhs`, is an ordinary expression without a C handler. The attribute table gives it `HoldRest`, `SequenceHold` and `Protected`: the left-hand side is evaluated when the rule is built, and the right-hand side is not.

**What reads it.** The functions of `replace.c` recognise a rule by its head (`is_rule`) and remember whether it is delayed. They match the left-hand side with the pattern matcher. At each match a fresh copy of the right-hand side is made, in which the pattern names are replaced by the matched expressions. This copy is put in the place of the matched part and is evaluated as part of the result. For `Rule` the steps are the same, and the difference is only that its right-hand side had been evaluated before.

A right-hand side of the form `body /; test` is used only if the test gives `True` for the current match; otherwise the rule counts as not matching. Definitions made with `:=` are listed by `DownValues` as delayed rules.

**Limits.** The right-hand side is evaluated once per match, so an expensive constant should be computed beforehand. Attributes: `HoldRest`, `Protected`, `SequenceHold`.

**Attributes:** `HoldRest`, `Protected`, `SequenceHold`.

## References

- Source: [`src/replace.c`](https://github.com/stblake/mathilda/blob/main/src/replace.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)

## Notes & additional examples

### Notes

- `lhs :> rhs` is `RuleDelayed[lhs, rhs]`. The left-hand side is evaluated when the rule is written. The right-hand side is held; it is evaluated after each match, with the pattern names replaced by what they matched.
- Use `:>` when the right-hand side computes something from the match or has a side effect, and `->` when it is a fixed value.
- `lhs :> rhs /; test` uses the rule only when `test` gives `True`.
- Attributes: `HoldRest`, `Protected`, `SequenceHold`.
