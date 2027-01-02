# Condition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Condition[patt, test], written patt /; test`**

is a pattern that matches only if test gives True. lhs := rhs /; test is a definition that applies only if test gives True.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

A pattern with a test on the matched value

```mathematica
In[1]:= Cases[{1, 2, 3, 4, 5}, x_ /; x > 3]
Out[1]= {4, 5}
```

```mathematica
In[2]:= {1, 2, 3, 4} /. x_Integer /; EvenQ[x] :> 0
Out[2]= {1, 0, 3, 0}
```

A definition that applies only if the test gives True

```mathematica
In[3]:= abs[x_] := -x /; x < 0; abs[x_] := x; {abs[-3], abs[4]}
Out[3]= {3, 4}
```

The test q < 0 is undecided, so the next rule is used

```mathematica
In[4]:= abs[q]
Out[4]= q
```

A test on several parts

```mathematica
In[5]:= Cases[{{1, 2}, {3, 1}, {2, 2}}, {x_, y_} /; x >= y]
Out[5]= {{3, 1}, {2, 2}}
```

The test is not evaluated unless the pattern fits

```mathematica
In[6]:= t = 0; MatchQ[{1}, {x_, y_} /; (t++; True)]; t
Out[6]= 0
```

If the test fails, other ways to match are tried

```mathematica
In[7]:= MatchQ[{3, 5, 4}, {___, x_, y_, ___} /; x > y]
Out[7]= True
```

```mathematica
In[8]:= ReplaceList[{1, 2, 3}, {___, y_, ___} /; y > 1 :> y]
Out[8]= {2, 3}
```

Inside a Module the test can use a local value; the second call does not apply

```mathematica
In[9]:= div[x_, y_] := Module[{d = Quotient[x, y]}, d /; d > 0]; {div[7, 2], div[1, 2]}
Out[9]= {3, div[1, 2]}
```

```mathematica
In[10]:= Replace[7, {n_ /; n < 5 -> "small", _ -> "large"}]
Out[10]= "large"

In[11]:= FullForm[x_ /; x > 1]
Out[11]= Condition[Pattern[x, Blank[]], Greater[x, 1]]

In[12]:= Attributes[Condition]
Out[12]= {HoldRest, Protected}
```

## Implementation notes

**What it is.** `Condition[patt, test]`, written `patt /; test`, is a pattern object without a C handler. The attribute `HoldRest` keeps the test from being evaluated before there are values for the names in it.

**What reads it.** The matcher in `match.c` matches `patt` and runs the test as part of the continuation of the match. `eval_guard_true` inserts the current bindings into the test, evaluates it, and accepts only the symbol `True`. If the test fails the matcher goes back and looks for another assignment of the names, for example another division of a sequence. Nested conditions are tested from the inside out.

A condition on the right-hand side of a definition, also one at the end of `Module`, `With` or `Block`, is found when the rule is applied. If it fails, the rule counts as not matching and the next one is tried.

**Limits.** The test can be evaluated many times for one match, so it should be cheap and have no side effects. Attributes: `HoldRest`, `Protected`.

**Attributes:** `HoldRest`, `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_match_extensive.c`](https://github.com/stblake/mathilda/blob/main/tests/test_match_extensive.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- `patt /; test` matches if `patt` does and `test`, with the pattern names replaced, evaluates to `True`. An undecided test counts as a failure.
- It can stand after a pattern, after the right-hand side of `:=` or `:>`, and at the end of a `Module`, `Block` or `With` that is such a right-hand side.
- A test on one value can often be written shorter as `x_?test`.
- The test sees only names that are already matched where it stands. Put a test on several parts after the whole pattern.
- Attributes: `HoldRest`, `Protected`.
