# PatternTest

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PatternTest[patt, test], written patt?test`**

is a pattern that matches patt when test applied to each matched expression gives True.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The pattern must match and the test must give True

```mathematica
In[1]:= Cases[{1, "a", 2, x}, _?NumberQ]
Out[1]= {1, 2}
```

A pure function needs parentheses

```mathematica
In[2]:= Cases[Range[10], _?(# > 7 &)]
Out[2]= {8, 9, 10}
```

Undecided is not True, so root[z] stays as well

```mathematica
In[3]:= root[n_?Positive] := Sqrt[n]; {root[4], root[-4], root[z]}
Out[3]= {2, root[-4], root[z]}
```

For a sequence the test is applied to each element

```mathematica
In[4]:= MatchQ[{2, 4, 6}, {__?EvenQ}]
Out[4]= True
```

The test is called only for the two elements that match the pattern

```mathematica
In[5]:= c = 0; test[x_] := (c++; x > 2); {Cases[{1, a, 3, b}, _Integer?test], c}
Out[5]= {{3}, 2}
```

```mathematica
In[6]:= fact[0] = 1; fact[n_Integer?Positive] := n fact[n - 1]; {fact[5], fact[-1]}
Out[6]= {120, fact[-1]}

In[7]:= Count[{1, 2, 3, 4}, _?OddQ]
Out[7]= 2
```

Keeping the elements that contain x

```mathematica
In[8]:= DeleteCases[{x^2, y^2, x y, 3}, _?(FreeQ[#, x] &)]
Out[8]= {x^2, x y}
```

A test on two parts together needs a condition

```mathematica
In[9]:= Cases[{{1, 2}, {3, 1}}, {a_, b_} /; a < b]
Out[9]= {{1, 2}}
```

```mathematica
In[10]:= FullForm[x_?EvenQ]
Out[10]= PatternTest[Pattern[x, Blank[]], EvenQ]

In[11]:= Attributes[PatternTest]
Out[11]= {HoldRest, Protected}
```

## Implementation notes

**What it is.** `PatternTest[p, test]`, written `p?test`, is a pattern object without a C handler. The attribute `HoldRest` keeps the test function as it was written.

**What reads it.** `match_internal_impl` in `match.c` matches `p` first. Only if that succeeds, `apply_pattern_test` builds `test[expression]`, evaluates it, and accepts only the symbol `True`; then the match continues with the rest of the pattern. If `p` stands for a sequence, `match_args_internal` applies the test to each element of the run, and a run stops being possible at the first element that fails.

For common tests such as `IntegerQ` or `NumberQ` the call is an ordinary evaluation as well, so a user definition or a pure function can be used in the same way.

**Limits.** One evaluation per candidate. During backtracking the same element may be tested more than once, so the test should have no side effects. Attributes: `HoldRest`, `Protected`.

**Attributes:** `HoldRest`, `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_print.c`](https://github.com/stblake/mathilda/blob/main/tests/test_print.c)

## Notes & additional examples

### Notes

- `p?test` matches what `p` matches if `test[expression]` gives `True`.
- `?` binds very tightly, so write `_?(# > 7 &)`. `x_?EvenQ` is `(x_)?EvenQ`.
- The test gets the matched expression only. For a test that uses several names write `patt /; test`.
- A head is checked faster with `_h` than with a test.
- Attributes: `HoldRest`, `Protected`.
