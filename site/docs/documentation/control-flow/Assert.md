# Assert

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Assert[test]`**

issues the message Assert::asrtf if test does not evaluate to True; the result is Null. Assert\[test, tag\] names tag in the message (Assert::asrtfl). HoldAll.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A test that holds does nothing; the value is Null

```mathematica
In[1]:= {Assert[1 + 1 == 2], "done"}
Out[1]= {Null, "done"}
```

A test that fails issues Assert::asrtf, which Check catches

```mathematica
In[2]:= Quiet[Check[Assert[1 > 2], "failed"]]
Out[2]= "failed"
```

With a tag the message is Assert::asrtfl and names the tag

```mathematica
In[3]:= Quiet[Check[Assert[1 > 2, "sizes"], "failed"]]
Out[3]= "failed"
```

A test that stays undecided fails too

```mathematica
In[4]:= Quiet[Check[Assert[y > 0], "not known to be true"]]
Out[4]= "not known to be true"
```

Checking an argument

```mathematica
In[5]:= root[x_] := (Assert[x >= 0, "root"]; Sqrt[x]); root[9]
Out[5]= 3
```

The message is a warning: the computation goes on

```mathematica
In[6]:= Quiet[root[-4]]
Out[6]= 2*I
```

Check turns it into a failure

```mathematica
In[7]:= strictRoot[x_] := Check[root[x], $Failed]; Quiet[{strictRoot[9], strictRoot[-4]}]
Out[7]= {3, $Failed}
```

Checking an intermediate result

```mathematica
In[8]:= m = {{2, 1}, {1, 1}}; inv = Inverse[m]; Assert[m.inv == IdentityMatrix[2]]; inv
Out[8]= {{1, -1}, {-1, 2}}
```

```mathematica
In[9]:= Attributes[Assert]
Out[9]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_assert` receives the test held. It evaluates a copy and compares the result with the symbol `True`. For any other result, including a comparison that stays symbolic, it converts the original, unevaluated test to text and issues the message `Assert::asrtf`, or `Assert::asrtfl` with the tag when there is a second argument. The messages go through `mth_message`, so `Quiet` silences them and `Check` sees them. The value is `Null` in both cases. With no argument or more than two, an argument-count message is issued and the call stays unevaluated.

**Data structures.** None beyond the printed form of the test.

**Complexity / limits.** The cost is that of evaluating the test, and it is paid every time. The function does not stop the evaluation that contains it. Because the test is held, the message shows the condition as written, for example `x >= 0`, and not the values that made it fail. Attributes: `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Null](../../control-flow/Null/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `Assert[test]` evaluates `test`. If the result is not exactly `True` it issues `Assert::asrtf`, which shows the test as it was written. `Assert[test, tag]` issues `Assert::asrtfl`, which shows the tag too.
- The value is always `Null`, and the evaluation continues. Use `Check`, or `If` with `Throw` or `Abort`, to stop.
- Assertions are always active; there is no switch that turns them off.
- Attributes: `HoldAll`, `Protected`.
