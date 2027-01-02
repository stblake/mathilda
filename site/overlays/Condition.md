### Worked examples

```mathematica
In[1]:= Cases[{1, 2, 3, 4, 5}, x_ /; x > 3]  (* A pattern with a test on the matched value *)
In[2]:= {1, 2, 3, 4} /. x_Integer /; EvenQ[x] :> 0
In[3]:= abs[x_] := -x /; x < 0; abs[x_] := x; {abs[-3], abs[4]}  (* A definition that applies only if the test gives True *)
In[4]:= abs[q]  (* The test q < 0 is undecided, so the next rule is used *)
In[5]:= Cases[{{1, 2}, {3, 1}, {2, 2}}, {x_, y_} /; x >= y]  (* A test on several parts *)
In[6]:= t = 0; MatchQ[{1}, {x_, y_} /; (t++; True)]; t  (* The test is not evaluated unless the pattern fits *)
In[7]:= MatchQ[{3, 5, 4}, {___, x_, y_, ___} /; x > y]  (* If the test fails, other ways to match are tried *)
In[8]:= ReplaceList[{1, 2, 3}, {___, y_, ___} /; y > 1 :> y]
In[9]:= div[x_, y_] := Module[{d = Quotient[x, y]}, d /; d > 0]; {div[7, 2], div[1, 2]}  (* Inside a Module the test can use a local value; the second call does not apply *)
In[10]:= Replace[7, {n_ /; n < 5 -> "small", _ -> "large"}]
In[11]:= FullForm[x_ /; x > 1]
In[12]:= Attributes[Condition]
```

### Notes

- `patt /; test` matches if `patt` does and `test`, with the pattern names replaced, evaluates to `True`. An undecided test counts as a failure.
- It can stand after a pattern, after the right-hand side of `:=` or `:>`, and at the end of a `Module`, `Block` or `With` that is such a right-hand side.
- A test on one value can often be written shorter as `x_?test`.
- The test sees only names that are already matched where it stands. Put a test on several parts after the whole pattern.
- Attributes: `HoldRest`, `Protected`.
