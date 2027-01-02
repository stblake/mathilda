### Worked examples

```mathematica
In[1]:= {Assert[1 + 1 == 2], "done"}  (* A test that holds does nothing; the value is Null *)
In[2]:= Quiet[Check[Assert[1 > 2], "failed"]]  (* A test that fails issues Assert::asrtf, which Check catches *)
In[3]:= Quiet[Check[Assert[1 > 2, "sizes"], "failed"]]  (* With a tag the message is Assert::asrtfl and names the tag *)
In[4]:= Quiet[Check[Assert[y > 0], "not known to be true"]]  (* A test that stays undecided fails too *)
In[5]:= root[x_] := (Assert[x >= 0, "root"]; Sqrt[x]); root[9]  (* Checking an argument *)
In[6]:= Quiet[root[-4]]  (* The message is a warning: the computation goes on *)
In[7]:= strictRoot[x_] := Check[root[x], $Failed]; Quiet[{strictRoot[9], strictRoot[-4]}]  (* Check turns it into a failure *)
In[8]:= m = {{2, 1}, {1, 1}}; inv = Inverse[m]; Assert[m.inv == IdentityMatrix[2]]; inv  (* Checking an intermediate result *)
In[9]:= Attributes[Assert]
```

### Notes

- `Assert[test]` evaluates `test`. If the result is not exactly `True` it issues `Assert::asrtf`, which shows the test as it was written. `Assert[test, tag]` issues `Assert::asrtfl`, which shows the tag too.
- The value is always `Null`, and the evaluation continues. Use `Check`, or `If` with `Throw` or `Abort`, to stop.
- Assertions are always active; there is no switch that turns them off.
- Attributes: `HoldAll`, `Protected`.
