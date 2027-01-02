### Worked examples

```mathematica
In[1]:= Quiet[Get["/tmp/mathilda_no_such_file.m"]]  (* Reading a file that does not exist *)
In[2]:= Quiet[OpenRead["/tmp/mathilda_no_such_file"]] === $Failed  (* Testing for failure *)
In[3]:= Quiet[ToExpression["1 +"]]  (* Text with a syntax error *)
In[4]:= Quiet[Check[1/0, $Failed]]  (* Your own code can use it in the same way *)
In[5]:= inverse[0] = $Failed; inverse[x_] := 1/x; inverse /@ {2, 0, 5}
In[6]:= DeleteCases[inverse /@ {2, 0, 5}, $Failed]  (* Keeping the results that worked *)
In[7]:= $Failed + 1  (* It is an ordinary symbol and does not stop a computation *)
In[8]:= Attributes[$Failed]
```

### Notes

- `$Failed` is a symbol without a value. A function returns it when it could not do its work; a message usually says why.
- This differs from a call that stays unevaluated, which means that no rule applied to the arguments.
- Test for it with `===`. The comparison `== $Failed` stays unevaluated for symbolic results.
- Attributes: `Protected`.
