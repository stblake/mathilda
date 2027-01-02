### Worked examples

```mathematica
In[1]:= $PrePrint = (NumberForm[#, 3] &); $PrePrint[N[Pi]]  (* For a result 3.14159 the session displays the value of this call *)
In[2]:= $PrePrint = (If[ListQ[#] && Length[#] > 5, {Length[#], "elements"}, #] &); {$PrePrint[{1, 2}], $PrePrint[Range[100]]}  (* Long lists are only counted *)
In[3]:= $PrePrint = MatrixForm; $PrePrint[{{1, 2}, {3, 4}}]  (* A common choice *)
In[4]:= $PrePrint =.; $PrePrint[1/3]  (* Without a value it is an inert symbol, and the session skips the step *)
```

### Notes

- If `$PrePrint` has a value, an interactive session evaluates `$PrePrint[result]` just before it displays a result, and shows what comes out.
- `Out[n]` keeps the original result, so the wrapper does not get into later computations. That is the difference from `$Post`.
- The hook acts only in an interactive session. The examples above therefore write out the call that the session makes. In the session below, `%3` still has all its digits:

```text
In[1]:= $PrePrint = (NumberForm[#, 3] &)
Out[1]= #1 &

In[2]:= N[Pi]
Out[2]= 3.14

In[3]:= 2 %
Out[3]= 6.28

In[4]:= $PrePrint =.

In[5]:= %3
Out[5]= 6.28319
```
