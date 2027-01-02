### Worked examples

```mathematica
In[1]:= IntegerQ[5]  (* An integer *)
In[2]:= IntegerQ[2^200]  (* Integers of any size count *)
In[3]:= IntegerQ[5.]  (* An approximate number is not an integer, whatever its value *)
In[4]:= IntegerQ[6/3]  (* The argument is evaluated first, here to 2 *)
In[5]:= IntegerQ[x]  (* A symbol is not an explicit integer, so the answer is False *)
In[6]:= f[n_?IntegerQ] := n!; {f[5], f[5/2]}  (* Restricting a definition to integers *)
In[7]:= Select[Range[30], IntegerQ[Sqrt[#]] &]  (* The perfect squares *)
In[8]:= Select[Range[5, 13], IntegerQ[(2^# - 2)/#] &]  (* Fermat's test for primes *)
In[9]:= {IntegerQ[n], Element[n, Integers]}  (* Element leaves an undecided question open *)
```

### Notes

`IntegerQ[expr]` gives `True` if `expr` is an explicit integer and `False` otherwise; it never
stays unevaluated for one argument. It tests the form of the value, so assumptions such as
`Element[n, Integers]` have no effect on it. In a pattern, `n_Integer` accepts the same
expressions as `n_?IntegerQ` without calling a function.
