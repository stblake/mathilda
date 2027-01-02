### Worked examples

```mathematica
In[1]:= EvenQ[4]  (* An even integer *)
In[2]:= EvenQ[7]  (* An odd one *)
In[3]:= Map[EvenQ, {0, -2, 3}]  (* Test each element of a list *)
In[4]:= EvenQ[2^100]  (* Integers of any size *)
In[5]:= EvenQ[4.]  (* An approximate number is not an integer *)
In[6]:= EvenQ[2 n]  (* A symbolic expression is not an explicit integer, so False *)
In[7]:= Select[Table[Fibonacci[k], {k, 1, 15}], EvenQ]  (* The even Fibonacci numbers *)
In[8]:= collatz[n_] := If[EvenQ[n], n/2, 3 n + 1]; NestWhileList[collatz, 6, # > 1 &]  (* A rule that depends on parity *)
In[9]:= GroupBy[Range[6], EvenQ]  (* Split a list by parity *)
```

### Notes

`EvenQ[expr]` gives `True` if `expr` is an explicit even integer and `False` for everything
else. `EvenQ[x]` being `False` therefore does not mean that `OddQ[x]` is `True`: for a symbol
both are `False`.
