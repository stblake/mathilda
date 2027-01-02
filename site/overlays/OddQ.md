### Worked examples

```mathematica
In[1]:= OddQ[7]  (* An odd integer *)
In[2]:= OddQ[4]  (* An even one *)
In[3]:= OddQ[-3]  (* The sign does not matter *)
In[4]:= OddQ[3^50]  (* Integers of any size *)
In[5]:= OddQ[7.]  (* An approximate number is not an integer *)
In[6]:= {OddQ[k], EvenQ[k]}  (* A symbol is neither *)
In[7]:= Count[Table[Binomial[12, k], {k, 0, 12}], _?OddQ]  (* Odd entries in a row of Pascal's triangle *)
In[8]:= Select[Range[60], OddQ[DivisorSigma[0, #]] &]  (* Only squares have an odd number of divisors *)
In[9]:= power[b_, 0] := 1; power[b_, e_?OddQ] := b power[b, e - 1]; power[b_, e_] := power[b^2, e/2]; power[3, 13]  (* Binary powering *)
```

### Notes

`OddQ[expr]` gives `True` if `expr` is an explicit odd integer and `False` for everything else,
including symbols and approximate numbers. It is not the negation of `EvenQ`: both give
`False` for anything that is not an integer.
