### Worked examples

```mathematica
In[1]:= $MachinePrecision  (* Decimal digits carried by a machine number *)
In[2]:= $MachinePrecision == 53 Log[10., 2]  (* A double has a 53-bit significand *)
In[3]:= Precision[1.5]  (* The precision of a machine number is shown as a symbol *)
In[4]:= N[MachinePrecision]  (* Its numerical value is this constant *)
In[5]:= Precision[N[Pi, MachinePrecision]]  (* The symbol asks for a machine number *)
```

### Notes

`$MachinePrecision` is a number, `53 Log[10, 2]`, about 15.95. The symbol
`MachinePrecision`, without the dollar sign, is what `Precision` returns for a machine
number and what `WorkingPrecision` accepts as a request for machine arithmetic. Use the
symbol to choose machine arithmetic, and the number when you need to compute with the digit
count.
