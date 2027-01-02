### Worked examples

```mathematica
In[1]:= $MaxNumber  (* The largest number Mathilda can represent *)
In[2]:= $MaxNumber > $MaxMachineNumber  (* Far beyond the machine range *)
In[3]:= Head[$MaxNumber]  (* An approximate number *)
In[4]:= Log[10, $MaxNumber]  (* Its number of decimal digits before the point *)
In[5]:= N[10^400] < $MaxNumber  (* Too large for a machine number, but far inside this range *)
```

### Notes

`$MaxNumber` is the largest finite number that the arbitrary-precision type can hold at
machine precision. Numbers between `$MaxMachineNumber` and `$MaxNumber` are
arbitrary-precision numbers. A computation that passes even `$MaxNumber` gives `Overflow[]`
with the message `General::ovfl`.

Exact integers are not limited by it; their size is bounded by memory. In a build without
MPFR, `$MaxNumber` equals `$MaxMachineNumber`.
