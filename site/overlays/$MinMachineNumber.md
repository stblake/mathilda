### Worked examples

```mathematica
In[1]:= $MinMachineNumber  (* The smallest positive normalised machine number *)
In[2]:= $MinMachineNumber == 2^-1022  (* A power of two *)
In[3]:= MachineNumberQ /@ {$MinMachineNumber, $MinMachineNumber/2}  (* Halving leaves the normalised range *)
In[4]:= $MinMachineNumber/2 > 0  (* The quotient is not rounded to zero *)
In[5]:= Log[$MinMachineNumber]  (* Exp of anything smaller is not a machine number *)
```

### Notes

`$MinMachineNumber` is the smallest positive double with a full 53-bit significand. A result
that is smaller is kept as an arbitrary-precision number with the same precision and a wider
exponent range, down to `$MinNumber`, so gradual loss of digits does not happen.
