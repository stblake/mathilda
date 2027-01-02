### Worked examples

```mathematica
In[1]:= $MaxMachineNumber  (* The largest finite machine number *)
In[2]:= $MaxMachineNumber == (2 - 2^-52) 2^1023  (* All 53 significand bits set, at the largest exponent *)
In[3]:= MachineNumberQ /@ {$MaxMachineNumber, 2 $MaxMachineNumber}  (* Doubling leaves the machine range *)
In[4]:= 2 $MaxMachineNumber  (* The result is kept, as a number with a wider exponent *)
In[5]:= Log[$MaxMachineNumber]  (* Exp of anything larger is not a machine number *)
```

### Notes

`$MaxMachineNumber` is the largest finite IEEE double. A machine computation whose result is
larger does not become infinite: the result is stored as an arbitrary-precision number with
the same 53-bit precision and a much wider exponent range, up to `$MaxNumber`. Such a number
makes `MachineNumberQ` give `False` and no longer uses the fast machine arithmetic.
