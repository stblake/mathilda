### Worked examples

```mathematica
In[1]:= $MinNumber  (* The smallest positive number Mathilda can represent *)
In[2]:= 0 < $MinNumber < $MinMachineNumber  (* Far below the machine range *)
In[3]:= Head[$MinNumber]  (* An approximate number *)
In[4]:= Log[10, $MinNumber]  (* Its decimal exponent *)
In[5]:= N[10^-400] > $MinNumber  (* Too small for a machine number, but far inside this range *)
```

### Notes

`$MinNumber` is the smallest positive number that the arbitrary-precision type can hold at
machine precision. A nonzero result that is smaller in magnitude gives `Underflow[]` with the
message `General::unfl`; it is not replaced by zero. In a build without MPFR, `$MinNumber`
equals `$MinMachineNumber`.
