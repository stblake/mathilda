### Worked examples

```mathematica
In[1]:= MachineIntegerQ[5]  (* Fits in a 64-bit word *)
In[2]:= MachineIntegerQ /@ {2^63 - 1, 2^63}  (* The largest machine integer and the next one *)
In[3]:= MachineIntegerQ /@ {-2^63, -2^63 - 1}  (* The lower limit *)
In[4]:= {IntegerQ[2^100], MachineIntegerQ[2^100]}  (* A large integer is an integer, but not a machine integer *)
In[5]:= MachineIntegerQ[3.]  (* A real number is not an integer *)
In[6]:= MachineIntegerQ[2^100 - 2^100 + 7]  (* A result that fits is stored as a machine integer again *)
In[7]:= NestWhile[# + 1 &, 1, MachineIntegerQ[#!] &]  (* The first factorial that needs more than 64 bits *)
In[8]:= MachineIntegerQ[n]  (* A symbol gives False *)
```

### Notes

`MachineIntegerQ[expr]` gives `True` if `expr` is an integer between `-2^63` and `2^63 - 1`,
which Mathilda stores in one machine word. Larger integers are stored with GMP; arithmetic
switches between the two by itself, so results are always exact. The test is useful for
predicting speed, because packed integer lists hold only machine integers.
