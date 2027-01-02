### Worked examples

```mathematica
In[1]:= MachineNumberQ[1.5]  (* A machine number *)
In[2]:= MachineNumberQ[3]  (* An exact integer is not one *)
In[3]:= MachineNumberQ[N[Pi, 30]]  (* Nor is an arbitrary-precision number *)
In[4]:= MachineNumberQ[1. + 2. I]  (* Both parts are machine numbers *)
In[5]:= MachineNumberQ[1 + 2 I]  (* Exact parts *)
In[6]:= MachineNumberQ[Exp[1000.]]  (* Too large for a double, so stored with a wider exponent *)
In[7]:= Exp[1000.]  (* The value is still there *)
In[8]:= MachineNumberQ[1.5 x]  (* Not a number *)
In[9]:= VectorQ[{1., 2.5, 3.}, MachineNumberQ]  (* Is a list ready for machine arithmetic? *)
```

### Notes

`MachineNumberQ[expr]` gives `True` if `expr` is a real or complex number held in hardware
double precision. Such numbers use the fast arithmetic and can be stored in packed arrays. A
machine result that leaves the range from `$MinMachineNumber` to `$MaxMachineNumber` is kept
as a 53-bit arbitrary-precision number, so the test also shows that a computation went out of
range.
