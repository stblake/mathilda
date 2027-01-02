### Worked examples

```mathematica
In[1]:= InexactNumberQ[1.5]  (* A machine number is approximate *)
In[2]:= InexactNumberQ[N[Pi, 30]]  (* So is an arbitrary-precision number *)
In[3]:= InexactNumberQ[1/3]  (* A rational number is exact *)
In[4]:= InexactNumberQ[2. + 3 I]  (* One approximate part is enough *)
In[5]:= InexactNumberQ[2 + 3 I]  (* Both parts are exact *)
In[6]:= InexactNumberQ[Pi]  (* Exact, and a symbol rather than a number *)
In[7]:= InexactNumberQ[1.5 x]  (* A product with a symbol is not a number *)
In[8]:= FreeQ[{1, 2/3, 0.5 x}, _?InexactNumberQ]  (* Does an expression contain only exact numbers? *)
In[9]:= {InexactNumberQ[#], ExactNumberQ[#]} & /@ {2, 2., x}  (* Opposites for numbers, both False otherwise *)
```

### Notes

`InexactNumberQ[expr]` gives `True` if `expr` is a number with at least one approximate part.
Exact numbers and everything that is not an explicit number give `False`. For numbers it is
the opposite of `ExactNumberQ`. The related test `MachineNumberQ` accepts only machine
numbers.
