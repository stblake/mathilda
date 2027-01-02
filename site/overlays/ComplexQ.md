### Worked examples

```mathematica
In[1]:= ComplexQ[2 + 3 I]  (* A complex number has the head Complex *)
In[2]:= ComplexQ[2. + 3. I]  (* The parts may be approximate *)
In[3]:= ComplexQ[5]  (* An integer is not stored as a complex number *)
In[4]:= ComplexQ[2.]  (* A real number is not either *)
In[5]:= ComplexQ[I^2]  (* The argument is evaluated first, here to -1 *)
In[6]:= ComplexQ[a + b I]  (* A symbolic sum is not a number *)
In[7]:= Select[x /. Solve[x^4 == 1, x], ComplexQ]  (* The non-real fourth roots of unity *)
In[8]:= {ComplexQ[7], Element[7, Complexes]}  (* Representation and mathematical membership are different questions *)
```

### Notes

`ComplexQ[expr]` gives `True` if the value of `expr` has the head `Complex`, that is, if it is
a number stored with a real and an imaginary part. It says how a number is stored. To ask
whether something is a member of the complex numbers use `Element[expr, Complexes]`.
Quantities such as `Sqrt[-2]`, which are complex but symbolic, give `False`.
