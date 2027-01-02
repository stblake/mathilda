### Worked examples

```mathematica
In[1]:= ClebschGordan[{1/2, 1/2}, {1/2, -1/2}, {1, 0}]  (* Two spins 1/2 in the triplet state *)
In[2]:= {ClebschGordan[{1/2, 1/2}, {1/2, -1/2}, {0, 0}], ClebschGordan[{1/2, -1/2}, {1/2, 1/2}, {0, 0}]}  (* The singlet is antisymmetric *)
In[3]:= ClebschGordan[{1, 0}, {1, 0}, {2, 0}]
In[4]:= ClebschGordan[{3/2, 1/2}, {1, 0}, {5/2, 1/2}]
In[5]:= ClebschGordan[{1, 1}, {1, 1}, {2, 1}]  (* Zero, since m is not m1 + m2 *)
In[6]:= ClebschGordan[{1, 0}, {1, 0}, {1, 0}]  (* Zero by symmetry, though the selection rules hold *)
In[7]:= c = Table[ClebschGordan[{1, m}, {1, -m}, {j, 0}], {j, 0, 2}, {m, -1, 1}]
In[8]:= c . Transpose[c]  (* The change of basis is orthogonal *)
In[9]:= Sum[ClebschGordan[{1, m}, {1/2, 1/2 - m}, {3/2, 1/2}]^2, {m, 0, 1}]  (* Probabilities add to 1 *)
In[10]:= N[ClebschGordan[{10, 3}, {8, -2}, {12, 1}], 20]
In[11]:= ClebschGordan[{j, m}, {1/2, 1/2}, {1, 1}]  (* Symbolic entries stay *)
```

### Notes

`ClebschGordan[{j1, m1}, {j2, m2}, {j, m}]` is the coefficient `<j1 m1 j2 m2 | j m>` that expresses a state of total angular momentum `j` in the product basis. The phases follow Condon and Shortley, so all coefficients are real and `<j1 j1 j2 (j - j1) | j j>` is not negative.

- All six numbers must be exact integers or half-integers. The result is an exact square root of a rational number.
- The value is 0 when `m != m1 + m2`, when `j` is outside `Abs[j1 - j2] <= j <= j1 + j2`, when some `Abs[m]` exceeds its `j`, or when a number is not an integer or half-integer of the right kind. No message is given.
- Inexact numbers such as `0.5` are not accepted and leave the call unevaluated.
- See also: `SphericalHarmonicY`.
