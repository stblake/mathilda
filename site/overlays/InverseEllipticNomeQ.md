### Worked examples

```mathematica
In[1]:= InverseEllipticNomeQ[0.05]
In[2]:= (EllipticTheta[2, 0, 0.05]/EllipticTheta[3, 0, 0.05])^4  (* The theta quotient that defines it *)
In[3]:= EllipticNomeQ[InverseEllipticNomeQ[0.05]]
In[4]:= InverseEllipticNomeQ[0]
In[5]:= N[InverseEllipticNomeQ[1/20], 30]
In[6]:= InverseEllipticNomeQ[{0., 0.01, 0.05, 0.2}]
In[7]:= InverseEllipticNomeQ[N[Exp[-Pi]]]  (* The lemniscatic case, m = 1/2 *)
In[8]:= InverseEllipticNomeQ[0.001]/0.001  (* Close to 16 q for small q *)
In[9]:= InverseEllipticNomeQ[-0.05]  (* A negative nome gives a negative parameter *)
In[10]:= InverseEllipticNomeQ[0.05 I]
In[11]:= N[InverseEllipticNomeQ[Exp[-Pi Sqrt[2]]], 20] - N[(Sqrt[2] - 1)^2, 20] // Chop[#, 10^-15] &  (* The singular value for a period ratio of Sqrt[2] *)
```

### Notes

`InverseEllipticNomeQ[q]` is the **parameter** `m = k^2` whose nome is `q`. It is defined for `|q| < 1` and equals the modular lambda function at `tau`, where `q = Exp[I Pi tau]`.

- For real `0 <= q < 1` the value lies in `0 <= m < 1`.
- Use arguments inside the unit disc only. The defining series diverge outside it.
- An exact nonzero `q` stays symbolic, even `Exp[-Pi]`, whose value is `1/2`. Use `N` for the number.
- See also: `EllipticNomeQ`, `EllipticTheta`, `KleinInvariantJ`.
