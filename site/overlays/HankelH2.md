### Worked examples

```mathematica
In[1]:= HankelH2[0, 1.]
In[2]:= BesselJ[0, 1.] - I BesselY[0, 1.]  (* The definition *)
In[3]:= HankelH2[0, 1.] - Conjugate[HankelH1[0, 1.]] // Chop  (* The conjugate of the first kind, for real order and real z > 0 *)
In[4]:= N[HankelH2[2, 3], 30]
In[5]:= HankelH2[1, 0]  (* A singularity at the origin *)
In[6]:= HankelH2[{0, 1, 2}, 1.]
In[7]:= FunctionExpand[HankelH2[1/2, x]]
In[8]:= HankelH2[1, 1. - 30. I]  (* Small in the lower half plane, and still accurate *)
In[9]:= BesselJ[1, 1. - 30. I] - I BesselY[1, 1. - 30. I]  (* The difference of the two parts cancels completely there *)
In[10]:= D[HankelH2[n, x], x]
In[11]:= HankelH1[1, 2.] HankelH2[0, 2.] - HankelH1[0, 2.] HankelH2[1, 2.]  (* A cross product with a simple value *)
In[12]:= -4 I/(Pi 2.)
```

### Notes

`HankelH2[n, z]` is the Hankel function of the second kind, `BesselJ[n, z] - I BesselY[n, z]`. With the time factor `Exp[-I w t]` it describes incoming cylindrical waves; with `Exp[I w t]`, usual in engineering, outgoing ones.

- It decays like `Exp[-I z]` in the lower half plane. The branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` writes half-integer orders in elementary functions.
- See also: `HankelH1`, `BesselJ`, `BesselY`, `SphericalHankelH2`.
