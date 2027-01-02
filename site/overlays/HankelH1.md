### Worked examples

```mathematica
In[1]:= HankelH1[0, 1.]
In[2]:= BesselJ[0, 1.] + I BesselY[0, 1.]  (* The definition *)
In[3]:= N[HankelH1[1, 2], 30]
In[4]:= HankelH1[0, 0]  (* A singularity at the origin *)
In[5]:= HankelH1[{0, 1, 2}, 1.]
In[6]:= {HankelH1[1/2, 2.], -I Sqrt[2/(Pi 2.)] Exp[2. I]}  (* Half-integer orders are elementary *)
In[7]:= FunctionExpand[HankelH1[1/2, x]]
In[8]:= HankelH1[1, 1. + 40. I]  (* Small in the upper half plane, and still accurate *)
In[9]:= BesselJ[1, 1. + 40. I] + I BesselY[1, 1. + 40. I]  (* The sum of the two parts cancels completely there *)
In[10]:= D[HankelH1[n, x], x]
In[11]:= HankelH1[0, 50.]/(Sqrt[2/(50. Pi)] Exp[I (50. - Pi/4)])  (* Close to 1: an outgoing wave for large x *)
In[12]:= 2 BesselK[0, 1.]/(Pi I)  (* On the imaginary axis it is a Macdonald function *)
In[13]:= HankelH1[0, 1. I]
```

### Notes

`HankelH1[n, z]` is the Hankel function of the first kind, `BesselJ[n, z] + I BesselY[n, z]`. The order `n` can be any real or complex number. With the time factor `Exp[-I w t]` it describes outgoing cylindrical waves.

- It decays like `Exp[I z]` in the upper half plane. The branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` writes half-integer orders in elementary functions.
- See also: `HankelH2`, `BesselJ`, `BesselY`, `BesselK`, `SphericalHankelH1`.
