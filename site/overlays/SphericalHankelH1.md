### Worked examples

```mathematica
In[1]:= SphericalHankelH1[0, 1.]
In[2]:= -I Exp[1. I]  (* Order 0 is -I Exp[I x]/x *)
In[3]:= SphericalBesselJ[2, 1.5] + I SphericalBesselY[2, 1.5]  (* The definition *)
In[4]:= SphericalHankelH1[2, 1.5]
In[5]:= N[SphericalHankelH1[1, 2], 30]
In[6]:= SphericalHankelH1[2, 0]  (* A pole at the origin *)
In[7]:= SphericalHankelH1[{0, 1, 2}, 2.]
In[8]:= FunctionExpand[SphericalHankelH1[1, x]]
In[9]:= SphericalHankelH1[1, 1. + 30. I]  (* Small in the upper half plane, and still accurate *)
In[10]:= D[SphericalHankelH1[n, x], x]
In[11]:= {Abs[SphericalHankelH1[1, 2.]]^2, 1/2.^2 + 1/2.^4}  (* The squared modulus is a polynomial in 1/x *)
```

### Notes

`SphericalHankelH1[n, z]` is the spherical Hankel function of the first kind, `SphericalBesselJ[n, z] + I SphericalBesselY[n, z]`, equal to `Sqrt[Pi/(2 z)] HankelH1[n + 1/2, z]`. With the time factor `Exp[-I w t]` it describes outgoing spherical waves.

- For integer `n` it is `Exp[I z]/z` times a polynomial in `1/z`. `FunctionExpand` writes it out.
- It decays like `Exp[I z]/z` in the upper half plane.
- Exact nonzero arguments stay symbolic.
- See also: `SphericalHankelH2`, `SphericalBesselJ`, `SphericalBesselY`, `HankelH1`.
