### Worked examples

```mathematica
In[1]:= SphericalHankelH2[0, 1.]
In[2]:= I Exp[-1. I]  (* Order 0 is I Exp[-I x]/x *)
In[3]:= SphericalHankelH2[2, 1.5] - Conjugate[SphericalHankelH1[2, 1.5]] // Chop  (* The conjugate of the first kind, for real arguments *)
In[4]:= N[SphericalHankelH2[1, 2], 30]
In[5]:= SphericalHankelH2[2, 0]  (* A pole at the origin *)
In[6]:= SphericalHankelH2[{0, 1, 2}, 2.]
In[7]:= FunctionExpand[SphericalHankelH2[1, x]]
In[8]:= SphericalHankelH2[1, 1. - 30. I]  (* Small in the lower half plane, and still accurate *)
In[9]:= D[SphericalHankelH2[n, x], x]
In[10]:= (SphericalHankelH1[3, 2.] + SphericalHankelH2[3, 2.])/2  (* The mean of the two kinds is the regular solution *)
In[11]:= SphericalBesselJ[3, 2.]
```

### Notes

`SphericalHankelH2[n, z]` is the spherical Hankel function of the second kind, `SphericalBesselJ[n, z] - I SphericalBesselY[n, z]`, equal to `Sqrt[Pi/(2 z)] HankelH2[n + 1/2, z]`. With the time factor `Exp[-I w t]` it describes incoming spherical waves.

- For integer `n` it is `Exp[-I z]/z` times a polynomial in `1/z`. `FunctionExpand` writes it out.
- It decays like `Exp[-I z]/z` in the lower half plane.
- Exact nonzero arguments stay symbolic.
- See also: `SphericalHankelH1`, `SphericalBesselJ`, `SphericalBesselY`, `HankelH2`.
