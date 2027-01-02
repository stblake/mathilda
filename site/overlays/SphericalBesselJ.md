### Worked examples

```mathematica
In[1]:= {SphericalBesselJ[0, 1.], Sin[1.]}  (* Order 0 is Sin[x]/x *)
In[2]:= SphericalBesselJ[{0, 1, 2, 3}, 2.]
In[3]:= {SphericalBesselJ[0, 0], SphericalBesselJ[1, 0]}  (* Exact values at the origin *)
In[4]:= Sqrt[Pi/(2 2.)] BesselJ[5/2, 2.]  (* The definition, for order 2 *)
In[5]:= FunctionExpand[SphericalBesselJ[1, x]]
In[6]:= N[SphericalBesselJ[2, 3], 30]
In[7]:= SphericalBesselJ[1, -2.]  (* Parity (-1)^n for integer order *)
In[8]:= SphericalBesselJ[2, 1. + I]
In[9]:= D[SphericalBesselJ[n, x], x]
In[10]:= Sum[(2 n + 1) I^n SphericalBesselJ[n, 2.] LegendreP[n, 0.3], {n, 0, 20}]  (* A plane wave as a sum of spherical waves *)
In[11]:= Exp[2. 0.3 I]
In[12]:= FindRoot[SphericalBesselJ[1, x], {x, 4.5}]  (* First p-wave level of a particle in a spherical box *)
```

### Notes

`SphericalBesselJ[n, z]` is the spherical Bessel function of the first kind, `Sqrt[Pi/(2 z)] BesselJ[n + 1/2, z]`. It is the solution of the radial Helmholtz equation that is finite at the origin.

- For a non-negative integer `n` it is entire, and a negative real argument follows from `j_n(-z) = (-1)^n j_n(z)`. For other orders the branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` gives the elementary form for integer `n`.
- See also: `SphericalBesselY`, `SphericalHankelH1`, `BesselJ`.
