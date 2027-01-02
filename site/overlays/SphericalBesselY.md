### Worked examples

```mathematica
In[1]:= {SphericalBesselY[0, 1.], -Cos[1.]}  (* Order 0 is -Cos[x]/x *)
In[2]:= SphericalBesselY[{0, 1, 2, 3}, 2.]
In[3]:= SphericalBesselY[1, 0]  (* A pole at the origin *)
In[4]:= Sqrt[Pi/(2 2.)] BesselY[5/2, 2.]  (* The definition, for order 2 *)
In[5]:= FunctionExpand[SphericalBesselY[1, x]]
In[6]:= N[SphericalBesselY[2, 3], 30]
In[7]:= SphericalBesselY[1, -2.]  (* Parity (-1)^(n+1) for integer order *)
In[8]:= SphericalBesselY[1, 2. + I]
In[9]:= D[SphericalBesselY[n, x], x]
In[10]:= SphericalBesselJ[1, 2.] SphericalBesselY[0, 2.] - SphericalBesselJ[0, 2.] SphericalBesselY[1, 2.]  (* The cross product is 1/x^2 *)
In[11]:= Tan[-ArcTan[SphericalBesselJ[0, 0.5]/SphericalBesselY[0, 0.5]]]  (* Hard-sphere scattering: the s-wave phase shift has modulus k a = 0.5 *)
In[12]:= Tan[0.5]
```

### Notes

`SphericalBesselY[n, z]` is the spherical Bessel function of the second kind, `Sqrt[Pi/(2 z)] BesselY[n + 1/2, z]`, also called the spherical Neumann function. It is singular at the origin, where it behaves like `-(2 n - 1)!!/z^(n + 1)`.

- For integer `n` a negative real argument follows from `y_n(-z) = (-1)^(n + 1) y_n(z)`. For other orders the branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` gives the elementary form for integer `n`.
- See also: `SphericalBesselJ`, `SphericalHankelH1`, `BesselY`.
