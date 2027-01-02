### Worked examples

```mathematica
In[1]:= SphericalHarmonicY[0, 0, t, p]
In[2]:= SphericalHarmonicY[1, 0, t, p]
In[3]:= SphericalHarmonicY[1, 1, t, p]  (* The minus sign is the Condon-Shortley phase *)
In[4]:= SphericalHarmonicY[2, 1, t, p]
In[5]:= SphericalHarmonicY[2, 3, t, p]  (* Zero when the order exceeds the degree *)
In[6]:= SphericalHarmonicY[3, 2, 0.5, 1.2]
In[7]:= Integrate[SphericalHarmonicY[2, 0, t, p]^2 Sin[t], {t, 0, Pi}, {p, 0, 2 Pi}]  (* Normalised over the sphere *)
In[8]:= Integrate[SphericalHarmonicY[1, 0, t, p] SphericalHarmonicY[3, 0, t, p] Sin[t], {t, 0, Pi}, {p, 0, 2 Pi}]  (* Different degrees are orthogonal *)
In[9]:= Sum[Abs[SphericalHarmonicY[2, m, 0.4, 0.9]]^2, {m, -2, 2}]  (* The sum over orders does not depend on the angles *)
In[10]:= N[5/(4 Pi)]
In[11]:= N[SphericalHarmonicY[4, 1, 1, 2], 20]
In[12]:= SphericalHarmonicY[60, 0, 0.5, 0.]  (* A high degree at a machine angle *)
In[13]:= SphericalHarmonicY[l, m, t, p]  (* A symbolic degree stays *)
```

### Notes

`SphericalHarmonicY[l, m, theta, phi]` is the spherical harmonic `Y_l^m`. `theta` is the polar angle from the z axis and `phi` is the azimuth, both in radians. The functions are orthonormal: the integral of `Abs[Y]^2 Sin[theta]` over the sphere is 1. The Condon-Shortley factor `(-1)^m` is included for `m > 0`, so `Y_l^(-m) = (-1)^m Conjugate[Y_l^m]`.

- For integers `l >= 0` and `Abs[m] <= l` the result is an explicit trigonometric expression, also for symbolic angles.
- The value is 0 for `Abs[m] > l`. A negative, symbolic or non-integer `l` stays unevaluated, and so does `l > 200`.
- A machine or arbitrary-precision angle is accurate at every degree up to 200. Substituting a number into the symbolic expression afterwards is not: at a high degree its terms cancel.
- See also: `LegendreP`, `ClebschGordan`.
