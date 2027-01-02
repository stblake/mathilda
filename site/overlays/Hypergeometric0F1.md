### Worked examples

```mathematica
In[1]:= Hypergeometric0F1[1/2, z]
In[2]:= Hypergeometric0F1[3/2, z]
In[3]:= Hypergeometric0F1[2, 1.5]
In[4]:= Sum[1.5^k/(Pochhammer[2, k] k!), {k, 0, 20}]  (* The defining series *)
In[5]:= Hypergeometric0F1[b, 0]
In[6]:= {Hypergeometric0F1[1, 1.], BesselI[0, 2.]}  (* A modified Bessel function *)
In[7]:= {Hypergeometric0F1[1, -2.5^2/4], BesselJ[0, 2.5]}  (* A negative argument gives the oscillating one *)
In[8]:= N[Hypergeometric0F1[3/2, -(Pi^2/16)] Pi/2, 40]  (* The value at -Pi^2/16 is 2/Pi *)
In[9]:= {Hypergeometric0F1[0.5, -10000.], Cos[200.]}  (* No cancellation far out on the negative axis *)
In[10]:= Hypergeometric0F1[2.5, 1. + I]
In[11]:= Hypergeometric0F1[2, {0., 1., 2.}]
In[12]:= D[Hypergeometric0F1[b, z], z]
In[13]:= Series[Hypergeometric0F1[b, z], {z, 0, 2}]
```

### Notes

`Hypergeometric0F1[b, z]` is the confluent hypergeometric limit function, the series `Sum[z^k/(Pochhammer[b, k] k!), {k, 0, Infinity}]`. It equals `HypergeometricPFQ[{}, {b}, z]` and converges for all `z`.

- It is the engine of the Bessel functions: `BesselJ[n, x] = (x/2)^n/Gamma[n + 1] Hypergeometric0F1[n + 1, -x^2/4]`.
- It has poles at `b = 0, -1, -2, ...`, where the value is `ComplexInfinity`. `Hypergeometric0F1Regularized` is finite there.
- `b = 1/2` and `b = 3/2` have elementary forms. Other exact calls stay symbolic.
- See also: `Hypergeometric0F1Regularized`, `Hypergeometric1F1`, `HypergeometricPFQ`, `BesselJ`.
