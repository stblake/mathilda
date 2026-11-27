### Worked examples

```mathematica
In[1]:= RiemannR[1]  (* the only exact value *)
```

```mathematica
In[1]:= N[RiemannR[10^6], 30]  (* the estimate of PrimePi[10^6] = 78498 *)
```

```mathematica
In[1]:= RiemannR[{10., 100., 1000., 10000.}]  (* a machine-real list through the packed kernel *)
```

```mathematica
In[1]:= RiemannR[1000.] - PrimePi[1000]  (* the error of the estimate at 1000 *)
```

```mathematica
In[1]:= RiemannR[2.0 + 1.0 I]  (* a complex argument *)
```

```mathematica
In[1]:= RiemannR'[10.]  (* the derivative evaluates at an inexact point *)
```

```mathematica
In[1]:= FindRoot[RiemannR[x] == 100, {x, 500}]  (* inverting R with Newton steps on the analytic derivative *)
```

### Notes

- `RiemannR[x]` is Riemann's prime-counting approximation Σ μ(k)/k Li(x^(1/k)), evaluated through the Gram series 1 + Σ (log x)^k/(k k! ζ(k + 1)).
- `RiemannR[1] = 1`. Other exact arguments (`RiemannR[2]`, `RiemannR[x]`) stay unevaluated.
- For 0 < x < 1 the series cancels heavily. The arbitrary-precision path adds guard bits adaptively, so the result keeps full relative accuracy.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine kernel is shared with packed arrays and `Compile[]`.
