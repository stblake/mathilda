### Worked examples

```mathematica
In[1]:= MathieuCharacteristicA[0, 25.]  (* a machine-precision value *)
```

```mathematica
In[1]:= N[MathieuCharacteristicA[0, 25], 30]  (* NHoldFirst keeps the integer order exact under N *)
```

```mathematica
In[1]:= MathieuCharacteristicA[3, 0]  (* at q = 0 the value is r^2 *)
```

```mathematica
In[1]:= MathieuCharacteristicA[Range[0, 4], 1.]  (* threads over a list of orders *)
```

```mathematica
In[1]:= MathieuCharacteristicA[2, {0., 1., 2., 5.}]  (* a list of q runs through the packed kernel *)
```

```mathematica
In[1]:= MathieuCharacteristicA[1.5, 2.] == MathieuCharacteristicB[1.5, 2.]  (* for a non-integer order the A and B values coincide *)
```

```mathematica
In[1]:= {MathieuCharacteristicA[1, -1.], MathieuCharacteristicB[1, 1.]}  (* odd orders swap A and B under q -> -q *)
```

```mathematica
In[1]:= MathieuC[MathieuCharacteristicA[2, 1.], 1., 0.5]  (* feeding the value to MathieuC gives the periodic function ce_2 *)
```

### Notes

- `MathieuCharacteristicA[r, q]` is `a_r(q)`. For an integer `r` it is the value with an even periodic solution (period `Pi` for even `r`, `2 Pi` for odd `r`). For a non-integer `r` it is the value whose Floquet exponent is `r`, which equals `MathieuCharacteristicB[r, q]`.
- It is even in `r`. For even `r` it is also even in `q`; for odd `r`, `a_r(-q) = b_r(q)`.
- Exact input stays symbolic except at `q = 0`. Complex `r` or `q` stays unevaluated.
- The machine value comes from Sturm bisection on the tridiagonal Fourier matrix. Higher precision refines it by Newton in MPFR and certifies the result with Sturm counts.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
