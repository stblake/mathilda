### Worked examples

```mathematica
In[1]:= nu = MathieuCharacteristicExponent[2., 1.]
In[2]:= MathieuCharacteristicA[nu, 1.]  (* The inverse: the characteristic value with this exponent *)
In[3]:= {MathieuCharacteristicExponent[a, 0], MathieuCharacteristicExponent[-4, 0]}  (* Without the periodic term *)
In[4]:= MathieuCharacteristicExponent[1., 1.]  (* Complex: the solutions grow *)
In[5]:= N[MathieuCharacteristicExponent[2, 1], 30]
In[6]:= MathieuCharacteristicExponent[{2., 3., 5.}, 1.]
In[7]:= MathieuCharacteristicExponent[2. + I, 1.]
In[8]:= Cos[Pi MathieuCharacteristicExponent[2., 1.]]
In[9]:= NDSolveValue[{y''[z] + (2 - 2 Cos[2 z]) y[z] == 0, y[0] == 1, y'[0] == 0}, y[Pi], {z, 0, Pi}]  (* The even solution after one period has this value *)
In[10]:= {MathieuCharacteristicExponent[0., 0.908], MathieuCharacteristicExponent[0., 0.909]}  (* An ion trap with no constant voltage loses stability between these two values of q *)
In[11]:= MathieuCharacteristicExponent[2, 1]  (* Exact calls stay symbolic *)
```

### Notes

`MathieuCharacteristicExponent[a, q]` is the characteristic exponent `nu` of Mathieu's equation in the normalisation `y'' + (a - 2 q Cos[2 z]) y = 0`. The equation has a solution `Exp[I nu z] P(z)` where `P` has period `Pi`.

- A real `nu` means that all solutions stay bounded. A `nu` with an imaginary part means that one grows: the pair `(a, q)` lies in an instability region.
- `nu` is fixed only up to sign and even integers. For real `a` and `q` in a stable region the value lies in `(r, r + 1)`, where `r` is the number of the region, so that `q -> 0` gives `Sqrt[a]`.
- Some books write the exponent as `mu` with `Exp[mu z]`; then `mu = I nu`.
- See also: `MathieuCharacteristicA`, `MathieuCharacteristicB`, `MathieuC`, `MathieuS`.
