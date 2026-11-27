### Worked examples

```mathematica
In[1]:= MathieuCharacteristicB[2, 1.]  (* b_2(1) *)
```

```mathematica
In[1]:= N[MathieuCharacteristicB[1, 1], 30]  (* 30 digits; the integer order stays exact *)
```

```mathematica
In[1]:= MathieuCharacteristicB[Range[1, 4], 1.]  (* threads over a list of orders *)
```

```mathematica
In[1]:= MathieuCharacteristicB[-3, 2.] == MathieuCharacteristicB[3, 2.]  (* even in the order *)
```

```mathematica
In[1]:= MathieuCharacteristicB[2, 1.`5]  (* a low-precision q keeps its precision *)
```

```mathematica
In[1]:= MathieuS[MathieuCharacteristicB[2, 1.], 1., 0.5]  (* at this value MathieuS is the periodic odd function se_2 *)
```

### Notes

- `MathieuCharacteristicB[r, q]` is `b_r(q)`. For an integer `r >= 1` it is the value with an odd periodic solution. For a non-integer `r` it equals `MathieuCharacteristicA[r, q]`.
- There is no `b_0`: `MathieuCharacteristicB[0, q]` emits `MathieuCharacteristicB::zord` and stays unevaluated.
- Exact input stays symbolic except at `q = 0`, where the value is `r^2`. Complex arguments stay unevaluated.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
