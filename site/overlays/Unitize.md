### Worked examples

```mathematica
In[1]:= Unitize[{0, 1/2, 2.5, 0., -0., 1 + I, 0. + 0. I}]  (* always the exact Integer 0 or 1 *)
```

```mathematica
In[1]:= Unitize[{0.001, 0.5, 2.}, 0.01]  (* the threshold form: 0 when Abs[x] < dx *)
```

```mathematica
In[1]:= Unitize[Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]]  (* a closed-form constant decided by the exact zero test *)
```

```mathematica
In[1]:= Unitize[Pi - 355/113, 1/10^6]  (* exact operands compare exactly *)
```

```mathematica
In[1]:= Unitize[1 + I, 2]  (* a complex argument compares its modulus *)
```

```mathematica
In[1]:= v = Range[-1., 1., 0.25]; {Unitize[v], PackedArrayQ[Unitize[v]]}  (* a packed real buffer maps to a packed integer buffer *)
```

```mathematica
In[1]:= Total[Unitize[Range[-5, 5]]]  (* counts the nonzero entries *)
```

### Notes

- The result is always the exact Integer `0` or `1`, whatever the precision of the argument. `-0.` and an arbitrary-precision zero count as zero, and every infinity gives `1`.
- A closed-form constant is decided by the same exact or certified-numeric zero test `Equal` uses. A symbolic argument, `Indeterminate`, or an undecided test leaves the call unevaluated.
- `Unitize[x, dx]` requires a positive real threshold. A non-positive numeric `dx` issues `Unitize::post` and leaves the call unevaluated. A complex `x` compares its modulus.
- Packed real and integer buffers map to packed integer buffers. `Compile[]` lowers both forms at scalar and array shapes, with result type Integer.
- Attributes: `Listable`, `Protected`.
