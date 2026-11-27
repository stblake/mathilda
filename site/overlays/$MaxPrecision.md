### Worked examples

```mathematica
In[1]:= $MaxPrecision  (* the default: no upper bound *)
```

```mathematica
In[1]:= Block[{$MaxPrecision = 20}, Precision[N[Pi, 50]]]  (* a request above the bound is clamped to it *)
```

```mathematica
In[1]:= Block[{$MaxPrecision = 30}, Precision[N[Sqrt[2], 30] * N[E, 30]]]  (* arithmetic results stay within the bound too *)
```

```mathematica
In[1]:= Block[{$MinPrecision = $MaxPrecision = 25}, Precision[N[Sqrt[2], 25] + N[1, 40]]]  (* pinning both bounds gives fixed-precision arithmetic *)
```

```mathematica
In[1]:= Block[{$MaxPrecision = 20}, Precision[2.5]]  (* machine numbers are not affected *)
```

```mathematica
In[1]:= Check[$MaxPrecision = 0, "rejected"]  (* a non-positive value is refused with $MaxPrecision::precset *)
```

### Notes

- `$MaxPrecision` (default `Infinity`) caps the precision of every arbitrary-precision number: literals, arithmetic results, function values and `N`, including the extra precision `N` uses internally.
- `N[x, p]` or `SetPrecision[x, p]` with `p` above the cap uses the cap and emits `N::preclg`.
- An assignment must be a positive real or `Infinity` and at least `$MinPrecision`. Anything else emits `$MaxPrecision::precset` and leaves the old value. Use `Block` to change it locally.
- Machine-precision numbers are never touched.
