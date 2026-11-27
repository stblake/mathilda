### Worked examples

```mathematica
In[1]:= $MinPrecision  (* the default: no lower bound *)
```

```mathematica
In[1]:= Block[{$MinPrecision = 40}, Precision[N[Pi, 10]]]  (* a request below the bound is raised to it *)
```

```mathematica
In[1]:= Block[{$MinPrecision = 30}, Precision[2.0]]  (* machine numbers are not affected *)
```

```mathematica
In[1]:= Block[{$MinPrecision = $MaxPrecision = 25}, Precision[N[Sqrt[2], 25] + N[1, 40]]]  (* pinning both bounds gives fixed-precision arithmetic *)
```

```mathematica
In[1]:= Check[$MinPrecision = -1, "rejected"]  (* a negative value is refused with $MinPrecision::precset *)
```

```mathematica
In[1]:= $MinPrecision  (* the failed assignment left the value unchanged *)
```

### Notes

- `$MinPrecision` (default `0`) is the least precision any arbitrary-precision number may carry. `N[x, p]` or `SetPrecision[x, p]` with `p` below it uses `$MinPrecision` and emits `N::precsm`.
- An assignment must be a real number `>= 0` and `<= $MaxPrecision`. Anything else emits `$MinPrecision::precset` and keeps the old value.
- `Block[{$MinPrecision = $MaxPrecision = p}, ...]` makes every arbitrary-precision number exactly `p` digits.
- Machine numbers are not affected.
