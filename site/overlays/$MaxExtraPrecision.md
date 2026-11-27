### Worked examples

```mathematica
In[1]:= $MaxExtraPrecision  (* the default bound, in digits *)
```

```mathematica
In[1]:= N[Cos[10^-20] - 1, 20]  (* the cancellation is recovered within the default bound *)
```

```mathematica
In[1]:= N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20]  (* the cancellation needs more than 50 extra digits *)
```

```mathematica
In[1]:= Check[N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20], "meprec"]  (* reaching the bound issues N::meprec *)
```

```mathematica
In[1]:= Block[{$MaxExtraPrecision = 1000}, N[E^1000 (E^(1/1000 - E^-1000) - E^(1/1000)), 20]]  (* a larger bound recovers -E^(1/1000) *)
```

```mathematica
In[1]:= Block[{$MaxExtraPrecision = Infinity}, $MaxExtraPrecision]  (* the value Infinity is accepted *)
```

```mathematica
In[1]:= Attributes[$MaxExtraPrecision]  (* not Protected: it is meant to be set *)
```

### Notes

- `$MaxExtraPrecision` (default `50.`) bounds the extra decimal digits that `N[expr, p]` may add beyond `p` when the expression cancels. The same bound applies to the branch-cut side decision for exact arguments on a cut.
- When `p + $MaxExtraPrecision` digits do not certify `p` correct digits, `N` issues `N::meprec` and returns what the last pass gave. An unresolved cancellation is reported as a zero with no correct digits (`0.*^-20`), never as a confident wrong number.
- The variable is settable and unprotected, and is meant for `Block`. `Infinity` means an internal cap of 100000 digits. `$MaxPrecision` also clips the working precision.
