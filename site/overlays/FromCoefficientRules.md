### Worked examples

```mathematica
In[1]:= FromCoefficientRules[{{2, 0} -> 1, {1, 1} -> 2, {0, 2} -> 1}, {x, y}]  (* rebuild the polynomial *)
```

```mathematica
In[2]:= FromCoefficientRules[{{2} -> 3, {0} -> 1}, x]  (* a single variable *)
```

```mathematica
In[3]:= FromCoefficientRules[CoefficientRules[1 + x^3 + 7 x y^2, {x, y}], {x, y}]  (* round-trips CoefficientRules *)
```

```mathematica
In[4]:= FromCoefficientRules[{{1, 0} -> a, {0, 1} -> b}, {x, y}]  (* symbolic coefficients *)
In[5]:= FromCoefficientRules[Select[CoefficientRules[(x + y + 1)^3, {x, y}], Total[First[#]] <= 1 &], {x, y}]  (* keeping only the terms of total degree at most 1 *)
In[6]:= FromCoefficientRules[Map[First[#] -> Mod[Last[#], 3] &, CoefficientRules[(1 + x)^4, x]], x]  (* changing every coefficient: here reducing modulo 3 *)
In[7]:= FromCoefficientRules[{}, {x}]  (* no terms give 0 *)
```

### Notes

`FromCoefficientRules[{expvec -> coeff, ...}, {x1, ..., xk}]` reconstructs the
polynomial `Sum[coeff x1^e1 ... xk^ek]` — the inverse of `CoefficientRules`. Each
exponent vector must have exactly `k` integer components (matching the variable
list); the variable list may also be a single bare variable. An exponent of `0`
drops the variable and an exponent of `1` drops the `Power` wrapper, and an empty
rule list reconstructs `0`. A malformed rule (wrong length or a non-integer
exponent) leaves the call unevaluated.
