### Worked examples

```mathematica
In[1]:= ZetaZero[1]  (* an exact index stays symbolic *)
```

```mathematica
In[1]:= N[ZetaZero[1], 40]  (* the first nontrivial zero to 40 digits *)
```

```mathematica
In[1]:= N[ZetaZero[-2]]  (* a negative index gives the conjugate zero below the axis *)
```

```mathematica
In[1]:= N[ZetaZero[{1, 2, 3, 4}]]  (* threads over a list of indices *)
```

```mathematica
In[1]:= N[ZetaZero[1, 100]]  (* the first zero above height 100 *)
```

```mathematica
In[1]:= Im[N[ZetaZero[10], 25]] - Im[N[ZetaZero[9], 25]]  (* the gap between the 9th and 10th zeros *)
```

### Notes

- `ZetaZero[k]` is the k-th nontrivial zero 1/2 + i tₖ of `Zeta` above the real axis. `ZetaZero[-k]` is its conjugate, and `ZetaZero[k, t]` is the k-th zero above height t.
- The head is `NHoldFirst`, so `N` never turns the index into a real. The index is certified by arb's Gram/Rosser isolation and Turing's method, so the k-th zero returned really is the k-th.
- A number that is not a nonzero integer (`ZetaZero[0]`, `ZetaZero[2.5]`) emits `ZetaZero::intnz` and stays unevaluated.
- There is no packed or `Compile[]` form, because the argument is always an exact integer. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
