### Worked examples

```mathematica
In[1]:= {Boole[True], Boole[False]}
In[2]:= Boole[3 > 2]  (* The argument is evaluated first *)
In[3]:= Boole[x > 0]  (* It stays as it is while the condition is undecided *)
In[4]:= Boole[x > 0] /. x -> 5
In[5]:= Boole[{True, False, True}]  (* It threads over lists *)
In[6]:= Table[Boole[PrimeQ[n]], {n, 1, 12}]
In[7]:= Total[Boole[PrimeQ[Range[100]]]]  (* Counting the primes up to 100 *)
In[8]:= Sum[Boole[GCD[k, 10] == 1], {k, 1, 10}]  (* The numbers up to 10 that are coprime to 10 *)
In[9]:= Sum[Boole[Mod[k, 3] == 0] k^2, {k, 1, 10}]  (* A sum over the multiples of 3 only *)
In[10]:= Integrate[Boole[x^2 < 2], {x, -5, 5}]  (* The length of the region where the condition holds *)
In[11]:= Table[Boole[i == j], {i, 3}, {j, 3}]  (* The identity matrix *)
In[12]:= Boole[1]  (* Only True and False are converted, so this stays *)
```

### Notes

- `Boole[expr]` is the Iverson bracket: `1` for `True` and `0` for `False`. Anything else stays unevaluated.
- Inside `Sum` and `Integrate` it restricts the range to the points where a condition holds. With `Total` it counts.
- Attributes: `Listable`, `Protected`.
