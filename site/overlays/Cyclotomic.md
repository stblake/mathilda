### Worked examples

```mathematica
In[1]:= Cyclotomic[12, x]
In[2]:= Table[Cyclotomic[n, x], {n, 1, 6}]
In[3]:= Times @@ Table[Cyclotomic[d, x], {d, Divisors[6]}] // Expand  (* The product over the divisors of n is x^n - 1 *)
In[4]:= Factor[x^6 - 1]  (* They are the irreducible factors *)
In[5]:= Exponent[Cyclotomic[105, x], x] == EulerPhi[105]
In[6]:= Min[CoefficientList[Cyclotomic[105, x], x]]  (* The first n with a coefficient other than 0, 1 and -1 *)
In[7]:= Cyclotomic[7, 10]  (* An exact number gives an exact value *)
In[8]:= Table[Cyclotomic[n, 1], {n, 2, 10}]  (* At 1: the prime p for a prime power, otherwise 1 *)
In[9]:= Cyclotomic[9, 1.5]
In[10]:= N[Cyclotomic[30, 1/3], 25]
In[11]:= Cyclotomic[2^40, x]  (* Sparse, so a very large index is no problem *)
In[12]:= Chop[Cyclotomic[5, Exp[2. Pi I/5]]]  (* The primitive roots of unity are the zeros *)
In[13]:= Cyclotomic[{3, 4}, x]  (* Threads over lists *)
```

### Notes

- `Cyclotomic[n, x]` is the monic polynomial whose roots are the primitive `n`-th roots of unity. Its degree is `EulerPhi[n]`, its coefficients are integers, and it is irreducible over the rationals.
- `Cyclotomic[0, x]` is 1.
- `n` must be a nonnegative machine integer. Another number gives the message `Cyclotomic::intnm`; a symbol is left alone.
- See also `EulerPhi`, `MoebiusMu`, `Factor`, `Divisors`.
