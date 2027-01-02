### Worked examples

```mathematica
In[1]:= DedekindEta[I]  (* The one exact value *)
In[2]:= DedekindEta[1. I]
In[3]:= With[{q = Exp[-2. Pi]}, q^(1/24) Product[1 - q^n, {n, 1, 40}]]  (* The defining product *)
In[4]:= N[DedekindEta[2 I], 30]
In[5]:= N[Gamma[1/4]/(2^(11/8) Pi^(3/4)), 30]  (* The closed form at 2 I *)
In[6]:= DedekindEta[0.3 + 1. I]
In[7]:= t = 0.3 + 1. I; DedekindEta[t + 1]/DedekindEta[t] - Exp[Pi I/12.] // Chop  (* A shift by 1 multiplies by a 24th root of unity *)
In[8]:= DedekindEta[-1/t] - Sqrt[-I t] DedekindEta[t] // Chop  (* The inversion formula *)
In[9]:= DedekindEta[{0.5 I, 1. I, 2. I}]
In[10]:= With[{q = Exp[-2. Pi]}, q^(1/24)/DedekindEta[1. I]]  (* The reciprocal product generates the partition numbers *)
In[11]:= With[{q = Exp[-2. Pi]}, Sum[PartitionsP[n] q^n, {n, 0, 10}]]
In[12]:= DedekindEta[tau]  (* Symbolic arguments stay *)
```

### Notes

`DedekindEta[tau]` is `q^(1/24) Product[1 - q^n, {n, 1, Infinity}]` with `q = Exp[2 Pi I tau]` and `Im[tau] > 0`. The argument is the period ratio `tau`, and this `q` is the square of the elliptic nome `Exp[I Pi tau]`. The factor `q^(1/24)` means `Exp[Pi I tau/12]`.

- It is a modular form of weight 1/2. Its 24th power is the modular discriminant up to the factor `(2 Pi)^12`.
- Exact arguments other than `I` stay symbolic. Use `N` for the value.
- Use points in the upper half plane only.
- See also: `KleinInvariantJ`, `QPochhammer`, `PartitionsP`.
