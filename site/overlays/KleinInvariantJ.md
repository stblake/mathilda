### Worked examples

```mathematica
In[1]:= KleinInvariantJ[I]  (* The normalisation: 1 at the square lattice *)
In[2]:= Chop[KleinInvariantJ[Exp[2. Pi I/3]]]  (* A zero at the hexagonal lattice *)
In[3]:= 1728 KleinInvariantJ[2. I]  (* The classical j invariant is 1728 times larger *)
In[4]:= 66^3
In[5]:= z = 0.3 + 0.8 I; KleinInvariantJ[z]
In[6]:= KleinInvariantJ[z + 1]  (* Invariant under tau -> tau + 1 *)
In[7]:= KleinInvariantJ[-1/z]  (* And under tau -> -1/tau *)
In[8]:= Round[Re[N[1728 KleinInvariantJ[(1 + Sqrt[-163])/2], 40]]]  (* An integer, since the field has class number 1 *)
In[9]:= -640320^3
In[10]:= KleinInvariantJ[{1. I, 1.5 I, 2. I}]
In[11]:= KleinInvariantJ[2 I]  (* Exact points other than I stay symbolic *)
```

### Notes

`KleinInvariantJ[tau]` is Klein's absolute invariant `J(tau)` for `Im[tau] > 0`, normalised so that `J(I) = 1`. The number-theoretic `j` is `1728 J`. The argument is the period ratio `tau`, not the nome.

- The value depends only on the lattice: `J` is unchanged by every integer Moebius map of `tau` with determinant 1.
- In terms of the modular lambda function, `J = 4/27 (1 - l + l^2)^3/(l^2 (1 - l)^2)` with `l = InverseEllipticNomeQ[Exp[I Pi tau]]`.
- Use points in the upper half plane only. The function has no values on or below the real axis.
- See also: `DedekindEta`, `InverseEllipticNomeQ`.
