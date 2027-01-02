### Worked examples

```mathematica
In[1]:= Inactive[Plus][2, 3]  (* An inactive head does nothing *)
In[2]:= Activate[Inactive[Plus][2, 3]]  (* Activate makes it a sum again, which evaluates *)
In[3]:= Activate[Inactive[Integrate][x^2, x]]  (* Compute a formally written integral *)
In[4]:= Activate[Inactive[Plus][2, Inactive[Times][3, 4]]]  (* All inactive heads are replaced, at every level *)
In[5]:= Activate[Inactive[Plus][1, 2]^2 + y]  (* Inside a larger expression *)
In[6]:= step = Inactive[D][Sin[x] x^2, x] /. Inactive[D][u_ v_, x] -> u Inactive[D][v, x] + v Inactive[D][u, x]  (* Work with derivatives as formal objects *)
In[7]:= Activate[step]  (* Then carry them out *)
In[8]:= Activate[Hold[Inactive[Plus][1, 2]]]  (* The head is replaced under Hold too, but the sum is not evaluated *)
In[9]:= Activate[x + y]  (* Nothing to do *)
```

### Notes

`Activate[expr]` replaces every head `Inactive[h]` in `expr` by `h` and evaluates the result. Use
`Inactive` to write integrals, sums and derivatives that should be transformed by rules before
they are computed, and `Activate` for the last step.

There is no second argument: all inactive heads are activated together.
