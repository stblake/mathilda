### Worked examples

```mathematica
In[1]:= Roots[x^2 - 5 x + 6 == 0, x]
In[2]:= Roots[(x - 1)^2 (x + 2) == 0, x]  (* A double root is listed twice *)
In[3]:= Roots[x^2 + 1 == 0, x]
In[4]:= Roots[a x^2 + b x + c == 0, x]  (* Symbolic coefficients *)
In[5]:= Roots[y^2 == x, y]  (* The second argument says which variable *)
In[6]:= N[Roots[x^3 - 2 x - 5 == 0, x]]
In[7]:= Roots[x^5 - x - 1 == 0, x] // First  (* Above degree 4 the roots may be Root objects *)
In[8]:= List @@ Roots[x^4 - 5 x^2 + 4 == 0, x]  (* A list of equations instead of a disjunction *)
In[9]:= Map[Last, List @@ Roots[x^4 - 5 x^2 + 4 == 0, x]]  (* Just the values *)
In[10]:= {Roots[x == x, x], Roots[0 == 1, x]}  (* An identity and a contradiction *)
In[11]:= Solve[x^2 - 5 x + 6 == 0, x]  (* Solve gives rules instead *)
In[12]:= Quiet[Roots[Sin[x] == 0, x]]  (* Not a polynomial equation, so it stays as it is *)
```

### Notes

- The result is a disjunction `x == r1 || x == r2 || ...`. With a single root it is one equation.
- A multiple root appears as often as its multiplicity. If such a result is evaluated again, `Or` may drop the repetitions; apply `List` to it first if they matter.
- `Solve` is more general: it handles systems, inequalities and equations that are not polynomial, and returns replacement rules.
- Options given after the variable are accepted and have no effect.
- See also `Solve`, `NRoots`, `Reduce`, `Root`.
