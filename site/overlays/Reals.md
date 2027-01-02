### Worked examples

```mathematica
In[1]:= {Element[Pi, Reals], Element[I, Reals]}  (* Test membership *)
In[2]:= Solve[x^3 == 1, x, Reals]  (* Real solutions only *)
In[3]:= Reduce[x^2 < 4, x, Reals]  (* A range of real numbers *)
In[4]:= Simplify[Sqrt[x^2], Element[x, Reals]]  (* Not x, because x may be negative *)
In[5]:= Refine[Re[x + I y], Element[{x, y}, Reals]]  (* Several variables at once *)
In[6]:= Resolve[Exists[x, x^2 == -1], Reals]  (* No real number has the square -1 *)
```

### Notes

`Reals` is the domain of real numbers. Mathilda treats a symbol as a complex number unless told otherwise, so `Sqrt[x^2]` does not simplify by
itself. `Element[x, Reals]` states that `x` is real; an inequality such as `x > 0` implies it. As the last argument of `Solve`, `Reduce` and
`Resolve`, `Reals` restricts all variables to real values, and results then contain no complex numbers.

The head of an approximate real number is `Real`.
