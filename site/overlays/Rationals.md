### Worked examples

```mathematica
In[1]:= Element[3/4, Rationals]  (* Test membership *)
In[2]:= Element[7, Rationals]  (* Integers are rational numbers *)
In[3]:= {Element[Sqrt[2], Rationals], Element[Pi, Rationals]}  (* Irrational numbers *)
In[4]:= Element[1/2 | 3, Rationals]  (* Both alternatives belong to the domain *)
In[5]:= Solve[2 x == 3, x, Rationals]  (* A rational solution *)
In[6]:= Solve[x^2 == 2, x, Rationals]  (* There is none *)
```

### Notes

`Rationals` is the domain of rational numbers. Use it in `Element[x, Rationals]` and as the domain of `Solve`. An approximate number is not
regarded as rational by `Element`; convert it with `Rationalize` first. The function `RationalQ` tests whether an
expression is an explicit integer or fraction, and the head of a fraction is `Rational`.
