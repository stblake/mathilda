### Worked examples

```mathematica
In[1]:= Element[7, Integers]  (* Test membership *)
In[2]:= Element[Sqrt[2], Integers]  (* An exact irrational number *)
In[3]:= Solve[x^2 + y^2 == 25 && 0 < x < y, {x, y}, Integers]  (* Integer solutions only *)
In[4]:= Solve[2 x == 3, x, Integers]  (* There is none *)
In[5]:= Reduce[x^2 < 4, x, Integers]  (* A finite set of solutions *)
In[6]:= Simplify[Sin[n Pi], Element[n, Integers]]  (* As an assumption *)
In[7]:= Minimize[{x^2 + y^2, x + y == 3}, {x, y}, Integers]  (* Optimise over integers *)
```

### Notes

`Integers` is the domain of all integers, positive, negative and zero. It is used in `Element[x, Integers]`, as an assumption or a statement to
test, and as the last argument of `Solve`, `Reduce`, `FindInstance`, `Minimize` and related functions, where it restricts all
the variables. In boxes it is displayed as a double-struck Z.

It is a symbol and not a list of numbers. The head of an integer is `Integer`.
