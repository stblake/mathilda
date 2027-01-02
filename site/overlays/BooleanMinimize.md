### Worked examples

```mathematica
In[1]:= BooleanMinimize[(a && b) || (a && !b)]  (* Two cases of b merge into one *)
In[2]:= BooleanMinimize[(a && b) || (!a && c) || (b && c)]  (* The third term is implied by the other two *)
In[3]:= BooleanMinimize[a && (b || c)]  (* The result is always a disjunction of conjunctions *)
In[4]:= BooleanMinimize[Implies[p, q]]
In[5]:= BooleanMinimize[Xor[a, b]]  (* Nothing can be merged here *)
In[6]:= {BooleanMinimize[a && !a], BooleanMinimize[a || !a]}  (* Constant functions *)
In[7]:= BooleanMinimize[(x > 0 && y) || (x > 0 && !y)]  (* A comparison counts as a variable *)
In[8]:= majority = (a && b && c) || (a && b && !c) || (a && !b && c) || (!a && b && c); BooleanMinimize[majority]  (* The majority of three *)
In[9]:= TautologyQ[Equivalent[majority, BooleanMinimize[majority]]]  (* Checking the result *)
In[10]:= BooleanMinimize[!(p || q), "DNF"]  (* The form can be named; DNF is the only one *)
In[11]:= Simplify[(a && b) || (a && !b)]
In[12]:= Attributes[BooleanMinimize]
```

### Notes

- The result is a disjunctive normal form with the fewest terms and, among those, the fewest literals.
- Each part that is not built from logical connectives counts as an independent variable. The relation between `x > 0` and `x < 1`, for example, is not used.
- At most 16 variables are accepted; with more, or with a form other than `"DNF"`, the call stays unevaluated.
- Attributes: `Protected`.
