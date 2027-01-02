### Worked examples

```mathematica
In[1]:= {1, 2, 3} /. n_Integer :> n^2  (* The right-hand side is computed for each match *)
In[2]:= k = 0; {x, x, x} /. x :> ++k  (* It is evaluated again every time the rule is used *)
In[3]:= k = 0; {x, x, x} /. x -> ++k  (* With -> it was evaluated once, when the rule was made *)
In[4]:= {Hold[a] /. a -> 1 + 1, Hold[a] /. a :> 1 + 1}  (* The unevaluated right-hand side goes into a held expression as it is *)
In[5]:= n = 5; {{2, 3} /. n_ -> n + 1, {2, 3} /. n_ :> n + 1}  (* A value of the pattern name spoils -> but not :> *)
In[6]:= {f[1], f[2], f[3]} /. f[m_] :> m!
In[7]:= {f[1], f[2]} /. {f[m_] /; m > 1 :> "big", f[m_] :> m}  (* In a list of rules the first that fits is used *)
In[8]:= x^4 + 3 x^2 + 1 /. x^p_ :> x^(p + 1)/(p + 1)  (* The constant 1 is not a power of x and stays *)
In[9]:= "abc" /. s_String :> StringReverse[s]
In[10]:= Cases[{{1, 2}, {3, 4}}, {a_, b_} :> a + b]  (* Other functions take delayed rules too *)
In[11]:= FullForm[a :> b]
In[12]:= Attributes[RuleDelayed]
```

### Notes

- `lhs :> rhs` is `RuleDelayed[lhs, rhs]`. The left-hand side is evaluated when the rule is written. The right-hand side is held; it is evaluated after each match, with the pattern names replaced by what they matched.
- Use `:>` when the right-hand side computes something from the match or has a side effect, and `->` when it is a fixed value.
- `lhs :> rhs /; test` uses the rule only when `test` gives `True`.
- Attributes: `HoldRest`, `Protected`, `SequenceHold`.
