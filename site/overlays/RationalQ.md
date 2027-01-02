### Worked examples

```mathematica
In[1]:= RationalQ[3/4]  (* A fraction *)
In[2]:= RationalQ[7]  (* Every integer is rational *)
In[3]:= RationalQ[0.75]  (* An approximate number is not an exact rational *)
In[4]:= RationalQ[Rationalize[0.75]]  (* After conversion it is *)
In[5]:= RationalQ[Pi]  (* A constant gives False *)
In[6]:= RationalQ[1/2 + I]  (* Complex numbers give False *)
In[7]:= RationalQ[a/b]  (* A symbolic quotient is not a number *)
In[8]:= Select[Table[Sin[Pi/n], {n, 1, 6}], RationalQ]  (* Which of these sines are rational? *)
In[9]:= {RationalQ[2], Head[2] === Rational}  (* The head test alone misses the integers *)
```

### Notes

`RationalQ[expr]` gives `True` if `expr` is an explicit integer or an explicit fraction of two
integers. The pattern `_Rational` matches fractions only, so `RationalQ` is the shorter test
when integers should count. `False` does not mean that a number is irrational: an
approximate number, or an exact expression that has not been simplified, gives `False` too.
