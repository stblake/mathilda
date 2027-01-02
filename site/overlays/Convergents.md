### Worked examples

```mathematica
In[1]:= Convergents[{1, 2, 2, 2, 2}]  (* The partial values of 1 + 1/(2 + 1/(2 + ...)) *)
In[2]:= Convergents[47/17]  (* A rational number ends with itself *)
In[3]:= ContinuedFraction[47/17]  (* The terms behind the previous result *)
In[4]:= Convergents[Pi, 5]  (* The first five convergents, among them 22/7 and 355/113 *)
In[5]:= Convergents[GoldenRatio, 8]  (* Ratios of Fibonacci numbers *)
In[6]:= Convergents[2.75]  (* An approximate number uses the terms its precision supports *)
In[7]:= Convergents[{a, b, c}]  (* Symbolic terms work too *)
In[8]:= Convergents[{1, 2, 3, 4}, 2]  (* Only the first two *)
In[9]:= Last[Convergents[{3, 7, 15, 1}]] == FromContinuedFraction[{3, 7, 15, 1}]
In[10]:= N[Convergents[Sqrt[2], 6] - Sqrt[2]]  (* The errors alternate in sign and shrink *)
In[11]:= Select[Convergents[Sqrt[7], 12], Numerator[#]^2 - 7 Denominator[#]^2 == 1 &]  (* Solutions of the Pell equation x^2 - 7 y^2 = 1 *)
```

### Notes

- `Convergents[{a0, a1, ...}]` takes the terms of a continued fraction. `Convergents[x]` and `Convergents[x, n]` take a number, and use the terms `ContinuedFraction` gives for it.
- Each convergent `p/q` of a number is closer to it than any other fraction with a denominator up to `q`, apart possibly from the very first.
- The expansion of a quadratic irrational such as `Sqrt[2]` is periodic and infinite, so `Convergents[Sqrt[2]]` stays unevaluated. Give a number of terms.
- See also `ContinuedFraction`, `FromContinuedFraction`, `Rationalize`.
