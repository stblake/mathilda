### Worked examples

```mathematica
In[1]:= RootApproximant[1.4142135623730951]
In[2]:= RootApproximant[N[2^(1/3), 30]]  (* A root of a cubic polynomial *)
In[3]:= RootApproximant[N[Cos[2 Pi/7], 40]]
In[4]:= RootApproximant[0.3333333333333333]
In[5]:= RootApproximant[0.5 + 0.8660254037844386 I]  (* Complex numbers too *)
In[6]:= RootApproximant[N[Sqrt[2] + Sqrt[3], 30]]
In[7]:= RootApproximant[NIntegrate[1/(1 + x^3), {x, 0, Infinity}]/Pi]  (* Guess a closed form from a numerical value *)
In[8]:= RootApproximant[N[2^(1/3), 30], 2]  (* Degree at most 2: only a long fraction fits *)
In[9]:= RootApproximant[1.41421356]  (* Too few digits of Sqrt[2], so the number is taken as the fraction it is *)
In[10]:= RootApproximant[N[Pi, 30]]  (* A transcendental number gives a long fraction, a sign that nothing was found *)
In[11]:= RootApproximant[N[2^(1/3), 30], Method -> {"DegreeCost" -> 50}]  (* A high price on the degree *)
In[12]:= RootApproximant[{0.25, 1.618033988749895}]  (* Threads over lists *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | `Automatic`, or `{"DegreeCost" -> c}` |

`{"DegreeCost" -> c}` subtracts `c` bits from the score of a candidate for each unit of its degree. `Automatic` is the same as `c = 0`. A larger `c` favours rationals and quadratic numbers.

### Notes

- The result is a guess. It agrees with the input to its precision, and its polynomial is short compared with the number of digits that agree, but that is not a proof. Repeat the computation with more digits: a true relation stays the same, a coincidence changes.
- More digits allow larger polynomials to be found. At machine precision expect quadratics with coefficients of up to about four digits.
- Exact rational numbers are returned unchanged. Other exact numbers are first evaluated at machine precision.
- Without a degree limit the degree searched is at most the precision in bits divided by 6, and at most 64.
- See also `Rationalize`, `RootReduce`, `MinimalPolynomial`, `FindIntegerNullVector`.
