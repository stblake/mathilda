### Worked examples

```mathematica
In[1]:= AiryBiPrime[1.]
In[2]:= AiryBiPrime[0]  (* The exact value at the origin *)
In[3]:= N[AiryBiPrime[0], 40]
In[4]:= AiryBiPrime[Infinity]
In[5]:= AiryBiPrime[{-2., 0., 2.}]  (* Oscillates on the left, grows on the right *)
In[6]:= D[AiryBiPrime[z], z]  (* The Airy equation *)
In[7]:= AiryBiPrime[1.0 + 1.0 I]  (* Complex arguments *)
In[8]:= Series[AiryBiPrime[x], {x, 0, 3}] // N
In[9]:= FindRoot[AiryBiPrime[x], {x, -2.3}]  (* The first zero on the negative axis *)
In[10]:= Integrate[AiryBiPrime[x], x]
In[11]:= {NIntegrate[x AiryBi[x], {x, 0, 1}], AiryBiPrime[1.] - AiryBiPrime[0.]}  (* The derivative grows by the integral of x AiryBi[x] *)
```

### Notes

`AiryBiPrime[z]` is the derivative `Bi'(z)` of the Airy function `AiryBi`. Its value at the origin is `3^(1/6)/Gamma[1/3]`, and differentiating once more gives the Airy equation in the form `D[AiryBiPrime[z], z] == z AiryBi[z]`.

- It grows like `x^(1/4) Exp[2/3 x^(3/2)]/Sqrt[Pi]` for large positive `x`.
- Exact arguments other than 0 and `Infinity` stay symbolic. Use `N[..., n]` for `n` digits.
- `AiryBiPrime[-Infinity]` stays unevaluated: the function oscillates there with growing amplitude and has no limit.
- The function threads over lists.
- See also: `AiryBi`, `AiryAiPrime`, `AiryBiPrimeZero`.
