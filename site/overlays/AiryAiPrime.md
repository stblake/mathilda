### Worked examples

```mathematica
In[1]:= AiryAiPrime[1.]
In[2]:= AiryAiPrime[0]  (* The exact value at the origin *)
In[3]:= N[AiryAiPrime[0], 40]
In[4]:= AiryAiPrime[Infinity]
In[5]:= AiryAiPrime[{-2., 0., 2.}]  (* Oscillates on the left, decays on the right *)
In[6]:= D[AiryAiPrime[z], z]  (* The Airy equation *)
In[7]:= AiryAiPrime[1.0 + 1.0 I]  (* Complex arguments *)
In[8]:= Series[AiryAiPrime[x], {x, 0, 3}] // N
In[9]:= AiryAi[1.3] AiryBiPrime[1.3] - AiryAiPrime[1.3] AiryBi[1.3]  (* The Wronskian is 1/Pi everywhere *)
In[10]:= N[1/Pi]
In[11]:= FindRoot[AiryAiPrime[x], {x, -1}]  (* Where AiryAi has its largest value *)
In[12]:= {NIntegrate[x AiryAi[x], {x, 0, 1}], AiryAiPrime[1.] - AiryAiPrime[0.]}  (* The derivative grows by the integral of x AiryAi[x] *)
```

### Notes

`AiryAiPrime[z]` is the derivative `Ai'(z)` of the Airy function `AiryAi`. Its value at the origin is `-1/(3^(1/3) Gamma[1/3])`, and differentiating once more gives the Airy equation in the form `D[AiryAiPrime[z], z] == z AiryAi[z]`.

- Exact arguments other than 0 and `Infinity` stay symbolic. Use `N[..., n]` for `n` digits.
- `AiryAiPrime[-Infinity]` stays unevaluated: the function oscillates there with growing amplitude and has no limit.
- The function threads over lists.
- See also: `AiryAi`, `AiryBiPrime`, `AiryAiPrimeZero`.
