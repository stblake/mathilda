### Worked examples

```mathematica
In[1]:= HypergeometricPFQRegularized[{}, {}, z]
In[2]:= HypergeometricPFQRegularized[{1, 2}, {3, 4}, 0]  (* The product of 1/Gamma[3] and 1/Gamma[4] *)
In[3]:= HypergeometricPFQRegularized[{1/2, 1/3}, {3/4, 5/4}, 0.5]
In[4]:= HypergeometricPFQ[{1/2, 1/3}, {3/4, 5/4}, 0.5]/(Gamma[0.75] Gamma[1.25])  (* The definition *)
In[5]:= HypergeometricPFQRegularized[{a, b}, {-1, c}, z]  (* Finite at a pole of the gamma function *)
In[6]:= HypergeometricPFQRegularized[{1.}, {-1., 2.}, 0.5]
In[7]:= HypergeometricPFQRegularized[{-2, a}, {b, c}, z]  (* A polynomial *)
In[8]:= 0.5 HypergeometricPFQRegularized[{1, 1, 1}, {2, 2}, 0.5] - PolyLog[2, 0.5] // Chop  (* The dilogarithm *)
In[9]:= N[HypergeometricPFQRegularized[{1/3}, {1/2, 1/4}, 2], 30]
In[10]:= HypergeometricPFQRegularized[{1/2}, {1, 2}, {0., 1., 2.}]  (* A list as the last argument *)
In[11]:= HypergeometricPFQRegularized[{a}, {b, c}, z]  (* Symbolic calls stay *)
```

### Notes

`HypergeometricPFQRegularized[{a1, ..., ap}, {b1, ..., bq}, z]` is `HypergeometricPFQ` divided by `Gamma[b1] ... Gamma[bq]`. It is entire in every lower parameter.

- When some `bj = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the value is a multiple of `z^(m + 1)`.
- It converges for all `z` when `p <= q`, and for `Abs[z] < 1` when `p = q + 1`, with a continuation beyond.
- The first two arguments must be lists. A list as the third argument is threaded over.
- The derivative is not evaluated.
- See also: `HypergeometricPFQ`, `Hypergeometric0F1Regularized`, `Hypergeometric1F1Regularized`, `Hypergeometric2F1Regularized`.
