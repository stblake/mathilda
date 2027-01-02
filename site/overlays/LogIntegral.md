### Worked examples

```mathematica
In[1]:= LogIntegral[2.]
In[2]:= ExpIntegralEi[Log[2.]]  (* The same function in another variable *)
In[3]:= N[LogIntegral[2], 40]
In[4]:= {LogIntegral[0], LogIntegral[1], LogIntegral[Infinity]}
In[5]:= LogIntegral[{0.5, 2., 10.}]
In[6]:= LogIntegral[1. + I]  (* Complex arguments *)
In[7]:= D[LogIntegral[z], z]
In[8]:= Integrate[1/Log[x], x]
In[9]:= {NIntegrate[1/Log[x], {x, 2, 10}], LogIntegral[10.] - LogIntegral[2.]}
In[10]:= FindRoot[LogIntegral[x], {x, 1.5}]  (* Its only zero above 1, the Ramanujan-Soldner constant *)
In[11]:= {PrimePi[10^6], LogIntegral[10.^6], 10.^6/Log[10.^6]}  (* A count of primes, this function, and the cruder estimate x/Log[x] *)
In[12]:= N[LogIntegral[10^6], 30]
```

### Notes

`LogIntegral[z]` is the logarithmic integral `li(z)`, the principal value of `Integrate[1/Log[t], {t, 0, z}]`, equal to `ExpIntegralEi[Log[z]]`. The integral from 2, often written `Li(x)`, is `LogIntegral[x] - LogIntegral[2]`.

- It has a logarithmic singularity at 1, where the value is `-Infinity`. In the complex plane the branch cut runs along the real axis from `-Infinity` to 1; on `0 < x < 1` the real principal value is returned.
- Exact arguments other than 0, 1 and `Infinity` stay symbolic. Use `N[..., n]` for `n` digits.
- By the prime number theorem `PrimePi[x]` is asymptotic to `LogIntegral[x]`.
- See also: `ExpIntegralEi`, `PrimePi`, `RiemannR`.
