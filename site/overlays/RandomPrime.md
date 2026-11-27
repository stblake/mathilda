### Worked examples

```mathematica
In[1]:= SeedRandom[42]; RandomPrime[100]  (* a prime up to 100, reproducible after SeedRandom *)
```

```mathematica
In[1]:= SeedRandom[42]; RandomPrime[{10^9, 10^10}]  (* a prime in a range *)
```

```mathematica
In[1]:= SeedRandom[1]; RandomPrime[10, {2, 5}]  (* an array of primes *)
```

```mathematica
In[1]:= SeedRandom[2]; Tally[RandomPrime[7, 4000]]  (* uniform over the primes 2, 3, 5, 7 *)
```

```mathematica
In[1]:= SeedRandom[3]; IntegerLength[RandomPrime[{2^511, 2^512}], 2]  (* a 512-bit prime *)
```

```mathematica
In[1]:= SeedRandom[5]; PackedArrayQ[RandomPrime[1000, 10^4]]  (* machine-width output is a packed buffer *)
```

```mathematica
In[1]:= RandomPrime[{1, 2}]  (* the only prime in the range *)
```

```mathematica
In[1]:= RandomPrime[{24, 28}]  (* a prime-free range: RandomPrime::noprime, unevaluated *)
```

### Notes

- `RandomPrime[imax]` is the same as `RandomPrime[{2, imax}]`. Every prime in the range is equally likely: candidates are drawn uniformly from 2 and the odd numbers in range, and composites are rejected with `PrimeQ`'s own test.
- `RandomPrime[range, n]` and `RandomPrime[range, {n1, n2, ...}]` give lists and arrays. Below `2^63` the result is a packed integer buffer.
- `SeedRandom` makes the sequence reproducible, as in the examples. Without it, every call differs.
- A prime-free range issues `RandomPrime::noprime`. Malformed ranges and dimensions issue `intp`, `prmrng` or `posdim`. In each case the call stays unevaluated.
- Attributes: `Protected`.
