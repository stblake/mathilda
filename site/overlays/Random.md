### Worked examples

```mathematica
In[1]:= SeedRandom[1]; Random[]  (* A real number between 0 and 1 *)
In[2]:= SeedRandom[1]; RandomReal[]  (* The same draw with the newer name *)
In[3]:= SeedRandom[2]; Table[Random[Integer, {1, 6}], {10}]  (* Ten throws of a die *)
In[4]:= SeedRandom[2]; Table[Random[Integer], {10}]  (* Without a range: 0 or 1 *)
In[5]:= SeedRandom[3]; Random[Real, {-1, 1}]
In[6]:= SeedRandom[3]; Random[Real, {0, 1}, 30]  (* With 30 digits *)
In[7]:= SeedRandom[4]; Random[Complex]  (* In the unit square *)
In[8]:= SeedRandom[4]; Random[Complex, {-1 - I, 1 + I}]  (* In the rectangle with these corners *)
In[9]:= SeedRandom[5]; Union[Table[Random[Integer, {3/2, 9/2}], {50}]]  (* Integers inside a range with non-integer ends *)
In[10]:= SeedRandom[6]; 4. Count[Table[Random[]^2 + Random[]^2 < 1, {2000}], True]/2000  (* A rough estimate of Pi *)
```

### Notes

- `Random` is kept for older programs. New code should use `RandomReal`, `RandomInteger` and `RandomComplex`, which can also produce a whole array in one call.
- `Random[type, range]` takes `Real`, `Integer` or `Complex`. A single number `max` as range means `{0, max}`. Both ends of an integer range are included.
- `Random[Real, range, n]` and `Random[Complex, range, n]` give numbers of precision `n`.
- The results depend on the state of the generator. Use `SeedRandom` to get the same numbers again.
- See also `RandomReal`, `RandomInteger`, `RandomComplex`, `SeedRandom`.
