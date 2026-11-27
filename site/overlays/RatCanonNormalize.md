### Worked examples

```mathematica
In[1]:= RatCanonNormalize[1/x + 1/y]  (* combined over one denominator *)
```

```mathematica
In[1]:= RatCanonNormalize[1/(x - 1) - 1/(x + 1)]  (* the denominator comes out expanded *)
```

```mathematica
In[1]:= Together[1/(x - 1) - 1/(x + 1)]  (* the user-level Together keeps it factored *)
```

```mathematica
In[1]:= RatCanonNormalize[(E^(2 x) - 1)/(E^x - 1)]  (* the power E^x is one transcendental generator *)
```

```mathematica
In[1]:= RatCanonNormalize[(x^2 - 2)/(x - Sqrt[2])]  (* a number-field GCD cancels the radical factor *)
```

```mathematica
In[1]:= RatCanonNormalize[1/(1 + I x) + 1/(1 - I x)]  (* the unit I is an algebraic generator with I^2 = -1 *)
```

```mathematica
In[1]:= RatCanonNormalize[x/(5 - x^2)]  (* the denominator is sign-normalised *)
```

```mathematica
In[1]:= RatCanonNormalize[1 + Sin[x]/x]  (* the Sin kernel is outside the tower: the call declines *)
```

### Notes

- This is an internal test entry point of the rat_canon engine, the unified rational-function normaliser that `Together` tries first on exact input. It is exposed so the engine can be tested on its own. Use `Together` in normal work.
- It returns the engine's raw output: one fraction, with the denominator expanded and sign-normalised. `Together` can present the same fraction differently, keeping a factored denominator, as in the third example.
- It models transcendental kernels such as `E^x` and `Log[x]` as free generators, and `I` and radicals as algebraic generators with their minimal relations.
- It declines and stays unevaluated on inexact input, on kernels outside the tower such as `Sin`, and on radical cases that only `Together`'s classical path handles.
- Attributes: `Protected`.
