### Worked examples

```mathematica
In[1]:= Product[k, {k, 1, n}]  (* A symbolic product in closed form *)
In[2]:= Product[k^2, {k, 5}]  (* A numeric range is multiplied out; the lower limit defaults to 1 *)
In[3]:= Product[2 k, {k, {1, 3, 5}}]  (* The index can run over a list *)
In[4]:= Product[i + j, {i, 1, 2}, {j, 1, i}]  (* Nested products *)
In[5]:= Product[k, k]  (* The indefinite product, starting from 1 *)
In[6]:= Product[k, {k, 1, 0}]  (* An empty range gives 1 *)
```

```mathematica
In[1]:= Product[(k + 1)/(k + 2), {k, 1, n}, Method -> "Telescoping"]  (* Neighbouring factors cancel *)
In[2]:= Product[k^2 + 1, {k, 1, n}, Method -> "Rational"]  (* Rising factorials of the complex roots *)
In[3]:= Product[a^k, {k, 1, n}, Method -> "Geometric"]
In[4]:= Product[1 - q^k, {k, 1, n}, Method -> "QProduct"]
```

```mathematica
In[1]:= Product[1 - x^2/k^2, {k, 1, Infinity}]  (* Euler's product for the sine *)
In[2]:= Product[1 - 1/Prime[k]^2, {k, 1, Infinity}]  (* Over the primes: 1/Zeta[2] *)
In[3]:= Product[Cos[x/2^k], {k, 1, Infinity}]  (* Viete's product *)
In[4]:= Product[1 - q^k, {k, 1, Infinity}, Assumptions -> 0 < q < 1]
```

```mathematica
In[1]:= Product[1 + 1/k, {k, 1, Infinity}]  (* A divergent product gives a message and is returned as it is *)
In[2]:= Product[1 - 1/k, {k, 2, Infinity}]  (* One that tends to zero has the value 0 *)
```

```mathematica
In[1]:= Log[Product[1 + 1/k^2, {k, 1, 50}]] - Sum[Log[1 + 1/k^2], {k, 1, 50}] // N // Chop  (* The logarithm of a product is the sum of the logarithms *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Assumptions` | `$Assumptions` | Conditions on the parameters, in force while the product is computed. |
| `GenerateConditions` | `False` | Accepted. It has no effect: no conditions are attached to an infinite product. |
| `GeneratedParameters` | `None` | Accepted. It has no effect: an indefinite product is returned without an arbitrary constant. |
| `Method` | `Automatic` | `Automatic` or the name of one algorithm, below. |
| `Regularization` | `None` | Accepted. It has no effect: a divergent product stays unevaluated. |
| `VerifyConvergence` | `True` | `False` skips the convergence test made before an infinite product is attempted. |

Values of `Method`. A named method runs alone: if it does not apply, the product stays unevaluated.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Tries all the families in a fixed order, the cheapest first. |
| `"Telescoping"` | Rational factors whose numerator and denominator are shifts of each other. The answer is a rational function. |
| `"Rational"`, `"Hypergeometric"` | Factors the rational function into linear factors and returns `Pochhammer` or `Factorial` terms. |
| `"Geometric"`, `"PolynomialExponential"` | Factors of the form `c^p(k)`, by summing the exponent. |
| `"QProduct"` | Factors linear in `q^k`, as `QPochhammer`. |

### Notes

- `Product` has the attribute `HoldAll`. The index is local, and the limits are evaluated before the body.
- `Product[f, k]` is the product of `f` from 1 to `k - 1`, so its value at `k + 1` divided by its value at `k` is `f`.
- A numeric range of up to 10^4 factors is multiplied out. A longer one tries a closed form first.
- An infinite product that tends to `0` is given the value `0`. One that tends to infinity, or has no limit, gives `Product::div`.
- `N` of a product that stays unevaluated uses `NProduct`.
- See also `Sum`, `NProduct`, `Pochhammer`, `QPochhammer`, `Factorial`.
