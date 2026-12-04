# Experimental context

`` Experimental` `` holds native C kernels for workloads that otherwise run as Wolfram-language code. Each head is written to match a reference definition **exactly** (SameQ, term order included). Its contract can change between releases. `` Experimental`FeynCalc` `` covers FeynCalc-shaped computations; the sources are in `src/experimental/feyncalc/`.

The paired `.m` definitions are timed against these kernels in `benchmarks/123-native-vs-m/`.

## `` Experimental`FeynCalc`DiracTr ``

`` Experimental`FeynCalc`DiracTr[a1, ..., an] `` is the trace of n Dirac gamma matrices in 4 dimensions, with metric `g` (`` Global`g ``):

```
Tr[a1 ... an] = 4 Sum_{perfect matchings M} sign(M) Prod_{(i<j) in M} g[ai, aj]
```

The sum has (n-1)!! terms. In each `g`, the first index is the argument that comes earlier. `DiracTr[]` is `4`, and an odd n gives `0`.

The value is exactly that of this recursion (Rolf Mertig, Woxi issue #2142):

```
diracTr[] := 4;
diracTr[a_, b_] := 4 g[a, b];
diracTr[a_, rest___] := Module[{list = {rest}, n},
  Sum[(-1)^(m + 1) * Expand[g[a, list[[m]]] * diracTr @@ Delete[list, m]],
    {m, 1, Length[list]}]];
```

```
In[1]:= Experimental`FeynCalc`DiracTr[a, b, c, d]
Out[1]= 4 g[a, d] g[b, c] - 4 g[a, c] g[b, d] + 4 g[a, b] g[c, d]

In[2]:= Experimental`FeynCalc`DiracTr[a, b, a, b]
Out[2]= 4 g[a, b]^2 + 4 g[a, b] g[b, a] - 4 g[a, a] g[b, b]

In[3]:= Length[Experimental`FeynCalc`DiracTr @@ Array[x, 14]]
Out[3]= 135135
```

- **Repeated arguments.** Equal factors fold into powers, equal terms add, and zero terms drop out, as `Expand` would do. Indices are not contracted: `g[mu, mu]` stays.
- **Evaluator-free.** The answer is built directly in canonical order, never by calling the evaluator. The `n(n-1)/2` nodes `g[ai, aj]` are shared by reference across all terms, and every node is stamped as an evaluated fixed point.
  - Distinct arguments: the terms are ordered by an LSD radix sort on their factor ranks, with no comparisons.
  - Repeated arguments: factor and term order come from the canonical comparator.
- **Rules on g.** When `g`, an argument's head (through UpValues), or `Plus`/`Times`/`Power` carries rules or attributes, the raw sum is returned wrapped in `Expand`, so the evaluator applies those rules as the recursion would.
- **Size guard.** More than 2^32 terms (n ≥ 22) gives the message `DiracTr::toobig` and the call is left unevaluated.
- **Attributes:** `{Protected}`. The head is symbolic, so it has no packed-array or `Compile` surface.

## `` Experimental`EllipticCurve` ``

This context is native group arithmetic on a short-Weierstrass curve y² = x³ + a x + b over F_p. The sources are in `src/experimental/ec/`.

A curve is `{a, b, p}`, with p an odd prime above 3 and 4a³ + 27b² ≢ 0 (mod p). A point is `{x, y}`, or `{}` for the point at infinity, which is the convention of the in-language code in benchmarks 105 and 106.

| head | value |
|---|---|
| `ECPointQ[curve, P]` | `True` when `P` is on the curve (or is `{}`) |
| `ECAdd[curve, P, Q]` | `P + Q`; `ECAdd[c, P, P]` doubles |
| `ECMultiply[curve, k, P]` | `k P` for any integer `k`; a negative `k` gives `-\|k\| P` |
| `ECLinearCombination[curve, {k1, k2}, {P, Q}]` | `k1 P + k2 Q`, the cost of ECDSA verification |
| `ECOrder[curve]` | the number of points, #E(F_p) |
| `ECCMCurves[D, p]` | the curves over F_p with CM by discriminant D, with their orders |

```
In[1]:= c = {0, 7, 2^256 - 2^32 - 977};
        G = {55066263022277343669578718895168534326250603453777594175500187360389116729240,
             32670510020758816978083085130507043184471273380659243275938904335757337482424};
In[2]:= Experimental`EllipticCurve`ECMultiply[c, 115792089237316195423570985008687907852837564279074904382605163141518161494337, G]
Out[2]= {}
```

- **Exact.** The group law has one answer, so every result is the affine point the textbook formulas give. The benchmarks' CHECK values agree with the in-language formulas and with PARI's `ellmul` / `elladd`.
- **Algorithms.**
  - Scalar multiplication works in Jacobian coordinates with one inversion at the end, and a width-4 NAF with the odd multiples P, 3P, 5P, 7P precomputed.
  - `ECLinearCombination` interleaves the two expansions over one chain of doublings (Shamir's trick).
  - `ECAdd` of two affine points uses the chord-and-tangent formula, with one inversion.
  - With a = 0 the doubling skips the a Z⁴ term.
- **Validation.** The curve is checked to be nonsingular and every point to lie on it, giving `::curve` and `::point`. A non-integer scalar gives `::int`. p is not tested for primality, since a 256-bit test costs more than the arithmetic. A composite p shows up when an inversion fails: `::nprime`, and the call stays unevaluated.
- **Speed** (secp256k1, ms; PARI on the same machine):

  | case | Mathilda | PARI |
  |---|---:|---:|
  | 64 scalar multiplications | 25 | 34 |
  | 48 ECDSA signatures | 19 | 27 |
  | 48 ECDSA verifications | 25 | 53 |
  | 10000 point additions | 60 | 44 |

- **Point counting** (v0.7005, `src/experimental/ec/ec_count.c`). `ECOrder[{a, b, p}]` is #E(F_p), the point at infinity included. The method depends on the curve and its size:
  - p < 2^14: the character sum;
  - a = 0 or b = 0 (j = 0, 1728), any size: Cornacchia gives the six (four) possible traces, and random points pick the right one. secp256k1 takes 2 ms.
  - up to 64 bits: baby-step giant-step over the Hasse interval, on the curve and its quadratic twist (Mestre);
  - beyond 64 bits: Schoof's algorithm. Frobenius on the l-torsion is computed in F_p[x]/(psi_l) with FLINT, and the remaining candidates are finished by baby-step giant-step. A 70-bit curve takes 0.1 s.
  - Schoof has no Elkies primes (SEA), so general 256-bit curves are slow (minutes).
  - `Method -> "CharacterSum" | "ComplexMultiplication" | "BabyStepGiantStep" | "Schoof"` forces one method. The tests cross-check them.
- **CM construction.** `ECCMCurves[D, p]` lists the curves over F_p with complex multiplication by the order of discriminant D < 0, as `{{{a, b, p}, n}, ...}`.
  - Cornacchia writes 4p = t^2 + |D| v^2. The result is `{}` when that is impossible.
  - The j-invariants are the roots of the Hilbert class polynomial of D (FLINT `acb_modular_hilbert_class_poly`) mod p. Each j gives a curve and its twist, with orders p + 1 -+ t.
  - D = -3 and D = -4 give all six (four) twists.
- **Attributes:** `{Protected}`. These are symbolic bignum objects, so the heads have no packed-array or `Compile` surface.

