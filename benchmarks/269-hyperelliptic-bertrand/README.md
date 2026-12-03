# 269: Bertrand's hyperelliptic integration against Trager and GeneralisedGoursat

`Integrate[f, x, Method -> "Bertrand"]` (`src/internal/bertrand/`, Bertrand ISSAC '94)
decides elementary integrability for one square root over Q(x) of genus >= 1. This
benchmark runs it on one corpus beside the two other decision procedures that cover
those integrands: `Method -> "Trager"` (every simple radical) and
`Method -> "GeneralisedGoursat"` (pseudo-elliptic `F/R^p`). It also runs the
Automatic cascade, where Bertrand now runs just before Trager. All verdicts are
Mathilda's own, and no external oracle is used:

| status | meaning |
|---|---|
| VERIFIED | an elementary antiderivative with `PossibleZeroQ[D[F, x] - f]` True |
| SPECIAL | a verified antiderivative in non-elementary functions (EllipticF, Hypergeometric2F1, ...): the Automatic cascade on a non-elementary integral |
| UNVERIFIED | an antiderivative that PossibleZeroQ does not confirm but is numerically right (30 digits, 3 points) |
| WRONG | an antiderivative that is numerically wrong |
| CERT | a non-elementarity certificate (`{"not elementary", reason}`) |
| DECLINE | no verdict |
| OUTSCOPE | Bertrand's decline on a genus-0 radicand (outside its class by definition) |
| TIMEOUT | past the per-case limit (60 s by default) |

Across methods it also checks:

| flag | meaning |
|---|---|
| DISAGREE | one method VERIFIED where another gave CERT |
| FALSECERT | CERT on a case that is elementary by construction |
| FALSEELEM | VERIFIED on a case that a theorem makes non-elementary |

```bash
python3 tools/bertrand/bertrand_stress.py                      # build the corpus, run all four methods, REPORT.md
python3 tools/bertrand/bertrand_stress.py --methods Bertrand,Trager --jobs 8
python3 tools/bertrand/bertrand_stress.py --families B3,B8 --no-rebuild
python3 tools/bertrand/bertrand_stress.py --retabulate         # REPORT.md from results/latest.json
python3 tools/bertrand/bertrand_stress.py --check              # the nightly ctest gate (bertrand_stress); writes nothing
```

`REPORT.md` is the latest run. `results/<date>.json` holds every run's raw data, and
`history.jsonl` gets one line per run (counts per method and status), so the diff of
`REPORT.md` is a week's progress. Times depend on machine load, which the report
records. The verdicts and wrong answers do not.

## Corpus (`corpus.tsv`, regenerated each run)

| family | source | expect |
|---|---|---|
| B1 paper | the examples of Bertrand's Sec 3 (genus 1, 2, 9) | elem / "" |
| B2 constructed | `d/dx[(a/b) y + Sum c_k Log[(u_k + v_k y)/(u_k - v_k y)]]`, `y^2 = f` random squarefree of degree `2g + 1`, g = 1..6 | elem |
| B3 torsion | `f = u^2 - c a^n`, `n deg a = 2g + 1`: the divisor `[a, u]` has order exactly `n` (3 .. 13), plus composite `n deg a` | elem |
| B4 nonelem | first kind `x^k/y` (k < g), second kind (g <= k <= 2g - 1), and generic third kind `P/(Q y)` | nonelem / "" |
| B5 even | B2/B3 under `x -> 1/x` (a rational root moved to infinity), Pell units `Log[u + Sqrt[u^2 - c]]` whose radicand has no rational root (the Q(theta) path) | elem |
| B6 trager-corpus | the one-square-root cases of `tests/data/trager_stress_corpus.m` that pass Bertrand's gate | as recorded |
| B7 goursat-corpus | the square-root cases of the GeneralisedGoursat corpora (`benchmarks/265-goursat-stress/corpus.tsv`) | as recorded |
| B8 scaling | the torsion family for g = 7..10 (orders up to 21); a denominator of growing degree | elem |
| B9 nested | B2-style integrands of genus 1-3 and a first-kind one pulled back by `u = Sqrt[x]`, `x^(1/3)`, `Sqrt[1 + x^2]` (nested radicals, through Unnest.m), the paper's 3.3 under `u = Sqrt[x]`, a quartic over Q(theta), a genus-0 image | elem / nonelem |

`tools/bertrand/make_corpus.m` (seeded, run by `./Mathilda -file`) writes B1-B5, B8 and B9.
B6 and B7 are read from their files and filtered through
`Integrate`CascadeGateQ["Bertrand", f, x]`.

## What makes Bertrand fast

The paper's speed-up over Trager comes from replacing Trager's ideal and Popov-form
arithmetic with Cantor's polynomial gcds in the Jacobian. Mathilda's implementation
adds the following, each motivated by a case in this corpus:

- Residues come in pairs `+-r`. The divisor of `-r` is the conjugate of that of `r`,
  so basis divisors are `E - sigma(E)` and are built by Hensel lifting and CRT. There
  is no reduction in characteristic 0.
- `n E` is principal iff one extended Euclidean algorithm on `(A^n, B_n)` stops at the
  right degree. This replaces the paper's `NTimesDivi`.
- The order mod p is found by baby-step giant-step with a geometrically grown bound,
  `O(Sqrt[order])`. It needs one search at `p1` and a few multiplications at `p2`,
  plus three screening primes, which refute a candidate order that kills the divisor
  at `p2` only by chance.
- When the field of all residues is large, Trager's per-orbit construction and its
  trace certificate run first. They work over the field of one residue.
- On an even-degree model over Q(theta), the residue polynomial is built from traces in
  `Q(theta)[x]/(Q)`, not from a symbolic resultant (19 s down to 0.2 s on a sextic
  theta). The residue field is Q(theta) itself when every residue is rational.
