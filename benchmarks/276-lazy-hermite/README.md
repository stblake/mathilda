# 276: lazy Hermite reduction -- where the integral basis dominates

Question: on which curves does the integral basis (van Hoeij's, `general record`)
dominate the cost of integrating an algebraic function whose integral is
purely algebraic, so that a lazy Hermite reduction (Bronstein, INRIA RR-3562,
1998) could pay? The integrand is `d/dx (y/(x - 7))` on every curve: its pole is
a smooth point, so the lazy reduction would need no basis change there.

- `corpus.m`: `lazyCorpus` (families S, K, P, D, M: 32 curves) and `lazyCorpusX`
  (parameters pushed: 12 curves).
- `run.sh [first last]` / `runX.sh [first last]`: one process per curve; stage
  times read from the Trager verbose trace; results in `results/`.

## Results (v0.7308, 2026-12-17)

Basis share of total time: S 40-60%, D 45-75%, M 50-75%, K 50-67%, P 78-92%,
X 93-99%. With a parameter, a tacnode at the roots of x^k - a costs
1.1 / 2.6 / 6.3 / 16.1 / 42.2 s in the basis for k = 4 / 8 / 12 / 16 / 20,
against 0.10-1.04 s in Hermite reduction; y^8, y^9 over x^4 - a: 13.2 s and
33.3 s against 0.18 s and 0.81 s. The share is a ceiling on the lazy saving:
making the basis suitable (RR-3562 section 3) works at the same singular points.
