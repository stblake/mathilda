# Benchmark 268: algebraic curves, Mathilda against AXIOM, FriCAS and PARI/GP

A stress test of `src/alg_curves` (the `AlgebraicCurve` package). The corpus is
180 curves and curve pairs. Each answer is checked against independent
implementations in three other systems and against closed-form expectations,
plus a fuzz sweep of malformed and extreme inputs.

```bash
python3 corpus.py                                  # corpus.jsonl (deterministic, seeded)
python3 run.py --systems mathilda,fricas,axiom,pari --jobs 6 --timeout 60
python3 compare.py                                 # REPORT.md
python3 fuzz.py                                    # results/fuzz.jsonl (one process per input)
```

`--only REGEX` runs a subset, and later stages read the earlier ones' results.
Pari referees Mathilda's and FriCAS's answers, so run it last.

## Systems and what each contributes

| system | algorithm of its own | used for |
|---|---|---|
| FriCAS 1.3.6 | `AlgebraicFunctionField` (Trager's integral bases) | `genus()`, `integralBasis()`, `absolutelyIrreducible?()`; a non-monic curve is given as its monic model w = lc·y, the same function field |
| AXIOM (Daly) | `PAFF` over `PseudoAlgebraicClosureOfRationalNumber` (Haché: blow-up desingularisation trees) | `genus()`, `singularPoints()` (degree-weighted: one entry per conjugate set), `lBasis(k·P)` dimensions, `intersectionDivisor`; also `AlgebraicFunctionField` genus |
| PARI/GP 2.17.3 | elliptic and genus-2 machinery, root finding, linear algebra | see below |

Pari checks Mathilda's output in GP arithmetic:

- **integral basis:** the Q[x]-module of Mathilda's basis equals FriCAS's. The change-of-basis matrix has polynomial entries and a constant determinant.
- **j-invariant:** `ellinit(ellfromeqn(f)).j` against `JInvariant`.
- **Weierstrass form:** the j of `WeierstrassForm`'s v² = u³ + Au + B.
- **τ:** `ellj(τ)` of the 30-digit `RiemannMatrix`.
- **period lattice:** Weierstrass long forms (differential dx/f_y = dx/(2y + a₁x + a₃)). `PeriodMatrix` spans `E.omega`'s lattice by a unimodular change.
- **Abel map:** (ellpointtoz(P) − ellpointtoz(P₀))/A − AbelMap must lie in Z + τZ.
- **genus 2:** Mathilda's 30-digit Ω and `HyperellipticForm` against Pari.
  - Pari sums the ten even theta constants of Ω itself, by direct summation.
  - From them it forms h₄ = Σθ⁸, h₁₀ = Πθ² and h₁₂ = Σ over the 15 Göpel quadruples of Π θ⁴ over the complement.
  - The weight-zero invariants (h₁₂/h₁₀)⁵/h₁₀, (h₁₂/h₁₀)³h₄/h₁₀ and h₄⁵/h₁₀² must equal I₂⁵/I₁₀, I₂³I₄/I₁₀ and I₄⁵/I₁₀², with I₂, I₄, I₁₀ from `genus2igusa` of the form, to 10⁻¹⁵.
  - This checks the homology, the periods, the symplectic reduction and the hyperelliptic model at once.
- **intersections:** after a generic projective change of coordinates, `factor(polresultant(F, G, y))` gives every root with a multiplicity. Each must equal Mathilda's I_P at the one point above it.
- **monodromy:**
  - Pari takes the branch points as the roots of disc_y(f)·lc_y(f) and tracks `polroots` around a small circle about each one.
  - The resulting cycle types must match Mathilda's.
  - The same loops, plus one around infinity, give a numerical genus by Riemann–Hurwitz (`pgenus`), a further genus vote.

Closed-form expectations:

| family | genus |
|---|---|
| smooth plane curve of degree d | (d−1)(d−2)/2 |
| y² = squarefree P of degree n | ⌊(n−1)/2⌋ |
| superelliptic | Riemann–Hurwitz |
| Fermat, Klein, Picard | known |
| Newton polygon | Baker's interior-point count |

The smooth and Newton-polygon formulas are marked "soft": they hold only for nondegenerate coefficients.

## Files

| file | contents |
|---|---|
| `corpus.py` / `corpus.jsonl` | the corpus |
| `run.py`, `mathilda_prelude.m`, `pari_adapter.py` | drivers: Mathilda in batches (per-test `TimeConstrained`), FriCAS/AXIOM one process per case, Pari one per case |
| `compare.py` → `REPORT.md` | the join: one verdict per (check, case), status counts, timings |
| `fuzz.py`, `fuzz_inputs.txt` → `results/fuzz.jsonl` | malformed / degenerate / extreme inputs, one Mathilda process each: CRASH, HANG, UNEVAL, VALUE |
| `results/*.jsonl` | raw records |
