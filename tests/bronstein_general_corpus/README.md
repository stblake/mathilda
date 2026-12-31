# Adversarial corpus for the general Bronstein engine

399 cases for `` Bronstein`Private`brGeneralIntegrate `` (arbitrary algebraic functions
at any level of a Log/Exp tower; [B90] = M. Bronstein, JSC 9 (1990) 117-173), 22 families
with a size parameter, a fuzzer, and a comparison with FriCAS. No recorded verdict comes
from an integrator: elementary cases are derivatives or carry an argument, non-elementary
ones carry a proof (`"why"`, with the lemmas in the header of `corpus.m`).

## Running

    python3 run.py --engine DIR [--mode general|ship] [--filter RE] [--cat a,b] [--time 60] [--jobs 2] [--out F.json]
    python3 run.py --engine DIR --expr 'D[x^x (1+x)^x, x]'
    (cd DIR && ./Mathilda -file .../validate.m)          # the corpus itself: D[F] = f
    python3 fuzz.py --engine DIR --seeds 501 515 --count 20 --cap 8 [--kind rde] --out F.tsv
    python3 scaling.py --engine DIR --time 60 [--family RE] [--no-fricas] --out F.json
    python3 fricas/fricas.py --engine DIR --compare results/engine4-general.json --out fricas/results.json

One process per case, with a wall-clock cap and a resident-memory cap (3 GB). The engine
gets 0.8 of `--time`: 48 s of 60. The classes are explained at the top of `run.py`; exit
status 1 means WRONG, FALSE-CERT or ANSWERED-NE. The check compares D[r, x] with f at 11
points, 100 digits; the first three lie by the engine's sample point 37/17.

## Status

The findings below are about engine4. Fixed in v0.7650: the three false certificates
(finding 1), the sign in `brGSplitVectors` (finding 3) and P-8. V-1..V-3 were added later: false
certificates found by a review of the proofs, fixed in v0.7650 too.

## Recorded results

| file | engine | commit |
|---|---|---|
| `results/engine4-general.json`, `engine4-ship.json`, `scaling-engine4.json` | engine4 | e5dcd3204 |
| `results/engine2-general.json` (370 cases), `scaling-engine2.json` (3 families) | engine2 | c18f242de |
| `fricas/results.json` | FriCAS 1.4.0, sbcl 2.6.11 | |

Seconds were taken on a shared, loaded laptop: read them to about a factor of 2.

engine4, direct call (`--mode general`):

| category (truth) | cases | OK | BRANCH | FALSE-CERT | INTERNAL | TIMEOUT | UNIMPL | DECLINE | UNVERIFIED |
|---|---|---|---|---|---|---|---|---|---|
| paper | 6 | 6 | | | | | | | |
| elementary | 153 | 143 | | 3 | 1 | 6 | | | |
| nonelementary | 45 | 43 | | | | 2 | | | |
| nearmiss (elementary) | 14 | 13 | | | | 1 | | | |
| nearmiss (nonelementary) | 20 | 19 | | | | 1 | | | |
| logpart (elementary) | 49 | 48 | | | | 1 | | | |
| logpart (nonelementary) | 11 | 9 | | | | 1 | 1 | | |
| edge (elementary) | 93 | 58 | 10 | | 1 | 1 | 17 | 5 | 1 |
| edge (nonelementary) | 5 | 4 | | | | 1 | | | |
| total | 396 | 343 | 10 | 3 | 2 | 14 | 18 | 5 | 1 |

`Integrate[f, x, Method -> "Bronstein"]` (`--mode ship`): OK 363, UNIMPL 19, TIMEOUT 10,
FALSE-CERT 3 (the same three), UNVERIFIED 1 (X-p1, equal to F by inspection).

## Findings, worst first

### 1. False certificates: two general powers with variable exponents (P-1, P-3, P-7)

    D[x^x (1 + x)^x, x]      -> NonElementary; the integral is x^x (1 + x)^x
    D[x^x Log[x]^x, x]       -> NonElementary

`Integrate` with Method -> "Bronstein" prints `Integrate::nonelem` for them. Plain
`Integrate` answers both. The likely cause is the C builtin `` Risch`ParametricRischDE ``,
which `brPRDEMono` (Oracles.m) calls with the kernels `Last /@ K["surf"]`. It gives a false
"NoSolution" when a kernel is spelled as a general power:

    Risch`ParametricRischDE[Log[1+x] + x/(1+x), {D[x^x,x] + (Log[1+x] + x/(1+x)) x^x},
                            x, {Log[x], Log[1+x], x^x}]        -> "NoSolution"; x^x solves it

With the kernel E^(x + x Log[x]) (and that function in place of x^x) it finds the
solution. Same in engine2, engine3 and engine4. P-6 has class OK, but this bug alone would
produce its certificate, so it is no evidence. engine2 also certified
D[x^x/(x + Log[x]), x] (P-2) and R-17; engine4 answers both.

### 2. Wrong answers

None in the 396 cases or in the fuzz runs.

### 3. Regression from engine2 to engine4: the sign in brGSplitVectors

E-nl-6, `D[Log[x + Sqrt[Log[x] + Sqrt[Log[x]]]], x]`: 2.8 s before, no answer in 240 s now.
In genus 0 `brGSplitVectors` turns the residue vector {3, -1} into -1 times {-3, 1}, and
`brGDivisorGenerator` does not finish for {-3, 1}. With `brGSplitVectors` overridden in
memory to return {{1, c}}:

| case | engine2 | engine4 | engine4 with the override |
|---|---|---|---|
| E-nl-6 | 2.8 s | over 240 s | 2.2 s |
| E-co-3 | 3.0 s | over 240 s | 1.6 s |
| M-11a (M-11b is alike, not tried) | 2.3 s | over 48 s | 2.2 s |
| rad-depth-log n = 2 | 1.5 s, 285 leaves | 5.9 s, 1935 leaves | 1.8 s, 285 leaves |
| G5-1 | 33 s | over 240 s | 37 s |
| E-co-10 | over 48 s | over 240 s | over 38 s: another cause |

### 4. Internal errors

* `brDFFromSurface`, P-8: `D[E^(x Log[x] + x) (1 + x)^x, x]`.
* `kInvNotScalar`, X-p1: a symbolic parameter, `D[Sqrt[aa + Sqrt[Log[x]]], x]`.

The `brDFTowerOrder` errors of engine2 (E^Sqrt[1 + 1/x], T-1..3) and those for x^Sqrt[2]
and x^x are gone.

### 5. No verdict

* Timeouts at 48 s: E-nl-6, E-co-3, E-co-10, E-h-9, N-30, M-11a, M-11b, L-al7, L-ali,
  G4-3, G5-1, G5-3, X-a1, X-al9b. Rerun with 240 s: E-nl-6, E-co-3, E-co-10, N-30, G5-1
  and X-a1 still time out, L-ali ends UNIMPL after 53 s; the other seven were not rerun.
  G4-3 (24 s) and G5-3 (38 s) finished in engine2. `--mode ship` decides seven of
  the fourteen by its other routes (E-co-3, E-co-10, E-h-9, M-11b, L-ali, G4-3, X-a1) and
  itself times out on E-ne-5, H-21 and X-al9.
* Transcendental constants: 11 of the H cases, X-p2, X-p3. This is the accept list at
  work. In each H constant case the constant is a hidden zero or a hidden equality, where a
  certificate would be false; none was given, in either mode. H-3, 4, 8, 9, 13, 18
  (algebraic) and H-15, Gamma[1/2]^2 - Pi, are answered.
* Kernels that differ by a constant: T-9 (Log[2 x] with Log[x]), T-10 (Log[-x] with
  Log[x]), X-d9 (E^(x + 1) with E^x).
* L-nf9, L-ali: the order of a divisor class over an algebraic extension. In L-nf9 the
  extension is only the constant Sqrt[2].
* T-7: a square whose root vanishes at the sample point 37/17.
* H-19..H-23: trigonometric, inverse or undefined functions of x (declined).

BRANCH (right near 37/17, wrong on another branch): D-1, X-z1, X-z4, X-d1, X-r1, X-r4,
X-b1..b4. X-al9 is UNVERIFIED because D of its 1382 leaves is slow; central differences
with step 10^-20 agree with f to about 10^-42 at three points, so the answer is right there.

### 6. Slowest and largest verified answers

Median 0.56 s, 90 % within 2.1 s. Slowest: G5-2 36 s, D-6 35 s, E-ca-5 32 s, L-xs5 22 s,
E-ne-5 15 s, X-k3 14 s, N-22 10 s, P-4 10 s. Largest (leaves): E-ne-5 3884, D-6 2321,
L-v7 2120, E-ca-5 1502, L-nf7 1105, E-ne-4 969, X-k3 910.

## Fuzzing

engine4, 540 random derivatives, 8 s each: 463 OK, 74 TIMEOUT, 1 UNIMPL, 2 skipped; no
wrong answer and no false certificate. The generator makes no x^x and no transcendental
constants, so it could not have found item 1.

## Scaling (engine4, 48 s cap)

| family | last size that finished | first that did not |
|---|---|---|
| height-log, iterated Log | 8: 16 s (about doubles per level) | 10 |
| height-exp, iterated Exp | 5: 0.34 s | none tried |
| height-logs, independent Logs | 8: 39 s | 10 |
| rad-depth, nested square roots | 4: 32 s (0.09, 0.35, 2.3, 32) | 5 |
| rad-depth-log, the same in a Log | 2: 5.9 s | 3 (engine2 too) |
| compositum, square roots over Log[x] | 3: 4.1 s | 4 |
| compositum-exp | 3: 24 s | 4 |
| base-degree, square roots of x below | 2: 3.6 s | 3 |
| rad-index | 16: 23 s | 20 |
| constant-degree | 12: 3.7 s | none tried |
| pole-order, pole-order-nested | 32: 4.6 s, 16: 4.3 s | none tried |
| poly-degree, -exp, -ne | 64: 35 s, 32: 14 s, 32: 5.0 s | none tried |
| rde-pole | 32: 3.0 s | none tried |
| rde-nested | 16: 15 s | 32 |
| genus, torsion n | 11: 2.2 s | 13 (a jump, not explained) |
| residues, different residues | 5: 11 s | 6 |
| residue-degree | 6: 0.31 s | none tried |
| coefficients | none; engine2: 8 digits, 24 s | 1; engine2: 16 |
| nested-logpart | none; engine2: 8, 15 s | 1; engine2: 16 |

The last two have the integrand shape of finding 3. The algebraic degree over the tower is
the limit: another square root costs a factor of about 4 to 40. Degrees and pole orders
are cheap.

## FriCAS

All 396 cases, 60 s cap. FriCAS decides 274: 202 correct elementary antiderivatives; 5
more that are correct but keep erfi with a hidden zero coefficient (H-6, 8, 9, 10, 16); 64
non-elementary cases (39 returned unevaluated, 25 with special functions); and 3 answers
that fail or escape the check. It says "implementation incomplete" on 112, times out on 7,
and 3 could not be translated. "Implementation incomplete" is not a verdict.

* Verdict disagreements: only P-1, P-3, P-7. FriCAS is right: its answers differentiate
  back to the integrand.
* FriCAS answers that fail the check at 37/17: T-10 and X-b2, both branch cases. T-7 could
  not be checked.
* We decide and FriCAS does not: 107 cases, most of them "implementation incomplete".
  Timeouts or slow in FriCAS: E-co-5 (60 s, ours 3.5), E-q-9 (60, 1.0), H-18 (60, 6.0),
  X-b3 (60, 0.24), E-nl-7 (11, 0.86).
* FriCAS decides and we do not: E-nl-6, M-11b, X-a1, L-nf9, X-d9, T-9, X-p2, X-p3, P-8 and
  most of the H cases.
* Both decide and we are far slower: G5-2 (36 s against 0.3), D-6 (35, 0.3), E-ca-5
  (32, 0.3), P-4 (10, 0.3), N-22 (10, 0.2), E-q-4 (8.9, 0.3), E-ra-3 (8.3, 0.2).

## Remarks

* [B90] p. 147 prints an integrand with x^2 + x + 1 where the paper's own normal form needs
  x^2 + 2 x + 1. B90-147 is the corrected case, B90-147m the printed one (non-elementary).
* Kernel, not Bronstein: an exactly cancelled arbitrary-precision zero with accuracy 0.30
  is not `< 10^-20`. The checks wrap values in N[...].
