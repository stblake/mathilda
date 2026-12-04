# 270 — the matrix permanent

146 permanents in 10 families (18 size ladders), run in Mathilda (`Permanent[m]`, Automatic and each
explicit `Method`, multithreaded and single-threaded), PARI/GP (`matpermanent`), FriCAS and AXIOM (the
`Permanent` package), Maxima (`permanent`), sympy (`Matrix.per`), a vectorised numpy Glynn and
thewalrus (`perm`). The benchmark was built for `src/linalg/permanent.c`: the goal is to know, per
arithmetic family and size, where Mathilda stands and what the fastest competitor does differently.

```bash
cp ./Mathilda /tmp/perm-bench/Mathilda            # copy the binary out of a tree being rebuilt
python3.11 benchmarks/270-permanent/run.py --label base --mathilda /tmp/perm-bench/Mathilda \
    -j 6 --mt-jobs 2 --threads 6                  # ~45 min with every column
python3.11 benchmarks/270-permanent/run.py --label base --columns pari,maxima --subs int,real
python3.11 benchmarks/270-permanent/run.py --label after --columns mathilda*   # Mathilda columns only
python3.11 benchmarks/270-permanent/report.py --label base                    # writes REPORT.md
python3.11 benchmarks/270-permanent/gen_corpus.py                             # regenerate corpus.jsonl
```

`run.py` is resumable: a (case, column) already in `results/<label>/<column>.tsv` is skipped; `--fresh`
starts the named columns over. Competitor columns do not depend on the Mathilda build, so an after-run
can copy them: `cp results/base/{pari,fricas,axiom,maxima,sympy,numpy,thewalrus,oracle}.tsv results/after/`.

This is a standalone study, not a `bench-gap` `.m`/`.py` pair; it is listed in `STANDALONE` in
`benchmarks/run_all.py`.

## The corpus (`corpus.jsonl`, from `gen_corpus.py`, seeds 2701–2710)

| family | ladders | n | what it stresses |
|---|---|---|---|
| int | int | 6..24 | dense random integers in [-9, 9]: exact big-integer answers (Mathilda: multi-modular + CRT) |
| bin01 | bin01 | 8..26 | dense 0/1, p = 1/2: small entries, fewer CRT primes |
| real | real | 8..28 | machine reals in [0, 1) (IEEE doubles, written with `repr` so every system reads the same bits) |
| cplx | cplx | 8..24 | machine complex, re and im in [-1, 1): cancellation |
| mod | mod47, modM31 | 10..26 | `Modulus -> 47` and `2^31 - 1`, entries uniform in [0, p) |
| mp | mp40hilb, mp40rand, mp100hilb, mp100rand | 6..20 | 40- and 100-digit inputs: `N[HilbertMatrix[n], d]` and `N[random p/q, d]` (signed) |
| rat | hilbert | 6..20 | exact `HilbertMatrix[n]` |
| sym | generic, permpoly | 3..8, 6..16 | a generic matrix of distinct symbols `aij` (n! terms); the permanental polynomial `perm(x I - A(G))` of a random graph |
| sparse | tridiag, pentadiag, rand3 | 20, 30, 50, 100, 200, 300 | tridiagonal (2 on the diagonal, 1 off it), pentadiagonal (random 1..9), random 3 entries per row (diagonal + 2) |
| struct | JminusI, J | 8..24 | `J - I` (= !n, derangements) and `J` (= n!) |

Sizes grow by 2 (sparse: as listed) up to where Mathilda takes about 1–10 s. `subset = true` on every other
size of a ladder (the largest always included) selects the cases the explicit-Method columns run.
`expect` carries a closed form where there is one (J, J − I, tridiagonal), which checks Mathilda itself.

## What is measured

| field | |
|---|---|
| status | OK; TIMEOUT (60 s, or the in-language time exceeded it); MEMOUT (process group over the RSS cap, 3 GB, polled: macOS does not enforce `ulimit -v`); SKIP (a smaller n of the same ladder timed out, so the column is not asked again); ERROR (message kept); ABSENT (no permanent for that arithmetic in that system); N/A (the column does not apply: Method columns off the subset, SparseArray off the sparse family) |
| time | the permanent call alone, timed inside the system after the matrix is built (no start-up, no parsing): one call if it takes ≥ 50 ms, else the mean over ~0.2 s of repeats. Wall time; Mathilda, Maxima and the Python columns also record CPU time |
| value | normalised: integers and residues in decimal, `p/q`, reals/complexes as `re|im` to 120 digits, symbolic answers as an exact fingerprint `FP:v1;v2` (the polynomial evaluated at two fixed rational points) |

**Columns.** `mathilda` = `Permanent[m]` with `MATHILDA_MP_THREADS=--threads`; `mathilda-1t` = the same on one
thread (the per-core comparison, since every competitor is single-threaded); `mathilda:Glynn`,
`mathilda:Ryser`, `mathilda:MixedCoefficient`, `mathilda:MemoizedExpansion` = the explicit methods, on the
subset; `mathilda:SparseArray` = `Permanent[SparseArray[...]]` on the sparse family; `oracle` = Mathilda on the
same input values lifted to more digits (`Permanent[SetPrecision[m, 40]]` for doubles, `d + 40` digits for the d-digit family) — the
accuracy reference, not a timing column.

**Verification.** Every column is compared with Mathilda's Automatic answer: exactly for integers,
rationals, residues and symbolic fingerprints; to a relative 1e-10 for machine numbers and 1e-35 for
the MPFR family. A disagreement on a machine family is shown with both answers' errors against the
oracle, so it says who is right. numpy and thewalrus compute in floats; on an integer family their
answer is approximate past 2^53 and a miss is reported as INEXACT, and they are kept out of "fastest"
there.

**Per-system notes.** PARI has no IEEE double: the machine families run at `\p 15`, its smallest
t_REAL (a 64-bit mantissa). Maxima's `permanent` converts its entries to canonical rational form:
machine numbers stay floats with `keepfloat:true`; d-digit bigfloats are converted exactly
(`bftorat:true`) and the exact answer is rounded back with `bfloat`; Z/p uses `modulus:p` and `rat(M)`.
FriCAS/AXIOM read the script on stdin (AXIOM's `)read` of a file aborts, and AXIOM drops `_` from
strings, so the scratch directory is `/tmp/b270-<pid>`). AXIOM's clock (GCL) ticks at 10 ms. sympy has
no modular permanent. thewalrus is installed in `.venv/` (`python3.11 -m venv --system-site-packages
.venv && .venv/bin/pip install thewalrus`); without it the column is ABSENT.

## Runs

| label | |
|---|---|
| `base` | 2026-12-04. Competitor columns: one ~22 min pass at `-j 6`, plus resume passes for error rows (better error capture), the FriCAS/AXIOM timer fix (sub-50 ms rows) and the SKIP fix. Mathilda and `oracle` columns: v0.6988 (commit 6f51621d0, the first build with the threaded Gray walks), `-j 5 --mt-jobs 2 --threads 6`, ~20 min; sparse-family Method columns at 4 threads. Another session was building in the tree throughout (load 5-14). |
| `v06987-serial` | the Mathilda columns of the first pass, run on a v0.6987 binary copied before the v0.6988 commit (no threaded Gray walks, slower exact kernels). Kept for the before/after (`report.py --label` needs the competitor files copied in to render it). |

## Files

| file | |
|---|---|
| `gen_corpus.py` | the deterministic generator (stdlib only) |
| `corpus.jsonl` | one case per line: id, family, sub, n, kind, prec/mod, subset, expect, rows or sparse triples |
| `run.py` | the runners (one process per case and column; a thread pool of single-threaded columns, `-j`, and one of multithreaded Mathilda columns, `--mt-jobs`) |
| `report.py` | `REPORT.md` from `results/<label>/` |
| `results/<label>/<column>.tsv` | id, column, status, time (s), cpu (s), normalised value; `meta.json` holds versions and run settings |
| `REPORT.md` | per-family tables with ratios, fastest per row, every row where Mathilda is not fastest, accuracy, correctness (generated) |
