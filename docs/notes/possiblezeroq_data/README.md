# Data for `possiblezeroq_design.tex`

Every number in the evaluation section of `../possiblezeroq_design.tex` comes from the
files in this folder. The corpus runs (`results_*.jsonl`, `summary.txt`, `triage/`) were
produced on Mathilda 0.6955 (`72268c9df`); the zero test of 0.6958 differs only in the
inert-integral merge, which no corpus residual contains. The examples, probes and hard
cases (`*_v0.6958.txt`) were run on 0.6958. Builds used `make -j4` in a clean worktree,
on an Intel Core i9-9880H (8 cores, 16 GB). Other
jobs shared the machine (load average 5–10), so absolute times are indicative; verdicts
do not depend on load.

## Inputs

* `benchmarks/267-simplify-residuals/cases.jsonl` -- 37 690 labelled residuals
  `r = D[F, x] - f` (built by `tools/simplify_testbed/collect.py`; not checked in). The
  label is the `PossibleZeroQ` verdict recorded when benchmarks 256–266 were verified
  (`tools/integration_shootout/pzq_verify.py`), mostly before v0.6840, when the sampler
  still drew real points only.
* `benchmarks/267-simplify-residuals/results/v0.6944.json` -- the v0.6944 Simplify run
  over the same cases (outcome `ZERO` = Simplify proved `r` to be 0 without sampling).

## Strata (`pzq_run.py`)

| set | definition | cases |
|---|---|---|
| NZ | labelled `nonzero` | 556 |
| UZ | labelled `zero`, Simplify did not return 0 | 2 948 |
| CZ | labelled `zero`, Simplify returned 0 | 34 186 (all, for mode C) / 2 500 sampled (seed 20261202) for R and K3 |

## Modes (`pzq_driver.m`)

* `C`  -- `PossibleZeroQ[r]` (x a generic complex number; the default contract)
* `R`  -- `PossibleZeroQ[r, Element[x, Reals]]` (real line only: the pre-v0.6840 contract)
* `K3` -- `PossibleZeroQ[3 r]` (the same question with a different draw stream)

Each test runs under `Internal`CPUTimeConstrained[..., 60]` (the budget of the benchmark
verifier), `MemoryConstrained[..., 1.5*10^9]` and a 2 GB external RSS cap, 25 cases per
Mathilda process, 4 processes at once. With `MATHILDA_PZQ_PROFILE` set, each test's
deciding stage and internal verdict (T / F / U) are read back from the profile.

## Commands

```bash
B=benchmarks/267-simplify-residuals
D=docs/notes/possiblezeroq_data
python3 -I $D/pzq_run.py --mathilda ./Mathilda --cases $B/cases.jsonl \
    --simplify $B/results/v0.6944.json --mode C --ncz 100000 --chunk 25 --jobs 4 \
    --out $D/results_C.jsonl
python3 -I $D/pzq_run.py --mathilda ./Mathilda --cases $B/cases.jsonl \
    --simplify $B/results/v0.6944.json --mode R --ncz 2500 --chunk 25 --jobs 4 \
    --out $D/results_R.jsonl
python3 -I $D/pzq_run.py --mathilda ./Mathilda --cases $B/cases.jsonl \
    --simplify $B/results/v0.6944.json --mode K3 --ncz 2500 --chunk 25 --jobs 4 \
    --out $D/results_K3.jsonl
python3 -I $D/summarize.py $D            # the tables of the paper -> summary.txt
./Mathilda -file $D/examples.m > $D/examples_v0.6958.txt   # the worked examples
```

## Files

* `results_{C,R,K3}.jsonl` -- one line per case: `key`, `set`, `label`, `verdict`
  (`T`, `F`, `TO` timeout, `MO` memory, `PARSE`, `DSLOW`), `cpu` (CPU s of the test),
  `leaves` (LeafCount of r), `family`, and from the profile `stage` and `iv` (the internal
  verdict; `U` = undecided, reported as True). Stage `none` is the elliptic pre-test (the
  outermost decision returned before any stage was recorded).
* `summary.txt` -- the output of `summarize.py`.
* `examples.m`, `examples_v0.6958.txt` -- worked examples, verdicts and median CPU ms.
* `probes.m`, `probes_v0.6958.txt` -- the defect probes (screen threshold, confirm-phase
  assumption downgrade, inert-integral merge, Simplify's `Sqrt[E^(2 x)]` rewrite).
* `hard_examples.m`, `hard_examples_v0.6958.txt` -- Appendix B, the ten hard cases (run
  with `MATHILDA_PZQ_PROFILE=/dev/stderr` to see each deciding stage).
* `triage/` -- the numerical triage of every disagreement (diagnostic only).

Run notes: the R and K3 runs were one invocation in sequence; while K3 ran, one extra
single-process triage job ran beside it (five Mathilda processes for about ten minutes).
