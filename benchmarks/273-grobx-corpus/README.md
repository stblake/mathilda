# 273: GroebnerBasis against grobx on grobx's whole benchmark corpus

Experiment 272 compared Mathilda with grobx on six classic families that it
generated itself. This one takes **every instance on grobx.com/benchmarks.html**
— 571 systems in 54 families over Q, GF(2) and GF(65521) — from grobx's own
published input files, and runs Mathilda, grobx (default and `checker=0`) and
Macaulay2 on each, with the set-equality correctness check of 272.

Every time is reported **as a ratio to grobx** (below 1 is faster), never in
seconds, as on grobx's page. The JSONL results keep the seconds because the
ratios are computed from them.

```
python3 fetch.py                                    # data/: corpus zip, unpack, manifest
/usr/local/bin/python3.12 -m venv venv && venv/bin/pip install grobx   # grobx needs Python >= 3.12
GB_PY=venv/bin/python python3 run.py --correctness  # agreement only, short limits (see below)
GB_PY=venv/bin/python python3 run.py                # the timed run: resumable, appends results/raw.jsonl
python3 table.py results/raw.jsonl > results/tables.md
```

`GB_PY` defaults to `venv/bin/python` next to `run.py`, `MATHILDA` to
`../../Mathilda` (run from the repository root, which it needs for
`src/internal/`), `M2` to `/usr/local/bin/M2`. The venv and the corpus are not
tracked (`.gitignore`).

## The instances

`data/grobx.json` is grobx.com's per-instance data as downloaded on 2026-12-11
(sha256 in `data/SHA256SUMS`). It holds 7682 timing rows of 20 programs on 571
(instance, field) pairs. grobx.com/download.html publishes
`grobx-corpus.zip`, "every instance the benchmarks show, one file per system
and field, in msolve's input format"; `fetch.py` downloads it, checks its
sha256, unpacks it to `data/corpus/` and writes the manifest
`data/instances.json`: one entry per instance with its file, family, corpus
set, field, size, file sha256, and every program's published time at 1 and 8
threads.

**All 571 instances are grobx's own input files; none is reconstructed.**
Every (instance, field) in grobx.json has exactly one file in the zip, the
file's characteristic line matches the field, and nothing had to be generated
or guessed. The zip also holds 44 files that the benchmarks page does not
show, which this experiment leaves out: 39 in `aux/` (GF(31) and one GF(7)
instance, "kept apart from extra"), and five `long/`/`verylong/` files with no
row in grobx.json (katsura-17 mod 65521, mqbool-26 mod 2, mqbool-25/26/27 mod
65521). The zip's README gives the families' sources: SymbolicData (chou,
curves, sdata, sat's satlib), ODEbase/BioModels (biomd, biomdcl), PHCpack
(phc), Groebner.jl's benchmarks (sian, hexapod), msolve's RUR data (rur),
MATPOWER (powerflow), SATLIB, the classic systems (katsura, cyclic, eco, noon,
henrion, chandra, reimer), and constructions from the literature with random
data for the rest. Every order is **grevlex**: grobx.json has no other.

| set | Q | GF(2) | GF(65521) | total |
|---|---|---|---|---|
| tuning | 59 | 19 | 77 | 155 |
| holdout | 33 | 11 | 32 | 76 |
| extra | 134 | 42 | 132 | 308 |
| long | 11 | 6 | 11 | 28 |
| verylong | — | 4 | — | 4 |
| all | 237 | 82 | 252 | 571 |

By family (instances per field):

| family | Q | GF(2) | GF(65521) | family | Q | GF(2) | GF(65521) |
|---|---|---|---|---|---|---|---|
| anemoi | 1 | | 3 | mle | 2 | | 3 |
| biomd | 9 | | 11 | mq | 6 | | 10 |
| biomdcl | 5 | | 4 | mqbool | | 12 | 11 |
| bivium | | 5 | | mqc1 | | 16 | |
| brent | 3 | | 3 | mqc4 | | 18 | |
| ccode | | | 5 | mqftoy1 | | 3 | |
| chandra | 11 | | 12 | mqftoy4 | | 3 | |
| chou | 29 | | 21 | mqod | 3 | | 2 |
| chy | 2 | | 3 | mqpd | 5 | | 7 |
| colour | 3 | | 3 | mqsig | 1 | | 3 |
| critmin | 2 | | 3 | noon | 8 | | 8 |
| critpt | 3 | | 3 | phc | 5 | | 5 |
| curves | 10 | | 19 | poseidon | 1 | | 3 |
| cyclic | 5 | | 6 | powerflow | 3 | | 3 |
| distgeo | 2 | | 3 | rab | 2 | | 3 |
| eco | 9 | | 11 | rabl | 3 | | 2 |
| griffin | 1 | | 4 | reimer | 6 | | 6 |
| henrion | 4 | | 5 | rur | 1 | | 5 |
| hexapod | 1 | | | sat | 2 | 5 | 2 |
| hfe | | 15 | | sdata | 32 | | 14 |
| jacsurf | 4 | | 2 | semaev | | | 4 |
| katsura | 9 | | 10 | sian | 3 | | 3 |
| latin | 4 | | 2 | sparse | 12 | | 11 |
| milnor | 4 | | 2 | sr | | 5 | |
| minrank | 3 | | 3 | sudoku | 3 | | 2 |
| | | | | tjurina | 3 | | 3 |
| | | | | toric | 4 | | 2 |
| | | | | toricsat | 4 | | 2 |
| | | | | vision | 4 | | |

The systems have up to 426 variables and the largest file is 5.3 MB
(anemoi-l1R2a73 mod 65521). grobx's published one-thread time (grobx 0.202 on
an i7-14700K) is below 0.1 s on 202 instances, 0.1–1 s on 192, 1–10 s on 99,
10–60 s on 37, 60–600 s on 26, and 15 have no published grobx time. 31
instances (mostly the `long` set) have no grobx 0.202 one-thread row: 20 have
only an 8-thread 0.202 row (17 of them with a time), and 11 only rows of older
grobx versions (cyclic-9, eco-15, eco-17, katsura-16, mq-16, reimer-9,
mqc4-16…20). `run.py`'s ordering and `--max-published` fall back to the
8-thread time, then to an older version's one-thread time.

## Method

- **Inputs.** grobx reads the `.ms` file text as published. Mathilda and
  Macaulay2 get the same polynomials with the variables renamed `v1..vn` in
  the file's order: the corpus uses names such as `C`, `D`, `E`, `I`, `N` and
  `x_1`, which Mathilda would read as builtins or patterns. The order is
  grevlex with the first variable largest, msolve's convention. The converted
  files are cached in `data/m/`.
- **Mathilda.** `GroebnerBasis[sys, vars, MonomialOrder ->
  DegreeReverseLexicographic, Modulus -> p]` (no `Modulus` over Q), the
  default `Method` and the default certified lift over Q,
  `MATHILDA_MP_THREADS=1`. Timed by `AbsoluteTiming` around the call, inside
  `TimeConstrained[..., timeout]`.
- **grobx 0.202.2** (PyPI wheel, CPython 3.12): `grobx.groebner(text,
  threads=1, order="grevlex")`, timed with `time.perf_counter` around the
  call, which includes its parse and formatting as grobx.com's own figures
  do. Over Q twice: the default, which accepts the lifted basis once one more
  prime agrees (probabilistic), and `checker=0`, which proves it, the same
  guarantee as Mathilda's certified basis.
- **Macaulay2 1.26.11** (`/usr/local/bin/M2`, Homebrew): `M2 --script`,
  `allowableThreads = 1`, the ring `QQ[v1..vn, MonomialOrder => GRevLex]` or
  `ZZ/p[...]` (`ZZ/2` for GF(2)), and `gens gb I`, its default engine, timed
  by `elapsedTiming` around that call alone. An optional `m2-f4` system runs
  `groebnerBasis(I, Strategy => "F4")` over GF(p), grobx.com's "Macaulay2 F4"
  column; it is not in the default `--systems`. M2 has no deadline of its
  own, so it is killed at the time limit plus a few seconds.
- **Runs.** Every run is a fresh process, after a warm-up call on a
  two-variable system in the same field. The figure is the best of three runs,
  one run once a run passes 5 s (`--reps`). Jobs run fastest-first by grobx's
  published time, so an interrupted run has covered the most instances.
- **Limits.** `--timeout` (default 600 s, grobx.com's main limit) per run;
  `--mem-gb` (default 8) on the resident set of each process, polled from
  outside; every child runs in its own session and is killed with its process
  group. A run past either limit is `>limit` / `oom`.
- **Correctness.** As in 272: every finished basis is normalised (each element
  divided by the coefficient of its largest exponent tuple; coefficients mod p
  over GF(p)), hashed as a set, and compared with the reference: grobx
  `checker=0` where it finished, else grobx's default. A reduced basis is
  unique for its order, so equal digests are the whole check. Macaulay2's
  `gb` returns a reduced basis with integer leading coefficients over QQ; the
  normalisation makes it comparable.
- **Ratios.** `table.py` prints, per instance, `system / grobx` and, per
  field and per family, the geometric mean over the instances both finished,
  and a PAR-2 mean (a timeout counts as twice the limit; an instance both
  failed, or either got wrong, is left out), grobx.com's rules. The
  `(pub.)` columns are the same ratio computed from grobx.json for Macaulay2
  1.26.06 on grobx's machine, a sanity check on the local Macaulay2 ratio, and
  `grobx local/published` calibrates this machine against theirs. Ratios of
  sub-millisecond runs mostly measure call overhead: grobx's page subtracts
  the cost of a trivial call, this harness does not.

## Validation (`--correctness`)

Run on 2026-12-11 with Mathilda v0.7060 (the build of this commit's parent),
grobx 0.202.2 and Macaulay2 1.26.11, one thread, on the 202 instances whose
published grobx time is below 0.1 s, with a 10 s limit (5 s for Macaulay2) and
one run per system:

```
MATHILDA=... python3 run.py --correctness --timeout 10 --max-published 0.1 \
    --systems mathilda,grobx,grobx-exact
python3 run.py --correctness --systems m2 --timeout 5 --max-published 0.1 \
    --out results/correctness_m2.jsonl
python3 table.py results/correctness.jsonl results/correctness_m2.jsonl > results/correctness_tables.md
```

The machine was shared with other builds (load average 7–27), so the ratios
below are a smoke test of the harness, not measurements. The full tables are
[`results/correctness_tables.md`](results/correctness_tables.md). The 192
instances between 0.1 and 1 s were not run in this mode, to keep the
validation short; the timed run checks every basis it gets.

| field | system | finished | agree | WRONG | >limit | fail |
|---|---|---|---|---|---|---|
| Q (81) | grobx | 81 | 81 | 0 | 0 | 0 |
| | Mathilda | 65 | 65 | 0 | 16 | 0 |
| | grobx checker=0 | 70 | 70 | 0 | 11 | 0 |
| | Macaulay2 | 64 | 64 | 0 | 17 | 0 |
| GF(2) (36) | grobx | 36 | 36 | 0 | 0 | 0 |
| | Mathilda | 31 | 31 | 0 | 5 | 0 |
| | Macaulay2 | 9 | 9 | 0 | 27 | 0 |
| GF(65521) (85) | grobx | 85 | 85 | 0 | 0 | 0 |
| | Mathilda | 85 | 85 | 0 | 0 | 0 |
| | Macaulay2 | 47 | 47 | 0 | 38 | 0 |

- **Every finished basis agrees.** 181 Mathilda bases, 70 grobx `checker=0`,
  120 Macaulay2 and 202 grobx bases: no disagreement, no run that returned two
  different bases.
- **No instance is unsupported.** Mathilda parsed and ran every one of the
  202, including the 414-variable bivium-112 over GF(2); there was no
  unevaluated call, error or memory-out, only timeouts. The rest of the
  corpus has the same shape (integer coefficients, at most 426 variables,
  grevlex, Q/GF(2)/GF(65521)), so nothing in it is expected to be unsupported;
  the timed run will show it.
- **Mathilda's timeouts at 10 s**, where grobx's default takes under 0.1 s:
  over Q, Hairer_2, Paris.berth, Pfister_2, Robot-Fabrice24, Robot-jcf26,
  SignalTheory.f855, biomd-951, biomdcl-123, brent-232-r11-fix9s1, chandra-9,
  colour-g18m76s1-k4, colour-paley17-k4, eco-10, reimer-6,
  toric-hypersimplex3n7 and toricsat-veronese3d6 (seven of these also time
  out with grobx `checker=0`, which in turn timed out on four that Mathilda
  finished: katsura-9, Singular.schwarz_11, Verschelde.gametwo5 and mqpd-7); over GF(2), sr-12…16. Two re-run with a 60 s
  limit finished with the right basis: sr-12 mod 2 in about 150× grobx's time
  and Paris.berth (3 variables, two dense polynomials with large
  coefficients) in about 180×. These are performance leads, not wrong
  answers: the `sr` family (AES small-scale, overdetermined boolean systems)
  and `sat-pret60-25` over Q (≈400×) are the largest outliers.
- **Ratios on these small instances** (geometric mean over the instances both
  finished): Mathilda/grobx 19 over Q, 1.8 over GF(2), 3.4 over GF(65521);
  grobx `checker=0`/grobx 15 over Q. Most of these grobx runs take a few
  milliseconds, so the ratios carry call overhead.
- **Macaulay2 sanity check.** Where grobx.com also published a Macaulay2
  time and both finished here, the local Macaulay2/grobx ratio is 0.6–0.9 of
  the published one (Chou.64_1 26 against 36, brent-223-r11 17 against 25,
  toric-veronese3d7 28 against 31, sat-pret60-25 mod 65521 34 against 73): the
  published figure includes Macaulay2's parse of the instance, which
  `elapsedTiming` here leaves out. Every instance whose published ratio is
  above about 60 timed out here at 5 s, as it should. Its default `gb` is a
  Buchberger engine, hopeless on the boolean families (hfe-18: 1098 s on
  grobx's machine); `m2-f4` is the column to add for GF(p).
- grobx on this machine is 2.3× slower than on grobx.com's i7-14700K
  (geometric mean of local/published over the 202).

## The full timed run

Build Mathilda at the commit to be measured (`make -j8` at the repository
root), make the machine quiet, then, from this directory:

```
python3 fetch.py
python3 run.py --dry-run | tail -1                    # 571 instances
GB_PY=venv/bin/python python3 run.py --systems mathilda,grobx,grobx-exact
GB_PY=venv/bin/python python3 run.py --systems m2 --timeout 60    # optional, see below
python3 table.py results/raw.jsonl > results/tables.md
```

The run is resumable: re-running the same command skips the rows already in
`results/raw.jsonl`. To split it over N concurrent processes (one thread
each; the i9-9880H has 8 cores), give each its own `--shard k/N` and `--out`,
and merge the files with `table.py`; this adds memory-bandwidth noise.

`python3 estimate.py results/correctness.jsonl` models the wall time from the
published grobx times, this machine's calibration (×2.3), and the ratios of
the validation rows, with 3 repetitions below 5 s, a 600 s limit and process
overhead:

| system | estimated wall | timeouts expected |
|---|---|---|
| grobx | 6 h | ~17 (no published time, or over 600 s here) |
| grobx checker=0 (Q) | 6–9 h | 23–35 |
| Mathilda | 13.5–19 h | 50–70 |
| Macaulay2 `gb`, 600 s | ~53 h | ~265 |
| Macaulay2 `gb`, 60 s | ~8 h | ~380 |

The ranges are `--scale 1` to `--scale 3`: the ratios were measured on the
smallest instances, and in experiment 272 Mathilda's grew roughly threefold
on the larger cases. **Without Macaulay2: about 26–35 hours sequentially**
(roughly a quarter of that over four shards). Macaulay2's default engine at
the full 600 s limit would add two days, almost all of it timeouts; at 60 s
it adds about 8 hours.
