# Gröbner benchmarks: Mathilda against msolve

The measurements behind [`../groebner_review.md`](../groebner_review.md) §4 and the targets in [`../f5_plan.md`](../f5_plan.md).

## Versions and machine

- Mathilda v0.6965 ("before", `mathilda_before.txt`) and v0.6967 ("after", `mathilda_after.txt`): gcc-16 `-O3`, FLINT 3.6.0, GMP 6.3.0.
- msolve 0.11.0 (Homebrew bottle, `brew install msolve`), single thread (`-t 1`).
- FGb: not available on this machine (it ships inside Maple, which is not installed); see the review for the published figures and why msolve stands in.
- Intel Core i9-9880H, 16 hardware threads, 16 GB, macOS 15.7.4. The machine was shared, with load 12–16 throughout, so repeated runs vary by up to ±40 %.
- Prime: 2147483629 (31 bits).

## Files

| file | what |
|---|---|
| `gen.py` | writes the families (cyclic, katsura, eco, noon, reimer at the sizes below) as Mathilda `.m` and msolve `.ms` files: `python3 gen.py OUTDIR` |
| `run_mathilda.sh` | one case: `run_mathilda.sh BINARY FAMDIR CASE {p,q} {drl,lex} [METHOD] [TIMEOUT]`, timing the `GroebnerBasis` call alone (`AbsoluteTiming`) under `TimeConstrained` and a 3 GB `MemoryConstrained`, worker threads capped at 4 (`MATHILDA_MP_THREADS`) |
| `run_msolve.sh` | one case: `run_msolve.sh FAMDIR CASE {p,q} {gb,solve}`. `gb` is the reduced DRL basis (`-g 2`, GF(p)); `solve` is msolve's full solver over Q (DRL F4, FGLM, rational parametrization lifted multimodularly, `-P 1`). The time is msolve's own "overall time" (elapsed), with its zero-reduction count |
| `bench_all.sh` | the whole table, one process at a time: `bench_all.sh BINARY FAMDIR OUT [METHODS...]`; `TIMEOUT` (60 here), `DOMS`, `ORDS` and `NO_MSOLVE` narrow it |
| `msolve.txt` | msolve, every family: GF(p) DRL basis, and the Q solve |
| `mathilda_before.txt`, `mathilda_after.txt` | Mathilda `Automatic`, GF(p)/Q × DRL/Lex, before and after; the after file also has `"F5"` and `"F4"` over GF(p) |
| `fuzz_gfp.m`, `fuzz_dense.m`, `fuzz_q.m` | the differential fuzz of the review: `SEED=1 N=300 ./Mathilda -file fuzz_gfp.m` (F5 and F4 against Buchberger, sparse random systems, three orders, four fields); `fuzz_dense.m` (dense systems, F5 against F4); `fuzz_q.m` prints every result over Q, so run it twice, once with `MATHILDA_GB_FLINT=off`, and diff the outputs |

## Exact commands

```sh
python3 docs/notes/groebner_bench/gen.py /tmp/fam
TIMEOUT=60 docs/notes/groebner_bench/bench_all.sh ./Mathilda /tmp/fam before.txt            # msolve + Automatic
NO_MSOLVE=1 TIMEOUT=60 docs/notes/groebner_bench/bench_all.sh ./Mathilda /tmp/fam after.txt Automatic
NO_MSOLVE=1 DOMS=p TIMEOUT=60 docs/notes/groebner_bench/bench_all.sh ./Mathilda /tmp/fam f5.txt F5 F4
```

The msolve column of the review is `msolve -t 1 -v 1 -g 2 -f CASE_p.ms -o /dev/null` (GF(p)) and `msolve -t 1 -v 1 -P 1 -f CASE_q.ms -o /dev/null` (Q).

## Like for like

- **GF(p), DRL** is the same computation on both sides: the reduced DRL basis.
- **Q, DRL**: msolve does not compute a Q basis (`-g` prints the first prime's). Mathilda's Q DRL basis is certified exactly; msolve's modular results are probabilistic. No msolve column.
- **Q, Lex** against msolve's solve: msolve returns a rational parametrization; Mathilda returns the reduced Lex basis, which for a zero-dimensional ideal in shape position is about D times larger (each x_k − g_k(w) with g_k = A_k/B mod H expanded). The ratio overstates the engines' difference.
