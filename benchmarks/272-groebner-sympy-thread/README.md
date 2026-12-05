# 272: GroebnerBasis against grobx, SymPy and msolve

The occasion was a thread on the SymPy list, "[ANN] grobx 0.202.2: fast Gröbner
bases from SymPy" (groups.google.com/g/sympy/c/0lceAQkTkS0). grobx is a Rust
F4/F5 engine with a `pip install grobx` wheel, and it accepts SymPy polynomials.
It computes reduced bases over Q and GF(p) (p < 2^64) in grevlex, deglex, lex
and block orders. The announcement gave a geometric mean of time relative to
grobx 0.202 over its benchmark corpus (grobx.com/benchmarks.html; the
per-instance data is `grobx.com/grobx.json`):

| system | Q | GF(2) | GF(65521) |
|---|---|---|---|
| grobx 0.202 | 1.00 | 1.00 | 1.00 |
| Groebner.jl 0.10.10 | 13.0 | 79.5 | 9.95 |
| msolve 0.10.1 | 16.8 | 110 | 11.3 |
| Singular 4.4.1p5 | 287 | 149 | 263 |
| Macaulay2 1.26.06 | 595 | 54.1 | 40.6 |

Over Q, grobx lifts from 62-bit primes. It accepts the basis once one more
prime agrees, which is right with high probability but not proven. A reply in
the thread asked for an exact column, `checker=0`, so that both sides carry the
same guarantee. This experiment measures that column too.

```
python3 -m venv venv && venv/bin/pip install grobx sympy   # grobx needs Python >= 3.12
GB_PY=venv/bin/python python3 run.py               # all rows, one thread, appends results/raw.jsonl
GB_PY=venv/bin/python python3 run.py --quick --no-sympy
python3 table.py results/raw_t1.jsonl results/raw_t1_rerun.jsonl   # results/tables.md
```

## Method

- **The systems.** cyclic-n, katsura-n, eco-n, noon-n and reimer-n come from
  `docs/notes/groebner_bench/gen.py` (the PoSSo/msolve conventions), with
  variables x1 > x2 > … . The grobx corpus has the same families under the same
  names; its input files are not published, so these are the standard
  definitions, not its files. `mqN` is a boolean MQ system: 2N random
  quadratics over GF(2) that vanish at a planted point, plus the N field
  equations. The thread's GF(2) column measures families of this kind.
- **Domains and orders.** Q and GF(65521), the thread's prime, in grevlex for
  every case and in lex for the small zero-dimensional ones. GF(2) in grevlex.
- **Timing.** Wall seconds of the Groebner call alone, one thread everywhere
  (`MATHILDA_MP_THREADS=1`, `threads=1`, `msolve -t 1`). Each run is a fresh
  process after a warm-up call on a two-variable system. The figure is the best
  of three runs (one run past 5 s), and the best over the two result files.
  The machine is an Intel i9-9880H. Other jobs shared it, with a load average
  from 3 to more than 100 during the runs, so a single ratio is good to about
  ×2. msolve's time is its process wall time, startup and file I/O included:
  about 20 ms, which dominates its small cases.
- **Correctness.** Each finished basis is normalised: every element is divided
  by the coefficient of its largest exponent, and over GF(p) the coefficients
  are reduced mod p. The bases are then compared as sets with grobx's. A
  reduced basis is unique for its order, so equality is the full check.
- **Versions.** Mathilda v0.7006 (worktree build), grobx 0.202.2 (PyPI wheel,
  CPython 3.14), SymPy 1.14.0, msolve 0.11.0. Timeouts: 300 s, and 60 s for
  SymPy.

## Results

The full tables are in [`results/tables.md`](results/tables.md). The ratio
column is Mathilda's time over grobx's.

**All 71 rows agree.** Every basis that Mathilda, SymPy, msolve and
grobx-exact returned equals grobx's. No program returned a wrong basis.

Geometric mean of Mathilda / grobx over the cases both finished:

| domain, order | cases | Mathilda / grobx | Mathilda / grobx exact (`checker=0`) | Mathilda / msolve |
|---|---|---|---|---|
| Q, grevlex | 18 | 58 | 1.4 | — |
| Q, lex | 11 | 3.5 | 0.15 | — |
| GF(65521), grevlex | 22 | 3.7 | — | 0.36 |
| GF(65521), lex | 11 | 1.5 | — | — |
| GF(2), grevlex | 5 | 50 | — | 2.5 |

msolve / grobx came out at 10.2 on GF(65521), close to the thread's 11.3.

- **SymPy.** Its `groebner` (`f5b` and `buchberger`) finishes only the
  smallest cases inside 60 s: cyclic-5, katsura-6, eco-8, noon-5 and
  reimer-4. It is 100 to 10 000 times slower than Mathilda wherever both
  finish.
- **GF(65521).** Mathilda is ahead of msolve on 21 of 22 grevlex cases; cyclic-8 is the exception, at 3.3 s against 2.8 s. It is
  2–8 times behind grobx, and the gap grows with the size of the case:
  katsura-11 takes 5.8 s against 0.80 s, eco-12 3.5 s against 0.42 s and
  cyclic-8 3.3 s against 0.73 s. Lex, by grevlex and FGLM, is close to grobx.
- **Q.** Against grobx's default, probabilistic mode Mathilda is 6–1300 times
  slower (katsura-9: 141 s against 0.43 s; reimer-6: 69 s against 0.05 s), and
  it times out on cyclic-8, katsura-10/11 and eco-12. Against
  grobx `checker=0`, which carries the same guarantee as Mathilda's certified
  basis, it is level on average (×1.4 in grevlex) and **ahead in lex** (×0.15;
  grobx-exact times out on katsura-6/7 lex, which Mathilda does in 0.2 and
  4.8 s). Mathilda is also ahead of grobx's default mode on katsura-5/6/7 lex.
- **GF(2).** Mathilda is 8–50 times behind grobx, and level with msolve up
  to mq18. mq20 is a cliff (next section).

## Where the time goes

A `sample` profile of Mathilda v0.7006:

- **Q: most of the time is spent on the proof.** At a 62-bit prime one image
  costs about 1 % of the total: katsura-8 0.053 s of 7.4 s, reimer-6 0.09 s of
  69–89 s, cyclic-7 0.43 s of 25–36 s. The rest is the exact certificate (a)
  in `gf_verify_task` (every S-pair reduced to 0 over Z by
  `fmpz_mpoly_quasidivrem_ideal`), together with extra images. The images
  come in batches of 1, 2, 4, 8 and 16, so on one thread a batch can run up to
  about twice as many images as the lift needs, and the homogenised route
  (certificate (c) failing) adds more. grobx replays a learned trace at each
  prime and stops once one more prime agrees, with no proof. This gap is the
  price of the certificate, not of F4 or F5. Closing it needs either a cheaper
  exact certificate, which `docs/notes/groebner_review.md` §7 found no
  candidate for, or an opt-in probabilistic mode like grobx's default.
- **GF(p): building the rows costs as much as reducing them.** On katsura-11
  mod 65521 with `Automatic`, `f5_row_monomials` (forming the products t·g in
  the monomial table) takes as many samples as `gb_mat_reduce`. The monomial
  table `gb_mons.h` stores one 64-bit word per exponent, so a 12-variable
  monomial is 96 bytes. Each product does `nv` additions, and each table probe
  goes through `id → hash[] → ex[]` to compare `nv` words. grobx and msolve
  pack the exponents into 8- or 16-bit lanes, with a restart in a wider format
  when a degree overflows, so a product is one or two word additions and an
  equality test one or two word compares. They also reuse a row built in an
  earlier round for the same (element, multiplier) pair. These are the
  concrete levers for the 2–8× on GF(p), and the same images feed the Q route.
- **GF(2).** Mathilda treats GF(2) as any word-size prime. grobx has a GF(2)
  path: 4-bit exponent lanes, and the echelon drops the squares the field
  equations imply. Each of these is worth an order of magnitude on boolean
  systems.

## Bugs and anomalies found

1. **The GF(2) Automatic route falls off a cliff on a boolean system**
   ([`gf2_hybrid_repro.m`](gf2_hybrid_repro.m)). On mq20 at one thread,
   `Method -> "F4"` takes 1.4–1.5 s and `Automatic` 121–151 s (three runs); msolve takes
   1.3 s and grobx 0.04 s. `Method -> "F5"` behaves the same: mq18 takes 154 s
   against 0.49 s for F4. Putting the field equations first
   (`Reverse[sys]`) brings `Automatic` down to 1.4–2.5 s.
   - The likely cause is the position-over-term, incremental signature order.
     The matrix F5 first completes the basis of the leading generators, here
     random quadratics, before the later ones (the field equations) collapse
     the ideal. The hybrid hands over to F4 only at the first reduction to
     zero or a cut batch, which comes too late.
   - grobx orders signatures by Schreyer's order and puts the inputs in
     echelon form first.
   - Candidate fixes:
     - Sort the inputs by degree, then sparsity, before the signature run.
     - Let the hybrid hand over, or not start F5, when there are more inputs
       than variables, or when a batch's degree passes the degree F4 has
       reached.
     - Use a degree-first (Schreyer) signature order.
   - **Fixed:** the F5 matrix run was not the slow part. Traced on mq20, it
     handed over at index 5 after a few milliseconds. The seed, the
     finished basis of the first five quadratics, had elements up to degree
     7, while the whole system closes near degree 3–4. The seeded F4 then had
     to form that seed's pairs at their degree, and that took the 172 s. The
     cause is the position-over-term order itself: each prefix of the inputs
     is computed to its own degree of regularity, which is higher than the
     whole system's when the system is overdetermined. A system with more
     nonzero inputs than variables is never a regular sequence, so
     `Automatic` now sends it to F4 whole (`gb_f5_nmod_hybrid`). Square
     systems take the same path as before. At one thread, best of three,
     `Automatic` went from (before) to (after):
     mq14 0.022 → 0.018 s, mq16 0.138 → 0.129 s, mq18 0.815 → 0.409 s,
     mq20 129 s (one run; 121–172 s before) → 1.05 s. `"F4"` takes 0.017,
     0.126, 0.411 and 1.045 s. Mod 65521, `Automatic` is unchanged on the
     square families: cyclic-7/8 0.11/1.86 s, katsura-9/10/11
     0.20/1.04/5.78 s, eco-10/11/12 0.09/0.49/3.45 s, noon-7/8 0.12/0.89 s and
     reimer-6 0.06 s, all within 4 % of before.
     The bases are identical to F4's. With the generator
     in `test_groebner_methods.c`, `mqGen[16, 2]` went from more than 60 s
     to 0.14 s. Sorting the inputs by length within a degree (field
     equations first) also fixed `Automatic`, but `Method -> "F5"` still
     timed out at 200 s on mq16 with that order. The affine degree drops
     keep redoing batches, so `Method -> "F5"` stays slow on these systems.
2. **`TimeConstrained` overshoots in the F5 matrix route** by about 4 s (154 s
   against a 150 s limit, mq18). The deadline is polled between batches.
   - **Fixed:** measured with `Method -> "F5"` on mq18, the overshoot was
     0.4–1.5 s at limits of 60–150 s. The largest batch took up to 2.6 s
     between polls, and freeing its rows took 4.9 s. That batch had 1.6
     million rows, and every row made two separate allocations, which were
     freed even when the batch was abandoned. The deadline is now polled in
     every phase of a batch: the S-rows, symbolic preprocessing (every 32
     monomials), the column and row sorts (by halves), column setup,
     elimination (every row) and adding the results. It is also polled every
     256 popped S-pairs. The rows' term arrays now come from one arena per
     batch. At limits of 5, 20, 60, 90, 120 and 150 s, the call returned
     after 5.03, 20.1, 60.2, 90.4, 120.5 and 151.05 s; before, the 150 s
     limit returned after 151.5–155.1 s.
3. **Over Q, the worst ratios are reimer-6 (×1350, 69 s), eco-10/11 (×220)
   and noon-8 (×145).** Their images are cheap (reimer-6 0.09 s a prime). The
   time goes to certificate (a) and, for the ideals with components at
   infinity, to the homogenised route (`groebner_review.md` §2). Against
   grobx's exact checker, Mathilda's proof is well behind on two grevlex
   cases: reimer-6 (69 s against 3.8 s) and noon-8 (64 s against 18 s). It is
   ahead on katsura-6/7/8 and level on the rest.
