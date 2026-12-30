# NSolve on transcendental systems over the complexes (issue #318)

## The defect

`NSolve[eqs, vars]` with no domain (or `Complexes`) on a system the polynomial
engines do not take used to go straight to `Solve` and numericalise its answer.
On a transcendental system Solve inverts each function on its principal branch
(`Solve::ifun`), so the answer is a sample chosen by branch cuts, not by where
the roots are:

| system | before | the real roots |
|---|---|---|
| `{x E^y == 1, x + y == 2}` | `{0.1586, 1.8414}` + `Solve::ifun` | also `{3.1462, -1.1462}` (ProductLog branch -1) |
| `{2 x E^x^2 == 7 y^2, 3 y E^y^2 == 7 x y}` | unevaluated | five |
| `{Sin[x] == y, x^2 + y^2 == 1}` | unevaluated | two |
| `x E^x == -1/4` | `{-0.3574}` + `Solve::ifun` | also `-2.1533` |

Over `Reals` the same systems already went to the certified branch-and-prune
search (`nsolve_bnp.c`, issue #277), which is complete over the whole real
space.  The no-domain dispatch never called it.

## Stage 1 (this change)

### Dispatch (`nsolve_complex_transcendental`, `nsolve.c`)

A system is *transcendental* when some subexpression that depends on a
variable has a head other than `Plus`, `Times` and a `Power` with a
variable-free exponent.  Only those reach the new path; algebraic systems are
untouched (Solve's answer for them is complete).

1. **Solve as a probe.**  Solve runs first, with its messages held back and
   its fired count restored.  Solve now counts every principal-branch decision
   (`solve_ifun_note_incomplete`, at the four sites that emit `Solve::ifun`),
   printed or not; if none was taken the answer is complete -- a finite set,
   or `C[k]` families (`E^x == -1`, `Sin[x] == 0`) -- and is returned exactly
   as before.  Running Solve first keeps the old cost for everything Solve
   already answered completely.
2. **Real roots.**  Otherwise the branch-and-prune search runs, with a box
   budget (`BnpOpts.max_boxes`, 2^18 here; Reals callers leave it unbounded).
   The budget exists because this path improves on an answer that already
   exists, and a few systems drive the search into an endless descent towards
   a point at infinity that interval arithmetic cannot exclude
   (`{x y z == 1, x == y, E^z == x}` near `{0, 0, -Infinity}`: `x y` over a box
   with `x >= 0 >= y`, times a huge `z`, encloses 1).  The same system hangs
   `NSolve[..., Reals]`, before and after this change.
3. **The answer** is every real root (certified, complete), followed by
   non-real roots up to a total of 16 (the reference's sample size;
   `MaxRoots` when given).
4. **An infinite or unresolved real set** leaves NSolve unevaluated with
   `NSolve::infsol` / `NSolve::nsing` -- never a truncated list.
5. **A decline or an exhausted budget** gives the old answer: Solve's, with
   `Solve::ifun` re-emitted, or the univariate grid seeder's.

`Solve::ifun` is not reported on this path.  Its claim is that inverse
functions decided which solutions were found; that is no longer so.  The real
roots are all there, each proven; the complex solution set of a transcendental
system is in general infinite (one root per branch of each inverse), so its
part of the answer is a selection, exactly as for the univariate grid seeder,
which has never emitted a message either.  The reference is silent too.

### Complex roots (`nsolve_trans.c`)

* **Candidates.**  Newton (FindRoot, machine precision, at most 60 iterations,
  diagnostics held back) from Solve's principal-branch roots first, then from a
  deterministic sequence of `24 + 24 n` complex starting points whose modulus
  grows slowly (radius `0.5 + 0.75 s/n`), so the roots found are mostly the
  ones nearest the origin.  The loop gathers 16 roots (or `MaxRoots`) and the
  smallest by modulus are kept.
* **Certificate.**  The system is realified once: `x_j = a_j + I b_j` and each
  residual split by `ComplexExpand` into its real and imaginary parts.  For
  each candidate the real Krawczyk search (`nsolve_bnp_reals` with the new
  `BnpOpts.box`) runs on the box of half-width `1e-6 (1 + |z_j|)` about it, in
  `2n` real dimensions: it proves that exactly one root lies there and returns
  it polished, or refutes the candidate.  Krawczyk's theorem applies because a
  holomorphic `F` is a smooth map of `R^2n`; a box that holds a unique root of
  the realification holds a unique complex root.
* **Fallback.**  A realification the tape cannot read (`Log` or `Sqrt` of a
  complex argument produce `Arg`) is tested by its residual instead:
  `|f_i(z)| <= 1e-10 max(1, s_i)`, `s_i` the value at `z` of `f_i` with every
  `Plus` / `Times` operand in absolute value.
* **Symmetry.**  For a system with real coefficients `F(conj z) = conj F(z)`:
  the starting points keep the first coordinate in the upper half plane and
  every root found brings its conjugate.
* **WorkingPrecision.**  Each certified root is polished by FindRoot at the
  requested precision (as the real roots already are).

### Cost

The real search is unchanged.  The complex part costs one `ComplexExpand` of
the system, at most `24 + 24 n` machine FindRoot runs (a few ms each on the
evaluator), and one small-box Krawczyk search per accepted root, which
certifies in a handful of interval evaluations.  The three systems of the
issue take 0.08-0.43 s in total.

### Search fixes the corpus exposed (`nsolve_bnp.c`, Reals path too)

* **Zero within roundoff counts the rounding of `x`.**  `|f(x)| <= 4 (E(x) +
  sum_j |df/dx_j| ulp(x_j))`.  No double lies on the line `y == x - 2 Pi`, so
  near the tangential root `(Pi, -Pi)` of `Sin[x] == Sin[y], x^2 + y^2 == 2 Pi^2`
  the residual `Sin[x] - Sin[y]` is at best `~4e-16` while its evaluation
  error is `~1e-23`; the root was never recognised and the band of boxes
  about it was split to the last ulp (a hang).
* **Newton's line search descends `||F||_2`**, which the Newton direction
  always decreases; the max norm stalled `1e-9` off a tangential root.  A
  full step that does not decrease the residual at a zero within roundoff is
  convergence (a coordinate next to 0 has ulps far below any absolute
  accuracy, so its step was never "tiny").
* **Attraction to a singular root** also accepts a box from which short
  Levenberg-Marquardt steps (along the normal of the zero set) reach a zero
  within roundoff: the blob of a root of contact order 4 is curved and a
  straight radius missed most of it.
* **"Near"** in epsilon-inflation is measured against the widest side: a side
  next to 0 is split to widths far below the accuracy of any root there, and
  the root `{0, 0, Log[8]}` of `E^x + E^y + E^z == 10, x + y + z == Log[8],
  x == y` (on the bisection plane `x == 0`) tiled that plane with minimal
  boxes.
* **Aliasing oscillation.**  A circular function of an argument beyond `2^54`
  (ulp 4 > Pi) cannot have its roots isolated in doubles; the survey treats
  it as unbounded oscillation, and a box where the argument aliases on all of
  it and no side spans more than a factor of 2 is unsplittable -- unless
  Krawczyk still decides it (`x == 10^200 + Sin[x]/10^300`).  Before,
  `E^x Sin[y] == 0, x == y^2` enumerated its `10^154` machine-range roots one
  by one.

### Failure modes

* A complex root Newton never reaches from the starting points is simply not
  in the sample.  The sample is not "every root of modulus below R": a root
  of modulus 140 can appear while one of modulus 40 is absent.
* A singular complex root (a double root) that the small-box search cannot
  certify (its deflation included) is dropped -- never returned uncertified.
* A real root of high contact order (`Cos[x] == y` on the unit circle at
  `(0, 1)`: order 4, roundoff-zero for `|x|` up to `~2e-4`) exhausts the
  budget; NSolve then gives the old answer (here: unevaluated).  Over `Reals`
  the search ends with `NSolve::nsing` after a few seconds.
* Systems outside the interval tape (special functions, parameters) keep the
  old behaviour, including `Solve::ifun` and its possibly partial answer.
* Systems with constraints (`x != 0`, inequalities) go through
  `nsolve_constrained` as before; with no domain and no inequality that path
  still asks Solve first (stage 2).

## Corpus

`tests/nsolve_trans_systems.m` (driven by `tests/test_nsolve_trans.c`) holds
136 systems in 21 families -- Lambert products, exp sums, log sums, `E^(x y)`,
`Sin == Sin` / `Cos == Cos` / `Sin == Cos` / `Sin[x + y] == 0` on circles,
`Sin`, `Cos`, `Exp`, `Log`, `Sinh`, `Tanh`, `ArcTan` against conics,
`Sin[x y]` on an ellipse, three-variable systems, tangential (double and
quartic-order) roots, nearly tangential pairs (separations down to `1e-4`),
singular roots, systems with no real solution, many real roots (19 for
`Sin[x] == x/30`), infinite real sets, and univariate equations.  Every
real solution set comes from an independent method (closed forms, line-circle
intersections, or a univariate reduction solved on a dense sign-change grid
refined at 40 digits, with tangential roots added in closed form).

## Later stages

1. **Completeness in a region of C^n.**  Run the realified Krawczyk search on
   the box `|Re z_j|, |Im z_j| <= R` and grow `R` until the sample is full.
   This returns *every* complex root of modulus below `R`, certified.  It is
   already correct with the stage-1 machinery (`BnpOpts.box`); what stops it
   being the default is cost: the realified `E^(x^2)` of the issue's second
   system takes 37 s on `R = 2` because the natural interval extension of
   `E^(a^2 - b^2) Cos[2 a b]` suffers badly from the dependency problem.
   Taylor-model (or centred-form / affine) inclusion functions on the tape
   would make it practical; they are the main piece of work.
2. **Polynomialisation.**  When every occurrence of a variable is inside one
   kind of atom (`y` only in `E^y`; `x` only in `Sin[x]`, `Cos[x]`), set
   `u = E^y`, `s = Sin[x]`, `c = Cos[x]` with `s^2 + c^2 == 1` and solve the
   polynomial system with the polyhedral homotopy: its finitely many solutions
   give the complete complex solution set as finitely many lattices
   (`y = Log[u] + 2 Pi I k`), which can be returned as `C[k]` families --
   complete, like Solve's answer for `E^x == -1`.
3. **Constrained no-domain systems** (`x != 0`, `Element`) through the same
   real-search-first dispatch.
4. **Singular complex roots** certified by deflation (Leykin-Verschelde-Zhao,
   already used for real clusters) on the realified system.
