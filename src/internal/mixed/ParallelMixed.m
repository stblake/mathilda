(* ::Package:: *)

(* ParallelMixed.wl -- a Mathilda port of parallel_mixed.py

   Parallel (Risch-Norman) integration over a simple radical y^2 = q sitting
   anywhere in a tower of transcendental generators, after

     S. Blake, Parallel Integration over Simple Radical Extensions II: Mixed Towers.

   Elements of L = K(y) are pairs {a, b} = a + b y for y^2 = q, and for a
   radical y^m = q of degree m >= 3 the m-tuples of coordinates on the Trager
   basis w_i = y^i/E_i (Part I, Prop. 3.2).  The tower is
     Tower[gens, derivs, q, m]   with derivs[[i]] = D(gens[[i]]) as a tuple,
   q = None for m = 1 (no radical).

   Stage 1 covers: pair arithmetic, the derivation, valuations and the
   classification (normal/special, delta_P), Hermite denominators, exact-order
   residues on every sheet with the exact constancy certificate, the quadratic
   y-split, tower specials, the ansatz and the linear system, and verification.
   Stage 2 adds the norm search, vanishing orders, deep residues (n = 1),
   elliptic torsion (division polynomials, Miller functions) and the v_oo
   residue; stage 3 the units (continued fractions over Q and GF(p)), the
   non-torsion certificates (Proposition 9.4: for the class at infinity by
   the continued fraction over GF(p), for a residue divisor at finite
   places by Cantor's algorithm in the Jacobian over GF(p), any genus), and
   the holomorphic-remainder certificate, with
   the special exponents and degree bounds of Algorithm 6 (Section 8.2:
   proved where Proposition 8.11 applies, the classical guess elsewhere).  Radicals of degree m >= 3 (y^m = q,
   q m-th-power-free) are handled on the Trager basis w_i = y^i/E_i:
   residue classes with the m x m norm, realisation by Hensel lifting and
   linear algebra with the poles distributed over the places at infinity,
   unit candidates from a bounded divisor search at infinity (UnitsGeneral).
   Not covered for m >= 3: S'-units over special primes, residue classes on
   several but not all sheets over one root, partially ramified branch
   primes, and the non-torsion certificate; everything else of Part II is
   ported.

   2026-09-27 (from the research ParallelMixed.wl, with the review corpus
   review_corpus.py / review_wl.py of the research directory): the
   holomorphic-remainder certificate in the second-kind variant (b') for any
   m, with exact valuations and residues at the places over infinity
   (InfLaurent, VInf, ResInfAll, SecondKindAtInfinityQ); (K4) at x = oo of
   the base; the residues at critical poles over branch primes for m = 2
   (Trager's rule on the transcendental copy of the tower); the completion
   condition at infinity of the mod-p certificate (InfDivisorData); no
   certificate over a coefficient field with transcendental constants
   (TransConsts); conic radicands with algebraic pole primes parametrised
   first, over a quadratic field when there is no rational point
   (AlgebraicPoint); the held exponential PMExp (x^Sqrt[2], x^a, 2^x) and
   ProductLog as generator heads; honest {"failed", ...} statuses from the
   surface entry point (tower construction, a vanishing denominator).  The
   logarithmic part over a prime of a transcendental tower whose places or
   residues are Root objects is one RootSum over the roots of the prime
   (RootSumLogand, the Rothstein--Trager form), and the residual is reduced
   by the rational function the kernel evaluates: term-by-term arithmetic
   over the splitting field of a quartic prime did not finish.

   The function names are the Python names in CamelCase; the verbose trace
   lines are the same, so sessions can be compared between the two.          *)

LoadModule["mixed/KummerRadicals.m"];   (* KummerSplit, KummerIntegrate (shared with Trager) *)
LoadModule["algebraic/MethodVerbose.m"];   (* the stage trace shared with the other integration methods *)
BeginPackage["ParallelMixed`", {"Mathilda`", "KummerRadicals`"}];   (* LoadModule *)

Tower::usage = "Tower[gens, derivs, q, m] builds the differential tower L = F(gens)(y), y^m = q (m = 2 by default), over which ParallelIntegrateMixed works. For m >= 3 the elements are m-tuples of coordinates on the Trager basis w_i = y^i/E_i, q must be m-th-power-free, and the Association also carries \"m\", \"n\" (the tuple length), \"E\", the multiplication table \"mul\", the logarithmic derivatives \"Lam\" (D w_i = Lam_i w_i) and \"Dw\" = {D w_0, ..., D w_{m-1}}.
  gens   -- list of generator symbols {t1, ..., tn}; t1 = x is the base variable and must satisfy D(x) = 1.
  derivs -- list of pairs {a, b}, one per generator, giving D(ti) = a + b y with a, b rational functions of the generators. The pair for x is {1, 0}. Generators above the radical may have b != 0 (their derivatives involve y): this is the 'mixed' setting.
  q      -- the radicand, a squarefree polynomial in the generators (usually in x alone); omit it, or pass None, for m = 1 (a purely transcendental tower, e.g. after a pure root has been flattened into the basis).
The result is an Association with keys \"gens\", \"derivs\", \"q\" and, when q is present, \"Dy\" = D(y) as a pair, computed from Dq = Q0 + Q1 y as Dy = Dq/(2y) = Q1/2 + (Q0/(2q)) y.";

TowerD::usage = "TowerD[T, u] is the derivation of the tower T applied to the pair u = {a, b} = a + b y, returned as a pair. It is the sum of D applied coefficientwise to a and b (through every generator, using the chain rule with T[\"derivs\"]) and of b D(y), with y^2 = q used to keep the result on the basis {1, y}.";

ClassifyPrime::usage = "ClassifyPrime[T, p] classifies the height-one primes of the working ring lying over the irreducible polynomial p (Definition 4.3 of the paper) and returns {branch, eta, delta, special}:
  branch  -- True if p divides the radicand q (the primes over p are ramified, e_P = 2);
  eta     -- the order of the denominator divisor of D at P: eta = max(0, -v_P(D t_i), -v_P(D y));
  delta   -- the pole order of the derivation, delta = 1 + eta, so that v_P(D g) = v_P(g) - delta for v_P(g) != 0 at a normal prime (the valuation lemma);
  special -- True if P is special (v_P(D pi) > -eta for the uniformiser pi = p, or pi = y at a branch prime), False if P is normal. Special primes are carried as candidate logands and may appear in the denominator of the integral with a guessed exponent; normal primes obey the valuation lemma and carry residues.";

CertifyNonconstant::usage = "CertifyNonconstant[tau, gens] decides exactly whether a residue tau -- an element of the residue field kappa(P), given as an expression in the generators, algebraic numbers and at most one algebraic function Sqrt[A] -- lies outside the constant field Fbar. It returns
  True      -- tau is certified NOT to be a constant (this is the residue certificate of non-elementarity, Proposition 9.2(a));
  False     -- tau is a constant, possibly in disguise (e.g. (x + Sqrt[x^2+1]) (x - Sqrt[x^2+1]));
  Undecided -- the expression contains more than one algebraic function, or a non-square-root algebraic function, and no verdict is issued.
The decision reduces tau to the canonical form (a + b Sqrt[A]) / D0 with a, b, D0 rational in the generators; tau is constant iff b = 0 and a/D0 is free of the generators. A constant-in-disguise must never be mistaken for an obstruction, so a syntactic free-variable test is not used.";

ParallelIntegrateMixed::usage = "ParallelIntegrateMixed[integrand, x, opts] returns an antiderivative, {\"not elementary\", ...} (a certificate, independently confirmed when the tower has more than one transcendental kernel) or {\"failed\", reason, ...} (no verdict). It integrates an expression in x built from rational operations, one simple radical y^m = q, pure roots that flatten (Lemma 3.2: a root whose base is linear in a generator with a constant coefficient, such as Sqrt[x], Sqrt[x + Log[x]], (x + Exp[x])^(1/3), Sqrt[Log[x]]), and logarithms, exponentials and tangents of expressions in the field generated so far; several flat radicals are split into Kummer pieces first, and a radical of a transcendental kernel is reduced by a change of variable. The tower is constructed automatically (BuildTower, with the structure theorem), the integral computed by the pair form below, and the result returned in terms of x. Every antiderivative is verified before it is returned: PossibleZeroQ[D[result, x] - u integrand] with x complex, for a global unit u in {1, -1, I, -I} (the branch of the radical); a result that cannot be verified within $ParallelMixedVerifyBudget declines with {\"failed\", \"verification failed\"}.
ParallelIntegrateMixed[{f0, f1}, T, opts] integrates f = f0 + f1 y over the tower T by the parallel (Risch-Norman) method of the paper (Algorithm 4). It returns one of
  an expression in the generators and q^(1/m)   -- the integral;
  {\"not elementary\", p, tau}                    -- Proposition 9.2(a): the residue tau at a normal prime over p is not a constant (p = \"v_oo\" for the hypertangent place at infinity);
  {\"not elementary\", reason, bounds}            -- Proposition 9.2(b): no solution at proved degree bounds with a complete logand set and a residue-free residual, the reason naming how the unit set is known complete; over a curve the variant (b'), \"holomorphic remainder: ...\", when the residual is residue-free at the places over infinity too (a differential of the second kind that is not exact, no unit needed);
  {\"not elementary\", \"residue divisor not torsion: reduction mod p\", ...} -- Proposition 9.4: a residue divisor, or the class of the places at infinity, proved non-torsion by reduction modulo primes;
  {\"failed\", reason, ...}                       -- no verdict: the reason names what is missing (a guessed degree bound, a torsion divisor not realised on a curve of genus > 1, an undecided residue, ...).
The mechanisms of Part II are all present: norm search, deep residues, residue classes in the residue field, units (continued fractions) and S'-units, elliptic torsion (Miller functions), the place at infinity, the holomorphic-remainder and non-torsion certificates.
Options: \"SplitSpecials\" -> Automatic (default) retries a failed system with every special prime split into its linear factors over the algebraic closure, each with its own coefficient (needed e.g. for Sqrt[Tan[x]]); True always splits, False never. \"Bounds\" -> {b1, ..., bn} fixes the degree bounds of the numerator of the rational part in each generator (default: Algorithm 6 of the paper -- proved by Proposition 8.11 where it applies, else the maximal degree occurring + 2, raised on retry). \"SpecialExponent\" -> k (default 0) raises the guessed exponent of every special prime absent from the denominator by k (the retry ladder tries 1 and 2 itself). \"StructureTheorem\" -> True (default) makes BuildTower test every new Exp and Log against the generators present (Risch structure theorem) so the generators are algebraically independent; False builds the naive tower. \"Prepasses\" -> True (default) lets the surface entry try its pre-passes first (u = x^k, a change of variable for a radical of a transcendental kernel, the Kummer split of several radicals, and on an explicit request for a purely algebraic integrand in one radical the Trager consultation: Trager's certificate is returned for a radical of index >= 3, and an integral Trager proves elementary skips the non-torsion certificate search); False builds the tower on the integrand as given. \"RealForm\" -> True (default) rewrites conjugate pairs of logarithms as real logarithms and arctangents (Rioboo); False keeps the logarithmic part as it comes, deterministically. \"Verbose\" -> True prints the research trace: the tower, the classification of every prime, the residues on every sheet, the candidate logands, units and torsion, the degree bounds with their criteria, the ansatz, the retry rungs and the pre-passes. ParallelMixedData returns the same information as an Association.
Steps (Algorithm 4): factor the denominator of f; for each prime, ClassifyPrime; specials become candidate logands and denominator factors; normal primes with a pole deeper than delta contribute Hermite factors to the denominator; normal primes with a pole of order exactly delta carry residues, computed on every sheet, certified constant or not, and realised as logands (equal residues -> the polynomial p; residues split by the curve -> the quadratic y-split; at a prime of degree > 4 the residues are computed in the residue field K[g]/(p) -- the residue polynomial of Rothstein and Trager -- and each residue class is realised from its sheet polynomial by Hensel lifting and linear algebra over K(c)); then the tower specials are added, the residual f - Sum c_i D u_i / u_i is formed, and the linear system for the rational part and the unknown logand coefficients is solved.";

ParallelMixedData::usage = "ParallelMixedData[f, x, opts] runs the parallel mixed-tower method once on f (as ParallelIntegrateMixed[f, x, opts] does, with the same options) and returns an Association describing the run: \"Tower\" (gens, derivs, q, m and the back-substitution \"back\" of the generators to x), \"Integrand\" (f on the tower, in the generators and y), \"Primes\" (one Association per prime of the denominator: \"p\", \"Branch\", \"Eta\", \"Delta\", \"Special\", \"Valuation\" = v_P(f), \"Residues\"), \"HermiteDenominator\", \"Logands\" (\"Special\" candidate primes, \"Residue\" logands {c, u} realised from the residues, \"RootSum\" logands, \"Units\" candidates), \"Units\" (with \"CompleteBy\": how the unit set is known complete), \"Torsion\" (orders of the torsion divisors realised, those left unrealised, a non-torsion certificate), \"Bounds\" (a list {generator or special prime, bound, criterion}, the criterion \"K1\"...\"K4\" when Proposition 8.11 proves the bound, \"Guess\" otherwise, \"Option\" for bounds given by the \"Bounds\" option), \"Unknowns\" (the size of the ansatz), \"Rungs\" (the retry ladder: each rung with its status), \"Result\", \"Verdict\" (\"Elementary\", \"NotElementary\" or \"Failed\"), \"Certificate\" (\"NonconstantResidue\" (a residue that is not a constant), \"HolomorphicRemainder\" -- the unit set complete, \"ResidueFreeRemainder\" -- the residual residue-free at the places over infinity too, \"NonTorsion\" -- the residue divisor not torsion by reduction, \"Trager\" for a certificate of Trager's algorithm on a piece or from the Trager consultation, or None) and, with a certificate, \"CertificateReason\" (the hypothesis used). The analysis keys belong to one run, the decisive one, and \"Tower\" and \"Integrand\" are that run's own: when it ran on a changed model (the Lemma 3.4 rescaling, a conic parametrised, the cubic model of a quartic) the tower BuildTower built is \"SurfaceTower\" (with \"SurfaceIntegrand\"); several runs are each listed under \"Runs\" with their own tower. A pre-pass that changed the integrand is listed under \"Prepasses\"; when the integrand splits into Kummer pieces each piece is described under \"Pieces\". The generators are the fixed symbols t1, t2, ... (transcendental), u1, ... (flattened roots), w1, ... (conic parameters) and y (the radical) of the ParallelMixed` context. The analysis is not memoised across calls, so one call costs about one ParallelIntegrateMixed.";

BuildTower::usage = "BuildTower[integrand, x] constructs the differential tower for a surface expression. Returns {T, {f0, f1}, back, Y}: the Tower T, the integrand as a pair f0 + f1 y on T, the list of back-substitution rules mapping the generator symbols (and flattened roots) to their surface expressions in x, and the symbol Y used for y during the conversion. Processing is innermost-first: Log[a] -> new generator t with D t = D a / a; Exp[a] -> t with D t = t D a; Tan[a] -> t with D t = (1 + t^2) D a; a root base^(k/m) whose base is c g + r with g a generator, c a constant and r free of g is flattened, g -> (u^m - r)/c, D u = D(base)/(m u^(m-1)); any other root base^(k/m) with polynomial base becomes the radical y^m = base (pairs on {1, y} for m = 2, m-tuples on the Trager basis for m >= 3). Fails with a message if two distinct unflattenable radicals occur or if a radicand is not an m-th-power-free polynomial. The new generators are the fixed symbols ParallelMixed`t1, t2, ... (Log, Exp, Tan), u1, ... (flattened roots), w1, ... (conic parameters) and ParallelMixed`y (the radical), the first names not already in the integrand, so a tower reads the same in every session.";
BuildTower::radicals = "More than one unflattenable radical (`1` and `2`); the implementation handles one simple radical.";
BuildTower::mixedroots = "Roots of degree `1` and `2` of the same radicand `3`.";
BuildTower::powerfree = "The radicand `1` is not `2`-th-power-free.";
BuildTower::radical3 = "The derivative of `1` needs Sqrt[`2`], but the tower has the radical y^`3` = `2`.";
BuildTower::radicand = "The radicand `1` is not a squarefree polynomial in the generators.";
BuildTower::residual = "Could not reduce the integrand to a rational function of the generators and y: `1`.";

(* The CPU-time budgets are exported (public, ParallelMixed`) so a caller can
   raise them by their short names -- the stress harnesses do, and
   src/calculus/integrate.c Blocks them: $SpecialTimeBudget down for the Automatic
   cascade, and the three ParallelMixedTower budgets to Infinity for an explicit
   Method -> "ParallelMixedTower" (or Integrate`ParallelMixedTower) request, which
   then runs until it decides or the caller's own TimeConstrained fires.  The
   defaults are backstops for the cascade and internal callers only.
   $SpecialTimeBudget belongs to ParallelMixedSpecial.m and $RewriteBudget to
   logrewrite.m, both loaded into ParallelMixed`Private`; declaring them here makes
   their short names resolve to the public symbols. *)
$ParallelMixedTimeBudget::usage = "$ParallelMixedTimeBudget is the CPU-time budget in seconds (default 45) for one ParallelIntegrateMixed solve; past it the solve declines with {\"failed\", \"time budget exceeded\"}. Infinity for an explicit Method -> \"ParallelMixedTower\" request.";
$ParallelMixedVerifyBudget::usage = "$ParallelMixedVerifyBudget is the CPU-time budget in seconds (default 15) for the PossibleZeroQ verification of one ParallelIntegrateMixed antiderivative; past it the antiderivative is declined, with {\"failed\", \"verification failed\"}. Infinity for an explicit Method -> \"ParallelMixedTower\" request.";
$RewriteBudget::usage = "$RewriteBudget is the CPU-time budget in seconds (default 30) for rewriting the logarithmic part of a ParallelIntegrateMixed antiderivative in real form; past it the complex logarithms are kept. Infinity for an explicit Method -> \"ParallelMixedTower\" request.";
$SpecialTimeBudget::usage = "$SpecialTimeBudget is the CPU-time budget in seconds (default 45) for one special-function-stage solve (IntegrateSurfaceSpecial); the Automatic Integrate cascade scopes it down to 10 s.";
Undecided;
$VerboseLevel::usage = "ParallelMixed`$VerboseLevel traces the parallel mixed-tower method as Integrate[f, x, Method -> \"ParallelMixedTower\"], the Automatic cascade's ParallelMixedTower stage or its special-function stage runs it. False or 0 (the default): no output. True or 1: each stage with its key results and CPU seconds -- the pre-passes (u = x^k, kernel substitution, Kummer split), the mixed tower built (its transcendental generators with their derivatives, the algebraic generator y^m = q, the tower's height), the conic and quartic changes of model, the analysis (determined logarithms, RootSum logands, special logands, units and S'-units), the ansatz (the denominator, the degree bounds and whether they are proved, the candidate logarithms and special functions, the unknown count), the linear system (equations x unknowns, the route, the solve CPU seconds, solved or not), the solution, the real form of the logarithmic part, the verification (the branch unit u with D[F] = u f), the confirmation of a certificate, and every decline with its reason -- indented by depth, long values cut to a leaf-count summary. 2: also the intermediate objects (the analysis records, the solution's substitution, the answer before the real form, every value in full). Output by Print; the answer is the same at every level. The \"Verbose\" option is the separate, SymPy-comparable trace of the research code.";
If[!ValueQ[$VerboseLevel], $VerboseLevel = False];

Begin["`Private`"];

(* BudgetOf[v, d]: the (CPU-time) budget a budget symbol holds, or its default d
   when the symbol has no usable value (a positive number or Infinity).

   The four public budgets ($ParallelMixedTimeBudget, $ParallelMixedVerifyBudget,
   $RewriteBudget, $SpecialTimeBudget) are user settings, and this package is
   loaded LAZILY -- on the first call that needs it, which may sit inside the
   caller's own Block[{ParallelMixed`$SpecialTimeBudget = 2}, Integrate[...]].
   Two rules keep such a setting effective:
     * a budget is initialised only when it has no value, so a load inside the
       caller's Block keeps the caller's value instead of overwriting it (it used
       to: the Block's 2 s became 45 s and the call ran 31.8 s);
     * every use reads the budget through BudgetOf with the default, so the
       budget survives the Block's exit too -- Block restores the value the
       symbol had BEFORE the load, which is none, and every later call used to
       hand TimeConstrained a symbolic budget and return unevaluated. *)
BudgetOf[v_, d_] := If[v === Infinity || (NumericQ[v] && TrueQ[v > 0]), v, d];

(* pmtFreshGen[pfx, avoid]: the generator symbol ParallelMixed`<pfx><k> for the
   least k >= 1 that does not occur in avoid.  The tower generators are named
   this way (t1, t2, ... for Log/Exp/Tan, u1, ... for flattened roots and
   substitutions, w1, ... for conic parameters, s1, ... for the cubic model) so
   that towers, traces, ParallelMixedData and failure tuples read the same in
   every session: Unique["t"] numbered them by the session's history (t6, t85,
   u87).  The names are public (ParallelMixed`), never Private`, and a name
   already present in the integrand or the tower is skipped, so a generator
   never captures a symbol of its input.  So is a name that has acquired a
   value or rules: once ParallelMixed`t1 exists a bare t1 typed at the prompt
   resolves to it, and t1 = 7 there must not turn a generator into a number.
   Two live towers never share a name:
   the only nested tower constructions are the pre-passes of the surface entry,
   which run before its own tower is built, and the model changes of the pair
   form (ConicToLine, QuarticToCubic), which avoid the tower they rewrite. *)
pmtFreshGen[pfx_String, avoid_] := Module[{k = 1},
  While[! pmtGenFreeQ["ParallelMixed`" <> pfx <> ToString[k], avoid], k++];
  Symbol["ParallelMixed`" <> pfx <> ToString[k]]];
(* pmtGenFreeQ[name, avoid]: the symbol name is usable as a generator -- absent
   from avoid, with no value, no rules and no attributes *)
pmtGenFreeQ[name_String, avoid_] := ToExpression[name, InputForm, Function[s,
  FreeQ[avoid, s] && ! ValueQ[s] && DownValues[s] === {} && Attributes[s] === {}, HoldAll]];
(* pmtFreshY[avoid]: the symbol of the radical, ParallelMixed`y, else y1, y2, ... *)
pmtFreshY[avoid_] := If[pmtGenFreeQ["ParallelMixed`y", avoid], Symbol["ParallelMixed`y"], pmtFreshGen["y", avoid]];

(* ------------------------------------------------------------ the run recorder
   ParallelMixedData reads one run of the method from the records the code
   already computes: the classification of every prime and its residues
   (AnalyseSteps), the torsion orders (TorsionRealise), the degree bounds with
   their criteria (PlaceBounds), the ansatz (iPIM), the retry rungs
   (iParallelIntegrateMixed), the tower and the pre-passes (the surface entry).
   pmdNote[kind, data] appends <|"kind", "surface", data...|> to $pmdEvents
   while $pmdOn is True (Blocked by ParallelMixedData only); data is held, so a
   normal run pays one function call per record and builds nothing.  Every
   surface call (the entry, and the pre-passes and Kummer pieces it hands to
   itself) gets an id; the records of a run nest by the "parent" of each. *)
$pmdOn = False; $pmdEvents = {}; $pmdSurf = 0; $pmdNext = 0;
SetAttributes[pmdNote, HoldRest];
pmdNote[kind_String, data_] := If[TrueQ[$pmdOn], AppendTo[$pmdEvents, Join[<|"kind" -> kind, "surface" -> $pmdSurf|>, data]]];
SetAttributes[pmdSurface, HoldAll];
pmdSurface[f_, x_, body_] := If[! TrueQ[$pmdOn], body,
  With[{parent = $pmdSurf, id = ++$pmdNext},
    Block[{$pmdSurf = id},
      pmdNote["surface", <|"id" -> id, "parent" -> parent, "f" -> f, "x" -> x|>];
      With[{r = body}, pmdNote["result", <|"result" -> r|>]; r]]]];
(* an integrator of a Kummer piece or a substitution image, recorded with its method *)
pmdAttempt[name_String, fn_] := Function[h, With[{r = fn[h]},
  pmdNote["attempt", <|"method" -> name, "integrand" -> h, "result" -> r|>]; r]];

(* pmtFormalRootSum[e]: RootSum[Function[z, p], Function[z, b]] with the bound
   variable z (a Unique symbol of RootSumLogand, z153) written as the formal
   slot, RootSum[p(#1) &, b(#1) &] -- the form every other integrator returns *)
pmtFormalRootSum[e_] := e /. RootSum[Function[z_Symbol, p_], Function[z2_Symbol, b_]] /; FreeQ[{p, b}, _Function | _Slot] :>
  With[{pp = p /. z -> Slot[1], bb = b /. z2 -> Slot[1]}, RootSum[Function[pp], Function[bb]]];

(* ------------------------------------------------------------ pair arithmetic *)
(* Can[e]
   Canonical form of a rational function with algebraic-number coefficients:
   Together followed by Cancel with Extension -> Automatic, so that common
   factors are removed exactly even when the coefficients involve I, Sqrt[3],
   Root objects, etc.  Every pair operation runs its results through Can; it
   is the counterpart of SymPy's cancel(..., extension=True), the step that
   made the algebraic-number-heavy examples (Guenther) tractable.            *)
(* Field-aware canonicalisation.  When the coefficients involve algebraic
   constants (Root objects, numeric radicals, Gaussian Complex numbers),
   Cancel[Together[.], Extension -> Automatic] on the RAW radicals re-derives the
   algebraic tower every call and runs the polynomial GCD over it -- the dominant
   cost of the compositum cases (Charlwood P8 ~63% of its time, P4 ~33%).  Instead
   map the atoms to AlgebraicNumber[theta] in one common number field K = Q(theta)
   (FieldData = ToNumberField + a radical basis, MEMOISED by atom set so the field
   is built once, ~2 ms), run the native FLINT field Together/Cancel over K, and
   map the field coefficients back to radicals via FieldData's `back`.  Measured on
   P8's worst call: value-identical, 0.48 s -> 0.0025 s (~190x), and a more reduced
   result (LeafCount 390 -> 63) that also speeds every downstream op.  A rational
   input, a tiny one (below the size gate, where the field detour costs more than it
   saves), or one whose atoms do not generate a number field falls back to the
   original Extension -> Automatic path unchanged.  $CanFieldEnabled = False forces
   that path everywhere (A/B differential).

   $CanFieldMinLeaves is the size below which the detour is not worth taking: its
   own cost is the map back through FieldData's `back`, a vector-matrix product
   per coefficient, paid on every Can.  Re-measured 2026-09-28 after CanRaw
   stopped asking for the extension unconditionally (below), and left where it
   was: turning the detour off entirely takes Charlwood P8 from 0.68 s to 3.39 s
   (its compositum fractions are exactly what the detour is for), and raising the
   gate to 200 leaves buys A27 0.37 s and costs P8 1.4 s and A40 0.5 s.  The
   ansatz assembly keeps its own field mapping (AnsatzSystem), which is not this
   flag: there the field is the POINT, not a canonicalisation detour, and the
   coefficients stay in AlgebraicNumber form for the solve. *)
$CanFieldEnabled = True;
$CanFieldMinLeaves = 40;
$CanFieldMemo = <||>;
(* $AnsatzColMemo: the unknown-free logand columns of AnsatzSystem (the unit and
   S'-unit columns D u / u, the special columns D p / p, and the residual read as
   {numerator, denominator} pairs).  They depend on the tower, the unit and
   special lists and the residual ONLY -- not on the degree bounds, the special
   exponents or the monomials -- so every rung of the retry ladder (five of them
   on Charlwood P4, A2, A3, A16) recomputed the same TowerD/TDiv/Can work.      *)
$AnsatzColMemo = <||>;
(* CanRaw[e]: Together, then Cancel over the extension generated by the
   constants.  The Extension -> Automatic option is asked for ONLY when a
   Gaussian constant is present: measured on this kernel, the plain one-argument
   Cancel detects a radical coefficient field from the operands themselves and
   reduces identically (x^2 - 2 over x - Sqrt[2], a common factor over
   Q(Sqrt[5]), a nested Sqrt[1 + Sqrt[5]]), while the option re-derives the
   splitting field on every call -- 51 ms against 1.9 ms on one nested-radical
   fraction, a 27x tax for the same answer.  The one case where it is NOT the
   same answer is Complex: (1 + x^2)/(x - I) reduces to x + I only with the
   option.  Detected with the _Complex PATTERN, not FreeQ[e, Complex]: this
   kernel's FreeQ with a bare type-symbol does not match an atom's type-head
   (docs/notes/MATHILDA_DIVERGENCES.md). *)
CanRaw[e_] := With[{t = Together[e]},
  If[Cases[t, _Complex, {0, Infinity}] === {}, Cancel[t], Cancel[t, Extension -> Automatic]]];
(* FieldDataMemo[atoms]: FieldData memoised by the atom set.  Building the field
   is the expensive half of the detour (ToNumberField + the radical basis), and
   the same atom set recurs on every Can of a run and again in AnsatzSystem, so
   the memo is shared by both.  Keyed by the SORTED atoms: the key identifies the
   set, not the order the caller happened to collect it in. *)
FieldDataMemo[atoms_] := With[{key = Sort[atoms]},
  If[KeyExistsQ[$CanFieldMemo, key], $CanFieldMemo[key], $CanFieldMemo[key] = FieldData[atoms]]];
(* Once the coefficients ARE AlgebraicNumber[theta] in one field, Cancel needs no
   Extension: the field arithmetic is already exact and canonical, and the option
   sends Cancel back through extension_autodetect + a generic gcd/quotient pass
   that re-derives the very field we just built (315 ms against 0.2 ms on a
   LeafCount-73 fraction over Q(Sqrt[2])).  Dropping it is value-identical -- the
   two agree on every fraction of the corpus -- and takes the suite 26.0 -> 22.4 s. *)
(* CanCombinedQ[u]: did Together/Cancel actually put u over a common
   denominator?  A combined p/q has no negative power left in its NUMERATOR; an
   expression Together declined to touch still carries the original quotients
   there.  This is the detour's self-check, not a nicety -- see Can. *)
CanCombinedQ[u_] := FreeQ[Numerator[u], Power[_, _?(NumericQ[#] && Negative[#] &)]];

Can[e_] := Module[{atoms, fd, u},
  If[! TrueQ[$CanFieldEnabled], Return[CanRaw[e]]];
  atoms = DeleteDuplicates[Cases[e, _Root | _Complex | Power[_?NumericQ, _Rational], {0, Infinity}]];
  If[atoms === {} || LeafCount[e] < $CanFieldMinLeaves, Return[CanRaw[e]]];
  (* Only a COMPLEX atom earns the detour.  Its whole value is to do the field
     arithmetic once over AlgebraicNumber instead of making CanRaw re-derive the
     splitting field on every call, and CanRaw asks for Extension -> Automatic --
     the expensive branch, 51 ms against 1.9 ms -- exactly when a Complex atom is
     present.  With only real radicals CanRaw takes its CHEAP branch, plain
     one-argument Cancel, which the comment above records as reducing identically
     on radicals; so for those the detour cannot win, and it can lose badly.
     Measured on corpus #110's Miller logand over Q(Sqrt[2]), the norm
     v1^2 - q v2^2: the direct path is Together 1.3 ms to 56 leaves, while the
     detour's Together takes 2.7 s and returns 6732 leaves -- a 41x blow-up from
     one 164-leaf input -- after which Cancel does not finish at all.  That one
     call, reached four times through TDiv, was the whole of #110's budget. *)
  If[FreeQ[atoms, _Complex], Return[CanRaw[e]]];
  fd = FieldDataMemo[atoms];
  If[! MatchQ[fd, {_, _}], Return[CanRaw[e]]];
  u = Cancel[Together[e /. fd[[1]]]];
  (* Together BAILS on an expression that carries an AlgebraicNumber in a
     DENOMINATOR and a factor in a second variable -- it returns its argument
     untouched rather than combining, so the detour hands back something no more
     reduced than it went in.  Can is the zero test of the whole of Part II, and
     a false NON-zero from it is not a slow answer but a wrong one: it makes the
     ansatz system look inconsistent, which is a decline at best and, since the
     Proposition 9.2(b) certificate reads exactly that inconsistency, a FALSE
     CERTIFICATE at worst.  Measured: the remainder of Sin[x]/x^2 after its two
     Ei columns has the antiderivative -Sin[x]/x, and Part II certified it
     non-elementary.  Fall back to the (slower, ~27x on Complex atoms) direct
     path, which gets these right -- the detour is an optimisation and is only
     entitled to the cases it actually canonicalises.
     The underlying Together defect is tracked separately; minimal repro:
       a = AlgebraicNumber[-2 I, {0, -1/2}];
       Together[(a/(1 + a t) + 1/(1 - t)) (x + t^2 x)]   (* returns its input *) *)
  If[! CanCombinedQ[u], Return[CanRaw[e]]];
  u /. a_AlgebraicNumber :> fd[[2]][a]];

(* $analyses: the once-per-integrand analyses of iPIM (Steps 1--14 of Algorithm 4), keyed by Hash[{f0, T}] *)
$analyses = <||>;
(* pmtDescent[body]: body, with the per-integration memos scoped to ONE
   top-level descent: $analyses, $AnsatzColMemo, $ClassifyMemo (below) and
   logrewrite.m's $lrRZF.  They exist to share work between the rungs and
   sub-calls of one integration; their keys carry the descent's own scratch
   symbols (the radical's y, the tower generators, Module locals) -- directly,
   or through a Hash of them -- and, for $analyses, a fresh "sp<n>" per
   SPAnalyse, so no later integration can ever hit them.  Kept for the session
   they grew on every Integrate call that reached Part II (20+ symbols and
   ~1 KB of analyses per call, never released).  The outermost entry (either surface
   form, or IntegrateSurfaceSpecial) opens the scope; a nested entry shares it.
   Block restores (and so frees) the memos on every exit path, a Throw or an
   abort included.  $CanFieldMemo stays session-wide: it is keyed by the
   integrand's CONSTANT atoms only (Sqrt[2], Root objects), so it is a bounded
   cache of number fields that later integrals reuse, not per-call state. *)
SetAttributes[pmtDescent, HoldAll];
pmtDescent[body_] := If[TrueQ[$pmtInDescent], body,
  Block[{$pmtInDescent = True, $analyses = <||>, $AnsatzColMemo = <||>,
          $ClassifyMemo = <||>, $lrRZF = <||>}, pmtVerboseNest["ParallelMixedTower", body]]];

(* The verbose trace, ParallelMixed`$VerboseLevel: the shared trace of the
   integration methods (src/internal/algebraic/MethodVerbose.m) under the name
   ParallelMixedTower.  The outermost descent opens it (pmtDescent), each solve
   on a tower nests one level deeper.  Every wrapper holds its arguments, so a
   trace site costs two comparisons while the trace is off. *)
pmtVerboseQ::usage = "pmtVerboseQ[level] is True when ParallelMixed`$VerboseLevel (or an enclosing traced run) reaches level.";
pmtVerboseQ[level_Integer] := MethodVerbose`TraceOnQ[ParallelMixed`$VerboseLevel, level];

pmtVerbose::usage = "pmtVerbose[level, stage, items...] prints a stage of the ParallelMixedTower trace with its items (\"label\" -> value or a string) when the trace reaches level. HoldRest.";
SetAttributes[pmtVerbose, HoldRest];
pmtVerbose[level_Integer, stage_, items___] := If[pmtVerboseQ[level],
  MethodVerbose`TraceEmit["ParallelMixedTower", MethodVerbose`TraceLevel[ParallelMixed`$VerboseLevel], stage, {items}]];

pmtVerboseNest::usage = "pmtVerboseNest[label, body] is body one trace level deeper (MethodVerbose`TraceNest under the name ParallelMixedTower); with the trace on it ends with label's returned value, and at the outermost level the total CPU time. HoldRest.";
SetAttributes[pmtVerboseNest, HoldRest];
pmtVerboseNest[label_, body_] := MethodVerbose`TraceNest["ParallelMixedTower", ParallelMixed`$VerboseLevel, label, body];

pmtVerboseOutcome::usage = "pmtVerboseOutcome[r] is r, a result of the surface or pair-form integrator; with the trace on a status list ({\"failed\", reason, ...} or {\"not elementary\", reason, ...}) is printed as a decline or a certificate with its reason (for {\"not elementary\", p, tau}: the residue tau at the prime p is not constant) and the stage it came after.";
(* The traced definition carries the condition and the plain one is r itself:
   after a $RecursionLimit overflow the evaluator rewrites each call once and
   may leave a condition unevaluated, which then falls through to r -- never to
   an unevaluated If around it (parallelmixedtower_tests). *)
pmtVerboseOutcome[r_] /; TrueQ[pmtVerboseQ[1]] && MatchQ[r, {_String, ___}] := (
    pmtVerbose[1, Switch[r[[1]], "failed", "Decline", "not elementary", "NonElementary", _, r[[1]]] <> " returned",
      "reason" -> Which[
        Length[r] >= 2 && StringQ[r[[2]]], r[[2]],
        (* {"not elementary", p, tau}: Liouville's residue criterion *)
        r[[1]] === "not elementary" && Length[r] >= 3,
          "the residue " <> ToString[r[[3]], InputForm] <> " at the prime " <> ToString[r[[2]], InputForm] <> " is not a constant",
        True, r[[1]]],
      "after stage" -> MethodVerbose`TraceLastStage[],
      If[pmtVerboseQ[2] && Length[r] >= 3, "data" -> Drop[r, 2], Sequence @@ {}]];
  r);
pmtVerboseOutcome[r_] := r;

pmtVerboseTower::usage = "pmtVerboseTower[label, T] prints the mixed tower T with the trace on: its transcendental generators with their derivatives, the algebraic generator y^m = q, and the height of the tower.";
pmtVerboseTower[label_String, T_Association] := pmtVerbose[1, label,
  "transcendental generators" -> T["gens"], "derivatives D g" -> (First /@ T["derivs"]),
  "algebraic generator" -> If[T["q"] === None, "none", "y^" <> ToString[T["m"]] <> " = " <> ToString[T["q"], InputForm]],
  "height (generators + radical)" -> Length[T["gens"]] + If[T["q"] === None, 0, 1]];
(* Padd[u, v], Pscale[s, u], Pmul[u, v, q], Pdiv[u, v, q]
   Arithmetic in L = K(y), y^2 = q, on pairs {a, b} = a + b y.
     Padd     componentwise sum;
     Pscale   multiplication by a scalar s of K;
     Pmul     (a0 + a1 y)(b0 + b1 y) = (a0 b0 + a1 b1 q) + (a0 b1 + a1 b0) y;
     Pdiv     u / v = u * conj(v) / N(v) with conj(v) = v0 - v1 y and the norm
              N(v) = v0^2 - q v1^2 in K (so the quotient is again a pair).
   For m = 1 (q = None) the second component is identically 0 and only Padd
   and Pscale are used.                                                      *)
Padd[u_, v_] := Can /@ (u + v);
Pscale[s_, u_] := Can /@ (s u);
Pmul[u_, v_, q_] := {Can[u[[1]] v[[1]] + u[[2]] v[[2]] q], Can[u[[1]] v[[2]] + u[[2]] v[[1]]]};
Pdiv[u_, v_, q_] := Module[{nrm = Can[v[[1]]^2 - q v[[2]]^2], w},
  w = Pmul[u, {v[[1]], -v[[2]]}, q];
  {Can[w[[1]]/nrm], Can[w[[2]]/nrm]}];

(* ------------------------------------------------------------ the tower *)
(* Tower[gens, derivs, q]  -- see the usage message.
   Internally: the derivative pairs are normalised with Can, and when q is
   present the pair Dy is stored so that TowerD can differentiate y without
   recomputing Dq each time.                                                 *)
Tower[gens_List, derivs_List, q_: None, m0_: 2] := Module[{T, Q, m, n, sfl, Qs = <||>, EE, mul, Lam, Qh, Dw},
  m = If[q === None, 1, m0]; n = If[m <= 2, 2, m];
  T = <|"gens" -> gens, "derivs" -> (Can /@ # & /@ (PadRight[#, n] & /@ derivs)), "q" -> q,
        "m" -> m, "n" -> n, "E" -> ConstantArray[1, n]|>;
  If[q =!= None && m == 2,
    Q = Dhat[T, q];                           (* Dq = Q0 + Q1 y *)
    T = Append[T, "Dy" -> {Can[Q[[2]]/2], Can[Q[[1]]/(2 q)]}];  (* Dy = Dq/(2y) = Q1/2 + Q0 y/(2q) *)
    T = Append[T, "Dw" -> {{0, 0}, T["Dy"]}]];
  If[q =!= None && m >= 3,
    (* the Trager basis w_i = y^i/E_i, E_i = prod_l Q_l^Floor[i l/m] for the
       squarefree decomposition q = lc prod_l Q_l^l, and the multiplication
       table w_i w_k = c_ik w_((i+k) mod m) with polynomial c_ik *)
    sfl = Select[FactorSquareFreeList[Expand[q]], ! FreeQ[#[[1]], Alternatives @@ gens] &];
    Do[Qs[fc[[2]]] = Lookup[Qs, fc[[2]], 1] fc[[1]], {fc, sfl}];
    EE = Table[Expand[Times @@ KeyValueMap[#2^Floor[i #1/m] &, Qs]], {i, 0, m - 1}];
    mul = Table[If[i + k < m,
        {i + k, Expand[Cancel[EE[[i + k + 1]]/(EE[[i + 1]] EE[[k + 1]])]]},
        {i + k - m, Expand[Cancel[q EE[[i + k - m + 1]]/(EE[[i + 1]] EE[[k + 1]])]]}],
      {i, 0, m - 1}, {k, 0, m - 1}];
    T = Join[T, <|"E" -> EE, "mul" -> mul|>];
    Qh = Dhat[T, q];
    Lam = Table[With[{lam = Pscale[(i/m)/q, Qh]},
        If[EE[[i + 1]] =!= 1, Padd[lam, Pscale[-1/EE[[i + 1]], Dhat[T, EE[[i + 1]]]]], lam]], {i, 0, m - 1}];
    T = Append[T, "Lam" -> Lam];
    Dw = Table[TowerD[T, TUnit[T, i]], {i, 0, m - 1}];
    T = Join[T, <|"Dw" -> Dw, "Dy" -> Dw[[2]]|>]];
  T];

(* tuples: padding, unit vectors, scalars *)
TPad[T_, u_] := PadRight[u, T["n"]];
TUnit[T_, i_] := UnitVector[T["n"], i + 1];
TScalar[T_, a_] := PadRight[{a}, T["n"]];
(* TimesW[T, t, i]: the tuple t times the basis element w_i (m >= 3) *)
TimesW[T_, t_, i_] := Module[{m = T["m"], r, idx, coef},
  r = ConstantArray[0, m];
  Do[If[t[[k + 1]] === 0, Continue[]];
    {idx, coef} = T["mul"][[k + 1, i + 1]];
    r[[idx + 1]] += t[[k + 1]] coef, {k, 0, m - 1}];
  Can /@ r];
(* TMul, TDiv, TNorm: the arithmetic of L on tuples for every m *)
TMul[T_, u_, v_] := Module[{m = T["m"], r, idx, coef, uu, vv},
  If[T["q"] === None, Return[{Can[u[[1]] v[[1]]], 0}]];
  If[m == 2, Return[Pmul[u, v, T["q"]]]];
  uu = TPad[T, u]; vv = TPad[T, v]; r = ConstantArray[0, m];
  Do[If[uu[[i + 1]] === 0 || vv[[k + 1]] === 0, Continue[]];
    {idx, coef} = T["mul"][[i + 1, k + 1]];
    r[[idx + 1]] += uu[[i + 1]] vv[[k + 1]] coef, {i, 0, m - 1}, {k, 0, m - 1}];
  Can /@ r];
(* TMatrix[T, v]: M[[j, k]] = coordinate j of v w_k, the multiplication matrix *)
TMatrix[T_, v_] := Transpose[Table[TimesW[T, TPad[T, v], k], {k, 0, T["m"] - 1}]];
TDiv[T_, u_, v_] := Module[{m = T["m"], uu, vv},
  If[T["q"] === None, Return[{Can[u[[1]]/v[[1]]], 0}]];
  If[m == 2, Return[Pdiv[u, v, T["q"]]]];
  uu = TPad[T, u]; vv = TPad[T, v];
  If[AllTrue[Rest[vv], # === 0 &], Return[Can /@ (uu/vv[[1]])]];
  Can /@ LinearSolve[TMatrix[T, vv], uu]];
TNorm[T_, u_] := Which[T["q"] === None, Can[u[[1]]], T["m"] == 2, Can[u[[1]]^2 - T["q"] u[[2]]^2],
  True, Can[Det[TMatrix[T, TPad[T, u]]]]];
(* FromY[T, expr, Y]: the coordinates of an expression rational in the
   generators and Y, Y^m = q (ToPair for m = 2; for m >= 3 numerator and
   denominator are reduced modulo Y^m - q, y^i = E_i w_i, and the quotient is
   taken in the basis) *)
FromY[T_, expr_, Y_] := Module[{m = T["m"], e, n, d, red, tup},
  If[T["q"] === None, Return[{Can[expr], 0}]];
  If[m == 2, Return[ToPair[expr, Y, T["q"]]]];
  e = Together[expr]; {n, d} = {Numerator[e], Denominator[e]};
  red[z_] := PolynomialRemainder[Expand[z], Y^m - T["q"], Y];
  tup[z_] := Table[Can[Coefficient[z, Y, i] T["E"][[i + 1]]], {i, 0, m - 1}];
  TDiv[T, tup[red[n]], tup[red[d]]]];
ToY[T_, u_, Y_] := Which[T["q"] === None, u[[1]], T["m"] == 2, u[[1]] + u[[2]] Y,
  True, Sum[TPad[T, u][[i + 1]] Y^i/T["E"][[i + 1]], {i, 0, T["m"] - 1}]];
BranchMult[T_, p_] := If[T["q"] === None, 0, Vp[T["q"], p, T["gens"]]];
(* RootOfUnity[m]: a primitive m-th root of unity in radicals (-1 for m = 2);
   MRoot[a, m]: the principal m-th root of a factored constant (Sqrt for
   m = 2), the real root for a negative rational and odd m *)
RootOfUnity[m_] := If[m == 2, -1, ComplexExpand[Exp[2 Pi I/m]]];
MRoot[a0_, m_] := Module[{a = Factor[a0]},
  If[m == 2, Return[PowerExpand[Sqrt[a]]]];
  If[MatchQ[a, _Integer | _Rational] && a < 0 && OddQ[m], -PowerExpand[(-a)^(1/m)], PowerExpand[a^(1/m)]]];
CompositionsOf[n_, 1] := {{n}};
CompositionsOf[n_, s_] := Join @@ Table[Prepend[#, first] & /@ CompositionsOf[n - first, s - 1], {first, 0, n}];

(* Dhat[T, c]
   The derivation applied to a scalar c of K (a rational function of the
   generators, no y): D c = Sum_i (d c / d t_i) D(t_i), a pair since the
   D(t_i) are pairs.  This is the chain rule over the tower; the result can
   have a y-component when some generator above the radical differentiates
   through y.                                                                *)
Dhat[T_, c_] := Module[{out = ConstantArray[0, T["n"]]},
  Do[out = Padd[out, Pscale[D[c, T["gens"][[i]]], T["derivs"][[i]]]], {i, Length[T["gens"]]}];
  out];

(* TowerD[T, u]  -- see the usage message.
   D(a + b y) = D a + (D b) y + b D y, assembled with Pmul so that the
   product (D b) y is reduced modulo y^2 = q.                                *)
TowerD[T_, u0_] := Module[{u = TPad[T, u0], out, h1, m = T["m"], t},
  out = Dhat[T, u[[1]]];
  If[T["q"] === None, Return[out]];
  If[m == 2,
    h1 = Dhat[T, u[[2]]];
    out = Padd[out, Pmul[h1, {0, 1}, T["q"]]];
    Return[Padd[out, Pscale[u[[2]], T["Dy"]]]]];
  (* m >= 3: D(a_i w_i) = (D a_i + a_i Lam_i) w_i, the product by the table *)
  Do[If[u[[i + 1]] === 0, Continue[]];
    t = Padd[Dhat[T, u[[i + 1]]], Pscale[u[[i + 1]], T["Lam"][[i + 1]]]];
    out = Padd[out, TimesW[T, t, i]], {i, 1, m - 1}];
  out];

(* ------------------------------------------------------------ valuations *)
(* Mult[poly, p, gens]
   Multiplicity of the irreducible polynomial p in the polynomial poly, by
   repeated exact division (PolynomialReduce with the single divisor p, whose
   remainder vanishes iff p divides).  Returns Infinity for poly = 0.       *)
Mult[poly_, p_, gens_] := Module[{m = 0, P = Expand[poly], qr},
  If[P === 0, Return[Infinity]];
  While[True,
    qr = PolynomialReduce[P, {p}, gens];
    If[qr[[2]] =!= 0, Return[m]];   (* leaves Mult (the While is its last statement either way) *)
    m++; P = qr[[1, 1]]]];

(* Vp[expr, p, gens]
   The p-adic valuation v_p on K = F(gens): multiplicity of p in the numerator
   minus multiplicity in the denominator of the cancelled expression;
   Infinity for 0.                                                           *)
Vp[expr_, p_, gens_] := Module[{e = Can[expr], n, d},
  If[e === 0, Return[Infinity]];
  {n, d} = {Numerator[e], Denominator[e]};
  Mult[n, p, gens] - Mult[d, p, gens]];

(* VP[u, p, T, branch]
   The valuation at the primes P of the working ring over p of the pair
   u = a + b y (Lemma 4.4 of the paper, m = 2, q squarefree):
     unramified (p does not divide q):  v_P(u) = min(v_p(a), v_p(b));
     branch     (p divides q):          v_P(u) = min(2 v_p(a), 2 v_p(b) + 1),
   since then v_P(p) = 2 and v_P(y) = 1, so a and b y have valuations of
   different parity and cannot cancel.  For m = 1 it is v_p(a).             *)
VP[u_, p_, T_, branch_] := Module[{g = T["gens"], m = T["m"], l0},
  If[T["q"] === None, Return[Vp[u[[1]], p, g]]];
  If[! branch, Return[Min[Vp[#, p, g] & /@ u]]];
  If[m == 2, Return[Min[2 Vp[u[[1]], p, g], 2 Vp[u[[2]], p, g] + 1]]];
  (* m >= 3, p | Q_l0 with gcd(m, l0) = 1: e_P = m, v_P(w_i) = i l0 mod m *)
  l0 = BranchMult[T, p];
  If[GCD[m, l0] =!= 1, Throw[{"failed", "partially ramified branch prime", p}, "PIM"]];
  Min[Table[m Vp[u[[i + 1]], p, g] + Mod[i l0, m], {i, 0, m - 1}]]];

(* Eta[T, p, branch]
   The order at P of the denominator divisor of the derivation:
   eta_P = max(0, -v_P(D t_i) over the generators, -v_P(D y)).  Together with
   the normality test this is Definition 4.3 in computable form; the pole
   order of D at a normal P is delta_P = 1 + eta_P.                          *)
Eta[T_, p_, branch_] := Module[{vals},
  vals = -VP[#, p, T, branch] & /@ T["derivs"];
  If[T["q"] =!= None, vals = Join[vals, -VP[#, p, T, branch] & /@ Rest[T["Dw"]]]];
  Max[Prepend[Select[vals, NumericQ[#] && # =!= -Infinity &], 0]]];

(* ClassifyPrime[T, p]  -- see the usage message.
   The uniformiser used in the normality test is pi = p at an unramified
   prime and pi = y at a branch prime (where v_P(y) = 1); P is normal iff
   v_P(D pi) = -eta_P, i.e. eta_P + v_P(D pi) = 0, and special iff the sum is
   >= 1 (D pi vanishes to higher order than the denominator divisor allows). *)
$ClassifyMemo = <||>;   (* the prime loop and the tower-specials scan ask twice *)
ClassifyPrime[T_, p_] := With[{lrkey = Hash[{T, p}]},
  If[KeyExistsQ[$ClassifyMemo, lrkey], $ClassifyMemo[lrkey],
     $ClassifyMemo[lrkey] = ClassifyPrime0[T, p]]];
ClassifyPrime0[T_, p_] := Module[{branch, eta, pi, special},
  branch = T["q"] =!= None && Vp[T["q"], p, T["gens"]] > 0;
  eta = Eta[T, p, branch];
  pi = If[branch, TUnit[T, If[T["m"] == 2, 1, PowerMod[BranchMult[T, p], -1, T["m"]]]], TScalar[T, p]];   (* uniformiser: w_{i*} (y for m = 2) or p *)
  special = eta + VP[TowerD[T, pi], p, T, branch] >= 1;
  {branch, eta, 1 + eta, special}];

(* ------------------------------------------------------------ residues *)
(* places over p: {g, rho, yval} with yval = None for m = 1 *)
(* PointsOver[T, p]
   The places of the curve over the prime p, for the residue computation.
   Looks for a generator g in which p is a polynomial of degree <= 4 with
   coefficients free of g (primes of higher degree go through the residue
   field: ResidueClasses), solves p = 0 for g (Solve may return Root objects), and
   for each root rho returns the two sheets {g, rho, +r} and {g, rho, -r}
   with r = Sqrt[q(rho)] simplified by PowerExpand (the sign convention of
   SymPy's positive symbols).  For m = 1 the third entry is None.  Returns
   None if p has no such generator direction.                               *)
(* RadFactor[e]: every radical of a non-numeric radicand rewritten with the radicand
   factored, so a root over Q(params) comes out in the form the residues take:
   Solve gives 1/2 (-2 s - Sqrt[4 (1 + b) + 4 s^2]), which is -s - Sqrt[1 + b + s^2],
   and a logand w - rho with the unfactored radical never cancels against a residue
   1/Sqrt[1 + b + s^2] in the residual.  Numeric radicals and Root objects are left
   alone (RootReduce handles those). *)
RadFactor[e_] := If[FreeQ[e, Power[r_, _Rational] /; ! NumericQ[r]], e,
  Expand[e /. Power[r_, k_Rational] /; ! NumericQ[r] && ! FreeQ[r, Plus] :> Power[Factor[r], k]]];

(* OwnKey[b, back, k]: the key of the radical b^(1/k) in BuildTower's own-radical
   table -- the radicand written in the original variables (the plain back rules
   applied), so it does not depend on when in the build it was recorded. *)
OwnKey[b_, back_, k_] := {Expand[Together[b //. back]], k};

(* ParamRad[e]: a constant over Q(params) with every radical in the convention
   MRoot already uses for the y-values (PowerExpand on the factored radicand:
   Sqrt[-2 a b] -> I Sqrt[2] Sqrt[a] Sqrt[b], Sqrt[-b/a] -> I Sqrt[b]/Sqrt[a]).
   Constants that come out of separate Solve calls -- a place x = Sqrt[-b/a], a
   norm coefficient Sqrt[-2 a b], a y-value Sqrt[2] b -- then live in one field
   Q(params)(Sqrt[a], Sqrt[b], ...): a relation between them (here
   Sqrt[-2 a b] Sqrt[-b/a] = -Sqrt[2] b) is an identity there, where between the
   principal radicals it held only in part of parameter space and no zero test
   could decide it.  An answer written in these generators satisfies every
   relation they do, so it is an antiderivative for all parameter values, and the
   PossibleZeroQ gate checks it.  For constants only: e must be free of the tower
   generators (PowerExpand would split a radical of x).                      *)
ParamRad[e_] := If[FreeQ[e, Power[r_, _Rational] /; ! NumericQ[r]], e,
  Together[e /. Power[r_, k_Rational] /; ! NumericQ[r] :> PowerExpand[Power[Factor[r], k]]]];

PointsOver[T_, p_] := Module[{gens = T["gens"], g, cl, roots, qbar, r, pts},
 Catch[
  Do[g = gens[[i]];
    If[PolynomialQ[p, g] && 1 <= Exponent[p, g] <= 4 &&
       FreeQ[CoefficientList[p, g], g] &&
       (Exponent[p, g] <= 2 || FreeQ[CoefficientList[p, g], Alternatives @@ gens]),
      (* degree 3-4: only with constant coefficients (roots in radicals); a
         cubic/quartic prime with generator-dependent coefficients goes through
         the residue field instead (ResidueClasses), as in parallel_mixed.py.
         Over Q(params) a cubic or quartic whose roots come out as nested radicals
         (Sqrt[-3 b - Sqrt[32 b^2]/2], with Sqrt[b^2] not b for every b) goes there too:
         those never cancel in the residual; a binomial g^4 + b keeps its roots (-b)^(1/4) *)
      roots = RadFactor /@ (g /. Solve[p == 0, g]);
      roots = If[FreeQ[#, Alternatives @@ gens], ParamRad[#], #] & /@ roots;
      If[Exponent[p, g] >= 3 && TransConsts[{p}, gens] =!= {} &&
         ! FreeQ[roots, Power[u_, _Rational] /; ! NumericQ[u] && ! FreeQ[u, Power[_, _Rational]]],
        Throw[None, "pts"]];
      pts = {};
      Do[If[T["q"] === None, AppendTo[pts, {g, rho, None}],
          qbar = Can[T["q"] /. g -> rho];
          r = MRoot[qbar, T["m"]];
          If[NumericQ[r], r = RootReduce[r]];
          If[T["m"] == 2,
            AppendTo[pts, {g, rho, r}]; AppendTo[pts, {g, rho, -r}],
            Do[AppendTo[pts, {g, rho, If[k == 0, r, RRad[RootOfUnity[T["m"]]^k r]]}], {k, 0, T["m"] - 1}]]],
        {rho, roots}];
      Throw[pts, "pts"]],
    {i, Length[gens]}];
  None, "pts"]];

(* ReduceAt[expr, pt, Y]
   Evaluates an expression in the generators and the symbol Y (standing for
   y) at the place pt = {g, rho, yval}: substitutes Y -> yval, cancels, then
   substitutes g -> rho and simplifies.  The result is an element of the
   residue field kappa(P), expressed in the remaining generators.           *)
ReduceAt[expr_, pt_, Y_] := Module[{g, rho, yv, e},
  {g, rho, yv} = pt; e = expr;
  If[yv =!= None, e = e /. Y -> yv];
  Simplify[Can[e] /. g -> rho]];

(* ResFmt[v]
   Presentation of a residue: Simplify, and RootReduce when the value is a
   pure algebraic number (RootReduce is not applied to expressions containing
   the generators).                                                          *)
ResFmt[v_] := With[{s = Simplify[v]}, If[NumericQ[s], RootReduce[s], s]];

(* exact decision of tau \[Element] Fbar inside kappa(P): canonical form a + b Sqrt[A] *)
(* CertifyNonconstant[tau, gens]  -- see the usage message.
   Implementation: collect the powers with generator-dependent bases; refuse
   (Undecided) any exponent other than an integer or a half-integer, or more
   than one distinct square-root base A.  With no algebraic function the test
   is on the numerator and denominator of Can[tau].  With one, substitute
   Sqrt[A] -> S, reduce numerator and denominator modulo S^2 - A, multiply by
   the conjugate of the denominator so that D0 is free of S, and read off
   a + b S.  If A is itself a perfect square in F(gens) the expression was
   rational after all and the test recurses on (a + b r)/D0.               *)
pmtDependsModP::usage = "pmtDependsModP[tau, o, p, g] is True when the residue tau, an element of the residue field K[g]/(p) written with the other generators, really depends on the generator o: when p is free of o, the numerator of D[tau, o], reduced modulo p in g, is not 0 (a syntactic occurrence of o is not evidence); when p involves o, the syntactic reading. With algebraic-number coefficients the reduction is followed by RootReduce of its coefficients.";
pmtDependsModP[tau_, o_, p_, g_] := Module[{rts, syms, back, d, n},
  (* the partial derivative in o is the derivative of the residue only when the
     prime p does not involve o (else g moves with o along p): then the
     previous, syntactic reading is kept *)
  If[! FreeQ[p, o], Return[! FreeQ[tau, o]]];
  rts = DeleteDuplicates[Cases[{tau}, _Root | _AlgebraicNumber, Infinity]];
  syms = Table[Unique["ParallelMixed`Private`pmtR"], {Length[rts]}];
  back = Thread[syms -> rts];
  d = Together[D[tau /. Thread[rts -> syms], o]];
  If[d === 0, Return[False]];
  n = Expand[PolynomialRemainder[Expand[Numerator[d]], p, g]];
  If[n === 0, Return[False]];
  If[rts =!= {}, Return[! pmtAlgebraicZeroQ[n /. back, Complement[Variables[n], syms]]]];
  True];

pmtAlgebraicZeroQ::usage = "pmtAlgebraicZeroQ[p, gens] is True when the polynomial p in the symbols gens, with algebraic-number coefficients (Root objects, radicals), is identically zero: every coefficient RootReduces to 0.";
pmtAlgebraicZeroQ[p_, gens_] := Module[{rts, syms, back, pe, vars},
  (* Together does not combine fractions that carry Root objects: give each
     algebraic number a symbol, normalise as a rational function, and
     RootReduce the coefficients of the numerator *)
  rts = DeleteDuplicates[Cases[{p}, _Root | _AlgebraicNumber, Infinity]];
  syms = Table[Unique["ParallelMixed`Private`pmtR"], {Length[rts]}];
  back = Thread[syms -> rts];
  pe = Expand[Numerator[Together[p /. Thread[rts -> syms]]]];
  vars = Select[gens, ! FreeQ[pe, #] &];
  If[vars === {}, Return[RootReduce[pe /. back] === 0]];
  AllTrue[Flatten[{CoefficientList[pe, vars]}], RootReduce[# /. back] === 0 &]];

pmtDerivNumeratorZeroQ::usage = "pmtDerivNumeratorZeroQ[e, g, gens] is True when D[e, g] is identically 0, e a rational function of the symbols gens with algebraic-number coefficients (Root objects named by symbols first: Together does not combine their fractions).";
pmtDerivNumeratorZeroQ[e_, g_, gens_] := Module[{rts, syms, e2, n},
  rts = DeleteDuplicates[Cases[{e}, _Root | _AlgebraicNumber, Infinity]];
  syms = Table[Unique["ParallelMixed`Private`pmtR"], {Length[rts]}];
  e2 = e /. Thread[rts -> syms];
  n = Numerator[Together[D[e2, g]]];
  pmtAlgebraicZeroQ[n /. Thread[syms -> rts], gens]];

CertifyNonconstant[tau0_, gens_] := Module[{tau, G, pows, algs, A, S, e, n, d, red, nn, dd, dbar, NN, D0, a, b, r, isSq},
  G = Alternatives @@ gens;
  tau = Together[tau0];
  If[FreeQ[tau, G], Return[False]];
  pows = Cases[{tau}, Power[base_, ex_] /; ! FreeQ[base, G], Infinity];
  If[AnyTrue[pows, ! (IntegerQ[#[[2]]] || Denominator[#[[2]]] == 2) &], Return[Undecided]];
  algs = DeleteDuplicates[Cases[pows, Power[base_, ex_] /; Denominator[ex] == 2 :> base]];
  If[algs === {},
    e = Can[tau];
    (* algebraic-number coefficients (residues at Root-valued roots): a
       syntactic generator is not evidence -- (L - L r + L r^3) is 0 when
       r^3 = r - 1.  Constant iff every partial derivative in the generators
       vanishes, decided exactly by RootReduce of its numerator's coefficients
       (adversarial review 2026-11-14: Int (3x^2-1)/(x^3-x+1) + Log[x] was
       certified not elementary). *)
    If[! FreeQ[e, Root | AlgebraicNumber | RootSum],
      Return[AnyTrue[gens, ! pmtDerivNumeratorZeroQ[e, #, gens] &]]];
    Return[! FreeQ[Numerator[e], G] || ! FreeQ[Denominator[e], G]]];
  If[Length[algs] =!= 1, Return[Undecided]];
  A = First[algs]; S = Unique["S"];
  e = tau /. Sqrt[A] -> S /. Power[A, -1/2] -> 1/S;
  e = Together[e]; {n, d} = {Numerator[e], Denominator[e]};
  red[z_] := PolynomialRemainder[Expand[z], S^2 - A, S];
  {nn, dd} = {red[n], red[d]};
  dbar = dd /. S -> -S;
  NN = red[Expand[nn dbar]]; D0 = red[Expand[dd dbar]];
  If[! FreeQ[D0, S], Return[Undecided]];
  a = NN /. S -> 0; b = Coefficient[Expand[NN], S, 1];
  r = PowerExpand[Sqrt[Factor[A]]];
  isSq = FreeQ[r, Power[base_, ex_] /; Denominator[ex] == 2 && ! FreeQ[base, G]];
  If[isSq, Return[CertifyNonconstant[Cancel[(a + b r)/D0], gens]]];
  (* the coefficient of the square root must be decided zero exactly when it
     carries algebraic numbers (RootReduce), not syntactically *)
  If[If[FreeQ[b, Root | AlgebraicNumber | RootSum], Can[b/D0] =!= 0,
        ! pmtAlgebraicZeroQ[b, Join[gens, Variables[b /. (_Root | _AlgebraicNumber) -> 0]]]], Return[True]];
  CertifyNonconstant[Cancel[a/D0], gens]];

(* ------------------------------------------------------------ the algorithm *)


(* ============================================================ stage 2 ===== *)

(* IsZero[v]
   Exact zero test.  For algebraic constants RootReduce canonicalises
   (Sqrt[-I] - (1 - I)/Sqrt[2] -> 0, which Simplify alone misses); for
   expressions with free symbols Simplify is used.                           *)
IsZero[v_] := With[{w = Together[v]}, If[NumericQ[w], RootReduce[w] === 0, Simplify[w] === 0]];

(* RR[e]
   RootReduce for algebraic numbers, Together otherwise: the canonical form
   used for the coordinates in the group law and the Miller loop.          *)
RR[e_] := If[NumericQ[e], RootReduce[e], Together[e]];
(* RRad[e]: an algebraic number in radicals when it has them (ToRadicals,
   then ComplexExpand so that (-1)^(1/4) becomes (1 + I)/Sqrt[2]); Root
   objects of degree > 4 are kept as RootReduce leaves them.  Used for the
   residue classes and their logands, whose Root-object forms make the
   later Cancel/Together over the extension field intractable.            *)
RRad[e_] := If[NumericQ[e], With[{r = Quiet[ComplexExpand[ToRadicals[RootReduce[e]]]]}, If[FreeQ[r, Root], r, RootReduce[e]]], Together[e]];

(* NormSearchAll[q, p, g, kmax, dbmax]
   Every u = a + b y with a^2 - q b^2 = c p^k of small degree, b monic of
   degree db <= dbmax, 1 <= k <= kmax (Algorithm 3(c)).  Returns a list of
   {a, b, c, k}.  Different solutions vanish on different subsets of the
   places over p, so the realisation tries them all.                        *)
NormSearchAll[q_, p_, g_, kmax_: 2, dbmax_: 2] :=
  Join @@ Flatten[Table[NormSearchShape[q, p, g, k, db], {k, 1, kmax}, {db, 0, dbmax}], 1];

(* NormSearchShape[q, p, g, k, db]: the solutions of one shape, so a caller that
   needs only the first working one (RealisePoints) can stop there: over Q(params)
   the shape k = 2, db = 2 of (a x^2 - b)/((a x^2 + b) Sqrt[a^2 x^4 + b^2]) costs
   Solve 62 s and is never reached once k = 2, db = 0 realises the residues. *)
NormSearchShape[q_, p_, g_, k_, db_] := Module[{dq, dp, out = {}, da, ac, bc, c, a, b, eq, sols},
  dq = Exponent[q, g]; dp = Exponent[p, g];
  da = Quotient[Max[dq + 2 db, k dp] + 1, 2];
  ac = Table[na[i], {i, 0, da}]; bc = Table[nb[i], {i, 0, db - 1}]; c = nc;
  a = ac . g^Range[0, da];
  b = If[db == 0, 1, bc . g^Range[0, db - 1] + g^db];
  eq = Expand[a^2 - q b^2 - c p^k];
  sols = Quiet[Solve[Thread[CoefficientList[eq, g] == 0], Join[ac, bc, {c}]]];
  If[! ListQ[sols], sols = {}];                  (* Solve declined: no solutions known *)
  Do[With[{aa = Collect[Expand[a /. s], g, RR @* ParamRad], bb = Collect[Expand[b /. s], g, RR @* ParamRad], cc = RR[ParamRad[c /. s]]},
      (* coefficients RootReduced: nested radicals from Solve would otherwise
         defeat the extension-field arithmetic of the linear system.  Over
         Q(params) the norm constant c is a function of the parameters: it
         only has to be free of the unknowns (and of g). *)
      If[cc =!= 0 && FreeQ[{aa, bb, cc}, Alternatives @@ Join[ac, bc, {c}]] && FreeQ[cc, g],
        AppendTo[out, {aa, bb, cc, k}]]],
    {s, sols}];
  out];

(* SheetSign[T, pt]
   For a place pt = {g, rho, yv} with constant coordinates, the sign eps
   with yv = eps Sqrt[q(rho)], decided exactly; None if neither sign matches.*)
SheetSign[T_, pt_] := Module[{g, rho, yv, r},
  {g, rho, yv} = pt; r = Sqrt[T["q"] /. g -> rho];
  Which[IsZero[yv - r], 1, IsZero[yv + r], -1, True, None]];

(* VanishOrderNorm[a, b, q, g, rho, yv]
   ord_P(a + b y) at the UNRAMIFIED place P = (rho, yv) of y^2 = q, by exact
   polynomial arithmetic.  The uniformiser at an unramified place is g - rho
   with e_P = 1, so for any h in K(g), ord_P(h) is the multiplicity of rho in
   h; applied to the norm,

       ord_P(u) + ord_P(ubar)  =  ord_P(N(u))  =  mult_rho(a^2 - q b^2).

   The conjugate ubar = a - b y vanishes at P only when a(rho) = b(rho) = 0
   (q(rho) != 0 makes yv != 0, so b(rho) yv = 0 forces b(rho) = 0), and then
   g - rho divides both: divide it out, count one, and repeat.  Once ubar(P)
   != 0 the norm's multiplicity IS ord_P(u).
   Capped at 8 like the series loop it replaces, and returning that cap for a
   vanishing norm (u = 0, or q a square in K(g) -- a degenerate tower).      *)
VanishOrderNorm[a0_, b0_, q_, g_, rho_, yv_] := Module[{a = a0, b = b0, k = 0, NN},
  While[k < 8 && IsZero[a /. g -> rho] && IsZero[b /. g -> rho],
    a = PolynomialQuotient[a, g - rho, g]; b = PolynomialQuotient[b, g - rho, g]; k++];
  If[k >= 8, Return[8]];
  If[! IsZero[(a /. g -> rho) + (b /. g -> rho) yv], Return[k]];   (* u(P) != 0 *)
  NN = Expand[a^2 - q b^2];
  While[k < 8 && ! PolyZeroQ[NN, g] && IsZero[NN /. g -> rho],
    NN = PolynomialQuotient[NN, g - rho, g]; k++];
  If[PolyZeroQ[NN, g], 8, k]];

(* VanishOrder[T, u, pt, Y]
   Order of vanishing of the pair u = a + b y at a place with constant
   coordinates (1 if the place has non-constant coordinates).
   At an unramified place of a quadratic tower this is VanishOrderNorm, exact
   polynomial arithmetic.  The series route below -- SeriesCoefficient of
   u(rho + e, eps Sqrt[q(rho + e)]), a square root of a polynomial with
   algebraic constants -- is what the routine always did and cost 3.3 s of
   Charlwood A28's 3.4 s; it is kept for the cases the norm argument does not
   cover: a ramified place (q(rho) = 0, where the uniformiser is not g - rho),
   m != 2, and a pair that is not polynomial in g.                          *)
VanishOrder[T_, u_, pt_, Y_] := Module[{g, rho, yv, eps, e, ub, k = 0, q = T["q"], qrho},
  {g, rho, yv} = pt;
  If[! FreeQ[rho, Alternatives @@ T["gens"]] || ! FreeQ[q, Alternatives @@ DeleteCases[T["gens"], g]], Return[1]];
  (* the norm route reads the place off yv itself and needs no sheet sign: over
     Q(params) yv is in MRoot's convention (Sqrt[2] b at q(rho) = 2 b^2), which
     the principal Sqrt[2 b^2] matches with neither sign *)
  If[T["m"] == 2 && PolynomialQ[q, g] && PolynomialQ[u[[1]], g] && PolynomialQ[u[[2]], g],
    qrho = Can[q /. g -> rho];
    If[! IsZero[qrho], Return[VanishOrderNorm[u[[1]], u[[2]], q, g, rho, yv]]]];
  eps = SheetSign[T, pt];
  If[eps === None, Return[1]];
  ub = (u[[1]] + u[[2]] eps Sqrt[q /. g -> rho + e]) /. g -> rho + e;
  While[k < 8 && IsZero[SeriesCoefficient[ub, {e, 0, k}]], k++];
  k];

(* DeepResidues[T, f, p, pts, Y]
   Laurent residues at a delta = 1 normal prime with a pole of order >= 2
   (Proposition 7.6 in the case where D acts trivially on the coefficient
   field: n = 1, D = d/dx).  The coefficient of e^-1 of f(rho + e, eps
   Sqrt[q(rho + e)]) at each place.                                         *)
DeepResidues[T_, f_, p_, pts_, Y_] := Module[{g = T["gens"][[1]], e, out = {}, eps, floc, m = T["m"], r, yser},
  Do[If[m == 2,
      eps = SheetSign[T, pt];
      (* a sheet value over Q(params) (yv = 2 a where Sqrt[q(rho)] = 2 Sqrt[a^2]) is not
         +-Sqrt[q(rho)] for every a, but y = yv Sqrt[q(g)/q(rho)] is the branch through
         yv at an unramified place (q(rho) != 0), analytic in g - rho *)
      floc = If[eps === None,
        If[IsZero[T["q"] /. g -> pt[[2]]], AppendTo[out, Undecided]; Continue[]];
        (f[[1]] + f[[2]] pt[[3]] Sqrt[Together[(T["q"] /. g -> pt[[2]] + e)/(T["q"] /. g -> pt[[2]])]]) /. g -> pt[[2]] + e,
        (f[[1]] + f[[2]] eps Sqrt[T["q"] /. g -> pt[[2]] + e]) /. g -> pt[[2]] + e],
      (* m >= 3: the sheet y = eps q(rho)^(1/m), eps a root of unity *)
      r = MRoot[T["q"] /. g -> pt[[2]], m];
      eps = RRad[pt[[3]]/r];
      yser = eps (T["q"] /. g -> pt[[2]] + e)^(1/m);
      floc = Sum[(f[[i + 1]] /. g -> pt[[2]] + e) yser^i/(T["E"][[i + 1]] /. g -> pt[[2]] + e), {i, 0, T["n"] - 1}]];
    AppendTo[out, ResFmt[SeriesCoefficient[floc, {e, 0, -1}]]],
    {pt, pts}];
  out];

(* EllOps[q, g]
   Chord-and-tangent group law on y^2 = q(g), deg q = 3, after normalising
   to the monic model X = c3 g, Ytil = c3 y: Ytil^2 = X^3 + c2 X^2 + c1 c3 X
   + c0 c3^2.  Returns {toM, add, c}: toM maps a point (g, y) to the model,
   add is the group law with the identity represented by None, and c the
   coefficients {c3, c2, c1, c0} of q.                                       *)
EllOps[q_, g_] := Module[{c, c3, toM, add},
  c = PadLeft[Reverse[CoefficientList[q, g]], 4];       (* {c3, c2, c1, c0} *)
  c3 = c[[1]];
  toM = Function[P, {RR[c3 P[[1]]], RR[c3 P[[2]]]}];
  (* no Return here: inside a pure Function it would survive unevaluated
     as Return[...] instead of returning, so the identity None must be
     produced by the If/Which structure itself *)
  add = Function[{P, Q}, Which[
    P === None, Q,
    Q === None, P,
    True, Module[{x1, y1, x2, y2, lam, x3},
      {x1, y1} = P; {x2, y2} = Q;
      If[IsZero[x1 - x2] && IsZero[y1 + y2], None,
        lam = If[IsZero[x1 - x2],
          RR[(3 x1^2 + 2 c[[2]] x1 + c[[3]] c3)/(2 y1)],
          RR[(y2 - y1)/(x2 - x1)]];
        x3 = RR[lam^2 - c[[2]] - x1 - x2];
        {x3, RR[lam (x1 - x3) - y1]}]]]];
  {toM, add, c}];

(* DivisionPolyOrder[A, B, X0, Y0, Nmax]
   Order of the point (X0, Y0) on Ytil^2 = X^3 + A X + B if it is <= Nmax,
   else None: the division polynomials psi_n are built by the standard
   recursion with Ytil^2 reduced, and n P = O iff psi_n(P) = 0.            *)
DivisionPolyOrder[A_, B_, X0_, Y0_, Nmax_: 24] := Module[{X, yv, psi, red, get, n, yZero = None, atP},
  red[e_] := PolynomialRemainder[Expand[e], yv^2 - (X^3 + A X + B), yv];
  psi[0] = 0; psi[1] = 1; psi[2] = 2 yv;
  psi[3] = 3 X^4 + 6 A X^2 + 12 B X - A^2;
  psi[4] = 4 yv (X^6 + 5 A X^4 + 20 B X^3 - 5 A^2 X^2 - 4 A B X - 8 B^2 - A^3);
  get[m_] := get[m] = With[{h = Quotient[m, 2]},
    If[OddQ[m],
      red[get[h + 2] get[h]^3 - get[h - 1] get[h + 1]^3],
      red[Cancel[get[h] (get[h + 2] get[h - 1]^2 - get[h - 2] get[h + 1]^2)/(2 yv)]]]];
  Do[get[k] = psi[k], {k, 0, 4}];
  (* atP[p]: decide p(X0, Y0) == 0 exactly, keeping Y0 OUT of the test wherever
     the shape allows.  `red` leaves every psi_n in the form a(X) + b(X) yv, and
     the classical parity makes one half vanish outright: psi_n is a polynomial
     in X alone for odd n, and carries yv as a factor for even n.  Substituting
     both coordinates at once therefore hands IsZero a product that mixes X0's
     field with Y0's SEPARATE representation, and that is what made this the
     single most expensive step in Part II.  On corpus #109 the place is
     X0 = (3 + Sqrt[5])/2 with Y0 = Root[u^4 - 15 u^2 - 5, 2]: deciding
     "a large element of Q(Sqrt[5]) times that Root object is zero" falls through
     to the numeric test, which escalates Root::conv to thousands of bits.
     Measured per n, the EVEN n (which carry Y0) cost 0.003, 0.005, 0.017, 0.061,
     0.105, 0.178, 0.249 s and then do not finish at all, while the ODD n -- the
     same polynomial degrees, up to 264 in X, but no Y0 -- stay under 0.035 s
     throughout.  Building the psi_n is not the cost: the identical scan to
     n = 24 at a rational point is 0.16 s.

     A product is zero iff a factor is, so the even case is exactly
     IsZero[b(X0)] -- no Y0, no mixing.  The genuinely mixed case (neither half
     structurally zero, which these psi_n never produce, but which the function
     must still answer correctly) goes through the conjugate
     a^2 - b^2 (X0^3 + A X0 + B) = (a + b Y0)(a - b Y0), computable without Y0:
     a NONZERO value disproves a + b Y0 == 0 outright, and only a zero one needs
     the direct test, which then settles which of the two conjugates vanished. *)
  atP = Function[p, Module[{a = p /. yv -> 0, b = Coefficient[p, yv, 1]},
    Which[
      b === 0, IsZero[a /. X -> X0],
      a === 0, If[yZero === None, yZero = IsZero[Y0]]; yZero || IsZero[b /. X -> X0],
      True,    IsZero[Expand[a^2 - b^2 (X^3 + A X + B)] /. X -> X0] &&
               IsZero[(a /. X -> X0) + (b /. X -> X0) Y0]]]];
  n = SelectFirst[Range[2, Nmax], atP[get[#]] &, None];
  n];

(* TorsionOrder[q, g, P, add, c, bound]
   The order m <= bound of the point P (model coordinates of EllOps): by
   the division polynomials when the model is depressed, otherwise by
   repeated addition; None if no order <= bound.                            *)
TorsionOrder[q_, g_, P_, add_, c_, bound_] := Module[{m = None, kP},
  (* The division polynomials DECIDE, they do not merely suggest: for P =!= O
     and 2 <= n <= bound, n P = O iff psi_n(P) = 0.  So a complete scan that
     finds nothing PROVES the order exceeds `bound`, and the repeated-addition
     loop below cannot find one either -- it was being run anyway, on exactly
     the points where it is ruinous.  Measured on corpus #109's place
     ((3+Sqrt[5])/2, Root[u^4-15u^2-5, 2]), the chord-and-tangent steps cost
     0.005, 0.019 and 11.2 s and then do not finish at all: RR is RootReduce,
     which has to re-minimise a coordinate whose degree climbs with every
     addition, so the point representation grows 168 -> 1022 -> 4512 leaves.
     The loop is the fallback for the model this branch does not cover, i.e. an
     undepressed one (c2 =!= 0), where psi_n as written below does not apply. *)
  If[c[[2]] === 0,
    m = DivisionPolyOrder[c[[3]] c[[1]], c[[4]] c[[1]]^2, P[[1]], P[[2]], bound],
    kP = P; Do[kP = add[kP, P]; If[kP === None, m = k; Break[]], {k, 2, bound}]];
  m];

(* EllSum[q, g, Y, terms, add, c]
   The sum S of the points of terms = {{P, n}, ...}, n an integer, in the
   group law of EllOps, and the function h with div(h) = sum n (P - oo) -
   (S - oo): for S + P = R the line through S and P over the vertical
   through R has divisor S + P - R - oo, and -P = (x_P, -y_P) with
   div(x - x_P) = P + (-P) - 2 oo.  Accumulated in K[Y, g] modulo Y^2 - q;
   returns {S, {h0, h1}} with h = h0 + h1 y.  With terms = {{P, m}}, m the
   order of P, h is the Miller function with divisor m P - m oo.           *)
EllSum[q_, g_, Y_, terms_, add_, c_] := Module[{c3 = c[[1]], X0, S = None, num = 1, den = 1, P, n, x1, y1, lam, h0, h1},
  X0 = c3 g;
  Do[{P, n} = term;
    If[n < 0, P = {P[[1]], -P[[2]]}; n = -n; den *= (X0 - P[[1]])^n];
    Do[If[S === None, S = P; Continue[]];
      {x1, y1} = S;
      If[IsZero[x1 - P[[1]]] && IsZero[y1 + P[[2]]], num *= (X0 - x1); S = None; Continue[]];   (* S = -P: the vertical line *)
      lam = If[IsZero[x1 - P[[1]]], RR[(3 x1^2 + 2 c[[2]] x1 + c[[3]] c3)/(2 y1)], RR[(P[[2]] - y1)/(P[[1]] - x1)]];
      num = PolynomialRemainder[Expand[num (c3 Y - y1 - lam (X0 - x1))], Y^2 - q, Y];
      S = add[S, P];
      den *= (X0 - S[[1]]),
      {n}],
    {term, terms}];
  h0 = Can[(num + (num /. Y -> -Y))/2/den];
  h1 = Can[(num - (num /. Y -> -Y))/(2 Y)/den];
  {S, Collect[Numerator[#], g, RR]/Collect[Denominator[#], g, RR] & /@ {h0, h1}}];

(* TorsionOrderAndMiller[q, g, pt, Y, bound]
   On y^2 = q(g), deg q = 3: the order m of [P - oo] for the place
   pt = {g, rho, y0} with constant coordinates and the Miller function h
   with div(h) = m P - m oo, as a pair; None if no order <= bound is found.
   Used to generate S'-units over a special prime.                          *)
TorsionOrderAndMiller[q_, g_, pt_, Y_, bound_: 24] := Module[{toM, add, c, P, m},
  {toM, add, c} = EllOps[q, g];
  P = toM[{pt[[2]], pt[[3]]}];
  m = TorsionOrder[q, g, P, add, c, bound];
  If[m === None, None, {m, EllSum[q, g, Y, {{P, m}}, add, c][[2]]}]];

(* QCoords[consts]
   The coordinates over Q of algebraic constants in one common number
   field (ToNumberField), padded to a common length; a rational constant
   is its own coordinate.                                                   *)
QCoords[consts_List] := PadRows[If[Head[#] === AlgebraicNumber, #[[2]], {#}] & /@ ToNumberField[consts]];

(* PadRows[rows]: the rows padded with zeros to a common length. The one-argument
   PadRight now rectangularises a ragged list correctly (was A4, v0.170), so this
   delegates to it. *)
PadRows[rows_List] := PadRight[rows];

(* QBasisDivisors[taus]
   The residues taus (algebraic constants) over a Q-basis of their Q-span
   (Algorithm 3(d)): {{beta_j, ns_j}, ...} with ns_j integer vectors and
   tau_i = sum_j ns_j[[i]] beta_j, so that the divisor sum_i tau_i P_i is
   sum_j beta_j D_j with D_j = sum_i ns_j[[i]] P_i; beta_j is the residue at
   the j-th pivot divided by the common denominator of its row.  None if a
   coordinate is not rational.                                              *)
QBasisDivisors[taus_List] := Module[{A, Rr, piv, N0},
  A = Transpose[QCoords[taus]];                            (* column i: the residue tau_i *)
  If[! MatrixQ[A, MatchQ[#, _Integer | _Rational] &], Return[None]];
  Rr = DeleteCases[RowReduce[A], {0 ..}];                  (* A[[All, i]] = sum_j Rr[[j, i]] A[[All, piv[[j]]]] *)
  piv = FirstPosition[#, z_ /; z != 0][[1]] & /@ Rr;
  Table[N0 = LCM @@ Denominator[Rr[[j]]]; {taus[[piv[[j]]]]/N0, N0 Rr[[j]]}, {j, Length[piv]}]];

(* TorsionRealise[T, pending, Y, bound, verbose]
   Algorithm 3(d): the residue divisor of the pending primes {{p, pts,
   taus}, ...} on an elliptic curve with one place at infinity (deg q = 3,
   constant coordinates).  A place whose class [P - oo] is torsion of
   order mu is realised on its own by its Miller function; the residues of
   the remaining places are decomposed over a Q-basis (beta_j) of their
   Q-span, tau_P = sum_j n_Pj beta_j with n_Pj integers, so that the
   divisor is sum_j beta_j D_j with D_j = sum_P n_Pj (P - oo) of degree 0,
   and each D_j is realised by the group law: S_j = sum_P n_Pj P, mu_j the
   order of S_j (1 when S_j = oo), and EllSum on mu_j D_j gives u_j with
   div(u_j) = mu_j D_j, recorded with coefficient beta_j/mu_j.  Returns a
   list of {coefficient, pair} or None (a class of order > bound, no cubic
   model, or a place with non-constant coordinates).                        *)
TorsionRealise[T_, pending_, Y_, bound_: 24, verbose_: False] := Catch[Module[
  {gens = T["gens"], g, q = T["q"], places, toM, add, c, realise, out = {}, rest = {}, P, got, qb, ns, terms, beta},
  g = pending[[1, 2, 1, 1]];
  (* genus >= 2 with one place at infinity: the reduced divisors of Cantor *)
  (* under a CPU budget: the arithmetic over the field of places with Root
     coordinates (a quartic field: 7 s on D[Log[1 + x^2 + Sqrt[x^5 + x + 1]], x])
     grows with the degree; past the budget the step declines as before *)
  If[OddQ[Exponent[q, g]] && Exponent[q, g] >= 5,
    Throw[Quiet[Internal`CPUTimeConstrained[HypTorsionRealise[T, pending, Y, Min[bound, 12], verbose], pmtHypTorsionBudget, None]], "tors"]];
  If[Exponent[q, g] =!= 3 || ! FreeQ[q, Alternatives @@ DeleteCases[gens, g]] || AnyTrue[pending, #[[2, 1, 1]] =!= g &], Throw[None, "tors"]];
  places = Cases[Flatten[Thread[{#[[2]], #[[3]]}] & /@ pending, 1], {_, tau_} /; tau =!= 0];
  If[! FreeQ[{#[[1, 2]], #[[1, 3]], #[[2]]} & /@ places, Alternatives @@ gens], Throw[None, "tors"]];
  {toM, add, c} = EllOps[q, g];
  (* {mu, u} with div(u) = mu * sum n (P - oo) for terms = {{P, n}, ...}, or None *)
  realise[terms0_] := Module[{S = None, mu},
    Do[Do[S = add[S, If[tm[[2]] > 0, tm[[1]], {tm[[1, 1]], -tm[[1, 2]]}]], {Abs[tm[[2]]]}], {tm, terms0}];
    mu = If[S === None, 1, TorsionOrder[q, g, S, add, c, bound]];
    If[mu === None, None, {mu, EllSum[q, g, Y, {#[[1]], mu #[[2]]} & /@ terms0, add, c][[2]]}]];
  Do[P = toM[{pl[[1, 2]], pl[[1, 3]]}];
    got = realise[{{P, 1}}];
    If[got === None, AppendTo[rest, {pl[[1]], P, pl[[2]]}],
      AppendTo[out, {RR[pl[[2]]/got[[1]]], got[[2]]}];
      pmdNote["torsionOrder", <|"divisor" -> {{{pl[[1, 2]], pl[[1, 3]]}, 1}}, "order" -> got[[1]], "coefficient" -> RR[pl[[2]]/got[[1]]]|>];
      If[verbose, Print["      torsion: [P - oo] of order ", got[[1]], " at (", pl[[1, 2]], ", ", pl[[1, 3]], "); Miller logand with coefficient ", RR[pl[[2]]/got[[1]]]]]],
    {pl, places}];
  If[rest =!= {},
    qb = QBasisDivisors[rest[[All, 3]]];
    If[qb === None, Throw[None, "tors"]];
    Do[{beta, ns} = bn;
      terms = Cases[Thread[{rest[[All, 2]], ns}], {_, n_} /; n != 0];
      got = realise[terms];
      If[got === None, Throw[None, "tors"]];
      AppendTo[out, {RR[beta/got[[1]]], got[[2]]}];
      pmdNote["torsionOrder", <|"divisor" -> Cases[Transpose[{rest[[All, 1]], ns}], {pt_, n_} /; n != 0 :> {{pt[[2]], pt[[3]]}, n}], "order" -> got[[1]], "coefficient" -> RR[beta/got[[1]]]|>];
      If[verbose, Print["      torsion: the divisor ", StringRiffle[Cases[Transpose[{rest[[All, 1]], ns}], {pt_, n_} /; n != 0 :> ToString[n] <> "*(" <> ToString[pt[[2]], InputForm] <> ", " <> ToString[pt[[3]], InputForm] <> ")"], " + "],
        " - (", Total[ns], ") oo has order ", got[[1]], "; logand with coefficient ", RR[beta/got[[1]]]]],
      {bn, qb}]];
  out], "tors"];

(* HypTorsionRealise[T, pending, Y, bound, verbose]
   The torsion step of Realise (Chapter 17) on y^2 = q(g), deg q = 2 genus + 1
   >= 5 (one place at infinity), places with constant coordinates: the
   residues of the pending places over a Q-basis (beta_j) of their Q-span,
   tau_P = sum_j n_Pj beta_j, and each D_j = sum_P n_Pj (P - oo) realised by
   HypSum: mu_j the least multiple <= bound with mu_j D_j principal and u_j
   its Miller function, recorded with coefficient beta_j/mu_j.  Returns a
   list of {coefficient, pair} (TorsionRealise's format) or None (a class of
   order > bound, or a place with non-constant coordinates).               *)
pmtHypTorsionBudget = 20;   (* CPU seconds for the genus >= 2 torsion step *)
HypTorsionRealise[T_, pending_, Y_, bound_, verbose_: False] := Catch[Module[
  {gens = T["gens"], g, q = T["q"], places, qb, out = {}, beta, ns, terms, got},
  g = pending[[1, 2, 1, 1]];
  If[! FreeQ[q, Alternatives @@ DeleteCases[gens, g]] || AnyTrue[pending, #[[2, 1, 1]] =!= g &], Throw[None, "htors"]];
  places = Cases[Flatten[Thread[{#[[2]], #[[3]]}] & /@ pending, 1], {_, tau_} /; tau =!= 0];
  If[places === {} || ! FreeQ[{#[[1, 2]], #[[1, 3]], #[[2]]} & /@ places, Alternatives @@ gens], Throw[None, "htors"]];
  qb = QBasisDivisors[places[[All, 2]]];
  If[qb === None, Throw[None, "htors"]];
  Do[{beta, ns} = bn;
    terms = Cases[Thread[{{#[[1, 2]], #[[1, 3]]} & /@ places, ns}], {_, n_} /; n != 0];
    got = HypSum[q, g, Y, terms, bound];
    If[got === None, Throw[None, "htors"]];
    AppendTo[out, {RR[beta/got[[1]]], got[[2]]}];
    pmdNote["torsionOrder", <|"divisor" -> terms, "order" -> got[[1]], "coefficient" -> RR[beta/got[[1]]]|>];
    If[verbose, Print["      torsion (genus ", (Exponent[q, g] - 1)/2, "): the divisor ",
      StringRiffle[(ToString[#[[2]]] <> "*(" <> ToString[#[[1, 1]], InputForm] <> ", " <> ToString[#[[1, 2]], InputForm] <> ")") & /@ terms, " + "],
      " - (", Total[terms[[All, 2]]], ") oo has order ", got[[1]], "; logand with coefficient ", RR[beta/got[[1]]]]],
    {bn, qb}];
  out], "htors"];

(* HypSum[q, g, Y, terms, bound]
   On y^2 = q(g), deg q odd >= 5, terms = {{{x0, y0}, n}, ...} affine places with
   constant coordinates: {mu, {h0, h1}}, mu <= bound least with mu S principal,
   S = sum n (P - oo), and h = h0 + h1 y with div(h) = mu S; or None.  Cantor's
   reduced divisors {a, b} (a monic, deg b < deg a, a | b^2 - q) carry the
   function: with the invariant (sum so far) = (D - deg(D) oo) + div(h),
     - a place with n < 0 is |n| times its conjugate, -(P - oo) = (Pbar - oo)
       - div(g - x0), so h gains (g - x0)^(-|n|);
     - the composition D1 + D2 = D3 + div(d), d = gcd(a1, a2, b1 + b2): h d;
     - the reduction D = D' + div((y - b)/a'), a' = (q - b^2)/a, D' = {a', -b
       mod a'} (the other intersections of y = b(g), conjugated): h (y - b)/a'.
   Then mu S = mu (D - deg oo) + div(h^mu), and the multiples of D are summed with
   their own functions until D_mu = 0.  The arithmetic is over the field of the
   coordinates, every coefficient by RR (RootReduce): the zero tests are exact.  *)
HypSum[q_, g_Symbol, Y_, terms_List, bound_Integer] := Catch[Module[
  {gen = (Exponent[q, g] - 1)/2, cn, rem, quo, xgcd, compose, reduce, add, D = {1, 0}, num = 1, den = 1, P, n, r, E, hE, k},
  cn[p_] := With[{cl = RR /@ CoefficientList[Expand[p], g]}, Expand[cl . g^Range[0, Length[cl] - 1]]];
  rem[a_, b_] := cn[PolynomialRemainder[cn[a], cn[b], g]];
  quo[a_, b_] := With[{qr = PolynomialQuotientRemainder[cn[a], cn[b], g]},
    If[cn[qr[[2]]] =!= 0, Throw[None, "hsum"]]; cn[qr[[1]]]];
  (* {d, s, t}: s a + t b = d, d monic *)
  xgcd[a0_, b0_] := Module[{r0 = cn[a0], r1 = cn[b0], s0 = 1, s1 = 0, t0 = 0, t1 = 1, qq, lc},
    While[r1 =!= 0,
      qq = cn[PolynomialQuotient[r0, r1, g]];
      {r0, r1} = {r1, cn[r0 - qq r1]}; {s0, s1} = {s1, cn[s0 - qq s1]}; {t0, t1} = {t1, cn[t0 - qq t1]}];
    lc = RR[Coefficient[r0, g, Exponent[r0, g]]];
    If[lc === 0, Throw[None, "hsum"]];
    {cn[r0/lc], cn[s0/lc], cn[t0/lc]}];
  (* {D3, d} with D1 + D2 = D3 + div(d) *)
  compose[{a1_, b1_}, {a2_, b2_}] := Module[{d0, e1, e2, d, c1, c2, a, b},
    {d0, e1, e2} = xgcd[a1, a2];
    {d, c1, c2} = xgcd[d0, b1 + b2];
    a = quo[a1 a2, d^2];
    b = If[Exponent[a, g] === 0, 0, rem[quo[c1 e1 a1 b2 + c1 e2 a2 b1 + c2 (b1 b2 + q), d], a]];
    {{a, b}, d}];
  (* {D', factor num, factor den} with D = D' + div(num/den) *)
  reduce[{a0_, b0_}] := Module[{a = a0, b = b0, fn = 1, fd = 1, a1, lc},
    While[Exponent[a, g] > gen,
      a1 = quo[q - b^2, a];
      lc = RR[Coefficient[a1, g, Exponent[a1, g]]]; a1 = cn[a1/lc];
      fn = PolynomialRemainder[Expand[fn (Y - b)], Y^2 - q, Y]; fd = fd a1;
      a = a1; b = If[Exponent[a, g] === 0, 0, rem[-b, a]]];
    {{a, b}, fn, fd}];
  add[D1_, D2_] := Module[{c = compose[D1, D2], rd},
    rd = reduce[c[[1]]];
    {rd[[1]], c[[2]] rd[[2]], rd[[3]]}];
  Do[{P, n} = term;
    If[n < 0, P = {P[[1]], -P[[2]]}; den = den (g - P[[1]])^(-n); n = -n];
    Do[r = add[D, {g - P[[1]], RR[P[[2]]]}];
      D = r[[1]]; num = PolynomialRemainder[Expand[num r[[2]]], Y^2 - q, Y]; den = den r[[3]],
      {n}],
    {term, terms}];
  k = 1; E = D; hE = {1, 1};
  While[E =!= {1, 0},
    If[k >= bound, Throw[None, "hsum"]];
    r = add[E, D]; k++;
    E = r[[1]]; hE = {PolynomialRemainder[Expand[hE[[1]] r[[2]]], Y^2 - q, Y], hE[[2]] r[[3]]}];
  num = PolynomialRemainder[Expand[num^k hE[[1]]], Y^2 - q, Y]; den = den^k hE[[2]];
  {k, Collect[Numerator[#], g, RR]/Collect[Denominator[#], g, RR] & /@
    {Can[Coefficient[num, Y, 0]/den], Can[Coefficient[num, Y, 1]/den]}}], "hsum"];

(* Laurent expansions at a place by polynomial arithmetic (no Series: the kernel's
   Series is not relied on for exactness -- Mathilda leaves a large radical quotient
   unevaluated).  PMPMTruncate[e, t, n] keeps the terms of degree <= n;
   TruncInv[D, t, n] is 1/D through t^n for D(0) != 0 (the inverse modulo t^(n+1));
   TruncPow[h, alpha, t, n] is (1 + h)^alpha through t^n for h(0) = 0 (the binomial
   series); LaurentPolyTimes[r, qsn, alpha, t, n] is the expansion at t = 0 of
   r qsn^alpha through t^n, r a rational function of t and qsn(0) = 1, as a Laurent
   polynomial (None only if the inverse fails); LaurentPoly[r, t, n] the same for r. *)
PMTruncate[e_, t_, n_] := Module[{cl, out = 0},
  If[e === 0, Return[0]];
  cl = CoefficientList[Expand[e], t];                (* an explicit loop: no Sum over a symbolic iterator, no Dot (Mathilda) *)
  Do[out += cl[[i + 1]] t^i, {i, 0, Min[n, Length[cl] - 1]}];
  out];
TruncInv[D_, t_, n_] := If[Exponent[D, t] == 0, 1/D, InvMod[D, t^(n + 1), t]];
TruncPow[h_, alpha_, t_, n_] := Module[{acc = 1, pw = 1, c = 1},
  Do[pw = PMTruncate[Expand[pw h], t, n]; c = c (alpha - j + 1)/j; acc += c pw, {j, 1, n}];
  Expand[acc]];
LaurentPoly[r_, t_, n_] := LaurentPolyTimes[r, 1, 0, t, n];
LaurentPolyTimes[r_, qsn_, alpha_, t_, n_] := Module[{e = Together[r], num, den, kn, kd, k, m, inv, ser},
  If[e === 0, Return[0]];
  num = Numerator[e]; den = Denominator[e];
  kn = Exponent[num, t, Min]; kd = Exponent[den, t, Min]; k = kn - kd; m = n - k;
  If[m < 0, Return[0]];
  inv = TruncInv[Expand[den/t^kd], t, m];
  If[inv === None, Return[None]];
  ser = PMTruncate[Expand[Expand[num/t^kn] inv], t, m];
  If[alpha =!= 0, ser = PMTruncate[Expand[ser TruncPow[Expand[qsn - 1], alpha, t, m]], t, m]];
  Expand[t^k ser]];

(* InfLaurent[T, u, g, j, n, tau]
   The expansion of the tuple u at the j-th place over g = oo of y^m = q(g) through tau^n
   in the local parameter tau (g = tau^-e, e = m/gcd(m, d)): y = w tau^-dp c qsn^(1/m),
   qsn = q(tau^-e) tau^(d e)/lc a unit at 0 with qsn(0) = 1 and c an m-th root of lc; the
   s = gcd(m, d) places are the classes w = zeta_m^j, j < s, of the m sheets under
   tau -> zeta_e tau.  A Laurent polynomial in tau, or None.                        *)
InfLaurent[T_, u0_, g_, j_, n_, tau_] := Module[{q = T["q"], m = T["m"], u = TPad[T, u0], d, s, e, dp, qs, lc, qsn, ck, zj, tot = 0, term},
  d = Exponent[q, g]; s = GCD[m, d]; e = m/s; dp = d/s;
  qs = Expand[(q /. g -> 1/tau^e) tau^(d e)]; lc = qs /. tau -> 0; qsn = Cancel[qs/lc]; ck = MRoot[lc, m];
  zj = RRad[RootOfUnity[m]^j];
  Do[If[u[[i + 1]] === 0, Continue[]];
    term = LaurentPolyTimes[(u[[i + 1]] /. g -> 1/tau^e) tau^(-i dp)/(T["E"][[i + 1]] /. g -> 1/tau^e), qsn, i/m, tau, n];
    If[term === None, Return[None, Module]];
    tot += zj^i ck^i term, {i, 0, m - 1}];
  Expand[tot]];

(* ResInf[T, f, g]
   The residues of the differential f dg at the two places over g = oo of an even-degree
   model y^2 = q(g) (gens = {g}, Dg = 1), as constants {r_+, r_-}: with u = 1/g,
   y = +-Sqrt[q(1/u) u^d]/u^(d/2) on the two sheets (the sign convention of VInf) and
   f dg = -f(1/u) du/u^2, the residue is minus the coefficient of u in the expansion of f(1/u). *)
ResInf[T_, f_, g_] := Module[{q = T["q"], d, a, b, uu, qs, lc, qsn, ca, cb},
  d = Exponent[q, g]; {a, b} = TPad[T, f][[1 ;; 2]];
  uu = Unique["u"];
  qs = Expand[(q /. g -> 1/uu) uu^d]; lc = qs /. uu -> 0; qsn = Cancel[qs/lc];
  ca = Coefficient[LaurentPoly[a /. g -> 1/uu, uu, 1], uu, 1];
  cb = Coefficient[LaurentPolyTimes[(b /. g -> 1/uu) uu^(-d/2), qsn, 1/2, uu, 1], uu, 1];
  Table[RRad[-(ca + sg Sqrt[lc] cb)], {sg, {1, -1}}]];

(* ResInfAll[T, f, g]
   The residues of f dg at the places over g = oo of y^m = q(g) (gens = {g}).  At a place
   of ramification e, g = tau^-e and f dg = -e tau^(-e-1) f(tau) dtau, so the residue is
   -e times the coefficient of tau^e in the expansion of f there (InfLaurent).  None
   when the expansion is not available (several places and zeta_m not a radical). *)
ResInfAll[T_, f_, g_] := Module[{q = T["q"], m = T["m"], d, s, e, tau, ser},
  d = Exponent[q, g]; s = GCD[m, d]; e = m/s;
  If[s > 1 && Mod[12, m] != 0, Return[None]];
  tau = Unique["tau"];
  Table[ser = InfLaurent[T, f, g, j, e, tau];
    If[ser === None, Return[None, Module]];
    RRad[-e Coefficient[ser, tau, e]], {j, 0, s - 1}]];

(* SecondKindAtInfinityQ[T, rem]
   The residual of a single-generator curve tower (D = d/dg) has zero residue at every
   place over g = oo.  With zero residues at the finite places as well (ResidueFree /
   VerifiedResidueFree), an elementary integral would have no logarithmic part at all
   (its log coefficients would be the residues), so the ansatz for the algebraic part
   with proved bounds decides: the unit group at infinity need not be known
   (Proposition 9.2(b')).                                                          *)
SecondKindAtInfinityQ[T_, rem_] := Module[{dg, rr},
  If[Length[T["gens"]] != 1 || T["q"] === None, Return[False]];
  dg = T["derivs"][[1]];
  If[! (dg[[1]] === 1 && MatchQ[Rest[dg], {0 ...}]), Return[False]];
  rr = ResInfAll[T, rem, T["gens"][[1]]];
  rr =!= None && AllTrue[rr, IsZero]];

(* InfDivisorData[T, f, detLogs, g]
   What the mod-p certificate needs at the places over g = oo.  Proposition 9.4 completes
   the finite part of a residue-divisor component symmetrically at the two places over
   g = oo of an even-degree model (a root of q is moved to infinity mod p, and
   2 R ~ oo_+ + oo_-); that is the true completion of a component exactly when its
   coordinates at oo_+ and oo_- agree, the coordinate at oo_+- being the residue r_+- of
   f dx there minus Sum_i c_i ord_{oo_+-}(u_i) over the logands u_i already split off with
   coefficients c_i.  Returns None when no condition is needed (an odd-degree model: one
   place at infinity), "unknown" when r_+- cannot be computed (several generators and a
   pole of f dx at infinity), else {r_+, r_-, {{c_i, ord_+(u_i), ord_-(u_i)}, ...}}.

   Why a certificate on an even-degree model is a proof (SI II, Proposition 17.5.12(iii)
   states the odd-degree case only).  Write y^2 = q, deg q = 2 g + 2, and let D_k be the
   component on the k-th element of a Q-basis (of the residues and the c_i) of the residue
   divisor of f dx - Sum_i c_i du_i/u_i, all places included, scaled to integers:
       D_k = Sum_P n_P P + c_+ oo_+ + c_- oo_-.
   (1) If f has an elementary integral, some multiple of D_k is principal (Corollary 7.6
       applied to all the places, those over infinity too), so D_k is torsion.
   (2) The residue theorem gives Sum_P n_P + c_+ + c_- = 0.  When c_+ = c_- (the condition
       tested), Sum_P n_P = -2 c_+ is even.
   (3) Modulo a good prime with a root r of q, R = (r, 0) has 2 R ~ oo_+ + oo_-, so
           Sum_P n_P (P - R) ~ Sum_P n_P P + c_+ (oo_+ + oo_-) = D_k mod p:
       the class whose order OddModel and DivisorOrderModP compute (R moved to infinity)
       is the reduction of D_k itself, not that of a multiple of it.
   Orders incompatible at two primes then give D_k infinite order (part (ii) of the
   Proposition, any degree), against (1).  Without c_+ = c_- step (3) fails, and the
   component is withheld. *)
InfDivisorData[T_, f_, detLogs_, g_] := Module[{q = T["q"], dg, rr, vals, exact, vD, exactD, orders = {}, vu, ex},
  If[OddQ[Exponent[q, g]], Return[None]];
  dg = T["derivs"][[Position[T["gens"], g][[1, 1]]]];
  If[Length[T["gens"]] == 1 && dg[[1]] =!= 0 && MatchQ[Rest[dg], {0 ...}],
    rr = ResInf[T, Can[#/dg[[1]]] & /@ TPad[T, f], g],                    (* f dx = (f/Dg) dg (Lemma 3.4) *)
    {vals, exact} = VInf[T, f, g]; {vD, exactD} = VInf[T, dg, g];       (* dx = dg/Dg: v_P(f dx) = v_P(f) - 2 - v_P(Dg); no pole, no residue *)
    If[exact && exactD && Length[vals] == 2 && Length[vD] == 2 &&
        AllTrue[Thread[{vals, vD}], #[[2]] =!= Infinity && (#[[1]] === Infinity || #[[1]] - 2 - #[[2]] >= 0) &],
      rr = {0, 0},
      Return["unknown"]]];
  Do[{vu, ex} = VInf[T, u[[2]], g];
    If[! ex || Length[vu] != 2 || MemberQ[vu, Infinity], Return["unknown", Module]];
    AppendTo[orders, {u[[1]], vu[[1]], vu[[2]]}], {u, detLogs}];
  {rr[[1]], rr[[2]], orders}];

(* RootSumLogand[T, p, g, texpr, verbose]
   The logarithmic part over a prime p of a transcendental tower (q = None) whose places
   over p, or whose residues, are Root objects (a cubic or quartic prime without roots in
   radicals, a prime of degree >= 5): the logands g - rho_i with coefficients T(rho_i),
   T = texpr the residue expression, are kept as ONE RootSum over the roots of p (the
   Rothstein--Trager form), and the residual is reduced by Dg Sum_i T(rho_i)/(g - rho_i),
   i.e. by Dg A/p with A = T p' mod p (partial fractions over the simple roots of p),
   polynomial arithmetic in K[g]/(p) -- no root and no RootSum evaluation.  Term-by-term
   arithmetic in the splitting field of p (degree 24 for a generic quartic) was
   intractable.  Returns {rootsum, contribution to the residual as a pair}, or None when
   T is not invertible modulo p.  (Mathilda's RootSum does not evaluate a symbol in its
   first argument, so the RootSum is built with Apply; only D and the back-substitution
   ever touch it.)                                                                  *)
RootSumLogand[T_, p_, g_, texpr_, verbose_] := Module[{zz, pf, A, Dg},
  (* Sum_i T(rho_i)/(g - rho_i) = A/p with A = T p' mod p (partial fractions over the simple
     roots of p): polynomial arithmetic in K[g]/(p), no root and no RootSum evaluation *)
  A = ModP[Can[texpr D[p, g]], p, g];
  If[A === None, Return[None]];
  zz = Unique["z"];
  pf = Function @@ {zz, p /. g -> zz};
  Dg = TowerD[T, TScalar[T, g]][[1]];
  If[verbose, Print["      logands ", g, " - z over the roots z of (", p, ") as one RootSum, coefficient ", texpr /. g -> Global`z]];
  (* the logand coefficient in the canonical Rothstein--Trager form A(z)/p'(z) *)
  {RootSum @@ {pf, Function @@ {zz, ((A /. g -> zz)/(D[p, g] /. g -> zz)) Log[g - zz]}}, TPad[T, {Can[Dg A/p]}]}];

(* NontorsionDivisor[T, pending, verbose, infd]
   Proposition 9.4 for the residue divisor that Algorithm 3(a)-(d) leaves
   unrealised (pending = {{p, pts, taus}, ...} on y^2 = q with constant
   coordinates): each component over a Q-basis of the residues
   (QBasisDivisors) is reduced modulo good primes and the orders of its
   class in the Jacobians compared (NontorsionDivisorCertificate).  Returns
   {data, divisor} for the first component certified non-torsion, the
   integral then being non-elementary by Corollary 7.6; else None.  With
   infd = InfDivisorData[...] the residues at the two places over infinity
   and the coefficients of the logands already split off join the residues
   in the Q-basis decomposition, and a component is certified only when its
   completion at oo_+ and oo_- is symmetric (the reduction mod p completes it
   so); a component supported at infinity only is skipped.                *)
NontorsionDivisor[T_, pending_, verbose_: False, infd_: None] := Catch[Module[{gens = T["gens"], g, q = T["q"], places, consts, nf, an, mu, coords, qb, pl, certd, dv, z,
    taus, nfin, extra, row, ns, cplus, cminus},
  g = pending[[1, 2, 1, 1]];
  If[! FreeQ[q, Alternatives @@ DeleteCases[gens, g]] || AnyTrue[pending, #[[2, 1, 1]] =!= g &], Return[None]];
  places = Cases[Flatten[Thread[{#[[2]], #[[3]]}] & /@ pending, 1], {_, tau_} /; tau =!= 0];
  taus = places[[All, 2]]; nfin = Length[taus];
  extra = If[infd === None, {}, Join[{infd[[1]], infd[[2]]}, infd[[3]][[All, 1]]]];
  consts = Join[Flatten[{#[[1, 2]], #[[1, 3]], #[[2]]} & /@ places], extra];
  If[! FreeQ[consts, Alternatives @@ gens] || ! FreeQ[CoefficientList[q, g], Alternatives @@ gens], Return[None]];
  (* one number field Q(theta) for the coordinates and the residues: ONE
     ToNumberField call, whose theta the coordinates and mu share *)
  nf = ToNumberField[consts];
  an = FirstCase[nf, _AlgebraicNumber, None];
  mu = If[an === None, None, CoefficientList[MinimalPolynomial[an[[1]], z], z]];
  coords = PadRows[If[Head[#] === AlgebraicNumber, #[[2]], {#}] & /@ nf];
  If[! MatrixQ[coords, MatchQ[#, _Integer | _Rational] &], Return[None]];
  qb = QBasisDivisors[Join[taus, extra]];
  If[qb === None, Return[None]];
  Do[row = bn[[2]]; ns = row[[;; nfin]];
    If[AllTrue[ns, # == 0 &], Continue[]];                              (* a component supported at infinity only *)
    If[infd =!= None,
      cplus = row[[nfin + 1]] - Sum[row[[nfin + 2 + k]] infd[[3, k, 2]], {k, Length[infd[[3]]]}];
      cminus = row[[nfin + 2]] - Sum[row[[nfin + 2 + k]] infd[[3, k, 3]], {k, Length[infd[[3]]]}];
      If[cplus != cminus,
        If[verbose, Print["  mod-p certificate withheld for the component with coefficient ", bn[[1]], ": its completion at the places over ", g, " = oo is ", cplus, " oo_+ + ", cminus, " oo_-, not symmetric"]];
        Continue[]]];
    pl = Table[If[ns[[i]] == 0, Nothing, {{coords[[3 i - 2]], coords[[3 i - 1]]}, ns[[i]]}], {i, nfin}];
    certd = NontorsionDivisorCertificate[q, g, pl, mu];
    If[certd[[1]],
      dv = StringRiffle[Table[If[ns[[i]] == 0, Nothing, ToString[ns[[i]]] <> "*(" <> ToString[places[[i, 1, 2]], InputForm] <> ", " <> ToString[places[[i, 1, 3]], InputForm] <> ")"], {i, nfin}], " + "];
      If[verbose, Print["  the residue divisor ", dv, " (coefficient ", bn[[1]], ") is certified non-torsion by reduction mod p: ", certd[[2]]]];
      Throw[{certd[[2]], dv}, "ntdiv"]],
    {bn, qb}];
  None], "ntdiv"];

(* PairReduce[e, Ysym, q]
   The pair {a, b} = a + b y of an expression rational in the generators
   and Ysym with Ysym^2 = q (denominator rationalised); the general form of
   ToPair used by the change of model.                                     *)
PairReduce[e_, Ysym_, q_] := ToPair[e, Ysym, q];

(* QuarticToCubic[T, f]
   Change of model for a quartic radicand q(g) with a square leading
   coefficient (two rational places at infinity).  With p the polynomial
   part of Sqrt[q] and r = q - p^2 (deg r <= 2), the substitution
   s = y - p(g) gives 2 p(g) s = r(g) - s^2, a quadratic A' g^2 + B' g + C'
   over Q(s) whose discriminant Delta(s) is a cubic; with T = 2 A' g + B',
   T^2 = Delta(s), and (g, y) -> (s, T) is birational.  The whole tower is
   rewritten in the new generators (s replaces g at its position).  Returns
   {T', f', back}, back being the rules s -> y - p(g), Sqrt[Delta] ->
   2 A' g + B' in the old generators, applied to the result.  On the cubic
   model the torsion machinery (Miller functions) is available, which is
   what realises residue divisors and S'-units of large order on quartics. *)
QuarticToCubic[T_, f_] := Module[{gens = T["gens"], q = T["q"], g, p, r, s, TT, Y, pc, rc, Ap, Bp, Cp, Delta, gNew, yNew, conv,
    sNew, Dg, Ds, newDerivs, newGens, T2, f2, back},
  g = SelectFirst[gens, FreeQ[q, Alternatives @@ DeleteCases[gens, #]] &];
  p = SqrtPolyPart[q, g]; r = Expand[q - p^2];
  s = Unique["s"]; TT = Unique["T"]; Y = Unique["Y"];
  pc = PadRight[CoefficientList[p, g], 3]; rc = PadRight[CoefficientList[r, g], 3];
  Ap = Expand[2 pc[[3]] s - rc[[3]]]; Bp = Expand[2 pc[[2]] s - rc[[2]]]; Cp = Expand[2 pc[[1]] s - rc[[1]] + s^2];
  Delta = Expand[Bp^2 - 4 Ap Cp];
  gNew = Can[(TT - Bp)/(2 Ap)]; yNew = s + (p /. g -> gNew);
  conv[pair_] := PairReduce[(pair[[1]] + pair[[2]] Y) /. {g -> gNew, Y -> yNew}, TT, Delta];
  sNew = pmtFreshGen["s", {T, f}];
  Dg = T["derivs"][[Position[gens, g][[1, 1]]]];
  Ds = Padd[T["Dy"], Pscale[-D[p, g], Dg]];
  newDerivs = MapThread[If[#1 === g, conv[Ds], conv[#2]] &, {gens, T["derivs"]}] /. s -> sNew;
  newGens = gens /. g -> sNew;
  T2 = Tower[newGens, newDerivs, Delta /. s -> sNew];
  f2 = conv[f] /. s -> sNew;
  back = {sNew -> Sqrt[q] - p, Sqrt[Delta /. s -> sNew] -> (2 Ap g + Bp /. s -> sNew)};
  {T2, f2, back}];

(* RationalPoint[q, g]
   A rational point {g0, y0} on the conic y^2 = q(g), searching small
   integers and fractions; None if none is found in that range.            *)
(* RationalSqrt[e]: an r rational in the parameters with r^2 = e, or None.
   Sqrt[a^2] stays unevaluated (it is |a| only for real a), but any square
   root serves where only r^2 = e matters -- the Euler substitution
   y = -alpha g + w needs alpha^2 = a, not a sign. *)
RationalSqrt[e_] := If[MatchQ[e, _Integer | _Rational],
  If[e >= 0 && MatchQ[Sqrt[e], _Integer | _Rational], Sqrt[e], None],
  With[{r = PowerExpand[Sqrt[Factor[e]]]},
    If[FreeQ[r, Power[_, _Rational] | Complex] && Together[r^2 - e] === 0, r, None]]];
SetAttributes[RationalSqrt, Listable];

RationalPoint[q_, g_] := Module[{v, y0},
  Do[v = q /. g -> g0; y0 = RationalSqrt[v];
    If[y0 =!= None, Return[{g0, y0}, Module]],
    {g0, DeleteDuplicates[Flatten[Table[{num/den, -num/den}, {num, 0, 12}, {den, 1, 3}]]]}];
  None];

(* AlgebraicPoint[q, g]
   A point {g0, Sqrt[q(g0)]} over the quadratic field Q(Sqrt[q(g0)]) when the conic has
   no rational point: a small rational g0 with q(g0) != 0, a positive value preferred
   (the parametrised tower is then transcendental over that number field, an isomorphic
   function field, and the radical never enters the analysis).                        *)
AlgebraicPoint[q_, g_] := Module[{best = None, bv = None, v},
  Do[v = q /. g -> g0;
    If[! MatchQ[v, _Integer | _Rational] || v == 0, Continue[]];
    If[bv === None || (v > 0 && (bv < 0 || v < bv)) || (v < 0 && bv < 0 && -v < -bv), best = {g0, Sqrt[v]}; bv = v],
    {g0, {0, 1, -1, 2, -2, 1/2, -1/2, 3, -3}}];
  If[best === None, best = ParametricPoint[q, g]];
  best];

(* ParametricPoint[q, g]
   With parameters in the coefficients of q (q(g0) is a non-numeric rational function of
   them), the first small rational g0 with q(g0) not identically zero gives the point
   {g0, Sqrt[q(g0)]} over Q(params)(Sqrt[q(g0)]); the fewest-leaves value is preferred.
   Over that field the parametrised tower is again transcendental, and only the identity
   of the antiderivative (checked by PossibleZeroQ) is claimed, never a certificate. *)
ParametricPoint[q_, g_] := Module[{best = None, bl = Infinity, v},
  Do[v = Factor[Together[q /. g -> g0]];
    If[NumericQ[v] || Together[v] === 0, Continue[]];
    If[LeafCount[v] < bl, best = {g0, Sqrt[v]}; bl = LeafCount[v]],
    {g0, {0, 1, -1, 2, -2}}];
  best];

(* AlgPolesQ[f, g]: does a denominator of the pair f have an irreducible factor of
   degree >= 2 in g? *)
AlgPolesQ[f_, g_] := AnyTrue[f, # =!= 0 && AnyTrue[Rest[FactorList[Denominator[Together[#]]]], Exponent[#[[1]], g] >= 2 &] &];

(* ConicToLine[T, f]
   Rational parametrisation of a conic y^2 = q(g), deg q = 2, through a
   rational point (g0, y0): the pencil y = y0 + w (g - g0) meets the conic
   in the second point
     g = (2 y0 w - (q2 + w^2) g0 - q1)/(q2 - w^2),   y = y0 + w (g - g0),
   so the curve disappears and the whole tower is rewritten over Q(w) (w
   replaces g at its position; q becomes None).  Returns {T', f', back, rational}
   with back the rule w -> (y - y0)/(g - g0) and rational True when the point is
   rational (else it lies over a quadratic field, AlgebraicPoint); None when
   neither is found.
   On a genus-0 curve every S'-unit and residue divisor is then a question
   about rational functions of w, which the flattened-tower machinery
   answers without any extension-field arithmetic over the curve.         *)
ConicToLine[T_, f_] := Module[{gens = T["gens"], q = T["q"], g, q2, q1, q0, pt, g0, y0, w, Y, gNew, yNew, conv, Dg, num, Dw, newDerivs, newGens, T2, f2, rational},
  g = SelectFirst[gens, FreeQ[q, Alternatives @@ DeleteCases[gens, #]] &];
  {q0, q1, q2} = PadRight[CoefficientList[q, g], 3];
  pt = RationalPoint[q, g]; rational = pt =!= None;
  If[pt === None, pt = AlgebraicPoint[q, g]];
  If[pt === None, Return[None]];
  {g0, y0} = pt;
  w = pmtFreshGen["w", {T, f}]; Y = Unique["Y"];
  gNew = Cancel[(2 y0 w - (q2 + w^2) g0 - q1)/(q2 - w^2)];
  yNew = Cancel[y0 + w (gNew - g0)];
  conv[pair_] := {Cancel[(pair[[1]] + pair[[2]] Y) /. {g -> gNew, Y -> yNew}], 0};
  Dg = T["derivs"][[Position[gens, g][[1, 1]]]];
  (* D w = (Dy (g - g0) - (y - y0) Dg)/(g - g0)^2 as a pair over the conic *)
  num = Padd[Pscale[g - g0, T["Dy"]], Pscale[-1, Pmul[{-y0, 1}, Dg, q]]];
  Dw = Pscale[1/(g - g0)^2, num];
  newDerivs = MapThread[If[#1 === g, conv[Dw], conv[#2]] &, {gens, T["derivs"]}];
  newGens = gens /. g -> w;
  T2 = Tower[newGens, newDerivs, None];
  f2 = conv[f];
  {T2, f2, {w -> (Sqrt[q] - y0)/(g - g0)}, rational}];

(* pmtConicPresent[r, back, T]
   The answer r of the parametrised tower (ConicToLine) written back on the conic
   y^2 = q(g) of T: r is a function of the parameter w (and the other generators),
   and back = {w -> (y - y0)/(g - g0)} its inverse.  Substituting back alone leaves
   w's shape in the answer -- x (-1 - (-1 + y)^2/x^2)/(2 (-1 + y)) for -1/y' of
   1/(y (1 + x^2)), Log[1 + w] - Log[-1 + w] for Log[x + y].  Here every rational
   piece is reduced modulo y^2 = q to (a + b y)/d with the content of a, b, d
   cancelled (an additive constant of a polynomial part dropped), and the
   logarithms, arctangents and hyperbolic arctangents of each coefficient (up to
   sign) are merged into one function of a reduced argument -- c Log[u] +- c Log[v]
   = c Log[u v^+-1], ArcTan[u] +- ArcTan[v] = ArcTan[(u +- v)/(1 -+ u v)] (likewise
   ArcTanh) -- whenever that is smaller.  Each step is an identity up to a locally
   constant term, so the result is checked to differ from r /. back by a constant
   (PossibleZeroQ of its derivative in every generator, the generators being
   independent) and r /. back is returned otherwise.  y is q^(1/2) in the result,
   as in every pair-form answer. *)
pmtConicPresent[r_, back_, T_] := Module[{fold, res},
  fold = r /. back;
  res = Quiet[Internal`CPUTimeConstrained[pmtConicPresent0[r, back, T, fold], 10, fold]];
  If[res === $Aborted || ! FreeQ[res, $Failed], fold, res]];
pmtConicPresent0[r_, back_, T_, fold_] := Catch[Module[{q = T["q"], vars = T["gens"], w, Y, wexpr, F0, terms, ratY, logOf,
    alg = 0, fns = {}, other = 0, groups, out, G, cand1, cand2, merge, comb},
  If[Length[back] != 1 || ! MatchQ[back[[1]], _Rule] || q === None, Throw[fold, "cp"]];
  w = back[[1, 1]]; Y = Unique["Y"];
  wexpr = back[[1, 2]] /. Power[bb_, 1/2] /; Expand[bb - q] === 0 :> Y;
  If[FreeQ[wexpr, Y] || ! FreeQ[wexpr, Power[_, _Rational]], Throw[fold, "cp"]];
  (* e = (a + b Y)/d, a, b, d polynomials in the generators, content cancelled; None
     when e is not rational in them and Y *)
  ratY[e_] := Module[{t = Together[e], n, dd, d0, d1, n2, a, b, d, g},
    n = PolynomialRemainder[Expand[Numerator[t]], Y^2 - q, Y]; dd = PolynomialRemainder[Expand[Denominator[t]], Y^2 - q, Y];
    If[! PolynomialQ[n, Append[vars, Y]] || ! PolynomialQ[dd, Append[vars, Y]], Return[None, Module]];
    d0 = Coefficient[dd, Y, 0]; d1 = Coefficient[dd, Y, 1];
    n2 = PolynomialRemainder[Expand[n (d0 - d1 Y)], Y^2 - q, Y];
    {a, b, d} = {Coefficient[n2, Y, 0], Coefficient[n2, Y, 1], Expand[d0^2 - d1^2 q]};
    If[d === 0, Return[None, Module]];
    g = PolynomialGCD[a, b, d];
    If[g =!= 0, {a, b, d} = Cancel[{a, b, d}/g]];
    {a, b, d}];
  (* Log of (a + b Y)/d up to a constant: numeric content and a y-free constant denominator dropped *)
  logOf[{a_, b_, d_}] := Module[{nm = FactorTermsList[Expand[a + b Y]], dn = FactorTermsList[d], k, sk, h},
    (* a unit-like argument, a^2 - b^2 q = k d^2: Log[(a + b y)/d] = ArcTanh[b y/a] up
       to a constant, and = 2 ArcTanh[b y/(a +- Sqrt[k] d)] when k is a rational
       square and that argument reduces to b' y/d' *)
    If[a =!= 0 && b =!= 0 && ! FreeQ[d, Alternatives @@ vars] &&
        FreeQ[k = Cancel[Expand[a^2 - b^2 q]/Expand[d^2]], Alternatives @@ vars] && k =!= 0,
      sk = Sqrt[k];
      If[MatchQ[sk, _Integer | _Rational],
        Do[h = ratY[b Y/(a + sg sk d)];
          If[h =!= None && h[[1]] === 0 && h[[2]] =!= 0, Return[2 ArcTanh[Cancel[h[[2]] Y/h[[3]]]], Module]],
          {sg, {1, -1}}]];
      Return[ArcTanh[Cancel[b Y/a]], Module]];
    If[FreeQ[nm[[2]], Alternatives @@ Append[vars, Y]], 0, Log[nm[[2]]]] -
      If[FreeQ[dn[[2]], Alternatives @@ vars], 0, Log[Factor[dn[[2]]]]]];
  F0 = r /. w -> wexpr;
  terms = If[Head[F0] === Plus, List @@ F0, {F0}];
  Do[Which[
      FreeQ[tt, Log | ArcTan | ArcTanh | RootSum | Function], alg += tt,
      MatchQ[tt, (h : Log | ArcTan | ArcTanh)[_]], AppendTo[fns, {Head[tt], 1, tt[[1]]}],
      MatchQ[tt, Times[c_, (h : Log | ArcTan | ArcTanh)[_]] /; FreeQ[c, Alternatives @@ Append[vars, Y]]],
        With[{fn = SelectFirst[List @@ tt, MatchQ[#, Log[_] | ArcTan[_] | ArcTanh[_]] &]},
          AppendTo[fns, {Head[fn], Cancel[tt/fn], fn[[1]]}]],
      True, other += tt],
    {tt, terms}];
  If[ratY[alg] === None, Throw[fold, "cp"]];
  out = With[{rr = ratY[alg]},
    With[{a0 = Cancel[rr[[1]]/rr[[3]]]},
      If[PolynomialQ[a0, vars], a0 - (a0 /. Thread[vars -> 0]), a0] + Factor[Cancel[rr[[2]]/rr[[3]]]] Y]];
  (* the functions, grouped by head and coefficient up to sign *)
  groups = GatherBy[fns, {#[[1]], Expand[#[[2]]^2]} &];
  comb[Log, {u_, s1_}, {v_, s2_}] := {u^s1 v^s2, 1};
  comb[ArcTan, {u_, s1_}, {v_, s2_}] := {(s1 u + s2 v)/(1 - s1 s2 u v), 1};
  comb[ArcTanh, {u_, s1_}, {v_, s2_}] := {(s1 u + s2 v)/(1 + s1 s2 u v), 1};
  Do[With[{h = grp[[1, 1]], c = grp[[1, 2]]},
      (* one at a time: each argument reduced *)
      cand1 = Total[Function[it, With[{rr = ratY[it[[3]]]},
          If[rr === None, Throw[fold, "cp"]];
          it[[2]] If[h === Log, logOf[rr], h[Cancel[(rr[[1]] + rr[[2]] Y)/rr[[3]]]]]]] /@ grp];
      (* merged into one argument, c times the function of it *)
      cand2 = If[Length[grp] < 2, cand1,
        With[{m = Fold[comb[h, #1, #2] &, {grp[[1, 3]], 1}, {#[[3]], Sign[#[[2]]/c]} & /@ Rest[grp]][[1]]},
          With[{rr = ratY[m]},
            If[rr === None, cand1,
              c If[h === Log, logOf[rr], With[{arg = Cancel[(rr[[1]] + rr[[2]] Y)/rr[[3]]]}, If[FreeQ[arg, Alternatives @@ Append[vars, Y]], 0, h[arg]]]]]]]];
      out += Expand[If[LeafCount[cand2] < LeafCount[cand1], cand2, cand1]]],
    {grp, groups}];
  (* c Log[a + b y] with c < 0 and a constant norm a^2 - b^2 q is -c Log[a - b y]
     up to a constant: -Log[x - y] reads Log[x + y] *)
  out = out /. Times[c_?(NumericQ[#] && TrueQ[Im[#] == 0] && TrueQ[# < 0] &), Log[A_]] /;
      PolynomialQ[A, Append[vars, Y]] && Exponent[A, Y] == 1 &&
        FreeQ[Expand[Coefficient[A, Y, 0]^2 - Coefficient[A, Y, 1]^2 q], Alternatives @@ vars] :>
    -c Log[Coefficient[A, Y, 0] - Coefficient[A, Y, 1] Y];
  G = (out + other) /. Y -> Sqrt[q];
  (* the check: G - fold is constant in every generator *)
  If[AllTrue[vars, TrueQ[PossibleZeroQ[D[G - fold, #]]] &], G, fold]], "cp"];

(* ------------------------------------------ residues in the residue field *)
(* ConstDir[T, p]
   The generator g in which p is a polynomial with coefficients free of every
   generator and, when there is a curve, in which q is a polynomial as well;
   None otherwise.                                                          *)
ConstDir[T_, p_] := Catch[Module[{gens = T["gens"], G},
  G = Alternatives @@ gens;
  Do[If[PolynomialQ[p, g] && Exponent[p, g] >= 1 && FreeQ[CoefficientList[p, g], G],
      Throw[If[T["q"] === None || FreeQ[T["q"], Alternatives @@ DeleteCases[gens, g]], g, None], "cd"]],
    {g, gens}];
  None], "cd"];

(* ResidueDir[T, p]
   A generator g in which p has positive degree, for the residue-field
   computation.  Prefers a constant-coefficient direction (ConstDir); for a
   transcendental tower (q = None) any direction with Exponent[p, g] >= 1 will
   do, the coefficients then involving the other generators, so that
   kappa(P) = Frac(F[gens]/(p)) is a field over F(other generators) -- the
   setting of Bronstein's parallel Risch, where every normal factor of the
   denominator carries a residue (Theorem 7.5).                              *)
ResidueDir[T_, p_] := Module[{g = ConstDir[T, p]},
  If[g =!= None, g,
    If[T["q"] === None, SelectFirst[T["gens"], PolynomialQ[p, #] && Exponent[p, #] >= 1 &, None], None]]];

(* CanonicalResidueField[T, f, p, g, delta, verbose]
   Algorithm 2 (the canonical residue, Proposition 7.7) at a normal prime P
   over the irreducible p of a transcendental tower (q = None; f the pair with
   scalar first coordinate), computed in the residue field
   kappa(P) = Frac(F[gens]/(p)) by reduction modulo p in the direction g --
   with NO substitution of a root, so the place may have non-constant
   coordinates and delta may exceed 1.  Runs the local Hermite reduction
   f <- f - D(c p^-k), c = -mu/(k lambda_P), lambda_P the class of
   p^(delta-1) D p, until the pole reaches order delta, then returns
   tau = (f p / Dp)|_P in kappa(P) (an expression reduced modulo p), or None
   when a denominator met on the way is not coprime to p.                     *)
CanonicalResidueField[T_, f_, p_, g_, delta_, verbose_: False] := Catch[Module[
  {gens = T["gens"], fc = Can[f[[1]]], Dp, lam, k, mu, c, i},
  Dp = TowerD[T, TScalar[T, p]][[1]];
  lam = ModP[Can[p^(delta - 1) Dp], p, g];
  If[lam === None || IsZero[lam], Throw[None, "crf"]];
  Do[
    k = -Vp[fc, p, gens] - delta;
    If[k < 0, Throw[0, "crf"]];
    If[k == 0, Throw[ModP[Can[fc p/Dp], p, g], "crf"]];
    mu = ModP[Can[p^(k + delta) fc], p, g];
    If[mu === None, Throw[None, "crf"]];
    c = ModP[Can[-mu/(k lam)], p, g];
    If[c === None, Throw[None, "crf"]];
    fc = Can[fc - TowerD[T, TScalar[T, Can[c/p^k]]][[1]]];
    If[verbose, Print["      Hermite step at (", p, "): order ", k + delta,
        " -> subtract D((", c, ") (", p, ")^(-", k, "))"]],
    {i, 16}];
  None], "crf"];

(* PolyZeroQ[P, g]: every coefficient of the polynomial P in g is zero (exact
   test on algebraic numbers by RootReduce, Together otherwise).            *)
PolyZeroQ[P_, g_] := AllTrue[CoefficientList[Expand[P], g], IsZero];

(* InvMod[d, p, g]
   The inverse of the polynomial d modulo p by the extended Euclidean
   algorithm, verified exactly; a linear solve when the Euclidean route does
   not return a certified inverse; None if d and p are not coprime.        *)
InvMod[d_, p_, g_] := Catch[Module[{eg, inv, n = Exponent[p, g], sv, s, sol},
  eg = Quiet[PolynomialExtendedGCD[d, p, g]];
  If[ListQ[eg] && FreeQ[eg[[1]], g] && ! IsZero[eg[[1]]],
    inv = Collect[Expand[eg[[2, 1]]/eg[[1]]], g, RR];
    If[PolyZeroQ[PolynomialRemainder[Expand[inv d], p, g] - 1, g], Throw[inv, "inv"]]];
  sv = Table[Unique["s"], {n}]; s = sv . g^Range[0, n - 1];
  sol = Quiet[Solve[Thread[CoefficientList[PolynomialRemainder[Expand[d s], p, g] - 1, g] == 0], sv]];
  If[sol === {}, Throw[None, "inv"]];
  Collect[Expand[s /. First[sol]], g, RR]], "inv"];

(* ModP[expr, p, g]
   A rational function of g whose denominator is coprime to p, reduced modulo
   p: a polynomial in g of degree < deg p.  Other generators and algebraic
   constants may occur in the coefficients.  None if not reducible.         *)
ModP[expr_, p_, g_] := Module[{e = Together[expr], nr, dr, di},
  nr = PolynomialRemainder[Numerator[e], p, g]; dr = PolynomialRemainder[Denominator[e], p, g];
  di = InvMod[dr, p, g];
  If[di === None, None, Collect[Expand[PolynomialRemainder[Expand[nr di], p, g]], g, Can]]];

Monic[P_, g_] := Collect[Expand[P/Coefficient[P, g, Exponent[P, g]]], g, RRad];

(* ExtGCD[p, h, g]
   The gcd in K(s)[g] when the operands carry exactly one square root s = Sqrt[v] of a
   non-numeric radicand (a residue value -Sqrt[-b c^2]/(2 b c^2) over Q(b, c)):
   PolynomialGCD with Extension -> Automatic detects numeric extensions only, and
   returned 1, losing the residue class.  s is an indeterminate with s^2 = v; every
   coefficient is kept reduced to A + B s with A, B in K (the denominator rationalised
   by its conjugate), which is canonical while v is not a square in K, so the
   Euclidean remainder sequence terminates exactly.  Any root of s^2 = v serves: the
   result is mapped back through s -> Sqrt[v].  Other operands go to PolynomialGCD. *)
ExtGCD[p_, h_, g_] := Module[{rads, v, s, red, normP, toS, a, b, r},
  rads = Union[Cases[{p, h}, Power[rr_, k_Rational] /; ! NumericQ[rr] && Denominator[k] == 2 :> rr, {0, Infinity}]];
  If[Length[rads] =!= 1 || ! FreeQ[{p, h}, Power[rr_, k_Rational] /; ! NumericQ[rr] && Denominator[k] =!= 2],
    Return[PolynomialGCD[p, h, Extension -> Automatic]]];
  v = rads[[1]]; s = Unique["s"];
  toS[e_] := e /. Power[v, k_Rational] :> s^(2 k);
  red[e_] := Module[{t = Together[e], n, d, d0, d1, den},
    n = PolynomialRemainder[Expand[Numerator[t]], s^2 - v, s];
    d = PolynomialRemainder[Expand[Denominator[t]], s^2 - v, s];
    d0 = Coefficient[d, s, 0]; d1 = Coefficient[d, s, 1];
    n = PolynomialRemainder[Expand[n (d0 - d1 s)], s^2 - v, s];
    den = Expand[d0^2 - d1^2 v];
    Together[Coefficient[n, s, 0]/den] + Together[Coefficient[n, s, 1]/den] s];
  normP[P_] := Module[{cl = CoefficientList[Expand[Together[P]] /. Power[s, k_Integer] /; k >= 2 :> v^Quotient[k, 2] s^Mod[k, 2], g]},
    Expand[Sum[red[cl[[i]]] g^(i - 1), {i, Length[cl]}]]];
  a = normP[toS[p]]; b = normP[toS[h]];
  If[a === 0, Return[If[b === 0, 0, b /. s -> Sqrt[v]]]];
  While[b =!= 0, r = normP[PolynomialRemainder[a, b, g]]; a = b; b = r];
  If[FreeQ[a, g], 1, normP[a/Coefficient[a, g, Exponent[a, g]]] /. s -> Sqrt[v]]];

(* InFieldQ[a, gs]: is the algebraic number a in the number field Q(gs)?  By
   the degree of the field generated by gs with and without a.            *)
InFieldQ[a_, gs_] := Module[{g0 = Select[RR /@ gs, ! MatchQ[#, _Integer | _Rational] &], deg},
  deg[l_] := Length[First[ToNumberField[l]][[2]]];
  MatchQ[RR[a], _Integer | _Rational] || (g0 =!= {} && deg[Append[g0, a]] == deg[g0])];

(* ResidueClasses[T, p, tp, Y, verbose]
   Residues at the places over a prime p of ANY degree, computed in the
   residue field K[g]/(p) instead of at explicit roots (the residue-polynomial
   step of Rothstein and Trager inside Algorithm 2).  tp = {tau0, tau1} is
   the residue expression e (f h / Dh) as a pair; its classes modulo p are the
   residues tau0(alpha) +- tau1(alpha) y0 on the two sheets over each root
   alpha of p.  Their minimal polynomial over K is the residue polynomial
       R(z) = Res_g(p, (z - tau0)^2 - tau1^2 q)     (Res_g(p, z - tau0) without a curve);
   its irreducible factors give the residue values c and the fields K(c); the
   places with residue c lie over p_c = gcd(p, tau1^2 q - (c - tau0)^2) on
   the sheet y = Y0(g) := (c - tau0)/tau1 mod p_c (a polynomial with
   Y0^2 = q mod p_c); where tau1 vanishes both sheets carry c and the divisor
   is principal.  Returns {g, classes, principal, hasRoot} with classes = {{c, p_c, Y0}},
   hasRoot True when a residue value is a Root object (q = None: those places are
   then realised as one RootSum by the caller),
   and principal = {{c, p_c2}}; a status list {"not elementary", ...} or
   {"failed", ...}; or None when p has no usable direction.               *)
ResidueClasses[T_, p_, tp_, Y_, verbose_: False] := Catch[Module[
  {g, q = T["q"], m = T["m"], others, taus, tau0, tau1, z, R, t1q, facs, values = {}, classes = {}, principal = {}, hasRoot = False,
   pc, EE, t1, p2, Y0, rts, c, MM, charp = None},
  g = ResidueDir[T, p];
  If[g === None, Throw[None, "rc"]];
  others = Alternatives @@ DeleteCases[T["gens"], g];
  taus = Table[ModP[tp[[i]], p, g], {i, If[q === None, 1, T["n"]]}];
  If[MemberQ[taus, None], Throw[{"failed", "residue not reducible modulo the prime", p}, "rc"]];
  tau0 = taus[[1]]; tau1 = If[q === None || m =!= 2, 0, taus[[2]]];
  (* the residue depends on another generator -- decided exactly: d tau/d o
     reduced modulo p in g, not by syntax (adversarial review 2026-11-14: a
     residue t g (1 + g + g^4) is 0 modulo p = g^4 + g + 1, yet it carried t,
     and D[Log[x^2 + 1 + Sqrt[x]] + Log[E^x + 1]] was certified not elementary) *)
  If[Length[T["gens"]] > 1 &&
     AnyTrue[taus, Function[tt, AnyTrue[DeleteCases[T["gens"], g], pmtDependsModP[tt, #, p, g] &]]],
    Throw[{"not elementary", p, ToY[T, PadRight[taus, T["n"]], Y]}, "rc"]];
  z = Unique["z"];
  R = Which[q === None, Resultant[p, z - tau0, g],
        m == 2, t1q = ModP[Expand[tau1^2 q], p, g]; Resultant[p, Expand[(z - tau0)^2 - t1q], g],
        True,
        (* N(z - tau) = the characteristic polynomial of multiplication by tau *)
        MM = TMatrix[T, taus];
        charp = Expand[Det[z IdentityMatrix[m] - MM]];
        charp = Sum[ModP[Coefficient[charp, z, k], p, g] z^k, {k, 0, m}];
        Resultant[p, charp, g]];
  R = Expand[R];
  If[R === 0 || FreeQ[R, z], Throw[{"failed", "degenerate residue polynomial", p, R}, "rc"]];
  facs = Select[Rest[FactorList[R, Extension -> Automatic]], Exponent[#[[1]], z] >= 1 &];
  If[verbose, Print["      residue polynomial over (", p, "): ",
      StringRiffle[("(" <> ToString[#[[1]] /. z -> Global`z, InputForm] <> ")^" <> ToString[#[[2]]]) & /@ facs, " * "]]];
  Do[rts = z /. Solve[fac[[1]] == 0, z];
    Do[c = RRad[c0];
      If[IsZero[c], Continue[]];
      If[! AnyTrue[values, IsZero[# - c] &], AppendTo[values, c]],
      {c0, rts}],
    {fac, facs}];
  Do[
    If[q === None,
      (* a Root-object residue value: the whole logarithmic part over p is one RootSum
         (RootSumLogand, in the caller); the gcd over Q(c) is not attempted (Mathilda's
         PolynomialGCD with Extension -> Automatic returns 1 for a Root object) *)
      If[Head[c] === Root, hasRoot = True; Continue[]];
      pc = Monic[ExtGCD[p, Collect[Expand[tau0 - c], g, RRad], g], g];
      If[Exponent[pc, g] < 1, Throw[{"failed", "residue class lost: no places over the prime for a root of the residue polynomial", p, c}, "rc"]];
      AppendTo[principal, {c, pc}];
      Continue[]];
    If[m >= 3,
      (* the substituted characteristic polynomial is expanded and its coefficients
         reduced before the gcd: an unexpanded algebraic constant that equals 0 need
         not be recognised by the extension gcd (docs/notes/MATHILDA_DIVERGENCES.md A16).  A root of the residue polynomial
         always has places over p, so an empty gcd is a computational failure, never
         a class to skip: skipping it would leave the residue divisor incomplete and
         the holomorphic-remainder certificate unsound. *)
      pc = Monic[PolynomialGCD[p, Collect[Expand[charp /. z -> c], g, RRad], Extension -> Automatic], g];
      If[Exponent[pc, g] < 1, Throw[{"failed", "residue class lost: no places over the prime for a root of the residue polynomial", p, c}, "rc"]];
      Do[Which[sh[[2]] === None, Throw[{"failed", "residue class on several sheets over one root (m >= 3)", p, c}, "rc"],
               sh[[2]] === "all", AppendTo[principal, {c, sh[[1]]}],
               True, AppendTo[classes, {c, sh[[1]], sh[[2]]}]],
        {sh, SheetsOver[T, g, pc, taus, c]}];
      Continue[]];
    EE = Collect[Expand[tau1^2 q - (c - tau0)^2], g, RRad];
    pc = Monic[ExtGCD[p, EE, g], g];
    If[Exponent[pc, g] < 1, Throw[{"failed", "residue class lost: no places over the prime for a root of the residue polynomial", p, c}, "rc"]];
    t1 = PolynomialRemainder[tau1, pc, g];
    p2 = Monic[PolynomialGCD[pc, t1, Extension -> Automatic], g];
    If[Exponent[p2, g] >= 1, AppendTo[principal, {c, p2}]; pc = Monic[PolynomialQuotient[pc, p2, g], g]];
    If[Exponent[pc, g] < 1, Continue[]];
    Y0 = Collect[Expand[PolynomialRemainder[Expand[(c - tau0) InvMod[PolynomialRemainder[t1, pc, g], pc, g]], pc, g]], g, RRad];
    If[! PolyZeroQ[PolynomialRemainder[Expand[Y0^2 - q], pc, g], g],
      Throw[{"failed", "internal: sheet polynomial does not square to q", p, c}, "rc"]];
    AppendTo[classes, {c, pc, Y0}],
    {c, values}];
  If[verbose,
    Do[Print["      residue class ", cl[[1]], ": places over ", cl[[2]], " on the sheet y = ", cl[[3]]], {cl, classes}];
    Do[Print["      residue ", pr[[1]], " on ", If[m == 2, "both", "all"], " sheets over ", pr[[2]], ": log(", pr[[2]], ")"], {pr, principal}]];
  {g, classes, principal, hasRoot}], "rc"];

(* PolyYStrip / PolyYRem / SheetsOver: polynomials in Y with coefficients in
   the residue ring K(c)[g]/(pc) (lists of polynomials in g, low degree first),
   and the sheets over pc on which the residue tau(y) = Sum taus_i w_i takes the
   value c: the gcd G(Y) of Y^m - q and c - tau(Y) over that ring.  Returns
   a list of {pc_j, sheet}, sheet the sheet polynomial Y0 (deg G = 1), "all"
   (deg G = m: every sheet, a principal divisor) or None (several but not all
   sheets, which the realisation does not represent).  A zero divisor in the
   Euclidean algorithm means pc is reducible over K(c): it is factored and
   the sheets computed over each factor. *)
PolyYStrip[A_, pc_, g_] := Module[{B = PolynomialRemainder[#, pc, g] & /@ A},
  While[B =!= {} && PolyZeroQ[Last[B], g], B = Most[B]]; B];
PolyYRem[A0_, B0_, pc_, g_] := Module[{A = PolyYStrip[A0, pc, g], B = PolyYStrip[B0, pc, g], inv, cf, sh},
  inv = InvMod[Last[B], pc, g];
  If[inv === None, Throw[$Failed, "zerodiv"]];
  While[Length[A] >= Length[B],
    cf = PolynomialRemainder[Expand[Last[A] inv], pc, g]; sh = Length[A] - Length[B];
    Do[A[[sh + i]] = PolynomialRemainder[Expand[A[[sh + i]] - cf B[[i]]], pc, g], {i, Length[B]}];
    A = PolyYStrip[A, pc, g]];
  A];
SheetsOver[T_, g_, pc_, taus_, c_] := Module[{m = T["m"], A, B, G, res, facs, Y0, inv},
  res = Catch[
    A = Join[{-T["q"]}, ConstantArray[0, m - 1], {1}];
    B = Table[With[{iv = InvMod[PolynomialRemainder[T["E"][[i + 1]], pc, g], pc, g]},
        If[iv === None, Throw[$Failed, "zerodiv"]];
        PolynomialRemainder[Expand[-taus[[i + 1]] iv], pc, g]], {i, 0, m - 1}];
    B[[1]] = PolynomialRemainder[Expand[B[[1]] + c], pc, g];
    A = PolyYStrip[A, pc, g]; B = PolyYStrip[B, pc, g];
    While[B =!= {}, {A, B} = {B, PolyYRem[A, B, pc, g]}];
    A, "zerodiv"];
  If[res === $Failed,
    facs = Select[Rest[FactorList[pc, Extension -> Automatic]], Exponent[#[[1]], g] >= 1 &][[All, 1]];
    If[Length[facs] <= 1, Return[{{pc, None}}]];
    Return[Join @@ (SheetsOver[T, g, Monic[#, g], taus, c] & /@ facs)]];
  G = res;
  Which[Length[G] - 1 == 1,
    inv = InvMod[G[[2]], pc, g];
    Y0 = Collect[PolynomialRemainder[Expand[-G[[1]] inv], pc, g], g, RRad];
    {{pc, Y0}},
    Length[G] - 1 == m, {{pc, "all"}},
    True, {{pc, None}}]];

(* RealiseClass[T, g, supp, c, mmax, verbose]
   Realisation of the residue class c supported on the places over the primes
   p_i of supp = {{p_i, Y0_i}}, sheet y = Y0_i(g): the logand u = a + b y with
   div(u) = m D_c - n_+ oo_+ - n_- oo_- for the least m <= mmax for which one
   exists, by LINEAR algebra over K(c).  Y0_i is lifted by Hensel's iteration
   to Y_i with Y_i^2 = q mod p_i^m, 'u vanishes to order >= m along D_c' is
   the linear condition a + b Y_i = 0 mod p_i^m, and the pole orders
   (n_+, n_-) at the two places at infinity (deg q even) are fixed in turn,
   so that N(u) = a^2 - q b^2 has degree exactly m deg D_c and is a constant
   times the product of the p_i^m.  Returns {c/m, {a, b}} or None.         *)
RealiseClass[T_, g_, supp_, c_, mmax_: 12, verbose_: False] := Catch[Module[
  {q = T["q"], dq, lc, sqrtlc, unbalancedOK, degSupp, lifts, n, configs, h1, Na, Nb, inf, basis, rows,
   Pc, M, Yk, dM, cols, nplus, nminus, eps, nsmall, w, Sw, sv, row, ns, vec, a, b, NN, Mall, quo, rmd, e, k},
  dq = Exponent[q, g]; lc = Coefficient[q, g, dq];
  sqrtlc = RR[Sqrt[lc]];
  unbalancedOK = EvenQ[dq] && InFieldQ[sqrtlc, Join[{c, lc}, Flatten[CoefficientList[#, g] & /@ Flatten[supp]], CoefficientList[q, g]]];
  degSupp = Total[Exponent[#[[1]], g] & /@ supp];
  lifts = {#[[1]], #[[1]], #[[2]]} & /@ supp;                (* {p_i, p_i^m, Y_i} *)
  Do[
    If[m > 1,
      lifts = Function[{l}, Module[{M2 = Expand[l[[2]] l[[1]]], Yn},
          Yn = Collect[PolynomialRemainder[Expand[(l[[3]] + q InvMod[l[[3]], M2, g])/2], M2, g], g, RR];
          {l[[1]], M2, Yn}]] /@ lifts];
    n = m degSupp;
    configs = If[OddQ[dq], {{Quotient[n, 2], Quotient[n - dq, 2], None}},
      h1 = dq/2;
      Select[Table[With[{Na0 = Max[np, n - np]}, {Na0, Na0 - h1, {np, n - np}}], {np, 0, n}],
             #[[2]] >= 0 && (#[[3, 1]] == #[[3, 2]] || unbalancedOK) &]];
    (* cheapest first.  Na is the degree bound of a, so the basis -- and the
       null space below -- is of size (Na + 1) + (Nb + 1) = 2 Na + 2 - h1:
       the BALANCED split n_+ = n_- minimises it, and the loop takes the first
       configuration that realises the class.  In the order the Table produces
       (n_+ = 0, 1, ... ) the balanced one sits in the middle, so Charlwood A27
       solved four 16 x 16 exact null spaces over Q(Sqrt[2], I) before reaching
       the 8 x 8 that works.  Every configuration in the list is equally valid
       -- the divisor at infinity is ours to choose, and the post-conditions
       below (N(u) exactly the product of the p_i^m, no leftover factor) accept
       or reject each on its own merits -- so trying them by cost only changes
       WHICH logand is found, to a smaller one, never whether one is. *)
    configs = SortBy[configs, First];
    Do[{Na, Nb, inf} = cfg;
      If[Nb < 0, Continue[]];
      basis = Join[Table[{j, False}, {j, 0, Na}], Table[{j, True}, {j, 0, Nb}]];
      rows = {};
      Do[{Pc, M, Yk} = l; dM = Exponent[M, g];
        cols = Table[PadRight[CoefficientList[PolynomialRemainder[If[bs[[2]], Expand[g^bs[[1]] Yk], g^bs[[1]]], M, g], g], dM], {bs, basis}];
        rows = Join[rows, Transpose[cols]],
        {l, lifts}];
      If[inf =!= None && inf[[1]] != inf[[2]],
        {nplus, nminus} = inf; eps = If[nplus < nminus, 1, -1]; nsmall = Min[nplus, nminus];
        w = Unique["w"];
        Sw = Normal[Series[Sqrt[Expand[(q /. g -> 1/w) w^(2 h1)/lc]], {w, 0, Na - nsmall}]];
        sv = Table[RR[Coefficient[Sw, w, k]], {k, 0, Na - nsmall}];
        Do[row = Table[If[! bs[[2]], If[bs[[1]] == ne, 1, 0],
                         With[{kk = bs[[1]] + h1 - ne}, If[0 <= kk < Length[sv], eps sqrtlc sv[[kk + 1]], 0]]], {bs, basis}];
          AppendTo[rows, row], {ne, Na, nsmall + 1, -1}]];
      If[rows === {}, Continue[]];
      ns = NullSpace[rows, ZeroTest -> (RootReduce[Together[#]] === 0 &)];
      If[ns === {}, Continue[]];
      vec = RRad /@ First[ns];
      a = Collect[Expand[vec[[1 ;; Na + 1]] . g^Range[0, Na]], g, RRad];
      b = Collect[Expand[vec[[Na + 2 ;;]] . g^Range[0, Nb]], g, RRad];
      NN = Expand[a^2 - q b^2];
      Mall = Expand[Times @@ (#[[2]] & /@ lifts)];
      rmd = PolynomialRemainder[NN, Mall, g]; quo = Expand[PolynomialQuotient[NN, Mall, g]];
      If[! PolyZeroQ[rmd, g] || Exponent[quo, g] > 0 || PolyZeroQ[NN, g], Continue[]];
      If[verbose, Print["      residue class ", c, ": div(u) = ", m, " D_c - ", If[inf === None, n, inf], " oo; u = ", a, " + (", b, ")*y, N(u) = ", RR[quo], " * (", Times @@ (#[[1]] & /@ lifts), ")^", m, "; coefficient ", RR[c/m]]];
      Throw[{RRad[c/m], {a, b}}, "rcls"],
      {cfg, configs}],
    {m, 1, mmax}];
  None], "rcls"];


(* RealisePoints[T, p, pts, taus, Y, verbose]
   Realisation of the residues taus at the places pts over a prime p that
   neither the polynomial p nor the y-split realises.  Without a radical the
   places are the principal primes g - rho and the logands are read off.
   Over a curve: try every norm-search
   solution u = a +- b y, accept the first whose vanishing set carries a
   constant ratio tau_P / ord_P(u) (the logand coefficient); the primes it
   leaves are realised jointly by TorsionRealise.  Returns a list of
   {coefficient, pair} or None.                                             *)
RealisePoints[T_, p_, pts_, taus_, Y_, verbose_: False] := Catch[Module[{g, out, ok, uu, hits, gammas, a, b, c, k},
  g = pts[[1, 1]];
  (* no curve: every place over p is the principal prime g - rho *)
  If[T["q"] === None,
    Throw[Cases[Thread[{pts, taus}], {{_, rho_, _}, tau_} /; tau =!= 0 :> {tau, {g - rho, 0}}], "realise"]];
  Do[{a, b, c, k} = sol; out = {}; ok = True;
    Do[uu = {a, sg b};
      hits = Pick[Thread[{pts, taus}], IsZero[ReduceAt[uu[[1]] + uu[[2]] Y, #, Y]] & /@ pts, True];
      gammas = Simplify[#[[2]]/VanishOrder[T, uu, #[[1]], Y]] & /@ hits;
      If[gammas === {} || ! AllTrue[gammas, IsZero[# - gammas[[1]]] &], ok = False; Break[]];
      If[gammas[[1]] =!= 0, AppendTo[out, {gammas[[1]], uu}]],
      {sg, {1, -1}}];
    If[ok,
      If[verbose, Do[Print["      norm factor ", o[[2, 1]], " + (", o[[2, 2]], ")*y (N = ", c, "*(", p, ")^", k, "): coefficient ", o[[1]]], {o, out}]];
      Throw[out, "realise"]],
    {kk, 1, 2}, {dd, 0, 2}, {sol, NormSearchShape[T["q"], p, g, kk, dd]}];   (* NormSearchAll, shape by shape *)
  (* Genus >= 2 (deg q >= 5): no Miller functions on the Jacobian, so the
     realisation of a residue class over a linear p rests on the norm search
     alone.  A place P over p with [P - oo] of order M is realised by an
     element of norm c p^M, so the search goes on in k with b = 1 up to
     2 deg q: e.g. y - 1 of norm -x^5 on y^2 = x^5 + 1 (order 5). *)
  If[Exponent[T["q"], g] >= 5 && Exponent[p, g] == 1,
    Do[{a, b, c, k} = sol; out = {}; ok = True;
      Do[uu = {a, sg b};
        hits = Pick[Thread[{pts, taus}], IsZero[ReduceAt[uu[[1]] + uu[[2]] Y, #, Y]] & /@ pts, True];
        gammas = Simplify[#[[2]]/VanishOrder[T, uu, #[[1]], Y]] & /@ hits;
        If[gammas === {} || ! AllTrue[gammas, IsZero[# - gammas[[1]]] &], ok = False; Break[]];
        If[gammas[[1]] =!= 0, AppendTo[out, {gammas[[1]], uu}]],
        {sg, {1, -1}}];
      If[ok,
        If[verbose, Do[Print["      norm factor ", o[[2, 1]], " + (", o[[2, 2]], ")*y (N = ", c, "*(", p, ")^", k, "): coefficient ", o[[1]]], {o, out}]];
        Throw[out, "realise"]],
      {kk, 3, 2 Exponent[T["q"], g]}, {sol, NormSearchShape[T["q"], p, g, kk, 0]}]];
  None], "realise"];

(* VinftyResidue[T, f, Y]
   Residue at the place v_oo of a hypertangent top generator t with
   D t = eta (1 + t^2) (Lemma 8.1): delta = 1, uniformiser 1/t, and for
   v_oo(f) = -1 the residue is tau = -(lim f/t)/eta, an element of
   kappa(v_oo) = K_{n-1}(y) returned as a pair.  None if the top generator
   is not hypertangent or v_oo(f) != -1 (deeper poles need the reduction of
   Proposition 7.6 with D acting on the coefficients).                      *)
VinftyResidue[T_, f_, Y_] := Module[{t, et, vinf, lead, vs, ct, tau},
  t = Last[T["gens"]];
  (* Lemma 8.1 needs the hypertangent ABOVE the radical: q free of t, so that
     t = oo is one place with residue field K_{n-1}(y) and y a unit there;
     with q depending on t the curve has its own places over t = oo *)
  If[T["q"] === None || ! FreeQ[T["q"], t], Return[None]];
  et = Can[#/(1 + t^2)] & /@ Last[T["derivs"]];
  If[! FreeQ[et, t] || AllTrue[et, # === 0 &], Return[None]];
  vinf[cc_] := With[{c = Can[cc]}, If[c === 0, None, Exponent[Denominator[c], t] - Exponent[Numerator[c], t]]];
  vs = DeleteCases[vinf /@ f, None];
  If[vs === {} || Min[vs] =!= -1, Return[None]];
  lead[cc_] := With[{c = Can[cc]}, If[c === 0 || vinf[c] =!= -1, 0,
    Can[Coefficient[Numerator[c], t, Exponent[Numerator[c], t]]/Coefficient[Denominator[c], t, Exponent[Denominator[c], t]]]]];
  ct = lead /@ f;
  tau = TDiv[T, ct, et];
  Can /@ (-tau)];



(* ============================================================ stage 3 ===== *)

(* SqrtPolyPart[q, x]
   Polynomial part s of Sqrt[q] in Q((1/x)) for q of even degree with a
   square leading coefficient: the series of Sqrt[q(1/t) t^d] at t = 0 to
   order d/2, read back in x.                                                *)
SqrtPolyPart[q_, x_] := Module[{d = Exponent[q, x], t, qt, ser},
  qt = Expand[(q /. x -> 1/t) t^d];
  ser = Normal[Series[Sqrt[qt], {t, 0, d/2}]];
  Expand[(ser /. t -> 1/x) x^(d/2)]];

(* FundamentalUnit[q, x, maxsteps]
   A unit A + B y of Q[x][y]/(y^2 - q), q of even degree, from the
   continued fraction of Sqrt[q] (Abel-Chebyshev): the first convergent
   h + y k with h^2 - q k^2 a nonzero constant.  Returns {A, B, c} with
   A^2 - q B^2 = c and B monic, or None if no unit appears within maxsteps
   partial quotients or the coefficients grow past the height guard (the
   non-torsion signature: doubly exponential growth).                       *)
FundamentalUnit[q_, x_, maxsteps_: 60] := Catch[Module[{s, P = 0, Q = 1, hm2 = 0, hm1 = 1, km2 = 1, km1 = 0, a, h, k, c, lc, bits},
  If[OddQ[Exponent[q, x]], Throw[None, "unit"]];
  s = SqrtPolyPart[q, x];
  If[! FreeQ[s, Power[_, _Rational]], Throw[None, "unit"]];        (* lc not a square *)
  Do[a = PolynomialQuotient[Expand[P + s], Q, x];
    h = Expand[a hm1 + hm2]; k = Expand[a km1 + km2];
    c = Expand[h^2 - q k^2];
    If[FreeQ[c, x] && c =!= 0 && k =!= 0,
      lc = Coefficient[k, x, Exponent[k, x]];
      Throw[{Expand[h/lc], Expand[k/lc], Expand[c/lc^2]}, "unit"]];
    P = Expand[a Q - P];
    Q = Cancel[(q - P^2)/Q];
    bits = Max[0, Max[BitLength[Abs[Numerator[#]]] + BitLength[Abs[Denominator[#]]] & /@ CoefficientList[Q, x]]];
    If[bits > 8000, Throw[None, "unit"]];
    {hm2, hm1, km2, km1} = {hm1, h, km1, k},
    {maxsteps}];
  None], "unit"];

(* SqrtPolyPartModP[q, x, p]
   Polynomial part of Sqrt[q] in GF(p)[x]((1/x)) for q of even degree
   whose leading coefficient is a square mod p, by matching coefficients;
   None if lc is not a square.                                              *)
SqrtPolyPartModP[q_, x_, p_] := Module[{Q, d2, d, lc, r, coeffs, qc, inv2r, acc},
  Q = PolynomialMod[q, p]; d2 = Exponent[Q, x];
  If[OddQ[d2], Return[None]];
  d = d2/2; lc = Mod[Coefficient[Q, x, d2], p];
  r = SelectFirst[Range[0, p - 1], Mod[#^2 - lc, p] == 0 &, None];
  If[r === None, Return[None]];
  coeffs = ConstantArray[0, d + 1]; coeffs[[1]] = r;              (* coeffs[[k+1]] = coefficient of x^(d-k) *)
  qc = Table[Mod[Coefficient[Q, x, d2 - k], p], {k, 0, d2}];
  inv2r = PowerMod[2 r, -1, p];
  Do[acc = Mod[Sum[coeffs[[i + 1]] coeffs[[k - i + 1]], {i, 1, k - 1}], p];
    coeffs[[k + 1]] = Mod[(qc[[k + 1]] - acc) inv2r, p],
    {k, 1, d}];
  Sum[coeffs[[k + 1]] x^(d - k), {k, 0, d}]];

(* Modular polynomial arithmetic over GF(p). These now delegate directly to the
   Mathilda core, which gained a correct (and FLINT nmod_poly-accelerated)
   `Modulus -> p` for these heads (v0.170): PolynomialMod reduces rational and
   big-integer coefficients (was A6), PolynomialQuotient/Remainder honour
   `Modulus` (was A3), and PolynomialExtendedGCD is correct even when the inputs
   are coprime over Q (was A2). The former hand-rolled substitutes -- a
   CoefficientList/Sum round trip per step and a Euclidean loop over Q -- were
   both the workaround AND the section-C performance bottleneck; the core path is
   10-40x faster on the Jacobian arithmetic. `x` is retained in the signatures so
   call sites are unchanged. *)
ReduceModP[poly_, x_, p_] := PolynomialMod[poly, p];
PolyQuoModP[a_, b_, x_, p_] := PolynomialQuotient[a, b, x, Modulus -> p];
PolyRemModP[a_, b_, x_, p_] := PolynomialRemainder[a, b, x, Modulus -> p];
PolyExtGCDModP[a_, b_, x_, p_] := PolynomialExtendedGCD[a, b, x, Modulus -> p];

(* UnitDegreeModP[q, x, p, maxsteps]
   Order of the class [oo+ - oo-] on the reduction of y^2 = q modulo a
   good prime p: the degree of the fundamental unit of GF(p)[x][y], found
   from the always-periodic continued fraction of Sqrt[q] over GF(p).
   None if oo+- are not rational mod p.                                     *)
UnitDegreeModP[q_, x_, p_, maxsteps_: 10000] := Catch[Module[{s, Qp, P = 0, Q = 1, hm2 = 0, hm1 = 1, km2 = 1, km1 = 0, a, h, k, c},
  s = SqrtPolyPartModP[q, x, p];
  If[s === None, Throw[None, "udeg"]];
  Qp = PolynomialMod[q, p];
  Do[a = PolyQuoModP[P + s, Q, x, p];
    h = PolynomialMod[a hm1 + hm2, p]; k = PolynomialMod[a km1 + km2, p];
    c = PolynomialMod[h^2 - Qp k^2, p];
    If[Exponent[c, x] <= 0 && c =!= 0 && k =!= 0, Throw[Exponent[h, x], "udeg"]];
    P = PolynomialMod[a Q - P, p];
    Q = PolyQuoModP[Qp - P^2, Q, x, p];
    {hm2, hm1, km2, km1} = {hm1, h, km1, k},
    {maxsteps}];
  None], "udeg"];

(* NontorsionCertificate[q, x, nprimes, pmax]
   Proposition 9.4: if [oo+ - oo-] had finite order N, its reduction modulo
   a prime p of good reduction would have order N_p with N = N_p p^a, a >= 0
   (reduction is injective on prime-to-p torsion).  Two good primes whose
   N_p are incompatible with any common N certify non-torsion, hence the
   absence of non-constant units.  Returns {certified, {{p, N_p}, ...}}.  *)
NontorsionCertificate[q_, x_, nprimes_: 4, pmax_: 1000] := Catch[Module[{Q, lc, disc, bad, data = {}, Np, ps, p},
  Q = q; lc = Coefficient[Q, x, Exponent[Q, x]]; disc = Discriminant[Q, x];
  bad = 2 Numerator[lc] Denominator[lc] Numerator[disc] Times @@ (Denominator /@ CoefficientList[Q, x]);
  ps = Select[Range[3, pmax], PrimeQ];
  Do[If[Mod[bad, p] == 0, Continue[]];   (* Do over a packed list now iterates (was A1) *)
    Np = UnitDegreeModP[q, x, p];
    If[Np === None, Continue[]];
    AppendTo[data, {p, Np}];
    If[Length[data] >= nprimes, Break[]],
    {p, ps}];
  {IncompatibleQ[data], data}], "nt"];

(* IncompatibleQ[data]
   No finite N has N = N_p p^a for every {p, N_p} in data: for two primes
   N_{p1}/N_{p2} = p2^b/p1^a, so in lowest terms the numerator must be a
   power of p2 (or 1) and the denominator a power of p1 (or 1).          *)
IncompatibleQ[data_] := Or @@ Flatten[Table[
  With[{p1 = data[[i, 1]], p2 = data[[j, 1]], r = data[[i, 2]]/data[[j, 2]]},
    ! ((Numerator[r] == 1 || FactorInteger[Numerator[r]][[All, 1]] === {p2}) &&
       (Denominator[r] == 1 || FactorInteger[Denominator[r]][[All, 1]] === {p1}))],
  {i, Length[data]}, {j, i + 1, Length[data]}]];

(* ------------------------------------------- Jacobian arithmetic mod p
   Cantor's algorithm on w^2 = f(jv), deg f = 2g + 1 (one place at
   infinity), over GF(p): divisor classes as reduced Mumford pairs {u, v},
   u monic of degree <= g, v^2 = f mod u, polynomials in the symbol jv with
   integer coefficients in 0..p-1 (PolynomialMod); the identity is {1, 0}.
   Used by NontorsionDivisorCertificate (Proposition 9.4 for a residue
   divisor supported at finite places).
   The divisions are PolyQuoModP/PolyRemModP (division over Q, then
   reduction: Mathilda's PolynomialQuotient/PolynomialRemainder take no
   Modulus option) and the extended gcd is PolyExtGCDModP (Mathilda's
   PolynomialExtendedGCD ignores the Modulus for inputs coprime over Q). *)

CantorAdd[f_, D1_, D2_, p_] := Module[{u1, v1, u2, v2, d1, e1, e2, d, c1, c2, s1, s2, u, v, t, g, monic},
  monic[w_] := PolynomialMod[PowerMod[Coefficient[w, jv, Exponent[w, jv]], -1, p] w, p];
  {u1, v1} = D1; {u2, v2} = D2;
  {d1, {e1, e2}} = PolyExtGCDModP[u1, u2, jv, p];                                (* d1 = e1 u1 + e2 u2 *)
  {d, {c1, c2}} = PolyExtGCDModP[d1, v1 + v2, jv, p];                             (* d = c1 d1 + c2 (v1 + v2) *)
  s1 = PolynomialMod[c1 e1, p]; s2 = PolynomialMod[c1 e2, p];
  u = PolyQuoModP[u1 u2, d^2, jv, p];
  t = PolynomialMod[s1 u1 v2 + s2 u2 v1 + c2 (v1 v2 + f), p];
  v = PolyRemModP[PolyQuoModP[t, d, jv, p], u, jv, p];
  g = (Exponent[f, jv] - 1)/2;
  While[Exponent[u, jv] > g,
    u = monic[PolyQuoModP[f - v^2, u, jv, p]];
    v = PolyRemModP[-v, u, jv, p]];
  {monic[u], PolynomialMod[v, p]}];

CantorMul[f_, n_, D_, p_] := Module[{R = {1, 0}, Q = D, k = n},
  While[k > 0,
    If[OddQ[k], R = CantorAdd[f, R, Q, p]];
    Q = CantorAdd[f, Q, Q, p]; k = Quotient[k, 2]];
  R];

(* DivisorOrderModP[f, pts, p]
   The order of the class of sum_P n_P (P - oo) in the Jacobian of
   w^2 = f(jv) over GF(p), pts = {{{x0, y0}, n_P}, ...}: the Mumford
   representative of the divisor by Cantor's algorithm, a multiple M of the
   order by baby-step giant-step in the Weil interval [(Sqrt[p] - 1)^2g,
   (Sqrt[p] + 1)^2g] (which contains #J(GF(p))), and the least divisor of
   M annihilating the class; None if no multiple is found.                *)
DivisorOrderModP[f_, pts_, p_] := Module[{D = {1, 0}, P, g, lo, hi, m, baby, B, G, step, M = None, j},
  Do[P = {PolynomialMod[jv - pt[[1, 1]], p], Mod[Sign[pt[[2]]] pt[[1, 2]], p]};
    Do[D = CantorAdd[f, D, P, p], {Abs[pt[[2]]]}],
    {pt, pts}];
  If[D === {1, 0}, Return[1]];
  g = (Exponent[f, jv] - 1)/2;
  lo = Max[1, Floor[N[(Sqrt[p] - 1)^(2 g)]] - 1]; hi = Ceiling[N[(Sqrt[p] + 1)^(2 g)]] + 1;
  m = Floor[Sqrt[hi - lo]] + 1;
  baby = <||>; B = {1, 0};
  Do[If[! KeyExistsQ[baby, B], baby[B] = j]; B = CantorAdd[f, B, D, p], {j, 0, m - 1}];
  G = CantorMul[f, lo, D, p]; step = CantorMul[f, m, D, p];
  Do[j = Lookup[baby, Key[G], None];   (* Lookup with a list-valued key now works (was A5) *)
    If[j =!= None && lo + i m - j > 0, M = lo + i m - j; Break[]];        (* [lo + i m] D = [j] D *)
    G = CantorAdd[f, G, step, p],
    {i, 0, m}];
  If[M === None, Return[None]];
  SelectFirst[Divisors[M], CantorMul[f, #, D, p] === {1, 0} &, None]];

(* OddModel[f, r, p]
   For f in GF(p)[jv] of even degree d with a root r: the odd-degree model
   w^2 = f'(jv) of w^2 = f, f'(v) = v^d f(r + 1/v) of degree d - 1 (the
   coefficient of v^d is f(r) = 0), and the point map
   {x0, y0} -> {1/(x0 - r), y0/(x0 - r)^(d/2)}.                            *)
OddModel[f_, r_, p_] := With[{d = Exponent[f, jv]},
  {PolynomialMod[Expand[(f /. jv -> r + 1/jv) jv^d], p],
   Function[{x0, y0}, With[{s = PowerMod[Mod[x0 - r, p], -1, p]}, {s, Mod[y0 PowerMod[s, d/2, p], p]}]]}];

HornerModP[cs_, t_, p_] := Fold[Mod[#1 t + #2, p] &, 0, Reverse[cs]];      (* cs lowest first *)

(* NontorsionDivisorCertificate[q, x, places, mu, nprimes, pmax, budget]
   Certify that the class of a degree-0 divisor sum n_P P on y^2 = q with
   places P = (x0, y0) of constant coordinates is NOT torsion, by reduction
   modulo primes of good reduction (Proposition 9.4 for the residue divisor
   that Algorithm 3(d) leaves unrealised): if the class had finite order N,
   its reduction at a degree-one prime above p of the number field
   K = Q(theta) of the coordinates would have order N_p with N = N_p p^a,
   a >= 0 (reduction is injective on the prime-to-p torsion), so two primes
   with incompatible N_p exclude every finite order.  N_p is the order of
   the reduced class in the Jacobian over GF(p) (DivisorOrderModP), on an
   odd-degree model when deg q is even (a root of q mod p moved to
   infinity; primes without one are skipped); primes whose Weil bound
   exceeds budget are skipped.  places = {{{a, b}, n}, ...} with a, b the
   coordinates of x0, y0 over Q on the power basis of theta (lowest first),
   mu the minimal polynomial of theta as its CoefficientList (None for
   K = Q).  Returns {certified, {{p, N_p}, ...}}.                          *)
NontorsionDivisorCertificate[q_, x_, places_, mu_, nprimes_: 8, pmax_: 1000, budget_: 2 10^7] := Catch[Module[
  {d = Exponent[q, x], twoG, qc, muc, bad, data = {}, red, thetas, th, ev, pts, f, roots, mp, Np, z, ps, p},
  twoG = If[OddQ[d], d - 1, d - 2];
  qc = CoefficientList[q, x]; muc = If[mu === None, {0, 1}, mu];
  bad = 2 Times @@ (Numerator[#] Denominator[#] & /@ DeleteCases[Join[qc, muc,
      {Discriminant[q, x], Discriminant[Sum[muc[[i]] z^(i - 1), {i, Length[muc]}], z]}, Flatten[places[[All, 1]]]], 0]);
  ps = Select[Range[3, pmax], PrimeQ];
  Do[If[Mod[bad, p] == 0 || (Sqrt[p] + 1)^twoG > budget, Continue[]];   (* Do over a packed list now iterates (was A1) *)
    red = Function[c, Mod[Numerator[c] PowerMod[Denominator[c], -1, p], p]];
    thetas = Select[Range[0, p - 1], HornerModP[red /@ muc, #, p] == 0 &];
    If[Length[thetas] == 0, Continue[]];               (* no degree-one prime of K above p *)
    th = thetas[[1]];
    ev = Function[a, HornerModP[red /@ a, th, p]];
    pts = {{ev[#[[1, 1]]], ev[#[[1, 2]]]}, #[[2]]} & /@ places;
    f = Sum[red[qc[[i]]] jv^(i - 1), {i, Length[qc]}];
    If[EvenQ[d],
      roots = Select[Range[0, p - 1], Mod[f /. jv -> #, p] == 0 && ! MemberQ[pts[[All, 1, 1]], #] &];
      If[Length[roots] == 0, Continue[]];
      {f, mp} = OddModel[f, roots[[1]], p];
      pts = {mp[#[[1, 1]], #[[1, 2]]], #[[2]]} & /@ pts];
    If[AnyTrue[pts, Mod[#[[1, 2]]^2 - (f /. jv -> #[[1, 1]]), p] != 0 &], Continue[]];
    Np = DivisorOrderModP[f, pts, p];
    If[Np === None, Continue[]];
    AppendTo[data, {p, Np}];
    If[IncompatibleQ[data], Throw[{True, data}, "ntd"]];
    If[Length[data] >= nprimes, Break[]],
    {p, ps}];
  {False, data}], "ntd"];

(* ResidueFree[T, g, Y]
   For n = 1, D = d/dx: certify that the differential g dx (g a pair) has
   zero residue at every affine place.  Sub-critical poles carry no residue
   (Theorem 7.4(ii)); at the others the classical residues are computed by
   series, on both sheets at unramified places and with the local parameter
   x = rho + e^2 at branch places.  A False here means the realisation is
   not trusted and no certificate is issued.                                *)
ResidueFree[T_, g_, Y_] := Catch[Module[{x = T["gens"][[1]], q = T["q"], den, e, p, branch, rts, yser, loc, res},
  den = PolynomialLCM[Denominator[Can[g[[1]]]], Denominator[Can[g[[2]]]]];
  Do[p = fac[[1]];
    If[FreeQ[p, x], Continue[]];
    branch = Exponent[PolynomialGCD[p, q], x] > 0;
    If[VP[g, p, T, branch] > -(If[branch, 2, 1]), Continue[]];
    rts = x /. Solve[p == 0, x];
    Do[If[! IsZero[q /. x -> rho],
        yser = Sqrt[q /. x -> rho + e];
        Do[loc = (g[[1]] /. x -> rho + e) + sg (g[[2]] /. x -> rho + e) yser;
          res = SeriesCoefficient[loc, {e, 0, -1}];
          If[! IsZero[res], Throw[False, "rf"]],
          {sg, {1, -1}}],
        loc = 2 e ((g[[1]] /. x -> rho + e^2) + (g[[2]] /. x -> rho + e^2) e Sqrt[Cancel[(q /. x -> rho + e^2)/e^2]]);
        res = SeriesCoefficient[loc, {e, 0, -1}];
        If[! IsZero[res], Throw[False, "rf"]]],
      {rho, rts}],
    {fac, Rest[FactorList[den]]}];
  True], "rf"];


(* ------------------------------------------- bounds at the places (S8.2) *)

(* OrdInf[e, g]: v_oo(e) = deg_g(den) - deg_g(num) of a rational function;
   Infinity for 0.  LcInf[e, g]: the leading coefficient at g = oo, a
   function of the other generators.                                        *)
OrdInf[e_, g_] := With[{c = Can[e]}, If[c === 0, Infinity, Exponent[Denominator[c], g] - Exponent[Numerator[c], g]]];
LcInf[e_, g_] := With[{c = Can[e]}, Can[Coefficient[Numerator[c], g, Exponent[Numerator[c], g]]/
  Coefficient[Denominator[c], g, Exponent[Denominator[c], g]]]];

(* VInf[T, u, g]
   The valuations of the tuple u at the places over g = oo, one entry per
   place in the units of its uniformiser, and whether they are exact: for
   m <= 2 exact (a series at the two unramified places when the two
   coordinates could cancel), for m >= 3 with g in q the Gauss lower bound
   of Part I, S6.1.                                                          *)
VInf[T_, u0_, g_] := Module[{q = T["q"], m = T["m"], u = TPad[T, u0], d, a, b, va, vb, vy, uu, qs, lc, qsn, ok, out, s, e, dp, vals, expr, ser, ord, lo, ej, tau},
  If[q === None || FreeQ[q, g], Return[{{Min[OrdInf[#, g] & /@ u]}, True}]];
  d = Exponent[q, g];
  If[m >= 3,
    s = GCD[m, d]; e = m/s; dp = d/s;
    (* the s places over g = oo have ramification e and ord(y) = -dp; term i of u on the
       Trager basis has valuation e ord_oo(u_i) - i dp + e deg E_i (the Gauss bound of
       Part I, S6.1), exact at every place when the minimal term is unique.  Otherwise
       the expansion at the place (InfLaurent), exact when zeta_m is a radical
       (m | 12), else the lower bound. *)
    vals = Table[If[u[[i + 1]] === 0, Nothing,
      e OrdInf[u[[i + 1]], g] - (i dp - e If[T["E"][[i + 1]] === 1, 0, Exponent[T["E"][[i + 1]], g]])], {i, 0, m - 1}];
    If[vals === {}, Return[{ConstantArray[Infinity, s], True}]];
    lo = Min[vals];
    If[Count[vals, lo] == 1, Return[{ConstantArray[lo, s], True}]];
    If[Mod[12, m] != 0, Return[{ConstantArray[lo, s], False}]];
    tau = Unique["tau"]; ok = True;
    out = Table[ord = Infinity;
      Do[ser = InfLaurent[T, u, g, j, order, tau];
        If[ser === None, ok = False; Break[]];
        If[ser =!= 0, ord = Exponent[ser, tau, Min]; Break[]], {order, {lo + 4, lo + 12, lo + 30}}];
      ord, {j, 0, s - 1}];
    If[! ok, Return[{ConstantArray[lo, s], False}]];
    Return[{out, True}]];
  {a, b} = u[[1 ;; 2]];
  va = OrdInf[a, g]; vb = OrdInf[b, g];
  If[OddQ[d], Return[{{Min[2 va, 2 vb - d]}, True}]];           (* ramified: parities differ *)
  vy = -d/2;
  If[a === 0 || b === 0 || va =!= vb + vy, Return[{{Min[va, vb + vy], Min[va, vb + vy]}, True}]];
  uu = Unique["u"];
  qs = Expand[(q /. g -> 1/uu) uu^d]; lc = qs /. uu -> 0; qsn = Cancel[qs/lc];   (* q(1/u) u^d = lc qsn, qsn(0) = 1; the expansion by LaurentPolyTimes, not Series *)
  ok = True;
  out = Table[
    ord = Infinity;
    Do[ser = LaurentPoly[a /. g -> 1/uu, uu, order];
      ej = LaurentPolyTimes[(b /. g -> 1/uu) uu^(-d/2), qsn, 1/2, uu, order];
      If[ser === None || ej === None, ok = False; Break[]];
      ser = Expand[ser + sg Sqrt[lc] ej];
      If[ser =!= 0, ord = Exponent[ser, uu, Min]; Break[]], {order, {va + 4, va + 12, va + 30}}];
    ord, {sg, {1, -1}}];
  If[! ok, Return[{{va, va}, False}]];
  {out, True}];

(* Kind[T, k]: "prim", "exp" or "tan" if t_k is a primitive, hyperexponential
   or hypertangent monomial over the field below it, else "other";
   IndependentQ[T, i]: no other generator's derivative, nor q, involves t_i. *)
Kind[T_, k_] := Module[{g = T["gens"][[k]], above = T["gens"][[k ;;]], d = T["derivs"][[k]]},
  Which[AllTrue[d, FreeQ[Can[#], Alternatives @@ above] &], "prim",
        AllTrue[d, FreeQ[Can[#/g], Alternatives @@ above] &], "exp",
        AllTrue[d, FreeQ[Can[#/(1 + g^2)], Alternatives @@ above] &], "tan",
        True, "other"]];
IndependentQ[T_, i_] := (T["q"] === None || FreeQ[T["q"], T["gens"][[i]]]) &&
  AllTrue[Delete[T["derivs"], i], FreeQ[#, T["gens"][[i]]] &];

(* LamCoeffs[T, k, g]: the leading coefficients at g = oo (g === None: the
   whole coordinates) of D t_k, of D t_k / t_k for a hyperexponential and of
   D t_k / (1 + t_k^2) for a hypertangent t_k.                             *)
LamCoeffs[T_, k_, g_] := Module[{gk = T["gens"][[k]], div, comps},
  div = Switch[Kind[T, k], "exp", gk, "tan", 1 + gk^2, _, 1];
  comps = Can[#/div] & /@ DeleteCases[T["derivs"][[k]], 0];
  If[g === None, comps, LcInf[#, g] & /@ comps]];

(* LcPlace[T, u, g]: the leading coefficients of the tuple u at the places
   over g = oo, one per place as in VInf, or None where the implementation
   does not read them (m >= 3, a ramified place, a coordinate carrying y off
   the curve variable).                                                    *)
LcPlace[T_, u0_, g_] := Module[{q = T["q"], m = T["m"], u = TPad[T, u0], d, a, b, va, uu, qs, lc, out, expr, ser, k},
  If[q === None || FreeQ[q, g],
    If[u[[1]] === 0 || AnyTrue[Rest[u], # =!= 0 &], Return[None]];
    Return[{LcInf[u[[1]], g]}]];
  d = Exponent[q, g];
  {a, b} = u[[1 ;; 2]];
  If[m >= 3 || OddQ[d] || (a === 0 && b === 0), Return[None]];
  va = Min[OrdInf[a, g], OrdInf[b, g] - d/2];
  uu = Unique["u"];
  qs = Expand[(q /. g -> 1/uu) uu^d]; lc = qs /. uu -> 0;
  out = Table[
    expr = Together[(a /. g -> 1/uu) + sg Sqrt[lc] (b /. g -> 1/uu) Sqrt[Cancel[qs/lc]]/uu^(d/2)];
    k = None;
    Do[ser = Normal[Series[expr, {uu, 0, order}]];
      If[ser =!= 0, k = Can[Coefficient[ser, uu, Exponent[ser, uu, Min]]]; Break[]], {order, {va + 4, va + 12, va + 30}}];
    k, {sg, {1, -1}}];
  If[MemberQ[out, None], None, out]];

(* ClassMod[e, pp, g, n, gens]: the class of e / pp^n modulo the prime pp of
   F[g] when it is a constant of Fbar (a number), else None.              *)
ClassMod[e_, pp_, g_, n_, gens_] := Module[{c = Can[e/pp^n], egcd, cls},
  egcd = Quiet[Check[PolynomialExtendedGCD[Denominator[c], pp, g], $Failed]];
  If[egcd === $Failed || ! FreeQ[egcd[[1]], g], Return[None]];
  cls = Quiet[Check[Can[PolynomialRemainder[Expand[Numerator[c] egcd[[2, 1]]/egcd[[1]]], pp, g]], $Failed]];
  If[cls === $Failed || ! FreeQ[cls, Alternatives @@ gens], None, cls]];

(* InQSpanQ[rho, mus]: rho lies in the Q-span of the algebraic numbers mus,
   the kernel-degree test of the extended (K1): N_v = {a : -a rho in
   sum_k Z mu_k}.  True on any failure, which leaves the place to the guess. *)
InQSpanQ[rho_, mus_] := Module[{nf, vecs, n},
  If[mus === {}, Return[False]];
  nf = Quiet[Check[ToNumberField[Prepend[mus, rho]], $Failed]];
  If[nf === $Failed || ! ListQ[nf] ||
     ! AllTrue[nf, Head[#] === AlgebraicNumber || Element[#, Rationals] === True &], Return[True]];
  vecs = If[Head[#] === AlgebraicNumber, Last[#], {#}] & /@ nf;
  n = Max[Length /@ vecs];
  vecs = PadRight[#, n] & /@ vecs;
  MatrixRank[vecs] == MatrixRank[Rest[vecs]]];

(* InfConsts[T, g, pl, names]: rho ("pi", the coefficient of pi^(s+1) in
   D pi = -D g pi^2) and the mu_k of the named hyperexponential generators
   at the pl-th place over g = oo, as numbers where LcPlace reads them.   *)
InfConstsOrig[T_, g_, pl_, names_] := Module[{gens = T["gens"], i, lc},
  i = Position[gens, g][[1, 1]];
  Association @@ Table[
    lc = LcPlace[T, If[nm === "pi", -T["derivs"][[i]], Can[#/nm] & /@ T["derivs"][[Position[gens, nm][[1, 1]]]]], g];
    nm -> If[lc === None || Length[lc] < pl, None, lc[[pl]]], {nm, names}]];

(* SpecialConsts[T, pp, Dpi, s, g, names]: the same at the places over the
   special pp = pi of F[g]: the classes of D pi / pi^(s+1) and of
   (D t_k / t_k) / pi^s modulo pp, when they are constants of Fbar, the same
   at every place over pp.                                                 *)
SpecialConstsOrig[T_, pp_, Dpi_, s_, g_, names_] := Module[{gens = T["gens"], pair, cls},
  Association @@ Table[
    pair = If[nm === "pi", Dpi, Can[#/nm] & /@ T["derivs"][[Position[gens, nm][[1, 1]]]]];
    cls = If[# === 0, 0, ClassMod[#, pp, g, If[nm === "pi", s + 1, s], gens]] & /@ pair;
    nm -> If[cls[[1]] === None || AnyTrue[Rest[cls], # =!= 0 &], None, cls[[1]]], {nm, names}]];

(* DecideBound: Algorithm 6, Step 3 -- the criterion (K1)-(K4) of Proposition
   8.11 that proves the bound at the place, or None.  own: the generators of
   the place; mono: the index of the monomial the place belongs to or None;
   A: the attaining generators; kinds: their kinds; rhoFree: the leading
   coefficient of D pi is free of A; lamK1/lamK4: the leading coefficients of
   the attaining generators are free of A / are constants; rhoR: the
   coefficient for (K3) when the residue field is F(x), else None; consts:
   names -> the values at the place of rho ("pi") and of the mu_k of the
   named hyperexponential generators, for (K1) with attaining
   hyperexponentials (Remark 8.14).                                       *)
(* consts may be None (no values at the place); ext: None, or the raw data of
   the place <|"s", "shifts", "sigPi", "lam", "own"|> (the shift, the shifts by
   generator, the shift of pi, the generators in the leading coefficient of
   every D t_k other than own), read only by the extended criteria of the
   special-function stage.  DecideBound, SpecialData, InfConsts and
   SpecialConsts are the hooks that stage overrides (ParallelMixedSpecial.m,
   ExtendedBounds, by Block, the counterpart of the monkeypatching of
   extended_bounds); their bodies are DecideBoundOrig, SpecialDataOrig,
   InfConstsOrig and SpecialConstsOrig, which call the hooks by name.      *)
DecideBound[args___] := DecideBoundOrig[args];
SpecialData[args___] := SpecialDataOrig[args];
InfConsts[args___] := InfConstsOrig[args];
SpecialConsts[args___] := SpecialConstsOrig[args];
DecideBoundOrig[T_, own_, mono_, r_, A_, kinds_, rhoFree_, lamK1_, lamK4_, rhoR_, upperAllAttain_, consts_, ext_: None] := Module[{x = T["gens"][[1]], R, exps, vals, basePlace},
  (* (K4) at a place whose own residue field is Fbar: a place of the curve, or x = oo of
     the base F(x) with Dx in F(x) (the same proof: kappa_v is a hyperexponential /
     hypertangent tower over Fbar, and rho_v^(r) in Fbar* is not a derivative there) *)
  basePlace = own === {x} && FreeQ[T["derivs"][[1, 1]], Alternatives @@ Rest[T["gens"]]] && MatchQ[Rest[T["derivs"][[1]]], {0 ...}];
  Which[
    mono =!= None && Kind[T, mono] =!= "other" && IndependentQ[T, mono], "K2",
    r == 0 && rhoFree && lamK1 && AllTrue[kinds, MemberQ[{"prim", "exp"}, #] &] &&
      (exps = Pick[A, kinds, "exp"]; exps === {} ||
        (vals = If[consts === None, None, consts[Prepend[exps, "pi"]]]; vals =!= None && AllTrue[Values[vals], # =!= None && NumericQ[#] &] &&
          ! InQSpanQ[vals["pi"], vals[#] & /@ exps])), "K1",
    r >= 1 && rhoR =!= None && (R = Integrate[Can[rhoR], x]; ! FreeQ[R, Log | ArcTan | ArcTanh | RootSum]), "K3",
    r >= 1 && rhoFree && own =!= {} && (T["q"] =!= None || basePlace) && upperAllAttain && lamK4 &&
      AllTrue[kinds, MemberQ[{"exp", "tan"}, #] &] && Count[kinds, "exp"] <= 1, "K4",
    True, None]];

(* InfData[key, T, rem]: Algorithm 6 at the places over t_i = oo for every
   generator, once per analysis: per generator {criterion or None, e_P, the
   list of {s, r, v_P(rem)} over the places, chain-possible}.              *)
InfData[key_, T_, rem_] := Module[{gens = T["gens"], q = T["q"], m = T["m"], curve, out, g, own, items, exact, vrem, d, eP, lam, rhoSyms, rhoR, crit, places, chain, shifts, s, r, A, c, i, lamSyms},
  If[KeyExistsQ[$analyses[key], "inf"], Return[$analyses[key]["inf"]]];
  curve = Select[gens, ! FreeQ[q, #] &];
  out = Table[
    g = gens[[i]];
    own = If[MemberQ[curve, g], Union[{g}, curve], {g}];
    items = Table[{gens[[k]], VInf[T, T["derivs"][[k]], g], VInf[T, TScalar[T, gens[[k]]], g][[1]]}, {k, Length[gens]}];
    If[q =!= None, AppendTo[items, {"y", VInf[T, T["Dw"][[2]], g], VInf[T, TUnit[T, 1], g][[1]]}]];
    exact = AllTrue[items, #[[2, 2]] &];
    vrem = VInf[T, rem, g][[1]];
    d = If[MemberQ[curve, g], Exponent[q, g], 0];
    eP = Which[! MemberQ[curve, g], 1, m == 2, If[OddQ[d], 2, 1], True, m/GCD[m, d]];
    lam = Table[LamCoeffs[T, k, g], {k, Length[gens]}];
    lamSyms = AssociationThread[gens -> Table[Complement[Select[gens, Function[z, ! FreeQ[lam[[k]], z]]], own], {k, Length[gens]}]];
    rhoSyms = LcInf[#, g] & /@ DeleteCases[T["derivs"][[i]], 0];
    rhoR = If[q === None && Length[gens] == 2 && i == 2 && T["derivs"][[1, 1]] === 1, -LcInf[T["derivs"][[2, 1]], g], None];
    crit = None; places = {}; chain = False;
    Do[shifts = Association @@ Table[If[it[[2, 1, pl]] === Infinity, Nothing, it[[1]] -> it[[2, 1, pl]] - it[[3, pl]]], {it, items}];
      s = Min[Values[shifts]];
      r = shifts[g] - s;
      A = Select[gens, Lookup[shifts, #, None] === s && ! MemberQ[own, #] &];
      c = If[exact,
        DecideBound[T, own, i, r, A, Kind[T, #] & /@ (Position[gens, #][[1, 1]] & /@ A),
          FreeQ[rhoSyms, Alternatives @@ A],
          AllTrue[A, FreeQ[lam[[Position[gens, #][[1, 1]]]], Alternatives @@ A] &],
          AllTrue[A, FreeQ[lam[[Position[gens, #][[1, 1]]]], Alternatives @@ Complement[gens, own]] &],
          rhoR, AllTrue[Complement[gens, own], MemberQ[A, #] &],
          Function[names, InfConsts[T, g, pl, names]],
          <|"s" -> s, "shifts" -> shifts, "sigPi" -> shifts[g], "lam" -> lamSyms, "own" -> own|>],
        None];
      If[c === None, crit = None;
        chain = r >= 1 && AnyTrue[A, Kind[T, Position[gens, #][[1, 1]]] === "prim" &]; Break[]];
      If[crit === None, crit = c];
      AppendTo[places, {s, r, vrem[[pl]]}],
      {pl, Length[vrem]}];
    {crit, eP, places, chain},
    {i, Length[gens]}];
  $analyses[key, "inf"] = out;
  out];

(* SpecialData[key, T, pp]: Algorithm 6 at the places over the special pp:
   {criterion or None, s, r, e_P, branch}; the derivatives being defined over
   F, a factor split off a constant-coefficient special shares the data of
   its parent.                                                              *)
SpecialDataOrig[key_, T_, pp_] := Module[{gens = T["gens"], q = T["q"], m = T["m"], parent, branch, own, vp, shifts, exact, vD, dk, pi, Dpi, sigPi, s, A, lam, rhoFree, mono, i, kd, crit, r, lamSyms},
  If[KeyExistsQ[$analyses[key]["spec"], pp], Return[$analyses[key]["spec"][pp]]];
  parent = Lookup[$analyses[key]["parent"], pp, None];
  If[parent =!= None, $analyses[key, "spec", pp] = SpecialData[key, T, parent]; Return[$analyses[key]["spec"][pp]]];
  branch = q =!= None && Vp[q, pp, gens] > 0;
  own = Select[gens, ! FreeQ[pp, #] &];
  vp[u_] := VP[u, pp, T, branch];
  shifts = <||>; exact = ! branch;
  Do[vD = vp[T["derivs"][[k]]];
    If[vD =!= Infinity, shifts[gens[[k]]] = vD - vp[TScalar[T, gens[[k]]]]];
    dk = T["derivs"][[k]];
    If[q =!= None && dk[[1]] =!= 0 && dk[[2]] =!= 0 && Vp[dk[[1]], pp, gens] == Vp[dk[[2]], pp, gens], exact = False],
    {k, Length[gens]}];
  If[q =!= None, vD = vp[T["Dw"][[2]]]; If[vD =!= Infinity, shifts["y"] = vD - vp[TUnit[T, 1]]]];
  pi = If[branch, TUnit[T, 1], TScalar[T, pp]];
  Dpi = TowerD[T, pi];
  sigPi = vp[Dpi] - vp[pi];
  s = Min[Append[Values[shifts], sigPi]];
  r = sigPi - s;
  A = Select[gens, Lookup[shifts, #, None] === s && ! MemberQ[own, #] &];
  lam = Table[LamCoeffs[T, k, None], {k, Length[gens]}];
  lamSyms = AssociationThread[gens -> Table[Complement[Select[gens, Function[z, ! FreeQ[lam[[k]], z]]], own], {k, Length[gens]}]];
  rhoFree = ! branch && FreeQ[DeleteCases[Can /@ Dpi, 0], Alternatives @@ A];
  mono = None;
  If[Length[own] == 1,
    i = Position[gens, own[[1]]][[1, 1]]; kd = Kind[T, i];
    If[(kd === "exp" && Expand[pp - gens[[i]]] === 0) || (kd === "tan" && Expand[(pp - gens[[i]])^2 + 1] === 0), mono = i]];
  crit = If[exact,
    DecideBound[T, own, mono, r, A, Kind[T, Position[gens, #][[1, 1]]] & /@ A, rhoFree,
      AllTrue[A, FreeQ[lam[[Position[gens, #][[1, 1]]]], Alternatives @@ A] &],
      AllTrue[A, FreeQ[lam[[Position[gens, #][[1, 1]]]], Alternatives @@ Complement[gens, own]] &],
      None, AllTrue[Complement[gens, own], MemberQ[A, #] &],
      If[! branch && Length[own] == 1, Function[names, SpecialConsts[T, pp, Dpi, s, own[[1]], names]], None],
      <|"s" -> s, "shifts" -> shifts, "sigPi" -> sigPi, "lam" -> lamSyms, "own" -> own|>],
    None];
  $analyses[key, "spec", pp] = {crit, s, r, If[branch, m, 1], branch};
  $analyses[key]["spec"][pp]];

(* PlaceBounds[key, T, rem, denv, unkLogs, retry, verbose]
   Step 15 of Algorithm 4 by Algorithm 6: the exponent of every special
   prime and the degree bound in every generator, from the shift of the
   derivation at the places over sigma and over t_i = oo (Theorem 8.7,
   Corollary 8.9); the classical guess, raised by the retry count, at the
   places where Proposition 8.11 is silent.  Returns {bounds, exps (aligned
   with unkLogs), proved}.                                                  *)
PlaceBounds[key_, T_, rem_, denv0_, unkLogs_, retry_, verbose_] := Module[
  {gens = T["gens"], q = T["q"], nc, crits = <||>, exps, denv = denv0, nb, db, bounds, inf, crit, eP, places, chain, b, g, s, r, parent, vg, i, branch},
  nc = If[q === None, 1, T["n"]];
  exps = Table[{crit, s, r, eP, branch} = SpecialData[key, T, pl[[1]]];
    parent = Lookup[$analyses[key]["parent"], pl[[1]], None];
    vg = VP[rem, If[parent === None, pl[[1]], parent], T, branch];         (* a lower bound at the factor *)
    crits[{"s", pl[[1]]}] = crit;
    If[crit =!= None, Ceiling[Max[0, s - vg + r]/eP], Max[0, -vg] + retry],
    {pl, unkLogs}];
  Do[denv *= unkLogs[[i, 1]]^exps[[i]], {i, Length[unkLogs]}];
  nb = Numerator /@ rem[[1 ;; nc]]; db = (Denominator[#] denv) & /@ rem[[1 ;; nc]];
  inf = InfData[key, T, rem];
  bounds = ConstantArray[None, Length[gens]];
  Do[g = gens[[i]];
    {crit, eP, places, chain} = inf[[i]];
    b = If[crit =!= None,
      Exponent[denv, g] + Max[Ceiling[(Max[0, #[[1]] - #[[3]]] + #[[2]])/eP] & /@ places],
      Max[Exponent[#, g] & /@ Join[nb, db]] + 2 + If[chain, Max[Prepend[bounds[[i + 1 ;;]], 0]], 0]];
    bounds[[i]] = b; crits[{"g", g}] = crit,
    {i, Length[gens], 1, -1}];
  If[verbose, Print["  bounds: ", StringRiffle[Table[ToString[gens[[i]]] <> ": " <> ToString[bounds[[i]]] <> " [" <> ToString[crits[{"g", gens[[i]]}] /. None -> "guess"] <> "]", {i, Length[gens]}], ", "],
    If[unkLogs === {}, "", ";  specials: " <> StringRiffle[Table["(" <> ToString[unkLogs[[i, 1]]] <> ")^" <> ToString[exps[[i]]] <> " [" <> ToString[crits[{"s", unkLogs[[i, 1]]}] /. None -> "guess"] <> "]", {i, Length[unkLogs]}], ", "]],
    If[AllTrue[Values[crits], # =!= None &], "  (all proved)", "  (a guess is in play)"]]];
  pmdNote["bounds", <|"items" -> Join[
      Table[{gens[[i]], bounds[[i]], Replace[crits[{"g", gens[[i]]}], None -> "Guess"]}, {i, Length[gens]}],
      Table[{unkLogs[[i, 1]], exps[[i]], Replace[crits[{"s", unkLogs[[i, 1]]}], None -> "Guess"]}, {i, Length[unkLogs]}]]|>];
  {bounds, exps, AllTrue[Values[crits], # =!= None &]}];

(* VerifiedResidueFree[rem, T]: re-run the residue computation of Steps
   7--13 on the residual (through iPIM with a trivial ansatz): it is verified
   residue-free when the analysis finds nothing left to realise.           *)
VerifiedResidueFree[rem_, T_] := Module[{key = Hash[{rem, T}], gens = T["gens"], q = T["q"], comps, den, ok, p, branch, eta, delta, special},
  Block[{$pmdOn = False}, Catch[iPIM[rem, T, "Bounds" -> ConstantArray[0, Length[gens]], "Verbose" -> False], "PIM"]];
  ok = KeyExistsQ[$analyses, key] && $analyses[key]["detLogs"] === {} && $analyses[key]["rootLogs"] === {};
  (* the analysis evaluates a deeper-than-critical pole at a normal prime
     over the curve only for n = 1, D = d/dx (DeepResidues), and in a
     transcendental tower only along a residue direction; a pole it passes
     over in silence leaves the residual unverified *)
  If[ok,
    comps = DeleteCases[Can /@ TPad[T, rem], 0];
    den = If[comps === {}, 1, PolynomialLCM @@ (Denominator /@ comps)];
    Do[p = fac[[1]];
      If[FreeQ[p, Alternatives @@ gens], Continue[]];
      {branch, eta, delta, special} = ClassifyPrime[T, p];
      If[special || VP[rem, p, T, branch] >= -delta, Continue[]];
      If[q === None,
        If[ResidueDir[T, p] === None, ok = False; Break[]],
        If[! (Length[gens] == 1 && T["derivs"][[1]] === TUnit[T, 0] && delta == 1 && ! branch && PointsOver[T, p] =!= None), ok = False; Break[]]],
      {fac, Rest[FactorList[den]]}]];
  ok];


(* ------------------------------------------ m >= 3: places at infinity, realisation, units *)

(* InfinityData[T, g, lmax]
   The places over g = oo of y^m = q(g), deg q = d, lc(q) = c, for the curve
   variable g: s = gcd(m, d) places oo_j (j = 0..s-1), each of ramification
   index e = m/s, with local parameter t, g = t^-e and
       y = zeta^j c^(1/m) t^-d' S(t^e),  d' = d/s,  S(u) = (q(1/u) u^d / c)^(1/m),
   so that g^k w_i = zeta^(ij) c^(i/m) t^-v(k,i) F_i(t^e), F_i = S^i / Et_i,
   Et_i(u) = u^deg(E_i) E_i(1/u), v(k,i) = e k + i d' - e deg(E_i) the pole
   order.  InfCoef[inf, j, k, i, r] is the coefficient of t^r in the
   expansion of g^k w_i at oo_j (series to order u^lmax).                   *)
InfinityData[T_, g_, lmax_] := Module[{q = T["q"], m = T["m"], d, lc, s, e, dp, u, qt, S, F = {}, degE = {}, Spow = 1, Ei, dE, Et, Fi},
  d = Exponent[q, g]; lc = Coefficient[q, g, d];
  s = GCD[m, d]; e = m/s; dp = d/s;
  u = Unique["u"];
  qt = Expand[Expand[(q /. g -> 1/u) u^d]/lc];
  S = Normal[Series[qt^(1/m), {u, 0, lmax}]];
  Do[Ei = T["E"][[i + 1]]; dE = If[Ei === 1, 0, Exponent[Ei, g]];
    Et = Expand[u^dE (Ei /. g -> 1/u)];
    Fi = Normal[Series[Spow/Et, {u, 0, lmax}]];
    AppendTo[F, Table[RRad[Coefficient[Fi, u, l]], {l, 0, lmax}]];
    AppendTo[degE, dE];
    Spow = Normal[Series[Expand[Spow S], {u, 0, lmax}]],
    {i, 0, m - 1}];
  <|"s" -> s, "e" -> e, "dp" -> dp, "degE" -> degE, "lmax" -> lmax, "F" -> F, "zk" -> RootOfUnity[m], "ck" -> MRoot[lc, m]|>];
InfV[inf_, k_, i_] := inf["e"] k + i inf["dp"] - inf["e"] inf["degE"][[i + 1]];
InfCoef[inf_, j_, k_, i_, r_] := Module[{l, rr},
  {l, rr} = QuotientRemainder[r + InfV[inf, k, i], inf["e"]];
  If[rr != 0 || l < 0 || l > inf["lmax"], 0, RRad[inf["zk"]^(i j) inf["ck"]^i inf["F"][[i + 1, l + 1]]]]];

(* FindElement[T, g, affine, zorders, inf]
   An element u = Sum_i a_i(g) w_i of the integral closure O with u = 0
   modulo (M, sheet) for every affine condition {M, {B_0, ..., B_{m-1}}} of
   affine (B_i = Y^i/E_i mod M for the Hensel-lifted sheet Y: the linear
   conditions Sum_i a_i B_i = 0 mod M) and v_{oo_j}(u) >= zorders[[j]] at the
   s places at infinity (a negative entry allows a pole of that order, a
   positive one demands a zero), by linear algebra: the basis g^k w_i is
   bounded by the largest pole allowed (the leading terms cannot cancel at
   every place at once), the conditions at infinity are the vanishing of
   Laurent coefficients.  For a divisor of degree 0 the solution space has
   dimension <= 1.  Returns the tuple or None.                              *)
FindElement[T_, g_, affine_, zorders_, inf_] := Module[{m = T["m"], s = inf["s"], e = inf["e"], Dmax, kmax, basis, rows = {}, M, Bs, dM, cols, r, ns, vec, a},
  Dmax = Max[Join[-zorders, {0}]];
  kmax = Floor[Dmax/e] + Max[inf["degE"]] + 1;
  basis = Select[Flatten[Table[{k, i}, {i, 0, m - 1}, {k, 0, kmax}], 1], InfV[inf, #[[1]], #[[2]]] <= Dmax &];
  If[basis === {}, Return[None]];
  Do[{M, Bs} = af; dM = Exponent[M, g];
    cols = Table[r = PolynomialRemainder[Expand[g^bs[[1]] Bs[[bs[[2]] + 1]]], M, g];
                 PadRight[CoefficientList[r, g], dM], {bs, basis}];
    rows = Join[rows, Transpose[cols]], {af, affine}];
  Do[AppendTo[rows, Table[InfCoef[inf, j, bs[[1]], bs[[2]], r], {bs, basis}]],
    {j, 0, s - 1}, {r, -Dmax, zorders[[j + 1]] - 1}];
  If[rows === {}, Return[None]];
  ns = NullSpace[rows, ZeroTest -> (RootReduce[Together[#]] === 0 &)];
  If[ns === {}, Return[None]];
  vec = RRad /@ First[ns];
  a = ConstantArray[0, m];
  Do[a[[basis[[idx, 2]] + 1]] += vec[[idx]] g^basis[[idx, 1]], {idx, Length[basis]}];
  Collect[Expand[#], g, RRad] & /@ a];

(* RealiseClassGeneral[T, g, supp, c, mmax, verbose]
   Realisation of the residue class c for m >= 3 (the counterpart of
   RealiseClass): supp = {{p_i, Y0_i}} lists the primes and sheet polynomials
   (Y0_i^m = q mod p_i) of the places carrying c; the logand u in O with
   div(u) = N D_c - Sum_j n_j oo_j is sought for N = 1, ..., mmax and every
   distribution (n_j) of the N deg(D_c) poles over the s places at infinity,
   with the sheets lifted to Y_i^m = q mod p_i^N by Newton's iteration.  The
   norm N(u) = const prod p_i^N certifies the divisor.  Returns {c/N, u} or
   None.                                                                    *)
RealiseClassGeneral[T_, g_, supp_, c_, mmax_: 12, verbose_: False] := Catch[Module[
  {q = T["q"], m = T["m"], d, s, e, degSupp, lifts, inf = None, infL = -1, n, lmax, affine, u, Nu, Mall, quo, rmd},
  d = Exponent[q, g]; s = GCD[m, d]; e = m/s;
  degSupp = Total[Exponent[#[[1]], g] & /@ supp];
  lifts = {#[[1]], #[[1]], PolynomialRemainder[#[[2]], #[[1]], g]} & /@ supp;      (* {p_i, p_i^N, Y_i} *)
  Do[
    If[N0 > 1,
      lifts = Function[{l}, Module[{Pc = l[[1]], M2 = Expand[l[[2]] l[[1]]], Yk = l[[3]], inv},
          inv = InvMod[PolynomialRemainder[Expand[m Yk^(m - 1)], M2, g], M2, g];
          Yk = Collect[PolynomialRemainder[Expand[Yk - (Yk^m - q) inv], M2, g], g, RRad];
          {Pc, M2, Yk}]] /@ lifts];
    affine = Function[{l}, Module[{M = l[[2]], Yk = l[[3]]},
        {M, Table[Collect[PolynomialRemainder[Expand[Yk^i InvMod[PolynomialRemainder[T["E"][[i + 1]], M, g], M, g]], M, g], g, RRad], {i, 0, m - 1}]}]] /@ lifts;
    n = N0 degSupp;
    lmax = Floor[2 n/e] + 2;
    If[inf === None || lmax > infL, inf = InfinityData[T, g, lmax]; infL = lmax];
    Do[u = FindElement[T, g, affine, -cfg, inf];
      If[u === None, Continue[]];
      Nu = Expand[TNorm[T, u]];
      Mall = Expand[Times @@ (#[[2]] & /@ lifts)];
      rmd = PolynomialRemainder[Nu, Mall, g]; quo = Expand[PolynomialQuotient[Nu, Mall, g]];
      If[PolyZeroQ[Nu, g] || ! PolyZeroQ[rmd, g] || Exponent[quo, g] > 0, Continue[]];
      If[verbose, Print["      residue class ", c, ": div(u) = ", N0, " D_c - ", cfg, " oo; u = ", ToY[T, u, Global`y], ", N(u) = ", RR[quo], " * (", Times @@ (#[[1]] & /@ supp), ")^", N0, "; coefficient ", RRad[c/N0]]];
      Throw[{RRad[c/N0], u}, "rcg"],
      {cfg, SortBy[CompositionsOf[n, s], {Max[#], #} &]}],
    {N0, 1, mmax}];
  None], "rcg"];
RealiseClassAny[T_, g_, supp_, c_, mmax_: 12, verbose_: False] :=
  If[T["m"] == 2, RealiseClass[T, g, supp, c, mmax, verbose], RealiseClassGeneral[T, g, supp, c, mmax, verbose]];

(* UnitsGeneral[T, g, B, verbose]
   Unit candidates of O for m >= 3 (Algorithm 4, Step 6; the continued
   fraction of Part I is m = 2 only): the units are the elements whose
   divisor Sum_j z_j oo_j is supported at the s places at infinity, with
   Sum_j z_j = 0.  Every such divisor of degree <= B is tried by FindElement;
   a bounded height search, not complete (no non-torsion certificate for
   m >= 3).  For s = 1 there are no non-constant units.  Returns the list of
   unit tuples found (multiples of a found divisor are skipped).            *)
(* InLattice[z, basis, bound]: is the integer vector z a Z-combination of the
   basis vectors with coefficients of absolute value <= bound (a product of
   powers of units already found)? *)
InLattice[z_, basis_, bound_] := basis =!= {} &&
  AnyTrue[Tuples[Range[-bound, bound], Length[basis]], (# . basis) === z &];
UnitsGeneral[T_, g_, B0_: None, verbose_: False] := Module[{q = T["q"], m = T["m"], d, s, e, B = B0, inf, found = {}, z, u, Nu},
  d = Exponent[q, g]; s = GCD[m, d];
  If[s == 1, Return[{}]];
  e = m/s;
  If[B === None, B = If[s <= 3, 4, 3]];
  inf = InfinityData[T, g, Floor[2 B/e] + 2];
  Do[Do[If[AnyTrue[Transpose[{pos, neg}], #[[1]] > 0 && #[[2]] > 0 &], Continue[]];
      z = pos - neg;
      If[InLattice[z, found[[All, 1]], deg], Continue[]];
      u = FindElement[T, g, {}, z, inf];
      If[u === None, Continue[]];
      Nu = Expand[TNorm[T, u]];
      If[PolyZeroQ[Nu, g] || Exponent[Nu, g] != 0, Continue[]];
      AppendTo[found, {z, u}];
      If[verbose, Print["  unit candidate (m = ", m, "): ", ToY[T, u, Global`y], " with divisor ", z, " on the ", s, " places at infinity, N(u) = ", RR[Nu]]],
      {pos, CompositionsOf[deg, s]}, {neg, CompositionsOf[deg, s]}],
    {deg, 1, B}];
  found[[All, 2]]];

(* RealiseAtPoints[T, p, pts, taus, verbose]
   m >= 3, explicit places with constant coordinates over p: the residue
   classes are the distinct nonzero values c, each supported on the places
   (rho, y0) with residue c, i.e. the primes g - rho with the constant sheet
   y0; realised by RealiseClassGeneral.  Returns {{coefficient, u}, ...} or
   None.                                                                    *)
RealiseAtPoints[T_, p_, pts_, taus_, verbose_: False] := Module[{g = pts[[1, 1]], groups = {}, found, out = {}, supp, got},
  If[AnyTrue[pts, ! FreeQ[{#[[2]], #[[3]]}, Alternatives @@ T["gens"]] &], Return[None]];
  Do[If[IsZero[pr[[2]]], Continue[]];
    found = False;
    Do[If[IsZero[groups[[i, 1]] - pr[[2]]], AppendTo[groups[[i, 2]], pr[[1]]]; found = True; Break[]], {i, Length[groups]}];
    If[! found, AppendTo[groups, {pr[[2]], {pr[[1]]}}]],
    {pr, Thread[{pts, taus}]}];
  Do[supp = {Expand[g - #[[2]]], #[[3]]} & /@ grp[[2]];
    got = RealiseClassGeneral[T, g, supp, grp[[1]], 12, verbose];
    If[got === None, Return[None, Module]];
    AppendTo[out, got], {grp, groups}];
  out];

(* ---------------------------------------------------------- automatic towers *)

(* RadRules[q, Y]
   Rewriting rules sending every half-integral power of the radicand q to the
   basis element Y: q^(k + 1/2) -> q^k Y (so 1/Sqrt[q] -> Y/q).            *)
RadRules[q_, Y_, m_: 2] := If[m == 2, {Power[q, r_Rational] /; Denominator[r] == 2 :> q^(r - 1/2) Y},
  {Power[q, r_Rational] /; Divisible[m, Denominator[r]] :> Y^(r m)}];

(* ToPair[expr, Y, q]
   The pair {a, b} = a + b y of an expression rational in the generators and
   Y, Y^2 = q: numerator and denominator are reduced modulo Y^2 - q, the
   denominator is rationalised by its conjugate, and the two coefficients are
   read off.  For q = None the expression must be free of Y and the pair is
   {expr, 0}.                                                                *)
ToPair[expr_, Y_, q_] := Module[{e, n, d, dbar, nn, dd, red},
  If[q === None, Return[{Can[expr], 0}]];
  e = Together[expr];
  red[z_] := PolynomialRemainder[Expand[z], Y^2 - q, Y];
  n = red[Numerator[e]]; d = red[Denominator[e]];
  dbar = d /. Y -> -Y;
  nn = red[Expand[n dbar]]; dd = red[Expand[d dbar]];
  {Can[Coefficient[nn, Y, 0]/dd], Can[Coefficient[nn, Y, 1]/dd]}];

(* RationalFunctionQ[a, vars]
   True if a is a rational function of vars (numerator and denominator
   polynomials in vars, with any constant coefficients): the positive test
   for "innermost" subexpressions during the construction.  A negative test
   (free of Log, Tan, ...) would let an unknown function such as ArcTan[x]
   through as an opaque atom, which the linear solver would then treat as a
   constant and return a wrong integral.                                    *)
RationalFunctionQ[a_, vars_] := With[{e = Together[a]}, PolynomialQ[Numerator[e], vars] && PolynomialQ[Denominator[e], vars]];

(* Generator kinds handled by BuildTower: each h[a] becomes a generator t
   with the derivative pair listed, D a computed by the tower so far.
     Log      D a / a                    (primitive)
     ArcTan   D a / (1 + a^2)            (primitive)
     ArcTanh  D a / (1 - a^2)            (primitive)
     ArcSin   D a / Sqrt[1 - a^2]        (primitive through the radical y^2 = 1 - a^2)
     ArcCos  -D a / Sqrt[1 - a^2]
     ArcSinh  D a / Sqrt[1 + a^2]
     ArcCosh  D a / Sqrt[a^2 - 1]
     Exp      t D a                      (hyperexponential)
     Tan     (1 + t^2) D a               (hypertangent)
     Cot    -(1 + t^2) D a
     Tanh    (1 - t^2) D a
     Coth    (1 - t^2) D a
   Sin, Cos, Sinh, Cosh, Sec, Csc are not monomials and are rejected: rewrite
   them through Tan or Exp first.                                            *)
GenHeads = {Log, Tan, Cot, Tanh, Coth, ArcTan, ArcCot, ArcTanh, ArcCoth,
            ArcSin, ArcCos, ArcSinh, ArcCosh, ArcSec, ArcCsc, ArcSech, ArcCsch, ProductLog};
(* PMExp[a]: Exp[a] held unevaluated while the tower is built -- the kernel rewrites
   Exp[c Log[x]] as x^c, which would undo the exponential generator of x^Sqrt[2], x^a, 2^x *)
PMExp;
(* inverse functions with a rational derivative:  D t = coef(a) D a *)
InvRational = <|ArcTan -> Function[a, 1/(1 + a^2)], ArcCot -> Function[a, -1/(1 + a^2)],
                ArcTanh -> Function[a, 1/(1 - a^2)], ArcCoth -> Function[a, 1/(1 - a^2)]|>;
(* inverse functions with a derivative through a radical: D t = coef(a) D a / Sqrt[rad(a)];
   the third entry marks a derivative carrying |a|, whose sign the sample point decides *)
InvRadical = <|ArcSin -> {Function[a, 1 - a^2], Function[a, 1], False},
               ArcCos -> {Function[a, 1 - a^2], Function[a, -1], False},
               ArcSinh -> {Function[a, 1 + a^2], Function[a, 1], False},
               ArcCosh -> {Function[a, a^2 - 1], Function[a, 1], False},
               ArcSec -> {Function[a, a^2 - 1], Function[a, 1/a], True},
               ArcCsc -> {Function[a, a^2 - 1], Function[a, -1/a], True},
               ArcSech -> {Function[a, 1 - a^2], Function[a, -1/a], False},
               ArcCsch -> {Function[a, 1 + a^2], Function[a, -1/a], True}|>;
TrigHeads = {Sin, Cos, Sec, Csc}; HypHeads = {Sinh, Cosh, Sech, Csch};
BuildTower::function = "The function `1` is not a supported generator.";
BuildTower::radical2 = "The derivative of `1` needs the radical Sqrt[`2`], but the tower already has y^2 = `3`.";

(* SamplePoint[expr, x]
   A rational x0 at which every radicand and inverse-function argument of
   the integrand lies in its real domain: the point at which the signs of
   the square-root normalisations are decided.  None if no candidate works. *)
SamplePoint[expr_, x_] := Module[{rads, okay},
  rads = Cases[{expr}, Power[b_, e_Rational] :> {b, Denominator[e]}, Infinity];
  okay[x0_] := Quiet[Check[Module[{v},
    (* even roots need a positive radicand; odd roots a nonzero real one *)
    And @@ (With[{b = N[#[[1]] /. x -> x0], mr = #[[2]]}, NumericQ[b] && Abs[Im[b]] < 10^-12 && If[EvenQ[mr], Re[b] > 0, Re[b] != 0]] & /@ rads) &&
    And @@ Cases[{expr}, h_[a_] /; MemberQ[Join[GenHeads, TrigHeads, HypHeads], h] :>
      With[{av = N[a /. x -> x0]}, NumericQ[av] && Abs[Im[av]] < 10^-12 &&
        Switch[h, ArcSin | ArcCos | ArcTanh, -1 < Re[av] < 1, ArcCosh, Re[av] > 1, ArcCoth | ArcSec | ArcCsc, Abs[Re[av]] > 1,
                  ArcSech, 0 < Re[av] < 1, ArcCsch, Re[av] != 0, Log, Re[av] > 0, _, True]], Infinity] &&
    (v = N[expr /. x -> x0]; NumericQ[v] && Abs[Im[v]] < 10^-9 && Abs[v] < 10^12)], False]];
  SelectFirst[{1/2, 2, 1/3, 3, 3/2, 1/5, 5, -1/2, -2, 7/10, 3/10}, okay, None]];

(* StructureRelation[T, registry, ap, Da, isLog, Y]
   The Risch structure theorem (Rothstein--Caviness) for the tower, as in
   special/build_tower.py (_structure_relation): rationals r_k with
       exp:  D a     = Sum r_k D theta_k/theta_k + Sum r_k D t_k   (t_k = log u_k)
       log:  D a / a = the same,
   over the registered exponential (theta_k = e^eta_k) and logarithmic
   (t_k = log u_k) generators; registry is the list of {generator, "exp" | "log",
   argument} in the order of adjunction.  Returns {{{k, r_k}, ...}, c} with the
   constant c = a - Sum r_k (eta_k or t_k) (exp) or c = Log[a / Prod (theta_k or
   u_k)^r_k] (log), or None when there is no such relation.                   *)
StructureRelation[T_, registry_, ap_, Da_, isLog_, Y_] := Module[
  {gens = T["gens"], target, keys, cols, rs, eqs, sol, vals, coeffs, aExpr, prod, ratio, lin, cc, kindOf, argOf},
  If[registry === {}, Return[None]];
  target = TPad[T, If[isLog, TDiv[T, Da, ap], Da]];
  If[AllTrue[target, Can[#] === 0 &], Return[None]];
  keys = Select[registry, MemberQ[gens, #[[1]]] &];
  If[keys === {}, Return[None]];
  cols = Table[With[{dk = TPad[T, T["derivs"][[Position[gens, e[[1]]][[1, 1]]]]]},
      If[e[[2]] === "exp", Can[#/e[[1]]] & /@ dk, dk]], {e, keys}];
  rs = Table[Unique["r"], {Length[keys]}];
  eqs = Flatten[Table[With[{num = Expand[Numerator[Together[Sum[rs[[j]] cols[[j, i]], {j, Length[keys]}] - target[[i]]]]]},
      Which[num === 0, {}, FreeQ[num, Alternatives @@ gens], {num}, True, CoefficientRules[num, gens][[All, 2]]]],
    {i, Length[target]}]];
  sol = Quiet[Solve[Thread[eqs == 0], rs]];
  If[! MatchQ[sol, {{___Rule}, ___}], Return[None]];
  vals = rs /. First[sol];
  If[! FreeQ[vals, Alternatives @@ rs], Return[None]];              (* a dependent registry: leave it *)
  If[! AllTrue[vals, MatchQ[#, _Integer | _Rational] &], Return[None]];
  coeffs = Select[Transpose[{keys[[All, 1]], vals}], #[[2]] =!= 0 &];
  If[coeffs === {}, Return[None]];
  kindOf[k_] := SelectFirst[registry, #[[1]] === k &][[2]];
  argOf[k_] := SelectFirst[registry, #[[1]] === k &][[3]];
  aExpr = ToY[T, ap, Y];
  If[isLog,
    prod = Times @@ ((If[kindOf[#[[1]]] === "exp", #[[1]], argOf[#[[1]]]])^#[[2]] & /@ coeffs);
    ratio = Simplify[Cancel[aExpr/prod]];
    If[! FreeQ[ratio, Alternatives @@ Append[gens, Y]], Return[None]];
    Return[{coeffs, Log[ratio]}]];
  lin = Total[#[[2]] If[kindOf[#[[1]]] === "exp", argOf[#[[1]]], #[[1]]] & /@ coeffs];
  cc = Simplify[Cancel[aExpr - lin]];
  If[! FreeQ[cc, Alternatives @@ Append[gens, Y]], Return[None]];
  {coeffs, cc}];

Options[BuildTower] = {"StructureTheorem" -> False, "Verbose" -> False};

(* BuildTower[integrand, x]  -- see the usage message.  With "StructureTheorem" ->
   True (the special-function stage, special/build_tower.py) a new Exp[a] or
   Log[a] is first tested by the Risch structure theorem against the exponential
   and logarithmic generators already present (StructureRelation): Exp[2 x] over
   e^x becomes t^2, Exp[x/2] refines e^x to (e^(x/2))^2, Log[2 x] over Log[x]
   becomes Log[2] + t, so that the generators stay algebraically independent
   (hypothesis (T1) of Part II).  Off by default: Part II's towers are unchanged. *)
BuildTower[integrand_, x_Symbol, OptionsPattern[]] := Module[
  {expr = integrand, gens = {x}, derivs = {{1, 0}}, q = None, m = 2, Y, back = {}, T, cands, c, kind, arg,
   tnew, ap, Da, base, r, mm, g, coef, rest, u, Dbase, pos, k = 0, fpair, rad, eulerStep, gq, a2, b2, c2, alpha, w, gw, yw, Dwp,
   trigStep, rootNormalize, trigC, wSurface, g0e, y0e, rcoef, sf, noRadical, sample, record, signFix, x0, icoef, toTuple, degs,
   structQ = TrueQ[OptionValue["StructureTheorem"]], btVerbose = TrueQ[OptionValue["Verbose"]], registry = {}, stHead, rel,
   stCoeffs, stConst, stVal, stFrac, stK, stR, stD, stI, stEta, tp, stSub, Dtp, stKind, stArg,
   ownRad = <||>, ownMixed = <||>, origRad = <||>, newGen},
  (* registry: {generator, "exp" | "log", argument} for the exponential and
     logarithmic generators, their arguments in the current symbols *)
  Y = pmtFreshY[{integrand}];
  (* a new generator: ParallelMixed`t1, u1, w1, ... (pmtFreshGen), never a name
     of the integrand or of the tower so far *)
  newGen[pfx_String] := pmtFreshGen[pfx, {integrand, expr, gens, back}];
  T = Tower[gens, derivs, q, m];
  toTuple[a_] := FromY[T, a /. RadRules[q, Y, m], Y];
  (* the sample point: every sign choice in a square-root normalisation is
     made so that the formal identity holds there, i.e. on the integrand's
     real domain (a monic or "positive generators" convention is wrong on one
     side of a branch cut, and flips the sign of the whole result) *)
  x0 = SamplePoint[integrand /. PMExp -> Exp, x];        (* an integrand may hold its exponentials as PMExp *)
  sample = If[x0 === None, <||>, <|x -> x0|>];
  record[sym_, surface_] := If[Length[sample] > 0,
    With[{v = Quiet[N[surface /. sample]]},
      If[NumericQ[v] && Abs[Im[v]] < 10^-12, sample[sym] = Re[v]]];
    If[q =!= None && ! KeyExistsQ[sample, Y], With[{qv = Quiet[N[q /. sample]]}, If[NumericQ[qv], sample[Y] = qv^(1/m)]]]];
  signFix[sq_] := If[Length[sample] > 0,
    With[{v = Quiet[N[sq /. sample]]}, If[NumericQ[v] && Abs[Im[v]] < 10^-12 && Re[v] < 0, -sq, sq]], sq];
  (* Euler parametrisation: when a second radical is demanded of a conic
     y^2 = a g^2 + b g + c with a a square, substitute y = alpha g + w
     (alpha^2 = a), so that g = (w^2 - c)/(b - 2 alpha w) and y are rational
     in the new generator w and the curve disappears; the pending radical is
     then re-examined over Q(w).  The parametric form of Lemma 3.2. *)
  eulerStep[] := Module[{pt = None},
    If[m != 2, Return[False]];                       (* a conic y^2 = q only *)
    gq = SelectFirst[gens, PolynomialQ[q, #] && Exponent[q, #] == 2 && FreeQ[CoefficientList[q, #], Alternatives @@ gens] &, None];
    If[gq === None, Return[False]];
    {c2, b2, a2} = PadRight[CoefficientList[q, gq], 3];
    alpha = RationalSqrt[a2];
    (* The no-rational-point decline is decided HERE, at the top level of this
       Module: a Return[False] inside the With below exits only the With, so
       eulerStep went on with Dwp unassigned, made Dwp = Cancel[Dwp[[1]] + ...]
       self-referential, overflowed $RecursionLimit, and the integrator returned
       the unassigned local r$NNN as an "antiderivative" (Sqrt[2 x^2 + 3] /
       Sqrt[5/x^2 + 7]: y^2 = 2 g^2 + 3 has no rational point) *)
    If[alpha === None,
      pt = RationalPoint[q, gq];
      If[pt === None, Return[False]]];
    w = newGen["w"];
    If[alpha =!= None,
      (* Euler's first substitution through the point at infinity, in the form
         y = -alpha g + w, i.e. w = y + alpha g: the LARGE root, positive for
         large positive g, so that the formal normalisations Sqrt[P/w^2] =
         Sqrt[P]/w hold on the natural real domain (w = y - alpha g would be
         negative there and flip the sign of the result) *)
      gw = Cancel[(w^2 - c2)/(b2 + 2 alpha w)]; yw = Cancel[w - alpha gw];
      Dwp = TowerD[T, {alpha gq, 1}];                             (* D(y + alpha g) as a pair *)
      wSurface = Y + alpha gq,
      (* otherwise through a rational point (g0, y0): y = y0 + w (g - g0) *)
      ({g0e, y0e} = pt;
        gw = Cancel[(2 y0e w - (a2 + w^2) g0e - b2)/(a2 - w^2)]; yw = Cancel[y0e + w (gw - g0e)];
        Dwp = Pscale[1/(gq - g0e)^2, Padd[Pscale[gq - g0e, T["Dy"]], Pscale[-1, Pmul[{-y0e, 1}, derivs[[Position[gens, gq][[1, 1]]]], q]]]];
        wSurface = (Y - y0e)/(gq - g0e))];
    Dwp = Cancel[(Dwp[[1]] + Dwp[[2]] Y) /. {Y -> yw, gq -> gw}];
    derivs = Cancel[(#[[1]] + #[[2]] Y) /. {Y -> yw, gq -> gw}] & /@ derivs;
    derivs = {#, 0} & /@ derivs;
    pos = Position[gens, gq][[1, 1]];
    gens = ReplacePart[gens, pos -> w]; derivs = ReplacePart[derivs, pos -> {Dwp, 0}];
    (* earlier back rules may mention this radical's symbol Y (e.g. a generator
       Log[g + Y]): record what Y was, then retire the symbol so that a later
       radical cannot be mistaken for it *)
    AppendTo[back, Y -> Sqrt[q]];
    (* w is written through the radical's symbol Y, not Sqrt[q]: the back rule
       Y -> Sqrt[q] above then reaches it, and so does an own-radical rule for Y
       (a nested root over this conic needs the inner root on the integrand's
       branch too) *)
    AppendTo[back, w -> wSurface];
    record[w, wSurface /. Y -> Sqrt[q]]; sample = KeyDrop[sample, Y];
    (* every other root over g is rewritten in w; remember what each one was.
       Recorded as the integrand's own radical (rootNormalize below), the image
       Sqrt[R(w)] is right but fragile: R(w(x)) = x^2 - 3 exactly, which is
       negative real on a real interval -- ON the cut, where any numeric
       evaluation lands on either side (DDI multiple radicals intro 1).  The
       original Sqrt[x^2 - 3] is the same function without that hazard. *)
    With[{rads = DeleteDuplicates[Cases[{expr /. RadRules[q, Y, m]}, Power[b_, _Rational] /; ! FreeQ[b, gq], Infinity]]},
      (* kept through the symbol Y (retired below with its back rule, and its own
         rule if any), so the inner root also reads on the integrand's branch *)
      Scan[(origRad[# /. {Y -> yw, gq -> gw}] = #) &, rads]];
    expr = (expr /. RadRules[q, Y, m]) /. {Y -> yw, gq -> gw};
    registry = {#[[1]], #[[2]], (#[[3]] /. RadRules[q, Y, m]) /. {Y -> yw, gq -> gw}} & /@ registry;
    q = None; Y = pmtFreshY[{integrand, expr, gens, back}]; T = Tower[gens, derivs, q, m];
    True];
  (* rootNormalize[base, k/mr]: a rational-function base num/den, or a
     polynomial base with mr-th-power factors: num den^(mr-1) = sq^mr sf with sf
     mr-th-power-free, base^(k/mr) = sq^k sf^(k/mr) / den^k; the signs of sq
     and den are chosen at the sample point so that the identity holds for the
     principal branches (for odd mr a negative sq is moved into sf as
     (-sq)^mr (-sf), and den is made positive).  The base and the exponent are
     passed separately: Power[base, 1/2] would be evaluated before the function
     sees it (Sqrt[a/4] -> Sqrt[a]/2 leaves a Times, not a Power). *)
  rootNormalize[bs_, ex_] := Module[{mr, num, den, sfl, sq = 1, sf = 1, pure, rest, const, sqf, dsgn},
    mr = Denominator[ex];
    {num, den} = {Numerator[Together[bs]], Denominator[Together[bs]]};
    If[OddQ[mr] && signFix[den] =!= den, {num, den} = {-num, -den}];
    sfl = FactorSquareFreeList[Expand[num den^(mr - 1)]];
    Do[sq *= fc[[1]]^Quotient[fc[[2]], mr]; sf *= fc[[1]]^Mod[fc[[2]], mr], {fc, sfl}];
    const = Cancel[Expand[num den^(mr - 1)]/(sq^mr sf)];
    If[! FreeQ[const, x] || ! FreeQ[const, Alternatives @@ Join[gens, {Y}]], Return[bs^ex]];
    sqf = signFix[sq];
    If[sqf =!= sq && OddQ[mr], const = -const];
    sq = sqf;
    dsgn = If[EvenQ[mr] && signFix[den] =!= den, (-1)^Numerator[ex], 1];
    (* pure-root factors: a factor of the squarefree radicand that is itself a
       generator g, positive at the sample point, is split off as g^ex so that
       it flattens (Lemma 3.2): Sqrt[2 t (1 + t^2)] = Sqrt[2] Sqrt[t] Sqrt[1 + t^2].
       This split is branch-unsafe (Sqrt[a b] = Sqrt[a] Sqrt[b] holds only for
       a, b > 0), so it is done ONLY when it is actually needed to reduce the
       radicand to a handled curve: either a simple radical y^m = q already exists
       (q =!= None -- keeping the factor fused would demand a second radical), or
       the fused squarefree radicand is not yet a genus-0 conic (total degree >= 3
       in the generators, so pulling a linear generator factor lowers the genus, as
       in the cubic example above).  When the fused radicand is already a genus-0
       conic (total degree <= 2) it can serve directly as the simple radical
       y^2 = q; keeping it fused then makes the back-substitution y -> Sqrt[q]
       globally faithful -- e.g. Sqrt[Sqrt[x] + x] stays fused instead of splitting
       into the (x > 0)-only x^(1/4) Sqrt[1 + Sqrt[x]]. *)
    pure = 1;
    If[q === None && With[{dm = Unique["d"]}, Exponent[Expand[sf /. Thread[gens -> gens dm]], dm]] <= 2,
      rest = const sf,                 (* genus-0 conic: keep the radical fused *)
      rest = const;
      Do[If[fc[[2]] == 1 && MemberQ[gens, fc[[1]]] && signFix[fc[[1]]] === fc[[1]],
          pure *= fc[[1]]^ex, rest *= fc[[1]]^fc[[2]]],
        {fc, FactorList[sf]}]];
    sf = Expand[rest];                 (* expanded, as before the split *)
    If[FreeQ[sf, Alternatives @@ Join[gens, {Y}]], Return[Together[dsgn sq^(mr ex) sf^ex/den^(mr ex)] pure]];
    Together[dsgn sq^(mr ex)/den^(mr ex)] pure Power[sf, ex]];
  (* trigStep[a, hyper]: rewrite every (hyperbolic) trigonometric function of
     the argument a through a tangent.  With s = sin a, c = cos a the
     integrand is a rational function of s, c and radicals of such; the
     substitution s -> t r, c -> r with r^2 = 1/(1 + t^2) (t = tan a) leaves
     an even integrand rational in t; otherwise the half-angle t = tan(a/2),
     s = 2t/(1 + t^2), c = (1 - t^2)/(1 + t^2), always does.  Hyperbolic:
     t = tanh a with r^2 = 1/(1 - t^2), or t = tanh(a/2), s = 2t/(1 - t^2),
     c = (1 + t^2)/(1 - t^2).  Tangents are preferred to exponentials: they
     keep the field real and their specials 1 + t^2, 1 - t^2 are the ones
     the theory handles. *)
  trigStep[a_, hyper_] := Module[{s, c, rules, e1, tn, rr, qr, bases, ph, evenQ, redB, e2, half, Da0, Dt,
      canChange, rr2, basesS, basesC, outerS, outerC, uNew},
    s = Unique["s"]; c = Unique["c"]; tn = newGen["t"]; rr = Unique["r"];
    rules = If[! hyper,
      {Sin[a] -> s, Cos[a] -> c, Tan[a] -> s/c, Cot[a] -> c/s, Sec[a] -> 1/c, Csc[a] -> 1/s},
      {Sinh[a] -> s, Cosh[a] -> c, Tanh[a] -> s/c, Coth[a] -> c/s, Sech[a] -> 1/c, Csch[a] -> 1/s}];
    e1 = expr /. rules;
    qr = If[! hyper, 1/(1 + tn^2), 1/(1 - tn^2)];
    (* radicals whose base involves s or c: reduce the bases separately *)
    bases = DeleteDuplicates[Cases[{e1}, Power[b_, _Rational] /; ! FreeQ[b, s | c] :> b, Infinity]];
    ph = Table[Unique["b"], {Length[bases]}];
    e2 = e1 /. Thread[bases -> ph];
    redB[z_] := ToPair[(z /. {s -> tn rr, c -> rr}), rr, qr];
    (* Every reduction below is modulo r^2 = q by PolynomialRemainder, which
       holds a transcendental occurrence of r (E^(t r), from E^Sin[x]) as an
       opaque coefficient.  A pair still containing r is therefore NOT a
       reduction, and the parity it reports is meaningless: E^Sin[x] passed as
       "even" and became E^(r t), r a free symbol, in the tower t = tan x.
       Each test below also requires the pair to be free of r.
       parity rules (change of the integration variable), when the trigonometric
       functions of x carry the whole x-dependence and no tower exists yet:
         odd in sin:  F = B(cos x) sin x,  int F dx = -int B(u) du,  u = cos x
         odd in cos:  F = B(sin x) cos x,  int F dx =  int B(u) du,  u = sin x
       (hyperbolic: u = cosh x with +, u = sinh x with +).  These keep the genus
       low where the half-angle substitution would inflate it. *)
    canChange = gens === {x} && a === x && FreeQ[e1, x] && q === None;
    If[canChange,
      rr2 = Unique["r"];
      basesS = ToPair[# /. s -> rr2, rr2, If[hyper, c^2 - 1, 1 - c^2]] & /@ bases;   (* s^2 = 1 - c^2, or c^2 - 1 *)
      outerS = ToPair[e2 /. s -> rr2, rr2, If[hyper, c^2 - 1, 1 - c^2]];
      If[AllTrue[basesS, #[[2]] === 0 && FreeQ[#, rr2] &] && outerS[[1]] === 0 && FreeQ[outerS, rr2],
        uNew = newGen["u"];
        expr = (If[hyper, 1, -1] outerS[[2]] /. c -> uNew) /. Thread[ph -> (basesS[[All, 1]] /. c -> uNew)];
        gens = {uNew}; derivs = {{1, 0}}; T = Tower[gens, derivs, None, m];
        AppendTo[back, uNew -> If[hyper, Cosh[a], Cos[a]]];
        record[uNew, If[hyper, Cosh[a], Cos[a]]];
        Return[Null, Module]];
      basesC = ToPair[# /. c -> rr2, rr2, 1 + If[hyper, 1, -1] s^2] & /@ bases;   (* c^2 = 1 - s^2, or 1 + s^2 *)
      outerC = ToPair[e2 /. c -> rr2, rr2, 1 + If[hyper, 1, -1] s^2];
      If[AllTrue[basesC, #[[2]] === 0 && FreeQ[#, rr2] &] && outerC[[1]] === 0 && FreeQ[outerC, rr2],
        uNew = newGen["u"];
        expr = (outerC[[2]] /. s -> uNew) /. Thread[ph -> (basesC[[All, 1]] /. s -> uNew)];
        gens = {uNew}; derivs = {{1, 0}}; T = Tower[gens, derivs, None, m];
        AppendTo[back, uNew -> If[hyper, Sinh[a], Sin[a]]];
        record[uNew, If[hyper, Sinh[a], Sin[a]]];
        Return[Null, Module]]];
    evenQ = AllTrue[Append[redB /@ bases, redB[e2]], #[[2]] === 0 && FreeQ[#, rr] &];
    Da0 = TowerD[T, toTuple[a]];
    If[evenQ,
      (* the outer expression, with the radical bases as placeholders, reduces
         to a rational function of t; each base reduces likewise and is put
         back under its root (normalised later by sqrtNormalize) *)
      expr = redB[e2][[1]] /. MapThread[#1 -> #2 &, {ph, redB[#][[1]] & /@ bases}];
      Dt = Pscale[If[! hyper, 1 + tn^2, 1 - tn^2], Da0];
      AppendTo[back, tn -> If[! hyper, Tan[a], Tanh[a]]]; record[tn, If[! hyper, Tan[a], Tanh[a]]],
      half = If[! hyper, {s -> 2 tn/(1 + tn^2), c -> (1 - tn^2)/(1 + tn^2)}, {s -> 2 tn/(1 - tn^2), c -> (1 + tn^2)/(1 - tn^2)}];
      expr = e1 /. half;
      Dt = Pscale[If[! hyper, (1 + tn^2)/2, (1 - tn^2)/2], Da0];
      AppendTo[back, tn -> If[! hyper, Tan[a/2], Tanh[a/2]]]; record[tn, If[! hyper, Tan[a/2], Tanh[a/2]]]];
    AppendTo[gens, tn]; AppendTo[derivs, Dt];
    T = Tower[gens, derivs, q, m]];
  (* general powers a^b with a non-rational exponent are exp(b log a), held as PMExp[b Log[a]]:
     an exponent involving x (x^x, 2^x), or a base involving x with a non-rational constant
     exponent (x^Sqrt[2], x^a); Exp[b Log[a]] itself would evaluate back to a^b *)
  expr = expr /. Power[b_, e_] /; b =!= E && ! MatchQ[e, _Rational | _Integer] && (! FreeQ[e, x] || ! FreeQ[b, x]) :> PMExp[e Log[b]];
  While[True,
    (* trigonometric families first: all Sin/Cos/Sec/Csc (or hyperbolic) of one argument together *)
    trigC = Cases[{expr}, (h_[a_] /; MemberQ[Join[TrigHeads, HypHeads], h]) /; RationalFunctionQ[a /. RadRules[q, Y, m], Join[gens, {Y}]] && ! FreeQ[a, Alternatives @@ Join[gens, {Y}]], Infinity];
    If[trigC =!= {},
      With[{c0 = First[SortBy[trigC, LeafCount]]}, trigStep[c0[[1]], MemberQ[HypHeads, Head[c0]]]];
      Continue[]];
    cands = Cases[{expr}, ((h_[a_] /; MemberQ[GenHeads, h]) | Power[E, a_] | PMExp[a_] | Power[a_, _Rational]) /;
        RationalFunctionQ[a /. RadRules[q, Y, m], Join[gens, {Y}]] && ! FreeQ[a, Alternatives @@ Join[gens, {Y}]], Infinity];
    If[cands === {}, Break[]];
    c = First[SortBy[cands, LeafCount]];
    Switch[c,
      Power[E, _] | PMExp[_] | (h_[_] /; MemberQ[GenHeads, h]),
        arg = c[[If[Head[c] === Power, 2, 1]]];
        ap = toTuple[arg];
        Da = TowerD[T, ap];
        (* the Risch structure theorem: is Exp[a] or Log[a] already algebraic over
           the tower?  (Exp[2 x] over e^x, Log[x e^x] over Log[x], ...) *)
        stHead = Which[MatchQ[c, Power[E, _] | PMExp[_]], "exp", Head[c] === Log, "log", True, None];
        (* the exponential split of special/build_tower.py: the kernel merges a product
           of exponentials into one on input (E^x E^(-E^(2 x)) is E^(x - E^(2 x)), as
           _merge_exps does in the Python); the argument is split by the transcendental
           generators its terms involve (terms in x alone form one group), e^(x - t) =
           e^x e^(-t) held as PMExp factors, so that the tower does not depend on how the
           exponentials were grouped *)
        If[structQ && stHead === "exp" && Head[arg] === Plus,
          With[{grp = GatherBy[List @@ arg, Function[z, Select[Append[Rest[gens], Y], ! FreeQ[z, #] &]]]},
            If[Length[grp] > 1,
              expr = expr /. c -> Times @@ (PMExp[Total[#]] & /@ grp);
              If[btVerbose, Print["  exponential split: ", c /. PMExp -> Exp, " = ", Times @@ (HoldForm[Exp[#]] &[Total[#]] & /@ grp)]];
              Continue[]]]];
        If[structQ && stHead =!= None,
          rel = StructureRelation[T, registry, ap, Da, stHead === "log", Y];
          If[rel =!= None,
            {stCoeffs, stConst} = rel;
            stKind[kk_] := SelectFirst[registry, #[[1]] === kk &][[2]];
            stArg[kk_] := SelectFirst[registry, #[[1]] === kk &][[3]];
            If[stHead === "log",
              stVal = stConst + Total[#[[2]] If[stKind[#[[1]]] === "log", #[[1]], stArg[#[[1]]]] & /@ stCoeffs];
              expr = expr /. c -> stVal;
              If[btVerbose, Print["  structure theorem: ", c, " = ", stVal]];
              Continue[]];
            stFrac = Select[stCoeffs, stKind[#[[1]]] === "exp" && ! IntegerQ[#[[2]]] &];
            If[stFrac =!= {},
              (* refine an exponential generator: theta = theta'^d *)
              {stK, stR} = First[stFrac];
              stD = Denominator[stR];
              stI = Position[gens, stK][[1, 1]];
              stEta = stArg[stK];
              tp = newGen["t"];
              stSub = stK -> tp^stD;
              Dtp = Can[tp #/(stD stK)] & /@ derivs[[stI]];
              derivs = Table[Can[(# /. stSub)] & /@ If[j == stI, Dtp, derivs[[j]]], {j, Length[gens]}];
              gens = ReplacePart[gens, stI -> tp];
              If[q =!= None, q = Expand[q /. stSub]];
              expr = expr /. stSub;
              registry = DeleteCases[registry, {stK, _, _}];
              registry = {#[[1]], #[[2]], #[[3]] /. stSub} & /@ registry;
              AppendTo[registry, {tp, "exp", stEta/stD}];
              AppendTo[back, tp -> E^(stEta/stD)];
              record[tp, E^(If[q =!= None, (stEta/stD) /. Y -> q^(1/m), stEta/stD])];
              T = Tower[gens, derivs, q, m];
              If[btVerbose, Print["  structure theorem: ", stK, " = ", tp, "^", stD, " with ", tp, " = exp(", stEta/stD, ")"]];
              Continue[]];
            stVal = Exp[stConst] Times @@ ((If[stKind[#[[1]]] === "exp", #[[1]], stArg[#[[1]]]])^#[[2]] & /@ stCoeffs);
            expr = expr /. c -> stVal;
            If[btVerbose, Print["  structure theorem: ", c, " = ", stVal]];
            Continue[]]];
        k++; tnew = newGen["t"];
        (* primitives through a radical: the radical must be the tower's *)
        rcoef = 1; noRadical = False; icoef = 1;   (* 1/Sqrt[rad] = (1/rcoef) y/q after normalisation *)
        If[KeyExistsQ[InvRadical, Head[c]],
          rad = Together[InvRadical[Head[c]][[1]][arg] /. RadRules[q, Y, m]];
          icoef = InvRadical[Head[c]][[2]][arg];
          If[InvRadical[Head[c]][[3]] && Length[sample] > 0,    (* the derivative carries |a| *)
            With[{av = Quiet[N[(arg /. Y -> If[q === None, Y, Sqrt[q]]) /. sample]]},
              If[NumericQ[av] && Re[av] < 0, icoef = -icoef]]];
          (* normalise Sqrt[rad] = rcoef Sqrt[sf] with sf a squarefree polynomial *)
          With[{nrm = rootNormalize[rad, 1/2]},
            With[{rts = Cases[{nrm}, Power[b_, 1/2] /; ! FreeQ[b, Alternatives @@ Join[gens, {Y}]] :> b, Infinity]},
              If[rts =!= {},
                sf = First[rts]; rcoef = Cancel[nrm/Sqrt[sf]];
                If[q === None,
                  q = Expand[sf]; m = 2; T = Tower[gens, derivs, q, m]; Da = TowerD[T, ap]; expr = expr /. RadRules[q, Y, m],
                  If[Expand[sf - q] =!= 0,
                    If[eulerStep[], Continue[], Message[BuildTower::radical2, c, sf, q]; Throw[$Failed, "build"]]];
                  If[m != 2, Message[BuildTower::radical3, c, q, m]; Throw[$Failed, "build"]]],
                rcoef = nrm; noRadical = True]]]];
        AppendTo[gens, tnew];
        AppendTo[derivs, Switch[Head[c],
          Log,     TDiv[T, Da, ap],
          ArcTan | ArcCot | ArcTanh | ArcCoth,
                   TMul[T, Da, toTuple[InvRational[Head[c]][arg]]],
          ArcSin | ArcCos | ArcSinh | ArcCosh | ArcSec | ArcCsc | ArcSech | ArcCsch,
                   With[{cp = toTuple[icoef/rcoef]},
                     If[noRadical, TMul[T, Da, cp], TMul[T, TMul[T, Da, cp], {0, 1/q}]]],
          Tan,     Pscale[1 + tnew^2, Da],
          Cot,     Pscale[-(1 + tnew^2), Da],
          Tanh,    Pscale[1 - tnew^2, Da],
          Coth,    Pscale[1 - tnew^2, Da],
          ProductLog, TDiv[T, Pscale[tnew/(1 + tnew), Da], ap],          (* D W(a) = W Da / (a (1 + W)) *)
          Power | PMExp, Pscale[tnew, Da]]];
        If[structQ && stHead =!= None, AppendTo[registry, {tnew, stHead, arg}]];
        AppendTo[back, tnew -> (c /. PMExp -> Exp)];
        record[tnew, (c /. PMExp -> Exp) /. Y -> q^(1/m)];
        expr = expr /. c -> tnew,
      Power[_, _Rational],
        (* a root nested on the tower's conic y^2 = q: parametrise the conic
           FIRST.  rootNormalize would otherwise split a generator factor off
           the base (Sqrt[x (2 x + y)] -> Sqrt[x] Sqrt[2 x + y]) and flatten it
           (x = u^2), turning the conic into a quartic in u that no Euler step
           can rationalise -- and the pending root then demanded a second
           radical.  After the step everything is rational in w and the root is
           re-examined over Q(w) as the tower's single radical. *)
        If[q =!= None && ! FreeQ[c[[1]], Y] && eulerStep[], Continue[]];
        With[{nrm = rootNormalize[c[[1]], c[[2]]]},
          If[nrm =!= c,
            (* The integrand's own radical c = A sf^e (e = +-1/mr, A rational,
               signs chosen at ONE sample point) holds only where the principal
               branches agree.  Record Yown = c/A (or A/c): Yown^mr = sf EXACTLY,
               so it is a legitimate value of the formal radical, and on the
               integrand's own branch everywhere.  If it is the only source of
               this radicand, the surface is written back through it (below)
               instead of the principal sf^(1/mr) -- an answer valid for all
               complex x, not just near the sample point. *)
            (* nrm = A b1^e1 ... bn^en may carry several radicals (Sqrt[x (a^2 x^2 + b^2)]
               -> Sqrt[x] Sqrt[a^2 x^2 + b^2]).  For each j, c/(A prod_{i != j} bi^ei) is
               the integrand's own value of bj^ej with the OTHER roots principal: its
               k-th power is bj^(k ej) exactly.  Each is a separate candidate (the
               caller tries them one at a time).  Keys are radicands in the original
               variables (the plain back rules applied), so a radicand that a later
               flattening rewrites (a^2 x^2 + b^2 -> b^2 + a^2 u^4 under x = u^2)
               still finds its own root. *)
            With[{rts = DeleteDuplicates[Cases[{nrm}, Power[b_, e_Rational] /; ! FreeQ[b, Alternatives @@ Join[gens, {Y}]] :> {b, e}, {0, Infinity}]],
                  bk = Cases[back, HoldPattern[_Symbol -> _]]},
              If[rts =!= {} && MemberQ[{1, -1}, Numerator[c[[2]]]] &&
                 AllTrue[rts, MemberQ[{1, -1}, Numerator[#[[2]]]] && Denominator[#[[2]]] == Denominator[c[[2]]] &] &&
                 (Length[rts] == 1 || FreeQ[nrm, Y]),
                With[{A = Cancel[nrm/(Times @@ (Power @@@ rts))],
                      c0 = FixedPoint[Lookup[origRad, Key[#], #] &, c, 8]},
                  If[FreeQ[A, Power[_, _Rational]],
                    Do[With[{key = OwnKey[rt[[1]], bk, Denominator[c[[2]]]],
                             val = c0/(A Times @@ (Power @@@ DeleteCases[rts, rt]))},
                        With[{own = If[Numerator[rt[[2]]] == 1, val, 1/val]},
                          (* two different radicals rewritten to one radicand: their own
                             roots may sit on different branches -- keep the principal one *)
                          If[KeyExistsQ[ownRad, key] && ownRad[key] =!= own, ownMixed[key] = True];
                          ownRad[key] = own]],
                      {rt, rts}]]],
                (* a radicand rewritten from a source we cannot track *)
                Scan[(ownMixed[OwnKey[#[[1]], bk, Denominator[#[[2]]]]] = True) &, rts]]];
            expr = expr /. c -> nrm; Continue[]]];
        {base, r} = List @@ c; mm = Denominator[r];          (* the degree of this root *)
        (* flattenable root: base = coef g + rest, coef constant, rest free of g  (Lemma 3.2) *)
        g = SelectFirst[gens, PolynomialQ[base, #] && Exponent[base, #] == 1 && FreeQ[base, Y] &&
                              FreeQ[Coefficient[base, #, 1], Alternatives @@ gens] &, None];
        If[g =!= None,
          coef = Coefficient[base, g, 1]; rest = base /. g -> 0;
          u = newGen["u"];
          Dbase = TowerD[T, toTuple[base]];
          pos = Position[gens, g][[1, 1]];
          gens = ReplacePart[gens, pos -> u];
          derivs = ReplacePart[derivs, pos -> Pscale[1/(mm u^(mm - 1)), Dbase]];
          derivs = derivs /. g -> (u^mm - rest)/coef;
          registry = {#[[1]], #[[2]], #[[3]] /. g -> (u^mm - rest)/coef} & /@ registry;
          If[q =!= None, q = Expand[q /. g -> (u^mm - rest)/coef];
            If[! FreeQ[q, Y], Message[BuildTower::radicand, q]; Throw[$Failed, "build"]]];
          AppendTo[back, u -> base^(1/mm)];
          record[u, (base /. Y -> q^(1/m))^(1/mm)];
          expr = expr /. Power[base, rr_Rational] :> u^(mm rr);   (* the root itself, before g is eliminated *)
          expr = expr /. g -> (u^mm - rest)/coef,
          (* otherwise: the simple radical y^m = base *)
          If[q =!= None && Expand[base - q] =!= 0,
            If[eulerStep[], Continue[], Message[BuildTower::radicals, q, base]; Throw[$Failed, "build"]]];
          If[q =!= None,
            (* the radicand of the tower under another root base^(k/mm), mm | m *)
            If[! Divisible[m, mm], Message[BuildTower::mixedroots, m, mm, q]; Throw[$Failed, "build"]];
            expr = expr /. RadRules[q, Y, m]; Continue[]];
          If[! PolynomialQ[base, gens], Message[BuildTower::radicand, base]; Throw[$Failed, "build"]];
          (* every root of this radicand in the integrand: m = lcm of their degrees *)
          degs = DeleteDuplicates[Cases[{expr}, Power[b_, rr_Rational] /; Expand[b - base] === 0 :> Denominator[rr], Infinity]];
          m = If[Length[degs] > 1, LCM @@ degs, mm];
          If[AnyTrue[Select[FactorSquareFreeList[Expand[base]], ! FreeQ[#[[1]], Alternatives @@ gens] &], #[[2]] >= m &],
            Message[BuildTower::powerfree, base, m]; Throw[$Failed, "build"]];
          q = base;
          If[m > 2, derivs = PadRight[#, m] & /@ derivs];
          expr = expr /. RadRules[q, Y, m];
          If[Length[sample] > 0, With[{qv = Quiet[N[q /. sample]]}, If[NumericQ[qv], sample[Y] = qv^(1/m)]]]]];
    T = Tower[gens, derivs, q, m]];
  expr = expr /. RadRules[q, Y, m];
  If[! RationalFunctionQ[expr, Join[gens, {Y}]] || (q === None && ! FreeQ[expr, Y]),
    With[{fs = Cases[{expr}, h_[args___] /; ! MemberQ[{Plus, Times, Power, Rational, Complex, List}, h] && ! FreeQ[{args}, Alternatives @@ gens] :> h, Infinity]},
      If[fs =!= {}, Message[BuildTower::function, First[fs]], Message[BuildTower::residual, expr]]];
    Throw[$Failed, "build"]];
  fpair = FromY[T, expr, Y];
  If[q =!= None,
    AppendTo[back, Y -> q^(1/m)]];
  (* The integrand's own radicals: an ALTERNATIVE back-substitution, tried by
     the caller when the principal one does not verify.  Every back rule
     s -> b^(1/k) -- the simple radical Y -> q^(1/m), a flattened root
     u -> base^(1/mm), a conic's retired Y -> Sqrt[q] -- whose radicand b was
     rewritten from exactly one radical of the integrand (rootNormalize above:
     c = A b^(+-1/k), own = c/A or A/c, own^k = b exactly) gets s -> own: the
     same value of the formal root, on the integrand's own branch everywhere.
     A key reached from two different radicals, or from one we cannot track,
     keeps the principal root.  The rules are carried as inert
     OwnRadicalRule -> rule entries (OwnRadicalRule never occurs in an
     expression), so the return shape {T, fpair, back, Y} is unchanged.  Before
     v0.6102 only the top Y was covered, and only when it was the sole tracked
     radicand: a flattened root (Sqrt[2 x^2 + 3 x^2 Sqrt[x]] -> x Sqrt[2 + 3 Sqrt[x]])
     or a radical after an Euler step came back on the principal branch and the
     surface failed the gate in a region (38 DDI declines). *)
  Scan[Function[rule,
      If[MatchQ[rule[[2]], Power[_, rr_Rational /; Numerator[rr] == 1]],
        With[{key = OwnKey[rule[[2, 1]], Cases[back, HoldPattern[_Symbol -> _]], Denominator[rule[[2, 2]]]]},
          If[KeyExistsQ[ownRad, key] && ! TrueQ[ownMixed[key]],
            AppendTo[back, OwnRadicalRule -> (rule[[1]] -> ownRad[key])]]]]],
    Cases[back, HoldPattern[_Symbol -> _]]];
  {T, fpair, back, Y}];

(* ParallelIntegrateMixed[integrand, x, opts]  -- the surface entry point.
   Builds the tower with BuildTower, runs the pair form, and maps the result
   back to x with ReplaceRepeated over the back rules (generator symbols to
   their defining expressions, flattened roots to base^(1/m), Y to Sqrt[q]).
   A certificate or failure tuple is returned as is, with the same
   back-substitution applied so the prime and residue read in surface terms.
   An antiderivative is returned only once the verify-or-decline gate below
   (branchUnit) has confirmed it; there is no option to skip or weaken that
   check (the former "Verify" option, a three-point numeric spot check, was
   never read and is gone: the gate is strictly stronger).                   *)
(* VanishingDenominator[fpair, back, x]: a denominator of the pair that vanishes identically
   once the tower identifies dependent generators (1/(ArcSinh[x] - Log[x + Sqrt[x^2 + 1]])):
   zero at every rational point where it evaluates; the surface form, or None *)
VanishingDenominator[fpair_, back_, x_] := Module[{den, vals, v},
  Do[den = Denominator[Together[c]] //. back;
    vals = {};
    Do[v = Quiet[N[den /. x -> p, 30]];
      If[NumericQ[v], AppendTo[vals, Abs[v]]], {p, {1/2, 2, 1/3, 3, 3/2, 1/5}}];
    If[Length[vals] >= 2 && AllTrue[vals, # < 10^-25 &], Return[den, Module]],
    {c, fpair}];
  None];

(* XPowerReduce[f, x]: {k, g, u} when f = x^(k-1) g(x^k) syntactically (f/x^(k-1)
   mentions x only through powers x^(j k)), k = 6..2, else None.  Then
   Integrate[f, x] = G(x^k)/k with G' = g -- an exact identity, valid for all
   complex x (u = x^k is entire), and g has a radical of lower degree or a
   single radical where f looked like several. *)
XPowerReduce[f_, x_Symbol] := Catch[
  Module[{u = pmtFreshGen["u", {f}], e, rule},
    Do[
      rule = Power[x, p_Integer /; Mod[p, k] == 0] :> u^(p/k);
      e = f/x^(k - 1);
      (* only an integrand with a radical in x: a rational one (1/x -> 1/u
         -> 1/v ...) would reduce forever, and gains nothing.  With a radical
         each step divides the radicand's exponents by k, so it terminates *)
      If[!FreeQ[e, x] && !FreeQ[e, Power[b_, _Rational] /; !FreeQ[b, x]] &&
         FreeQ[e /. rule, x], Throw[{k, e /. rule, u}, "xpow"]],
      {k, {6, 5, 4, 3, 2}}];
    None], "xpow"];

(* KernelSubstitution[f, x]: {g, u, back} for a change of variable that turns a
   radical of a transcendental kernel into a simpler integrand g in u, else None:
     u = E^x        f rational in E^(k x) (k integer, hyperbolic functions
                    rewritten): g = f(u)/u
     u = Sin x      f rational in Sin x, Cos x with every radical free of Cos:
                    g = f(u, y)/y, y = Sqrt[1 - u^2] standing for Cos x
     u = Cos x      likewise, g = -f(y, u)/y with y standing for Sin x
     x = u^k        x only through roots x^(j/k) inside a transcendental
                    function (Tan[Sqrt[x]]): g = f(u^k) k u^(k-1)
     x = E^u        a radical of Log[x]: g = f(E^u) E^u
     x = Tan u      a radical of ArcTan[x]: g = f(Tan u) (1 + Tan[u]^2), Tan in
                    exponential form (the tower handles E^(2 I u) cleanly)
   back maps an antiderivative in u to one in x.  Each substitution is a
   differential-field isomorphism (D_x <-> u' D_u, u' in the image field), so
   Liouville's form transfers both ways: a certificate for g certifies f, and
   an answer for g maps to one for f -- verified by the caller with
   PossibleZeroQ over complex x.  The formal y is mapped back to Cos x (Sin x),
   never to Sqrt[1 - Sin[x]^2], so no branch is chosen. *)
(* KsubInactive[G, u, x, du]: an integral the image left unevaluated,
   Inactive[Integrate][r, u], as the integral in x, Inactive[Integrate][r du, x]
   with du = du/dx written in u (the back map then reads u, and the formal
   radical, in x).  Without it the back map substituted u in the integration
   variable itself: Inactive[Integrate][..., Sqrt[x]]. *)
KsubInactive[G_, u_, x_, du_] := G /. Inactive[Integrate][r_, u] :> Inactive[Integrate][r du, x];

KernelSubstitution[f_, x_Symbol] := Module[{u = pmtFreshGen["u", {f}], radQ, fe, g, fs, s, c, bases, yv, k, e},
  radQ[h_] := ! FreeQ[f, Power[b_, _Rational] /; ! FreeQ[b, h]];
  If[! radQ[x], Return[None]];
  (* u = E^x *)
  fe = If[FreeQ[f, Alternatives @@ HypHeads | Tanh | Coth], f, TrigToExp[f]];
  If[! FreeQ[fe, Power[E, _]] && radQ[E],
    g = fe /. Power[E, k_Integer x] :> u^k /. Power[E, x] -> u;
    If[FreeQ[g, x], Return[{g/u, u, Function[G, KsubInactive[G, u, x, u] /. u -> E^x]}]]];
  (* u = Sin x or Cos x *)
  If[! FreeQ[f, (Alternatives @@ TrigHeads | Tan | Cot)[x]],
    fs = f /. {Tan[x] -> s/c, Cot[x] -> c/s, Sec[x] -> 1/c, Csc[x] -> 1/s, Sin[x] -> s, Cos[x] -> c};
    bases = Cases[{fs}, Power[b_, _Rational] /; ! FreeQ[b, s | c] :> b, Infinity];
    yv = Sqrt[1 - u^2];
    If[FreeQ[fs, x] && bases =!= {},
      Which[
        FreeQ[bases, c],
          Return[{(fs /. {s -> u, c -> yv})/yv, u,
                  Function[G, KsubInactive[G, u, x, yv] /. Power[b_, ex_] /; Expand[b - (1 - u^2)] === 0 :> Cos[x]^(2 ex) /. u -> Sin[x]]}],
        FreeQ[bases, s],
          Return[{-(fs /. {c -> u, s -> yv})/yv, u,
                  Function[G, KsubInactive[G, u, x, -yv] /. Power[b_, ex_] /; Expand[b - (1 - u^2)] === 0 :> Sin[x]^(2 ex) /. u -> Cos[x]]}]]]];
  (* x = u^k: x inside a transcendental function, only through roots *)
  If[! FreeQ[f, h_[a_] /; MemberQ[Join[GenHeads, TrigHeads, HypHeads], h] && ! FreeQ[a, x]],
    k = LCM @@ Append[Denominator /@ Cases[{f}, Power[x, r_Rational] :> r, Infinity], 1];
    If[k > 1,
      g = f /. Power[x, r_Rational] :> u^(r k);
      If[FreeQ[g /. x -> u^k, Power[_?(! FreeQ[#, u] &), _Rational]] && FreeQ[g, Power[x, _Rational]],
        Return[{(g /. x -> u^k) k u^(k - 1), u, Function[G, KsubInactive[G, u, x, 1/(k u^(k - 1))] /. u -> x^(1/k)]}]]]];
  (* x = E^u *)
  If[radQ[Log[x]],
    g = f /. Log[x] -> u /. x -> E^u;
    If[FreeQ[g, x], Return[{g E^u, u, Function[G, KsubInactive[G, u, x, E^(-u)] /. Power[E, e_] :> x^Cancel[e/u] /; FreeQ[Cancel[e/u], u] /. u -> Log[x]]}]]];
  (* x = Tan u *)
  If[radQ[ArcTan[x]],
    g = f /. ArcTan[x] -> u /. x -> Tan[u];
    If[FreeQ[g, x],
      g = Together[(g (1 + Tan[u]^2)) /. Tan[u] -> -I (E^(2 I u) - 1)/(E^(2 I u) + 1)];
      Return[{g, u, Function[G, KsubInactive[G, u, x, (E^(2 I u) + 1)^2/(4 E^(2 I u))] /. Power[E, e_] :> ((1 + I x)/(1 - I x))^Cancel[e/(2 I u)] /; FreeQ[Cancel[e/(2 I u)], u] /. u -> ArcTan[x]]}]]];
  None];

(* ConicPowerSubstitution[f, x]: {g, w, back} when f holds a root nested over
   Sqrt[Q(x^k)], Q quadratic in X = x^k (k >= 2) -- Sqrt[x^2 + Sqrt[x^4 + 1]],
   (x^3 + Sqrt[x^6 - 1])^(1/3) -- else None.  The tower's Euler step only
   parametrises a conic in a generator; here the conic is in x^k.  Its Euler
   parameter w (y = Sqrt[Q], w = y + alpha X when alpha^2 is Q's leading
   coefficient, else w = (y - y0)/(X - X0) through a rational point) makes X and
   y rational in w, and x = t with t^k = X(w): every radical of f becomes a
   flat radical over Q(w), which the tower or the Kummer split takes.
   g = f(t, y(w)) dt/dw.  C(x, y) = C(w, t) with D_x <-> (dw/dx) D_w, so a
   certificate transfers and an answer maps back (t -> x, w -> w(x)), verified
   by the caller over complex x. *)
(* ------------------------------------------------- monomial substitutions *)
(* Changes of variable x = u^k, x = 1/w and the two-point Kummer parameter psi,
   for integrands with a root of degree >= 3 (square roots stay with the conic
   and Euler machinery, which they reach first).  Each is literal both ways, so no
   branch is chosen, and each is a differential-field isomorphism: a certificate
   for the image certifies f, and an answer maps back exactly.  The caller
   verifies the mapped answer by PossibleZeroQ over complex x. *)

(* RadNormalize[g, w]: a radicand B = w^s B0(w) with s/q an integer (q the root's
   degree) is written w^(s e) B0^e.  Returns {g', nrm}; RadNormBack reads B0^(1/q)
   as the literal B^(1/q) w^(-s/q), the same value of the formal root (both have
   q-th power B0), so the answer comes back through the integrand's own radical.
   The back replacements are evaluated Rules built from the subexpressions found:
   a RuleDelayed right-hand side lands unevaluated inside a held Function body
   (RootSum), where w would still be a Module's local symbol. *)
RadNormalize[g_, w_] := Module[{nrm = {}, h},
  h = g /. Power[b_, e_Rational] /; ! FreeQ[b, w] :> Module[{B = Together[b], sh, B0},
      sh = Exponent[Numerator[B], w, Min] - Exponent[Denominator[B], w, Min];
      B0 = Together[B w^(-sh)];
      If[sh =!= 0 && IntegerQ[sh/Denominator[e]],
        AppendTo[nrm, {B0, Denominator[e], b, sh}]; w^(sh e) Power[B0, e],
        Power[b, e]]];
  {h, DeleteDuplicates[nrm]}];
RadNormBack[G_, nrm_, w_] := Module[{H = G, pw},
  Do[With[{B0 = n[[1]], q = n[[2]], bl = n[[3]], sh = n[[4]]},
      pw = DeleteDuplicates[Cases[{H}, Power[bb_, e_Rational] /; ! FreeQ[bb, w] && Together[bb - B0] === 0, {0, Infinity}]];
      H = H /. Thread[pw -> ((Power[bl, 1/q] w^(-sh/q))^(#[[2]] q) & /@ pw)]],
    {n, nrm}];
  H];

(* TwoPointKummer[f, x]: f = R(x) P, P a product of radicals with
   P^q = c (x - al)^n1 (x - be)^n2 prod (x - ga)^(q m), n1 + n2 = q r,
   gcd(n1, q) = 1, all over Q(params): a curve with two branch points, so genus 0.
   With Q = P/((x - be)^r prod (x - ga)^m), M = (x - al)/(x - be) and
   u n1 + v q = 1, psi = Q^u M^v has psi^q = c^u M, and Q = c^v psi^n1 exactly
   (Q^q = c M^n1), so x = (al - be M)/(1 - M) and P are rational in psi.
   (a/x + b)^(1/3) (c/x + d)^(2/3), (a x^4 + b x^3)^(1/4), and after x = u^k
   (a u + b)^(2/3)/(c u + d)^(2/3).  One finite branch point is the same
   with the other at infinity: P^q = c (x - al)^n1 prod (x - ga)^(q m) takes
   M = x - al, so 1/(u^5 (a + b u)^(2/3)) becomes rational.  None otherwise. *)
TwoPointKummer[f_, x_Symbol] := Catch[Module[{psi = pmtFreshGen["p", {f}], fac, rad, R, q, Plit, nd, c = 1, lin = <||>, S,
    al, be, n1, n2, r, rest, uv, M, X, Ppsi, g, one},
  fac = If[Head[f] === Times, List @@ f, {f}];
  rad = Select[fac, MatchQ[#, Power[b_, e_Rational] /; ! FreeQ[b, x]] &];
  If[rad === {}, Throw[None, "tpk"]];
  R = Times @@ Select[fac, ! MatchQ[#, Power[b_, e_Rational] /; ! FreeQ[b, x]] &];
  If[! RationalFunctionQ[R, {x}], Throw[None, "tpk"]];
  q = LCM @@ (Denominator[#[[2]]] & /@ rad);
  If[q < 3, Throw[None, "tpk"]];
  Plit = Times @@ rad;
  nd = Together[Times @@ (#[[1]]^(#[[2]] q) & /@ rad)];
  If[! RationalFunctionQ[nd, {x}], Throw[None, "tpk"]];
  Do[With[{part = ps[[1]], sg = ps[[2]]},
      Do[With[{p = pm[[1]], m = sg pm[[2]]},
          Which[FreeQ[p, x], c = c p^m,
            PolynomialQ[p, x] && Exponent[p, x] == 1,
              With[{lc = Coefficient[p, x, 1]},
                c = c lc^m;
                With[{rt = Together[-(p /. x -> 0)/lc]}, lin[rt] = Lookup[lin, Key[rt], 0] + m]],
            True, Throw[None, "tpk"]]],
        {pm, FactorList[part]}]],
    {ps, {{Numerator[nd], 1}, {Denominator[nd], -1}}}];
  S = Select[Normal[lin], Mod[#[[2]], q] != 0 &];
  one = Length[S] == 1;
  If[! MemberQ[{1, 2}, Length[S]], Throw[None, "tpk"]];
  If[one, {{al, n1}} = List @@@ S; r = 0,
    {{al, n1}, {be, n2}} = List @@@ S;
    If[Mod[n1 + n2, q] != 0, Throw[None, "tpk"]];
    r = (n1 + n2)/q];
  If[GCD[n1, q] != 1, Throw[None, "tpk"]];
  rest = Times @@ ((x - #[[1]])^(#[[2]]/q) & /@ (List @@@ Select[Normal[lin], Mod[#[[2]], q] == 0 &]));
  uv = ExtendedGCD[n1, q][[2]];                       (* u n1 + v q = 1 *)
  M = psi^q c^(-uv[[1]]);
  X = If[one, al + M, Together[(al - be M)/(1 - M)]];
  Ppsi = c^uv[[2]] psi^n1 If[one, 1, (X - be)^r] (rest /. x -> X);
  g = Together[(R /. x -> X) Ppsi D[X, psi]];
  (* the rational part of an answer in psi is combined into one fraction before
     psi is replaced: each term would otherwise carry its own copy of the radical
     expression for psi, and the PossibleZeroQ gate pays for every copy (for
     (a x^(1/3) + b)^(5/3)/(c x^(1/3) + d)^(2/3), a 41k-leaf residual and 39 s,
     against 14k and 13 s) *)
  With[{psix = If[one, (Plit/rest)^uv[[1]] (x - al)^uv[[2]],
                  (Plit/((x - be)^r rest))^uv[[1]] ((x - al)/(x - be))^uv[[2]]]},
    {g, psi, Function[G, With[{ts = If[Head[G] === Plus, List @@ G, {G}]},
       (Together[Total[Select[ts, FreeQ[#, Log | ArcTan | ArcTanh | RootSum | Function] &]]] +
        Total[Select[ts, ! FreeQ[#, Log | ArcTan | ArcTanh | RootSum | Function] &]]) /. psi -> psix]]}]], "tpk"];

(* MonomialSubstitution[f, x]: x = u^k when a power x^(p/k) sits inside a radicand
   (x^(p/k) -> u^p exactly: the principal x^(p/k) is (x^(1/k))^p), then the
   two-point Kummer parameter, the reduction by u = w^k, or x = 1/w -- a binomial
   radical of Chebyshev's third kind is a linear (or x^k-reducible) one at the
   other end of the line: (a x^4 + b x^3)^(1/4) -> (a + b w)^(1/4)/w^3,
   x^4/(a x^4 + b)^(5/4) -> w^3 g(w^4).  Returns {g, var, back} or None. *)
MonomialSubstitution[f_, x_Symbol] := Catch[Module[{own, k, u, f1, v, n1, b1, rads, tk, w, g, n2, b2, done, doneR, tidy, monoQ},
  If[FreeQ[f, Power[b_, e_Rational] /; ! FreeQ[b, x] && Denominator[e] >= 3], Throw[None, "ms"]];
  If[XPowerReduce[f, x] =!= None, Throw[None, "ms"]];
  own = Cases[{f}, Power[b0_, _Rational] /; ! FreeQ[b0, x] :> b0, {0, Infinity}];
  (* radicands back in f's own spelling: Together-equal bases are the same value *)
  tidy = Function[H, With[{pw = DeleteDuplicates[Cases[{H}, Power[bb_, e_Rational] /; ! FreeQ[bb, x] && AnyTrue[own, Function[o, Together[o - bb] === 0]], {0, Infinity}]]},
    H /. Thread[pw -> (Power[SelectFirst[own, Function[o, Together[o - #[[1]]] === 0]], #[[2]]] & /@ pw)]]];
  done[g0_, var_, bk_] := Throw[{g0, var, Function[G, tidy[bk[G]]]}, "ms"];
  (* an image u = var^j reduces is handed on reduced and, where the reduced
     radical has one or two branch points, rational: the caller's own path
     would otherwise meet 1/(u^5 (a + b u)^(2/3)) with the substitutions off *)
  doneR[g0_, var_, bk_] := With[{xr = XPowerReduce[g0, var]},
    If[xr =!= None, With[{tk2 = TwoPointKummer[xr[[2]], xr[[3]]]},
      If[tk2 =!= None, done[tk2[[1]]/xr[[1]], tk2[[2]],
        Function[G, bk[tk2[[3]][G] /. xr[[3]] -> var^xr[[1]]]]]]]];
    done[g0, var, bk]];
  (* stage 1: x = u^k *)
  k = LCM @@ Prepend[Cases[{f}, Power[x, e_Rational] :> Denominator[e], {0, Infinity}], 1];
  If[k > 1,
    u = pmtFreshGen["u", {f}];
    {f1, n1} = RadNormalize[(f /. Power[x, e_Rational] :> u^(e k) /. x -> u^k) k u^(k - 1), u];
    v = u; b1 = With[{xr = x^(1/k)}, Function[G, RadNormBack[G, n1, u] /. u -> xr]],
    f1 = f; v = x; b1 = Identity];
  rads = DeleteDuplicates[Cases[{f1}, Power[b_, e_Rational] /; ! FreeQ[b, v] :> Together[b], {0, Infinity}]];
  If[rads === {} || ! AllTrue[rads, RationalFunctionQ[#, {v}] &], Throw[None, "ms"]];
  tk = TwoPointKummer[f1, v];
  If[tk =!= None, done[tk[[1]], tk[[2]], Function[G, b1[tk[[3]][G]]]]];
  If[k > 1 && XPowerReduce[f1, v] =!= None, doneR[f1, v, b1]];
  (* stage 2: v = 1/w *)
  w = pmtFreshGen["w", {f}];
  {g, n2} = RadNormalize[(f1 /. v -> 1/w) (-1/w^2), w];
  b2 = Function[G, RadNormBack[G, n2, w] /. w -> 1/v];
  tk = TwoPointKummer[g, w];
  If[tk =!= None, done[tk[[1]], tk[[2]], Function[G, b1[b2[tk[[3]][G]]]]]];
  monoQ = AnyTrue[rads, Function[b, With[{nd = {Numerator[b], Denominator[b]}},
            AnyTrue[nd, Exponent[#, v] >= 1 && (# /. v -> 0) === 0 &] || Exponent[nd[[2]], v] >= 1 && Exponent[nd[[1]], v] <= Exponent[nd[[2]], v]]]];
  If[monoQ || XPowerReduce[Together[g], w] =!= None, doneR[Together[g], w, Function[G, b1[b2[G]]]]];
  None], "ms"];

ConicPowerSubstitution[f_, x_Symbol] := Module[{cands, b, k, X = Unique["X"], Q, c0, c1, c2, alpha, pt, w = pmtFreshGen["w", {f}],
    Xw, yw, t, g, wx, own},
  cands = DeleteDuplicates[Cases[{f}, Power[b_, e_Rational] /; Denominator[e] == 2 && PolynomialQ[b, x] &&
      ! FreeQ[f, Power[B_, _Rational] /; ! FreeQ[B, Power[b, e]]] :> b, Infinity]];
  Do[
    k = Exponent[b, x]/2;      (* Q quadratic in X = x^k: every exponent a multiple of k *)
    If[! IntegerQ[k] || k < 2 || ! AllTrue[Exponent[#, x] & /@ If[Head[Expand[b]] === Plus, List @@ Expand[b], {Expand[b]}], Divisible[#, k] &],
      Continue[]];
    Q = Expand[b] /. x -> X^(1/k);
    If[! PolynomialQ[Q, X] || Exponent[Q, X] != 2, Continue[]];
    {c0, c1, c2} = PadRight[CoefficientList[Q, X], 3];
    alpha = RationalSqrt[c2];
    pt = If[alpha === None, RationalPoint[Q, X], None];
    If[alpha === None && pt === None, Continue[]];
    own = Sqrt[b];
    If[alpha =!= None,
      Xw = Together[(w^2 - c0)/(c1 + 2 alpha w)]; yw = Together[w - alpha Xw]; wx = own + alpha x^k,
      Xw = Together[(2 pt[[2]] w - (c2 + w^2) pt[[1]] - c1)/(c2 - w^2)]; yw = Together[pt[[2]] + w (Xw - pt[[1]])];
      wx = (own - pt[[2]])/(x^k - pt[[1]])];
    t = Power[Xw, 1/k];
    g = (f /. Power[bb_, e_] /; Expand[bb - b] === 0 :> yw^(2 e)) /. x -> t;
    If[! FreeQ[g, x], Continue[]];
    (* The back map reads t = Xw^(1/k) as x (Xw(w(x)) = x^k, and x is the
       branch of its k-th root the integrand means).  It must recognise every
       spelling of a power of Xw the image integrator may return, not only Xw
       itself: a presentation pass that tidies numeric content writes Xw^e as
       r^(-e) (r Xw)^e -- Trager's answer for (x^3 + Sqrt[x^6 - 1])^(1/3)
       carries ((1 + w^2)/w)^(1/3) = (2 Xw)^(1/3) since v0.7067 -- and a power
       left unmapped becomes the principal root of 2 x^3 after w -> w(x), which
       is not 2^(1/3) x off one sector (residual -0.91 at x = -13/10 + 2 I/3).
       For a positive rational r, (r Xw)^e = r^e Xw^e on the principal branch,
       so the power is r^e x^(e k).  The caller verifies the result. *)
    Return[{g D[t, w], w,
      Function[G, (G /. Power[bb_, e_Rational] /; With[{r = Together[bb/Xw]}, MatchQ[r, _Integer | _Rational] && r > 0] :>
          Together[bb/Xw]^e x^(e k)) /. w -> wx]}, Module],
    {b, cands}];
  None];

(* ---------------------------------------------- products of flat radicals *)
(* the integrators a Kummer piece (one radical) is offered to: Trager first --
   complete for a radical over Q, it decides the pieces whose curves this
   method cannot certify (m >= 3 needs a non-torsion certificate it lacks) --
   then this method.  The package worker is called directly (loaded at most
   once): the Integrate`Trager surface declines inside another method's time
   region. *)
(* the rational integrator, as a Kummer-style integrator for a rational image *)
RationalImageIntegrate[x_] := Function[h, With[{r = Quiet[Integrate[h, x, Method -> "BronsteinRational"]]},
  If[FreeQ[r, Integrate], r, {"failed", "rational integration declined"}]]];

(* With symbolic parameters, this method is offered the piece first, for at most
   pmtParamFirstBudget seconds, and Trager only after it: where this method
   answers quickly its answer is the compact one (Trager's over Q(a) renders a
   cube root of 2 + a as (-(-54 - 27 a)^-1)^(1/3) inside a RootSum: 114 -> 257
   leaves on 2/(2 + a + E^(2 x))^(1/3)), and where it does not, it hangs (30 s
   timeouts that Trager answers in 1-3 s).  Benchmark 258. *)
pmtParamFirstBudget = 3;

pmtParamLogCombine::usage = "pmtParamLogCombine[F, x] is, for an answer F with symbolic parameters, F with its logarithms and arctangents gathered by argument (Trager's tragerLogCombine) when that is smaller, else F. Presentation only; the caller verifies.";
pmtParamLogCombine[F_, x_Symbol] := If[!TrueQ[LoadModule["trager/Trager.m"]] || Trager`Private`tragerParamsOf[F, x] === {}, F,
  With[{c = Quiet[Internal`CPUTimeConstrained[Trager`Private`tragerLogCombine[F, x], 5, F]]}, If[LeafCount[c] < LeafCount[F], c, F]]];

(* ---------------------------------------------------------------- presentation
   Two presentation passes for a verified answer; neither changes what is
   integrated, and the second is accepted only on the same evidence as the
   answer itself (PossibleZeroQ of D[G, x] - f with x complex).

   pmtLogMerge[e, vars]: the logarithms of e gathered PowerExpand-free.  A term
   c Log[k P1^n1 ... Pr^nr] (k a positive rational, c free of vars) whose every
   non-constant factor Pi is the argument of a standalone Log[Pi] of e becomes
   c (n1 Log[P1] + ... + nr Log[Pr]), and a positive rational factor k of any
   Log argument is dropped.  The logarithmic derivative is a homomorphism, so
   D[e] is unchanged identically (the constants Log[k] and the multiples of 2 Pi I
   dropped are locally constant); and since Log[Pi] is already present, the
   merged form is real wherever e was.  The m = 3 pair form of y/(x - 1) on
   y^3 = x^2 (x - 1) had -1/3 Log[x] - 1/6 Log[1/3 x^2]: now -2/3 Log[x]. *)
pmtLogMerge[e_, vars_List] := Module[{V = Alternatives @@ vars, terms, split, keys, keyOf, out = {}, cl, u, t, fl, k, ok, acc},
  If[FreeQ[e, Log] || Head[e] =!= Plus, Return[e]];
  terms = List @@ e;
  split[tt_] := Which[
    MatchQ[tt, Log[_]], {1, tt[[1]]},
    Head[tt] === Times && Count[List @@ tt, Log[_]] == 1,
      With[{lg = SelectFirst[List @@ tt, MatchQ[#, Log[_]] &]},
        If[FreeQ[tt/lg, V], {tt/lg, lg[[1]]}, None]],
    True, None];
  keys = DeleteDuplicates[Select[Cases[split /@ terms, {_, a_} :> a],
    PolynomialQ[#, vars] && ! FreeQ[#, V] &&
      With[{f0 = Select[Rest[FactorList[#]], ! FreeQ[#[[1]], V] &]}, Length[f0] == 1 && f0[[1, 2]] == 1] &]];
  keyOf[p_] := SelectFirst[keys, Expand[# - p] === 0 &, None];
  Do[cl = split[tt];
    If[cl === None, AppendTo[out, tt]; Continue[]];
    {k, u} = cl;
    t = Together[u];
    ok = False;
    If[PolynomialQ[Numerator[t], vars] && PolynomialQ[Denominator[t], vars] && keyOf[t] === None,
      fl = Join[{#[[1]], #[[2]]} & /@ FactorList[Numerator[t]], {#[[1]], -#[[2]]} & /@ FactorList[Denominator[t]]];
      With[{cst = Times @@ (#[[1]]^#[[2]] & /@ Select[fl, FreeQ[#[[1]], V] &]),
            nc = Select[fl, ! FreeQ[#[[1]], V] &]},
        If[nc =!= {} && MatchQ[cst, _Integer | _Rational] && cst > 0 && AllTrue[nc, keyOf[#[[1]]] =!= None &],
          acc = Total[(k #[[2]] Log[keyOf[#[[1]]]]) & /@ nc];
          AppendTo[out, acc]; ok = True]]];
    If[! ok, AppendTo[out, If[Head[u] === Times && MatchQ[First[u], _Integer | _Rational] && First[u] > 0,
                             k Log[u/First[u]], tt]]],
    {tt, terms}];
  Total[out]];

(* pmtRadicalPresent[F, f, x]: an antiderivative F of f carrying ONE square root
   Sqrt[q] (q a polynomial in x) and no transcendental function other than Log,
   ArcTan and ArcTanh, written in x and y = Sqrt[q]:
   - the algebraic part reduced modulo y^2 = q and Together-ed, so a rational
     function of the conic parameter w = (y - y0)/(x - x0) (ConicToLine) becomes
     (a + b y)/d -- -x (2 + x^2)/(1 + x^2)^(3/2) for (x^2 - 2)/(x^2 + 1)^(5/2);
   - every Log argument reduced the same way, its y-free denominator split off,
     and a pair c Log[u] - c Log[v] whose quotient is u conj(v)/N(v) with
     N(u conj(v)) a constant times N(v)^2 (always so for v a multiple of
     conj(u)) written c ArcTanh[D y/C] (u conj(v) = C + D y), up to a constant;
     c Log[u] + c Log[v] with y-free product u v becomes c Log[u v];
   - the hyperbolic arctangents oriented by Trager`RealArcTanhForm (real wherever
     f is), the logs merged (pmtLogMerge).
   Kept only when G verifies (PossibleZeroQ[D[G, x] - f], x complex), is real at
   every real sample where F was, and is smaller or real at more samples;
   otherwise F. *)
pmtRadicalPresent[F_, f_, x_Symbol] := Module[{rads, q, Y, toY, redY, ratY, halve, terms, alg = 0, logs = {}, other = 0,
    outL = 0, used, i, j, a, b, d, g, C0, D0, Nj, ci, cj, G, pts, imF, imG, okReal, nrF, nrG, tt, lg, k},
  rads = DeleteDuplicates[Expand /@ Cases[{F}, Power[bb_, ee_Rational] /; Denominator[ee] == 2 && ! FreeQ[bb, x] :> bb, {0, Infinity}]];
  If[Length[rads] != 1, Return[F]];
  q = rads[[1]];
  If[! PolynomialQ[q, x] || Exponent[q, x] < 1 || ! FreeQ[q, _Complex], Return[F]];
  If[! FreeQ[f, _Complex] || ! FreeQ[F, _Complex], Return[F]];
  (* only algebraic functions, Log, ArcTan and ArcTanh of x *)
  If[! FreeQ[F /. {Log[_] -> 1, ArcTan[_] -> 1, ArcTanh[_] -> 1}, (h_Symbol)[___] /; ! MemberQ[{Plus, Times, Power, Rational, Complex}, h]],
    Return[F]];
  Y = Unique["Y"];
  toY[e_] := e /. Power[bb_, ee_Rational] /; Denominator[ee] == 2 && Expand[bb - q] === 0 :> Y^(2 ee);
  redY[p_] := PolynomialRemainder[Expand[p], Y^2 - q, Y];
  (* e = (a + b Y)/d with a, b, d polynomials in x (Y free of the denominator) *)
  ratY[e_] := Module[{t = Together[toY[e]], n, dd, d0, d1, n2},
    n = redY[Numerator[t]]; dd = redY[Denominator[t]];
    If[! PolynomialQ[n, {x, Y}] || ! PolynomialQ[dd, {x, Y}], Return[None, Module]];
    d0 = Coefficient[dd, Y, 0]; d1 = Coefficient[dd, Y, 1];
    n2 = redY[Expand[n (d0 - d1 Y)]];
    {Coefficient[n2, Y, 0], Coefficient[n2, Y, 1], Expand[d0^2 - d1^2 q]}];
  (* ArcTanh[t], t = D y/C with C^2 - D^2 q = k N^2: when k is a rational square,
     1 - t^2 = (Sqrt[k] N/C)^2 and ArcTanh[t] = 2 ArcTanh[s], s = (C -+ Sqrt[k] N)/(D y),
     taken when s reduces to b y/d (the undoubled argument: x/(Sqrt[2] Sqrt[1 + x^2]),
     not 2 Sqrt[2] x Sqrt[1 + x^2]/(2 + 3 x^2)) *)
  halve[c0_, d0_, nj_, kk_] := Module[{sk = Sqrt[kk], r},
    If[MatchQ[sk, _Integer | _Rational],
      Do[r = ratY[(c0 - sg sk nj)/(d0 Y)];
        If[r =!= None && r[[1]] === 0 && r[[2]] =!= 0, Return[2 ArcTanh[Cancel[r[[2]] Y/r[[3]]]], Module]],
        {sg, {1, -1}}]];
    ArcTanh[Cancel[d0 Y/c0]]];
  terms = If[Head[F] === Plus, List @@ F, {F}];
  Do[lg = Cases[{tt}, Log[_] | ArcTan[_] | ArcTanh[_], {0, Infinity}];
    Which[
      lg === {}, alg += tt,
      Length[lg] == 1 && MatchQ[lg[[1]], Log[_]] && FreeQ[k = Together[tt/lg[[1]]], x],
        With[{r = ratY[lg[[1, 1]]]},
          If[r === None, other += tt; Continue[]];
          {a, b, d} = r;
          other -= k Log[d];
          If[b === 0, other += k Log[a]; Continue[]];
          g = PolynomialGCD[a, b];
          If[! FreeQ[g, x], other += k Log[g]; a = Cancel[a/g]; b = Cancel[b/g]];
          AppendTo[logs, {k, a, b}]],
      True, other += tt],
    {tt, terms}];
  (* the algebraic part *)
  With[{r = ratY[alg]},
    If[r === None, Return[F, Module]];
    alg = Cancel[r[[1]]/r[[3]]] + Factor[Cancel[r[[2]]/r[[3]]]] Sqrt[q]];
  (* the pairs *)
  used = ConstantArray[False, Length[logs]];
  Do[If[used[[i]], Continue[]];
    Do[If[used[[i]] || used[[j]], Continue[]];
      {ci, a, b} = logs[[i]]; cj = logs[[j, 1]];
      Which[
        Together[ci + cj] === 0,
          (* conj(u_i) a constant multiple of u_j: 2 ci ArcTanh[b y/a] *)
          If[Expand[a logs[[j, 3]] + b logs[[j, 2]]] === 0 && FreeQ[Together[logs[[j, 2]]/a], x],
            outL += 2 ci ArcTanh[Cancel[b Y/a]]; used[[i]] = used[[j]] = True; Continue[]];
          {C0, D0} = With[{p = redY[Expand[(a + b Y) (logs[[j, 2]] - logs[[j, 3]] Y)]]}, {Coefficient[p, Y, 0], Coefficient[p, Y, 1]}];
          Nj = Expand[logs[[j, 2]]^2 - logs[[j, 3]]^2 q];
          If[C0 =!= 0 && D0 =!= 0 && Nj =!= 0 && With[{rr = Together[(C0^2 - D0^2 q)/Nj^2]}, FreeQ[rr, x] && rr =!= 0],
            outL += ci halve[C0, D0, Nj, Together[(C0^2 - D0^2 q)/Nj^2]]; used[[i]] = used[[j]] = True],
        Together[ci - cj] === 0,
          With[{p = redY[Expand[(a + b Y) (logs[[j, 2]] + logs[[j, 3]] Y)]]},
            If[Coefficient[p, Y, 1] === 0, outL += ci Log[Factor[p]]; used[[i]] = used[[j]] = True]]],
      {j, i + 1, Length[logs]}],
    {i, Length[logs]}];
  Do[If[! used[[i]], outL += logs[[i, 1]] Log[logs[[i, 2]] + logs[[i, 3]] Y]], {i, Length[logs]}];
  G = alg + ((outL + other) /. Y -> Sqrt[q]);
  G = pmtLogMerge[G, {x}];
  If[! FreeQ[G, ArcTanh] && TrueQ[LoadModule["trager/Trager.m"]], G = Trager`RealArcTanhForm[f, G, x]];
  If[G === F || ! TrueQ[Quiet[PossibleZeroQ[D[G, x] - f, Assumptions -> Element[x, Complexes]]]], Return[F]];
  (* realness at real samples where f is real and finite *)
  pts = Select[Range[-41, 41]/8 + 1/97, With[{v = Quiet[N[f /. x -> #]]}, NumericQ[v] && Abs[Im[v]] < 10^-10 && Abs[v] < 10^8] &];
  imF = Quiet[Abs[Im[N[F /. x -> #]]]] & /@ pts;
  imG = Quiet[Abs[Im[N[G /. x -> #]]]] & /@ pts;
  If[! AllTrue[Join[imF, imG], NumericQ], Return[F]];
  okReal = And @@ MapThread[! (#1 < 10^-8) || #2 < 10^-8 &, {imF, imG}];
  nrF = Count[imF, v_ /; v < 10^-8]; nrG = Count[imG, v_ /; v < 10^-8];
  If[okReal && (LeafCount[G] < LeafCount[F] || nrG > nrF), G, F]];

kummerIntegrators[x_, opts___] := {
  pmdAttempt["Trager", Function[h, If[TrueQ[LoadModule["trager/Trager.m"]],
    (* symbolic parameters: Trager answers over Q(a) (Phase 4.4); this method
       takes them when the cascade admits parameters at the Trager stage
       (Integrate`$CascadeParameters True or a list naming "Trager") *)
    With[{params = Trager`Private`tragerParamsOf[h, x] =!= {}},
    If[params &&
       !With[{cp = Integrate`$CascadeParameters}, TrueQ[cp] || (ListQ[cp] && MemberQ[cp, "Trager"])],
      {"failed", "Trager: symbolic parameters not admitted (Integrate`$CascadeParameters)"},
    With[{quick = If[params, Internal`CPUTimeConstrained[ParallelIntegrateMixed[h, x, opts], pmtParamFirstBudget, $Aborted], $Aborted]},
    If[quick =!= $Aborted && ! MatchQ[quick, {"failed", ___}] && FreeQ[quick, ParallelIntegrateMixed], quick,
    (* Trager's "implementation incomplete" proves nothing: inside this method's
       protocol it is a plain {"failed", ...} (callers test for "failed") *)
    Replace[Quiet[Trager`TragerIntegrate[h, x, "Trager"]],
      {"implementation incomplete", why_String} :> {"failed", "Trager: implementation incomplete (" <> why <> ")"}]]]]],
    {"failed", "Trager unavailable"}]]],
  (* Trager has just been tried on h: the surface entry does not consult it again *)
  pmdAttempt["ParallelMixedTower", Function[h, Block[{$pmtTragerConsulted = True}, ParallelIntegrateMixed[h, x, opts]]]]};

pmtGeneratorCount::usage = "pmtGeneratorCount[f, x] counts the transcendental generators the kernels of f need, an upper bound: logarithms by argument; exponentials, circular and hyperbolic functions by argument up to a RATIONAL factor (not a Gaussian one) (E^x and E^(-x), Sin[x] and Cos[x], Sin[2 x] and Cos[x] share one generator); every inverse circular or hyperbolic function and every other kernel counts once.";
pmtGeneratorCount[f_, x_Symbol] := Module[{logs, expo, trig, inv, groups},
  logs = DeleteDuplicates[Cases[{f}, Log[a_] /; ! FreeQ[a, x] :> Together[a], Infinity]];
  expo = Cases[{f}, (Power[E, a_] | Exp[a_]) /; ! FreeQ[a, x] :> a, Infinity];
  trig = Cases[{f}, (Sin | Cos | Tan | Cot | Sec | Csc | Sinh | Cosh | Tanh | Coth | Sech | Csch)[a_] /; ! FreeQ[a, x] :> {"t", a}, Infinity];
  inv = DeleteDuplicates[Cases[{f}, (h : (ArcSin | ArcCos | ArcTan | ArcCot | ArcSec | ArcCsc | ArcSinh | ArcCosh | ArcTanh | ArcCoth | ArcSech | ArcCsch))[a_] /; ! FreeQ[a, x], Infinity]];
  (* Gather with a test function is not implemented (core gap G-core-7): the
     groups are counted by hand -- one representative per class *)
  groups = Fold[Function[{reps, k},
      (* one generator only for a RATIONAL ratio of exponents: E^(2 x) and
         E^(I x) are independent (the ratio -2 I is a number, not a rational) *)
      If[AnyTrue[reps, #[[1]] === k[[1]] && MatchQ[Together[#[[2]]/k[[2]]], _Integer | _Rational] &&
           Together[#[[2]]/k[[2]]] =!= 0 &],
        reps, Append[reps, k]]], {}, Join[{"e", #} & /@ expo, trig]];
  Length[logs] + Length[groups] + Length[inv]];

pmtConfirmCertificate::usage = "pmtConfirmCertificate[f, x, r] passes the result r of the surface integrator through unless it is a non-elementarity certificate; a certificate stands only when an independent decider confirms it -- Risch`ElementaryIntegralQ[f, x] === False for a radical-free f, a certificate of Integrate`Bronstein[f, x] otherwise -- and becomes {\"failed\", ...} otherwise. The tower builder does not prove its generators independent (adversarial review 2026-11-14: E^((2+I) x) beside E^(2 x) and E^(I x), E^x beside a flattened Sqrt[E^x + 1], and x^(x-1) beside x^x on a rebuilt tower each gave a false certificate); both deciders treat a dependent tower as undecided.";
(* the reason of the failure tuple for a residue divisor that was neither realised
   nor certified non-torsion (the internal status of AnalyseSteps) *)
pmtTorsionReason = "torsion divisor not realised (torsion orders are computed with one place at infinity on elliptic cubic models (order <= 24) and on y^2 = q, deg q odd (order <= 12), and no non-torsion certificate applies)";
pmtConfirmCertificate[f_, x_Symbol, r_] := Module[{c, ks},
  (* the status protocol of the surface entry is: an antiderivative,
     {"not elementary", ...} or {"failed", reason, ...}; the internal torsion
     status (an elementary input whose torsion divisor is not realised) is a
     failure of this implementation, so it leaves as one *)
  If[MatchQ[r, {"needs torsion realisation (milestone iii)", ___}],
    Return[{"failed", pmtTorsionReason, Rest[r]}]];
  If[! MatchQ[r, {"not elementary", ___}], Return[r]];
  (* radical constants: the arithmetic over Q is not exact for them (Phase 4.3,
     review: 1/(Sqrt[2] + x^2)^(3/2) was certified) -- no certificate *)
  If[! FreeQ[f, Power[b_, q_Rational] /; NumberQ[b]],
    Return[{"failed", "non-elementarity over a number-field constant field is not yet certified", Rest[r]}]];
  (* at most one Log/Exp kernel: the tower has one transcendental generator
     (a flattened radical replaces the kernel it is over), so there is no
     relation between generators to miss; every false certificate the review
     found had several (1/(x Log[x + Sqrt[x^2 + 1]]) keeps its own) *)
  If[pmtGeneratorCount[f, x] <= 1, pmtVerbose[1, "certificate stands (at most one transcendental kernel: no relation to miss)"]; Return[r]];
  c = If[FreeQ[f, Power[b_, _Rational] /; ! FreeQ[b, x]],
    Quiet[Risch`ElementaryIntegralQ[f, x]] === False,
    (* the package function directly: Integrate`Bronstein inside this stage
       meets the integrator's recursion guard; load the package if needed *)
    (If[Head[Bronstein`BronsteinIntegrate[1, x]] === Bronstein`BronsteinIntegrate,
       Quiet[Integrate[x, x, Method -> "Bronstein"]]];
     MatchQ[Quiet[Bronstein`BronsteinIntegrate[f, x]], {"not elementary", ___}])];
  pmtVerbose[1, "certificate confirmation by an independent decider (Risch`ElementaryIntegralQ / Bronstein)", "confirmed" -> c];
  If[c, r, {"failed", "non-elementarity not independently confirmed (tower generators not proven independent)", Rest[r]}]];

ParallelIntegrateMixed[integrand0_, x_Symbol, opts : OptionsPattern[]] :=
  pmtDescent[pmtVerboseOutcome[pmdSurface[integrand0, x, pmtConfirmCertificate[integrand0, x,
    (pmtVerbose[1, "surface integrand", "f" -> integrand0, "x" -> x];
     pmtTragerConsult[integrand0, x, pmtSurfaceBody[integrand0, x, opts], opts])]]]];

(* ------------------------------------------- Trager consulted first (report G8)
   On a purely algebraic integrand over ONE radical b(x)^(k/m) the method
   spends its time where it cannot win.  For m >= 3 it has no non-torsion
   certificate (Proposition 9.4 is m = 2 only), so on a non-elementary
   integrand its residue classes go to RealiseClassGeneral, which searches
   every order N <= 12 and every distribution of the poles at infinity, with
   the sheets Hensel-lifted over the field of the residues -- Q(3^(1/6), I)
   for 1/((x - 2) (x^2 - 1)^(2/3)), more than a minute, to end in a decline.
   For m = 2 on an ELEMENTARY integrand whose divisor it cannot realise
   (a residue class shared by places over two primes:
   D[Log[1 + x^2 + Sqrt[x^5 + x + 1]], x]) it first asks the mod-p
   non-torsion certificate NontorsionDivisor, which cannot succeed there:
   20 s (a degree-8 number field for the places, every prime to 1000), again
   to end in a decline.  Trager decides all three in well under a second.
   So, on an explicit request (Method -> "ParallelMixedTower", the method
   symbol, or the package function -- never inside the Automatic cascade,
   which has already run its Trager stage) and only for such an integrand,
   Trager is asked first, under pmtTragerConsultBudget CPU seconds:
     - a certificate with m >= 3 is returned at once (the method could only
       end in its own decline, or in a 9.2b certificate after realising every
       class -- the same verdict);
     - a certificate with m = 2 is NOT returned: the method has its own
       complete certificates there (9.2a, 9.2b, 9.2b', 9.4) and keeps them;
     - an antiderivative (verified here by PossibleZeroQ) is NOT returned
       either -- where the method answers, its answer stands, and where it
       declines it still declines -- but the integral is then known to be
       elementary, and the run skips the non-elementarity certificate
       searches that cannot succeed ($pmtElementaryKnown);
     - anything else (a decline, the budget) changes nothing.
   Nested surface calls (the u = x^k image, a conic or cubic model of the
   same integral) are equivalent integrals: they inherit the flags and do not
   consult again ($pmtTragerConsulted).  "Prepasses" -> False turns this off
   with the other pre-passes. *)
pmtTragerConsultBudget = 5;
$pmtTragerConsulted = False;
$pmtElementaryKnown = False;

pmtAlgebraicQ::usage = "pmtAlgebraicQ[e, x] is True when e is built from x and numbers by Plus, Times and Power with integer or rational exponents only.";
pmtAlgebraicQ[e_, x_Symbol] := Which[
  FreeQ[e, x], True,
  e === x, True,
  MatchQ[Head[e], Plus | Times], AllTrue[List @@ e, pmtAlgebraicQ[#, x] &],
  Head[e] === Power, MatchQ[e[[2]], _Integer | _Rational] && pmtAlgebraicQ[e[[1]], x],
  True, False];

pmtSingleRadicalIndex::usage = "pmtSingleRadicalIndex[f, x] is m when f is a purely algebraic integrand over Q in one radical b(x)^(k/m) (every radical of f with the same expanded base, m the LCM of its exponents' denominators, no radical constant, no parameter), else None.";
pmtSingleRadicalIndex[f_, x_Symbol] := Module[{rads, bases},
  If[! pmtAlgebraicQ[f, x] || ! FreeQ[f, Power[b_, _Rational] /; FreeQ[b, x]] ||
     DeleteCases[DeleteDuplicates[Cases[{f}, _Symbol, Infinity]], x] =!= {}, Return[None]];
  rads = Cases[{f}, Power[b_, e_Rational] /; ! FreeQ[b, x] :> {Expand[b], Denominator[e]}, Infinity];
  bases = DeleteDuplicates[rads[[All, 1]]];
  If[Length[bases] != 1, Return[None]];
  LCM @@ rads[[All, 2]]];

SetAttributes[pmtTragerConsult, HoldRest];
pmtTragerConsult[f_, x_Symbol, body_, opts___] := Module[{m, tr, F},
  If[TrueQ[$pmtTragerConsulted] || Lookup[Flatten[{opts}], "Prepasses", True] === False ||
     ! (TrueQ[Integrate`PinnedMethodQ[]] || ! TrueQ[Integrate`InsideQ[]]),
    Return[body]];
  m = pmtSingleRadicalIndex[f, x];
  If[m === None || ! TrueQ[LoadModule["trager/Trager.m"]], Return[Block[{$pmtTragerConsulted = True}, body]]];
  pmdNote["prepass", <|"name" -> "TragerConsult", "image" -> f, "variable" -> x|>];
  tr = pmdAttempt["Trager", Function[h, Internal`CPUTimeConstrained[
      Replace[Quiet[Trager`TragerIntegrate[h, x, "Trager"]],
        {"implementation incomplete", why_String} :> {"failed", "Trager: implementation incomplete (" <> why <> ")"}],
      pmtTragerConsultBudget, {"failed", "Trager: consultation budget exceeded"}]]][f];
  pmtVerbose[1, "pre-pass: Trager consulted (one radical, index " <> ToString[m] <> ")", "Trager" -> pmdStatus[tr]];
  Which[
    MatchQ[tr, {"not elementary", ___}] && m >= 3,
      pmdNote["prepassAnswered", <|"name" -> "TragerConsult"|>];
      If[TrueQ[Lookup[Flatten[{opts}], "Verbose", False]], Print["  pre-pass answered: Trager's certificate (no non-torsion certificate for m = ", m, " here)"]];
      tr,
    ! ListQ[tr] && FreeQ[tr, $Failed | $Aborted | Trager`TragerIntegrate] &&
      TrueQ[Internal`CPUTimeConstrained[Quiet[PossibleZeroQ[D[tr, x] - f, Assumptions -> Element[x, Complexes]]], pmtTragerConsultBudget, False]],
      Block[{$pmtTragerConsulted = True, $pmtElementaryKnown = True}, body],
    True, Block[{$pmtTragerConsulted = True}, body]]];

pmtSurfaceBody::usage = "pmtSurfaceBody[integrand, x, opts] is the body of the surface entry ParallelIntegrateMixed[integrand, x, opts] before its certificate confirmation (pmtConfirmCertificate).";
pmtSurfaceBody[integrand0_, x_Symbol, opts : OptionsPattern[]] := Internal`CPUTimeConstrained[Check[Module[{bt, T, fpair, back, Y, res, surf, ok, sgn, den, branchUnit, surfC, fac, red, ownR, ks, integrand = integrand0},
  (* u = x^k first: the reduced integrand, if solved and verified for all
     complex x, is the answer; otherwise the normal path runs *)
  (* "Prepasses" -> False: the tower is built on the integrand as given (no
     u = x^k, no change of variable, no Kummer split) -- for inspecting the
     method on the tower itself, e.g. through ParallelMixedData *)
  red = If[OptionValue["Prepasses"] === False, None, XPowerReduce[integrand0, x]];
  If[red =!= None, pmtVerbose[1, "pre-pass: u = x^k", "k" -> red[[1]], "reduced integrand" -> red[[2]]];
    pmdNote["prepass", <|"name" -> "XPowerReduce", "image" -> red[[2]], "variable" -> red[[3]]|>];
    If[OptionValue["Verbose"], Print["  pre-pass: u = x^", red[[1]], ", reduced integrand ", red[[2]]]]];
  If[red =!= None,
    With[{g = ParallelIntegrateMixed[red[[2]], red[[3]], opts]},
      (* an internal error in the sub-call (a recursion overflow leaves the
         evaluator degraded for the rest of this evaluation) ends this one too *)
      If[MatchQ[g, {"failed", s_String /; StringStartsQ[s, "internal error"], ___}], Return[g, Module]];
      If[!ListQ[g] && FreeQ[g, ParallelIntegrateMixed],
        With[{F = (g /. red[[3]] -> x^red[[1]])/red[[1]]},
          If[TrueQ[Quiet[PossibleZeroQ[D[F, x] - integrand0, Assumptions -> Element[x, Complexes]]]],
            pmdNote["prepassAnswered", <|"name" -> "XPowerReduce"|>];
            If[OptionValue["Verbose"], Print["  pre-pass answered: u = x^", red[[1]]]];
            Return[F, Module]]]]]];
  (* a radical of a transcendental kernel: change the variable (Sqrt[Sin[x]] ->
     Sqrt[u]/Sqrt[1 - u^2]); an algebraic image goes to Trager first.  A
     certificate for the image certifies f; an answer maps back and is verified *)
  If[! TrueQ[$inKernelSub] && OptionValue["Prepasses"] =!= False,
    Do[With[{ks = sub[integrand0, x]},
      If[ks =!= None,
        pmtVerbose[1, "pre-pass: kernel substitution (" <> SymbolName[sub] <> ")", "image" -> ks[[1]], "new variable" -> ks[[2]]];
        pmdNote["prepass", <|"name" -> SymbolName[sub], "image" -> ks[[1]], "variable" -> ks[[2]]|>];
        If[OptionValue["Verbose"], Print["  pre-pass: ", SymbolName[sub], ", image ", ks[[1]], " in ", ks[[2]]]];
        With[{r = Block[{$inKernelSub = True},
                    Catch[Scan[Function[integ, With[{ri = integ[ks[[1]]]},
                        If[! MatchQ[ri, {"failed", ___}], Throw[ri, "ksub"]]]],
                      (* a rational image (the two-point Kummer parameter) goes to
                         the rational integrator first: complete, and over Q(params)
                         it splits 1/(b d^2 - p^3) where the curve analysis stalls *)
                      If[RationalFunctionQ[ks[[1]], {ks[[2]]}],
                        Prepend[kummerIntegrators[ks[[2]], opts], RationalImageIntegrate[ks[[2]]]],
                        kummerIntegrators[ks[[2]], opts]]]; {"failed", "kernel substitution"}, "ksub"]]},
          If[MatchQ[r, {"not elementary", ___}],
            pmdNote["prepassAnswered", <|"name" -> SymbolName[sub]|>];
            If[OptionValue["Verbose"], Print["  pre-pass answered: ", SymbolName[sub], " (a certificate for the image)"]];
            Return[ks[[3]][r], Module]];   (* read in x *)
          If[MatchQ[r, {"failed", s_String /; StringStartsQ[s, "internal error"], ___}], Return[r, Module]];
          If[! ListQ[r] && FreeQ[r, ParallelIntegrateMixed],
            (* over Q(params) the pieces' logarithms come back uncollected
               (benchmark 258, genus1-2-11: three Log[1 + (2 + a) E^(3 x)]
               whose coefficients add up to 0): the combined form first *)
            Scan[Function[F,
              If[FreeQ[F, ks[[2]]] && TrueQ[Quiet[PossibleZeroQ[D[F, x] - integrand0, Assumptions -> Element[x, Complexes]]]],
                pmdNote["prepassAnswered", <|"name" -> SymbolName[sub]|>];
                If[OptionValue["Verbose"], Print["  pre-pass answered: ", SymbolName[sub]]];
                Return[F, Module]]],
              DeleteDuplicates[{pmtParamLogCombine[ks[[3]][r], x], ks[[3]][r]}]]]]]],
      {sub, {KernelSubstitution, ConicPowerSubstitution, MonomialSubstitution}}]];
  (* a tower that cannot be built is an honest {"failed", ...}, never $Failed *)
  (* BuildTower::radicals is quiet: several flat radicands go to the Kummer split
     below, and an honest failure says so in the returned tuple *)
  (* several flat radicands: the Kummer pieces first, each one radical.  An
     Euler tower over a compositum can build where the split is far simpler
     (Sqrt[1 - x] Sqrt[1 + x] Sqrt[1 - x^4] is (x^2 - 1) Sqrt[1 + x^2] up to a
     sign, while the tower reaches a genus-3 curve); when the split declines,
     the tower runs *)
  (* With parameters, through Trager only at this point: a piece this method
     would solve over Q(a, b) can hang before the tower is tried (multiple
     radicals 0 (i)); the pieces come back to this method below, when the tower
     cannot be built *)
  ks = If[OptionValue["Prepasses"] === False, None, KummerSplit[integrand, x]];
  If[ks =!= None, pmtVerbose[1, "pre-pass: Kummer split (several flat radicands, one radical per piece)", "pieces" -> ks];
    pmdNote["prepass", <|"name" -> "KummerSplit", "image" -> ks, "variable" -> x|>];
    If[OptionValue["Verbose"], Print["  pre-pass: Kummer split into ", Length[ks], " pieces"]]];
  If[ks =!= None,
    With[{kr = KummerIntegrate[ks, integrand, x,
                 If[TransConsts[{integrand}, {x}] === {}, kummerIntegrators[x, opts], Take[kummerIntegrators[x, opts], 1]]]},
      If[! MatchQ[kr, {"failed", ___}],
        pmdNote["prepassAnswered", <|"name" -> "KummerSplit"|>];
        If[OptionValue["Verbose"], Print["  pre-pass answered: Kummer split"]];
        Return[kr, Module]]]];
  bt = Quiet[Catch[BuildTower[integrand, x, "StructureTheorem" -> OptionValue["StructureTheorem"], "Verbose" -> OptionValue["Verbose"]], "build"],
             {BuildTower::radicals}];
  If[bt === $Failed || ! ListQ[bt] || Length[bt] != 4,
    If[ks =!= None, Return[KummerIntegrate[ks, integrand, x, Rest[kummerIntegrators[x, opts]]], Module]];
    Return[{"failed", "tower construction failed", integrand}]];
  {T, fpair, back, Y} = bt;
  pmdNote["tower", <|"T" -> T, "pair" -> fpair, "back" -> DeleteCases[back, OwnRadicalRule -> _], "Y" -> Y|>];
  pmtVerboseTower["mixed tower built (BuildTower, structure theorem)", T];
  pmtVerbose[1, "integrand on the tower", "pair (f0, f1), f = f0 + f1 y" -> fpair, "back-substitution" -> back];
  den = VanishingDenominator[fpair, back, x];
  If[den =!= None, Return[{"failed", "integrand undefined: a denominator vanishes identically (dependent generators)", den}]];
  If[OptionValue["Verbose"],
    Print["  tower: generators ", T["gens"], " with D = ", T["derivs"],
      If[T["q"] =!= None, ", y^" <> ToString[T["m"]] <> " = " <> ToString[T["q"], InputForm], ""]];
    Print["  integrand: ", fpair]];
  res = ParallelIntegrateMixed[fpair, T, "Bounds" -> OptionValue["Bounds"], "Verbose" -> OptionValue["Verbose"],
                                "SplitSpecials" -> OptionValue["SplitSpecials"], "RealForm" -> OptionValue["RealForm"]];
  ownR = Cases[back, (OwnRadicalRule -> r_) :> r];
  back = DeleteCases[back, OwnRadicalRule -> _];
  If[ListQ[res], Return[res //. back]];
  surf = res //. back;
  If[TrueQ[$PMDebug], Print["  surface: ", InputForm[surf]]];
  (* Verify-or-decline soundness gate.  An answer must be an antiderivative for
     ALL complex x, and PossibleZeroQ alone decides it (no numeric sampling: a
     correct answer it cannot confirm is a PossibleZeroQ bug).  The parallel
     method integrates over y^2 = q and maps the formal radical back as the
     principal Sqrt[q], so the surface may be the antiderivative up to ONE
     global unit u (D[surf] == u f): the other root of y^2 = q (u = -1, A11), or
     Sqrt[q] = I Sqrt[-q] (u = +-I, A35); then surf/u is the answer.  A sign that
     flips between regions -- right on one real component, wrong on the next --
     is NOT an antiderivative and declines (it used to be accepted as "the
     principal-branch answer, valid on each component": 79 such answers on the
     DDI corpus were wrong somewhere on the real line or in C).  A verification
     that runs out of budget declines too (it used to accept unverified). *)
  branchUnit[surf0_] := Internal`CPUTimeConstrained[
    Quiet[Module[{dsurf = D[surf0, x]},
      If[TrueQ[$PMDebug], Print["  gate: PossibleZeroQ[D[surf] - u f, x in Complexes], u in {1, -1, I, -I}"]];
      Catch[
        (* Assumptions -> x in Complexes: PossibleZeroQ samples x at complex
           points, so an answer right on the real line but wrong off it (a
           branch cut crossed near the axis) is rejected too *)
        Scan[If[TrueQ[PossibleZeroQ[dsurf - # integrand0, Assumptions -> Element[x, Complexes]]],
               Throw[1/#, "unit"]] &, {1, -1, I, -I}];
        0, "unit"]]],
    BudgetOf[$ParallelMixedVerifyBudget, defaultVerifyBudget], 0];
  fac = branchUnit[surf];                 (* a Module local: a stale global
                                              value must never pass the gate *)
  pmtVerbose[1, "verification: PossibleZeroQ[D[F, x] - u f], x complex, u in {1, -1, I, -I}",
    "unit u" -> If[fac === 0, "none (not verified)", 1/fac], "leaves of F" -> LeafCount[surf]];
  pmtVerbose[2, "the surface answer", "F" -> surf];
  (* Second embedding of the constant field.  The ansatz is solved over Q(i) (or
     a number field containing it), and NOTHING in the linear algebra chooses
     between the two embeddings i -> +-i: both give a solution, and only one of
     them differentiates back to the integrand once the surface radicals are read
     on their principal branches.  That ambiguity is the same KIND as the branch
     of Sqrt[q] resolved just above -- an embedding the reconstruction cannot
     pick and the numerics can -- and it is not reachable by a global unit,
     because it conjugates the coefficients while leaving the functions alone.
     Measured on ArcSin[Sqrt[x+1]]/Sqrt[x], the one FAIL of the 312-case corpus:
     the surface is 2 Sqrt[x] ArcSin[Sqrt[1+x]] - 2 I Sqrt[1+x] and the
     antiderivative is the same with +2 I Sqrt[1+x], residual -2 I/Sqrt[1+x]
     otherwise.  Soundness is untouched: the conjugate is just one more CANDIDATE
     and is accepted only on the same evidence as the original -- D[cand] exactly
     +-f (or +-I f) at every finite real sample. *)
  (* Second candidate: the integrand's OWN radical for the formal y (BuildTower,
     when one radical is the only source of q).  The principal Sqrt[q] can sit on
     the other branch in a region, so the surface fails there while the same
     surface written through the integrand's radical holds for all complex x
     (Sqrt[(1-x)/(1+x)] -> y = (1+x) Sqrt[(1-x)/(1+x)], not Sqrt[1-x^2]).  The
     pair form spells y as q^(1/m); those powers become Y again first.  Only
     accepted on the same PossibleZeroQ evidence. *)
  (* Candidates: every own rule at once (a nested pair needs the inner and the
     outer root on their own branches together), then each one alone. *)
  If[(fac === 0 || FreeQ[{1, -1, I, -I}, fac]) && ownR =!= {},
    (* q^(e/m) -> Y^(e m) by an evaluated Rule list: a RuleDelayed right-hand side
       lands unevaluated inside a held Function body (RootSum), where the back
       rules can no longer reach the symbol *)
    With[{res0 = If[T["q"] === None, res,
                   With[{pw = DeleteDuplicates[Cases[{res}, Power[b_, e_Rational] /; Denominator[e] == T["m"] && Expand[b - T["q"]] === 0, Infinity]]},
                     res /. Thread[pw -> (Y^(#[[2]] T["m"]) & /@ pw)]]]},
      Catch[Scan[Function[rs,
          With[{surfO = res0 //. Join[rs, DeleteCases[back, (Alternatives @@ rs[[All, 1]]) -> _]]},
            With[{facO = branchUnit[surfO]},
              If[MemberQ[{1, -1, I, -I}, facO], fac = facO; surf = surfO; Throw[True, "own"]]]]],
        (* the top radical's own root first: with x = u^2 that is u -> Sqrt[x],
           Y -> Sqrt[a^2 x^3 + b^2 x]/Sqrt[x], where u's own root drags a nested
           principal Sqrt[b^2 + a^2 u^4] into the answer *)
        DeleteDuplicates[Prepend[List /@ SortBy[ownR, If[#[[1]] === Y, 0, 1] &], ownR]]], "own"]]];
  If[fac === 0 || FreeQ[{1, -1, I, -I}, fac],
    If[FreeQ[surf, _Complex], Return[{"failed", "verification failed"}]];
    surfC = surf /. Complex[re_, im_] :> Complex[re, -im];
    fac = branchUnit[surfC];
    pmtVerbose[1, "verification of the conjugate embedding (i -> -i)", "unit u" -> If[fac === 0, "none (not verified)", 1/fac]];
    If[fac === 0 || FreeQ[{1, -1, I, -I}, fac], Return[{"failed", "verification failed"}]];
    surf = surfC];
  If[fac =!= 1, surf = fac surf];
  (* presentation of the verified answer in x and its radical (pmtRadicalPresent):
     self-verifying, so it can only replace surf by an equally verified form *)
  If[MemberQ[{1, -1, I, -I}, fac],
    surf = Quiet[Internal`CPUTimeConstrained[pmtRadicalPresent[surf, integrand0, x], 5, surf]]];
  pmdNote["verify", <|"unit" -> 1/fac|>];
  If[OptionValue["Verbose"], Print["  verification: D[F, x] = u f with u = ", 1/fac, " (PossibleZeroQ, x complex)"]];
  (* Accept only on POSITIVE evidence.  A $RecursionLimit overflow does not
     abort: the evaluator wraps the overflowing call in Hold and stops every
     enclosing fixed-point loop after one rewrite, so the decline branches
     above can be skipped and whatever is in surf falls out -- once the
     unassigned Module local r$NNN of the pair form.  So the answer must be
     verified (a unit fac), depend on x unless f is zero, carry no Hold, and
     contain no Temporary symbol (a Module local that escaped its scope).
     The C caller (builtin_integrate_pmt) independently declines any result
     produced while an overflow fired. *)
  If[TrueQ[MemberQ[{1, -1, I, -I}, fac]] &&
     (! FreeQ[surf, x] || TrueQ[PossibleZeroQ[integrand0]]) &&
     FreeQ[surf, Hold] &&
     ! AnyTrue[Complement[
                  DeleteDuplicates[Cases[{surf}, _Symbol, {0, Infinity}, Heads -> True]],
                  (* the bound variable of a Function (RootSum[Function[z, ...], ...])
                     is a Temporary symbol legitimately *)
                  Flatten[Cases[{surf}, Function[v_, __] :> v, {0, Infinity}, Heads -> True]],
                  (* the integration variable is the caller's: the u = x^k
                     pre-pass integrates in a Unique["u"], which is Temporary,
                     and every such sub-answer used to be rejected here *)
                  {x}],
                MemberQ[Attributes[#], Temporary] &],
    pmtFormalRootSum[surf],
    {"failed", "verification failed"}]],
  {"failed", "internal error: $RecursionLimit exceeded"}, {$RecursionLimit::reclim}],
  BudgetOf[$ParallelMixedTimeBudget, defaultTimeBudget], {"failed", "time budget exceeded"}];

(* Robustness backstop: a few integrands drive an internal stage (split-specials
   over Fbar + a number-field compositum, a two-generator ansatz blow-up, or a
   nested-radical BuildTower) into a very long run.  This coarse CPU-time
   budget converts such a run into a clean decline instead of an unbounded hang
   (interactive Integrate has no timeout of its own).  Set above the slowest
   legitimate solve observed on the stress corpus (~34 s) with headroom; it is a
   backstop, not a per-stage guard -- deterministic ansatz-size / number-field
   degree caps are follow-up work.  Overridable by the caller if needed; an
   explicit Method -> "ParallelMixedTower" request Blocks all three budgets to
   Infinity (src/calculus/integrate.c, builtin_integrate_pmt). *)
defaultTimeBudget = 45;
defaultVerifyBudget = 15;
(* only when unset: a caller's value, even one Blocked around the lazy load,
   is never overwritten (see BudgetOf) *)
If[! ValueQ[$ParallelMixedTimeBudget], $ParallelMixedTimeBudget = defaultTimeBudget];
If[! ValueQ[$ParallelMixedVerifyBudget], $ParallelMixedVerifyBudget = defaultVerifyBudget];

(* "StructureTheorem" -> True is the DEFAULT here, unlike Options[BuildTower],
   and it is a soundness requirement rather than a refinement.  Without it
   BuildTower will happily raise a tower whose generators are algebraically
   DEPENDENT -- E^x and E^(2 x), or Log[x] and Log[x^2] -- and every residue
   argument over such a tower is vacuous, because a residue that looks
   non-constant in one generator is constant once the dependency is used.  Four
   measured false certificates, all of them elementary, all fixed by this line:

     E^(2x)/(1 + E^x)            certified, is  E^x - Log[1 + E^x]
     E^x/(1 + E^x + E^(2x))      certified, is  -2 ArcTan[(-1 - 2 E^x)/Sqrt[3]]/Sqrt[3]
     1/(E^x - E^(-x))            certified, is  (Log[-1 + E^x] - Log[1 + E^x])/2
     Log[x^2]/Log[x]             certified, is  2 x

   A false certificate is the one failure mode worse than declining, so the
   default belongs on the safe side.  The special-function stage has always
   passed True explicitly (ParallelMixedSpecial.m), which is exactly why it was
   immune to all four; this brings the ParallelMixedTower surface into line. *)
Options[ParallelIntegrateMixed] = {"Bounds" -> None, "Verbose" -> False, "SplitSpecials" -> Automatic, "SpecialExponent" -> 0,
  "StructureTheorem" -> True, "RealForm" -> True, "Prepasses" -> True};
Options[pmtSurfaceBody] = Options[ParallelIntegrateMixed];
(* iPIM shares these options via OptionsPattern[ParallelIntegrateMixed]; an
   unpassed OptionValue now resolves its default against ParallelIntegrateMixed
   (the symbol named in OptionsPattern[...]), so a separate Options[iPIM]
   declaration is no longer needed (was A9, v0.170). *)

(* pair form: with "SplitSpecials" -> Automatic a failed system is retried with
   every special prime split into its linear factors over the algebraic
   closure (Theorem 6.1 describes the specials over Fbar; the integral of
   Sqrt[Tan[x]] needs distinct coefficients on the four factors of 1 + u^4). *)
(* TransConsts[exprs, gens]: the transcendental constants of the coefficient field -- the
   symbols that are not generators (parameters a, b, ...), E, Pi and constant function
   values (Log[2]); algebraic constants (radicals, Root objects, I) are not among them *)
TransConsts[exprs_, gens_] := Union[Join[
  Cases[exprs, s_Symbol /; ! NumericQ[s] && ! MemberQ[gens, s] && s =!= None, {0, Infinity}],
  Cases[exprs, s_Symbol /; NumericQ[s], {0, Infinity}],
  Cases[exprs, h_[args__] /; NumericQ[h[args]] && ! MatchQ[h, Power | Times | Plus | Complex | Rational | Root | AlgebraicNumber], {0, Infinity}]]];

(* the pair-form entry point.  No non-elementarity certificate is issued when the coefficient
   field has transcendental constants (parameters, E, Pi, Log[2]): the unit and S'-unit
   searches are complete over a number field only *)
ParallelIntegrateMixed[f00_List, T0_Association, opts : OptionsPattern[]] := pmtDescent @ pmtVerboseNest["solve on the tower", pmtVerboseOutcome @ Module[{trans, r = {"failed", "internal error: no result"}},
  pmtVerboseTower["tower (pair form)", T0];
  trans = TransConsts[{f00, T0["derivs"], T0["q"]}, T0["gens"]];
  (* r starts as a failure tuple, so an interrupted assignment can never
     return the bare local r$NNN *)
  r = iParallelIntegrateMixed[f00, T0, opts];
  If[MatchQ[r, {"needs torsion realisation (milestone iii)", ___}], r = {"failed", pmtTorsionReason, Rest[r]}];
  If[trans =!= {} && ListQ[r] && r[[1]] === "not elementary",
    {"failed", "certificate withheld: transcendental constants in the coefficient field", trans, r}, r]]];

iParallelIntegrateMixed[f00_List, T0_Association, opts : OptionsPattern[ParallelIntegrateMixed]] := Module[
  {f0 = f00, T = T0, r, split = OptionValue["SplitSpecials"], se, gq, isConic, isQuartic, res, T2, f2, back, r2, failedQ, g0, r0, rational},
  failedQ[rr_] := ListQ[rr] && MemberQ[{"failed", "needs torsion realisation (milestone iii)"}, rr[[1]]];
  (* 0. a single generator g over the curve with Dg = r(g) != 1 -- a flattened
        root (Lemma 3.2) or the parameter of a parametrised conic -- is rescaled
        to d/dg (Lemma 3.4): int f dx = int (f/r) dg with the same antiderivative,
        and the tower is the setting of Part I (exact bounds, Prop. 9.2(b)).  A single
        transcendental generator (q = None, the parameter w of a conic parametrised over
        Q(params)) is rescaled the same way: int f dx becomes a rational integral in w *)
  If[Length[T["gens"]] == 1,
    g0 = T["gens"][[1]]; r0 = T["derivs"][[1, 1]];
    If[r0 =!= 1 && MatchQ[Rest[T["derivs"][[1]]], {0 ...}] && RationalFunctionQ[r0, {g0}] &&
        Complement[Cases[{r0}, _Symbol, Infinity], Join[{g0}, TransConsts[{r0}, {g0}]]] === {},
      If[OptionValue["Verbose"], Print["  single generator ", g0, " with D", g0, " = ", r0, ": rescaled to d/d", g0, " (Lemma 3.4)"]];
      pmdNote["rung", <|"rung" -> "single generator " <> ToString[g0] <> " rescaled to d/d" <> ToString[g0] <> " (Lemma 3.4)", "result" -> None|>];
      f0 = Can[#/r0] & /@ f0;
      T = Tower[{g0}, {{1}}, T["q"], T["m"]]]];
  gq = If[T["q"] === None, None, SelectFirst[T["gens"], FreeQ[T["q"], Alternatives @@ DeleteCases[T["gens"], #]] &, None]];
  isConic = T["m"] == 2 && gq =!= None && Exponent[T["q"], gq] == 2 && FreeQ[CoefficientList[T["q"], gq], Alternatives @@ T["gens"]];
  isQuartic = T["m"] == 2 && gq =!= None && Exponent[T["q"], gq] == 4 && FreeQ[CoefficientList[T["q"], gq], Alternatives @@ T["gens"]] &&
    MatchQ[Sqrt[Coefficient[T["q"], gq, 4]], _Integer | _Rational];
  (* 0b. a conic radicand whose integrand has a pole prime of degree >= 2 in the curve
         variable is parametrised away FIRST (through a rational point, else a point over a
         quadratic field): the places over such a prime carry residues in nested radicals,
         while the parametrised tower is transcendental over the constants; with rational
         poles only the curve is analysed first, as in the flagship traces of Section 10.
         A conic over Q(params) goes this way too: the unit and S'-unit searches over the
         curve assume number-field constants, while over Q(params)(w) everything is a
         question about rational functions of w *)
  If[isConic && OptionValue["Bounds"] === None && (AlgPolesQ[f0, gq] || TransConsts[{f0, T["q"]}, T["gens"]] =!= {}),
    res = ConicToLine[T, f0];
    If[res =!= None,
      {T2, f2, back, rational} = res;
      pmdNote["model", <|"gens" -> T2["gens"], "q" -> T2["q"], "back" -> back|>];
      If[OptionValue["Verbose"], Print["  conic radicand: parametrised by ", back[[1, 1]], " = ", back[[1, 2]], "; the tower is now transcendental over Q(", back[[1, 1]], ")"]];
      r2 = ParallelIntegrateMixed[f2, T2, "Verbose" -> OptionValue["Verbose"], "SplitSpecials" -> split, "RealForm" -> OptionValue["RealForm"]];
      pmdNote["rung", <|"rung" -> "conic parametrised first (pole primes of degree >= 2, or parameters)", "result" -> r2|>];
      (* a certificate from the parametrisation over a quadratic field is not returned: the
         arithmetic over that field is not certified *)
      If[! ListQ[r2], Return[pmtConicPresent[r2, back, T], Module], If[r2[[1]] === "not elementary" && rational, Return[r2, Module]]]]];
  (* 1. the base run, with the tower specials over Q *)
  pmtVerbose[1, "rung: base run (specials over Q)"];
  r = Catch[iPIM[f0, T, "SplitSpecials" -> (split === True), opts], "PIM"];
  pmdNote["rung", <|"rung" -> "base run (specials over Q)", "result" -> r|>];
  (* 2. the exponents of tower specials absent from the denominator are a
        guessed input (Remark 9.1): retry with exponents 1 and 2 *)
  Do[If[ListQ[r] && r[[1]] === "failed" && r[[2]] === "no solution within bounds" && MemberQ[r, "guess"] && OptionValue["Bounds"] === None,
      pmtVerbose[1, "rung: retry with special exponent " <> ToString[se] <> " (guessed bounds, Remark 9.1)"];
      If[OptionValue["Verbose"], Print["  rung: retry with special exponent ", se, " (guessed bounds, Remark 9.1)"]];
      r = Catch[iPIM[f0, T, "SplitSpecials" -> (split === True), "SpecialExponent" -> se, opts], "PIM"];
      pmdNote["rung", <|"rung" -> "special exponent " <> ToString[se], "result" -> r|>]],
    {se, {1, 2}}];
  (* 3. a conic with a rational point: parametrise it away BEFORE any work
        over the algebraic closure -- on a genus-0 curve the S'-unit groups
        can have large rank, and the split-specials search over the curve
        produces nested-radical coefficients the linear algebra cannot digest *)
  If[failedQ[r] && isConic && OptionValue["Bounds"] === None && ! AlgPolesQ[f0, gq],
    res = ConicToLine[T, f0];
    If[res =!= None,
      {T2, f2, back, rational} = res;
      pmdNote["model", <|"gens" -> T2["gens"], "q" -> T2["q"], "back" -> back|>];
      If[OptionValue["Verbose"], Print["  rung: conic radicand parametrised by ", back[[1, 1]], " = ", back[[1, 2]], "; the tower is now transcendental over Q(", back[[1, 1]], ")"]];
      r2 = ParallelIntegrateMixed[f2, T2, "Verbose" -> OptionValue["Verbose"], "SplitSpecials" -> split, "RealForm" -> OptionValue["RealForm"]];
      pmdNote["rung", <|"rung" -> "conic parametrised", "result" -> r2|>];
      If[! ListQ[r2], Return[pmtConicPresent[r2, back, T], Module], If[r2[[1]] === "not elementary" && rational, Return[r2, Module]]]]];
  (* 4. specials split over the algebraic closure, with the exponent retries of 2 *)
  If[split === Automatic && ListQ[r] && r[[1]] === "failed" && r[[2]] === "no solution within bounds" && MemberQ[r, "splittable"],
    pmtVerbose[1, "rung: specials split over the algebraic closure"];
    If[OptionValue["Verbose"], Print["  rung: specials split over the algebraic closure"]];
    r = Catch[iPIM[f0, T, "SplitSpecials" -> True, opts], "PIM"];
    pmdNote["rung", <|"rung" -> "specials split over the algebraic closure", "result" -> r|>];
    Do[If[ListQ[r] && r[[1]] === "failed" && r[[2]] === "no solution within bounds" && MemberQ[r, "guess"] && OptionValue["Bounds"] === None,
        If[OptionValue["Verbose"], Print["  rung: specials split, retry with special exponent ", se]];
        r = Catch[iPIM[f0, T, "SplitSpecials" -> True, "SpecialExponent" -> se, opts], "PIM"];
        pmdNote["rung", <|"rung" -> "specials split, special exponent " <> ToString[se], "result" -> r|>]],
      {se, {1, 2}}]];
  r = If[ListQ[r] && r[[1]] === "failed", DeleteCases[r, "splittable" | "guess"], r];
  (* 5. a quartic radicand that blocks realisation: change to the cubic model *)
  If[failedQ[r] && isQuartic && OptionValue["Bounds"] === None,
    {T2, f2, back} = QuarticToCubic[T, f0];
    pmdNote["model", <|"gens" -> T2["gens"], "q" -> T2["q"], "back" -> Reverse[back]|>];
    If[OptionValue["Verbose"], Print["  rung: quartic radicand, changing to the cubic model y^2 = ", T2["q"]]];
    r2 = ParallelIntegrateMixed[f2, T2, "Verbose" -> OptionValue["Verbose"], "SplitSpecials" -> split, "RealForm" -> OptionValue["RealForm"]];
    pmdNote["rung", <|"rung" -> "cubic model of the quartic", "result" -> r2|>];
    If[! ListQ[r2], r = (r2 /. Last[back]) /. First[back], If[r2[[1]] === "not elementary", r = r2]]];
  r];

(* ------------------------------------------------------------ the linear system over one number field
   The ansatz of iPIM is assembled and solved over ONE algebraic number field:
   the algebraic atoms of all the constants of the system (I, Sqrt[2], a nested
   radical, a Root object) are expressed in one field by a single ToNumberField
   call, the unknown-free columns of the system are polynomials with
   AlgebraicNumber coefficients (whose arithmetic is canonical, so that a zero
   is 0), the coefficient matrix is read off monomial by monomial and row
   reduced exactly, and the solution is mapped back to the radicals by linear
   algebra over Q.  Nothing here runs Together, Cancel or Solve on an
   expression that contains an unknown or a Root object; this is what SymPy's
   linsolve does with its QQ<alpha> domain and is the counterpart of
   _assemble_field / _FieldSystem of parallel_mixed.py.                      *)

NumDen[e_] := With[{t = Together[e]}, {Numerator[t], Denominator[t]}];

(* AlgAtoms[e]: the algebraic atoms of the constants of e (outermost first,
   so that a nested radical is one atom and is replaced as a whole) *)
AlgAtoms[e_] := Module[{c},
  c = Select[DeleteDuplicates[Cases[e, _Root | Power[_?NumericQ, _Rational], {0, Infinity}]],
    ! MatchQ[#, _Integer | _Rational] &];
  (* every Gaussian constant a + b I is I times rationals: one atom, I.
     Detect a Complex atom with Cases on the _Complex pattern, NOT
     FreeQ[e, Complex]: Mathilda's FreeQ with a bare type-symbol form does not
     match an atom's type-head (FreeQ[I + w, Complex] is True where WL is False),
     so a FreeQ[e, Complex] test misses I and the ansatz is assembled over Q with
     a bare Complex[0,1] and one spurious equation.

     Gated on $PMComplexField (only the split-specials retry sets it True): the
     assembly over Q(i) is 5-10x more FLINT multivariate-polynomial work than over
     Q, so an integrand whose Gaussian constants are incidental (a dsolve
     intermediate that solves over Q anyway -- e.g. y' == (Cos+1)/(2-Sin y))
     stays on the fast Q path, while the genuinely-algebraic split (Charlwood A1,
     A16, A19, A20, A37, whose specials factor over Q(i)) declines over Q, retries
     with the split, and there detects I and builds the field it needs.  The Q
     assembly is never WRONG when I is present -- it only DECLINES (the spurious
     equation) -- so trying it first is sound. *)
  If[Cases[e, _Complex, {0, Infinity}] =!= {}, AppendTo[c, I]];
  c];

(* FieldData[atoms]: None for no atoms; $Failed when the atoms do not generate
   a number field; otherwise {rules, back}: rules maps every atom to its
   AlgebraicNumber in one common field, back maps a field element to a linear
   combination over Q of monomials in the atoms (a basis of the field found by
   row reduction once), i.e. back to the original radicals *)
FieldData[atoms_] := Module[{nf, theta, n, zz, vec, degs, cands, vecs, red, piv, B, Binv, basisRad, back, rules},
  If[atoms === {}, Return[None]];
  nf = Quiet[Check[ToNumberField[atoms], $Failed]];
  If[! MatchQ[nf, {__AlgebraicNumber}], Return[$Failed]];
  theta = nf[[1, 1]];
  n = Exponent[MinimalPolynomial[theta, zz], zz];
  vec[e_] := Which[MatchQ[e, _AlgebraicNumber], PadRight[e[[2]], n],
                   MatchQ[e, _Integer | _Rational], PadRight[{e}, n], True, $Failed];
  (* the atom I stands for every Gaussian constant: Complex[a, b] -> a + b I *)
  rules = Join[MapThread[If[#1 === I, Complex[a_, b_] :> a + b #2, #1 -> #2] &, {atoms, nf}]];
  rules = Join[DeleteCases[rules, _RuleDelayed], Cases[rules, _RuleDelayed]];
  degs = Exponent[MinimalPolynomial[#, zz], zz] & /@ atoms;
  If[Times @@ degs > 8192,
    (* too many candidate monomials: the compact but opaque form *)
    back = Function[e, If[MatchQ[e, _AlgebraicNumber], RRad[RootReduce[e]], e]];
    Return[{rules, back}]];
  cands = Tuples[Range[0, # - 1] & /@ degs];
  vecs = vec[Times @@ (nf^#)] & /@ cands;
  red = RowReduce[Transpose[vecs]];
  piv = DeleteCases[LengthWhile[#, # === 0 &] + 1 & /@ red, _?(# > Length[cands] &)];
  (* The monomials in the atoms must SPAN K for `back` to invert: B = vecs[[piv]]
     is then n x n and invertible.  When the rank falls short (piv shorter than n,
     or empty) B is not square, Inverse[B] is meaningless and `back` returns the
     garbage Dot[{}, Inverse[{}], {}] that A24 recorded.  Decline instead: $Failed
     sends Can back to CanRaw and AnsatzSystem to the Expr route, both correct. *)
  If[Length[piv] != n, Return[$Failed]];
  B = vecs[[piv]];
  Binv = Quiet[Check[Inverse[B], $Failed]];
  If[! MatrixQ[Binv], Return[$Failed]];
  basisRad = (Times @@ (atoms^#)) & /@ cands[[piv]];
  (* (v . Binv) . basisRad, in that order: v . Binv is a RATIONAL vector, so the
     radicals of basisRad are each multiplied by one rational.  Pre-contracting
     Binv . basisRad into a fixed radical vector looks like the same product but
     is a large net loss (the suite +1.7 s): every coordinate then carries a sum
     of radicals into the multiplication instead of a single monomial. *)
  back = Function[e, With[{v = vec[e]}, If[v === $Failed, e, (v . Binv) . basisRad]]];
  {rules, back}];

(* MonicPair[{num, den}, gens]: the fraction with den monic -- its leading
   coefficient (a rational or an AlgebraicNumber) moved into num -- so that
   denominators equal up to a constant factor coincide *)
MonicPair[{num_, den_}, gens_] := Module[{lc},
  If[num === 0, Return[{0, 1}]];
  lc = If[NumericQ[den], den, CoefficientRules[den, gens][[1, 2]]];
  If[lc === 1, {num, den}, {Expand[num/lc], Expand[den/lc]}]];

(* AnsatzSystem[T, rem, denv, units, unkLogs, css, monos, gammas, betas, unks]
   The linear system of the ansatz over one number field, solved: returns
   <|"sub" -> substitution for every unknown (the particular solution with the
   non-pivot unknowns 0 -- the unique such solution for the column order of
   unks, the same one parallel_mixed.py produces) or None when the system is
   inconsistent, "neq" -> number of equations|>, or $Failed when a constant of
   the system is not an algebraic number (the caller then takes the Expr
   route).  The columns: for m <= 2 every D(mono/D_v) and D(mono y/D_v) is a
   pair of polynomials over the one denominator Lfix = D_v^2 Dden 2q, by
   polynomial arithmetic alone (Dden a common multiple of the denominators of
   the D g); for m >= 3 the tower derivation on the Trager basis; the unit and
   special logands D u / u once each.                                          *)
(* extra: further columns {{unknown, tuple}, ...} after the special logands (the
   kernel and remainder columns of the special-function stage), in their order;
   their unknowns must be in unks, whose order is the column order of the row
   reduction. *)
AnsatzSystem[T_, rem_, denv_, units_, unkLogs_, css_, monos_, gammas_, betas_, unks_, extra_: {}] := Module[
  {gens = T["gens"], q = T["q"], m = T["m"], nc = Length[css], cols, colFr, remFr, monoCols, Qh, atoms, fd, rules, back, alg,
   densG, Dden, Dg0s, Dg1s, denvF, ddenv, DdenF, qF, Qs0, Qs1, Lfix, parts, monoF, cg, n0, n1, s0, s1, akey, tmp,
   colIdx, ncols, entries, rhs, nrows, rowOf, rowEnts, distinct, quo, dpos, poly, aug, red, xs, ok, sub, resid, partsM, remM},
  (* the unknown-free pieces of the system, in radicals.  Rung-invariant (they
     do not see denv, the bounds or the monomials), so the retry ladder takes
     them from $AnsatzColMemo instead of re-deriving the tower derivatives. *)
  akey = Hash[{T, units, unkLogs, rem, nc}];
  If[KeyExistsQ[$AnsatzColMemo, akey],
    {colFr, remFr} = $AnsatzColMemo[akey],
    cols = Join[
      Table[{gammas[[i]], TDiv[T, TowerD[T, units[[i, 1]]], units[[i, 1]]]}, {i, Length[units]}],
      Table[{betas[[i]], If[q =!= None,
          TDiv[T, TowerD[T, TScalar[T, unkLogs[[i, 1]]]], TScalar[T, unkLogs[[i, 1]]]],
          {Can[TowerD[T, {unkLogs[[i, 1]], 0}][[1]]/unkLogs[[i, 1]]], 0}]}, {i, Length[unkLogs]}]];
    colFr = {#[[1]], NumDen /@ Take[#[[2]], nc]} & /@ cols;
    remFr = NumDen /@ Take[rem, nc];
    $AnsatzColMemo[akey] = {colFr, remFr}];
  (* The special-function stage's extra columns.  Appended AFTER the memo, not
     inside it: the memo key is rung-invariant on purpose (T, units, unkLogs,
     rem, nc) so every rung of the retry ladder reuses it, and folding `extra`
     into the memoised branch would either serve a stale colFr for a different
     `extra` -- a silently wrong system -- or add `extra` to the key and destroy
     the reuse.  The result is byte-for-byte the reference's colFr in the
     reference's ORDER, extras last, which is the order `unks` indexes. *)
  If[extra =!= {},
    colFr = Join[colFr, {#[[1]], NumDen /@ Take[Can /@ TPad[T, #[[2]]], nc]} & /@ extra]];
  (* iterators named ma / ent, not a / e: a Do iterator inside the package
     captures a caller's symbol of the same name on Mathilda
     (docs/notes/MATHILDA_DIVERGENCES.md A18: Do, unlike Table, is not capture-avoiding), and a, b, e are the usual
     parameter names of an integrand *)
  monoCols = If[m >= 3,
    Flatten[Table[With[{col = TowerD[T, (Times @@ (gens^monos[[ma]]))/denv TUnit[T, i - 1]]},
        Table[{css[[i, ma]], j, NumDen[col[[j]]]}, {j, nc}]],
      {i, nc}, {ma, Length[monos]}], 2],
    {}];
  densG = DeleteDuplicates[Flatten[Table[Denominator[Together[c]], {d, T["derivs"]}, {c, d}]]];
  Qh = If[q =!= None, Dhat[T, q], None];
  (* the field *)
  atoms = AlgAtoms[{T["derivs"], q, denv, colFr, remFr, monoCols, Qh}];
  fd = If[atoms === {}, None, FieldDataMemo[atoms]];   (* shared with Can's memo *)
  If[fd === $Failed, Return[$Failed]];
  {rules, back} = If[fd === None, {{}, Identity}, fd];
  alg = rules =!= {};
  (* the columns of the monomials, per coordinate: {unknown, {num, den}}.
     Built with Table/Join rather than AppendTo: AppendTo rebuilds the whole
     list on every call in this kernel (3,000 appends cost 61 ms against 1.6 ms
     for the same list by Reap/Sow), and this loop and the equation read-off
     below were the two quadratic primitives of the assembly stage. *)
  Dden = If[atoms === {} || FreeQ[densG, Alternatives @@ atoms], Fold[PolynomialLCM, 1, densG], Times @@ densG];
  denvF = Expand[denv /. rules];
  DdenF = Expand[Dden /. rules];
  If[m <= 2,
    Dg0s = Expand[Can[#[[1]] Dden] /. rules] & /@ T["derivs"];
    Dg1s = Expand[Can[#[[2]] Dden] /. rules] & /@ T["derivs"];
    ddenv = D[denvF, #] & /@ gens;
    If[q =!= None,
      qF = Expand[q /. rules];
      Qs0 = Expand[Can[Qh[[1]] Dden] /. rules]; Qs1 = Expand[Can[Qh[[2]] Dden] /. rules];
      Lfix = Expand[denvF^2 DdenF 2 qF],
      Lfix = Expand[denvF^2 DdenF]];
    (* Per monomial m: the numerator c = grad(m/D_v) D_v^2 contracted with the
       derivation, ONCE.  The 1-part column is 2 q c and the y-part column is
       built from the SAME c (D(m y/D_v) = c.(Dg0 + Dg1 y) y + (m/D_v) Dy), so
       the second loop used to rebuild cg and both dot products identically --
       half of this stage's polynomial work, and the stage is 11 % of the suite. *)
    tmp = Table[
        monoF = Times @@ (gens^monos[[ma]]);
        cg = Table[Expand[D[monoF, gens[[k]]] denvF - monoF ddenv[[k]]], {k, Length[gens]}];
        {monoF, Expand[cg . Dg0s], Expand[cg . Dg1s]},
      {ma, Length[monos]}];
    parts = Table[Table[{css[[1, ma]],
        {If[q =!= None, Expand[2 qF tmp[[ma, i + 1]]], tmp[[ma, i + 1]]], Lfix}},
      {ma, Length[monos]}], {i, nc}];
    If[q =!= None,
      parts = Table[Join[parts[[i]], Table[{css[[2, ma]],
          {If[i == 1,
             Expand[2 qF qF tmp[[ma, 3]] + tmp[[ma, 1]] denvF Qs1 qF],
             Expand[2 qF tmp[[ma, 2]] + tmp[[ma, 1]] denvF Qs0]], Lfix}},
        {ma, Length[monos]}]], {i, nc}]],
    parts = Table[Table[{mc[[1]], Expand[mc[[3]] /. rules]}, {mc, Select[monoCols, #[[2]] == i &]}], {i, nc}]];
  parts = Table[Join[parts[[i]], Table[{cf[[1]], Expand[cf[[2, i]] /. rules]}, {cf, colFr}]], {i, nc}];
  remFr = Expand[remFr /. rules];
  (* the equations: per coordinate, every column times the quotient of the
     common denominator by its own (the lcm over Q, the product of the distinct
     denominators over an algebraic field), read off monomial by monomial *)
  colIdx = AssociationThread[unks -> Range[Length[unks]]];
  ncols = Length[unks];
  nrows = 0; rowOf = <||>;
  (* Sow/Reap, not AppendTo: this loop emits one entry per monomial per column
     per coordinate -- 10^4 of them on the larger rows -- and every AppendTo
     rebuilt the accumulated list. *)
  {entries, rhs} = Reap[
    Do[partsM = {#[[1]], MonicPair[#[[2]], gens]} & /@ parts[[i]];
    remM = MonicPair[remFr[[i]], gens];
    distinct = DeleteDuplicates[Join[partsM[[All, 2, 2]], {remM[[2]]}]];
    (* the common multiple of the distinct denominators and its quotients.
       Over Q (they are free of AlgebraicNumbers -- after the monic normalisation
       the usual case) use the minimal PolynomialLCM.  With AlgebraicNumber[theta]
       coefficients PolynomialLCM has NO number-field path -- it treats an
       AlgebraicNumber coefficient as opaque and returns a spurious factor -- and
       the old radical route (map back to radicals, Cancel[.., Extension ->
       Automatic]) could drop a factor of a special over the extension; both left
       an inconsistent, over-generated system (the Charlwood A2/A3/P8 divergence,
       docs/notes/MATHILDA_DIVERGENCES.md E.2.1).  Instead use the PRODUCT of the distinct
       denominators as the common multiple: any common multiple gives an
       equivalent system -- L is unknown-free, so multiplying the polynomial
       identity by an extra factor preserves its solution set -- and the quotient
       L/dd is the product of the OTHER denominators, exact by construction with
       no field gcd or division.  (The product is larger than the minimal LCM, so
       the system may carry redundant rows that row-reduce to 0 == 0; it stays
       consistent, which is what decides the solve.) *)
    quo = If[FreeQ[distinct, AlgebraicNumber],
      With[{L = Fold[PolynomialLCM, 1, distinct]}, Expand[Cancel[L/#]] & /@ distinct],
      With[{nd = Length[distinct]},
        Table[Expand[Times @@ Delete[distinct, k]], {k, nd}]]];
    dpos[dd_] := Position[distinct, _?(SameQ[#, dd] &), {1}, Heads -> False][[1, 1]];
    Do[If[part[[2, 1]] === 0, Continue[]];
      (* leave the product unexpanded: CoefficientRules expands it internally,
         and its native fmpq_mpoly read-off multiplies the factors natively and
         reads the terms straight out -- avoiding the big Expr Plus that the
         explicit Expand built and Orderless-sorted (the ans_eqn hot spot). *)
      poly = part[[2, 1]] quo[[dpos[part[[2, 2]]]]];
      Do[If[! KeyExistsQ[rowOf, {i, cr[[1]]}], nrows++; rowOf[{i, cr[[1]]}] = nrows];
        Sow[{rowOf[{i, cr[[1]]}], colIdx[part[[1]]]} -> cr[[2]], "lhs"],
        {cr, CoefficientRules[poly, gens]}],
      {part, partsM}];
    poly = remM[[1]] quo[[dpos[remM[[2]]]]];
    Do[If[! KeyExistsQ[rowOf, {i, cr[[1]]}], nrows++; rowOf[{i, cr[[1]]}] = nrows];
      Sow[{rowOf[{i, cr[[1]]}], ncols + 1} -> cr[[2]], "rhs"],
      {cr, CoefficientRules[poly, gens]}],
    {i, nc}],
    {"lhs", "rhs"}][[2]];
  entries = If[entries === {}, {}, First[entries]];
  rhs = If[rhs === {}, {}, First[rhs]];
  If[nrows == 0, Return[<|"sub" -> Thread[unks -> 0], "neq" -> 0|>]];
  (* the solve: exact row reduction of the augmented matrix *)
  (* dense assembly from the {pos -> val} rules.  Each {row, col} is written
     once by the construction above, so a plain overwrite matches the reference
     (rows[r][c] = coeff in parallel_mixed.py).  Assembled ROW BY ROW: an
     assignment into the whole matrix copies a row of the matrix per element,
     one into a single row copies only that row, so the fill drops from
     O(entries x nrows) to O(entries) list copies -- measured 158 ms -> 15 ms on
     a 300 x 140 matrix with 14,000 entries, same result.  (SparseArray, the
     natural one-pass spelling, is not implemented in this kernel: it returns
     unevaluated, and Normal of it silently hands back the SparseArray
     expression itself.) *)
  rowEnts = GroupBy[Join[entries, rhs], #[[1, 1]] &];
  aug = Table[
    Module[{row = ConstantArray[0, ncols + 1]},
      Do[row[[ent[[1, 2]]]] = ent[[2]], {ent, Lookup[rowEnts, r, {}]}];
      row],
    {r, nrows}];
  (* one-step row reduction: with AlgebraicNumber entries the default method
     is two orders of magnitude slower on the systems of the split specials;
     with transcendental parameters the entries are rational functions of the
     parameters and the default method is the one to use (Mathilda: the one-step
     method does not finish on a 20 x 15 system whose entries are linear in two
     parameters, docs/notes/MATHILDA_DIVERGENCES.md A17) *)
  red = If[FreeQ[aug, _Symbol?(! NumericQ[#] &)], RowReduce[aug, Method -> "OneStepRowReduction"], RowReduce[aug]];
  (* with transcendental parameters the entries are rational functions of the parameters:
     their zero is not syntactic, so the pivot test below sees them through Together
     (exact; on rational and AlgebraicNumber entries a no-op) *)
  If[! FreeQ[aug, _Symbol?(! NumericQ[#] &)], red = Map[Together, red, {2}]];
  xs = ConstantArray[0, ncols]; ok = True;
  Do[With[{p = LengthWhile[red[[k]], # === 0 &] + 1},
      Which[p > ncols + 1, Null, p == ncols + 1, ok = False, True, xs[[p]] = red[[k, ncols + 1]]]],
    {k, nrows}];
  If[! ok, Return[<|"sub" -> None, "neq" -> nrows|>]];
  resid = aug[[All, 1 ;; ncols]] . xs - aug[[All, ncols + 1]];
  (* with transcendental parameters in the coefficients the entries are rational functions
     of the parameters, whose zero is not syntactic; over a number field Together is exact *)
  If[TrueQ[$PMDebug], Print["  resid: ", InputForm[resid], "  xs: ", InputForm[xs]]];
  If[AnyTrue[resid, Together[#] =!= 0 &], Throw[{"failed", "internal: solution does not verify"}, "PIM"]];
  sub = Thread[unks -> (back /@ xs)];
  <|"sub" -> sub, "neq" -> nrows|>];


(* iPIM[f, T, opts]
   The body of ParallelIntegrateMixed; ParallelIntegrateMixed wraps it in
   Catch so that the early exits (certificates and failures, raised with
   Throw[..., "PIM"] from inside the prime loop) return from the routine and
   not merely from the loop.  Local variables mirror the Python names:
     detLogs -- realised logands {tau, {a, b}} with known coefficient tau;
     unkLogs -- special primes {p, 0} offered with an unknown coefficient;
     denv    -- the denominator D_v of the rational part (special s-parts and
                Hermite factors);
     rem     -- the residual f - Sum tau D u / u over the realised logands;
     EE      -- the pair D(V) - rem + Sum beta_i D s_i / s_i whose vanishing
                is the linear system.                                        *)
(* AnalyseSteps[f0, T, verbose]
   Steps 1--14 of Algorithm 4 for one integrand over one tower -- the
   classification, the residues and their realisation, the tower specials, the
   units and the residual -- returned as the analysis Association (keys "f",
   "Y", "detLogs", "rootLogs", "unkLogs", "denv", "unitsBase", "unitsComplete", "unitsWhy",
   "rem", "splittable", "specials", "spec", "parent", "T"); an early exit (a
   certificate or a failure) is raised with Throw[..., "PIM"].  The counterpart
   of _analyse in parallel_mixed.py.  Analyse[f, T, verbose] caches it in
   $analyses under Hash[{f, T}] (the key iPIM uses) and returns the key, or the
   status list of the early exit.                                           *)
AnalyseSteps[f0_, T_, verbose_] := Module[
  {gens = T["gens"], q = T["q"], m = T["m"], nc, css, bounds = None,
   Y, f, dlcm, detLogs = {}, unkLogs = {}, rootLogs = {}, pfParts = {}, denv = 1, fl, p, mult, branch, eta, delta, special,
   eP, vP, Dp, tp, texpr, pts, taus, cert, done, seen, cand, rem, ld, nb, db, monos, cs0, cs1,
   V, EE, betas, eqs, unks, sol, sub, frees, y, surf, I0, splittable, newLogs, PP, rts, torsion = {}, got, tinf, lower, nonconst, units = {}, unitsComplete = True, uu0, certd, gammas, B, r2, g0, sunits, sols, uuS, gstar, a2, b2, c2, disc, s2, s, ok, pend, uu, tv,
   pendingClasses = {}, rc, gDir, classes, principal, groups, found, unrealised, sysK, neq, A, key, unitsBase, sunitsAll, spec, tau, cv, tauHi, exps, proved = False, curve, typeE, T0, Dp0, infd, lrTerms, lrL, lrRat, unitsWhy},
  Y = Unique["y"];
  nc = If[q === None, 1, T["n"]];                      (* coordinates carrying the integrand *)
  f = TPad[T, f0]; f = Table[If[i > nc, 0, Can[f[[i]]]], {i, T["n"]}];
  unitsBase = {};
  pmdNote["analysis", <|"T" -> T, "f" -> f|>];
  (* the components must be rational functions of the generators: an opaque
     function would be treated as a constant by the solver *)
  If[! AllTrue[f, RationalFunctionQ[#, gens] &],
    Throw[{"failed", "integrand component is not a rational function of the generators", f}, "PIM"]];
  dlcm = PolynomialLCM @@ (Denominator /@ f);
  fl = Rest[FactorList[dlcm]];
  Do[{p, mult} = fac;
    If[FreeQ[p, Alternatives @@ gens], Continue[]];
    {branch, eta, delta, special} = ClassifyPrime[T, p];
    eP = If[branch, m, 1];
    vP = VP[f, p, T, branch];
    pmdNote["prime", <|"p" -> p, "mult" -> mult, "branch" -> branch, "eta" -> eta, "delta" -> delta, "special" -> special, "vP" -> vP|>];
    If[special,
      AppendTo[unkLogs, {p, 0}];
      If[verbose, Print["  (", p, "): special (multiplicity ", mult, "); candidate log(", p, ")"]];
      Continue[]];
    If[verbose, Print["  (", p, "): ", If[branch, "branch", "unramified"], ", delta = ", delta,
        ", v_P(f) = ", vP, If[vP > -delta, "  [sub-critical]", ""]]];
    tauHi = None;            (* canonical residue of a deeper pole over a constant-coefficient prime *)
    If[vP < -delta,
      denv *= p^Ceiling[(-vP - delta)/eP];
      If[q === None && ! branch,
        (* transcendental tower (pmint's setting): the canonical residue at any
           pole order, computed in kappa(P) with no root substitution, so the
           place may have non-constant coordinates and delta may exceed 1
           (Proposition 7.7, general case) *)
        gDir = ResidueDir[T, p];
        tau = If[gDir =!= None, CanonicalResidueField[T, f, p, gDir, delta, verbose], None];
        If[tau =!= None && ! IsZero[tau],
          pmdNote["residues", <|"p" -> p, "rkind" -> "canonical", "values" -> {tau}|>];
          If[verbose, Print["      canonical residue at order ", -vP, ": ", tau]];
          If[ConstDir[T, p] =!= None,
            tauHi = tau,       (* kappa(P) is algebraic over F: the residues at the places over p, below *)
            cv = CertifyNonconstant[tau, gens];
            Which[cv === True, Throw[{"not elementary", p, tau}, "PIM"],
                  cv === Undecided, Throw[{"failed", "residue constancy undecided", p, tau}, "PIM"],
                  True, AppendTo[detLogs, {tau, TScalar[T, p]}]]]],   (* log(p), coefficient tau *)
      (* deep residues (Proposition 7.6, constant-coefficient case: n = 1, D = d/dx) *)
      If[delta == 1 && ! branch && q =!= None && Length[gens] == 1 && T["derivs"][[1]] === TUnit[T, 0],
        pts = PointsOver[T, p];
        If[pts =!= None,
          taus = DeepResidues[T, f, p, pts, Y];
          pmdNote["residues", <|"p" -> p, "rkind" -> "deep", "values" -> taus, "places" -> pts[[All, 2 ;;]]|>];
          If[verbose, Print["      deep residues at order ", -vP, ": ", taus]];
          If[MemberQ[taus, Undecided], Throw[{"failed", "deep residue sheet undecided", p}, "PIM"]];
          cert = CertifyNonconstant[#, gens] & /@ taus;
          If[MemberQ[cert, True], Throw[{"not elementary", p, First[Pick[taus, cert, True]]}, "PIM"]];
          If[MemberQ[cert, Undecided], Throw[{"failed", "residue constancy undecided", p, First[Pick[taus, cert, Undecided]]}, "PIM"]];
          If[AnyTrue[taus, # =!= 0 &],
            got = If[m == 2, RealisePoints[T, p, pts, taus, Y, verbose], RealiseAtPoints[T, p, pts, taus, verbose]];
            If[got === None, AppendTo[torsion, {p, pts, taus}], detLogs = Join[detLogs, got]]]]]]];
    If[branch && vP <= -delta && (m == 2 || GCD[BranchMult[T, p], m] == 1),
      (* a critical or deeper pole at a branch place P over p (m = 2): with x - x0 = tau^2
         the coordinate f0 has even powers of tau, y and dx odd ones, so f dx has residue
         2 res_p(f0) at P and f1 y contributes nothing: the logarithmic part at p is that
         of the rational function f0, log(x - x_i) with coefficient res_{x_i}(f0) (Trager;
         the remark on branch primes in Part II), computed by ResidueClasses on the
         transcendental copy of the tower.  The same holds for m >= 3 when P is totally
         ramified (p^j || q with gcd(j, m) = 1, one place over each root of p): with
         x - x0 = tau^m the basis element w_i = y^i/E_i has valuation i j mod m, prime
         to m for 0 < i < m, so only the coordinate f0 can reach tau^-1 in f dx, the
         residue is m res(f0), and log(x - x0), of divisor m P, carries res(f0) (y^3 = x,
         f = 1/x: log x = 3 log y). *)
      If[AnyTrue[T["derivs"], AnyTrue[Rest[#], # =!= 0 &] &],
        Throw[{"failed", "critical pole at a branch place with a derivative through y", p}, "PIM"]];
      T0 = Tower[gens, {#[[1]], 0} & /@ T["derivs"], None];
      Dp0 = TowerD[T0, TScalar[T0, p]][[1]];
      rc = ResidueClasses[T0, p, {Can[f[[1]] p/Dp0], 0}, Y, verbose];
      If[rc === None, Throw[{"failed", "residue at a branch place: no constant-coefficient direction", p}, "PIM"]];
      If[StringQ[rc[[1]]], Throw[rc, "PIM"]];
      pmdNote["residues", <|"p" -> p, "rkind" -> "branch", "values" -> If[rc[[4]], "Root objects", rc[[3]][[All, 1]]]|>];
      If[rc[[4]],
        got = RootSumLogand[T0, p, rc[[1]], Can[f[[1]] p/Dp0], verbose];
        If[got === None, Throw[{"failed", "residue values at a branch place are Root objects and the RootSum does not evaluate", p}, "PIM"]];
        AppendTo[rootLogs, got[[1]]]; AppendTo[pfParts, got[[2]]]; Continue[]];
      Do[AppendTo[detLogs, {pr[[1]], TScalar[T, pr[[2]]]}], {pr, rc[[3]]}];
      Continue[]];
    If[vP == -delta || tauHi =!= None,
      (* tau_P = e (f h / Dh)|_P with h = p, or the canonical residue of the deeper pole *)
      If[tauHi =!= None, tp = {tauHi, 0}; texpr = tauHi,
        Dp = TowerD[T, TScalar[T, p]];
        tp = If[q =!= None, TDiv[T, Pscale[eP p, f], Dp], {Can[eP p f[[1]]/Dp[[1]]], 0}];
        texpr = ToY[T, tp, Y]];
      If[branch, Throw[{"failed", "critical pole at a branch place of a radical of degree", m, p}, "PIM"]];   (* m >= 3: left to the ansatz *)
      pts = PointsOver[T, p];
      (* a prime of degree > 4, and every constant-coefficient prime when
         m >= 3: residues in the residue field K[g]/(p) (no roots), the
         residue classes as (prime, sheet polynomial), each realised by
         Hensel lifting and linear algebra over K(c) *)
      If[pts === None || (m >= 3 && ConstDir[T, p] =!= None),
        rc = ResidueClasses[T, p, tp, Y, verbose];
        If[rc === None, Throw[{"failed", "residues over a prime with no constant-coefficient direction", p}, "PIM"]];
        If[StringQ[rc[[1]]] && ! (pts =!= None && rc[[1]] === "failed" && StringContainsQ[rc[[2]], "several sheets"]),
          Throw[rc, "PIM"]];
        If[! StringQ[rc[[1]]],
          {gDir, classes, principal} = rc[[1 ;; 3]];
          pmdNote["residues", <|"p" -> p, "rkind" -> "residue field", "values" -> If[rc[[4]], "Root objects", Join[principal[[All, 1]], classes[[All, 1]]]]|>];
          If[q === None && rc[[4]],
            (* residue values that are Root objects: the whole logarithmic part over p as one RootSum *)
            got = RootSumLogand[T, p, gDir, texpr, verbose];
            If[got === None, Throw[{"failed", "residue values are Root objects and the RootSum does not evaluate", p}, "PIM"]];
            AppendTo[rootLogs, got[[1]]]; AppendTo[pfParts, got[[2]]]; Continue[]];
          Do[AppendTo[detLogs, {pr[[1]], TScalar[T, pr[[2]]]}], {pr, principal}];
          Do[got = RealiseClassAny[T, gDir, {{cl[[2]], cl[[3]]}}, cl[[1]], 12, verbose];
            If[got === None, AppendTo[pendingClasses, {cl[[1]], gDir, cl[[2]], cl[[3]]}], AppendTo[detLogs, got]],
            {cl, classes}];
          Continue[]]];
      taus = ResFmt[ReduceAt[texpr, #, Y]] & /@ pts;
      pmdNote["residues", <|"p" -> p, "rkind" -> "places", "values" -> taus, "places" -> pts[[All, 2 ;;]]|>];
      If[verbose,
        If[q === None, Print["      residues ", taus],
          Print["      places ", ("y=" <> ToString[#[[3]]]) & /@ pts, ": residues ", taus]]];
      cert = CertifyNonconstant[#, gens] & /@ taus;
      If[MemberQ[cert, True],
        Throw[{"not elementary", p, First[Pick[taus, cert, True]]}, "PIM"]];
      If[MemberQ[cert, Undecided],
        Throw[{"failed", "residue constancy undecided", p, First[Pick[taus, cert, Undecided]]}, "PIM"]];
      If[AllTrue[taus, Simplify[# - taus[[1]]] === 0 &],
        If[taus[[1]] =!= 0, AppendTo[detLogs, {taus[[1]], TScalar[T, p]}]];
        Continue[]];
      (* conjugate places or residues that are Root objects: one RootSum logand *)
      If[q === None && (AnyTrue[pts, Head[#[[2]]] === Root &] || AnyTrue[taus, Head[#] === Root &]),
        got = RootSumLogand[T, p, pts[[1, 1]], texpr, verbose];
        If[got =!= None, AppendTo[rootLogs, got[[1]]]; AppendTo[pfParts, got[[2]]]; Continue[]]];
      If[q =!= None && m >= 3,
        got = RealiseAtPoints[T, p, pts, taus, verbose];
        If[got === None, AppendTo[torsion, {p, pts, taus}], detLogs = Join[detLogs, got]];
        Continue[]];
      (* quadratic y-split: disc = s^2 q  =>  factors 2 a g + b -+ s y, N = 4 a p *)
      done = False;
      If[q =!= None,
        Do[gstar = gg;
          If[! (PolynomialQ[p, gstar] && Exponent[p, gstar] == 2), Continue[]];
          {c2, b2, a2} = PadRight[CoefficientList[p, gstar], 3];
          If[! FreeQ[{a2, b2, c2}, gstar] || ! (Head[a2] === Integer || Head[a2] === Rational), Continue[]];
          disc = Can[b2^2 - 4 a2 c2];
          s2 = Can[disc/q];
          s = PowerExpand[Sqrt[Factor[s2]]];
          (* s must lie in K: no algebraic function of the generators (algebraic
             constants such as Sqrt[3] are allowed) *)
          If[Simplify[s^2 - s2] =!= 0 || ! FreeQ[s, Power[b_, e_Rational] /; ! FreeQ[b, Alternatives @@ gens]], Continue[]];
          ok = True; pend = {};
          Do[uu = {Expand[2 a2 gstar + b2], -sg s};
            tv = Pick[taus, Simplify[ReduceAt[uu[[1]] + uu[[2]] Y, #, Y]] === 0 & /@ pts, True];
            If[tv =!= {} && AllTrue[tv, # === tv[[1]] &], AppendTo[pend, {tv[[1]], uu}], ok = False],
            {sg, {1, -1}}];
          If[ok,
            Do[If[tv0[[1]] =!= 0, AppendTo[detLogs, tv0]];
              If[verbose, Print["      y-split factor ", tv0[[2, 1]], " + (", tv0[[2, 2]], ")*y: residue ", tv0[[1]]]],
              {tv0, pend}];
            done = True; Break[]],
          {gg, gens}]];
      If[done, Continue[]];
      got = RealisePoints[T, p, pts, taus, Y, verbose];
      If[got === None, AppendTo[torsion, {p, pts, taus}], detLogs = Join[detLogs, got]]],
    {fac, fl}];
  If[pendingClasses =!= {},
    (* a residue class may be supported over several primes: realise the
       classes with equal value jointly *)
    groups = {};
    Do[found = False;
      Do[If[groups[[i, 2]] === pcl[[2]] && IsZero[groups[[i, 1]] - pcl[[1]]],
          groups[[i, 3]] = Append[groups[[i, 3]], {pcl[[3]], pcl[[4]]}]; found = True; Break[]],
        {i, Length[groups]}];
      If[! found, AppendTo[groups, {pcl[[1]], pcl[[2]], {{pcl[[3]], pcl[[4]]}}}]],
      {pcl, pendingClasses}];
    unrealised = {};
    Do[got = If[Length[grp[[3]]] > 1, RealiseClassAny[T, grp[[2]], grp[[3]], grp[[1]], 12, verbose], None];
      If[got === None, AppendTo[unrealised, {Times @@ (#[[1]] & /@ grp[[3]]), {grp[[1]]}}], AppendTo[detLogs, got]],
      {grp, groups}];
    If[unrealised =!= {}, Throw[{"needs torsion realisation (milestone iii)", unrealised}, "PIM"]]];
  (* the divisor may be realisable only jointly over several primes: by
     torsion on a cubic model (Algorithm 3(d)) *)
  If[torsion =!= {} && m == 2,
    (* ... or not realisable at all: a component of the divisor that is
       provably non-torsion (Proposition 9.4 by reduction mod p) is a
       certificate of non-elementarity (Corollary 7.6).  The certificate is
       tried BEFORE the realisation: a divisor it proves non-torsion is not
       realisable, so the outcome is that of the order realisation first,
       certificate second (parallel_mixed.py), while the group law of
       TorsionRealise over the field of the places (degree 8 for a quadratic
       prime on a cubic) is skipped -- it took minutes where the certificate
       takes a fraction of a second (the elliptic stress cases F108, F109) *)
    infd = InfDivisorData[T, f, detLogs, SelectFirst[gens, ! FreeQ[q, #] &]];
    (* an integral known to be elementary (Trager consulted first, pmtTragerConsult)
       has no non-torsion residue divisor: the certificate search, the slow part of
       a decline here (a degree-8 field for the places, every prime to 1000), is
       skipped *)
    If[TrueQ[$pmtElementaryKnown] && infd =!= "unknown" && verbose,
      Print["  mod-p non-torsion certificate not sought: Trager, consulted first, proved the integral elementary"]];
    certd = If[infd === "unknown" || TrueQ[$pmtElementaryKnown], None, NontorsionDivisor[T, torsion, verbose, infd]];
    pmdNote["torsion", <|"pending" -> ({#[[1]], #[[3]]} & /@ torsion), "nontorsion" -> certd|>];
    If[certd =!= None, Throw[{"not elementary", "residue divisor not torsion: reduction mod p", certd[[1]], certd[[2]]}, "PIM"]];
    got = TorsionRealise[T, torsion, Y, 24, verbose];
    pmdNote["torsionRealised", <|"realised" -> (got =!= None)|>];
    If[got =!= None, detLogs = Join[detLogs, got]; torsion = {},
      If[infd === "unknown" && verbose, Print["  mod-p certificate withheld: the residues of f dx at the places over infinity are not available"]]]];
  If[torsion =!= {}, Throw[{"needs torsion realisation (milestone iii)", {#[[1]], #[[3]]} & /@ torsion}, "PIM"]];

  (* residue at the hypertangent place at infinity (Lemma 8.1) *)
  If[q =!= None && Length[gens] >= 2,
    tinf = VinftyResidue[T, f, Y];
    If[tinf =!= None,
      If[verbose, Print["  v_oo (hypertangent top): delta = 1, v_oo(f) = -1, residue ", ToY[T, tinf, Global`y]]];
      lower = Most[gens];
      nonconst = AnyTrue[Rest[tinf], Can[#] =!= 0 &] || CertifyNonconstant[tinf[[1]], lower] === True;
      If[nonconst, Throw[{"not elementary", "v_oo", tinf}, "PIM"]]]];

  (* tower specials (Theorem 6.1): offered regardless of the integrand *)
  seen = unkLogs[[All, 1]];
  cand = {};
  Do[Do[If[comp === 0, Continue[]];
      Do[If[FreeQ[part, Alternatives @@ gens], Continue[]];
        Do[If[! FreeQ[fac2[[1]], Alternatives @@ gens], AppendTo[cand, fac2[[1]]]],
          {fac2, Rest[FactorList[part]]}],
        (* Can[comp] ONCE: spelled {Numerator[Can[comp]], Denominator[Can[comp]]}
           it canonicalised every derivation component twice, and this scan runs
           over every component of every derivation of the tower. *)
        {part, With[{lrc = Can[comp]}, {Numerator[lrc], Denominator[lrc]}]}],
      {comp, dpair}],
    {dpair, Join[T["derivs"], If[q =!= None, Rest[T["Dw"]], {}]]}];
  Do[If[MemberQ[seen, pp], Continue[]];
    If[ClassifyPrime[T, pp][[4]],
      AppendTo[unkLogs, {pp, 0}]; AppendTo[seen, pp];
      If[verbose, Print["  tower special: candidate log(", pp, ")"]]],
    {pp, DeleteDuplicates[cand]}];

  (* specials over Fbar (Theorem 6.1): on request replace each special p(g)
     with constant coefficients and degree >= 2 by its linear factors g - r *)
  splittable = AnyTrue[unkLogs, Function[pl, AnyTrue[gens,
      PolynomialQ[pl[[1]], #] && Exponent[pl[[1]], #] >= 2 && FreeQ[CoefficientList[pl[[1]], #], Alternatives @@ gens] &]]];
  (* residue-invisible unit candidates (Remark 7.7): the fundamental unit of
     an even-degree radicand from the continued fraction of Sqrt[q]; when the
     search is inconclusive, Proposition 9.4 may certify that no unit exists *)
  (* unitsWhy: how the unit set offered to the ansatz is known to be complete
     (a hypothesis of Proposition 9.2(b)), named in the certificate *)
  unitsWhy = If[q === None, None, "constants only (the radicand involves several generators; no unit search)"];
  If[q =!= None,
    Do[If[! FreeQ[q, Alternatives @@ DeleteCases[gens, g]], Continue[]];
      If[m == 2, unitsWhy = "constants only: one place over infinity (deg q odd)"];
      If[m == 2 && EvenQ[Exponent[q, g]],
        uu0 = FundamentalUnit[q, g];
        If[uu0 =!= None,
          AppendTo[unitsBase, {uu0[[1 ;; 2]], uu0[[3]]}];
          unitsWhy = "the fundamental unit from the periodic continued fraction of y";
          If[verbose, Print["  unit candidate: A + B*y with deg_", g, " B = ", Exponent[uu0[[2]], g]]],
          certd = NontorsionCertificate[q, g];
          pmdNote["unitsNontorsion", <|"certified" -> certd[[1]], "primes" -> If[certd[[1]], certd[[2]], None]|>];
          If[certd[[1]],
            If[verbose, Print["  unit search inconclusive; [oo+ - oo-] certified non-torsion by reduction mod p: ", certd[[2]]]];
            unitsWhy = "constants only: [oo+ - oo-] has infinite order by reduction mod p (Proposition 9.4)";
            unitsComplete = True,
            unitsWhy = None;
            unitsComplete = False]]];
      If[m >= 3 && FreeQ[CoefficientList[q, g], Alternatives @@ gens],
        (* the bounded divisor search at the places at infinity *)
        unitsBase = Join[unitsBase, {#, None} & /@ UnitsGeneral[T, g, None, verbose]];
        unitsComplete = GCD[m, Exponent[q, g]] == 1;
        unitsWhy = If[unitsComplete, "constants only: one place over infinity (gcd(m, deg q) = 1)", None]];
      Break[],
      {g, gens}]];

  (* residual integrand f - Sum tau D u / u.  The subtraction of one logand's
     contribution is ONE Can per coordinate, not two: written as
     Padd[rem, Pscale[-tau, ld]] it canonicalised the scaled term and then the
     sum, and the first of those is thrown away by the second (718 ms of
     Charlwood A27's 1.05 s went into this loop).  Canonicalising the running
     sum at every step is deliberate -- deferring it to one Can at the end is a
     net LOSS (A27 +0.18 s), since the un-cancelled partial sum carries every
     earlier logand's denominator into the next Expand. *)
  rem = f;
  Do[ld = If[q =!= None, TDiv[T, TowerD[T, u[[2]]], u[[2]]], {Can[TowerD[T, u[[2]]][[1]]/u[[2, 1]]], 0}];
    rem = Can /@ (rem - u[[1]] ld),
    {u, detLogs}];
  Do[rem = Can /@ (rem - pf), {pf, pfParts}];                        (* the RootSum logands *)

  pmdNote["analysisEnd", <|"denv" -> denv, "detLogs" -> detLogs, "rootLogs" -> rootLogs, "unkLogs" -> unkLogs[[All, 1]],
    "unitsBase" -> unitsBase[[All, 1]], "unitsComplete" -> unitsComplete, "unitsWhy" -> unitsWhy|>];
    <|"f" -> f, "Y" -> Y, "detLogs" -> detLogs, "rootLogs" -> rootLogs, "unkLogs" -> unkLogs, "denv" -> denv, "unitsBase" -> unitsBase,
      "unitsComplete" -> unitsComplete, "unitsWhy" -> unitsWhy, "rem" -> rem, "splittable" -> splittable, "specials" -> <||>, "spec" -> <||>, "parent" -> <||>, "T" -> T|>];

Analyse[f0_, T_, verbose_: False] := Catch[Module[{key = Hash[{f0, T}]},
  If[! KeyExistsQ[$analyses, key], $analyses[key] = AnalyseSteps[f0, T, verbose]];
  key], "PIM"];

(* AnalysisSpecials[key, split, verbose]
   Steps 5--6 for the specials over Q (split = False) or over Fbar (split =
   True): the special logands and the S'-units over them, {unkLogs, sunits},
   computed once per variant and memoised in the analysis; the factors of a
   split special record their parent.  The counterpart of
   _Analysis.specials.                                                      *)
AnalysisSpecials[key_, split_, verbose_] := Module[{A = $analyses[key], T, gens, q, m, Y, unkLogs, splittable, spec,
    sunitsAll, newLogs, PP, gstar, rts, sols, sunits, uuS},
  T = A["T"]; {gens, q, m} = {T["gens"], T["q"], T["m"]};
  {Y, unkLogs, splittable} = Lookup[A, {"Y", "unkLogs", "splittable"}];
  spec = Lookup[A["specials"], split, None];
  If[spec =!= None, Return[spec]];
    sunitsAll = {};
  If[split && splittable,
    newLogs = {};
    Do[PP = pl[[1]];
      gstar = SelectFirst[gens, PolynomialQ[PP, #] && Exponent[PP, #] >= 2 && FreeQ[CoefficientList[PP, #], Alternatives @@ gens] &, None];
      If[gstar === None, AppendTo[newLogs, pl],
        rts = RR /@ (gstar /. Solve[PP == 0, gstar]);          (* canonical algebraic numbers *)
        Do[AppendTo[newLogs, {gstar - r, 0}]; $analyses[key, "parent", gstar - r] = PP, {r, rts}]],
      {pl, unkLogs}];
    unkLogs = newLogs;
    If[verbose, Print["  specials split over Fbar: ", unkLogs[[All, 1]]]]];

  (* S'-units split over a special prime (Algorithm 4, Step 6: generators of
     O_{S'}^* ): u = a + b y with N(u) = c p^k for a special p, from the norm
     search -- e.g. 1 +- Sqrt[1 - x^2] over the special x of Log[x], needed
     for Log[x] ArcSin[x].  Generators only: constant b first, rational
     coefficients before algebraic ones, at most four per special. *)
     
  If[q =!= None && m == 2,
    Do[gstar = SelectFirst[gens, FreeQ[q, Alternatives @@ DeleteCases[gens, #]] && PolynomialQ[pl[[1]], #] &&
                                  Exponent[pl[[1]], #] >= 1 && FreeQ[CoefficientList[pl[[1]], #], Alternatives @@ gens] &, None];
      If[gstar === None, Continue[]];
      sols = Select[NormSearchAll[q, pl[[1]], gstar, 2, 1], #[[2]] =!= 0 &];
      (* Order the norm solutions so the four-generator cap covers conjugate
         orbits, not just one orbit's several generators.  NormSearchAll returns
         solutions of every norm class c (a^2 - q b^2 = c p^k); Galois-conjugate
         classes -- e.g. A40's c = 1/5 -+ 2I/5 over Q(Sqrt[5], I) -- are DISTINCT
         classes and BOTH are needed to span the log-part ansatz (Mathematica
         collects one generator, both y-signs, from EACH orbit).  The old SortBy
         keys were orbit-blind, so the cap filled all four slots from the first
         orbit's two generators and permanently missed the conjugate orbit ->
         A40 "no solution".  Fix: (1) a TOTAL canonical order (the trailing Re/Im
         keys break every tie deterministically, killing the Solve-branch-order
         non-determinism that made A19 wrong off-gate between runs); (2) a
         round-robin by norm class so the first generators taken are one per
         orbit.  A single-orbit case is left in its original within-orbit order
         (round-robin over one group is the identity), so this neither dedups
         within an orbit (A19 needs two independent same-class generators) nor
         raises the cap (over-completion let the exact solve pick a spurious
         particular solution). *)
      sols = SortBy[sols, {Exponent[#[[2]], gstar],
                           If[AllTrue[Join[CoefficientList[#[[1]], gstar], CoefficientList[#[[2]], gstar]], MatchQ[#, _Integer | _Rational] &], 0, 1],
                           #[[4]],
                           Re[N[#[[3]], 30]], Im[N[#[[3]], 30]],
                           Re[N[#[[1]] /. gstar -> 3/2, 30]], Im[N[#[[1]] /. gstar -> 3/2, 30]]} &];
      sols = With[{grps = GatherBy[sols, RR[#[[3]]] &]},
               Flatten[Table[Select[grps, Length[#] >= j &][[All, j]], {j, Max[Length /@ grps]}], 1]];
      sunits = {};
      Do[If[Length[sunits] >= 4, Break[]];
        Do[uuS = {Expand[sol[[1]]], Expand[sg sol[[2]]]};
          If[! MemberQ[sunits, uuS] && ! MemberQ[sunits, -uuS],
            AppendTo[sunits, uuS];
            If[verbose, Print["  S'-unit over special (", pl[[1]], "): ", uuS[[1]], " + (", uuS[[2]], ")*y  (N = ", sol[[3]], "*(", pl[[1]], ")^", sol[[4]], ")"]]],
          {sg, {1, -1}}],
        {sol, sols}];
      (* torsion classes of the places over the special (cubic models): the
         Miller functions are S'-units too *)
      If[Exponent[q, gstar] == 3,
        With[{ptsS = PointsOver[T, pl[[1]]]},
          If[verbose, Print["  torsion S'-units over (", pl[[1]], "): places ", ptsS]];
          If[ptsS =!= None && AllTrue[ptsS, FreeQ[{#[[2]], #[[3]]}, Alternatives @@ gens] &],
            Do[If[Length[sunits] >= 8, Break[]];
              With[{resS = TorsionOrderAndMiller[q, gstar, ptS, Y]},
                If[verbose, Print["      TorsionOrderAndMiller at ", ptS, " -> ", If[resS === None, None, resS[[1]]]]];
                If[resS =!= None && ! MemberQ[sunits, resS[[2]]],
                  AppendTo[sunits, resS[[2]]];
                  If[verbose, Print["  S'-unit over special (", pl[[1]], "): Miller function of [P - oo] of order ", resS[[1]], " at (", ptS[[2]], ", ", ptS[[3]], ")"]]]],
              {ptS, ptsS}]]]];
      sunitsAll = Join[sunitsAll, {#, None} & /@ sunits],
      {pl, unkLogs}]];
  If[q =!= None && m >= 3 && unkLogs =!= {} && verbose, Print["  S'-units over the specials are not searched for m = ", m]];

  $analyses[key, "specials", split] = {unkLogs, sunitsAll};
  {unkLogs, sunitsAll}];

(* AnalysisColumn[T, kind, u]: the column D u / u of a unit or S'-unit (kind
   "u", u a tuple) or of a special logand (kind "s", u a polynomial), the
   counterpart of _Analysis.column (AnsatzSystem computes the same columns). *)
AnalysisColumn[T_, kind_, u_] := If[kind === "u", TDiv[T, TowerD[T, u], u],
  If[T["q"] =!= None, TDiv[T, TowerD[T, TScalar[T, u]], TScalar[T, u]], TPad[T, {Can[TowerD[T, TScalar[T, u]][[1]]/u]}]]];

iPIM[f0_, T_, OptionsPattern[ParallelIntegrateMixed]] := Module[
  {gens = T["gens"], q = T["q"], m = T["m"], nc, css, verbose = OptionValue["Verbose"], bounds = OptionValue["Bounds"],
   Y, f, dlcm, detLogs = {}, unkLogs = {}, rootLogs = {}, pfParts = {}, denv = 1, fl, p, mult, branch, eta, delta, special,
   eP, vP, Dp, tp, texpr, pts, taus, cert, done, seen, cand, rem, ld, nb, db, monos, cs0, cs1,
   V, EE, betas, eqs, unks, sol, sub, frees, y, surf, I0, split = OptionValue["SplitSpecials"], splittable, newLogs, PP, rts, torsion = {}, got, tinf, lower, nonconst, units = {}, unitsComplete = True, uu0, certd, gammas, B, r2, g0, sunits, sols, uuS, sexp = OptionValue["SpecialExponent"], gstar, a2, b2, c2, disc, s2, s, ok, pend, uu, tv,
   pendingClasses = {}, rc, gDir, classes, principal, groups, found, unrealised, sysK, neq, A, key, unitsBase, sunitsAll, spec, tau, cv, tauHi, exps, proved = False, curve, typeE, T0, Dp0, infd, lrTerms, lrL, lrRat, pmtT0, unitsWhy, hyp},
  Y = Unique["y"];
  nc = If[q === None, 1, T["n"]];                      (* coordinates carrying the integrand *)
  f = TPad[T, f0]; f = Table[If[i > nc, 0, Can[f[[i]]]], {i, T["n"]}];
  (* Steps 1--14 of Algorithm 4 -- the classification, the residues and their
     realisation, the tower specials, the units and the residual -- are
     computed once per integrand and tower and reused by every rung of the
     retry ladder (special exponents, exact bounds, the split of the specials),
     which re-enters at Step 15; the counterpart of _Analysis in
     parallel_mixed.py.  The split variant of Steps 5--6 is memoised below. *)
  key = Hash[{f0, T}];
  A = Lookup[$analyses, key, None];
  If[A === None, A = AnalyseSteps[f0, T, verbose]; $analyses[key] = A];
  {f, Y, detLogs, rootLogs, unkLogs, denv, unitsBase, unitsComplete, unitsWhy, rem, splittable} =
    Lookup[A, {"f", "Y", "detLogs", "rootLogs", "unkLogs", "denv", "unitsBase", "unitsComplete", "unitsWhy", "rem", "splittable"}];

  (* Steps 5--6 for the specials over Q or over Fbar: the special logands and
     the S'-units over them, once per variant *)
  {unkLogs, sunitsAll} = AnalysisSpecials[key, split === True, verbose];
  units = Join[sunitsAll, unitsBase];
  pmdNote["specials", <|"split" -> (split === True), "special" -> unkLogs[[All, 1]], "sunits" -> sunitsAll[[All, 1]]|>];
  pmtVerbose[1, "analysis (Steps 1-14 of Algorithm 4: primes, residues, their realisation, specials, units)",
    "determined logarithms {c, logand}" -> Length[detLogs], "RootSum logands" -> Length[rootLogs],
    "special logands (candidate special primes)" -> (First /@ unkLogs), "units and S'-units" -> Length[units],
    "unit group complete" -> unitsComplete, "residual (after the determined logarithms)" -> rem];
  pmtVerbose[2, "analysis details", "determined logarithms" -> detLogs, "RootSum logands" -> rootLogs, "units" -> (First /@ units)];

  (* Step 15 by Algorithm 6: the special exponents and the degree bounds from
     the shift of the derivation at every place, proved where Proposition
     8.11 applies, the classical guess raised by the retry count elsewhere *)
  If[bounds === None,
    {bounds, exps, proved} = PlaceBounds[key, T, rem, denv, unkLogs, sexp, verbose],
    proved = False;
    exps = Table[Max[0, -VP[rem, pl[[1]], T, q =!= None && Vp[q, pl[[1]], gens] > 0]] + sexp, {pl, unkLogs}]];
  Do[denv *= unkLogs[[i, 1]]^exps[[i]], {i, Length[unkLogs]}];
  monos = Tuples[Range[0, #] & /@ bounds];
  (* one family of coefficients per coordinate: c0[...], c1[...] for m <= 2 *)
  css = Table[cc[i - 1] @@@ monos, {i, nc}];
  cs0 = css[[1]]; cs1 = If[q =!= None, css[[2]], {}];
  V = PadRight[Table[Total[MapThread[#1 Times @@ (gens^#2) &, {css[[i]], monos}]]/denv, {i, nc}], T["n"]];
  gammas = Table[gamma[i], {i, Length[units]}];
  betas = Table[beta[i], {i, Length[unkLogs]}];
  unks = Join[Flatten[css], gammas, betas];
  pmtVerbose[1, "ansatz (Step 15, Algorithm 6): V = Sum c_k monomial/D, plus gamma_i Log[unit_i] + beta_i Log[special_i]",
    "denominator D" -> denv, "degree bounds" -> bounds, "bounds proved (Prop. 8.11)" -> proved,
    "special exponents" -> exps, "candidate logarithms (units, S'-units)" -> Length[units],
    "candidate special logands" -> Length[unkLogs],
    "unknowns" -> ToString[Length[unks]] <> " (" <> ToString[Length[Flatten[css]]] <> " coefficients, " <>
       ToString[Length[gammas]] <> " unit logs, " <> ToString[Length[betas]] <> " special logs)"];
  pmtT0 = If[pmtVerboseQ[1], TimeUsed[], 0];
  (* the system is linear in the unknowns: every basis element of the ansatz
     (a monomial over D_v, a unit or S'-unit logand, a special logand)
     contributes an unknown-free column, and the assembly and the solve run
     over ONE number field (AnsatzSystem, the counterpart of _assemble_field
     in parallel_mixed.py).  The Expr route below -- Together on the
     unknown-bearing pairs, then Solve -- is taken only when a constant of the
     system is not an algebraic number. *)
  sysK = AnsatzSystem[T, rem, denv, units, unkLogs, css, monos, gammas, betas, unks];
  If[sysK === $Failed,
    (* assembled WITHOUT Cancel: with the unknown coefficients present a gcd
       would treat them as variables (catastrophic over an algebraic
       extension), and a spurious common factor only rescales an equation *)
    EE = Together /@ (TowerD[T, V] - rem);
    Do[EE = Together /@ (EE + gammas[[i]] TDiv[T, TowerD[T, units[[i, 1]]], units[[i, 1]]]), {i, Length[units]}];
    Do[EE = Together /@ (EE + betas[[i]] *
        If[q =!= None, TDiv[T, TowerD[T, TScalar[T, unkLogs[[i, 1]]]], TScalar[T, unkLogs[[i, 1]]]],
                       {Can[TowerD[T, {unkLogs[[i, 1]], 0}][[1]]/unkLogs[[i, 1]]], 0}]),
      {i, Length[unkLogs]}];
    eqs = Flatten[If[# === 0, {}, CoefficientRules[Numerator[Together[#]], gens][[All, 2]]] & /@ EE];
    neq = Length[eqs];
    sol = If[eqs === {}, {{}}, Quiet[Solve[Thread[eqs == 0], unks], Solve::svars]],
    neq = sysK["neq"];
    sol = If[sysK["sub"] === None, {}, {sysK["sub"]}]];
  pmtVerbose[1, "linear system (" <> If[sysK === $Failed, "Expr route: Together, Solve", "over one number field: AnsatzSystem, exact row reduction"] <> ")",
    "size" -> ToString[neq] <> " equations x " <> ToString[Length[unks]] <> " unknowns",
    "solve CPU seconds" -> MethodVerbose`TraceSeconds[TimeUsed[] - pmtT0],
    "result" -> If[sol === {}, "no solution", "solved"]];
  pmdNote["solve", <|"gens" -> gens, "bounds" -> bounds, "exps" -> exps, "special" -> unkLogs[[All, 1]], "proved" -> proved,
    "given" -> (OptionValue["Bounds"] =!= None), "denominator" -> denv, "coefficients" -> Length[Flatten[css]],
    "unitLogs" -> Length[gammas], "specialLogs" -> Length[betas], "unknowns" -> Length[unks], "equations" -> neq, "solved" -> (sol =!= {})|>];
  If[verbose, Print["  ansatz: bounds ", bounds, ", ", Length[unks], " unknowns (", Length[Flatten[css]], " coefficients, ",
    Length[gammas], " unit/S'-unit logs, ", Length[betas], " special logs), ", neq, " equations; ",
    If[sol === {}, "no solution", "solved"]]];
  If[sol === {},
    (* Proposition 9.2(b): every bound in force is proved, the logand
       candidates are complete -- the unit group known, the specials split
       over Fbar, none of them over the curve variable, where the S'-units are
       only searched within a bound -- and the residual VERIFIED residue-free.
       Over a curve the inconsistent system shows the residual to be a non-exact
       differential of the second kind (the holomorphic remainder); with no
       curve the same inconsistency is the Proposition itself, and the integrand
       simply has no elementary antiderivative. *)
    curve = Select[gens, ! FreeQ[q, #] &];
    typeE = q =!= None && AnyTrue[unkLogs, FreeQ[#[[1]], Alternatives @@ Complement[gens, curve]] &];
    (* NOT restricted to a tower that carries a curve.  It was, from v0.168 to
       v0.240, as "the T2/T10 false-certificate guard": Mathilda had certified
       1/(x (Log[x]^2 + 1)) (= ArcTan[Log[x]]) and 1/(x^4 - 1) falsely.  But that
       defect was an INCOMPLETE LOGAND SET, not a missing curve -- a ragged
       Transpose[{pts, taus}] in RealisePoints, fixed to Thread in the very commit
       that added the guard, and a Gaussian atom that FreeQ[e, Complex] hid from
       the field, fixed at v0.175 -- so an ELEMENTARY integrand reached an
       inconsistent system.  Both now solve, and this branch is entered only when
       sol === {}, so it is unreachable for them whatever the guard says; that is
       asserted directly, on those integrands, in test_parallelmixedspecial.c.
       Retiring the guard is worth ~50 cases of the 312-case corpus, and the
       stage's own ParametricCertificate (ParallelMixedSpecial.m) has never
       carried it -- it certifies on curve-free towers already. *)
    (* The hypothesis that carries the certificate, and so its label.  (b') needs the
       residual residue-free at the places over infinity as well (then no unit can
       enter: an elementary integral would have no logarithmic part); it is tested
       FIRST, so a residual that satisfies it is filed under (b') whatever the unit
       group.  Otherwise (b) needs the unit set complete (unitsWhy names how: no
       nonconstant unit, the fundamental unit found, or [oo+ - oo-] of infinite
       order by Proposition 9.4).  A residual with residues at infinity and an
       incomplete unit set certifies nothing. *)
    hyp = If[OptionValue["Bounds"] === None && proved && ! typeE && ! (splittable && split =!= True),
      Which[q =!= None && TrueQ[SecondKindAtInfinityQ[T, rem]], "b'", unitsComplete, "b", True, None], None];
    If[hyp =!= None &&
        (* the inner q =!= None is NOT redundant now the outer one is gone: it is
           part of the dispatch that selects the classical single-generator,
           degree-2-curve arm *)
        If[Length[gens] == 1 && q =!= None && m == 2 && T["derivs"][[1]] === {1, 0}, ResidueFree[T, rem, Y], VerifiedResidueFree[rem, T]],
      pmtVerbose[1, "no solution at proved bounds with a complete logand set: a certificate (Proposition 9.2(" <> hyp <> "))"];
      Throw[{"not elementary",
        Which[
          hyp === "b'",
            "holomorphic remainder: the residual, residue-free at every place including those over infinity, is a second-kind differential that is not exact (every bound in force is proved; Proposition 9.2(b'))",
          q =!= None,
            "no solution at proved bounds with a complete unit set -- " <> ToString[unitsWhy] <>
              " -- and a residual residue-free at the finite places (Proposition 9.2(b))",
          True,
            "no solution at proved bounds with a complete logand set and a residue-free residual (Proposition 9.2(b))"],
        bounds}, "PIM"]];
    Throw[Join[{"failed", "no solution within bounds", bounds},
      If[splittable && split =!= True, {"splittable"}, {}], If[! proved, {"guess"}, {}]], "PIM"]];
  sub = First[sol];
  If[sysK === $Failed,
    frees = Complement[unks, sub[[All, 1]]];
    sub = Join[sub, Thread[frees -> 0]] /. (a_ -> b_) :> (a -> (b /. Thread[frees -> 0]));
    If[AnyTrue[EE, Can[# /. sub] =!= 0 &], Throw[{"failed", "internal: solution does not verify", bounds}, "PIM"]]];

  pmtVerbose[1, "solution", "rational part V" -> (Can /@ (V /. sub)),
    "log coefficients gamma, beta" -> ((gammas /. sub) ~Join~ (betas /. sub))];
  pmtVerbose[2, "the solution's substitution", "sub" -> sub];
  y = If[q =!= None, q^(1/m), None];
  surf[u_] := If[q === None, u[[1]], Sum[TPad[T, u][[i + 1]] y^i/T["E"][[i + 1]], {i, 0, T["n"] - 1}]];
  (* the logarithmic part, its conjugate pairs collapsed to real logarithms, arctangents
     and hyperbolic arctangents (logrewrite.m, Rioboo), then y for Y; the RootSums stay *)
  lrTerms = Join[{#[[1]], ToY[T, #[[2]], Y]} & /@ detLogs,
    Table[{gammas[[i]] /. sub, ToY[T, units[[i, 1]], Y]}, {i, Length[units]}],
    Table[{betas[[i]] /. sub, unkLogs[[i, 1]]}, {i, Length[unkLogs]}]];
  (* "RealForm" -> False: the logarithms as they come, deterministically (the
     rewrite is otherwise bounded by the CPU-time $RewriteBudget only) *)
  {lrL, lrRat} = If[OptionValue["RealForm"] === False,
    {Total[#[[1]] Log[#[[2]]] & /@ lrTerms], Can /@ (V /. sub)},
    LogToReal[lrTerms, Can /@ (V /. sub), f, T, Y, verbose]];
  I0 = surf[lrRat] + pmtLogMerge[If[q === None, lrL, lrL /. Y -> y], gens] + Total[rootLogs];
  pmtVerbose[1, "presentation: real form of the logarithmic part (LogToReal, Rioboo; logrewrite.m)",
    "log terms" -> Length[lrTerms], "leaves of the logarithmic part" -> LeafCount[lrL], "answer on the tower" -> I0];
  I0];

(* ------------------------------------------------------------ ParallelMixedData
   One run of the surface entry with the recorder on (pmdNote above), read back
   into an Association.  $analyses is Blocked empty so that the analysis of
   this integrand is computed (and recorded) in this run rather than read from
   the memo of an earlier one; nothing else changes, so the run costs one
   ParallelIntegrateMixed.  The events of one surface call nest by "parent";
   within a surface each "analysis" record opens a block (the tower of the
   base run, or of a model change: a conic parametrised, the cubic model of a
   quartic) whose primes, residues, bounds and ansatz follow it.  The block
   reported is the last one that reached the linear system (else the last). *)
Options[ParallelMixedData] = Options[ParallelIntegrateMixed];
ParallelMixedData[f_, x_Symbol, opts : OptionsPattern[]] := Module[{r, ev},
  {r, ev} = Block[{$pmdOn = True, $pmdEvents = {}, $pmdSurf = 0, $pmdNext = 0, $analyses = <||>},
    With[{rr = ParallelIntegrateMixed[f, x, opts]}, {rr, $pmdEvents}]];
  pmdAssemble[ev, 1, pmtFormalRootSum[r]]];
ParallelMixedData[f_List, T_Association, opts : OptionsPattern[]] := Module[{r, ev},
  {r, ev} = Block[{$pmdOn = True, $pmdEvents = {}, $pmdSurf = 0, $pmdNext = 0, $analyses = <||>},
    With[{rr = ParallelIntegrateMixed[f, T, opts]}, {rr, $pmdEvents}]];
  pmdAssemble[ev, 0, pmtFormalRootSum[r]]];

(* the verdict and the certificate a result carries *)
pmdVerdict[r_] := Which[MatchQ[r, {"not elementary", ___}], "NotElementary", ListQ[r] || r === $Failed, "Failed",
  ! FreeQ[r, ParallelIntegrateMixed], "Failed", True, "Elementary"];
(* the label names the hypothesis the certificate used, as the reason string of
   the throw site in iPIM spells it: "NonconstantResidue" (a residue that is not a
   constant), "ResidueFreeRemainder" only for a residual residue-free at the places
   over infinity too, "HolomorphicRemainder" for a complete unit set (the reason
   says which), "NonTorsion" for a residue divisor proved non-torsion by reduction.
   Named by meaning, not by the numbering of the papers (Part II, Propositions
   9.2(a), 9.2(b'), 9.2(b), 9.4) *)
pmdCertificate[r_] := Which[
  ! MatchQ[r, {"not elementary", ___}] || Length[r] < 2, None,
  ! StringQ[r[[2]]] || r[[2]] === "v_oo", "NonconstantResidue",
  StringContainsQ[r[[2]], "Proposition 9.2(b')"], "ResidueFreeRemainder",
  StringContainsQ[r[[2]], "Proposition 9.2(b)"], "HolomorphicRemainder",
  StringStartsQ[r[[2]], "residue divisor not torsion"], "NonTorsion",
  True, "Trager"];
(* the reason a certificate carries: the residue (9.2a), the hypothesis (9.2b, 9.2b'),
   the non-torsion primes (9.4), or the certificate of another method *)
pmdCertificateReason[r_] := Which[
  ! MatchQ[r, {"not elementary", ___}] || Length[r] < 2, None,
  r[[2]] === "v_oo", "a residue at the hypertangent place at infinity that is not a constant",
  ! StringQ[r[[2]]], "a residue that is not a constant at a normal prime over " <> ToString[r[[2]]],
  True, r[[2]]];
pmdStatus[r_] := Which[r === None, "model change", MatchQ[r, {"failed", _String, ___}], "failed: " <> r[[2]],
  MatchQ[r, {"not elementary", ___}], "not elementary", MatchQ[r, {_String, ___}], r[[1]],
  ! FreeQ[r, ParallelIntegrateMixed], "failed", True, "solved"];

(* pmdTower[T, Yd, back]: the public form of a tower *)
pmdTower[T_, Yd_, back_] := <|"gens" -> T["gens"], "derivs" -> (ToY[T, #, Yd] & /@ T["derivs"]), "q" -> T["q"],
  "m" -> If[T["q"] === None, 1, T["m"]], "y" -> If[T["q"] === None, None, Yd], "back" -> back|>;

(* pmdBlock[blk, Yd, back]: one analysis block (one run of Algorithm 4 on one tower:
   the base run, or a model change -- the Lemma 3.4 rescaling, a conic parametrised,
   the cubic model of a quartic) as an Association whose every record belongs to
   that run: its own "Tower" and "Integrand", then the primes, Hermite denominator,
   logands, units, torsion, bounds and ansatz computed on it *)
pmdBlock[blk_, Yd_, back_] := Module[{T = blk[[1]]["T"], out = <||>, primes = {}, an, spec, solve, bnd, uc, tors},
  out["Tower"] = pmdTower[T, Yd, back];
  out["Integrand"] = ToY[T, blk[[1]]["f"], Yd];
  (* the primes, with their residues *)
  Do[Which[
      e["kind"] === "prime",
        AppendTo[primes, <|"p" -> e["p"], "Branch" -> e["branch"], "Eta" -> e["eta"], "Delta" -> e["delta"], "Special" -> e["special"],
          "Valuation" -> e["vP"], "Residues" -> None|>],
      e["kind"] === "residues" && primes =!= {} && Last[primes]["p"] === e["p"],
        primes[[-1]] = Join[primes[[-1]], <|"Residues" -> e["values"], "ResidueKind" -> e["rkind"]|>,
          If[KeyExistsQ[e, "places"], <|"Places" -> e["places"]|>, <||>]]],
    {e, Rest[blk]}];
  out["Primes"] = primes;
  an = SelectFirst[blk, #["kind"] === "analysisEnd" &, None];
  spec = SelectFirst[Reverse[blk], #["kind"] === "specials" &, None];
  solve = SelectFirst[Reverse[blk], #["kind"] === "solve" &, None];
  bnd = SelectFirst[Reverse[blk], #["kind"] === "bounds" &, None];
  out["HermiteDenominator"] = If[an === None, None, an["denv"]];
  out["Logands"] = If[an === None, None,
    <|"Special" -> If[spec === None, an["unkLogs"], spec["special"]],
      "Residue" -> ({#[[1]], ToY[T, #[[2]], Yd]} & /@ an["detLogs"]),
      "RootSum" -> an["rootLogs"],
      "Units" -> (ToY[T, #, Yd] & /@ Join[If[spec === None, {}, spec["sunits"]], an["unitsBase"]])|>];
  uc = SelectFirst[blk, #["kind"] === "unitsNontorsion" &, None];
  out["Units"] = If[an === None, None,
    <|"Fundamental" -> (ToY[T, #, Yd] & /@ an["unitsBase"]), "SUnits" -> If[spec === None, {}, ToY[T, #, Yd] & /@ spec["sunits"]],
      "Complete" -> an["unitsComplete"], "CompleteBy" -> If[TrueQ[an["unitsComplete"]], an["unitsWhy"], None],
      "NonTorsionAtInfinity" -> If[uc === None, None, uc["primes"]]|>];
  (* the residue divisors no logand realised directly, handed to the torsion
     machinery: their orders when found (Miller functions), whether all were
     realised, and a non-torsion certificate (Proposition 9.4) when one applies *)
  tors = Select[blk, MemberQ[{"torsion", "torsionOrder", "torsionRealised"}, #["kind"]] &];
  out["Torsion"] = <|"Divisors" -> Flatten[Cases[tors, e_ /; e["kind"] === "torsion" :> e["pending"]], 1],
    "Orders" -> Cases[tors, e_ /; e["kind"] === "torsionOrder" :> {e["divisor"], e["order"]}],
    "Realised" -> Replace[Cases[tors, e_ /; e["kind"] === "torsionRealised" :> e["realised"]], {{} -> None, l_List :> And @@ l}],
    "NonTorsion" -> SelectFirst[Cases[tors, e_ /; e["kind"] === "torsion" :> e["nontorsion"]], # =!= None &, None]|>;
  out["Bounds"] = Which[
    solve =!= None && TrueQ[solve["given"]],
      Join[Table[{solve["gens"][[i]], solve["bounds"][[i]], "Option"}, {i, Length[solve["gens"]]}],
        Table[{solve["special"][[i]], solve["exps"][[i]], "Option"}, {i, Length[solve["special"]]}]],
    bnd =!= None, bnd["items"],
    True, None];
  out["Unknowns"] = If[solve === None, None,
    <|"Total" -> solve["unknowns"], "Coefficients" -> solve["coefficients"], "UnitLogs" -> solve["unitLogs"],
      "SpecialLogs" -> solve["specialLogs"], "Equations" -> solve["equations"], "Denominator" -> solve["denominator"], "Solved" -> solve["solved"]|>];
  out];

(* pmdAssemble[ev, id, r]: the Association for the surface call id (0: a pair-form
   call) with final result r.  The analysis keys are those of ONE run, the decisive
   one (the last that reached the linear system, else the last), and "Tower" and
   "Integrand" are that run's own; when the run is a model change the tower BuildTower
   built is "SurfaceTower" (and "SurfaceIntegrand"), and the back-substitution of
   the model's generator comes first in "back".  With several runs every one is
   listed under "Runs", each with its own tower. *)
pmdAssemble[ev_, id_, r_] := Module[{mine, tw, T, Yd, blocks, cur = None, main, out, sback, models, backOf,
    prepasses = {}, pieces, child, attempts, rungs},
  mine = Select[ev, #["surface"] === id &];
  tw = SelectFirst[mine, #["kind"] === "tower" &, None];
  (* the analysis blocks, in order *)
  blocks = {};
  Do[Which[
      e["kind"] === "analysis", If[cur =!= None, AppendTo[blocks, cur]]; cur = {e},
      cur =!= None && MemberQ[{"prime", "residues", "torsion", "torsionOrder", "torsionRealised", "unitsNontorsion", "analysisEnd", "specials", "bounds", "solve"}, e["kind"]],
        AppendTo[cur, e]],
    {e, mine}];
  If[cur =!= None, AppendTo[blocks, cur]];
  main = SelectFirst[Reverse[blocks], AnyTrue[#, #["kind"] === "solve" &] &, If[blocks === {}, None, Last[blocks]]];
  T = If[tw =!= None, tw["T"], None];
  Yd = If[tw =!= None, tw["Y"], ParallelMixed`y];
  sback = If[tw =!= None, tw["back"], {}];
  (* the back-substitution of a block's tower: a model change (conic, cubic model)
     recorded its generator's rules; the Lemma 3.4 rescaling keeps the generators *)
  models = Select[mine, #["kind"] === "model" &];
  backOf[bT_] := With[{mdl = SelectFirst[Reverse[models], #["gens"] === bT["gens"] && #["q"] === bT["q"] &, None]},
    If[mdl === None, sback, Join[mdl["back"], sback]]];
  out = If[main === None, <||>, pmdBlock[main, Yd, backOf[main[[1]]["T"]]]];
  Which[
    main === None,
      out = Join[<|"Tower" -> If[T === None, None, pmdTower[T, Yd, sback]], "Integrand" -> If[tw === None, None, ToY[T, tw["pair"], Yd]]|>,
        <|"Primes" -> {}, "HermiteDenominator" -> None, "Logands" -> None, "Units" -> None,
          "Torsion" -> <|"Divisors" -> {}, "Orders" -> {}, "Realised" -> None, "NonTorsion" -> None|>, "Bounds" -> None, "Unknowns" -> None|>],
    T =!= None && main[[1]]["T"] === T,
      (* the run on the tower BuildTower built: the integrand as it built it *)
      out["Integrand"] = ToY[T, tw["pair"], Yd],
    T =!= None,
      out["SurfaceTower"] = pmdTower[T, Yd, sback];
      out["SurfaceIntegrand"] = ToY[T, tw["pair"], Yd]];
  If[Length[blocks] > 1,
    out["Runs"] = Function[b, Join[pmdBlock[b, Yd, backOf[b[[1]]["T"]]], <|"Decisive" -> (b === main)|>]] /@ blocks];
  rungs = Cases[mine, e_ /; e["kind"] === "rung" :> {e["rung"], pmdStatus[e["result"]]}];
  out["Rungs"] = rungs;
  (* the pre-passes, with what each handed on: Kummer pieces and substitution images *)
  child = Select[ev, #["kind"] === "surface" && #["parent"] === id &];
  Module[{cp = None, groups = {}},
    Do[Which[
        e["kind"] === "prepass" && e["surface"] === id, If[cp =!= None, AppendTo[groups, cp]]; cp = <|"pre" -> e, "items" -> {}, "answered" -> False|>,
        e["kind"] === "prepassAnswered" && e["surface"] === id && cp =!= None, cp["answered"] = True,
        e["kind"] === "tower" && e["surface"] === id, If[cp =!= None, AppendTo[groups, cp]; cp = None],
        cp =!= None && ((e["kind"] === "attempt" && e["surface"] === id) || (e["kind"] === "surface" && e["parent"] === id)),
          cp["items"] = Append[cp["items"], e]],
      {e, ev}];
    If[cp =!= None, AppendTo[groups, cp]];
    Do[With[{pre = g["pre"]},
        attempts = Module[{used = {}},
          Reap[Do[Which[
              it["kind"] === "attempt",
                Sow[Join[<|"Method" -> it["method"], "Integrand" -> it["integrand"], "Result" -> pmtFormalRootSum[it["result"]],
                  "Verdict" -> pmdVerdict[it["result"]], "Certificate" -> pmdCertificate[it["result"]]|>,
                  If[it["method"] === "ParallelMixedTower",
                    With[{c = SelectFirst[g["items"], #["kind"] === "surface" && #["f"] === it["integrand"] && ! MemberQ[used, #["id"]] &, None]},
                      If[c === None, <||>, AppendTo[used, c["id"]]; KeyDrop[pmdAssemble[ev, c["id"], it["result"]], {"Result", "Verdict", "Certificate"}]]],
                    <||>]]],
              (* a sub-call of the u = x^k pre-pass: a surface of its own *)
              it["kind"] === "surface" && pre["name"] === "XPowerReduce" && ! MemberQ[used, it["id"]],
                With[{res = SelectFirst[ev, #["kind"] === "result" && #["surface"] === it["id"] &, <|"result" -> None|>]["result"]},
                  Sow[Join[<|"Method" -> "ParallelMixedTower", "Integrand" -> it["f"]|>, pmdAssemble[ev, it["id"], res]]]]],
            {it, g["items"]}]][[2]] // If[# === {}, {}, First[#]] &];
        If[pre["name"] === "KummerSplit",
          pieces = pmdPieces[attempts];
          out["Pieces"] = pieces];
        AppendTo[prepasses, <|"Name" -> pre["name"], "Image" -> pre["image"], "Variable" -> pre["variable"], "Answered" -> g["answered"],
          "Attempts" -> If[pre["name"] === "KummerSplit", Length[attempts], attempts]|>]],
      {g, groups}]];
  If[prepasses =!= {}, out["Prepasses"] = prepasses];
  With[{v = SelectFirst[Reverse[mine], #["kind"] === "verify" &, None]}, If[v =!= None, out["VerificationUnit"] = v["unit"]]];
  out["Result"] = r; out["Verdict"] = pmdVerdict[r]; out["Certificate"] = pmdCertificate[r];
  If[out["Certificate"] =!= None, out["CertificateReason"] = pmdCertificateReason[r]];
  out];

(* the Kummer pieces: per piece integrand the attempts in order and the one that decided *)
pmdPieces[attempts_List] := Module[{hs = DeleteDuplicates[#["Integrand"] & /@ attempts]},
  Function[h, With[{as = Select[attempts, #["Integrand"] === h &]},
      With[{fin = SelectFirst[as, #["Verdict"] =!= "Failed" &, Last[as]]},
        Join[<|"Integrand" -> h, "Attempts" -> ({#["Method"], #["Verdict"]} & /@ as)|>, fin]]]] /@ hs];

(* the real form of the logarithmic part (Rioboo): a post-processing layer in its own file,
   read into this context (LoadModule resolves src/internal/ like the lazy load of this file).
   When the file is not found the logarithms are kept as they come (this default LogToReal)
   and a line says so *)
LogToReal[terms_, rat_, f_, T_, Y_, verbose_] := {Total[#[[1]] Log[#[[2]]] & /@ terms], rat};
If[! TrueQ[LoadModule["mixed/logrewrite.m"]],
  Print["ParallelMixed: mixed/logrewrite.m not found under src/internal; the logarithmic part is left in its complex form"]];

End[];
EndPackage[];

(* The Integrate`ParallelMixedTower method symbol is a C builtin (see
   src/calculus/integrate.c: builtin_integrate_pmt) that lazily loads this file
   on first use and delegates to ParallelMixed`ParallelIntegrateMixed, so the
   ~1s package load is paid only by sessions that actually reach the method. *)
