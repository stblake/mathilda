#include "info.h"
#include "boxes.h"
#include "symtab.h"

void info_init(void) {
    // Session history
    symtab_set_docstring("Out",
        "Out[n] or %n is the value produced on the nth output line. Out[] or % gives the last "
        "output, and Out[-k] or %%...% (k times) the output k lines back.");

    // Arithmetic
    symtab_set_docstring("Plus",
        "x + y + ... or Plus[x, y, ...] represents a sum of terms.\n"
        "Plus is Flat, Orderless, OneIdentity, Listable, and NumericFunction:\n"
        "nested Plus is auto-flattened, terms are sorted into canonical order,\n"
        "like terms are combined, and integer arguments are summed exactly via\n"
        "GMP (with int64 fast path and BigInt overflow promotion).");
    symtab_set_docstring("Times",
        "x * y * ... or Times[x, y, ...] represents a product of terms.\n"
        "Times is Flat, Orderless, OneIdentity, Listable, and NumericFunction:\n"
        "nested Times is auto-flattened, factors are sorted, like factors are\n"
        "merged into Power, and integer products use exact GMP arithmetic.\n"
        "Numeric zero collapses the product; a Plus factor is left distributed\n"
        "(use Expand to distribute).");
    symtab_set_docstring("Power",
        "x ^ y or Power[x, y] represents x to the power y.\n"
        "Power is Listable, NumericFunction, and OneIdentity. Integer exponents\n"
        "are reduced exactly (repeated squaring on GMP); Rational and Real\n"
        "exponents evaluate numerically when the base is numeric; Power[0, 0]\n"
        "stays Indeterminate; Sqrt[x] is canonicalised to Power[x, 1/2].");
    symtab_set_docstring("DataType",
        "DataType[a]\n"
        "\tgives the element data type of the NDArray a as a string: one of\n"
        "\t\"float64\", \"float32\", \"complex64\", \"complex32\", \"int64\" or \"bool\".\n"
        "\tSet the type when constructing with NDArray[list, DataType -> \"float32\"];\n"
        "\tthe four floating types map onto BLAS's s/d/c/z precisions, \"int64\" holds\n"
        "\tmachine integers and \"bool\" True/False. Returns unevaluated for a\n"
        "\tnon-NDArray argument.");
    symtab_set_docstring("Subtract",
        "x - y or Subtract[x, y] represents x - y; rewritten by the evaluator\n"
        "to Plus[x, Times[-1, y]] so it inherits Plus's flattening and ordering.");
    symtab_set_docstring("Divide",
        "x / y or Divide[x, y] represents x / y. Machine operands (and machine\n"
        "arrays, elementwise) are divided with ONE rounding, which x / y also gets;\n"
        "anything else is rewritten to Times[x, Power[y, -1]].");
    symtab_set_docstring("Sqrt",
        "Sqrt[z]\n"
        "\trepresents the principal square root of z.\n"
        "Sqrt is Listable. Sqrt[z] is canonicalised to Power[z, 1/2]; perfect\n"
        "integer / rational squares reduce to exact form, negative real inputs\n"
        "yield I * Sqrt[-x], and numeric inputs (Real / MPFR / Complex) are\n"
        "evaluated directly. Branch cut along the negative real axis.");
    symtab_set_docstring("Complex",
        "Complex[re, im]\n"
        "\trepresents the complex number re + im I.\n"
        "Complex is the canonical head produced by arithmetic when an Integer,\n"
        "Real, or Rational acquires an imaginary part. Pure-real inputs collapse\n"
        "to the underlying number; im == 0 unwraps to re.");
    symtab_set_docstring("Rational",
        "Rational[n, d]\n"
        "\trepresents the rational number n/d.\n"
        "When n and d are integers, Rational auto-reduces by gcd, normalises\n"
        "the sign onto the numerator, and collapses to an Integer when d == 1.\n"
        "Rationals propagate through Plus / Times exactly via GMP.");
    symtab_set_docstring("IntegerPartitions",
        "IntegerPartitions[n]\n"
        "\tthe partitions of n -- the ways to write n as a sum of positive integer parts,\n"
        "\torder ignored -- in reverse-lexicographic order, parts descending.\n"
        "IntegerPartitions[n, kspec]\n"
        "\tpartitions with a number of parts given by kspec: k (at most k), {k} (exactly k),\n"
        "\t{kmin, kmax}, or {kmin, kmax, dk} (kmin, kmin + dk, ...; a negative dk counts\n"
        "\tdown from kmin to kmax); All or Infinity for any number.\n"
        "IntegerPartitions[n, kspec, sspec]\n"
        "\tparts drawn only from sspec: a list of values (each entry its own part, in\n"
        "\tthe reversed order of the list), or a number s for Range[s]; All is Range[n].\n"
        "IntegerPartitions[n, kspec, sspec, m]\n"
        "\tthe first m (m > 0) or last |m| (m < 0), None for none, or a sequence\n"
        "\tspecification {i}, {i, j} or {i, j, step} as in Take.\n"
        "n and the parts may be rational or negative (Length[IntegerPartitions[n]] is\n"
        "\tPartitionsP[n]). Bad arguments draw IntegerPartitions::rat, ::nninfseq, ::rseq or\n"
        "\t::seq; an infinitely large answer ::undef; a sequence past the end ::take.");
    symtab_set_docstring("PartitionsP",
        "PartitionsP[n]\n"
        "\tthe number p(n) of unrestricted partitions of the integer n: p(0) = 1, p(n) = 0\n"
        "\tfor n < 0, PartitionsP[100] is 190569292. Exact for any machine-integer n, by a\n"
        "\ttable below 1000 and the Hardy-Ramanujan-Rademacher series above.\n"
        "Listable; a packed integer list and Compile answer from the same int64 table\n"
        "\twhile p(n) fits (n <= 405). A non-integer or symbolic n stays unevaluated;\n"
        "\tthe wrong number of arguments draws PartitionsP::argx.\n"
        "IntegerPartitions[n] lists the partitions themselves.");
    symtab_set_docstring("PartitionsQ",
        "PartitionsQ[n]\n"
        "\tthe number q(n) of partitions of the integer n into distinct parts -- by Euler's\n"
        "\ttheorem also the number into odd parts: q(0) = 1, q(n) = 0 for n < 0,\n"
        "\tPartitionsQ[100] is 444793. Exact for any machine-integer n, by a table below\n"
        "\t1000 and Hagis' Rademacher-type series above.\n"
        "Listable; a packed integer list and Compile answer from the same int64 table\n"
        "\twhile q(n) fits (n <= 769). A non-integer or symbolic n stays unevaluated; the wrong\n"
        "\tnumber of arguments draws PartitionsQ::argx.");
    symtab_set_docstring("Mod",
        "Mod[m, n]\n"
        "\tthe remainder of m on division by n, carrying the sign of n (a floored\n"
        "\tmodulus: Mod[-17, 5] is 3).\n"
        "Mod[m, n, d]\n"
        "\tthe representative congruent to m modulo n with d <= r < d + n.\n"
        "\tExact for integers and rationals of any size; Real / MPFR at the input precision;\n"
        "\tother exact numerics too (Mod[Pi, 1] is Pi - 3). Complex and Gaussian arguments use\n"
        "\tthe nearest quotient, m - n Round[(m - d)/n] (Mod[3 + 4 I, 2] is -1).\n"
        "\tMod[m, 0] is Indeterminate (Mod::indet); an infinite m is Indeterminate.\n"
        "\tListable, NumericFunction; packed and Compile fast paths.");
    symtab_set_docstring("Quotient",
        "Quotient[m, n]\n"
        "\tgives the integer quotient of m and n, rounded toward -Infinity\n"
        "\t(floored division), so that n Quotient[m, n] + Mod[m, n] == m.\n"
        "Quotient[m, n, d]\n"
        "\tuses the offset d, matching the three-argument Mod.\n"
        "For complex arguments Quotient performs Gaussian-integer division,\n"
        "rounding the ratio to the nearest Gaussian integer. Exact inputs give\n"
        "exact results; Quotient is Listable.");
    symtab_set_docstring("QuotientRemainder",
        "QuotientRemainder[m, n]\n"
        "\tgives the pair {Quotient[m, n], Mod[m, n]}, so the quotient is\n"
        "\tfloored and the remainder carries the sign of n.\n"
        "QuotientRemainder is Listable; non-numeric arguments are left\n"
        "unevaluated.");
    symtab_set_docstring("GCD",
        "GCD[n1, n2, ...] gives the greatest common divisor of the ni.\n"
        "\tIntegers: the largest integer dividing them all (GCD[] is 0, GCD[n] is |n|).\n"
        "\tRationals: gcd(p1/q1, p2/q2, ...) = gcd(p1, p2, ...) / lcm(q1, q2, ...).\n"
        "\tGaussian integers and rationals (any non-real exact complex argument): the gcd in Z[i],\n"
        "\tnormalised to its first-quadrant associate -- GCD[3 + I, 2] is 1 + I.\n"
        "\tAn inexact argument draws GCD::exact; symbolic arguments stay unevaluated.\n"
        "\tGCD[a, b] LCM[a, b] == a b up to a unit. Flat, Listable, OneIdentity, Orderless.");
    symtab_set_docstring("LCM",
        "LCM[n1, n2, ...] gives the least common multiple of the ni.\n"
        "\tIntegers: the smallest non-negative integer they all divide (0 if any ni is 0).\n"
        "\tRationals: lcm(p1/q1, p2/q2, ...) = lcm(p1, p2, ...) / gcd(q1, q2, ...).\n"
        "\tGaussian integers and rationals: the lcm in Z[i], first-quadrant normalised --\n"
        "\tLCM[3 + I, 2] is 2 + 4 I.\n"
        "\tLCM[] draws LCM::argm and an inexact argument LCM::exact; symbolic arguments stay\n"
        "\tunevaluated. Flat, Listable, OneIdentity, Orderless.");
    symtab_set_docstring("ExtendedGCD",
        "ExtendedGCD[n1, n2, ...] gives the extended GCD {g, {r1, r2, ...}}: g == GCD[n1, n2, ...] and\n"
        "\tg == r1 n1 + r2 n2 + ... (Bezout's identity; it yields modular inverses).\n"
        "\tIntegers: the cofactors are GMP's minimal ones, |r1| < |n2|/(2 g), folded pairwise.\n"
        "\tGaussian integers: a nearest-rounding Euclid in Z[i] with g first-quadrant\n"
        "\tnormalised -- ExtendedGCD[3 + I, 2] is {1 + I, {-I, 2 I}}; the cofactors\n"
        "\tare always a valid Bezout pair.\n"
        "\tA non-integer exact argument draws ExtendedGCD::egcd, an inexact one\n"
        "\tExtendedGCD::exact. Listable.");
    symtab_set_docstring("ChineseRemainder",
        "ChineseRemainder[{r1, r2, ...}, {m1, m2, ...}]\n"
        "\tthe smallest x >= 0 with x == ri (mod mi) for all i; 0 <= x < LCM[m1, m2, ...].\n"
        "ChineseRemainder[{r1, r2, ...}, {m1, m2, ...}, d]\n"
        "\tthe smallest such x >= d.\n"
        "\tThe moduli need not be pairwise coprime: a solution exists iff each pair of\n"
        "\tcongruences agrees modulo the gcd of their moduli; an inconsistent system stays\n"
        "\tunevaluated. Exact via GMP for arbitrary-precision residues and moduli.\n"
        "\tLists that are not equal-length integers with positive moduli draw\n"
        "\tChineseRemainder::pilist; a non-integer d draws ChineseRemainder::int.");
    symtab_set_docstring("Divisible",
        "Divisible[n, m] yields True if n is an integer multiple of m (m | n), else False.\n"
        "Divisible[n, m1, m2, ...]\n"
        "\ttests the chain: n divisible by m1, m1 by m2, and so on.\n"
        "\tWorks for integers of any size, Gaussian integers, rationals and exact numeric\n"
        "\tquantities (Divisible[2 Pi, Pi] is True): the quotient must be an integer or\n"
        "\tGaussian integer. A zero divisor draws Divisible::divz, an inexact argument\n"
        "\tDivisible::exact; symbolic arguments stay unevaluated. Listable.");
    symtab_set_docstring("CoprimeQ",
        "CoprimeQ[n1, n2, ...] yields True if the ni are pairwise relatively prime, else False.\n"
        "CoprimeQ[n]\n"
        "\tyields True if n is a unit (1, -1, I, -I), else False.\n"
        "\tIntegers of any size; when any argument is a Gaussian integer the test is made in\n"
        "\tZ[i] (CoprimeQ[2, 1 + I] is False). Anything else -- a rational, a real, a symbol --\n"
        "\tgives False. CoprimeQ[] is False. Listable, Orderless.");
    symtab_set_docstring("PowerMod",
        "PowerMod[a, b, m] gives a^b mod m, by square-and-multiply.\n"
        "PowerMod[a, -1, m]\n"
        "\tthe modular inverse of a (PowerMod::ninv when gcd(a, m) != 1).\n"
        "PowerMod[a, 1/r, m]\n"
        "\ta modular r-th root of a (PowerMod::root when none exists).\n"
        "\ta and m may be Gaussian integers (integer b), reduced with Mod's nearest quotient.\n"
        "\tA zero modulus draws PowerMod::divz, an inexact or ill-typed argument\n"
        "\tPowerMod::pmod; a negative integer modulus stays unevaluated. Listable.");
    symtab_set_docstring("PrimitiveRoot",
        "PrimitiveRoot[n] gives the smallest primitive root of n: a generator of the unit\n"
        "\tgroup (Z/nZ)*.\n"
        "PrimitiveRoot[n, k]\n"
        "\tthe smallest primitive root of n that is >= k.\n"
        "\tOne exists only for n = 2, 4, p^k or 2 p^k (p an odd prime); otherwise unevaluated.\n"
        "\tAn argument that is not an integer > 1 (> 0 for k) draws PrimitiveRoot::intg.\n"
        "\tListable.");
    symtab_set_docstring("PrimitiveRootList",
        "PrimitiveRootList[n] gives the sorted list of the primitive roots of n in\n"
        "\t{1, ..., |n| - 1}: EulerPhi[EulerPhi[n]] of them when n = 2, 4, p^k or 2 p^k,\n"
        "\tand {} otherwise. The sign of n is ignored. Listable.");
    symtab_set_docstring("MultiplicativeOrder",
        "MultiplicativeOrder[k, n] gives the smallest m >= 1 with k^m == 1 (mod n).\n"
        "MultiplicativeOrder[k, n, {r1, r2, ...}]\n"
        "\tthe smallest m >= 1 with k^m congruent to one of the ri modulo n (a discrete log).\n"
        "\tThe order divides EulerPhi[n]. Unevaluated when gcd(k, n) != 1, when n <= 0, or\n"
        "\twhen no power of k reaches a target. Exact for integers of any size; the discrete\n"
        "\tlog uses Pohlig-Hellman with baby-step giant-step / Pollard rho per prime of the order.");
    symtab_set_docstring("KroneckerSymbol",
        "KroneckerSymbol[n, m] gives the Kronecker symbol (n/m): the Jacobi symbol extended to every "
        "integer m (even, negative or 0) and every integer n. Returns -1, 0 or 1. Listable; packed "
        "and NDArray arguments run on an int64 kernel, and it compiles. Same values as JacobiSymbol.");
    symtab_set_docstring("ModularInverse",
        "ModularInverse[k, n] gives the modular inverse of k modulo n: the r with k r == 1 (mod n), "
        "in [0, n) for n > 0 and in (n, 0] for n < 0. Ordinary or Gaussian integers of any size. "
        "ModularInverse::ninv when gcd(k, n) != 1, ::intnz for n == 0, ::minv for any other "
        "argument (it is not Listable).");
    symtab_set_docstring("JacobiSymbol",
        "JacobiSymbol[n, m] gives the Jacobi symbol (n/m); for prime m it is the Legendre symbol, "
        "+-1 according to whether n is a quadratic residue modulo m (Euler's criterion) and 0 when "
        "m divides n, and it satisfies the law of quadratic reciprocity.\n\n"
        "This is the full Kronecker generalisation: the second argument may be even or non-positive "
        "and the first may be negative.  Returns -1, 0, or 1.  Listable, and exact via GMP for "
        "arbitrary-precision integers.");
    symtab_set_docstring("FindMinimum",
        "FindMinimum[f, {x, x0}]\n"
        "\tsearches for a local minimum of f starting from x = x0.\n"
        "FindMinimum[f, {x, x0, x1}]\n"
        "\tderivative-free 1D search (Brent) using x0 and x1 as the first two "
        "values of x; they seed the bracket and are not bounds.\n"
        "FindMinimum[f, {x, xstart, xmin, xmax}]\n"
        "\tbracketed 1D Brent search on [xmin, xmax] starting from xstart.\n"
        "FindMinimum[f, {{x, x0}, {y, y0}, ...}]\n"
        "\tn-D local minimum from a user-supplied start.\n"
        "FindMinimum[f, {x, y, ...}]\n"
        "\tn-D local minimum auto-starting each variable at 1.\n"
        "FindMinimum[{f, cons}, vars]\n"
        "\tlocal minimum subject to box and Inequality constraints; "
        "{f, c1, c2, ...} And-s the trailing elements.\n"
        "FindMinimum[f, Table[v[i], {i, 1, n}]]\n"
        "\tindexed variables v[k] (also {v[1], v[2], ...}); reported over v[k].\n\n"
        "Methods (Method -> ...):\n"
        "\tAutomatic           picks Brent for 1D, QuasiNewton (BFGS) for n-D.\n"
        "\t\"Brent\"             derivative-free golden-section + parabolic "
        "interpolation; 1D only; honours MPFR WorkingPrecision.\n"
        "\t\"QuasiNewton\"       BFGS with cubic line search; uses analytic "
        "Gradient if given, otherwise central differences; default for n>=2; "
        "honours MPFR WorkingPrecision.\n"
        "\t\"ConjugateGradient\" Polak-Ribiere+ CG with a strong-Wolfe line "
        "search and Powell restarts; lower memory than BFGS for large n; "
        "gradient-based.\n"
        "\t\"Newton\"            full Hessian step via modified Cholesky "
        "factorization; falls back to a steepest-descent step when the "
        "Hessian is not positive definite or unavailable.\n"
        "\t\"LBFGSB\"            limited-memory BFGS (history 10) with box "
        "constraints via active-set projection; O(m*n) per step, so it scales "
        "to large n where QuasiNewton's dense Hessian is O(n^2); aliases "
        "\"LBFGS\", \"LimitedMemoryBFGS\" (a Mathilda extension).\n"
        "\t\"Powell\"            derivative-free conjugate directions with "
        "Brent line search and a rotated-basis restart when a cycle stalls "
        "(lets it leave the kinks of Abs/Max objectives); no gradient, so it "
        "suits non-smooth or black-box objectives, though a local minimum is "
        "not guaranteed there; supports box bounds (not general constraints); "
        "alias \"PrincipalAxis\".\n"
        "\t\"NelderMead\"        derivative-free downhill simplex; no gradient; "
        "robust on smooth black-box objectives (weak on non-smooth -- prefer "
        "\"Powell\" there); supports box bounds (not general constraints).\n"
        "\t\"TNC\"               Hessian-free truncated Newton: inner conjugate "
        "gradient solving the Newton system via Hessian-vector products (finite "
        "differences of the gradient), with active-set box bounds; O(n) memory, "
        "so it scales where \"Newton\" (full symbolic Hessian) cannot, using "
        "truer curvature than \"LBFGSB\"; general constraints via the penalty "
        "wrapper; alias \"TruncatedNewton\".\n"
        "\t\"SLSQP\"             sequential least-squares QP (Han-Powell SQP) "
        "for smooth constrained problems: each step solves a QP (BFGS "
        "Lagrangian-Hessian, linearized constraints) accepted by an L1-penalty "
        "line search; handles equality, inequality AND box constraints "
        "DIRECTLY (not via the penalty wrapper), so it reaches the true "
        "constrained optimum with super-linear local convergence; reduces to "
        "damped-BFGS when unconstrained; alias "
        "\"SequentialQuadraticProgramming\".\n"
        "\t\"COBYLA\"            Powell's derivative-free linear-approximation "
        "trust-region method: models f and every constraint by a linear "
        "approximation and solves a two-stage trust-region subproblem "
        "(feasibility, then a Euclidean-ball objective step) with an L-infinity "
        "penalty merit, a trust radius that grows and shrinks with the step "
        "ratio, and a resolution rho that only decreases; first-order, so slow "
        "on curved valleys (reports cvmit); the only derivative-free "
        "method that accepts general (non-box) constraints, so it suits "
        "non-smooth / black-box CONSTRAINED objectives; equalities handled by "
        "splitting; machine precision only.\n"
        "\t\"COBYQA\"            derivative-free trust-region SQP with QUADRATIC "
        "interpolation models (vs COBYLA's linear): captures curvature, so it "
        "converges tighter on smooth problems and navigates curved valleys "
        "(Rosenbrock) that COBYLA cannot; handles equality + inequality + bound "
        "constraints natively; machine precision only.\n"
        "\t\"NewtonCG\"          line-search truncated Newton: inner CG solves "
        "the Newton system via Hessian-vector products with negative-curvature "
        "truncation, then a Wolfe line search; Hessian-free, scales to large n; "
        "UNCONSTRAINED (rejects constraints, ignores bounds); alias "
        "\"Newton-CG\".\n"
        "\t\"Dogleg\"            trust-region Powell dogleg: blends the Cauchy "
        "and Newton points on the dense Hessian along the dogleg path; falls "
        "back to steepest-to-boundary when the model is not positive definite; "
        "UNCONSTRAINED; alias \"dogleg\".\n"
        "\t\"TrustNCG\"          trust-region Steihaug-Toint truncated CG using "
        "Hessian-vector products only; Hessian-free; UNCONSTRAINED; aliases "
        "\"trust-ncg\", \"TrustRegionNewtonCG\".\n"
        "\t\"TrustExact\"        trust-region with a near-exact More-Sorensen "
        "subproblem on the dense Hessian (Levenberg shift + hard-case branch); "
        "handles indefinite Hessians dogleg cannot; UNCONSTRAINED; alias "
        "\"trust-exact\".\n"
        "\t\"TrustKrylov\"       trust-region GLTR: Lanczos-tridiagonalize the "
        "Hessian in the Krylov space of the gradient (Hessian-vector products), "
        "solve the tridiagonal subproblem exactly; Hessian-free, handles the "
        "indefinite/hard case; UNCONSTRAINED; alias \"trust-krylov\".\n\n"
        "Options:\n"
        "\tMethod              algorithm selector (see above).\n"
        "\tWorkingPrecision    MachinePrecision (double) or a positive digit "
        "count (MPFR; honoured by Brent and BFGS).\n"
        "\tMaxIterations       positive integer cap on outer iterations; "
        "default 500; reaching it emits FindMinimum::cvmit.\n"
        "\tAccuracyGoal        Automatic | Infinity | digits; absolute "
        "tolerance on |f| (and |x| where applicable).\n"
        "\tPrecisionGoal       Automatic | Infinity | digits; relative "
        "tolerance on step size.\n"
        "\tGradient            Automatic (finite differences) or an explicit "
        "list { dfdx1, dfdx2, ... } in the same order as vars.\n"
        "\tStepMonitor         :> body run after each accepted step, with "
        "the variables locally bound to their current values.\n"
        "\tEvaluationMonitor   :> body run on every function/gradient "
        "evaluation.\n\n"
        "FindMinimum has HoldAll and effectively uses Block to localize the "
        "variables; starting values, bounds and option values are evaluated "
        "(so Table[FindMinimum[f, {x, s}], {s, ...}] works).  Returns "
        "{fmin, {x -> xmin, ...}}.");
    symtab_set_docstring("FindMaximum",
        "FindMaximum[f, {x, x0}]\n"
        "\tsearches for a local maximum of f starting from x = x0.\n"
        "FindMaximum[f, {x, x0, x1}]\n"
        "\tderivative-free 1D search (Brent on -f) using x0 and x1 as the first "
        "two values of x; not bounds.\n"
        "FindMaximum[f, {x, xstart, xmin, xmax}]\n"
        "\tbracketed 1D Brent search on [xmin, xmax] starting from xstart.\n"
        "FindMaximum[f, {{x, x0}, {y, y0}, ...}]\n"
        "\tn-D local maximum from a user-supplied start.\n"
        "FindMaximum[f, {x, y, ...}]\n"
        "\tn-D local maximum auto-starting each variable at 0.\n"
        "FindMaximum[{f, cons}, vars]\n"
        "\tlocal maximum subject to box and Inequality constraints.\n\n"
        "Methods (Method -> ...):\n"
        "\tAutomatic           picks Brent for 1D, QuasiNewton (BFGS) for n-D.\n"
        "\t\"Brent\"             derivative-free golden-section + parabolic "
        "interpolation; 1D only; honours MPFR WorkingPrecision.\n"
        "\t\"QuasiNewton\"       BFGS with cubic line search; uses analytic "
        "Gradient if given, otherwise central differences; default for n>=2; "
        "honours MPFR WorkingPrecision.\n"
        "\t\"ConjugateGradient\" Polak-Ribiere CG with line search; lower "
        "memory than BFGS for large n; gradient-based.\n"
        "\t\"Newton\"            full Hessian step via modified Cholesky "
        "factorization; falls back to a steepest-descent step when the "
        "Hessian is not negative definite or unavailable.\n"
        "\t\"LBFGSB\"            limited-memory BFGS (history 10) with box "
        "constraints via active-set projection; O(m*n) per step, so it scales "
        "to large n where QuasiNewton's dense Hessian is O(n^2); aliases "
        "\"LBFGS\", \"LimitedMemoryBFGS\" (a Mathilda extension).\n"
        "\t\"Powell\"            derivative-free conjugate directions with "
        "Brent line search; no gradient, so it suits non-smooth or black-box "
        "objectives; supports box bounds (not general constraints); alias "
        "\"PrincipalAxis\".\n"
        "\t\"NelderMead\"        derivative-free downhill simplex; no gradient; "
        "robust on smooth black-box objectives (weak on non-smooth -- prefer "
        "\"Powell\" there); supports box bounds (not general constraints).\n"
        "\t\"TNC\"               Hessian-free truncated Newton: inner conjugate "
        "gradient solving the Newton system via Hessian-vector products (finite "
        "differences of the gradient), with active-set box bounds; O(n) memory, "
        "so it scales where \"Newton\" (full symbolic Hessian) cannot, using "
        "truer curvature than \"LBFGSB\"; general constraints via the penalty "
        "wrapper; alias \"TruncatedNewton\".\n"
        "\t\"SLSQP\"             sequential least-squares QP (Han-Powell SQP) "
        "for smooth constrained problems: each step solves a QP (BFGS "
        "Lagrangian-Hessian, linearized constraints) accepted by an L1-penalty "
        "line search; handles equality, inequality AND box constraints "
        "DIRECTLY (not via the penalty wrapper), so it reaches the true "
        "constrained optimum with super-linear local convergence; reduces to "
        "damped-BFGS when unconstrained; alias "
        "\"SequentialQuadraticProgramming\".\n"
        "\t\"COBYLA\"            Powell's derivative-free linear-approximation "
        "trust-region method: models f and every constraint by a linear "
        "approximation and solves a two-stage trust-region LP (feasibility then "
        "objective) with an L-infinity penalty merit; the only derivative-free "
        "method that accepts general (non-box) constraints, so it suits "
        "non-smooth / black-box CONSTRAINED objectives; equalities handled by "
        "splitting; machine precision only.\n"
        "\t\"COBYQA\"            derivative-free trust-region SQP with QUADRATIC "
        "interpolation models (vs COBYLA's linear): captures curvature, so it "
        "converges tighter on smooth problems and navigates curved valleys "
        "(Rosenbrock) that COBYLA cannot; handles equality + inequality + bound "
        "constraints natively; machine precision only.\n"
        "\t\"NewtonCG\"          line-search truncated Newton: inner CG solves "
        "the Newton system via Hessian-vector products with negative-curvature "
        "truncation, then a Wolfe line search; Hessian-free, scales to large n; "
        "UNCONSTRAINED (rejects constraints, ignores bounds); alias "
        "\"Newton-CG\".\n"
        "\t\"Dogleg\"            trust-region Powell dogleg: blends the Cauchy "
        "and Newton points on the dense Hessian along the dogleg path; falls "
        "back to steepest-to-boundary when the model is not positive definite; "
        "UNCONSTRAINED; alias \"dogleg\".\n"
        "\t\"TrustNCG\"          trust-region Steihaug-Toint truncated CG using "
        "Hessian-vector products only; Hessian-free; UNCONSTRAINED; aliases "
        "\"trust-ncg\", \"TrustRegionNewtonCG\".\n"
        "\t\"TrustExact\"        trust-region with a near-exact More-Sorensen "
        "subproblem on the dense Hessian (Levenberg shift + hard-case branch); "
        "handles indefinite Hessians dogleg cannot; UNCONSTRAINED; alias "
        "\"trust-exact\".\n"
        "\t\"TrustKrylov\"       trust-region GLTR: Lanczos-tridiagonalize the "
        "Hessian in the Krylov space of the gradient (Hessian-vector products), "
        "solve the tridiagonal subproblem exactly; Hessian-free, handles the "
        "indefinite/hard case; UNCONSTRAINED; alias \"trust-krylov\".\n\n"
        "Options:\n"
        "\tMethod              algorithm selector (see above).\n"
        "\tWorkingPrecision    MachinePrecision (double) or a positive digit "
        "count (MPFR; honoured by Brent and BFGS).\n"
        "\tMaxIterations       positive integer cap on outer iterations; "
        "default 500.\n"
        "\tAccuracyGoal        Automatic | Infinity | digits; absolute "
        "tolerance on |f| (and |x| where applicable).\n"
        "\tPrecisionGoal       Automatic | Infinity | digits; relative "
        "tolerance on step size.\n"
        "\tGradient            Automatic (finite differences) or an explicit "
        "list { dfdx1, dfdx2, ... } in the same order as vars.  The gradient "
        "is taken with respect to f, not -f.\n"
        "\tStepMonitor         :> body run after each accepted step, with "
        "the variables locally bound to their current values.\n"
        "\tEvaluationMonitor   :> body run on every function/gradient "
        "evaluation.\n\n"
        "FindMaximum has HoldAll and effectively uses Block to localize the "
        "variables.  Internally maximises by minimising -f, then negates the "
        "objective value in the result.  Returns {fmax, {x -> xmax, ...}}.");
    symtab_set_docstring("NMinimize",
        "NMinimize[f, x]\n"
        "\tsearches for a global minimum of f with respect to x.\n"
        "NMinimize[f, {x, y, ...}]\n"
        "\tglobal minimum with respect to several variables.\n"
        "NMinimize[{f, cons}, vars]\n"
        "\tglobal minimum of f subject to the constraints cons (a single "
        "constraint, an And of constraints, or additional list elements "
        "{f, c1, c2, ...} that are implicitly And-ed).\n\n"
        "Variables may be given as bare symbols, {x, lo, hi} search-interval "
        "specs, or indexed variables x[i]; a held generator such as "
        "Table[x[i], {i, 1, n}] or Array[x, n] for the variables (and "
        "Table[...] for the constraints) is expanded automatically.\n\n"
        "Constraints may be equalities (==), inequalities (<, <=, >, >=), "
        "chained inequalities, and their And combinations.  Disjunctive (Or) "
        "constraints c1 || c2 are also supported: a point is feasible if it "
        "satisfies at least one branch.  Scalar integer "
        "variables are declared with Element[x, Integers] in the variable list "
        "or the constraints.  An empty feasible set returns "
        "{Infinity, {x -> Indeterminate, ...}}.\n\n"
        "Methods (Method -> ...):\n"
        "\tAutomatic            uses DifferentialEvolution.\n"
        "\t\"DifferentialEvolution\" DE/rand/1/bin with Deb feasibility rules; "
        "the default global engine.\n"
        "\t\"NelderMead\"          downhill-simplex search with random restarts.\n"
        "\t\"RandomSearch\"        multiple random starts refined by a local "
        "solver.\n"
        "\t\"SimulatedAnnealing\"  Metropolis search with geometric cooling.\n"
        "\t\"SHGO\"                Simplicial Homology Global Optimization "
        "(Endres, Sandrock & Focke 2018; cf. scipy.optimize.shgo): samples the "
        "bounded box, builds a graph, and starts one local search from each "
        "\"minimizer pool\" vertex (a point better than all its graph "
        "neighbours), so every basin is reached with few local searches.\n"
        "\t\"DualAnnealing\"       Generalized Simulated Annealing (Tsallis & "
        "Stariolo 1996; cf. scipy.optimize.dual_annealing): a heavy-tailed "
        "visiting distribution and a generalized Metropolis acceptance rule with "
        "reannealing, plus a local search after each Markov chain.\n"
        "\t\"DIRECT\"              DIviding RECTangles (Jones, Perttunen & "
        "Stuckman 1993; locally-biased DIRECT-L of Gablonsky & Kelley 2001; cf. "
        "scipy.optimize.direct): a deterministic Lipschitzian search that "
        "normalizes the box to the unit hypercube and repeatedly subdivides the "
        "\"potentially optimal\" cells (those on the lower-right hull of the "
        "(size, value) trade-off), needing no derivatives or random seed.\n"
        "\t\"BasinHopping\"        Monte-Carlo minimization (Wales & Doye 1997; "
        "cf. scipy.optimize.basinhopping): each step randomly perturbs the current "
        "point, LOCALLY MINIMIZES it (the \"quench\"), and accepts the move by a "
        "Metropolis rule on the two locally-minimized energies, with an adaptive "
        "step size targeting a fixed acceptance rate, returning to the best "
        "minimum after 5 non-improving hops; strong on funnel-shaped "
        "landscapes.\n"
        "\tThe global best is polished with the exact local optimizer.  A "
        "method may be given with sub-options as {\"Name\", \"SearchPoints\" -> "
        "n, \"ScalingFactor\" -> F, \"CrossProbability\" -> cr, \"RandomSeed\" "
        "-> s}.  \"NelderMead\" also takes the simplex coefficients "
        "\"ReflectRatio\" (default 1), \"ExpandRatio\" (default 2), "
        "\"ContractRatio\" (default 0.5), \"ShrinkRatio\" (default 0.5), and "
        "\"Tolerance\" (convergence threshold), and \"InitialPoints\" -> "
        "{{x1,...}, ...} to seed the initial simplex.  \"SimulatedAnnealing\" "
        "takes \"SearchPoints\" -> K (number of annealing chains, default 1), "
        "\"PerturbationScale\" -> s (trial-step scale, default 1), and "
        "\"BoltzmannExponent\" -> f (uphill acceptance probability Exp[f[i, df, "
        "f0]]; Automatic keeps the built-in -df/T).  \"SHGO\" takes "
        "\"SamplingMethod\" -> \"Simplicial\" | \"Sobol\" | \"Halton\" (default "
        "\"Simplicial\": the exact Kuhn-triangulation graph, best for low "
        "dimension and falling back to \"Sobol\" above 7 variables; \"Sobol\" and "
        "\"Halton\" are low-discrepancy point sets whose connectivity is a "
        "k-nearest-neighbour graph, a documented approximation of scipy's "
        "Delaunay pool), \"SearchPoints\" -> n (number of sampling points, "
        "default 100), \"Iterations\" -> k (sampling/refinement rounds, default "
        "1; stops early once no new local minimum appears), and \"RandomSeed\" "
        "-> s (the QMC digital/fractional shift).  \"DualAnnealing\" takes "
        "\"VisitingParameter\" -> qv (visiting-distribution shape in (1, 3], "
        "default 2.62), \"AcceptanceParameter\" -> qa (acceptance shape in "
        "[-1e4, -5], default -5), \"InitialTemperature\" -> T0 (default 5230), "
        "\"RestartTemperatureRatio\" -> r (reanneal once the temperature falls "
        "below T0 r, default 2*^-5), \"LocalSearch\" -> True | False (run the "
        "per-chain local search, default True), \"SearchPoints\" -> K "
        "(independent chains, default 1), and \"RandomSeed\" -> s; MaxIterations "
        "is the per-chain temperature-step budget (default 1000).  "
        "\"DIRECT\" takes \"LocallyBiased\" -> True | False (True, the default, "
        "is DIRECT-L, biased toward the incumbent and best for few minima; False "
        "is the original unbiased DIRECT, better for many minima), \"Epsilon\" -> "
        "e (potentially-optimal slack, default 1*^-4), \"MaxFunctionEvaluations\" "
        "-> m (objective-evaluation budget, default 1000 n), \"MaxIterations\" -> "
        "k (division-round budget, default 1000), \"VolumeTolerance\" -> v and "
        "\"LengthTolerance\" -> l (stop once the incumbent cell is smaller than "
        "these fractions of the box, defaults 1*^-16 and 1*^-6), and \"MinValue\" "
        "-> f* with \"MinValueTolerance\" -> rt (stop once within relative rt of "
        "a known optimum f*).  "
        "\"BasinHopping\" takes \"Temperature\" -> T (Metropolis temperature, "
        "default 1), \"StepSize\" -> s (initial random-displacement half-width, "
        "default 0.5), \"StepInterval\" -> k (hops between step-size adaptations, "
        "default 50), \"TargetAcceptanceRate\" -> r (the acceptance rate the "
        "adaptation aims for, default 0.5), \"StepFactor\" -> a (step-size "
        "adjustment factor in (0,1), default 0.9), \"SuccessIterations\" -> m "
        "(stop a run once the best stalls for m hops; Automatic disables it), "
        "\"SearchPoints\" -> K (independent multi-start runs, default 2), and "
        "\"RandomSeed\" -> seed; MaxIterations is the hop count (default 100).  "
        "\"PostProcess\" (any "
        "method) controls the final exact local polish: True | Automatic | a "
        "named local method (\"InteriorPoint\", \"FindMinimum\", \"KKT\", ...) "
        "turn it on; False | None return the raw global-search point.  "
        "\"PenaltyFunction\" (any method) is the function applied to each "
        "constraint's violation when scoring infeasible points during the "
        "search: Automatic | None keep the built-in squared penalty; a pure "
        "function or function symbol (#^2 &, (10 #) &, Sqrt, ...) replaces it "
        "(Automatic is #^2 &).\n\n"
        "Options:\n"
        "\tMethod               global-search selector (see above).\n"
        "\tWorkingPrecision     MachinePrecision, or a positive digit count "
        "(MPFR refinement of unconstrained/box continuous problems).\n"
        "\tMaxIterations        Automatic or a positive integer cap on "
        "generations; default 100.\n"
        "\tAccuracyGoal         Automatic | Infinity | digits.\n"
        "\tPrecisionGoal        Automatic | Infinity | digits.\n"
        "\tEvaluationMonitor    :> body run on every objective evaluation.\n"
        "\tStepMonitor          :> body (accepted).\n\n"
        "NMinimize is Protected but NOT HoldAll (matching Mathematica); its "
        "variables should be unbound symbols, which evaluate to themselves.  "
        "During the search their values are set and restored Block-style, so an "
        "unbound variable is not left modified.  The search is deterministic for "
        "a fixed RandomSeed.  At "
        "MachinePrecision the objective and constraints are auto-compiled to "
        "bytecode for the trial-point loop, falling back to the interpreter "
        "where a construct cannot be compiled.  Expected numeric-domain messages "
        "(e.g. Power::infy from a 1/0 in a gradient on a non-differentiable "
        "ridge) are quieted during the search.  Returns {fmin, {x -> xmin, "
        "...}}.");
    symtab_set_docstring("NMaximize",
        "NMaximize[f, x]\n"
        "\tsearches for a global maximum of f with respect to x.\n"
        "NMaximize[f, {x, y, ...}]\n"
        "\tglobal maximum with respect to several variables.\n"
        "NMaximize[{f, cons}, vars]\n"
        "\tglobal maximum of f subject to the constraints cons.\n\n"
        "NMaximize (Protected, not HoldAll) shares NMinimize's methods, options, and "
        "constraint/domain handling.  Internally maximises by minimising -f, "
        "then negates the objective value in the result.  Returns "
        "{fmax, {x -> xmax, ...}}.");
    symtab_set_docstring("Minimize",
        "Minimize[f, x]\n"
        "\tminimizes f exactly with respect to x.\n"
        "Minimize[f, {x, y, ...}]\n"
        "\texact minimum with respect to several variables.\n"
        "Minimize[{f, cons}, vars]\n"
        "\texact minimum of f subject to the constraints cons (a single "
        "constraint or an And of equalities (==), inequalities (<, <=, >, >=) and "
        "chained inequalities a <= x <= b; additional list elements {f, c1, c2, "
        "...} are implicitly And-ed; Element[{vars}, Integers] over every variable "
        "selects the Integers domain).\n"
        "Minimize[..., dom]\n"
        "\tconstrains the variables to the domain dom (Reals, the default, or "
        "Integers).\n\n"
        "Minimize finds a GLOBAL minimum and returns {f_min, {x -> x_min, ...}}.  "
        "Exact input yields an exact result (Integer / Rational / radical / Root[] "
        "values, radical answers in simplified form); with inexact (approximate) "
        "input it calls NMinimize.  Special return forms: {-Infinity, {x -> "
        "Indeterminate, ...}} with the Minimize::natt message when f is unbounded "
        "below, and {Infinity, {x -> Indeterminate, ...}} with Minimize::infeas when "
        "the constraints are infeasible.\n\n"
        "Scope over the Reals: univariate polynomial and piecewise (Abs) "
        "objectives; multivariate polynomials with isolated critical points, "
        "separable sums (minimised block by block, constant multiples included) "
        "and flat valleys (positive-dimensional minima, via quantifier "
        "elimination); polynomial objectives under polynomial constraints (KKT "
        "active-set enumeration, an extreme-value shortcut on compact regions, "
        "linear programs); rational objectives p/q whose denominator has a strict "
        "sign on the region (a pole on an open boundary is allowed); radical and "
        "fractional-power objectives.  Over the Integers: bounded regions (integer "
        "linear programs included) and Diophantine equality families.  Every "
        "result is backed by an exact decision procedure (Solve/Reduce over the "
        "reals, the exact real-algebraic sign oracle); a case that cannot be "
        "decided exactly, or an infimum that is not attained, is left unevaluated "
        "rather than guessed.\n\n"
        "Option TimeConstraint -> t (default 30 seconds; Infinity for no limit) "
        "bounds the whole call; on expiry the expression is left unevaluated.  "
        "Minimize is Protected (not HoldAll).");
    symtab_set_docstring("Maximize",
        "Maximize[f, x]\n"
        "\tmaximizes f exactly with respect to x.\n"
        "Maximize[f, {x, y, ...}] / Maximize[{f, cons}, vars] / Maximize[..., dom]\n"
        "\tas Minimize, for the global maximum.\n\n"
        "Maximize (Protected, not HoldAll) shares Minimize's engine, scope, the "
        "TimeConstraint option (bounding the whole call), and constraint/domain "
        "handling; internally it maximises by minimising -f and negates the "
        "objective value in the result.  Returns {f_max, {x -> x_max, ...}}, "
        "{Infinity, {x -> Indeterminate, ...}} with Maximize::natt when f is "
        "unbounded above, or {-Infinity, ...} with Maximize::infeas when the "
        "constraints are infeasible.");
    symtab_set_docstring("FindRoot",
        "FindRoot[f, {x, x0}]\n"
        "\tsearches for a numerical root of f starting from x = x0.\n"
        "FindRoot[lhs == rhs, {x, x0}]\n"
        "\tsearches for a numerical solution to the equation.\n"
        "FindRoot[f, {x, x0, x1}]\n"
        "\tuses the secant method with x0 and x1 as the first two approximations, "
        "switching to Brent's method once two iterates bracket a root.\n"
        "FindRoot[f, {x, xstart, xmin, xmax}]\n"
        "\tuses Brent's method on the bracket [xmin, xmax].\n"
        "FindRoot[{f1, f2, ...}, {{x, x0}, {y, y0}, ...}]\n"
        "\tsearches for a simultaneous numerical root of the system.\n"
        "FindRoot[F[x, y] == {a, b}, {{x, x0}, {y, y0}}]\n"
        "\tsolves a vector equation; F may be an opaque (NumericQ-guarded) function "
        "returning a vector, whose Jacobian is then taken by finite differences.\n\n"
        "Options: Method (Automatic | 'Newton' | 'Secant' | 'Brent'). The default is "
        "Automatic, which selects by the starting spec: Newton for {x, x0}, a secant "
        "variant for {x, x0, x1}, and Brent for the bracket {x, xstart, xmin, xmax}. "
        "Further options: WorkingPrecision (digit count, Integer or Real), MaxIterations "
        "(positive integer), AccuracyGoal, PrecisionGoal, DampingFactor, Jacobian (an "
        "n x n matrix for n equations; {{d}} or d for one), StepMonitor, "
        "EvaluationMonitor.  Every method runs at WorkingPrecision; a machine solve "
        "whose values overflow a double is rerun in arbitrary precision.  FindRoot has "
        "HoldAll and effectively uses Block to localize variables.");

    symtab_set_docstring("NResidue",
        "NResidue[expr, {z, z0}]\n"
        "\tnumerically finds the residue of expr near z = z0 (the coefficient of "
        "(z - z0)^-1 in the Laurent expansion) by integrating around a small circle "
        "in the complex plane.\n"
        "NResidue[{e1, e2, ...}, {z, z0}]\n"
        "\tthreads element-wise over the first argument.\n\n"
        "Works for essential singularities where the symbolic Residue (which needs a "
        "power series) cannot. Cannot distinguish a tiny spurious residual from a true "
        "zero -- Chop the result when needed; returns an incorrect value if the contour "
        "encloses another singularity or crosses a branch cut.\n\n"
        "Options: Radius (contour radius, default 1/100, or Automatic), WorkingPrecision, "
        "AccuracyGoal (default MachinePrecision), PrecisionGoal, MaxRecursion (max "
        "contour refinements, default 10), Method ('Trapezoidal').");
    symtab_set_docstring("Residue",
        "Residue[f, {z, z0}]\n"
        "\tgives the residue of f at the isolated singularity z = z0 -- the "
        "coefficient of (z - z0)^-1 in the Laurent expansion of f.\n\n"
        "Computed by power-series expansion, so a residue is found only where f "
        "admits a Laurent series at z0. Returns unevaluated at branch points "
        "(fractional-power expansions) and when no series can be produced. See "
        "NResidue for a numerical alternative that also handles essential "
        "singularities.");
    symtab_set_docstring("ND",
        "ND[expr, x, x0]\n"
        "\tgives a numerical approximation to the derivative of expr with respect "
        "to x at the point x0.\n"
        "ND[expr, {x, n}, x0]\n"
        "\tgives a numerical approximation to the n-th derivative.\n"
        "ND[{e1, e2, ...}, x, x0]\n"
        "\tthreads element-wise over the first argument.\n\n"
        "Default Method -> EulerSum uses Richardson extrapolation of forward, "
        "direction-Scale finite differences (works for non-analytic expr; needs "
        "integer n >= 0). Method -> NIntegrate uses Cauchy's integral formula via "
        "NResidue (needs expr analytic near x0; allows fractional/complex order). "
        "ND cannot recognize small numbers that should be zero -- Chop if needed.\n\n"
        "Options: Method (EulerSum | NIntegrate), Scale (step size / contour radius / "
        "complex direction, default 1), Terms (EulerSum starting extrapolation depth, "
        "default 7; grown adaptively to meet AccuracyGoal), WorkingPrecision, "
        "AccuracyGoal (default MachinePrecision), PrecisionGoal, MaxRecursion.");
    symtab_set_docstring("NSeries",
        "NSeries[f, {x, x0, n}]\n"
        "\tgives a numerical approximation to the series expansion of f about "
        "x = x0, including the terms (x - x0)^-n through (x - x0)^n, as a "
        "SeriesData object.\n\n"
        "f is sampled on a circle in the complex plane centred at x0 and a "
        "discrete Fourier transform of the samples recovers the Taylor or "
        "Laurent coefficients (Cauchy's integral formula). The region of "
        "convergence is the annulus, containing the sampled circle, where f is "
        "analytic. Works for essential singularities (e.g. Sin[x + 1/x]) where "
        "the symbolic Series cannot. Returns an incorrect result if the disk "
        "centred at x0 contains a branch cut of f; for a Laurent series the "
        "SeriesData neglects higher-order poles. No effort is made to justify "
        "the precision of the coefficients, and small spurious residuals are "
        "not recognised as zero. The sample count is grown adaptively (doubling "
        "the DFT size) until the coefficients settle within AccuracyGoal, and a "
        "NSeries::accgl warning is issued if the goal is not reached; Chop the "
        "result when needed.\n\n"
        "Options: Radius (radius of the sampled circle, default 1), "
        "WorkingPrecision (default MachinePrecision), AccuracyGoal (default "
        "MachinePrecision), PrecisionGoal.");
    symtab_set_docstring("NLimit",
        "NLimit[expr, z -> z0]\n"
        "\tnumerically finds the limiting value of expr as z approaches z0.\n\n"
        "A geometric sequence of sample points approaching z0 is constructed "
        "(z0 may be finite, complex, or an infinite point such as Infinity or "
        "I Infinity) and the limit is recovered by sequence acceleration. "
        "Method -> Automatic (default) runs both Richardson/Romberg and Wynn's "
        "epsilon and keeps the most self-consistent estimate, so branch-point / "
        "fractional-power approaches (which Richardson alone mishandles) are "
        "resolved accurately (Levin's u-transform also participates when the "
        "samples are settling). Method -> EulerSum forces Richardson/Romberg; "
        "Method -> SequenceLimit forces Wynn's epsilon; Method -> \"Levin\" "
        "forces Levin's transformation (\"LevinU\" | \"LevinT\" | \"LevinV\" "
        "select the u/t/v variant). expr must be numerical when z is numerical. "
        "Small spurious residuals are not recognised as zero -- Chop if needed. "
        "An expression whose sampled values oscillate with a non-decaying "
        "envelope has no limit: NLimit::osc is issued and the form is returned "
        "unevaluated, rather than reporting the meaningless extrapolant.\n\n"
        "Options: Method (Automatic | EulerSum | SequenceLimit | \"Levin\"), WorkingPrecision (default "
        "MachinePrecision), AccuracyGoal (default MachinePrecision), PrecisionGoal, "
        "Direction (Automatic == -1 == \"FromAbove\", 1 == \"FromBelow\", or a "
        "complex approach vector), Scale (initial step / distance, default 1; "
        "left at the default, a sample ladder that hits an unrelated singularity "
        "is retried on a shrunk scale), Terms (starting "
        "extrapolation depth, default 13, grown adaptively up to meet AccuracyGoal -- "
        "the depth, not WorkingPrecision, sets the accuracy on branch-point / "
        "fractional-power approaches), "
        "WynnDegree (SequenceLimit iterations, default 1).\n\n"
        "Each method is also callable directly as NLimit`m[expr, z -> z0]: "
        "NLimit`Automatic, NLimit`EulerSum, NLimit`SequenceLimit, NLimit`Levin, "
        "NLimit`LevinU, NLimit`LevinT, NLimit`LevinV.");
    symtab_set_docstring("NSum",
        "NSum[f, {i, imin, imax}]\n"
        "\tgives a numerical approximation to the sum of f for i from imin to "
        "imax.\n\n"
        "NSum[f, {i, imin, imax, di}] uses step di. imax may be Infinity. "
        "NSum[f, {i, ...}, {j, ...}, ...] evaluates a multidimensional sum (an "
        "inner bound may depend on an outer index). The index is localised "
        "(HoldAll). Method -> Automatic picks Euler-Maclaurin for a monotone "
        "series whose summand extends off the integers, the Cohen-Villegas-Zagier "
        "method for alternating series, and Wynn's epsilon (partial-sum "
        "acceleration) otherwise, with Levin's u-transform as a last resort; an "
        "integer-only summand such as 1/Prime[n], or a step function of the index "
        "such as t[Round[n]], cannot use Euler-Maclaurin (it has no smooth "
        "continuous tail): one that follows a smooth law is summed by Levin's "
        "u-transform, one smooth on geometric blocks b^(k-1) <= n < b^k (digit "
        "or bit lengths) block by block, and any other is extrapolated. Large "
        "finite sums use the difference of two infinite tails. Method -> \"Levin\" forces Levin's transformation "
        "(\"LevinU\" | \"LevinT\" | \"LevinV\" select the u/t/v variant). Machine "
        "or arbitrary precision via WorkingPrecision.\n\n"
        "Options: Method (Automatic | EulerMaclaurin | AlternatingSigns | "
        "WynnEpsilon | \"Levin\"), WorkingPrecision (default MachinePrecision), NSumTerms "
        "(head terms summed explicitly, default 15), NSumExtraTerms, WynnDegree, "
        "VerifyConvergence (default True; a divergent sum gives ComplexInfinity), "
        "AccuracyGoal, PrecisionGoal.");
    symtab_set_docstring("NProduct",
        "NProduct[f, {i, imin, imax}]\n"
        "\tgives a numerical approximation to the product of f for i from imin "
        "to imax.\n\n"
        "NProduct[f, {i, imin, imax, di}] uses step di. imax may be Infinity. "
        "NProduct[f, {i, ...}, {j, ...}, ...] evaluates a multidimensional "
        "product (an inner bound may depend on an outer index). The index is "
        "localised (HoldAll). Evaluated as Exp[NSum[Log[f], ...]], so the NSum "
        "engine (Euler-Maclaurin for monotone factors, Wynn's epsilon "
        "otherwise) and its convergence test carry over. Machine or arbitrary "
        "precision via WorkingPrecision.\n\n"
        "Options: Method (Automatic | EulerMaclaurin | WynnEpsilon), "
        "WorkingPrecision (default MachinePrecision), NProductFactors (leading "
        "factors taken explicitly, default 15), NProductExtraFactors, "
        "WynnDegree, VerifyConvergence (default True; a divergent product gives "
        "ComplexInfinity), AccuracyGoal, PrecisionGoal.");
    symtab_set_docstring("Product",
        "Product[f, {i, imax}]\n"
        "\tgives the product of f for i from 1 to imax.\n\n"
        "Product[f, {i, imin, imax}], Product[f, {i, imin, imax, di}] and "
        "Product[f, {i, {i1, i2, ...}}] use the standard iterator forms; "
        "multiple iterators give nested products (an inner bound may depend on "
        "an outer index). Product[f, i] gives the indefinite product "
        "(anti-quotient). The index is localised (HoldAll). Finite ranges are "
        "multiplied out directly; symbolic, indefinite and convergent infinite "
        "products are evaluated in exact closed form (n!, Pochhammer, Gamma "
        "ratios, base^k, QPochhammer, BarnesG) via a Method polyalgorithm.\n\n"
        "Options: Method (Automatic | \"Telescoping\" | \"Rational\" | "
        "\"Geometric\" | \"QProduct\"), VerifyConvergence (default True; a "
        "divergent infinite product gives Product::div), GenerateConditions, "
        "Assumptions. N[Product[...]] routes to NProduct.");
    symtab_set_docstring("Hyperfactorial",
        "Hyperfactorial[n]\n"
        "\tgives the hyperfactorial prod_{k=1}^{n} k^k.\n"
        "Exact (GMP) for a non-negative integer n. A non-integer numeric order "
        "(under N) evaluates via Gamma[n+1]^n / BarnesG[n+1] (real, complex, "
        "arbitrary precision); symbolic orders stay unevaluated. Listable, "
        "NumericFunction.");
    symtab_set_docstring("BarnesG",
        "BarnesG[z]\n"
        "\tgives the Barnes G-function.\n"
        "G(z+1) = Gamma[z] G(z) with G(1)=G(2)=1; for a positive integer n, "
        "G(n+1) = prod_{k=1}^{n-1} k! (exact via GMP), and G(m)=0 for "
        "non-positive integer m. A non-integer numeric order (under N) evaluates "
        "from the Barnes asymptotic expansion plus the Gamma recurrence (real, "
        "complex, arbitrary precision); symbolic orders stay unevaluated. "
        "Listable, NumericFunction.");
    symtab_set_docstring("QPochhammer",
        "QPochhammer[a, q, n]\n"
        "\tgives the q-Pochhammer symbol prod_{k=0}^{n-1} (1 - a q^k).\n"
        "QPochhammer[a, q] gives the infinite q-Pochhammer (a;q)_Inf for |q|<1. "
        "The finite form is exact/symbolic for an integer n (n < 0 gives "
        "1/prod_{k=1}^{-n} (1 - a q^-k)); a non-integer n with an inexact "
        "argument is (a;q)_Inf/(a q^n;q)_Inf. The infinite form evaluates for "
        "inexact a, q: machine real, complex, or arbitrary precision. Listable, "
        "NumericFunction.");
    symtab_set_docstring("NIntegrate",
        "NIntegrate[f, {x, xmin, xmax}]\n"
        "\tgives a numerical approximation to the integral of f with respect "
        "to x from xmin to xmax.\n\n"
        "NIntegrate[f, {x, xmin, xmax}, {y, ymin, ymax}, ...] evaluates a "
        "multidimensional integral: a product of factors in separate variables as "
        "the product of lower-dimensional integrals, adaptive cubature over a "
        "constant box (randomised quasi-Monte Carlo with an honest error behind "
        "it from 6 dimensions), and a compiled nested rule for dependent or "
        "infinite bounds and Boole/UnitStep regions (their jumps as breakpoints). "
        "The variable is localised (HoldAll). "
        "xmin/xmax may be Infinity, -Infinity, or complex (a straight-line "
        "contour); extra nodes {x, x0, x1, ..., xk} give a piecewise-linear "
        "contour or mark interior singularities. Method -> Automatic chooses "
        "globally-adaptive Gauss-Kronrod for smooth finite integrands, "
        "double-exponential (tanh-sinh / sinh-sinh / exp-sinh) for endpoint "
        "singularities and infinite ranges and high precision, a Levin/zeros "
        "scheme for oscillatory integrands, an exponential endpoint map plus "
        "integration-between-the-zeros for an oscillatory endpoint singularity. "
        "Narrow peaks, algebraic endpoint singularities and the jumps of "
        "Floor-type and piecewise heads are found from the integrand and split at; "
        "MinRecursion -> m starts from 2^m panels; NIntegrate::izero reports an "
        "integral whose every sample was 0; an oscillatory integral on an infinite "
        "range whose half-period integrals do not decrease warns NIntegrate::slwcon "
        "(divergent). "
        "Machine or arbitrary precision via WorkingPrecision.\n\n"
        "NIntegrate[f, {x, y, ...} \[Element] reg] integrates over a region: "
        "Rectangle, Cuboid, Interval, Disk, Annulus (sectors, ellipses), Ball, "
        "Ellipsoid, Triangle, Simplex, Tetrahedron, Polygon (holes), "
        "Parallelogram, Parallelepiped, Hexahedron, Prism, Pyramid, "
        "ParametricRegion, ImplicitRegion, RegionUnion/Intersection/Difference, "
        "and the curves and surfaces Circle, Line, Sphere, RegionBoundary[...] "
        "(arc length / surface measure). Each region is mapped onto boxes with "
        "its Jacobian; an unsupported region emits NIntegrate::reg.\n\n"
        "Options: Method (Automatic | GlobalAdaptive | LocalAdaptive | "
        "GaussKronrodRule | LobattoKronrodRule | ClenshawCurtisRule | "
        "DoubleExponential | DoubleExponentialOscillatory | "
        "ExtrapolatingOscillatory | TrapezoidalRule | NewtonCotesRule | "
        "RiemannRule | LevinRule | OscillatorySingularity | MonteCarlo | "
        "QuasiMonteCarlo | AdaptiveMonteCarlo | AdaptiveQuasiMonteCarlo | "
        "MultiPeriodic | DuffyCoordinates | MultidimensionalRule | "
        "CartesianRule | PrincipalValue | SymbolicPreprocessing (sub-options "
        "\"EvenOddSubdivision\", \"SymbolicPiecewiseSubdivision\", "
        "\"OscillatorySelection\", Method) | UnitCubeRescaling (sub-options "
        "\"FunctionalRangeChange\", Method); rules take "
        "\"Points\", strategies Method -> rule, \"SingularityHandler\" "
        "(Automatic | None | \"IMT\" | \"DoubleExponential\" | \"SidiSin\"), "
        "\"SingularityDepth\", \"MaxErrorIncreases\", \"Partitioning\"), "
        "WorkingPrecision (default MachinePrecision; honoured on real ranges, "
        "complex contours, rays and principal values), PrecisionGoal, "
        "AccuracyGoal, MaxRecursion, MinRecursion, MaxPoints, Exclusions "
        "(None | Automatic | points), Compiled (False: interpreter samples "
        "only), EvaluationMonitor (evaluated at every sample with the "
        "variables bound). An unknown option or sub-option gives "
        "NIntegrate::optx, a bad value badopt, a malformed Method method and a "
        "non-numeric limit nlim (unevaluated); a run that misses its goal says "
        "why: ncvb (MaxRecursion), maxp (MaxPoints), eincr, slwcon, or accgl.");
    symtab_set_docstring("NRoots",
        "NRoots[lhs == rhs, var]\n"
        "\tyields a disjunction of equations var==r1 || var==r2 || ... giving "
        "numerical approximations to the roots of the polynomial equation in var. "
        "Roots of multiplicity k appear as k identical equations; a single root "
        "yields a bare equation. Real and complex coefficients are handled at "
        "machine and arbitrary precision. Method -> Automatic uses the Aberth-"
        "Ehrlich simultaneous iteration; \"CompanionMatrix\" uses companion-matrix "
        "eigenvalues (real QR directly, complex via a real 2n embedding); "
        "\"JenkinsTraub\" uses the three-stage Jenkins-Traub algorithm.\n\n"
        "Options: Method (Automatic | \"Aberth\" | \"CompanionMatrix\" | "
        "\"JenkinsTraub\"), PrecisionGoal (Automatic = machine; a digit count "
        "selects arbitrary precision), AccuracyGoal (default MachinePrecision; a "
        "root whose residual exceeds the goal triggers an NRoots::accgl warning), "
        "MaxIterations, StepMonitor.");
    symtab_set_docstring("NSolve",
        "NSolve[expr, vars]\n"
        "\tgives numerical approximations to the solutions of the equation or "
        "system expr for the variables vars, as a list of replacement-rule "
        "lists. NSolve[expr, vars, Reals] restricts to real solutions; the "
        "default domain is the complexes. vars may be a single variable or a "
        "list; NSolve[{e1, e2, ...}, vars] is the conjunction e1 && e2 && .... "
        "A working precision may be given as a trailing positional argument or "
        "via WorkingPrecision. Results: {} no solutions, {{x->s,...},...} the "
        "solutions (univariate roots are repeated by multiplicity), {{}} the "
        "universal solution. A univariate polynomial equation is solved with "
        "NRoots; square zero-dimensional polynomial systems use a Groebner-basis "
        "multiplication-matrix eigenvalue method (Method -> \"Symbolic\" uses "
        "lexicographic elimination). Over Reals, a system of elementary "
        "functions (Exp, Log, powers, circular, hyperbolic and inverse "
        "functions, Abs) is solved by interval branch-and-prune with the "
        "Krawczyk operator: every root is proven unique in its box and the "
        "rest of the region excluded, so the answer is complete; a system "
        "with infinitely many real roots, or outside those functions, falls "
        "back to Solve. Other equations use Solve, then FindRoot seeding. "
        "Integer, real, and complex coefficients are handled "
        "at machine and arbitrary precision. Constraints -- a != b, <, <=, >, "
        ">= and chains, Element/NotElement[x, Reals|Integers|Complexes], "
        "combined with And, Or, Not, Implies, Xor -- are decided on the "
        "solutions of the equations (a variable in an inequality is real; "
        "values within 2^(-p/2) of a boundary, relative to the solution scale, "
        "count as on it); one that cannot be decided numerically leaves "
        "NSolve unevaluated (NSolve::ncon).\n\n"
        "Options: MaxRoots, Method (Automatic | \"EndomorphismMatrix\" | "
        "\"Homotopy\" | \"Symbolic\"), WorkingPrecision, AccuracyGoal (default "
        "MachinePrecision, forwarded to NRoots), PrecisionGoal, VerifySolutions, "
        "RandomSeeding.");
    symtab_set_docstring("Factorial",
        "n! or Factorial[n]\n"
        "\tgives the factorial of n.\n"
        "For non-negative integers, n! is computed exactly via GMP's mpz_fac_ui.\n"
        "For half-integers (n = m/2 with m odd) it reduces to Sqrt[Pi] times a\n"
        "rational from the Gamma functional equation. Negative integers give\n"
        "ComplexInfinity. A complex numeric argument (under N) evaluates as\n"
        "Gamma[n+1]. Other inputs stay unevaluated.");
    symtab_set_docstring("Gamma",
        "Gamma[z]\n"
        "\tis the Euler gamma function Gamma(z).\n"
        "Gamma[a, z]\n"
        "\tis the upper incomplete gamma function Gamma(a, z).\n"
        "Gamma[a, z0, z1]\n"
        "\tis the generalized incomplete gamma Gamma(a, z0) - Gamma(a, z1).\n"
        "Integer and half-integer arguments reduce to exact values ((z-1)!,\n"
        "and rational multiples of Sqrt[Pi]); non-positive integers give\n"
        "ComplexInfinity. Machine and arbitrary-precision (MPFR) real inputs\n"
        "evaluate numerically, as do machine-precision complex inputs. Listable.");
    symtab_set_docstring("Beta",
        "Beta[a, b]\n"
        "\tis the Euler beta function B(a, b) = Gamma(a) Gamma(b) / Gamma(a+b).\n"
        "Beta[z, a, b]\n"
        "\tis the incomplete beta function Integral_0^z t^(a-1) (1-t)^(b-1) dt.\n"
        "Beta[z0, z1, a, b]\n"
        "\tis the generalized incomplete beta Beta[z1, a, b] - Beta[z0, a, b].\n"
        "Exact for rational arguments (a positive integer gives a rational via\n"
        "Pochhammer); non-positive integer poles give ComplexInfinity. Machine\n"
        "and arbitrary-precision (MPFR) real and complex inputs evaluate\n"
        "numerically. The incomplete form reduces through Hypergeometric2F1.\n"
        "Listable.");
    symtab_set_docstring("AiryAi",
        "AiryAi[z]\n"
        "\tgives the Airy function Ai(z), the solution of y'' = z y that decays\n"
        "\tas z -> +Infinity.\n"
        "AiryAi[0] = 1/(3^(2/3) Gamma[2/3]), AiryAi[+-Infinity] = 0. An entire\n"
        "function of z. Real and complex inputs evaluate numerically at machine\n"
        "or arbitrary (MPFR) precision; D[AiryAi[z], z] = AiryAiPrime[z]. Listable.");
    symtab_set_docstring("AiryAiPrime",
        "AiryAiPrime[z]\n"
        "\tgives the derivative Ai'(z) of the Airy function AiryAi.\n"
        "AiryAiPrime[0] = -1/(3^(1/3) Gamma[1/3]), AiryAiPrime[+Infinity] = 0. Real\n"
        "and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[AiryAiPrime[z], z] = z AiryAi[z]. Listable.");
    symtab_set_docstring("AiryBi",
        "AiryBi[z]\n"
        "\tgives the Airy function Bi(z), the solution of y'' = z y that grows\n"
        "\texponentially as z -> +Infinity.\n"
        "AiryBi[0] = 1/(3^(1/6) Gamma[2/3]), AiryBi[Infinity] = Infinity,\n"
        "AiryBi[-Infinity] = 0. An entire function of z. Real and complex inputs\n"
        "evaluate numerically at machine or arbitrary (MPFR) precision;\n"
        "D[AiryBi[z], z] = AiryBiPrime[z]. Listable.");
    symtab_set_docstring("AiryBiPrime",
        "AiryBiPrime[z]\n"
        "\tgives the derivative Bi'(z) of the Airy function AiryBi.\n"
        "AiryBiPrime[0] = 3^(1/6)/Gamma[1/3], AiryBiPrime[+Infinity] = Infinity. Real\n"
        "and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[AiryBiPrime[z], z] = z AiryBi[z]. Listable.");
    symtab_set_docstring("BesselJ",
        "BesselJ[n, z]\n"
        "\tgives the Bessel function of the first kind J_n(z), a solution of\n"
        "\tz^2 y'' + z y' + (z^2 - n^2) y = 0 regular at the origin.\n"
        "J_0(0) = 1, J_n(0) = 0 for integer n != 0. Has a branch cut along the\n"
        "negative real z axis for non-integer n. Real and complex order and\n"
        "argument evaluate numerically at machine or arbitrary (MPFR) precision;\n"
        "D[BesselJ[n, z], z] = (BesselJ[n-1, z] - BesselJ[n+1, z])/2. Listable.");

    symtab_set_docstring("BesselK",
        "BesselK[n, z]\n"
        "\tgives the modified Bessel function of the second kind K_n(z), a\n"
        "\tsolution of z^2 y'' + z y' - (z^2 + n^2) y = 0.\n"
        "K_n(z) is even in n (K_{-n} = K_n) and decays like e^{-z} as z -> Inf.\n"
        "K_0(0) = Infinity, K_n(0) = ComplexInfinity. Has a branch cut along the\n"
        "negative real z axis. Real and complex order and argument evaluate\n"
        "numerically at machine or arbitrary (MPFR) precision;\n"
        "D[BesselK[n, z], z] = -(BesselK[n-1, z] + BesselK[n+1, z])/2. Listable.");

    symtab_set_docstring("BesselI",
        "BesselI[n, z]\n"
        "\tgives the modified Bessel function of the first kind I_n(z), the\n"
        "\tsolution of z^2 y'' + z y' - (z^2 + n^2) y = 0 regular at the origin.\n"
        "I_0(0) = 1, I_n(0) = 0 for integer n != 0; I_n grows like e^z as\n"
        "z -> Inf and is even in n (I_{-n} = I_n). Has a branch cut along the\n"
        "negative real z axis for non-integer n. Real and complex order and\n"
        "argument evaluate numerically at machine or arbitrary (MPFR) precision;\n"
        "D[BesselI[n, z], z] = (BesselI[n-1, z] + BesselI[n+1, z])/2. Listable.");

    symtab_set_docstring("BesselY",
        "BesselY[n, z]\n"
        "\tgives the Bessel function of the second kind Y_n(z), the solution of\n"
        "\tz^2 y'' + z y' + (z^2 - n^2) y = 0 singular at the origin.\n"
        "Y_0(0) = -Infinity, Y_n(0) = ComplexInfinity for integer n != 0; Y_n has\n"
        "a logarithmic branch point at 0 and a branch cut along the negative real\n"
        "z axis, with Y_{-n} = (-1)^n Y_n for integer n. Real and complex order\n"
        "and argument evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[BesselY[n, z], z] = (BesselY[n-1, z] - BesselY[n+1, z])/2.\n"
        "Listable.");
    symtab_set_docstring("Erf",
        "Erf[z]\n"
        "\tgives the error function erf(z) = (2/Sqrt[Pi]) Integral_0^z e^(-t^2) dt.\n"
        "Erf[z0, z1]\n"
        "\tgives the generalized error function erf(z1) - erf(z0).\n"
        "Erf[0] = 0, Erf[Infinity] = 1, Erf[-Infinity] = -1. An entire function,\n"
        "odd in z. Real and complex inputs evaluate numerically at machine or\n"
        "arbitrary (MPFR) precision; D[Erf[z], z] = (2/Sqrt[Pi]) E^(-z^2). Listable.");
    symtab_set_docstring("Erfc",
        "Erfc[z]\n"
        "\tgives the complementary error function erfc(z) = 1 - erf(z).\n"
        "Erfc[0] = 1, Erfc[Infinity] = 0, Erfc[-Infinity] = 2. An entire\n"
        "function. Real inputs evaluate via libm/MPFR erfc (cancellation-free);\n"
        "complex inputs via 1 - erf(z) at machine or arbitrary (MPFR) precision.\n"
        "D[Erfc[z], z] = -(2/Sqrt[Pi]) E^(-z^2). Listable.");
    symtab_set_docstring("Erfi",
        "Erfi[z]\n"
        "\tgives the imaginary error function erfi(z) = -I Erf[I z]\n"
        "\t= (2/Sqrt[Pi]) Integral_0^z e^(t^2) dt.\n"
        "Erfi[0] = 0, Erfi[Infinity] = Infinity, Erfi[I Infinity] = I. An entire\n"
        "function, odd in z. Real and complex inputs evaluate numerically at\n"
        "machine or arbitrary (MPFR) precision; D[Erfi[z], z] = (2/Sqrt[Pi]) E^(z^2).\n"
        "Listable.");
    symtab_set_docstring("ExpIntegralEi",
        "ExpIntegralEi[z]\n"
        "\tgives the exponential integral Ei(z), the principal value of\n"
        "\t-Integral_{-z}^Infinity e^-t/t dt, with a branch cut on (-Infinity, 0).\n"
        "ExpIntegralEi[0] = -Infinity, ExpIntegralEi[Infinity] = Infinity,\n"
        "ExpIntegralEi[-Infinity] = 0, ExpIntegralEi[+-I Infinity] = +-I Pi. Real and\n"
        "complex inputs evaluate numerically at machine or arbitrary (MPFR) precision;\n"
        "D[ExpIntegralEi[z], z] = E^z/z. Listable.");
    symtab_set_docstring("ExpIntegralE",
        "ExpIntegralE[n, z]\n"
        "\tgives the generalized exponential integral E_n(z) =\n"
        "\tIntegral_1^Infinity E^(-z t)/t^n dt.\n"
        "ExpIntegralE[0, z] = E^-z/z, ExpIntegralE[n, 0] = 1/(n-1) for n > 1,\n"
        "ExpIntegralE[1, z] = Gamma[0, z]. Any real or complex order evaluates\n"
        "numerically when an argument is inexact (machine or arbitrary precision);\n"
        "E_s(0.) is ComplexInfinity for s <= 1.\n"
        "D[ExpIntegralE[n, z], z] = -ExpIntegralE[n-1, z]. Listable, NumericFunction.");
    symtab_set_docstring("StruveH",
        "StruveH[nu, z]\n"
        "\tgives the Struve function H_nu(z), the particular solution of the\n"
        "\tinhomogeneous Bessel equation with forcing (z/2)^(nu+1).\n"
        "H_nu(z) = (z/2)^(nu+1) (2/(Sqrt[Pi] Gamma[nu+3/2])) 1F2(1; 3/2, nu+3/2; -z^2/4).\n"
        "StruveH[nu, 0] = 0 for real nu > -1 and nu = -3/2, -5/2, ...; 2/Pi at\n"
        "nu = -1; ComplexInfinity for other nu < -1. A half-odd-integer order nu = n + 1/2\n"
        "reduces to elementary functions (sin, cos, powers); a negative integer order\n"
        "-n to (-1)^n StruveH[n, z] plus a Laurent polynomial (StruveH[-1, z] =\n"
        "2/Pi - StruveH[1, z]). D[StruveH[nu, z], z] =\n"
        "((z/2)^nu/(Sqrt[Pi] Gamma[nu+3/2]) + StruveH[nu-1, z] - StruveH[nu+1, z])/2.\n"
        "Numericizes to arbitrary precision via\n"
        "FLINT/arb (the regularized 1F2, rigorous, all nu and complex z; Y_nu + K_nu\n"
        "asymptotic for large |z|), and at machine precision via a double kernel\n"
        "for real and complex z (series, double-double series, Y_nu + K_nu with K_nu\n"
        "asymptotic or by its Laplace integral) that also serves the packed/NDArray\n"
        "and Compile[] paths. Listable.");
    symtab_set_docstring("SinIntegral",
        "SinIntegral[z]\n"
        "\tgives the sine integral Si(z) = Integral_0^z Sin[t]/t dt.\n"
        "An entire, odd function with no branch cuts. SinIntegral[0] = 0,\n"
        "SinIntegral[+-Infinity] = +-Pi/2, SinIntegral[+-I Infinity] = +-I Infinity.\n"
        "Real and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[SinIntegral[z], z] = Sinc[z]. Listable.");
    symtab_set_docstring("CosIntegral",
        "CosIntegral[z]\n"
        "\tgives the cosine integral Ci(z) = -Integral_z^Infinity Cos[t]/t dt.\n"
        "Has a logarithmic singularity at 0 and a branch cut on (-Infinity, 0].\n"
        "CosIntegral[0] = -Infinity, CosIntegral[Infinity] = 0,\n"
        "CosIntegral[-Infinity] = I Pi, CosIntegral[+-I Infinity] = Infinity.\n"
        "Real and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[CosIntegral[z], z] = Cos[z]/z. Listable.");
    symtab_set_docstring("SinhIntegral",
        "SinhIntegral[z]\n"
        "\tgives the hyperbolic sine integral Shi(z) = Integral_0^z Sinh[t]/t dt.\n"
        "An entire, odd function with no branch cuts. SinhIntegral[0] = 0,\n"
        "SinhIntegral[+-Infinity] = +-Infinity, SinhIntegral[+-I Infinity] = +-I Pi/2.\n"
        "Real and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[SinhIntegral[z], z] = Sinh[z]/z. Listable.");
    symtab_set_docstring("CoshIntegral",
        "CoshIntegral[z]\n"
        "\tgives the hyperbolic cosine integral\n"
        "\tChi(z) = EulerGamma + Log[z] + Integral_0^z (Cosh[t] - 1)/t dt.\n"
        "Has a logarithmic singularity at 0 and a branch cut on (-Infinity, 0].\n"
        "CoshIntegral[0] = -Infinity, CoshIntegral[Infinity] = Infinity,\n"
        "CoshIntegral[+-I Infinity] = +-I Pi/2.\n"
        "Real and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[CoshIntegral[z], z] = Cosh[z]/z. Listable.");
    symtab_set_docstring("FresnelC",
        "FresnelC[z]\n"
        "\tgives the Fresnel integral C(z) = Integral_0^z Cos[Pi t^2/2] dt.\n"
        "An entire, odd function with no branch cuts. FresnelC[0] = 0,\n"
        "FresnelC[+-Infinity] = +-1/2, FresnelC[+-I Infinity] = +-I/2.\n"
        "Real and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[FresnelC[z], z] = Cos[Pi z^2/2]. Listable.");
    symtab_set_docstring("FresnelS",
        "FresnelS[z]\n"
        "\tgives the Fresnel integral S(z) = Integral_0^z Sin[Pi t^2/2] dt.\n"
        "An entire, odd function with no branch cuts. FresnelS[0] = 0,\n"
        "FresnelS[+-Infinity] = +-1/2, FresnelS[+-I Infinity] = -+I/2.\n"
        "Real and complex inputs evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision; D[FresnelS[z], z] = Sin[Pi z^2/2]. Listable.");
    symtab_set_docstring("Surd",
        "Surd[x, n]\n"
        "\tgives the real-valued n-th root of a real x: Sign[x] Abs[x]^(1/n) for\n"
        "\todd n, x^(1/n) for even n and x >= 0.\n"
        "Exact x gives an exact root (Surd[-8, 3] = -2, Surd[-2, 3] = -2^(1/3));\n"
        "machine and arbitrary-precision x evaluate numerically. An even root of a\n"
        "negative x is Indeterminate (Surd::noneg), n = 0 is Indeterminate\n"
        "(Surd::indet), a non-real x (Surd::preal) or non-integer n (Surd::int)\n"
        "stays unevaluated. Listable, NumericFunction.");
    symtab_set_docstring("CubeRoot",
        "CubeRoot[x]\n"
        "\tgives the real-valued cube root of a real x, the same as Surd[x, 3]:\n"
        "\tCubeRoot[-8] = -2, CubeRoot[-2] = -2^(1/3), CubeRoot[-2.] = -1.25992...\n"
        "A symbolic x gives Surd[x, 3]; a non-real number emits CubeRoot::preal and\n"
        "stays unevaluated. Machine, packed, NDArray and Compile[] share one kernel.\n"
        "Listable, NumericFunction.");
    symtab_set_docstring("KroneckerDelta",
        "KroneckerDelta[n1, n2, ...]\n"
        "\tgives 1 when all the ni are equal and 0 when any two are unequal.\n"
        "KroneckerDelta[] is 1 and KroneckerDelta[n] is KroneckerDelta[n, 0].\n"
        "Identical arguments give 1; numbers and numeric quantities compare by\n"
        "value (KroneckerDelta[1/2, 0.5] = 1); one unequal pair gives 0 even beside\n"
        "symbols (KroneckerDelta[x, 1, 2] = 0). Otherwise it stays unevaluated.\n"
        "Orderless, NumericFunction.");
    symtab_set_docstring("Sinc",
        "Sinc[z]\n"
        "\tgives the cardinal sine Sin[z]/z, with Sinc[0] = 1.\n"
        "An entire, even function. Sinc[+-Infinity] = 0. Real and complex inputs\n"
        "evaluate numerically at machine or arbitrary (MPFR) precision;\n"
        "D[Sinc[z], z] = Cos[z]/z - Sin[z]/z^2. Listable.");
    symtab_set_docstring("LogIntegral",
        "LogIntegral[z]\n"
        "\tThe logarithmic integral li(z), the principal value of Integral_0^z dt/Log[t],\n"
        "\tequal to ExpIntegralEi[Log[z]], with a branch cut on (-Infinity, 1).\n"
        "\tLogIntegral[0] = 0 (also for 0.), LogIntegral[1] = -Infinity, LogIntegral[Infinity] = Infinity;\n"
        "\tLogIntegral[ComplexInfinity] stays unevaluated.\n"
        "\tReal and complex arguments evaluate at machine or arbitrary precision; packed arrays,\n"
        "\tNDArray and Compile share the machine kernel. D[LogIntegral[z], z] = 1/Log[z].\n"
        "\tListable, NumericFunction.");
    symtab_set_docstring("InverseErf",
        "InverseErf[s]\n"
        "\tgives the inverse error function: the z solving s = Erf[z].\n"
        "InverseErf[z0, s]\n"
        "\tgives the inverse of the generalized error function Erf[z0, z].\n"
        "InverseErf[0] = 0, InverseErf[1] = Infinity, InverseErf[-1] = -Infinity.\n"
        "Odd in s. Numerical values are given only for real s in [-1, 1], at\n"
        "machine or arbitrary (MPFR) precision; D[InverseErf[z], z] =\n"
        "(Sqrt[Pi]/2) E^(InverseErf[z]^2). Listable.");
    symtab_set_docstring("InverseErfc",
        "InverseErfc[s]\n"
        "\tgives the inverse complementary error function: the z solving s = Erfc[z].\n"
        "InverseErfc[0] = Infinity, InverseErfc[1] = 0, InverseErfc[2] = -Infinity.\n"
        "Numerical values are given only for real s in [0, 2], at machine or\n"
        "arbitrary (MPFR) precision; D[InverseErfc[z], z] =\n"
        "-(Sqrt[Pi]/2) E^(InverseErfc[z]^2). Listable.");
    symtab_set_docstring("PolyGamma",
        "PolyGamma[z]\n"
        "\tgives the digamma function psi(z) (rewritten as PolyGamma[0, z]).\n"
        "PolyGamma[n, z]\n"
        "\tgives the n-th derivative of the digamma function, psi^(n)(z).\n"
        "Positive-integer arguments reduce to exact values: psi(m) to a rational\n"
        "minus EulerGamma, and psi^(n)(m) for odd n to a rational plus a rational\n"
        "multiple of Pi^(n+1); even orders stay symbolic. Non-positive integer\n"
        "arguments give ComplexInfinity. Inexact real and complex arguments evaluate\n"
        "numerically at machine or arbitrary (MPFR) precision, and so does a\n"
        "non-integer order (the Riemann-Liouville fractional derivative of psi).\n"
        "PolyGamma[-1, z] gives LogGamma[z]. Listable.");
    symtab_set_docstring("HarmonicNumber",
        "HarmonicNumber[n]\n"
        "\tgives the n-th harmonic number H_n = Sum_{i=1}^n 1/i.\n"
        "HarmonicNumber[n, r]\n"
        "\tgives the order-r harmonic number H_n^(r) = Sum_{i=1}^n 1/i^r.\n"
        "Non-negative integer n gives the exact rational for positive integer r\n"
        "(n <= 10^5), and the explicit sum for any other r when n <= 4;\n"
        "HarmonicNumber[Infinity, r] is\n"
        "Zeta[r]; a non-positive integer order r gives the Faulhaber polynomial in n.\n"
        "Inexact arguments evaluate numerically at machine or arbitrary (MPFR)\n"
        "precision, including complex order, via Zeta[r] - Zeta[r, n+1] (and the\n"
        "digamma form for r = 1). Listable.");
    symtab_set_docstring("LogGamma",
        "LogGamma[z]\n"
        "\tgives the log-gamma function log(Gamma(z)), analytic except for a branch\n"
        "cut on the negative reals. Exact at integer and half-integer z (with the\n"
        "negative-axis branch term), divergent (Infinity) at non-positive integers,\n"
        "and evaluated numerically for real and complex z at machine or arbitrary\n"
        "(MPFR) precision. D[LogGamma[z], z] is PolyGamma[0, z]. Listable.");
    symtab_set_docstring("Pochhammer",
        "Pochhammer[a, n]\n"
        "\tgives the Pochhammer symbol (a)_n = a (a+1) ... (a+n-1) = Gamma[a+n]/Gamma[a].\n"
        "Exact integer n expands to the product of n linear factors: a polynomial\n"
        "product for symbolic a, an exact Integer/Rational for numeric a (negative n\n"
        "gives the reciprocal product). Other numeric arguments evaluate via the\n"
        "Gamma ratio, reducing exact half-integers to rational multiples of Sqrt[Pi]\n"
        "and tracking machine or arbitrary (MPFR) precision; machine-precision\n"
        "complex arguments evaluate too. Other arguments stay symbolic. Listable.");
    symtab_set_docstring("Zeta",
        "Zeta[s]\n"
        "\tThe Riemann zeta function zeta(s) = Sum_{k>=1} k^-s, continued analytically.\n"
        "Zeta[s, a]\n"
        "\tThe Hurwitz zeta function Sum_{k>=0} ((k + a)^2)^(-s/2); the term with k + a = 0 is dropped.\n"
        "Zeta[s, a, IncludeSingularTerm -> True]\n"
        "\tKeeps that term, so an integer a <= 0 with Re s > 0 gives ComplexInfinity.\n"
        "\tExact values: rational * Pi^(2n) at even s = 2n > 0, rationals at s <= 0, Zeta[1] = ComplexInfinity;\n"
        "\todd s >= 3 stays symbolic. Zeta[s, a] at rational a shifts a into (0, 1] with a finite\n"
        "\tpower sum when the shifted value has a closed form (Zeta[2, -1/2] = 4 + Pi^2/2), and\n"
        "\tZeta[s, 1/2] = (2^s - 1) Zeta[s], Zeta[0, a] = 1/2 - a.\n"
        "\tMachine, arbitrary-precision and complex arguments evaluate numerically; packed arrays,\n"
        "\tNDArray and Compile share the machine kernel. Derivative[n][Zeta][s] (Zeta'[s]) is\n"
        "\tinert symbolically and evaluates at an inexact s.\n"
        "\tOption: IncludeSingularTerm -> False (default) | True. Listable, NumericFunction.");
    symtab_set_docstring("HurwitzZeta",
        "HurwitzZeta[s, a]\n"
        "\tis the Hurwitz zeta function zeta(s, a) = Sum_{k>=0} (k + a)^-s.\n"
        "Identical to Zeta[s, a] for Re(a) > 0, but built on the principal-branch\n"
        "power (k + a)^-s, so it differs from Zeta for non-positive real a and has\n"
        "poles at a = 0, -1, -2, ... . HurwitzZeta[s, 1] is Zeta[s], "
        "HurwitzZeta[s, 1/2]\n"
        "is (2^s - 1) Zeta[s], and a positive integer a reduces to Zeta[s] minus a\n"
        "finite power sum. A non-positive integer a gives ComplexInfinity for "
        "positive\n"
        "integer s and the Bernoulli-polynomial value for non-positive integer s.\n"
        "Real, complex, machine and arbitrary-precision (MPFR) arguments evaluate\n"
        "numerically via an Euler-Maclaurin kernel. Listable.");
    symtab_set_docstring("BernoulliB",
        "BernoulliB[n]\n"
        "\tgives the Bernoulli number B_n.\n"
        "BernoulliB[n, x]\n"
        "\tgives the Bernoulli polynomial B_n(x).\n"
        "Non-negative integer n gives the exact rational B_n (odd n > 1 give 0,\n"
        "B_0 = 1, B_1 = -1/2); an inexact integer-valued n evaluates it at machine\n"
        "or arbitrary (MPFR) precision. BernoulliB[n, x] expands the degree-n\n"
        "polynomial with exact rational coefficients, staying symbolic in x or\n"
        "evaluating numerically when x is inexact. Listable.");
    symtab_set_docstring("EulerE",
        "EulerE[n]\n"
        "\tgives the Euler number E_n.\n"
        "EulerE[n, x]\n"
        "\tgives the Euler polynomial E_n(x).\n"
        "Non-negative integer n gives the exact integer E_n (odd n give 0,\n"
        "E_0 = 1, E_2 = -1, E_4 = 5); an inexact integer-valued n evaluates it at\n"
        "machine or arbitrary (MPFR) precision. EulerE[n, x] expands the degree-n\n"
        "polynomial with exact rational coefficients, staying symbolic in x or\n"
        "evaluating numerically when x is inexact; EulerE[n, 1/2] folds to\n"
        "2^-n EulerE[n]. Listable.");
    symtab_set_docstring("PolyLog",
        "PolyLog[n, z]\n"
        "\tgives the polylogarithm Li_n(z) = Sum_{k>=1} z^k/k^n.\n"
        "PolyLog[n, p, z]\n"
        "\tgives the Nielsen generalized polylogarithm S_{n,p}(z); p = 1 is\n"
        "\tPolyLog[n + 1, z]. An inexact call with Re p > 0 evaluates for |z| <= 1,\n"
        "\tfor integer n <= 0 at any z, and for |z| > 1 with integer n and p.\n"
        "Special arguments reduce in closed form: PolyLog[n, 0] = 0,\n"
        "PolyLog[1, z] = -Log[1-z], PolyLog[0, z] = z/(1-z), negative integer\n"
        "orders give rational functions, PolyLog[n, 1] = Zeta[n] and\n"
        "PolyLog[n, -1] = (2^(1-n)-1) Zeta[n] for integer n >= 2, with exact forms\n"
        "for PolyLog[2, 1/2] and PolyLog[3, 1/2]. Inexact real or complex arguments\n"
        "evaluate numerically at machine or arbitrary (MPFR) precision via a power\n"
        "series or the Jonquiere/zeta expansion. There is a branch cut from 1 to\n"
        "Infinity. D[PolyLog[n, z], z] = PolyLog[n-1, z]/z and\n"
        "D[PolyLog[n, p, z], z] = PolyLog[n-1, p, z]/z. Listable.");
    symtab_set_docstring("LerchPhi",
        "LerchPhi[z, s, a]\n"
        "\tThe Lerch transcendent Phi(z, s, a) = Sum_{k>=0} z^k ((k + a)^2)^(-s/2), continued analytically;\n"
        "\tthe term with k + a = 0 is dropped.\n"
        "LerchPhi[z, s, a, DoublyInfinite -> True]\n"
        "\tSums k from -Infinity to Infinity: Phi(z, s, a) + Phi(1/z, s, 1 - a)/z.\n"
        "LerchPhi[z, s, a, IncludeSingularTerm -> True]\n"
        "\tKeeps the k + a = 0 term, giving ComplexInfinity at an integer a <= 0.\n"
        "\tLerchPhi[1, s, a] = Zeta[s, a] and z LerchPhi[z, s, 1] = PolyLog[s, z]. Exact reductions cover\n"
        "\tz = 0, s = 0, z = +-1, integer a and negative integer s. Numeric arguments evaluate for every\n"
        "\tz; on the branch cut z > 1 the value is the limit from below (as for PolyLog).\n"
        "\tOptions: DoublyInfinite -> False, IncludeSingularTerm -> False. Listable, NumericFunction.");
    symtab_set_docstring("DirichletCharacter",
        "DirichletCharacter[k, j, n]\n"
        "\tgives the Dirichlet character chi_{k,j}(n) with modulus k and index j.\n"
        "There are EulerPhi[k] characters mod k, j = 1 being the principal one;\n"
        "the ordering is Mathematica's (a primitive root g of a prime k has\n"
        "DirichletCharacter[k, j, g] = Exp[2 Pi I (j-1)/(k-1)]). The value is 0\n"
        "when GCD[n, k] > 1, else a root of unity, given exactly. Periodic in n\n"
        "with period k and completely multiplicative. Threads over lists; k must\n"
        "be below 2^63.");
    symtab_set_docstring("DirichletL",
        "DirichletL[k, j, s]\n"
        "\tThe Dirichlet L-function L(chi, s) of chi = DirichletCharacter[k, j, .]: for Re s > 1,\n"
        "\tSum_{n>=1} chi(n) n^-s, continued analytically.\n"
        "\tDirichletL[1, 1, s] = Zeta[s]. Exact values at integer s <= 0 (generalized Bernoulli numbers)\n"
        "\tand at s = 1 for a non-principal character. Real and complex s evaluate to any precision;\n"
        "\tInterval s (machine or exact endpoints, rounded outward) gives an enclosure\n"
        "\tfor a real character.\n"
        "\tk and j must be positive integers with j <= EulerPhi[k] (DirichletL::intp, ::invl).\n"
        "\tN keeps k and j exact. Attributes: Listable, NHoldAll (not NumericFunction).");
    symtab_set_docstring("ProductLog",
        "ProductLog[z]\n"
        "\tgives the principal solution w of z == w e^w (the Lambert W function).\n"
        "ProductLog[k, z] gives the k-th solution (k any integer, k == 0 the\n"
        "principal branch); branches are ordered by imaginary part. ProductLog[z]\n"
        "is real for z >= -1/e and has a branch cut along (-Infinity, -1/e].\n"
        "Exact values include ProductLog[0] = 0, ProductLog[-1/E] = -1,\n"
        "ProductLog[E] = 1, ProductLog[-Pi/2] = I Pi/2 and ProductLog[k, 0] =\n"
        "-Infinity for k != 0. Inexact real or complex arguments evaluate\n"
        "numerically at machine or arbitrary (MPFR) precision. Satisfies\n"
        "D[ProductLog[z], z] = ProductLog[z]/(z (1 + ProductLog[z])). Listable.");
    symtab_set_docstring("LegendreP",
        "LegendreP[n, x]\n"
        "\tgives the Legendre polynomial P_n(x).\n"
        "LegendreP[n, m, x] gives the associated Legendre function P_n^m(x).\n"
        "LegendreP[n, m, a, x] gives the Legendre function of type a (a in\n"
        "{1, 2, 3}, default 1; types 1 and 2 are the Ferrers form). Integer n\n"
        "yields the explicit polynomial; any other degree or order with an inexact\n"
        "argument evaluates numerically at machine or arbitrary (MPFR) precision,\n"
        "real or complex, inside or outside (-1, 1). Listable.");
    symtab_set_docstring("ChebyshevT",
        "ChebyshevT[n, x]\n"
        "\tgives the Chebyshev polynomial of the first kind T_n(x).\n"
        "Integer n yields the explicit polynomial (exact for an exact x, and via\n"
        "a stable recurrence for an inexact x); a non-integer or complex order\n"
        "with an inexact argument evaluates numerically at machine or arbitrary\n"
        "(MPFR) precision, real or complex. Special values include T_n(0) =\n"
        "Cos[n Pi/2] and T_n(1) = 1. D[ChebyshevT[n,x],x] = n ChebyshevU[n-1,x].\n"
        "Listable.");
    symtab_set_docstring("ChebyshevU",
        "ChebyshevU[n, x]\n"
        "\tgives the Chebyshev polynomial of the second kind U_n(x).\n"
        "Integer n yields the explicit polynomial (exact for an exact x, and via\n"
        "a stable recurrence for an inexact x); a non-integer or complex order\n"
        "with an inexact argument evaluates numerically at machine or arbitrary\n"
        "(MPFR) precision, real or complex. Special values include U_n(0) =\n"
        "Cos[n Pi/2] and U_n(1) = n + 1. D[ChebyshevU[n,x],x] is supported.\n"
        "Listable.");
    symtab_set_docstring("LaguerreL",
        "LaguerreL[n, x]\n"
        "\tgives the Laguerre polynomial L_n(x).\n"
        "LaguerreL[n, a, x] gives the generalized Laguerre polynomial L_n^a(x)\n"
        "(with LaguerreL[n, x] == LaguerreL[n, 0, x]). A non-negative integer n\n"
        "yields the explicit polynomial (exact for an exact argument, and via a\n"
        "stable recurrence for an inexact one -- the recurrence avoids the\n"
        "cancellation that corrupts the polynomial form for large n); a\n"
        "non-integer or complex order with an inexact argument evaluates\n"
        "numerically at machine or arbitrary (MPFR) precision, real or complex,\n"
        "through the confluent-hypergeometric form Binomial[n+a,n]\n"
        "Hypergeometric1F1[-n, a+1, x]. Special values include L_n(0) =\n"
        "Binomial[n+a, n]. D[LaguerreL[n,x],x] = -LaguerreL[n-1,1,x] and\n"
        "D[LaguerreL[n,a,x],x] = -LaguerreL[n-1,a+1,x]. Listable.");
    symtab_set_docstring("HermiteH",
        "HermiteH[n, x]\n"
        "\tgives the physicists' Hermite polynomial H_n(x).\n"
        "A non-negative integer n yields the explicit polynomial (exact for an\n"
        "exact x, and via a stable recurrence for an inexact x -- the recurrence\n"
        "avoids the cancellation that corrupts the polynomial form for large n,\n"
        "e.g. HermiteH[100, N[5,16]]); a non-integer, complex, or negative order\n"
        "with an inexact argument evaluates numerically at machine or arbitrary\n"
        "(MPFR) precision, real or complex, through the confluent-hypergeometric\n"
        "form 2^n Sqrt[Pi] (Hypergeometric1F1[-n/2, 1/2, x^2]/Gamma[(1-n)/2] -\n"
        "2 x Hypergeometric1F1[(1-n)/2, 3/2, x^2]/Gamma[-n/2]). The special value\n"
        "H_n(0) = 2^n Sqrt[Pi]/Gamma[(1-n)/2]. D[HermiteH[n,x],x] =\n"
        "2 n HermiteH[n-1,x]; Series (including at Infinity) and SeriesCoefficient\n"
        "are supported. Listable.");
    symtab_set_docstring("HypergeometricU",
        "HypergeometricU[a, b, z]\n"
        "\tgives the Tricomi confluent hypergeometric function U(a, b, z).\n"
        "The second solution of z w'' + (b-z) w' - a w = 0, with a branch cut on z\n"
        "from -Infinity to 0. With an inexact argument it evaluates numerically at\n"
        "machine or arbitrary (MPFR) precision, real or complex: a real machine\n"
        "argument uses a shared double kernel (also driving the NDArray/packed fast\n"
        "path and Compile[]); MPFR/complex/z<=0 use FLINT's rigorous acb_hypgeom_u.\n"
        "Exact reductions U(0,b,z) = 1 and U(a,a+1,z) = z^(-a); a non-positive\n"
        "integer a gives the expanded polynomial (e.g. U(-1,b,z) = z - b).\n"
        "D[HypergeometricU[a,b,z],z] = -a HypergeometricU[a+1,b+1,z]. Listable.");
    symtab_set_docstring("MathieuC",
        "MathieuC[a, q, z]\n"
        "\tgives the even Mathieu function with characteristic value a and parameter q.\n"
        "It is the even solution of y'' + (a - 2 q Cos[2 z]) y = 0, in the Floquet form\n"
        "Sum[c_k Cos[(nu + 2 k) z], k], nu the characteristic exponent, normalized by\n"
        "Sum[c_k^2] = 1 with Re(c_0) > 0 (analytic in a and q); at a characteristic\n"
        "value (integer nu) the DLMF normalization Integrate[ce^2, {z, 0, 2 Pi}] = Pi.\n"
        "Exact values: MathieuC[a, 0, z] = Cos[Sqrt[a] z], MathieuC[0, 0, z] = 1/Sqrt[2];\n"
        "even in z. Evaluates numerically for all complex a, q, z at machine or\n"
        "arbitrary precision (the result tracks the input precision); a shared\n"
        "machine kernel drives the scalar, packed/NDArray and Compile[] surfaces.\n"
        "D[MathieuC[a, q, z], z] = MathieuCPrime[a, q, z]; Series follows. Listable.");
    symtab_set_docstring("MathieuCPrime",
        "MathieuCPrime[a, q, z]\n"
        "\tgives the derivative with respect to z of the even Mathieu function\n"
        "MathieuC[a, q, z]. D[MathieuCPrime[a, q, z], z] = (2 q Cos[2 z] - a)\n"
        "MathieuC[a, q, z]. Exact values: MathieuCPrime[a, q, 0] = 0,\n"
        "MathieuCPrime[a, 0, z] = -Sqrt[a] Sin[Sqrt[a] z]; odd in z. Numerics as for\n"
        "MathieuC (machine, arbitrary precision, packed/NDArray, Compile[]). Listable.");
    symtab_set_docstring("MathieuS",
        "MathieuS[a, q, z]\n"
        "\tgives the odd Mathieu function with characteristic value a and parameter q.\n"
        "It is the odd solution of y'' + (a - 2 q Cos[2 z]) y = 0, in the Floquet form\n"
        "Sum[c_k Sin[(nu + 2 k) z], k] with the coefficients of MathieuC (so MathieuC +\n"
        "I MathieuS is the Floquet solution): Sum[c_k^2] = 1, Re(c_0) > 0. At a = b_n\n"
        "(integer nu, odd type) it is se_n with the DLMF normalization; at a = a_n it is\n"
        "identically 0 (the limit; no periodic odd solution exists).\n"
        "Exact values: MathieuS[a, 0, z] = Sin[Sqrt[a] z], MathieuS[a, q, 0] = 0; odd in z.\n"
        "Evaluates numerically for all complex a, q, z at machine or arbitrary\n"
        "precision (the result tracks the input precision); a shared machine kernel\n"
        "drives the scalar, packed/NDArray and Compile[] surfaces.\n"
        "D[MathieuS[a, q, z], z] = MathieuSPrime[a, q, z]; Series follows. Listable.");
    symtab_set_docstring("MathieuSPrime",
        "MathieuSPrime[a, q, z]\n"
        "\tgives the derivative with respect to z of the odd Mathieu function\n"
        "MathieuS[a, q, z]. D[MathieuSPrime[a, q, z], z] = (2 q Cos[2 z] - a)\n"
        "MathieuS[a, q, z]. Exact values: MathieuSPrime[a, 0, z] = Sqrt[a] Cos[Sqrt[a] z];\n"
        "even in z. Numerics as for MathieuS (machine, arbitrary precision,\n"
        "packed/NDArray, Compile[]). Listable.");
    symtab_set_docstring("WhittakerM",
        "WhittakerM[k, m, z]\n"
        "\tgives the Whittaker function M_{k,m}(z).\n"
        "Related to the Kummer confluent hypergeometric function by\n"
        "M_{k,m}(z) = E^(-z/2) z^(m+1/2) Hypergeometric1F1[m-k+1/2, 2m+1, z]. With\n"
        "an inexact argument it evaluates numerically at machine or arbitrary\n"
        "(MPFR) precision, real or complex, through that confluent form; a real\n"
        "machine argument uses a shared double kernel that also drives the\n"
        "NDArray/packed fast path and Compile[]. Special value: M_{k,m}(0) = 0 for\n"
        "Re(m) > -1/2. D[WhittakerM[k,m,z],z] = (1/2-k/z) WhittakerM[k,m,z] +\n"
        "((1/2+k+m)/z) WhittakerM[k+1,m,z]. Series at the origin (the z^(1/2+m)\n"
        "Puiseux form) is supported; Series at Infinity only for the terminating\n"
        "(elementary) case. Listable.");
    symtab_set_docstring("WhittakerW",
        "WhittakerW[k, m, z]\n"
        "\tgives the Whittaker function W_{k,m}(z).\n"
        "Related to the Tricomi confluent hypergeometric function by\n"
        "W_{k,m}(z) = E^(-z/2) z^(m+1/2) HypergeometricU[m-k+1/2, 2m+1, z]. With an\n"
        "inexact argument it evaluates numerically at machine or arbitrary (MPFR)\n"
        "precision, real or complex, through that confluent form; a real machine\n"
        "argument uses a shared double kernel that also drives the NDArray/packed\n"
        "fast path and Compile[]. Values at z = 0: 0 for |Re m| < 1/2,\n"
        "1/Gamma[1-k] for m = +-1/2, ComplexInfinity for |Re m| > 1/2.\n"
        "D[WhittakerW[k,m,z],z] = (1/2-k/z) WhittakerW[k,m,z] - WhittakerW[1+k,m,z]/z.\n"
        "Series (origin and Infinity) for the terminating (elementary) case via\n"
        "LaguerreL. Listable.");
    symtab_set_docstring("LegendreQ",
        "LegendreQ[n, x]\n"
        "\tgives the Legendre function of the second kind Q_n(x).\n"
        "LegendreQ[n, m, x] gives the associated Legendre function Q_n^m(x).\n"
        "LegendreQ[n, m, a, x] gives the Legendre function of type a (a in\n"
        "{1, 2, 3}, default 1). For integer n the explicit closed form\n"
        "P_n(x) (Log[1+x] - Log[1-x])/2 + v_n(x) is generated; a non-integer\n"
        "degree or order with an inexact argument evaluates numerically at\n"
        "machine or arbitrary (MPFR) precision, real or complex, inside or\n"
        "outside (-1, 1). D[LegendreQ[n,x],x] and the origin Series are supported.\n"
        "Listable.");
    symtab_set_docstring("StieltjesGamma",
        "StieltjesGamma[n]\n"
        "\tgives the n-th Stieltjes constant gamma_n, the Laurent coefficients of\n"
        "\tZeta about s = 1.\n"
        "StieltjesGamma[n, a]\n"
        "\tgives the generalized constant gamma_n(a), the same for Zeta[s, a].\n"
        "StieltjesGamma[0] is EulerGamma and StieltjesGamma[n, 1] is StieltjesGamma[n];\n"
        "other exact calls stay symbolic and appear in Series expansions of Zeta.\n"
        "An inexact a, or N, evaluates numerically at any precision. n must be a\n"
        "non-negative machine integer (StieltjesGamma::intnm). Listable, NHoldFirst.");
    symtab_set_docstring("EulerGamma",
        "EulerGamma\n"
        "\tis Euler's constant gamma, with numerical value ~= 0.5772156649.\n"
        "EulerGamma is the Euler-Mascheroni constant, the limit of\n"
        "HarmonicNumber[n] - Log[n] as n -> Infinity. It is a mathematical\n"
        "constant: it has attributes Constant and Protected, NumericQ[EulerGamma]\n"
        "is True, and D[EulerGamma, x] is 0. N[EulerGamma, prec] evaluates it to\n"
        "any precision.");
    symtab_set_docstring("Pi",
        "Pi\n"
        "\tis pi, with numerical value ~= 3.14159.\n"
        "Pi is a mathematical constant: it has attributes Constant and Protected,\n"
        "NumericQ[Pi] is True, and D[Pi, x] is 0. N[Pi, prec] evaluates it to any\n"
        "precision.");
    symtab_set_docstring("E",
        "E\n"
        "\tis the exponential constant e (base of natural logarithms), with\n"
        "\tnumerical value ~= 2.71828.\n"
        "E is a mathematical constant: it has attributes Constant and Protected,\n"
        "NumericQ[E] is True, and D[E, x] is 0. N[E, prec] evaluates it to any\n"
        "precision.");
    symtab_set_docstring("I",
        "I\n"
        "\tis the imaginary unit Sqrt[-1].\n"
        "I represents the imaginary unit; I^2 evaluates to -1 and complex numbers\n"
        "are written a + b I. It has attribute Protected, and N[I] is 0. + 1. I.");
    symtab_set_docstring("Catalan",
        "Catalan\n"
        "\tis Catalan's constant, with numerical value ~= 0.915966.\n"
        "Catalan is the sum over k >= 0 of (-1)^k (2 k + 1)^-2. It is a\n"
        "mathematical constant: it has attributes Constant and Protected,\n"
        "NumericQ[Catalan] is True, and D[Catalan, x] is 0. N[Catalan, prec]\n"
        "evaluates it to any precision.");
    symtab_set_docstring("Degree",
        "Degree\n"
        "\tgives the number of radians in one degree, with numerical value\n"
        "\tPi/180 (~= 0.0174533).\n"
        "Multiply by Degree to convert degrees to radians, so 30 Degree is 30\n"
        "degrees. It is a mathematical constant: it has attributes Constant and\n"
        "Protected, NumericQ[Degree] is True, and D[Degree, x] is 0. N[Degree,\n"
        "prec] evaluates it to any precision.");
    symtab_set_docstring("GoldenRatio",
        "GoldenRatio\n"
        "\tis the golden ratio phi = (1 + Sqrt[5])/2, with numerical value\n"
        "\t~= 1.61803.\n"
        "GoldenRatio is the positive root of x^2 == x + 1. It is a mathematical\n"
        "constant: it has attributes Constant and Protected, NumericQ[GoldenRatio]\n"
        "is True, and D[GoldenRatio, x] is 0. N[GoldenRatio, prec] evaluates it to\n"
        "any precision.");
    symtab_set_docstring("GoldenAngle",
        "GoldenAngle\n"
        "\tis the golden angle (3 - Sqrt[5]) Pi = 2 Pi / GoldenRatio^2, with\n"
        "\tnumerical value ~= 2.39996 radians (~= 137.5 degrees).\n"
        "GoldenAngle is a mathematical constant: it has attributes Constant and\n"
        "Protected, NumericQ[GoldenAngle] is True, and D[GoldenAngle, x] is 0.\n"
        "N[GoldenAngle, prec] evaluates it to any precision.");
    symtab_set_docstring("Glaisher",
        "Glaisher\n"
        "\tis the Glaisher-Kinkelin constant A, with numerical value ~= 1.28243.\n"
        "Glaisher's constant satisfies Log[A] == 1/12 - Zeta'[-1], where Zeta is\n"
        "the Riemann zeta function. It is a mathematical constant: it has\n"
        "attributes Constant and Protected, NumericQ[Glaisher] is True, and\n"
        "D[Glaisher, x] is 0. N[Glaisher, prec] evaluates it to any precision.");
    symtab_set_docstring("Khinchin",
        "Khinchin\n"
        "\tis Khinchin's constant K (also Khintchine's constant), with numerical\n"
        "\tvalue ~= 2.68545.\n"
        "Khinchin's constant is the limiting geometric mean of the partial\n"
        "quotients in the continued-fraction expansion of almost every real\n"
        "number, given by the product over s >= 1 of (1 + 1/(s (s + 2)))^Log2[s].\n"
        "It is a mathematical constant: it has attributes Constant and Protected,\n"
        "NumericQ[Khinchin] is True, and D[Khinchin, x] is 0. N[Khinchin, prec]\n"
        "evaluates it to any precision.");
    symtab_set_docstring("Factorial2", "Factorial2[n] (also typeset n!!) gives the double factorial of n.\nFor non-negative integer n: n!! = n * (n-2) * (n-4) * ... down to 2 (n even) or 1 (n odd).\nSpecial values: 0!! = 1, (-1)!! = 1.\nNegative even integers give ComplexInfinity; a negative odd integer -(2k+1) gives (-1)^k/(2k-1)!! ((-3)!! = -1, (-5)!! = 1/3).\nA non-integer numeric argument (under N) evaluates via 2^(n/2) (Pi/2)^((Cos[n Pi]-1)/4) Gamma[n/2+1] (real, complex, arbitrary precision).\nFactorial2 stays unevaluated on symbolic arguments.");
    symtab_set_docstring("Fibonacci",
        "Fibonacci[n]\n"
        "\tgives the nth Fibonacci number F_n.\n"
        "Fibonacci[n, x]\n"
        "\tgives the nth Fibonacci polynomial F_n(x).\n"
        "Exact integer orders are computed via GMP fast doubling (numbers) or the\n"
        "recurrence F_k = x F_{k-1} + F_{k-2} (polynomials); negative orders use\n"
        "F_{-n} = (-1)^(n+1) F_n. Inexact or complex orders evaluate the\n"
        "generalized closed form numerically. Listable; symbolic orders stay\n"
        "unevaluated.");
    symtab_set_docstring("LucasL",
        "LucasL[n]\n"
        "\tgives the nth Lucas number L_n.\n"
        "LucasL[n, x]\n"
        "\tgives the nth Lucas polynomial L_n(x).\n"
        "Exact integer orders are computed via GMP fast doubling (numbers, using\n"
        "L_m = 2 F_{m+1} - F_m) or the recurrence L_k = x L_{k-1} + L_{k-2} with\n"
        "L_0 = 2, L_1 = x (polynomials); negative orders use L_{-n} = (-1)^n L_n.\n"
        "Inexact or complex orders evaluate the generalized closed form\n"
        "L_n = phi^n + Cos[Pi n] phi^-n (phi = GoldenRatio) numerically.\n"
        "Listable; symbolic orders stay unevaluated.");
    symtab_set_docstring("Binomial",
        "Binomial[n, m]\n"
        "\tgives the binomial coefficient C(n, m) = n! / (m! (n-m)!).\n"
        "For non-negative integer arguments, computed exactly via GMP's\n"
        "mpz_bin_uiui. Generalised forms (negative or symbolic n, half-integer\n"
        "m) reduce through the Gamma functional equation. Rational, real, and\n"
        "complex operands evaluate numerically as\n"
        "Gamma[n+1]/(Gamma[m+1] Gamma[n-m+1]): machine precision when an argument\n"
        "is a machine real, and arbitrary precision under N[Binomial[..], p];\n"
        "complex arguments reuse the complex Gamma. Non-decidable forms stay\n"
        "symbolic.");

    symtab_set_docstring("HypergeometricPFQ",
        "HypergeometricPFQ[{a1, ...}, {b1, ...}, z]\n"
        "\tis the generalized hypergeometric function pFq(a;b;z), the series\n"
        "Sum (prod_i Pochhammer[a_i, k] / prod_j Pochhammer[b_j, k]) z^k / k!.\n"
        "Common upper/lower parameters cancel; a non-positive integer upper\n"
        "parameter terminates the series to a polynomial. Numeric arguments give\n"
        "a number correct to their precision (machine or MPFR, real or complex):\n"
        "p<=q for all z, p==q+1 continued to the whole plane (cut z > 1 from below),\n"
        "terminating series for every p, q.");

    symtab_set_docstring("Hypergeometric0F1",
        "Hypergeometric0F1[b, z]\n"
        "\tis the confluent hypergeometric 0F1, equal to "
        "HypergeometricPFQ[{}, {b}, z].");

    symtab_set_docstring("Hypergeometric1F1",
        "Hypergeometric1F1[a, b, z]\n"
        "\tis Kummer's confluent hypergeometric 1F1, equal to "
        "HypergeometricPFQ[{a}, {b}, z].");

    symtab_set_docstring("Hypergeometric2F1",
        "Hypergeometric2F1[a, b, c, z]\n"
        "\tis the Gauss hypergeometric 2F1, equal to "
        "HypergeometricPFQ[{a, b}, {c}, z]; continued analytically to the whole\n"
        "plane, with the cut z > 1 taking the limit from below.");

    symtab_set_docstring("MeijerGReduce",
        "MeijerGReduce[expr, x]\n"
        "\trewrites expr in terms of Inactive[MeijerG][{{a1..an}, {an+1..ap}},\n"
        "{{b1..bm}, {bm+1..bq}}, w] (argument c x) or Inactive[MeijerG][alist, blist, w, r]\n"
        "(argument c x^(1/r), w = c^r x), valid for x > 0. Sums are mapped, constants and\n"
        "powers of x stay outside, and each other factor of a product becomes its own G\n"
        "(exp, trig, hyperbolic, Log, ArcTan/ArcCot, powers of 1 + c x^q, UnitStep[1 - x],\n"
        "Bessel J/Y/I/K, Struve H, Erf/Erfc, Ei/E_n, Si/Ci, Fresnel S/C, Gamma[a, x],\n"
        "EllipticK/E). Factors with no G form are kept; returns unevaluated when none\n"
        "has one. Activate gives back an expression equal to expr.");

    symtab_set_docstring("MeijerG",
        "MeijerG[{{a1, ..., an}, {an+1, ..., ap}}, {{b1, ..., bm}, {bm+1, ..., bq}}, z]\n"
        "\tis the Meijer G-function G^{m,n}_{p,q}(z | a; b), the Mellin-Barnes integral\n"
        "(1/(2 Pi I)) Int prod_{j<=m} Gamma[bj+s] prod_{j<=n} Gamma[1-aj-s] /\n"
        "(prod_{j>n} Gamma[aj+s] prod_{j>m} Gamma[1-bj-s]) z^-s ds.\n"
        "MeijerG[alist, blist, z, r] is the generalized form, s -> r s with a factor r\n"
        "(log w = log z / r: not the principal z^(1/r) when |Arg z| > r Pi).\n"
        "Parameters are sorted within each group. Simple cases reduce automatically\n"
        "to Exp, powers, Bessel functions, HypergeometricU, EllipticK/E and\n"
        "HypergeometricPFQ (Slater's theorem); z = 0 gives 0, a finite value or\n"
        "ComplexInfinity. Evaluates to machine, arbitrary-precision and complex\n"
        "numbers (output precision = lowest input precision), including the log\n"
        "case of integer-spaced parameters; threads over a list or packed/NDArray\n"
        "z and compiles. Inconsistent parameters (m = n = 0, or ak - bj a positive\n"
        "integer for k <= n, j <= m) give MeijerG::hdiv.");

    symtab_set_docstring("FunctionExpand",
        "FunctionExpand[expr]\n"
        "\texpands special functions in expr into simpler ones. MeijerG becomes\n"
        "BesselK / HypergeometricU where its shape (in z or 1/z) is one, else its\n"
        "Slater expansion (HypergeometricPFQ terms, named where a term has a\n"
        "classical form); p == q with m + n <= p gives a Piecewise of the inner\n"
        "(|z| < 1) and outer (|z| > 1) expansions; the log case is left alone.\n"
        "PolyLog[n, w] at an exact root of unity w = E^(I Pi r) (integer n >= 2)\n"
        "becomes Re + I Im in Pi^n, Zeta[n], Catalan, or PolyGamma terms;\n"
        "PolyLog[2, z], z an exact number one anharmonic map (1 - z, 1/z,\n"
        "z/(z - 1), ...) from such a w, 1/2 or 2, is closed by the reflection,\n"
        "Landen and inversion formulas (PolyLog[2, (1 + I)/2], PolyLog[2, 1 + I]);\n"
        "Log[w] and Log[1 + w] become I Pi r and Log[2 Cos[Pi r/2]] + I Pi r/2;\n"
        "PolyGamma[m, 1/2 | 1/4 | 3/4] uses Zeta, Catalan and Pi where closed.\n"
        "FunctionExpand[expr, assum] accepts assumptions (not yet used).");

    // Structural Manipulation
    symtab_set_docstring("List",
        "{e1, e2, ...} or List[e1, e2, ...]\n"
        "\trepresents an ordered list of the elements ei.\n"
        "List is the fundamental container head: vectors are lists, matrices are\n"
        "lists of lists, and the structural operators (Part, Map, Take, Drop,\n"
        "Length, ...) act on List. Elements are evaluated normally and kept in the\n"
        "given order (List has no Orderless attribute). The parser writes the {...}\n"
        "syntax to List, and the printer renders List[...] back as {...}.");
    symtab_set_docstring("Part",
        "expr[[i]] or Part[expr, i]\n"
        "\tgives the i-th part of expr.\n"
        "expr[[-i]]\n"
        "\tcounts from the end.\n"
        "expr[[0]]\n"
        "\tgives the head of expr.\n"
        "expr[[i, j, ...]] or Part[expr, i, j, ...]\n"
        "\tis equivalent to expr[[i]][[j]]..., descending into nested parts.\n"
        "expr[[{i1, i2, ...}]]\n"
        "\tgives a list of the parts i1, i2, ... of expr (wrapped in the head of expr).\n"
        "expr[[m;;n]] / expr[[m;;n;;s]]\n"
        "\tgives the span of parts m through n (with optional step s); ;; alone or All means all parts.\n\n"
        "Part is treated as atomic on Integer, Real, String, Symbol, Rational[n, d], and Complex[re, im]; "
        "Part[atom, i] for i != 0 stays unevaluated.\n"
        "Indices are 1-based and may be negative; out-of-range indices leave the expression unevaluated.\n"
        "On a LinkedList, ll[[i]] is O(1); All, a span or a list of indices gives a new LinkedList; "
        "ll[[spec]] = v writes the list in place.");
    symtab_set_docstring("Extract",
        "Extract[expr, pos]\n"
        "\textracts the part of expr at the position specified by pos.\n"
        "Extract[expr, {pos1, pos2, ...}]\n"
        "\textracts a list of parts of expr.\n"
        "Extract[expr, pos, h]\n"
        "\textracts parts of expr, wrapping each of them with head h before evaluation.\n"
        "Extract[pos]\n"
        "\trepresents an operator form of Extract that can be applied to an expression.\n\n"
        "The position pos has the same form as a Position result: a list of indices "
        "{i1, i2, ...} that descends i1 into expr, then i2, etc. A scalar index n is "
        "treated as the path {n}, so Extract[expr, n] is equivalent to Extract[expr, {n}]; "
        "in particular Extract[expr, 0] gives Head[expr].\n"
        "Indices are 1-based and may be negative; index 0 selects the head. "
        "Extract is treated as atomic on Integer, Real, String, Symbol, "
        "Rational[n, d], and Complex[re, im].");
    symtab_set_docstring("Span", "i;;j represents a span of elements i through j. i;;j;;k represents a span in steps of k.");
    symtab_set_docstring("UpTo",
        "UpTo[n]\n"
        "\tis a symbolic specification that represents up to n objects or positions. If n objects or positions are available, all are used. If fewer are available, only those available are used.");
    symtab_set_docstring("Take",
        "Take[list, n]\n"
        "\tgives the first n elements of list.\n"
        "Take[list, -n]\n"
        "\tgives the last n elements.\n"
        "Take[list, {m, n}]\n"
        "\tgives elements m through n.\n"
        "Take[list, {m, n, s}]\n"
        "\tgives elements m through n in steps of s.\n"
        "Take[list, {m}]\n"
        "\tgives the single element at position m (wrapped in the head of list).\n"
        "Take[list, spec1, spec2, ...]\n"
        "\ttakes elements at successive levels, e.g. a sub-block of a matrix.\n\n"
        "Negative indices count from the end; UpTo[n], All, and None are also accepted\n"
        "as specifications. Indices are 1-based; out-of-range requests leave the\n"
        "expression unevaluated. Take operates on any expression, not just List.\n"
        "On a LinkedList it gives a new LinkedList, copied a chunk at a time;\n"
        "out-of-range positions give Take::take.");
    symtab_set_docstring("Drop",
        "Drop[list, n]\n"
        "\tgives list with its first n elements dropped.\n"
        "Drop[list, -n]\n"
        "\tdrops the last n elements.\n"
        "Drop[list, {m, n}]\n"
        "\tdrops elements m through n.\n"
        "Drop[list, {m, n, s}]\n"
        "\tdrops elements m through n in steps of s.\n"
        "Drop[list, {m}]\n"
        "\tdrops the single element at position m.\n"
        "Drop[list, spec1, spec2, ...]\n"
        "\tdrops elements at successive levels.\n\n"
        "Negative indices count from the end; UpTo[n], All, and None are also accepted.\n"
        "Indices are 1-based; out-of-range requests leave the expression unevaluated.\n"
        "On a LinkedList it gives a new LinkedList; out-of-range positions give\n"
        "Drop::drop.");


    // Linear Algebra
    symtab_set_docstring("Dot",
        "a . b . c or Dot[a, b, c]\n"
        "\tcontracts the last index of each argument with the first index of\n"
        "\tthe next: matrix-matrix, matrix-vector, vector-vector, and general\n"
        "\ttensor inner products.\n"
        "Numeric machine-precision Real / Complex matrix-matrix dot dispatches\n"
        "to BLAS dgemm / zgemm when available; exact and symbolic inputs use\n"
        "the elementwise sum-of-products.");
    symtab_set_docstring("NonCommutativeMultiply",
        "a ** b ** c or NonCommutativeMultiply[a, b, c]\n"
        "\tis a general associative, but non-commutative, form of\n"
        "\tmultiplication. Instances are automatically flattened (it has\n"
        "\tattribute Flat), but no other simplification is performed: a**b is\n"
        "\tnot reordered to b**a, 0**a and 1**a stay as given, and Expand /\n"
        "\tSimplify do not operate on it. Use it as a generalization of\n"
        "\tordinary multiplication for special mathematical objects (e.g.\n"
        "\tcomposition in an algebra of differential operators).");
    symtab_set_docstring("Det",
        "Det[m]\n"
        "\tgives the determinant of the square matrix m.\n"
        "Exact integer / rational inputs use FLINT (fmpq_mat_det); symbolic\n"
        "inputs use a memoised Laplace cofactor expansion, expanded unless an\n"
        "entry has a sum in a denominator; machine-precision Real / Complex\n"
        "inputs dispatch to LAPACK LU (dgetrf / zgetrf) and accumulate the\n"
        "pivot-signed product of diagonal entries; arbitrary-precision MPFR\n"
        "inputs run a Doolittle LU at the input precision.");
    symtab_set_docstring("Permanent",
        "Permanent[m]\n"
        "\tgives the permanent of the square matrix m: the sum over all permutations\n"
        "\tsigma of Product[m[[i, sigma[i]]], {i, n}].\n"
        "Permanent[m, Modulus -> n]\n"
        "\tcomputes the permanent modulo n.\n"
        "Method -> \"MemoizedExpansion\" (row expansion memoised on the used column\n"
        "set; zero entries prune), \"MixedCoefficient\" (coefficient of x1...xn in\n"
        "Prod_i Sum_j m[[i,j]] xj, a layered DP), \"Ryser\" (Gray-code inclusion-\n"
        "exclusion, O(n 2^n)) or \"Glynn\" (Gray-code sign vectors, O(n 2^(n-1))).\n"
        "Automatic uses MemoizedExpansion for symbolic, small or sparse matrices and\n"
        "Glynn otherwise (Ryser modulo an even n). Exact matrices are computed\n"
        "multi-modularly (50-bit primes + CRT); machine matrices in doubles (an\n"
        "overflow gives an MPFR result); MPFR matrices at their own precision;\n"
        "symbolic matrices give the expanded polynomial.");
    symtab_set_docstring("Cross",
        "Cross[a, b]\n"
        "\tgives the vector cross product of two length-3 vectors.\n"
        "Cross[a1, a2, ..., a(n-1)]\n"
        "\tgives the generalized (n-1)-fold cross product in n dimensions,\n"
        "\ti.e. the unique vector orthogonal to all inputs whose components\n"
        "\tare the signed cofactor minors of the matrix [a1; a2; ...; en].");
    symtab_set_docstring("Grad",
        "Grad[f, {x1, ..., xn}]\n"
        "\tgives the gradient (D[f,x1], ..., D[f,xn]) of the scalar f; for an\n"
        "\tarray f a new innermost slot is appended, so a vector field yields\n"
        "\tits Jacobian.  Equivalent to D[f, {{x1, ..., xn}}].\n"
        "Grad[f, {x1, ..., xn}, chart]\n"
        "\tgives the gradient of a scalar in the orthonormal basis of chart, one\n"
        "\tof \"Cartesian\", \"Polar\", \"Cylindrical\", \"Spherical\".");
    symtab_set_docstring("Div",
        "Div[{f1, ..., fn}, {x1, ..., xn}]\n"
        "\tgives the divergence D[f1,x1] + ... + D[fn,xn]; for a rank-k array f\n"
        "\tit contracts the innermost slot against the variables, yielding a\n"
        "\trank-(k-1) result.\n"
        "Div[f, {x1, ..., xn}, chart]\n"
        "\tgives the divergence of a vector field in the orthonormal basis of\n"
        "\tchart (\"Cartesian\", \"Polar\", \"Cylindrical\", \"Spherical\").");
    symtab_set_docstring("Curl",
        "Curl[{f1, f2}, {x1, x2}]\n"
        "\tgives the scalar curl D[f2,x1] - D[f1,x2].\n"
        "Curl[{f1, f2, f3}, {x1, x2, x3}]\n"
        "\tgives the vector curl (D[f3,x2]-D[f2,x3], D[f1,x3]-D[f3,x1],\n"
        "\tD[f2,x1]-D[f1,x2]).  For an n*n*...*n array the generalized\n"
        "\tLevi-Civita curl (depth n-k-1) is returned.\n"
        "Curl[f, {x1, ..., xn}, chart]\n"
        "\tgives the curl of a vector field in the orthonormal basis of chart\n"
        "\t(\"Cartesian\", \"Polar\", \"Cylindrical\", \"Spherical\").");
    symtab_set_docstring("Laplacian",
        "Laplacian[f, {x1, ..., xn}]\n"
        "\tgives the Laplacian D[f,{x1,2}] + ... + D[f,{xn,2}]; for an array f\n"
        "\tthe scalar Laplacian is applied to each component (same dimensions).\n"
        "Laplacian[f, {x1, ..., xn}, chart]\n"
        "\tgives the Laplacian of a scalar in chart (\"Cartesian\", \"Polar\",\n"
        "\t\"Cylindrical\", \"Spherical\").");
    symtab_set_docstring("Norm",
        "Norm[expr]\n"
        "\tgives the 2-norm of a number, vector, or matrix (for a matrix the\n"
        "\tspectral norm, its largest singular value -- exact as a radical or\n"
        "\tRoot for an exact matrix).\n"
        "Norm[expr, p]\n"
        "\tgives the p-norm: Abs[expr] for scalars; (Sum |xi|^p)^(1/p) for\n"
        "\tvectors with 1 <= p < Infinity; Max[Abs[expr]] for p == Infinity;\n"
        "\tinduced operator norm for matrices when p is 1, 2, or Infinity.");
    symtab_set_docstring("Normalize",
        "Normalize[v]\n"
        "\tgives the normalized form of a vector v (effectively v / Norm[v]).\n"
        "Normalize[z]\n"
        "\tgives the normalized form of a scalar (incl. complex) z, namely z / Abs[z].\n"
        "Normalize[expr, f]\n"
        "\tnormalizes with respect to the norm function f, i.e. expr / f[expr].\n"
        "Zero input is returned unchanged.");
    symtab_set_docstring("Tr",
        "Tr[m]\n"
        "\tgives the trace of the matrix m, i.e. the sum of its diagonal\n"
        "\tentries (for a rectangular m, sums entries m[[i, i]] up to\n"
        "\tMin[Dimensions[m]]).\n"
        "Tr[m, f]\n"
        "\tcombines the diagonal entries with f instead of Plus.\n"
        "Tr[m, f, n]\n"
        "\twalks down to level n, summing the multi-index diagonal of a\n"
        "\trank-n tensor.");
    symtab_set_docstring("RowReduce",
        "RowReduce[m]\n"
        "\tgives the row-reduced form of the matrix m.\n"
        "RowReduce[m, Method -> \"<name>\"]\n"
        "\truns a specific elimination algorithm.  Accepted method names:\n"
        "\t  \"Automatic\"                 — alias for \"DivisionFreeRowReduction\" (default)\n"
        "\t  \"DivisionFreeRowReduction\"  — Bareiss-like fraction-free Gauss-Jordan\n"
        "\t  \"OneStepRowReduction\"       — classical Gauss-Jordan with division per pivot\n"
        "\t  \"CofactorExpansion\"         — identity-if-invertible via Laplace cofactor\n"
        "\t                                 Det[m] (singular / rectangular m falls back\n"
        "\t                                 to \"DivisionFreeRowReduction\")\n"
        "RowReduce[m, ZeroTest -> f]\n"
        "\tuses the predicate f to decide when an entry is zero during the\n"
        "\treduction (an entry is zero iff f[entry] is True).  Both a body\n"
        "\tsuch as (RootReduce[Together[#]] === 0 &) and a predicate head\n"
        "\tsuch as PossibleZeroQ are accepted; use it to catch algebraic\n"
        "\tzeros a structural test would miss.  May be combined with Method.");
    symtab_set_docstring("LatticeReduce",
        "LatticeReduce[m]\n"
        "\tgives an LLL-reduced basis for the lattice spanned by the rows\n"
        "\t(vectors) of m.  The entries of m may be integers, Gaussian\n"
        "\tintegers, rationals, or Gaussian rationals.  Reduction is exact\n"
        "\t(GMP rational arithmetic, so it is correct for both machine-size\n"
        "\tand arbitrary-precision entries) and preserves the lattice, its\n"
        "\tdeterminant, and every linear relation among the rows.  The rows\n"
        "\tmust be linearly independent.");
    symtab_set_docstring("FindIntegerNullVector",
        "FindIntegerNullVector[{x1, ..., xn}]\n"
        "\tfinds integers {a1, ..., an}, not all zero, with "
        "a1 x1 + ... + an xn == 0 (PSLQ / integer-relation detection).\n"
        "FindIntegerNullVector[{x1, ..., xn}, d]\n"
        "\trestricts the search to relations of norm <= d.\n"
        "The xi may be real or complex, exact or inexact; for complex xi the "
        "ai are Gaussian integers.  Exact relations are validated with "
        "PossibleZeroQ; for inexact xi the relation holds to the precision of "
        "the input.  When no relation is found the call is returned "
        "unevaluated.\n"
        "Options:\n"
        "\tWorkingPrecision    Automatic, or a digit count for the search.\n"
        "\tZeroTest            Automatic, or a function applied to the residual.");
    symtab_set_docstring("IdentityMatrix", "IdentityMatrix[n] gives the n x n identity matrix.\nIdentityMatrix[{m, n}] gives the m x n identity matrix.\nIdentityMatrix[n, SparseArray] or IdentityMatrix[{m, n}, SparseArray] gives it as a SparseArray.");
    symtab_set_docstring("Fit", "Fit[data, {f1, ..., fn}, vars] finds a least-squares fit a1 f1 + ... + an fn to data for functions of the variables vars (a symbol or list of symbols).\nFit[{m, v}] gives the coefficient vector minimizing ||m.a - v|| for design matrix m and response vector v.\nFit[..., \"prop\"] gives a property: \"BasisFunctions\", \"BestFit\", \"BestFitParameters\", \"Coordinates\", \"Data\", \"DesignMatrix\", \"FitResiduals\", \"Function\", \"PredictedResponse\", \"Response\", or a list of them.\nData may be a list of values {v1, ...} (coordinates 1, 2, ...), univariate pairs {{x, v}, ...}, or multivariate rows {{x, y, ..., v}, ...}, as a List, packed List or NDArray.\nOptions: WorkingPrecision (Automatic | n | Infinity), FitRegularization (None, rfun, {\"Tikhonov\"|\"L2\"|\"RidgeRegression\"|\"LASSO\"|\"L1\"|\"Variation\"|\"TotalVariation\"|\"Curvature\", lambda}, or a list of terms), NormFunction (a function, {\"HuberPenalty\", a}, {\"DeadzoneLinearPenalty\", a}, {\"Penalty\", pf}).");
    symtab_set_docstring("FindFit", "FindFit[data, expr, pars, vars] finds numerical values of the parameters pars that make expr the best fit to data as a function of vars; the result is {p1 -> v1, ...}.\nFindFit[data, {expr, cons}, pars, vars] fits subject to the parameter constraints cons (equations, inequalities, logical combinations).\nFindFit[data, exprspec, pars, vars, \"prop\"] gives a property: \"BestFitParameters\", \"BestFit\", \"Function\", \"Coordinates\", \"Response\", \"PredictedResponse\", \"FitResiduals\", or a list of them.\nData: {f1, f2, ...} (coordinates 1, 2, ...) or {{x1, y1, ..., f1}, ...}, as a List, packed List or NDArray. A parameter is p (start 1), {p, p0}, or {p, p0, lo, hi}.\nA model linear in the parameters is solved exactly as Fit does; otherwise least squares uses Levenberg-Marquardt, and other norms, constraints and methods FindMinimum or NMinimize.\nOptions: AccuracyGoal, PrecisionGoal, MaxIterations (Automatic = 100), Method (Automatic, \"LevenbergMarquardt\", \"Newton\", \"QuasiNewton\", \"ConjugateGradient\", \"PrincipalAxis\", NMinimize, any FindMinimum method), Gradient (Automatic, {d/dp1 expr, ...}, \"FiniteDifference\"), EvaluationMonitor, StepMonitor, WorkingPrecision, NormFunction and FitRegularization (as for Fit).");
    symtab_set_docstring("DesignMatrix", "DesignMatrix[data, {f1, ..., fn}, vars] gives the design matrix with entries f_i evaluated at the data coordinates.\nData shapes match Fit. The WorkingPrecision option converts entries to machine or n-digit reals; otherwise they are exact.");
    symtab_set_docstring("Diagonal",
        "Diagonal[m]\n"
        "\tgives the list of elements on the leading diagonal of the matrix m\n"
        "\t(length Min[rows, cols], so it works for a non-square m).\n"
        "Diagonal[m, k]\n"
        "\tgives the elements on the k-th diagonal of m: k > 0 above the leading\n"
        "\tdiagonal, k < 0 below.  An out-of-range k gives {}.");
    symtab_set_docstring("DiagonalMatrix", "DiagonalMatrix[list] gives a matrix with the elements of list on the leading diagonal, and zero elsewhere.\nDiagonalMatrix[list, k] gives a matrix with the elements of list on the k-th diagonal.\nDiagonalMatrix[list, k, n] pads with zeros to create an n x n matrix.");
    symtab_set_docstring("HilbertMatrix", "HilbertMatrix[n] gives the n x n Hilbert matrix with entries 1/(i + j - 1).\nHilbertMatrix[{m, n}] gives the m x n Hilbert matrix.\nEntries are exact Rationals unless the WorkingPrecision option requests MachinePrecision or a digit count.");
    symtab_set_docstring("HankelMatrix", "HankelMatrix[n] gives the n x n Hankel matrix with first row and column the integers 1..n.\nHankelMatrix[{c1, ..., cm}] gives the m x m Hankel matrix with first column the given list.\nHankelMatrix[{c1, ..., cm}, {r1, ..., rn}] gives the m x n Hankel matrix with first column the first list and last row the second.\nA Hankel matrix is constant along its antidiagonals; entries are copied verbatim.");
    symtab_set_docstring("ToeplitzMatrix", "ToeplitzMatrix[n] gives the n x n Toeplitz matrix with first row and column the integers 1..n.\nToeplitzMatrix[{c1, ..., cn}] gives the n x n symmetric Toeplitz matrix with first column the given list.\nToeplitzMatrix[{c1, ..., cm}, {r1, ..., rn}] gives the m x n Toeplitz matrix with first column the first list and first row the second.\nA Toeplitz matrix is constant along its diagonals; entries are copied verbatim.");
    symtab_set_docstring("VandermondeMatrix", "VandermondeMatrix[{x1, ..., xn}] gives the n x n Vandermonde matrix with entry (i, j) equal to xi^(j-1).\nVandermondeMatrix[{x1, ..., xn}, k] gives the n x k Vandermonde matrix.\nThe nodes need not be numerical or distinct; columns are successive powers, so the first column is all ones.");
    symtab_set_docstring("Inverse",
        "Inverse[m]\n"
        "\tgives the inverse of a square matrix m.\n"
        "Inverse[m, Method -> \"<name>\"]\n"
        "\truns a specific inversion algorithm.\n"
        "\n"
        "Inverse works on both symbolic and numerical matrices.\n"
        "For matrices with approximate real or complex numbers, the\n"
        "inverse is generated to the maximum possible precision given the\n"
        "input.  Inverse::sing is issued for singular matrices and\n"
        "Inverse::matsq for non-square / empty input; in either case the\n"
        "call is returned unevaluated.\n"
        "\n"
        "Accepted method names:\n"
        "  \"Automatic\"                 — alias for \"DivisionFreeRowReduction\" (default)\n"
        "  \"DivisionFreeRowReduction\"  — Bareiss-like fraction-free Gauss-Jordan on [m | I]\n"
        "  \"OneStepRowReduction\"       — classical Gauss-Jordan with division per pivot\n"
        "  \"CofactorExpansion\"         — adjugate / determinant formula via Laplace expansion\n"
        "\n"
        "An unknown method name emits Inverse::method and leaves the call\n"
        "unevaluated.  Method -> Automatic (the symbol) is also accepted.");
    symtab_set_docstring("PseudoInverse",
        "PseudoInverse[m]\n"
        "\tfinds the Moore-Penrose pseudoinverse of a rectangular matrix m.\n"
        "PseudoInverse[m, Tolerance -> t]\n"
        "\tspecifies that singular values smaller than t times the maximum\n"
        "\tsingular value should be dropped.  With the default setting\n"
        "\tTolerance -> Automatic, the rationalisation precision of the\n"
        "\tinput is used (Real -> 53 bits, MPFR -> input precision).\n"
        "\n"
        "For non-singular square matrices m, the pseudoinverse coincides\n"
        "with the standard inverse: PseudoInverse[m] == Inverse[m].\n"
        "\n"
        "PseudoInverse works on exact (Integer / Rational / Complex)\n"
        "matrices and on approximate (Real / MPFR) matrices.  For exact\n"
        "input the result is exact, via a full-rank decomposition.  A\n"
        "machine or MPFR matrix goes through its singular value\n"
        "decomposition at the input precision: singular values at or below\n"
        "the cutoff are dropped -- max(m, n) eps sigma1 for Tolerance ->\n"
        "Automatic, t sigma1 for an explicit Tolerance -> t.\n"
        "\n"
        "Algorithm: row-reduce m to identify rank r and a full-rank\n"
        "decomposition m = B . C with B m x r and C r x n.  Then\n"
        "    PseudoInverse[m] = ConjugateTranspose[C] . Inverse[C . ConjugateTranspose[C]]\n"
        "                                            . Inverse[ConjugateTranspose[B] . B]\n"
        "                                            . ConjugateTranspose[B].\n"
        "When m is the zero matrix the pseudoinverse is the corresponding\n"
        "zero matrix of transposed shape.");
    symtab_set_docstring("MatrixPower", "MatrixPower[m, n]\n\tgives the n-th matrix power of the square matrix m.\n\tMatrixPower[m, n, v] gives the n-th matrix power of the matrix m applied to the vector v.\n\tWhen n is negative, MatrixPower finds powers of the inverse of the matrix m.\n\tMatrixPower[m, 0] gives IdentityMatrix[Length[m]].\n\tA non-integer (rational, real, complex or symbolic) n gives the principal power, exp(n log m).");
    symtab_set_docstring("MatrixExp", "MatrixExp[m]\n\tgives the matrix exponential of the square matrix m.\n\tMatrixExp[m, v] gives the matrix exponential of m applied to the vector v, without forming MatrixExp[m] for a machine matrix.\n\tA symbolic m (MatrixExp[a t] with a numeric a, exact or machine) gives a sum of exponentials in t, in real Cos/Sin form for a real a.\n\tOptions: Method -> Automatic, Parameter -> t (computes MatrixExp[t m]).");
    symtab_set_docstring("MatrixLog", "MatrixLog[m]\n\tgives the principal matrix logarithm of the square matrix m.\n\tA real m with a negative real eigenvalue gives a complex result; a singular m has no logarithm.");
    symtab_set_docstring("MatrixFunction", "MatrixFunction[f, m]\n\tgives the matrix generated by the scalar function f at the square matrix m.\n\tf is a symbol or pure function; derivatives of f are used on Jordan blocks (exact m) and eigenvalue clusters (numeric m).");
    symtab_set_docstring("CharacteristicPolynomial",
        "CharacteristicPolynomial[m, x]\n"
        "\tgives the characteristic polynomial Det[m - x I] of the square\n"
        "\tmatrix m, as a polynomial in x.\n"
        "CharacteristicPolynomial[{m, a}, x]\n"
        "\tgives the generalized characteristic polynomial Det[m - x a].\n"
        "\n"
        "m may have integer, rational, machine- or arbitrary-precision real,\n"
        "complex, or symbolic entries.  The ordinary case is computed by the\n"
        "Faddeev-LeVerrier method (O(n^4)); the generalized case by Laplace\n"
        "expansion of m - x a.");
    symtab_set_docstring("Eigenvalues",
        "Eigenvalues[m]\n"
        "\tgives a list of the eigenvalues of the square matrix m.\n"
        "Eigenvalues[{m, a}]\n"
        "\tgives the generalized eigenvalues of m with respect to a.\n"
        "Eigenvalues[m, k]\n"
        "\tgives the first k eigenvalues (largest by absolute value).\n"
        "Eigenvalues[m, -k]\n"
        "\tgives the k eigenvalues smallest in absolute value.\n"
        "Eigenvalues[m, UpTo[k]]\n"
        "\tgives k eigenvalues, or as many as are available.\n"
        "\n"
        "Eigenvalues are computed from the roots of the characteristic\n"
        "polynomial Det[m - lambda I] (or Det[m - lambda a] for the\n"
        "generalised case). Approximate (Real / MPFR) matrices flow through\n"
        "the Solve rationalise -> solve -> numericalize pipeline and yield\n"
        "numerical eigenvalues sorted in order of decreasing absolute value.\n"
        "Repeated eigenvalues appear with their algebraic multiplicity.\n"
        "\n"
        "Options:\n"
        "    Cubics    -> False      (radicals for a general cubic; True forces them)\n"
        "    Quartics  -> False      (radicals for a general quartic; True forces them)\n"
        "    Method    -> Automatic  (numeric-matrix method dispatch)\n"        "    ZeroTest  -> Automatic  (accepted for consistency with Eigenvectors;\n"
        "                             the eigenvalues do not depend on it)\n"
        "  With Cubics/Quartics -> False (the default) a general irreducible cubic\n"
        "  or quartic characteristic polynomial is returned as held Root[] objects.\n"
        "  Special always-solvable families -- binomials, quadratic-in-x^m, and\n"
        "  biquadratic-after-depression quartics -- are always returned in radical\n"
        "  form regardless of these options.\n"
        "\n"
        "Method values for approximate-numeric matrices:\n"
        "  Automatic    selects Direct unless k is small (-> Arnoldi)\n"
        "               or the matrix is Hermitian-banded (-> Banded).\n"
        "  \"Direct\"     Hessenberg + implicit shifted QR (general); for\n"
        "               Hermitian inputs tridiagonalisation + Wilkinson-\n"
        "               shift symmetric QR.  Returns all eigenvalues.\n"
        "  \"Arnoldi\"    Krylov-subspace iteration for the k extreme\n"
        "               eigenvalues; accepts Method -> {\"Arnoldi\",\n"
        "               MaxIterations -> n, Tolerance -> t, BasisSize -> m}.\n"
        "  \"Banded\"     Hermitian only; auto-detects band structure and\n"
        "               reduces to tridiagonal before symmetric QR.\n"
        "  \"FEAST\"      Hermitian only; eigenvalues in a user-specified\n"
        "               Interval -> {a, b}; accepts Method ->\n"
        "               {\"FEAST\", \"Interval\" -> {a, b},\n"
        "                \"ContourPoints\" -> Ne, \"SubspaceSize\" -> m0,\n"
        "                \"MaxIterations\" -> k, \"Tolerance\" -> t}.\n"
        "Non-numeric matrices ignore Method and use the symbolic\n"
        "characteristic-polynomial pipeline.\n"
        "\n"
        "Implementation status: \"Direct\" runs the hand-rolled Householder\n"
        "tridiagonalisation + Wilkinson-shift symmetric QR kernel at\n"
        "machine precision for real symmetric matrices, the Hessenberg\n"
        "+ implicit double-shift Francis QR kernel for real non-symmetric\n"
        "matrices, a complex Householder tridiagonalisation + diagonal-\n"
        "phase correction + symmetric QR kernel for complex Hermitian\n"
        "matrices (returns real eigenvalues sorted by |lambda|\n"
        "descending), and a real-block-embedding kernel for complex\n"
        "non-Hermitian matrices (M = [[Re A, -Im A], [Im A, Re A]]\n"
        "routed through real Hessenberg + Francis QR with grouped\n"
        "complex Gram-Schmidt disambiguation of M's spec to recover\n"
        "spec(A)).  Automatic routes here too.  Arbitrary-precision\n"
        "(MPFR) inputs go through a parallel \"Direct\" kernel at the\n"
        "input's combined precision: all four shapes -- real symmetric\n"
        "(step 2d-A), real non-symmetric (step 2d-B), complex Hermitian\n"
        "(step 2d-C), and complex non-Hermitian (step 2d-D) -- return\n"
        "eigenvalues / eigenvectors carrying full input precision.\n"
        "\"Arnoldi\" is implemented in Phase 3 at both machine and MPFR\n"
        "precision: m-step classical Gram-Schmidt with one re-orthog-\n"
        "onalisation pass builds the Krylov basis V_m and the m x m\n"
        "upper Hessenberg H_m; H_m is diagonalised by reusing the\n"
        "\"Direct\" Francis QR pipeline (real machine, real MPFR, or via\n"
        "a 2mu x 2mu real-block embedding for complex H_m), and Ritz\n"
        "vectors V_m y_i lift back to A-eigenvectors.  Complex inputs\n"
        "use paired re/im storage for V_m and H_m.  Automatic routes to\n"
        "Arnoldi when n > 32 and k_spec is given with k <= max(20, n/10);\n"
        "small matrices always go through Direct (faster + exact).\n"
        "Default BasisSize is max(2k, 20) capped at n; on lucky breakdown\n"
        "(||w|| below tolerance at some step j) Arnoldi terminates early\n"
        "with j+1 exact eigenpairs.  MPFR Arnoldi carries through the\n"
        "input's combined precision via the same scratch-pool discipline\n"
        "as the Direct MPFR kernels.\n"
        "\"Banded\" (Phase 4, machine + MPFR) handles real symmetric and\n"
        "complex Hermitian matrices.  It auto-detects the half-bandwidth\n"
        "and reduces to symmetric tridiagonal form via Schwarz-style\n"
        "two-sided Givens rotations with bulge chasing (one off-band\n"
        "entry zeroed per Givens; the introduced bulge is chased b\n"
        "columns at a time until it falls past the matrix edge); the\n"
        "resulting tridiagonal eigenproblem reuses the Phase 2 symmetric\n"
        "QR.  Complex Hermitian banded uses paired re/im Givens with a\n"
        "real-c / complex-s parameterisation and the same phase-\n"
        "correction step as the Direct Hermitian kernel.  Banded refuses\n"
        "(returns NULL, falls back to Direct) when the matrix isn't\n"
        "Hermitian or when it's fully dense (b == n - 1).  Automatic\n"
        "routes here when the matrix is Hermitian, n > 8, and the half-\n"
        "bandwidth is at most max(8, n/4); narrower bands save more flops\n"
        "than wider ones.\n"
        "\"FEAST\" (Phase 5, machine + MPFR) handles Hermitian (real\n"
        "symmetric or complex Hermitian) input and returns only the\n"
        "eigenvalues in a user-supplied real Interval -> {a, b} -- a\n"
        "spectral-slice query rather than a full decomposition.  Uses\n"
        "Ne-point Gauss-Legendre quadrature (default Ne = 8; supported:\n"
        "2, 4, 8, 16) on the upper half of the elliptic contour through\n"
        "(a, 0) and (b, 0) to approximate the spectral projector\n"
        "P_[a,b](A); Schwarz symmetry halves the number of complex\n"
        "linear solves.  A Rayleigh-Ritz reduction with Cholesky\n"
        "B_q = L L^* extracts the in-interval eigenpairs by reusing the\n"
        "Direct symmetric / Hermitian kernel on L^-1 A_q L^-*.  Output\n"
        "is sorted by |lambda| descending so k_spec composes naturally\n"
        "with the in-interval filter.  Automatic never routes to FEAST\n"
        "(it requires the user to commit to an interval).  FEAST falls\n"
        "back to Direct (NULL return + one-shot stderr warning tagged\n"
        "with the reason) on: non-Hermitian input, missing Interval,\n"
        "degenerate or invalid {a, b} (interval_high <= interval_low),\n"
        "generalised eigenproblem, Cholesky failure on B_q (subspace\n"
        "too small for the spectral count), LU singular at any quad-\n"
        "rature node, or non-convergence within MaxIterations.");
    symtab_set_docstring("MatrixRank",
        "MatrixRank[m]\n"
        "\tgives the rank of the matrix m -- the number of linearly\n"
        "\tindependent rows (equivalently, of linearly independent\n"
        "\tcolumns).\n"
        "MatrixRank[m, Method -> \"<name>\"]\n"
        "\truns a specific elimination algorithm for the exact path.\n"
        "\tAccepted method names match NullSpace / RowReduce /\n"
        "\tLinearSolve / Inverse:\n"
        "\t  \"Automatic\"                 -- alias for \"DivisionFreeRowReduction\" (default)\n"
        "\t  \"DivisionFreeRowReduction\"  -- Bareiss-like fraction-free Gauss-Jordan\n"
        "\t  \"OneStepRowReduction\"       -- classical Gauss-Jordan with division per pivot\n"
        "\t  \"CofactorExpansion\"         -- identity-if-invertible (falls back to\n"
        "\t                                 DivisionFreeRowReduction on singular /\n"
        "\t                                 rectangular m)\n"
        "MatrixRank[m, Tolerance -> t]\n"
        "\tfor a machine matrix counts the singular values s with\n"
        "\ts > 0 and s >= t * s_max (Automatic: 100 $MachineEpsilon), the\n"
        "\tvalues SingularValueList keeps.  An exact matrix gets its exact\n"
        "\trank whatever the Tolerance.\n"
        "\n"
        "MatrixRank works on both numerical and symbolic matrices and\n"
        "on square or rectangular matrices.  The exact path routes\n"
        "through FLINT or RowReduce and counts the non-zero rows; the\n"
        "machine path takes an elimination's count when it is proved to\n"
        "equal the singular-value count, else computes the singular\n"
        "values; arbitrary precision eliminates at its own precision.\n"
        "\n"
        "An unknown Method value or Tolerance form emits\n"
        "MatrixRank::opt and leaves the call unevaluated.  A non-rank-2\n"
        "or empty matrix emits MatrixRank::matrix and the call is left\n"
        "unevaluated.");
    symtab_set_docstring("NullSpace",
        "NullSpace[m]\n"
        "\tgives a list of vectors that forms a basis for the null\n"
        "\tspace of the matrix m (i.e. vectors v such that m . v == 0).\n"
        "NullSpace[m, Method -> \"<name>\"]\n"
        "\truns a specific elimination algorithm.  Accepted method\n"
        "\tnames are the same as RowReduce / LinearSolve / Inverse:\n"
        "\t  \"Automatic\"                 — alias for \"DivisionFreeRowReduction\" (default)\n"
        "\t  \"DivisionFreeRowReduction\"  — Bareiss-like fraction-free Gauss-Jordan\n"
        "\t  \"OneStepRowReduction\"       — classical Gauss-Jordan with division per pivot\n"
        "\t  \"CofactorExpansion\"         — identity-if-invertible (falls back to\n"
        "\t                                 DivisionFreeRowReduction on singular /\n"
        "\t                                 rectangular m)\n"
        "NullSpace[m, ZeroTest -> f]\n"
        "\tuses the predicate f to decide when an entry is zero during the\n"
        "\treduction (an entry is zero iff f[entry] is True).  Both a body\n"
        "\tsuch as (RootReduce[Together[#]] === 0 &) and a predicate head\n"
        "\tsuch as PossibleZeroQ are accepted; use it to catch algebraic\n"
        "\tzeros a structural test would miss.  May be combined with Method.\n"
        "\n"
        "NullSpace works on both numerical and symbolic matrices.  The\n"
        "matrix m may be square or rectangular.  When m has full column\n"
        "rank the result is the empty list `{}`.\n"
        "\n"
        "Basis vectors are returned with the rightmost free column\n"
        "first.  For exact integer / rational input each basis vector\n"
        "is scaled to clear integer denominators, so the result is\n"
        "integer-valued whenever the input is integer-valued.  For\n"
        "symbolic input the basis vectors are left in their natural\n"
        "rational form.\n"
        "\n"
        "An unknown method name emits NullSpace::method and leaves the\n"
        "call unevaluated.  A non-rank-2 / empty matrix emits\n"
        "NullSpace::matrix and the call is left unevaluated.");
    symtab_set_docstring("QRDecomposition",
        "QRDecomposition[m]\n"
        "\tgives the QR decomposition of m as a list {q, r}, where q is\n"
        "\trow-orthonormal (row-unitary in the complex case) and r is\n"
        "\tupper triangular.  The original matrix satisfies\n"
        "\tm == ConjugateTranspose[q] . r.\n"
        "\n"
        "QRDecomposition computes the \"thin\" QR factorisation: when m\n"
        "has rank r, both q and r have r rows.  For an n x p input,\n"
        "q has dimensions r x n and r has dimensions r x p, so q's\n"
        "rows live in the column space of m and r encodes the original\n"
        "columns in that basis.\n"
        "\n"
        "QRDecomposition[m, Pivoting -> True]\n"
        "\tgives a list {q, r, p} where p is a p x p permutation matrix\n"
        "\tsuch that m . p == ConjugateTranspose[q] . r.  With pivoting\n"
        "\tthe diagonal of r appears in order of decreasing magnitude.\n"
        "\n"
        "QRDecomposition works on every input family supported by the\n"
        "rest of the linear-algebra builtins:\n"
        "\t- exact integer / rational matrices (output stays exact,\n"
        "\t  with Sqrt[...] in the column norms)\n"
        "\t- complex matrices (q's rows are unitary in the Hermitian\n"
        "\t  inner product)\n"
        "\t- machine-precision Real matrices (output is Real at machine\n"
        "\t  precision, matching the inexact-in / inexact-out contract)\n"
        "\t- arbitrary-precision MPFR matrices (output at the input\n"
        "\t  precision)\n"
        "\t- free-symbolic matrices (output in closed symbolic form)\n"
        "\n"
        "The algorithm is Modified Gram-Schmidt on the columns of m,\n"
        "applied through the evaluator so symbolic, exact, and inexact\n"
        "inputs share one code path.  Rank-deficient inputs (columns in\n"
        "the span of earlier columns) produce a shorter q / r without\n"
        "any error.\n"
        "\n"
        "A non-rank-2 or empty matrix emits QRDecomposition::matrix and\n"
        "the call is left unevaluated.  Unknown option keys or values\n"
        "emit QRDecomposition::opts and the call is left unevaluated.\n"
        "TargetStructure -> \"Structured\" is reserved for a future\n"
        "release and currently leaves the call unevaluated.");
    symtab_set_docstring("LUDecomposition",
        "LUDecomposition[m]\n"
        "\tgives the LU decomposition of a square matrix m as a list\n"
        "\t{lu, p, c}.  The first element lu is the combined Doolittle\n"
        "\tfactor matrix: its strictly-lower triangle is L (with an\n"
        "\timplicit unit diagonal) and its upper triangle is U.  The\n"
        "\tsecond element p is a 1-indexed row-permutation vector such\n"
        "\tthat m[[p]] == l . u where l = LowerTriangularize[lu, -1] +\n"
        "\tIdentityMatrix[n] and u = UpperTriangularize[lu].  The third\n"
        "\telement c is an L-infinity condition-number estimate for\n"
        "\tapproximate numerical matrices, or 0 for exact / symbolic m.\n"
        "\n"
        "LUDecomposition works on every input family supported by the\n"
        "rest of the linear-algebra builtins:\n"
        "\t- exact integer / rational matrices (output stays exact)\n"
        "\t- complex matrices\n"
        "\t- machine-precision Real matrices (LAPACK dgetrf / zgetrf\n"
        "\t  with dgecon / zgecon for the condition estimate)\n"
        "\t- arbitrary-precision MPFR matrices (Householder-free\n"
        "\t  Doolittle at the input precision; condition estimate via\n"
        "\t  the explicit inverse)\n"
        "\t- free-symbolic matrices (output in closed symbolic form)\n"
        "\n"
        "The algorithm is Doolittle's elimination with partial row\n"
        "pivoting.  Numerical inputs use largest-|pivot| selection;\n"
        "symbolic / exact inputs advance to the next non-zero pivot\n"
        "only when the natural choice is provably zero.\n"
        "\n"
        "A singular m emits LUDecomposition::sing and the factorisation\n"
        "completes with a zero on U's diagonal at the singular step.\n"
        "\n"
        "A non-square or empty matrix emits LUDecomposition::matsq and\n"
        "the call is left unevaluated.");
    symtab_set_docstring("JordanDecomposition",
        "JordanDecomposition[m]\n"
        "\tgives the Jordan decomposition of a square matrix m as a list\n"
        "\t{s, j}, where j is the Jordan canonical form of m and s is the\n"
        "\tsimilarity matrix, so that m == s . j . Inverse[s].  j is\n"
        "\tblock-diagonal in Jordan blocks (an eigenvalue on the diagonal\n"
        "\tand 1's on the superdiagonal); the columns of s are the\n"
        "\tgeneralized eigenvectors grouped into Jordan chains that match\n"
        "\tj's blocks.  A 1 on j's superdiagonal marks a deficient\n"
        "\teigenspace.\n"
        "\n"
        "JordanDecomposition works on every input family supported by the\n"
        "rest of the linear-algebra builtins:\n"
        "\t- exact integer / rational matrices (output stays exact)\n"
        "\t- free-symbolic matrices with closed-form eigenvalues\n"
        "\t- complex matrices\n"
        "\t- machine-precision Real matrices (numeric eigensolver; the\n"
        "\t  generic distinct-spectrum case is diagonalizable, so j is\n"
        "\t  diagonal)\n"
        "\t- arbitrary-precision MPFR matrices (output at the input\n"
        "\t  precision)\n"
        "\n"
        "For exact / symbolic input the eigenvalues come from the\n"
        "characteristic polynomial and the block structure from the\n"
        "nullity sequence of (m - lambda I)^k.  For inexact input a\n"
        "diagonalizable matrix takes the numeric eigenvector path; a\n"
        "numerically defective matrix is rationalised, decomposed exactly,\n"
        "and numericalised back.  An exact matrix with an irrational,\n"
        "defective eigenvalue whose generalized eigenspace cannot be\n"
        "spanned exactly is left unevaluated rather than returned wrong.\n"
        "\n"
        "A non-square or empty matrix emits JordanDecomposition::matsq and\n"
        "the call is left unevaluated.");
    symtab_set_docstring("SchurDecomposition",
        "SchurDecomposition[m]\n"
        "\tgives the Schur decomposition of a numerical square matrix m as\n"
        "\ta list {q, t}, where q is orthonormal (unitary) and t is block\n"
        "\tupper-triangular (the Schur form), so that\n"
        "\tm == q . t . ConjugateTranspose[q].\n"
        "SchurDecomposition[{m, a}]\n"
        "\tgives the generalized (QZ) Schur decomposition as {q, s, p, t}\n"
        "\twith q, p orthonormal and s, t upper-triangular, so that\n"
        "\tm == q . s . ConjugateTranspose[p] and\n"
        "\ta == q . t . ConjugateTranspose[p].\n"
        "\n"
        "Options:\n"
        "\tPivoting -> True also returns a scaling/permutation matrix d\n"
        "\t  with m . d == d . q . t . ConjugateTranspose[q].\n"
        "\tRealBlockDiagonalForm -> True (default) keeps t real with 2x2\n"
        "\t  blocks for complex-conjugate eigenvalue pairs; -> False makes\n"
        "\t  t complex upper-triangular.\n"
        "\tTargetStructure -> \"Dense\" (default) | \"Structured\"; both\n"
        "\t  return dense matrices.\n"
        "\n"
        "SchurDecomposition is numerical: machine-precision Real/complex\n"
        "matrices (and NDArray / packed arrays) use LAPACK, and an\n"
        "arbitrary-precision real matrix uses the in-house MPFR Hessenberg +\n"
        "Francis QR at the input precision.  Arbitrary precision is native\n"
        "for the standard form, real or complex, without Pivoting; the\n"
        "generalized and Pivoting cases are computed at machine precision\n"
        "even for a high-precision input.  An exact matrix gives ::schurf;\n"
        "a non-numeric (symbolic) matrix, for which there is no closed-form\n"
        "Schur decomposition, or one with an Infinity entry gives ::schurn;\n"
        "each is left unevaluated, as is a non-square argument.");
    symtab_set_docstring("CholeskyDecomposition",
        "CholeskyDecomposition[m]\n"
        "\tgives the Cholesky decomposition of a Hermitian (or real\n"
        "\tsymmetric) positive-definite matrix m: the upper-triangular c\n"
        "\twith ConjugateTranspose[c] . c == m.\n"
        "\n"
        "Exact and symbolic m give an exact answer built with Sqrt and\n"
        "Conjugate; machine numbers (List, packed array or NDArray) use\n"
        "LAPACK potrf; arbitrary-precision numbers keep their precision.\n"
        "Messages: ::matsq (not a non-empty square matrix), ::herm (not\n"
        "Hermitian or real symmetric), ::npdef (exact, not positive\n"
        "definite), ::posdef (inexact, not sufficiently positive definite).\n"
        "Option: TargetStructure (any value gives a dense List).");
    symtab_set_docstring("HessenbergDecomposition",
        "HessenbergDecomposition[m]\n"
        "\tgives the Hessenberg decomposition of a numerical square matrix\n"
        "\tm as {p, h}: p unitary, h upper Hessenberg, and\n"
        "\tm == p . h . ConjugateTranspose[p].\n"
        "\n"
        "Options: Pivoting -> True also returns the balancing matrix d\n"
        "(m . d == d . p . h . ConjugateTranspose[p]); TargetStructure.\n"
        "Machine numbers use LAPACK gehrd + orghr; arbitrary-precision\n"
        "numbers a Householder reduction at the input precision, with the\n"
        "same reflector convention.  Exact input gives ::schurf, symbolic\n"
        "input ::schurn, a non-square argument ::matsq.");
    symtab_set_docstring("Eigensystem",
        "Eigensystem[m]\n"
        "\tgives {Eigenvalues[m], Eigenvectors[m]}: the eigenvalues and the\n"
        "\tmatching eigenvectors, sorted by decreasing absolute value.\n"
        "Eigensystem[m, k]\n"
        "\tthe first k (k < 0: the last |k|); also UpTo[k].\n"
        "Eigensystem[{m, a}]\n"
        "\tthe generalized eigensystem of m with respect to a.\n"
        "\n"
        "Same options as Eigenvectors (Method, Cubics, Quartics, ZeroTest;\n"
        "ZeroTest -> f groups approximate eigenvalues equal under f, see\n"
        "?Eigenvectors; the eigenvalues are unchanged).  Both\n"
        "parts come from ONE decomposition (numerical kernels run once with\n"
        "values and vectors; the symbolic path returns the eigenvalues it\n"
        "found the eigenvectors for), paired and ordered exactly as\n"
        "Eigenvalues and Eigenvectors.  Messages: ::matsq, ::seqs, ::take.");
    symtab_set_docstring("Minors",
        "Minors[m]\n"
        "\tgives the minors of order n - 1 of m, n = min(rows, cols).\n"
        "Minors[m, k]\n"
        "\tgives the k x k minors: entry (r, c) is the determinant of the\n"
        "\trows of the r-th and the columns of the c-th k-subset, subsets in\n"
        "\tlexicographic order.  k = 0 gives {{1}}; k < 0 or k > n gives {}.\n"
        "Minors[m, k, f]\n"
        "\tapplies f instead of Det to each k x k submatrix.\n"
        "\n"
        "Machine matrices use one LU determinant per submatrix (packed\n"
        "result); exact, symbolic and arbitrary-precision matrices use Det.");
    symtab_set_docstring("Adjugate",
        "Adjugate[m]\n"
        "\tgives the adjugate (classical adjoint) of the square matrix m,\n"
        "\tthe transposed cofactor matrix, with Adjugate[m] . m == Det[m] I.\n"
        "\n"
        "Defined for a singular m.  A well-conditioned machine matrix uses\n"
        "Det[m] Inverse[m] from one LU factorisation; a near-singular one\n"
        "the SVD form det(U) det(V^H) V adj(S) U^H (stable through\n"
        "singularity); a\n"
        "nonsingular exact rational m of order >= 4 uses Det[m] Inverse[m]\n"
        "(FLINT); otherwise cofactors through Det, at the input precision.\n"
        "A non-square argument gives Adjugate::matsq.");
    symtab_set_docstring("Orthogonalize",
        "Orthogonalize[{v1, v2, ...}]\n"
        "\tgives an orthonormal basis found by Gram-Schmidt\n"
        "\torthogonalisation of the vi under u . Conjugate[v]; a vector\n"
        "\tdependent on the earlier ones becomes a zero vector.\n"
        "Orthogonalize[{e1, e2, ...}, f]\n"
        "\tuses the inner product f[u, v] (the ei need not be vectors).\n"
        "\n"
        "Options: Method -> Automatic | \"GramSchmidt\" |\n"
        "\"ModifiedGramSchmidt\" | \"Householder\" | \"Reorthogonalization\"\n"
        "(the method shapes a machine-number computation; exact, symbolic and\n"
        "arbitrary-precision input give the classical exact form);\n"
        "Tolerance -> t makes a residual shorter than t times its vector a\n"
        "zero vector.  Messages: ::orbop, ::ornhip, ::ornhsl, ::ornfa,\n"
        "::ornt, ::orwdt.");
    symtab_set_docstring("SingularValueList",
        "SingularValueList[m]\n"
        "\tgives the nonzero singular values of the matrix m, in\n"
        "\tdecreasing order.\n"
        "SingularValueList[m, k]\n"
        "\tgives the k largest singular values (k < 0: the |k| smallest),\n"
        "\tzeros included; also {k}, {i, j}, {i, j, s} and UpTo[k].\n"
        "SingularValueList[{m, a}]\n"
        "\tgives the generalized singular values of m with respect to a\n"
        "\t(machine-precision matrices only).\n"
        "\n"
        "Options: Tolerance (a value s is dropped when s < tol * s_max;\n"
        "Automatic: 100 $MachineEpsilon for machine numbers, as MatrixRank,\n"
        "exact zeros for exact input), Method (Automatic | \"Arnoldi\"),\n"
        "Cubics, Quartics (for exact input).  Machine numbers use LAPACK\n"
        "gesdd without vectors; arbitrary precision Householder\n"
        "bidiagonalisation and bidiagonal QR (complex: one-sided Jacobi) at\n"
        "the input precision; exact and symbolic input the Sqrt of the\n"
        "eigenvalues of the smaller Gram matrix.  An all-zero matrix keeps\n"
        "its zeros.  Messages: ::matrix, ::take, ::seqs, ::tol, ::emeth,\n"
        "::gfargs.");
    symtab_set_docstring("SingularValueDecomposition",
        "SingularValueDecomposition[m]\n"
        "\tgives the singular value decomposition of a matrix m as a\n"
        "\tlist {u, sigma, v}, where sigma is a diagonal matrix and\n"
        "\tm == u . sigma . ConjugateTranspose[v].  u and v have\n"
        "\torthonormal columns.\n"
        "\n"
        "SingularValueDecomposition[m, k]\n"
        "\tgives the SVD associated with the k largest singular values\n"
        "\t(or |k| smallest when k is negative).\n"
        "SingularValueDecomposition[m, UpTo[k]]\n"
        "\tgives the SVD for as many of the k largest singular values\n"
        "\tas are available (up to MatrixRank[m]).\n"
        "\n"
        "SingularValueDecomposition[{m, a}]\n"
        "\tgives the generalized singular value decomposition of m\n"
        "\twith respect to a as {{u, ua}, {sigma, sigma_a}, v} such\n"
        "\tthat m == u . sigma . ConjugateTranspose[v] and\n"
        "\ta == ua . sigma_a . ConjugateTranspose[v].  Uses LAPACK\n"
        "\tdggsvd3 / zggsvd3 for real / complex machine-precision\n"
        "\tinputs; exact-numeric input is numericalised to 53 bits and\n"
        "\trouted through the same path.  High-precision MPFR input is\n"
        "\tcurrently downgraded to machine precision and emits the\n"
        "\t::gmpdwn warning.  Free-symbolic input emits ::nogsymb and\n"
        "\tleaves the call unevaluated.\n"
        "\n"
        "SingularValueDecomposition works on every input family supported\n"
        "by the rest of the linear-algebra builtins:\n"
        "\t- exact integer / rational matrices (output stays exact;\n"
        "\t  singular values are Sqrt[...] forms when irrational)\n"
        "\t- complex matrices (u and v are unitary in the Hermitian\n"
        "\t  inner product)\n"
        "\t- machine-precision Real matrices (LAPACK dgesdd / zgesdd,\n"
        "\t  or dggsvd3 / zggsvd3 for the generalized form)\n"
        "\t- arbitrary-precision MPFR matrices (one-sided Jacobi SVD\n"
        "\t  at the input precision, real and complex)\n"
        "\t- free-symbolic matrices (eigendecomposition of m^H . m;\n"
        "\t  the call is left unevaluated when no closed form exists)\n"
        "\n"
        "Options:\n"
        "\tTolerance -> t       :  zero out singular values below t\n"
        "\tTargetStructure ->\n"
        "\t  \"Dense\"            :  u, sigma, v all dense (default)\n"
        "\t  \"Structured\"       :  sigma returned as DiagonalMatrix[{..}]\n"
        "\n"
        "A non-rank-2 or empty matrix emits\n"
        "SingularValueDecomposition::matrix and the call is left\n"
        "unevaluated.  Generalized SVD with mismatched column counts\n"
        "emits ::matdims.  An out-of-range k or UpTo[k] emits ::sval.\n"
        "Unknown option keys / values emit ::opts and leave the call\n"
        "unevaluated.");
    symtab_set_docstring("LowerTriangularMatrixQ",
        "LowerTriangularMatrixQ[m]\n"
        "\tgives True if m is lower triangular (every entry above the main\n"
        "\tdiagonal is zero), and False otherwise.\n"
        "LowerTriangularMatrixQ[m, k]\n"
        "\tgives True if every entry above the k-th diagonal is zero.\n"
        "Option Tolerance -> t counts an entry e as zero when Abs[e] <= t.");
    symtab_set_docstring("Projection",
        "Projection[u, v]\n"
        "\tgives the projection of the vector u onto v,\n"
        "\t(u . Conjugate[v]) / (v . Conjugate[v]) v.\n"
        "Projection[u, v, f]\n"
        "\tuses the inner product f: f[u, v] / f[v, v] v.\n"
        "\n"
        "A zero v gives the zero vector; vectors of different lengths give\n"
        "Projection::prnv. Exact, symbolic, machine and arbitrary-precision\n"
        "entries are kept as such; a SparseArray v gives a SparseArray.");
    symtab_set_docstring("TensorProduct",
        "TensorProduct[t1, t2, ...]\n"
        "\tgives the tensor product of the arrays t1, t2, ..., an array of\n"
        "\trank r1 + r2 + ... (the outer product of all the elements).\n"
        "\n"
        "A number multiplies; a symbol stays a formal factor; a SparseArray\n"
        "factor gives a SparseArray. Flat and OneIdentity:\n"
        "TensorProduct[t] is t and TensorProduct[] is 1.");
    symtab_set_docstring("LinearSolveFunction",
        "LinearSolveFunction[dims, data]\n"
        "\trepresents a function, made by LinearSolve[m], that solves\n"
        "\tm . x == b for x.\n"
        "f[b]  f[B]  f[b, \"T\" | \"C\" | \"J\" | \"N\"]\n"
        "\tsolve for a vector or matrix b, or the transposed, conjugate-\n"
        "\ttransposed or conjugated system.\n"
        "f[\"Properties\"], f[\"MatrixDimensions\"], f[\"ConditionNumber\"]\n"
        "\tdescribe the factorisation.\n"
        "\n"
        "A machine matrix (dense or SparseArray) is factored once and the\n"
        "factor reused; exact, arbitrary-precision, singular and\n"
        "rectangular matrices solve afresh on each application.");
    symtab_set_docstring("LinearSolve",
        "LinearSolve[m, b]\n"
        "\tfinds an x that solves the matrix equation m . x == b.\n"
        "LinearSolve[m]\n"
        "\tgives a LinearSolveFunction that solves m . x == b for any b,\n"
        "\treusing one factorisation of m.\n"
        "LinearSolve[m, b, Method -> \"<name>\"]\n"
        "\truns a specific elimination algorithm, or one of the machine\n"
        "\tmethods \"Multifrontal\" (sparse LU), \"Cholesky\" or \"Krylov\"\n"
        "\t({\"Krylov\", Method -> \"ConjugateGradient\" | \"BiCGSTAB\" |\n"
        "\t\"GMRES\", \"Preconditioner\" -> \"ILU0\" | \"ILUT\" | \"ILUTP\" |\n"
        "\tNone | f, \"MaxIterations\" -> k, Tolerance -> t}).\n"
        "\n"
        "m may be a SparseArray: a machine one is solved by a sparse\n"
        "direct factorisation (UMFPACK / CHOLMOD when linked) without\n"
        "being densified; a singular one gives LinearSolve::sing and a\n"
        "rectangular one LinearSolve::sqmat, as in the reference.\n"
        "\n"
        "LinearSolve works on both numerical and symbolic matrices.\n"
        "The matrix m may be square or rectangular.\n"
        "The argument b may be a vector or a matrix; when b is a matrix\n"
        "(one column per RHS) LinearSolve returns a matrix of solutions.\n"
        "Higher-rank tensor inputs are also supported: when m has\n"
        "dimensions {d1, ..., d(N-1), n}, b may have dimensions\n"
        "{d1, ..., d(N-1), e1, ..., ep} and the result has dimensions\n"
        "{n, e1, ..., ep}.\n"
        "\n"
        "For under-determined systems LinearSolve returns a particular\n"
        "solution in which the free (non-pivot) variables are taken to be\n"
        "0; Solve returns the general solution.  When the equation has no\n"
        "solution LinearSolve emits LinearSolve::nosol and returns\n"
        "unevaluated.\n"
        "\n"
        "Accepted method names:\n"
        "  \"Automatic\"                 — alias for \"DivisionFreeRowReduction\" (default)\n"
        "  \"DivisionFreeRowReduction\"  — Bareiss-like fraction-free Gauss-Jordan on [m | b]\n"
        "  \"OneStepRowReduction\"       — classical Gauss-Jordan with division per pivot\n"
        "  \"CofactorExpansion\"         — Cramer's rule via Laplace cofactor expansion\n"
        "                                 (square non-singular m only; LinearSolve::cofnsq\n"
        "                                 / ::cofsng on shape / singularity errors)\n"
        "\n"
        "Default implementation: fraction-free Gauss-Jordan elimination on\n"
        "the augmented matrix [m | b] (the Bareiss-like algorithm shared\n"
        "with RowReduce and Inverse), so exact integer / rational /\n"
        "symbolic inputs flow through without any spurious denominator\n"
        "blow-up.");
    symtab_set_docstring("LeastSquares",
        "LeastSquares[m, b]\n"
        "\tfinds an x that solves the linear least-squares problem\n"
        "\tfor the matrix equation m . x == b, i.e. an x minimising\n"
        "\tNorm[m . x - b].\n"
        "LeastSquares[m, b, Method -> \"<name>\"]\n"
        "\tselects an explicit solver.\n"
        "LeastSquares[m, b, Tolerance -> t]\n"
        "\tspecifies the singular-value truncation tolerance forwarded\n"
        "\tto the underlying PseudoInverse call (Tolerance -> Automatic\n"
        "\tby default).  Method and Tolerance options may appear in any\n"
        "\torder.\n"
        "\n"
        "LeastSquares works on every input family supported by\n"
        "PseudoInverse: exact (Integer / Rational), symbolic, inexact\n"
        "(Real / MPFR), and complex.  The matrix m may be square or\n"
        "rectangular and of any rank.  When m is rank-deficient the\n"
        "result is the minimum-norm minimiser -- the Moore-Penrose\n"
        "pseudoinverse solution PseudoInverse[m] . b.\n"
        "\n"
        "The right-hand side b may be a vector or a matrix.  When b is\n"
        "a matrix (one column per RHS), LeastSquares returns a matrix\n"
        "of solutions, the j-th column of which is the least-squares\n"
        "solution for the j-th column of b -- minimising\n"
        "Norm[m . x - b, \"Frobenius\"] over the multi-RHS system.\n"
        "\n"
        "Accepted Method names:\n"
        "  \"Automatic\"           — alias for \"Direct\" (default)\n"
        "  \"Direct\"              — PseudoInverse[m] . b; works for all\n"
        "                          input families (dense or sparse,\n"
        "                          exact or numeric, real or complex)\n"
        "  \"IterativeRefinement\" — residual-correction loop on Direct,\n"
        "                          x <- x + PseudoInverse[m] . (b - m.x),\n"
        "                          terminated when ||dx||^2 <= Tolerance^2\n"
        "                          or at a 50-iteration cap.  Exact inputs\n"
        "                          converge in one pass; inexact inputs\n"
        "                          drive round-off down to Tolerance.\n"
        "  \"Krylov\"              — Conjugate-Gradient-on-Least-Squares\n"
        "                          (Hestenes-Stiefel CG on the normal\n"
        "                          equations) with x_0 = 0.  Converges\n"
        "                          to the minimum-norm LS solution for\n"
        "                          rank-deficient m, capped at 2 cols(m)\n"
        "                          + 10 iterations.  Free symbols fall\n"
        "                          back to Direct.\n"
        "  \"LSQR\"                — Paige-Saunders LSQR: Lanczos\n"
        "                          bidiagonalisation with Givens rotations.\n"
        "                          Free symbols fall back to Direct; exact\n"
        "                          rationals and complex inputs fall back\n"
        "                          to Krylov / CGLS (equivalent without\n"
        "                          square-root growth); pure-real inputs\n"
        "                          with at least one Real entry run the\n"
        "                          double-precision algorithm.\n"
        "\n"
        "An unknown Method or Tolerance value leaves the call\n"
        "unevaluated.  When m . x == b has an exact solution,\n"
        "LeastSquares[m, b] coincides with LinearSolve[m, b].");
    symtab_set_docstring("Eigenvectors",
        "Eigenvectors[m]\n"
        "\tgives a list of the eigenvectors of the square matrix m.\n"
        "Eigenvectors[{m, a}]\n"
        "\tgives the generalized eigenvectors of m with respect to a.\n"
        "Eigenvectors[m, k]\n"
        "\tgives the first k eigenvectors.\n"
        "Eigenvectors[m, UpTo[k]]\n"
        "\tgives k eigenvectors, or as many as are available.\n"
        "\n"
        "For an n x n matrix Eigenvectors always returns a list of length n.\n"
        "If a matrix is defective for some eigenvalue, the corresponding\n"
        "shortfall is padded with zero vectors. For approximate numerical\n"
        "matrices the eigenvectors are normalised to unit Norm; for exact\n"
        "or symbolic matrices the eigenvectors are not normalised.\n"
        "For machine-number matrices a vector is replaced by a zero vector\n"
        "only when its eigenvalue is identical to an earlier one and the\n"
        "vectors are dependent; eigenvalues that differ keep both vectors.\n"
        "\n"
        "Options:\n"
        "    Cubics    -> False      (radicals for a general cubic; True forces them)\n"
        "    Quartics  -> False      (radicals for a general quartic; True forces them)\n"
        "    Method    -> Automatic  (numeric-matrix method dispatch)\n"
        "    ZeroTest  -> Automatic  (f: approximate eigenvalues l1, l2 are equal\n"
        "                             when f[l1 - l2] is True; the vectors of such\n"
        "                             a group are NullSpace[m - l IdentityMatrix[n],\n"
        "                             ZeroTest -> f], unnormalised, zero-padded)\n"
        "  With Cubics/Quartics -> False (the default) a general irreducible cubic\n"
        "  or quartic characteristic polynomial is returned as held Root[] objects.\n"
        "  Special always-solvable families -- binomials, quadratic-in-x^m, and\n"
        "  biquadratic-after-depression quartics -- are always returned in radical\n"
        "  form regardless of these options.\n"
        "\n"
        "Method values for approximate-numeric matrices mirror Eigenvalues:\n"
        "Automatic, \"Direct\", \"Arnoldi\", \"Banded\", and \"FEAST\".  Each\n"
        "method returns the eigenvectors associated with the eigenvalues\n"
        "it would compute.  See ?Eigenvalues for the per-method semantics\n"
        "and sub-option grammar.  Non-numeric matrices ignore Method and\n"
        "use the symbolic null-space pipeline.\n"
        "\n"
        "Implementation status: \"Direct\" yields orthonormal eigenvectors\n"
        "for real symmetric matrices at machine precision (Householder +\n"
        "symmetric QR with accumulated rotations), unit-norm eigenvectors\n"
        "for real non-symmetric matrices via Hessenberg + Francis double-\n"
        "shift QR with accumulated Q followed by Schur-form back-\n"
        "substitution (complex eigenvalues yield complex eigenvectors\n"
        "emitted as Complex[re, im] entries), unitary orthonormal complex\n"
        "eigenvectors for complex Hermitian matrices via complex\n"
        "Householder tridiagonalisation + diagonal-phase correction +\n"
        "symmetric QR with composed complex Q, and unit-norm complex\n"
        "eigenvectors for complex non-Hermitian matrices via real block\n"
        "embedding into a 2n x 2n general matrix followed by grouped\n"
        "complex Gram-Schmidt extraction.  Automatic routes here.\n"
        "Arbitrary-precision (MPFR) inputs run a parallel \"Direct\" kernel\n"
        "at the input's combined precision: real symmetric (step 2d-A),\n"
        "real non-symmetric (step 2d-B), complex Hermitian (step 2d-C),\n"
        "and complex non-Hermitian (step 2d-D) MPFR all yield eigenvectors\n"
        "carrying full input precision -- orthonormal for the Hermitian /\n"
        "symmetric paths, unit 2-norm for the general paths.\n"
        "\"Arnoldi\" (Phase 3, machine + MPFR) returns Ritz vectors\n"
        "V_m y_i where V_m is the orthonormal Arnoldi basis and y_i\n"
        "diagonalises the small m x m Hessenberg H_m.  Ritz vectors are\n"
        "unit 2-norm; for ill-conditioned matrices or m close to the\n"
        "spectral diameter they may need refinement (single inverse\n"
        "iteration is sufficient in practice).  MPFR Arnoldi carries\n"
        "input precision through to all output components.\n"
        "\"Banded\" (Phase 4, machine + MPFR) returns orthonormal real\n"
        "eigenvectors for real symmetric banded inputs and unitary\n"
        "complex eigenvectors for complex Hermitian banded inputs.  The\n"
        "band-Givens reduction accumulates an orthogonal (resp. unitary)\n"
        "Q during the chase; the final Z from the symmetric tridiag QR\n"
        "is composed against Q exactly as in the Direct Hermitian path.\n"
        "Banded refuses (falls back to Direct) on non-Hermitian or fully\n"
        "dense matrices.\n"
        "\"FEAST\" (Phase 5, machine + MPFR) returns the eigenvectors\n"
        "whose eigenvalues lie in the user-supplied real Interval ->\n"
        "{a, b} -- orthonormal for real symmetric input, unitary for\n"
        "complex Hermitian input.  Sub-option grammar mirrors Eigen-\n"
        "values: Method -> {\"FEAST\", \"Interval\" -> {a, b},\n"
        "\"ContourPoints\" -> Ne, \"SubspaceSize\" -> m0,\n"
        "\"MaxIterations\" -> k, \"Tolerance\" -> t}.  Same fail-soft\n"
        "cascade as Eigenvalues -- non-Hermitian, missing / degenerate\n"
        "Interval, generalised problem, Cholesky / LU failure, or\n"
        "non-convergence all fall back to Direct with a one-shot\n"
        "stderr warning.");
    symtab_set_docstring("FullForm",
        "FullForm[expr]\n"
        "\tprints expr as its raw internal tree (heads written before arguments\n"
        "\tin functional form, no operator or infix sugar).\n"
        "FullForm is a wrapper recognised by Print/Out; when an input evaluates\n"
        "to FullForm[expr] the wrapper is consumed by the printer and does not\n"
        "appear in the output.");
    symtab_set_docstring("Head",
        "Head[expr]\n"
        "\tgives the head of expr.\n"
        "Head[expr, h]\n"
        "\twraps the result with h, i.e. returns h[Head[expr]].\n"
        "\n"
        "For atoms, Head returns Integer, Real, Rational, Complex, Symbol, or\n"
        "String (an integer of any size is an Integer); for a compound expression\n"
        "f[...], Head returns f.");
    symtab_set_docstring("Depth",
        "Depth[expr]\n"
        "\tgives the maximum number of indices needed to specify any part of expr,\n"
        "\tplus 1.\n"
        "Depth[expr, Heads -> True]\n"
        "\tcounts the heads of expressions as parts too.");
    symtab_set_docstring("Length",
        "Length[expr]\n"
        "\tgives the number of top-level elements in expr (the arity of its\n"
        "\thead).  Length of any atom is 0.");
    symtab_set_docstring("Dimensions",
        "Dimensions[expr]\n"
        "\tgives a list of the dimensions of expr.\n"
        "Dimensions[expr, n]\n"
        "\tgives the dimensions of expr down to at most level n.\n"
        "\n"
        "expr is treated as a full array only at levels where every sub-piece\n"
        "shares the same head and length; the walk halts at the first ragged\n"
        "level. Dimensions always returns a List, including the empty List {}\n"
        "for atomic expressions.");
    symtab_set_docstring("Fourier",
        "Fourier[list]\n"
        "\tgives the discrete Fourier transform of a list of complex numbers.\n"
        "Fourier[list, {p1, p2, ...}]\n"
        "\treturns the specified positions of the discrete Fourier transform.\n"
        "\n"
        "The transform of a length-n list u is v[s] = 1/n^((1-a)/2) Sum_r u[r]\n"
        "Exp[2 Pi I b (r-1)(s-1)/n], with {a,b} set by the FourierParameters\n"
        "option (default {0,1}; {-1,1} data analysis, {1,-1} signal processing).\n"
        "Exact input is first numericalised with N; the list may be a nested\n"
        "rectangular array for a multidimensional transform. Symbolic input\n"
        "yields the exact transform in terms of roots of unity.");
    symtab_set_docstring("InverseFourier",
        "InverseFourier[list]\n"
        "\tgives the inverse discrete Fourier transform of a list of complex numbers.\n"
        "InverseFourier[list, {p1, p2, ...}]\n"
        "\treturns the specified positions of the inverse discrete Fourier transform.\n"
        "\n"
        "The inverse transform of a length-n list v is u[r] = 1/n^((1+a)/2)\n"
        "Sum_s v[s] Exp[-2 Pi I b (r-1)(s-1)/n], with {a,b} set by the\n"
        "FourierParameters option (default {0,1}). InverseFourier inverts Fourier.");
    symtab_set_docstring("ListConvolve",
        "ListConvolve[ker, list]\n"
        "\tforms the convolution Sum_r ker[r] list[s-r] of ker with list.\n"
        "ListConvolve[ker, list, k]\n"
        "\taligns element k of ker with each element of list (cyclic).\n"
        "ListConvolve[ker, list, {kL, kR}]\n"
        "\tsets the overhang: {-1,1} none (default), {1,1}/{-1,-1} maximal at one\n"
        "\tend, {1,-1} maximal at both.\n"
        "ListConvolve[ker, list, klist, padding]\n"
        "\tpads list at each end with p, cyclic repetitions of {p1,p2,...}, the\n"
        "\tlist itself (default), or {} for no padding.\n"
        "ListConvolve[ker, list, klist, padding, g, h]\n"
        "\tuses g in place of Times and h in place of Plus.\n"
        "ListConvolve[ker, list, klist, padding, g, h, lev]\n"
        "\tworks at level lev. ker and list may be multidimensional. Large numeric\n"
        "\tinput uses an FFT; exact and symbolic input is computed directly.");
    symtab_set_docstring("ListCorrelate",
        "ListCorrelate[ker, list]\n"
        "\tforms the correlation Sum_r ker[r] list[s+r] of ker with list.\n"
        "ListCorrelate[ker, list, k]\n"
        "\taligns element k of ker with each element of list (cyclic).\n"
        "ListCorrelate[ker, list, {kL, kR}]\n"
        "\tsets the overhang: {1,-1} none (default), {1,1}/{-1,-1} maximal at one\n"
        "\tend, {-1,1} maximal at both (negated relative to ListConvolve).\n"
        "ListCorrelate[ker, list, klist, padding]\n"
        "\tpads list as in ListConvolve.\n"
        "ListCorrelate[ker, list, klist, padding, g, h]\n"
        "\tuses g in place of Times and h in place of Plus.\n"
        "ListCorrelate[ker, list, klist, padding, g, h, lev]\n"
        "\tworks at level lev. Equivalent to ListConvolve[Reverse[ker], list].");
    symtab_set_docstring("FourierParameters",
        "FourierParameters is an option for Fourier and InverseFourier that\n"
        "specifies the {a, b} convention for the transform. The default {0, 1}\n"
        "uses the symmetric 1/Sqrt[n] normalisation; {-1, 1} and {1, -1} give the\n"
        "data-analysis and signal-processing conventions.");
    symtab_set_docstring("FourierDCT",
        "FourierDCT[list]\n"
        "\tgives the Fourier discrete cosine transform (type II) of list.\n"
        "FourierDCT[list, m]\n"
        "\tgives the type-m transform, m one of 1..4 or \"I\"..\"IV\".\n"
        "\n"
        "The four real orthonormal types are self/pair-inverse: I and IV invert\n"
        "themselves; II and III invert each other. Exact input is numericalised\n"
        "with N first; list may be a rectangular nested array (transformed per\n"
        "axis). Machine and arbitrary-precision (MPFR) input are both supported.");
    symtab_set_docstring("FourierDST",
        "FourierDST[list]\n"
        "\tgives the Fourier discrete sine transform (type II) of list.\n"
        "FourierDST[list, m]\n"
        "\tgives the type-m transform, m one of 1..4 or \"I\"..\"IV\".\n"
        "\n"
        "The four real orthonormal types are self/pair-inverse: I and IV invert\n"
        "themselves; II and III invert each other. Exact input is numericalised\n"
        "with N first; list may be a rectangular nested array (transformed per\n"
        "axis). Machine and arbitrary-precision (MPFR) input are both supported.");
    symtab_set_docstring("First", "First[expr]\n\tgives the first element of expr.\n"
        "First[expr, def]\n\tgives the first element if there is one, and def otherwise.");
    symtab_set_docstring("Last", "Last[expr] gives the last element of expr.");
    symtab_set_docstring("Most", "Most[expr] gives all but the last element of expr. On a LinkedList it gives a new LinkedList (Most::nomost when empty).");
    symtab_set_docstring("Rest", "Rest[expr] gives all but the first element of expr. On a LinkedList it gives a new LinkedList (Rest::norest when empty).");
    symtab_set_docstring("Append", "Append[expr, elem] adds elem to the end of expr. On a LinkedList it gives a new LinkedList; AppendTo changes one in place.");
    symtab_set_docstring("AppendTo",
        "AppendTo[x, elem]\n"
        "\tappends elem to the value of x and resets x to the result (x = Append[x, elem]).\n\n"
        "On a LinkedList the list itself grows in place in O(1) and is returned; every "
        "variable holding it sees the change. A machine-number List result is packed. "
        "AppendTo::llcyc refuses an element that would make a LinkedList contain itself.");
    symtab_set_docstring("PrependTo",
        "PrependTo[x, elem]\n"
        "\tprepends elem to the value of x and resets x to the result (x = Prepend[x, elem]).\n\n"
        "On a LinkedList the list itself grows at the front in place in O(1) and is returned. "
        "PrependTo::llcyc refuses an element that would make a LinkedList contain itself.");
    symtab_set_docstring("Prepend", "Prepend[expr, elem] adds elem to the beginning of expr. On a LinkedList it gives a new LinkedList; PrependTo changes one in place.");
    symtab_set_docstring("Insert",
        "Insert[expr, elem, n]\n\tinserts elem at position n in expr (negative n counts from the end).\n"
        "Insert[expr, elem, {i, j, ...}]\n\tinserts at the position {i, j, ...} inside expr.\n"
        "Insert[expr, elem, {{i1, ...}, {i2, ...}, ...}]\n\tinserts at several positions, each naming a place in the original expr.\n"
        "On a LinkedList it gives a new LinkedList; a position outside the list gives Insert::ins.");
    symtab_set_docstring("Delete",
        "Delete[expr, n]\n\tdeletes the element at position n in expr (negative n counts from the end).\n"
        "Delete[expr, {i, j, ...}]\n\tdeletes the part at position {i, j, ...}.\n"
        "Delete[expr, {{i1, ...}, {i2, ...}, ...}]\n\tdeletes the parts at several positions.\n"
        "Delete[expr, 0] replaces the head by Sequence; Delete[expr, {}] deletes nothing. "
        "On a LinkedList it gives a new LinkedList; a position outside the list gives Delete::partw.");
    symtab_set_docstring("Reverse", "Reverse[expr] reverses the order of elements in expr. Reverse[expr, n] or Reverse[expr, {n1, n2, ...}] reverses at the given levels. On a LinkedList it gives a new LinkedList.");
    symtab_set_docstring("Rescale",
        "Rescale[x, {min, max}]\n"
        "\tgives x rescaled to run from 0 to 1 over the range min to max, "
        "equivalent to (x - min)/(max - min).\n"
        "Rescale[x, {min, max}, {ymin, ymax}]\n"
        "\tgives x rescaled to run from ymin to ymax over the range min to max.\n"
        "Rescale[list]\n"
        "\trescales each element of list to run from 0 to 1 over the range "
        "Min[list] to Max[list].\n"
        "Rescale threads over a list first argument and works with exact, "
        "real, complex, and symbolic quantities.");
    symtab_set_docstring("PadLeft",
        "PadLeft[list, n]\n"
        "\tmakes a list of length n by padding list with zeros on the left.\n"
        "PadLeft[list, n, x]\n"
        "\tpads by repeating the element x.\n"
        "PadLeft[list, n, {x1, x2, ...}]\n"
        "\tpads by cyclically repeating the elements xi.\n"
        "PadLeft[list, n, padding, m]\n"
        "\tleaves a margin of m elements of padding on the right.\n"
        "PadLeft[list, {n1, n2, ...}]\n"
        "\tmakes a nested list with length ni at level i.\n"
        "PadLeft[list]\n"
        "\tpads a ragged array list with zeros to make it full.\n"
        "A negative length pads on the right; a negative margin truncates "
        "trailing elements. The head of list need not be List.");
    symtab_set_docstring("PadRight",
        "PadRight[list, n]\n"
        "\tmakes a list of length n by padding list with zeros on the right.\n"
        "PadRight[list, n, x]\n"
        "\tpads by repeating the element x.\n"
        "PadRight[list, n, {x1, x2, ...}]\n"
        "\tpads by cyclically repeating the elements xi.\n"
        "PadRight[list, n, padding, m]\n"
        "\tleaves a margin of m elements of padding on the left.\n"
        "PadRight[list, {n1, n2, ...}]\n"
        "\tmakes a nested list with length ni at level i.\n"
        "PadRight[list]\n"
        "\tpads a ragged array list with zeros to make it full.\n"
        "A negative length pads on the left; a negative margin truncates "
        "leading elements. The head of list need not be List.");
    symtab_set_docstring("RotateLeft",
        "RotateLeft[expr, n]\n\tRotates the elements of expr n positions to the left.\n"
        "RotateLeft[expr]\n\tRotates one position to the left.\n"
        "RotateLeft[expr, {n1, n2, ...}]\n\tRotates successive levels of expr by n1, n2, ....");
    symtab_set_docstring("RotateRight",
        "RotateRight[expr, n]\n\tRotates the elements of expr n positions to the right.\n"
        "RotateRight[expr]\n\tRotates one position to the right.\n"
        "RotateRight[expr, {n1, n2, ...}]\n\tRotates successive levels of expr by n1, n2, ....");
    symtab_set_docstring("Transpose",
        "Transpose[list]\n"
        "\tTransposes the first two levels of list (swaps rows and columns of a matrix).\n"
        "Transpose[list, {n1, n2, ...}]\n"
        "\tGives the transpose of list so that level k in list is level nk in the result.\n"
        "\tThe spec must be a permutation of {1, ..., r} where r is the depth of list.\n"
        "\tA repeated index (e.g. {1, 1}) selects the corresponding diagonal.\n"
        "\tlist must be a rectangular array.");
    symtab_set_docstring("ConjugateTranspose",
        "ConjugateTranspose[m]\n"
        "\tGives the conjugate transpose of m, equivalent to Conjugate[Transpose[m]].\n"
        "ConjugateTranspose[m, spec]\n"
        "\tGives Conjugate[Transpose[m, spec]], permuting the levels of m according to\n"
        "\tthe spec list and then conjugating every entry.\n"
        "\tOn a 1-D vector, ConjugateTranspose[vec] conjugates the entries without\n"
        "\tchanging the shape of vec.");
    symtab_set_docstring("Flatten",
        "Flatten[list]\n"
        "\tflattens out nested lists, collapsing every level into a flat list\n"
        "\twith the same head as the top level.\n"
        "Flatten[list, n]\n"
        "\tflattens only the top n levels.\n"
        "Flatten[list, n, h]\n"
        "\tflattens only sublists whose head matches h, leaving other heads\n"
        "\tin place.");
    symtab_set_docstring("FlattenAt",
        "FlattenAt[list, n]\n"
        "\tflattens out the sublist at position n of list, splicing its elements\n"
        "\tinto list; a negative n counts from the end.\n"
        "FlattenAt[expr, {i, j, ...}]\n"
        "\tflattens out the part of expr at the position {i, j, ...}.\n"
        "FlattenAt[expr, {{i1, ...}, {i2, ...}, ...}]\n"
        "\tflattens out the parts of expr at several positions.\n"
        "\tThe head of the spliced part is removed; FlattenAt works on any head,\n"
        "\tnot just List.");
    symtab_set_docstring("ArrayFlatten",
        "ArrayFlatten[a]\n"
        "\tcreates a single flattened matrix from a matrix of matrices, forming a\n"
        "\tblock matrix. Blocks sharing a row must agree on their first dimension\n"
        "\tand blocks sharing a column on their second; elements shallower than a\n"
        "\tblock (e.g. 0) are treated as scalars and replicated to fill.\n"
        "ArrayFlatten[a, r]\n"
        "\tflattens out r pairs of levels of a rank-2r array, giving a rank-r array.");
    symtab_set_docstring("Partition",
        "Partition[list, n]\n"
        "\tpartitions list into non-overlapping sublists of length n; trailing\n"
        "\telements that do not fill a block are discarded.\n"
        "Partition[list, n, d]\n"
        "\tuses offset d between successive sublists; d = 1 gives a moving\n"
        "\twindow, d = n gives non-overlapping blocks.\n"
        "Partition[list, n, d, {kL, kR}]\n"
        "\tputs the first element of list at position kL of the first sublist and\n"
        "\tthe last element at or after position kR of the last, padding\n"
        "\tcyclically with list itself; k alone means {k, k}.\n"
        "Partition[list, n, d, {kL, kR}, x]\n"
        "\tpads with x; {x1, x2, ...} pads cyclically with the xi, {} not at all.");

    // List Operations
    symtab_set_docstring("Table", "Table[expr, n]\n\tgenerates a list of n copies of expr.\n"
        "Table[expr, {i, imax}]\n\tgenerates a list of the values of expr with i running from 1 to imax.\n"
        "Table[expr, {i, imin, imax}]\n\tstarts with i = imin.\n"
        "Table[expr, {i, imin, imax, di}]\n\tuses steps di.\n"
        "Table[expr, {i, {i1, i2, ...}}]\n\tuses the successive values i1, i2, ....\n"
        "Table[expr, iter1, iter2, ...]\n\tgives a nested list; iter1 is the outermost iterator.");
    symtab_set_docstring("Range", "Range[n]\n\tgenerates the list {1, 2, 3, ..., n}.\nRange[n, m]\n\tgenerates the list {n, n + 1, ..., m - 1, m}.\nRange[n, m, d]\n\tuses step d.");
    symtab_set_docstring("Array",
        "Array[f, n]\n"
        "\tgenerates a list {f[1], f[2], ..., f[n]}.\n"
        "Array[f, n, r]\n"
        "\tgenerates a list of length n starting from index r.\n"
        "Array[f, {n1, n2, ...}]\n"
        "\tgenerates an n1 x n2 x ... nested-list array with elements\n"
        "\tf[i1, i2, ...].");
    symtab_set_docstring("ConstantArray",
        "ConstantArray[c, n]\n"
        "\tgenerates a list of n copies of the element c.\n"
        "ConstantArray[c, {n1, n2, ...}]\n"
        "\tgenerates an n1 x n2 x ... nested array of copies of c.");
    symtab_set_docstring("ArrayReshape",
        "ArrayReshape[list, dims]\n"
        "\tarranges the flattened elements of list into a rectangular array of\n"
        "\tdimensions dims, dropping extra elements or padding with 0 as needed.\n"
        "ArrayReshape[list, dims, padding]\n"
        "\tuses the given padding scheme (as in ArrayPad) when list is too short.");
    symtab_set_docstring("ArrayPad",
        "ArrayPad[array, m]\n"
        "\tpads array with m elements of 0 on every side of every level.\n"
        "ArrayPad[array, {m, n}]\n"
        "\tpads with m elements at the start and n at the end of each dimension.\n"
        "ArrayPad[array, {{m1, n1}, {m2, n2}, ...}]\n"
        "\tpads with mi, ni elements at level i; a negative amount removes elements.\n"
        "ArrayPad[array, amounts, padding]\n"
        "\tuses the given padding: a constant c, a cyclic list {c1, c2, ...}, or one\n"
        "\tof \"Fixed\", \"Periodic\", \"Reflected\", \"Reversed\", \"ReversedNegation\",\n"
        "\t\"ReflectedDifferences\", \"ReversedDifferences\", \"Extrapolated\" (which\n"
        "\ttakes the option InterpolationOrder).");
    symtab_set_docstring("UnitVector",
        "UnitVector[k]\n"
        "\tgives the 2-D unit vector in the k-th direction.\n"
        "UnitVector[n, k]\n"
        "\tgives the n-D unit vector: a length-n list with a 1 in position k\n"
        "\tand 0s elsewhere.\n"
        "Components are exact integers unless WorkingPrecision requests\n"
        "MachinePrecision or a digit count.");
    symtab_set_docstring("Union",
        "Union[list]\n"
        "\tgives the sorted list of distinct elements in list.\n"
        "Union[l1, l2, ...]\n"
        "\tgives the sorted list of distinct elements appearing in any of the\n"
        "\tinput lists (set union).\n"
        "Comparison is by canonical structural equality.");
    symtab_set_docstring("Intersection",
        "Intersection[list]\n"
        "\tgives the sorted list of distinct elements in list.\n"
        "Intersection[l1, l2, ...]\n"
        "\tgives the sorted list of elements common to all the li (set\n"
        "\tintersection). The li must share a head, which need not be List.\n"
        "Intersection[l1, ..., SameTest -> f]\n"
        "\tuses f[a, b] to decide whether elements a and b are the same.");
    symtab_set_docstring("Complement",
        "Complement[eall, e1, e2, ...]\n"
        "\tgives the sorted list of distinct elements in eall that are not in\n"
        "\tany of the ei (set difference). The arguments must share a head,\n"
        "\twhich need not be List.\n"
        "Complement[eall, e1, ..., SameTest -> f]\n"
        "\tuses f[a, b] to decide whether elements a and b are the same.");
    symtab_set_docstring("Tally", "Tally[list] counts the number of occurrences of each distinct element in list.");
    symtab_set_docstring("Commonest", "Commonest[list] gives a list of the elements that are the most common in list.\nCommonest[list, n] gives a list of the n most common elements in list.");
    symtab_set_docstring("IntersectingQ",
        "IntersectingQ[a, b]\n"
        "\tgives True if a and b have at least one element in common, and False otherwise.\n"
        "Elements are compared with SameQ; the option SameTest -> f uses f[x, y] === True instead.\n"
        "a and b must have the same head.");
    symtab_set_docstring("DuplicateFreeQ",
        "DuplicateFreeQ[list]\n"
        "\tgives True if no two elements of list are the same (SameQ), and False otherwise.\n"
        "DuplicateFreeQ[list, test] treats x and y as the same when test[x, y] gives True.");
    symtab_set_docstring("DeleteDuplicates",
        "DeleteDuplicates[list]\n"
        "\treturns list with duplicate elements removed, keeping the first\n"
        "\toccurrence of each element and preserving the original order.\n"
        "DeleteDuplicates[list, test]\n"
        "\ttreats two elements as duplicates when test[a, b] yields True.");
    symtab_set_docstring("Split",
        "Split[list]\n"
        "\tsplits list into runs of consecutive identical elements, returning\n"
        "\ta list of these runs.\n"
        "Split[list, test]\n"
        "\tgroups runs of consecutive elements ei, ej for which test[ei, ej]\n"
        "\tyields True.");

    // Statistics
    symtab_set_docstring("Mean", "Mean[data] gives the mean estimate of the elements in data.");
    symtab_set_docstring("RootMeanSquare", "RootMeanSquare[list] gives the root mean square of values in list.");
    symtab_set_docstring("Variance", "Variance[data] gives the unbiased variance estimate of the elements in data.");
    symtab_set_docstring("Moment",
        "Moment[data, r]\n"
        "\tgives the r-th raw (power) moment of data, (1/n) Sum[x_i^r].\n"
        "Moment[data, {r_1, ..., r_m}]\n"
        "\tgives the multivariate raw moment of data. For a matrix or array the moment is taken columnwise over the first axis.");
    symtab_set_docstring("CentralMoment",
        "CentralMoment[data, r]\n"
        "\tgives the r-th central moment (moment about the mean) of data, (1/n) Sum[(x_i - Mean[data])^r].\n"
        "CentralMoment[data, {r_1, ..., r_m}]\n"
        "\tgives the multivariate central moment of data. For a matrix or array the moment is taken columnwise over the first axis.");
    symtab_set_docstring("Skewness",
        "Skewness[data]\n"
        "\tgives the coefficient of skewness (a measure of asymmetry) of data, equivalent to CentralMoment[data, 3] / CentralMoment[data, 2]^(3/2). For a matrix it is taken columnwise.");
    symtab_set_docstring("Kurtosis",
        "Kurtosis[data]\n"
        "\tgives the coefficient of kurtosis (peak/tail vs flank concentration) of data, equivalent to CentralMoment[data, 4] / CentralMoment[data, 2]^2. For a matrix it is taken columnwise.");
    symtab_set_docstring("StandardDeviation", "StandardDeviation[data] gives the standard deviation estimate of the elements in data.");
    symtab_set_docstring("Covariance",
        "Covariance[v, w]\n"
        "\tgives the unbiased covariance estimate between the vectors v and w, (1/(n-1)) Sum[(v_i - Mean[v]) Conjugate[w_i - Mean[w]]].\n"
        "Covariance[a, b]\n"
        "\tgives the p*q cross-covariance matrix between the columns of the matrices a and b.\n"
        "Covariance[a]\n"
        "\tgives the auto-covariance matrix of the columns of the matrix a, i.e. Covariance[a, a].");
    symtab_set_docstring("Correlation",
        "Correlation[v, w]\n"
        "\tgives the correlation between the vectors v and w, Covariance[v, w] / (StandardDeviation[v] StandardDeviation[w]).\n"
        "Correlation[a, b]\n"
        "\tgives the p*q cross-correlation matrix between the columns of the matrices a and b.\n"
        "Correlation[a]\n"
        "\tgives the auto-correlation matrix of the columns of the matrix a; it is symmetric with a unit diagonal.");
    symtab_set_docstring("MovingAverage",
        "MovingAverage[list, r]\n"
        "\tgives the moving average of list, computed by averaging runs of r elements.\n"
        "MovingAverage[list, {w_1, w_2, ..., w_r}]\n"
        "\tgives the weighted moving average of list with weights w_i (effective weights w_i / Sum[w_i]).\n"
        "MovingAverage returns a list of length Length[list] - r + 1, and stays unevaluated when r < 1 or r > Length[list].");
    symtab_set_docstring("MovingMedian",
        "MovingMedian[list, r]\n"
        "\tgives the moving median of list, computed using spans of r elements.\n"
        "MovingMedian returns a list of length Length[list] - r + 1; for matrix input the medians are taken column-wise within each row-window.\n"
        "MovingMedian requires real-valued numeric data and stays unevaluated when r < 1 or r > Length[list].");
    symtab_set_docstring("ExponentialMovingAverage",
        "ExponentialMovingAverage[list, alpha]\n"
        "\tgives the exponential moving average of list with smoothing constant alpha.\n"
        "Defined by the recurrence y_1 = x_1, y_{i+1} = y_i + alpha (x_{i+1} - y_i).\n"
        "The output has the same length as list. The smoothing constant alpha is typically a number between 0 and 1, but may be any expression; ExponentialMovingAverage handles both numerical (machine and arbitrary precision) and symbolic data.");

    // Functional Programming
    symtab_set_docstring("Map",
        "f /@ expr or Map[f, expr]\n"
        "\tapplies f to each element at level 1 of expr, preserving expr's head.\n"
        "Map[f, expr, levelspec]\n"
        "\tapplies f at the parts of expr selected by levelspec (e.g. {2} for\n"
        "\tlevel 2 only, Infinity for every level).\n"
        "On a LinkedList it gives a new LinkedList, with the same packed fast paths\n"
        "as a packed List.");
    symtab_set_docstring("Apply",
        "f @@ expr or Apply[f, expr]\n"
        "\treplaces the head of expr with f.\n"
        "Apply[f, expr, levelspec]\n"
        "\tperforms the head replacement at the parts of expr specified by\n"
        "\tlevelspec; the default levelspec is {0} (top level only).");
    symtab_set_docstring("MapThread",
        "MapThread[f, {{a1, a2, ...}, {b1, b2, ...}, ...}]\n"
        "\tgives {f[a1, b1, ...], f[a2, b2, ...], ...}, applying f to\n"
        "\tcorresponding elements of the lists.\n"
        "MapThread[f, {e1, e2, ...}, n]\n"
        "\tapplies f to the parts of the ei at level n.\n"
        "\n"
        "The ei must all have the same shape down through level n. MapThread is\n"
        "a generalization of Map to functions of several variables; it takes\n"
        "the function and its argument lists separately, unlike Thread. Lists\n"
        "of associations with identical keys thread over their values.");
    symtab_set_docstring("MapAll",
        "f //@ expr or MapAll[f, expr]\n"
        "\tapplies f to every subexpression in expr (equivalent to\n"
        "\tMap[f, expr, {0, Infinity}]).  Atomic leaves are wrapped too.");
    symtab_set_docstring("Through",
        "Through[p[f1, f2, ...][x1, x2, ...]]\n"
        "\tdistributes the trailing argument list across the inner functions,\n"
        "\tgiving p[f1[x1, x2, ...], f2[x1, x2, ...], ...].\n"
        "Through[expr, h]\n"
        "\tdistributes only when the outer head equals h.");
    symtab_set_docstring("Thread",
        "Thread[f[args]]\n"
        "\t\"threads\" f over any lists that appear in args.\n"
        "Thread[f[args], h]\n"
        "\tthreads f over any objects with head h that appear in args.\n"
        "Thread[f[args], h, n]\n"
        "\tthreads f over objects with head h that appear in the first n args.\n"
        "\n"
        "Functions with attribute Listable are automatically threaded over\n"
        "lists. All the elements in the specified args whose heads are h must\n"
        "be of the same length. Arguments that do not have head h are copied\n"
        "as many times as there are elements in the arguments that do have\n"
        "head h.\n"
        "\n"
        "Thread specifies argument positions using the standard sequence\n"
        "specification:\n"
        "\tAll       all elements\n"
        "\tNone      no elements\n"
        "\tn         elements 1 through n\n"
        "\t-n        last n elements\n"
        "\t{n}       element n only\n"
        "\t{m, n}    elements m through n inclusive\n"
        "\t{m, n, s} elements m through n in steps of s");
    symtab_set_docstring("Select",
        "Select[list, crit]\n"
        "\tselects elements e of list for which crit[e] yields True, preserving\n"
        "\tthe head of list.\n"
        "Select[list, crit, n]\n"
        "\tstops after the first n matching elements.\n"
        "Select[crit]\n"
        "\tis the operator form: Select[crit][list] == Select[list, crit].\n"
        "On a LinkedList it gives a new LinkedList.");
    symtab_set_docstring("FreeQ",
        "FreeQ[expr, form]\n"
        "\tyields True if no subexpression of expr matches form, False otherwise.\n"
        "FreeQ[expr, form, levelspec]\n"
        "\trestricts the search to parts of expr at the levels specified by\n"
        "\tlevelspec.\n"
        "FreeQ[form]\n"
        "\tis the operator form: FreeQ[form][expr] == FreeQ[expr, form].");
    symtab_set_docstring("Function",
        "body & or Function[body]\n"
        "\trepresents a pure function with formal parameters #, #1, #2, ... and ##, ##1, ##2, ... for sequences of arguments.\n"
        "Function[x, body] or Function[{x1, x2, ...}, body]\n"
        "\trepresents a pure function with named formal parameters x or x1, x2, ....\n"
        "Function[params, body, attrs]\n"
        "\tis a pure function that is treated as having attributes attrs for purposes of evaluation.\n"
        "\tattrs can be a single attribute or a list of attributes; recognised attributes include HoldFirst, HoldRest, HoldAll, HoldAllComplete, Listable, Flat, Orderless, OneIdentity, NumericFunction, SequenceHold, and NHoldRest.\n"
        "Function[Null, body, attrs]\n"
        "\trepresents a function in which the parameters in body are given using # etc.\n"
        "\n"
        "Parameter binding is lexical: named parameters are substituted into the body before evaluation. Nested Function expressions shadow their own parameters, and a nested Function, Module or With whose local occurs in a substituted argument is renamed first, so the argument is never captured. #0 is the function itself.\n"
        "By default Function has no Hold attributes; the arguments are evaluated before substitution. Adding HoldAll (or HoldFirst / HoldRest / HoldAllComplete) in the 3-arg form holds arguments in the chosen positions.");
    symtab_set_docstring("Slot", "# or Slot[n] represents the n-th argument of a pure function; #0 is the pure function itself, for anonymous recursion. #name (Slot[\"name\"], also #\"str\") is the value of key \"name\" in the association the function is applied to.");
    symtab_set_docstring("SlotSequence", "## or SlotSequence[n] represents the sequence of arguments from the n-th onward (empty when none remain).");

    // Predicates
    symtab_set_docstring("AtomQ",
        "AtomQ[expr]\n"
        "\tgives True if expr is an atomic object (Integer, Real, BigInt,\n"
        "\tRational, Complex, Symbol, or String), and False if expr is a\n"
        "\tcompound expression of the form head[...].");
    symtab_set_docstring("Identity", "Identity[expr] gives expr unchanged (the identity function).");
    symtab_set_docstring("Sequence",
        "Sequence[e1, e2, ...]\n"
        "\trepresents a sequence of arguments that is automatically spliced into\n"
        "\tthe argument list of any enclosing function. Sequence[] evaporates and\n"
        "\tSequence[e] acts like the identity. Splicing is suppressed for heads\n"
        "\twith the attribute SequenceHold or HoldAllComplete.");
    symtab_set_docstring("Nothing",
        "Nothing\n"
        "\tis a symbol that is automatically removed from any list in which it\n"
        "\tappears as an element: {a, Nothing, b} evaluates to {a, b}. It is the\n"
        "\tidentity element for list construction, so Table[If[test, val, Nothing],\n"
        "\t...] builds a list of just the values for which test held. Any\n"
        "\tNothing[...] form is removed likewise. Non-list heads treat Nothing as\n"
        "\tan ordinary symbol.");
    symtab_set_docstring("SequenceHold",
        "SequenceHold\n"
        "\tis an attribute which specifies that Sequence objects appearing in the\n"
        "\targuments of a function should not automatically be flattened out.\n"
        "\tThe attribute HoldAllComplete implies SequenceHold.");
    symtab_set_docstring("ReadProtected",
        "ReadProtected\n"
        "\tis an attribute that prevents values associated with a symbol from\n"
        "\tbeing seen: Definition, Information, ?s and ??s show only its\n"
        "\tattributes, defaults and options. Evaluation, DownValues[s] and the\n"
        "\tother *Values are unaffected. No Mathilda builtin carries it.");
    symtab_set_docstring("Locked",
        "Locked\n"
        "\tis an attribute that prevents the attributes of a symbol from being\n"
        "\tmodified: SetAttributes, ClearAttributes, Attributes[s] = ...,\n"
        "\tProtect, Unprotect, ClearAll, Remove and Block all refuse a Locked\n"
        "\tsymbol. Its values can still be assigned when it is not Protected.");
    symtab_set_docstring("InverseFunction",
        "InverseFunction[f]\n\trepresents the inverse of the function f, so that\n"
        "\tInverseFunction[f][y] gives the x for which f[x] is y. It stays symbolic;\n"
        "\tInverseFunction[Identity] is Identity, InverseFunction[InverseFunction[f]] is f,\n"
        "\tand InverseFunction[Composition[f, g]] is\n"
        "\tComposition[InverseFunction[g], InverseFunction[f]].");
    symtab_set_docstring("Composition",
        "Composition[f1, f2, f3, ...]\n"
        "\trepresents a composition of the functions f1, f2, f3, ....\n"
        "\n"
        "Composition allows you to build up compositions of functions which can\n"
        "later be applied to specific arguments. Applied to arguments, the\n"
        "composition acts innermost-first:\n"
        "\tComposition[f, g, h][x, y]  ->  f[g[h[x, y]]].\n"
        "\n"
        "Composition has the attributes Flat and OneIdentity.\n"
        "Composition can be entered in the form f1 @* f2 @* ....\n"
        "\n"
        "Composition objects containing Identity or InverseFunction[f] are\n"
        "automatically simplified when possible:\n"
        "\tComposition[]                       ->  Identity\n"
        "\tComposition[f]                      ->  f\n"
        "\tComposition[f, Identity, g]         ->  Composition[f, g]\n"
        "\tComposition[f, InverseFunction[f]]  ->  Identity.");
    symtab_set_docstring("RightComposition",
        "RightComposition[f1, f2, f3, ...]\n"
        "\trepresents a composition on the right of the functions f1, f2, f3, ....\n"
        "\n"
        "Applied to arguments it acts left to right, f1 first:\n"
        "\tRightComposition[f, g, h][x, y]  ->  h[g[f[x, y]]].\n"
        "RightComposition can be entered as f1 /* f2 /* ...; it binds one step\n"
        "looser than @*. It has the attributes Flat and OneIdentity and the\n"
        "same simplifications as Composition (Identity dropped, adjacent\n"
        "f / InverseFunction[f] pairs cancelled, RightComposition[] -> Identity).");
    symtab_set_docstring("ComposeList",
        "ComposeList[{f1, f2, ...}, x]\n"
        "\tgenerates a list of the form {x, f1[x], f2[f1[x]], ...}.\n"
        "\n"
        "ComposeList applies its functions innermost-first and accumulates\n"
        "the intermediate results. The output list has one more element than\n"
        "the input list of functions. Function applications are evaluated\n"
        "in the normal way after construction:\n"
        "\tComposeList[{a, b, c}, x]  ->  {x, a[x], b[a[x]], c[b[a[x]]]}.\n"
        "\n"
        "ComposeList has the attribute Protected.");
    symtab_set_docstring("Accumulate",
        "Accumulate[list]\n"
        "\tgives a list of the successive accumulated totals of elements in\n"
        "\tlist. The result has the same length as list.\n"
        "\n"
        "Accumulate[list] is effectively equivalent to FoldList[Plus, list].\n"
        "Accumulate works with integers, arbitrary-precision bignums, machine\n"
        "doubles, and symbolic expressions, and threads naturally over rows\n"
        "(so for a matrix it accumulates within columns). The head of the\n"
        "input is preserved:\n"
        "\tAccumulate[{a, b, c, d}]    ->  {a, a + b, a + b + c, a + b + c + d}\n"
        "\tAccumulate[f[a, b, c, d]]   ->  f[a, a + b, a + b + c, a + b + c + d]\n"
        "\n"
        "Accumulate[list, Method -> \"CompensatedSummation\"] uses Kahan\n"
        "compensated summation to reduce numerical error when every element\n"
        "of list is a machine number. For symbolic or mixed input the option\n"
        "is ignored and the standard symbolic accumulation is returned.\n"
        "\n"
        "Accumulate has the attribute Protected.");
    symtab_set_docstring("Differences",
        "Differences[list]\n"
        "\tgives the successive differences of the elements of list.\n"
        "Differences[list, n] gives the n-th differences (length l - n).\n"
        "Differences[list, n, s] takes differences of elements step s apart\n"
        "(length l - n |s|).\n"
        "Differences[list, {n1, n2, ...}] gives the successive n_k-th differences\n"
        "at level k of a nested list; for a matrix m, Differences[m, n] (= "
        "Differences[m, {n, 0}]) differences successive rows.\n"
        "FoldList[Plus, x, Differences[list]] inverts Differences.\n"
        "Differences has the attribute Protected.");
    symtab_set_docstring("ListGradient",
        "ListGradient[f]\n"
        "\tgives the numerical gradient of the sampled array f by finite\n"
        "\tdifferences: second-order central differences in the interior and\n"
        "\tone-sided differences at the edges, one array per axis. For a vector\n"
        "\tit returns a vector; for a rank-k array it returns {g1, ..., gk}.\n"
        "ListGradient[f, h] uses spacing h on every axis; ListGradient[f, {s1,\n"
        "..., sk}] gives one spacing per axis, each a scalar spacing or a\n"
        "coordinate vector for non-uniform sampling. For a vector, a coordinate\n"
        "list of the same length as f is used directly.\n"
        "Options: Method -> \"Centered\" (default), \"Forward\", or \"Backward\";\n"
        "DifferenceOrder -> p (accuracy order, default 2); WindowLength -> m\n"
        "(stencil size, default p+1); Axis -> All | a | {a1, ...} to restrict to\n"
        "particular axes. Integer input yields exact Rationals and symbolic input\n"
        "a symbolic result; arbitrary-precision (MPFR) input keeps its precision.\n"
        "Real and complex machine arrays use the packed/NDArray buffer fast path,\n"
        "and ListGradient[v] compiles.\n"
        "ListGradient has the attribute Protected.");
    symtab_set_docstring("Ratios",
        "Ratios[list]\n"
        "\tgives the successive ratios list[[k+1]]/list[[k]] of the elements\n"
        "\tof list (length l - 1).\n"
        "Ratios[list, n] gives the n-th iterated ratios (length l - n); n must\n"
        "be a non-negative integer (n = 0 returns list unchanged).\n"
        "Ratios[list, {n1, n2, ...}] gives the successive n_k-th ratios at\n"
        "level k of a nested list; for a matrix m, Ratios[m, n] (= "
        "Ratios[m, {n, 0}]) takes ratios of successive rows.\n"
        "FoldList[Times, x, Ratios[list]] inverts Ratios.\n"
        "Ratios has the attribute Protected.");
    symtab_set_docstring("NumberQ",
        "NumberQ[expr]\n"
        "\tgives True if expr is an explicit number (Integer, BigInt, Rational,\n"
        "\tReal, MPFR, or Complex), and False otherwise.  Symbolic constants\n"
        "\tsuch as Pi give False; use NumericQ for those.");
    symtab_set_docstring("MachineNumberQ",
        "MachineNumberQ[expr] gives True if expr is a machine-precision real or complex number, and False otherwise.");
    symtab_set_docstring("NumericQ", "NumericQ[expr] gives True if expr is a numeric quantity, and False otherwise.\nAn expression is considered a numeric quantity if it is either an explicit number or a mathematical constant such as Pi, or is a function that has attribute NumericFunction and all of whose arguments are numeric quantities.");
    symtab_set_docstring("StringQ",
        "StringQ[expr]\n"
        "\tgives True if expr is a string, and False otherwise. The empty\n"
        "string \"\" gives True. Called with any number of arguments other\n"
        "than one it leaves the expression unevaluated (StringQ::argx).");
    symtab_set_docstring("Positive",
        "Positive[x]\n"
        "\tgives True if x is a positive real number, and False if x is a\n"
        "manifestly negative real number, a non-real complex number, or zero.\n"
        "For non-numeric x the expression is left unevaluated. Positive is\n"
        "Listable, so it threads over lists element by element.");
    symtab_set_docstring("Negative",
        "Negative[x]\n"
        "\tgives True if x is a negative real number, and False if x is a\n"
        "manifestly non-negative real number (including zero) or a non-real\n"
        "complex number. For non-numeric x the expression is left unevaluated.\n"
        "Negative is Listable, so it threads over lists element by element.");
    symtab_set_docstring("NonNegative",
        "NonNegative[x]\n"
        "\tgives True if x is a real number that is positive or zero, and False\n"
        "if x is a manifestly negative real number or a non-real complex number.\n"
        "For non-numeric x the expression is left unevaluated. NonNegative is\n"
        "Listable, so it threads over lists element by element.");
    symtab_set_docstring("NonPositive",
        "NonPositive[x]\n"
        "\tgives True if x is a real number that is negative or zero, and False\n"
        "if x is a manifestly positive real number or a non-real complex number.\n"
        "For non-numeric x the expression is left unevaluated. NonPositive is\n"
        "Listable, so it threads over lists element by element.");
    symtab_set_docstring("IntegerQ",
        "IntegerQ[expr]\n"
        "\tgives True if expr is an Integer or BigInt, False otherwise.\n"
        "Returns False on rationals with denominator > 1, reals, and symbolic\n"
        "expressions (even those that are integer-valued, e.g. 2 Pi / Pi).");
    symtab_set_docstring("MachineIntegerQ",
        "MachineIntegerQ[expr]\n"
        "\tgives True if expr is a machine-word (64-bit) integer, False otherwise.\n"
        "Unlike IntegerQ, returns False for a BigInt: MachineIntegerQ[2^100] is\n"
        "False because that value has been promoted out of a 64-bit word.");
    symtab_set_docstring("RationalQ",
        "RationalQ[expr]\n"
        "\tgives True if expr is an exact rational number, False otherwise.\n"
        "True for an Integer or BigInt (an integer is rational) and for a\n"
        "Rational[p, q]. Returns False on reals and on symbolic expressions.");
    symtab_set_docstring("ComplexQ",
        "ComplexQ[expr]\n"
        "\tgives True if expr is a Complex number, False otherwise.\n"
        "Tests for the Complex[re, im] head; a purely real number is not Complex.");
    symtab_set_docstring("ExactNumberQ",
        "ExactNumberQ[expr]\n"
        "\tgives True if expr is an exact number, False otherwise.\n"
        "Exact numbers are integers, rationals, and Complex numbers whose parts\n"
        "are exact. Reals and MPFR numbers are inexact, so ExactNumberQ is False.");
    symtab_set_docstring("InexactNumberQ",
        "InexactNumberQ[expr]\n"
        "\tgives True if expr is an inexact number, False otherwise.\n"
        "Inexact numbers are machine reals, arbitrary-precision (MPFR) reals, and\n"
        "Complex numbers with an inexact part. The complement of ExactNumberQ\n"
        "among numbers.");
    symtab_set_docstring("ValueQ",
        "ValueQ[expr]\n"
        "\tgives True if a value has been defined for expr, False otherwise.\n"
        "HoldAll: inspects the symbol itself, not its evaluated value. A bare\n"
        "symbol tests OwnValues; f[...] tests whether head f has any DownValues.");
    symtab_set_docstring("EvenQ", "EvenQ[n] gives True if n is an even integer (Integer or BigInt), False otherwise.");
    symtab_set_docstring("OddQ", "OddQ[n] gives True if n is an odd integer (Integer or BigInt), False otherwise.");
    symtab_set_docstring("PrimeQ",
        "PrimeQ[n] gives True if n is a prime integer (the sign is ignored), and False otherwise.\n"
        "PrimeQ[z]\n"
        "\tfor a Gaussian integer z = a + b I, gives True if z is a Gaussian prime.\n"
        "PrimeQ[n, GaussianIntegers -> True]\n"
        "\ttests the integer n as a Gaussian prime (|n| prime and |n| = 3 mod 4).\n"
        "\tDeterministic Miller-Rabin below 2^64, Baillie-PSW above. A packed list is answered\n"
        "\tin one pass (a sieve for dense small values). A malformed call draws PrimeQ::argx /\n"
        "\t::nonopt / ::optx / ::opttf and stays unevaluated. Listable.");
    symtab_set_docstring("PrimePowerQ",
        "PrimePowerQ[expr]\n"
        "\tyields True if expr is a power of a prime number, and yields False otherwise.\n"
        "A prime power is a prime or a positive integer power of a prime, up to sign: "
        "PrimePowerQ[-8] is True; 0, 1 and -1 are not prime powers. A rational is a prime "
        "power when its reciprocal is one (PrimePowerQ[1/25] is True).\n"
        "PrimePowerQ[m + n I]\n"
        "\tautomatically works over the Gaussian integers: True iff the argument is a unit "
        "times a power of a single Gaussian prime (or the reciprocal of one).\n"
        "PrimePowerQ[n, GaussianIntegers -> True]\n"
        "\ttests whether n is a Gaussian prime power (PrimePowerQ[5, GaussianIntegers -> True] "
        "is False, as 5 = (2 + I)(2 - I)). The default is GaussianIntegers -> Automatic.\n"
        "Any other exact expression gives False; an inexact number gives PrimePowerQ::exact. "
        "Listable. Trial division by the primes below 2^10, reduction to the primitive root "
        "(FLINT fmpz_is_perfect_power), then one PrimeQ test on that root.");
    symtab_set_docstring("SquareFreeQ",
        "SquareFreeQ[expr] gives True if expr is a square-free number or polynomial -- no prime\n"
        "\t(or irreducible factor) occurs more than once -- and False otherwise.\n"
        "SquareFreeQ[expr, vars]\n"
        "\ttests square-freeness with respect to the variables vars.\n"
        "\tOptions: GaussianIntegers -> Automatic | True | False; Modulus -> p tests a\n"
        "\tunivariate polynomial over GF(p) (p prime; other moduli and several variables\n"
        "\tstay unevaluated). An unknown option, or Modulus on a number, draws\n"
        "\tSquareFreeQ::par. Not Listable: SquareFreeQ[{...}] stays unevaluated.");
    symtab_set_docstring("IrreduciblePolynomialQ",
        "IrreduciblePolynomialQ[poly]\n"
        "\tgives True if poly is an irreducible polynomial over the rationals.\n"
        "Option Extension -> alpha | {alpha_i} tests irreducibility over the field "
        "extension generated by the algebraic numbers alpha_i.\n"
        "Option Extension -> Automatic extends Q by every algebraic-number coefficient "
        "in poly; Extension -> All tests absolute irreducibility over the complex numbers.\n"
        "Option GaussianIntegers -> True tests irreducibility over the Gaussian rationals.");
    symtab_set_docstring("PossibleZeroQ",
        "PossibleZeroQ[expr] gives True if symbolic and numerical methods suggest "
        "that expr has value zero, and False otherwise. A symbol with no "
        "assumption is a generic complex number: expr must vanish as a function "
        "over the complex plane, not only on the real line.\n"
        "PossibleZeroQ[expr, Assumptions -> assum] tests under the assumptions "
        "assum; it also respects an ambient Assuming[] / $Assumptions scope. "
        "Assumptions restrict the numeric sampler to the assumed region (integer, "
        "real or complex domain, sign, range, and Re/Im-part constraints), so "
        "identities that hold only there are recognised.\n"
        "The general problem of deciding whether an expression is zero is "
        "undecidable; PossibleZeroQ is a quick but not always accurate test.");
    symtab_set_docstring("PolynomialQ",
        "PolynomialQ[expr, var]\n"
        "\tgives True if expr is a polynomial in var, False otherwise.\n"
        "PolynomialQ[expr, {v1, v2, ...}]\n"
        "\tgives True if expr is a polynomial in all of the vi simultaneously.\n"
        "Checks that expr expands to a sum of products of non-negative integer\n"
        "powers of the vars with var-free coefficients.");
    symtab_set_docstring("ListQ", "ListQ[expr] gives True if expr is a list (head List), False otherwise.");
    symtab_set_docstring("VectorQ",
        "VectorQ[expr]\n"
        "\tgives True if expr is a list, none of whose elements are themselves lists, and gives False otherwise.\n"
        "VectorQ[expr, test]\n"
        "\tgives True only if test yields True when applied to each of the elements in expr.\n"
        "\n"
        "VectorQ[expr, NumberQ] tests whether expr is a vector of numbers.");
    symtab_set_docstring("MatrixQ",
        "MatrixQ[expr]\n"
        "\tgives True if expr is a list of lists that can represent a matrix, and gives False otherwise.\n"
        "MatrixQ[expr, test]\n"
        "\tgives True only if test yields True when applied to each of the matrix elements in expr.\n"
        "\n"
        "MatrixQ[expr] gives True only if expr is a list and each of its elements is a list of the same length,\n"
        "containing no elements that are themselves lists.\n"
        "MatrixQ[expr, NumberQ] tests whether expr is a numerical matrix.");
    symtab_set_docstring("MatchQ",
        "MatchQ[expr, form]\n"
        "\tgives True if expr matches the pattern form, False otherwise.\n"
        "MatchQ[form]\n"
        "\tis the operator form: MatchQ[form][expr] == MatchQ[expr, form].\n"
        "Pattern matching honours sequence variables (__, ___), PatternTest,\n"
        "Condition, attribute-driven flattening / ordering, and the surrounding\n"
        "$Assumptions / DownValues environment.");
    symtab_set_docstring("HermitianMatrixQ",
        "HermitianMatrixQ[m]\n"
        "\tgives True if m is explicitly Hermitian (m == ConjugateTranspose[m]),\n"
        "\tand False otherwise.\n"
        "\n"
        "Options:\n"
        "\tSameTest  -> Automatic   function used to test equality of entries.\n"
        "\tTolerance -> Automatic   numeric tolerance for approximate matrices.\n"
        "\n"
        "With SameTest -> f, entries m[i,j] and Conjugate[m[j,i]] are taken to be\n"
        "equal when f[m[i,j], Conjugate[m[j,i]]] gives True.  With Tolerance -> t,\n"
        "entries are accepted when Abs[m[i,j] - Conjugate[m[j,i]]] <= t.\n"
        "Diagonal entries must satisfy the same test (i.e. be purely real for\n"
        "numeric matrices).");
    symtab_set_docstring("SymmetricMatrixQ",
        "SymmetricMatrixQ[m]\n"
        "\tgives True if m is explicitly symmetric (m == Transpose[m]),\n"
        "\tand False otherwise.\n"
        "\n"
        "Options:\n"
        "\tSameTest  -> Automatic   function used to test equality of entries.\n"
        "\tTolerance -> Automatic   numeric tolerance for approximate matrices.\n"
        "\n"
        "With SameTest -> f, entries m[i,j] and m[j,i] are taken to be equal\n"
        "when f[m[i,j], m[j,i]] gives True.  With Tolerance -> t, entries are\n"
        "accepted when Abs[m[i,j] - m[j,i]] <= t.  SymmetricMatrixQ uses the\n"
        "definition m^T == m for both real- and complex-valued matrices, so a\n"
        "complex symmetric matrix need not be Hermitian.");
    symtab_set_docstring("SquareMatrixQ",
        "SquareMatrixQ[m]\n"
        "\tgives True if m is a square matrix (Dimensions[m] == {n, n}),\n"
        "\tand False otherwise.\n"
        "\n"
        "Works for symbolic as well as numerical matrices.  Returns False on\n"
        "non-list, ragged, rectangular, empty, or higher-rank tensor inputs.");
    symtab_set_docstring("DiagonalMatrixQ",
        "DiagonalMatrixQ[m]\n"
        "\tgives True if m is diagonal, and False otherwise.\n"
        "DiagonalMatrixQ[m, k]\n"
        "\tgives True if m has nonzero elements only on the k-th diagonal,\n"
        "\tand False otherwise.  Positive k refers to superdiagonals above\n"
        "\tthe main diagonal; negative k refers to subdiagonals below it.\n"
        "\tWorks for rectangular as well as square matrices.\n"
        "\n"
        "Option:\n"
        "\tTolerance -> Automatic   numeric tolerance for approximate matrices.\n"
        "\n"
        "With Tolerance -> t, off-diagonal entries e are taken to be zero\n"
        "when Abs[e] <= t evaluates to True.  Without a tolerance the test\n"
        "is structural: only literal numeric zeros (Integer 0, Real 0.0,\n"
        "BigInt 0) count as zero.  Returns False on non-matrix, ragged,\n"
        "empty (i.e. {}), or higher-rank tensor inputs; an n-by-0 matrix\n"
        "(e.g. {{}, {}}) is vacuously diagonal.");
    symtab_set_docstring("UpperTriangularMatrixQ",
        "UpperTriangularMatrixQ[m]\n"
        "\tgives True if m is upper triangular, and False otherwise.\n"
        "UpperTriangularMatrixQ[m, k]\n"
        "\tgives True if m is upper triangular starting from the k-th\n"
        "\tdiagonal (every entry m[i,j] with j - i < k is zero), and\n"
        "\tFalse otherwise.  Positive k refers to superdiagonals above\n"
        "\tthe main diagonal; negative k refers to subdiagonals below it.\n"
        "\tWorks for rectangular as well as square matrices.\n"
        "\n"
        "Option:\n"
        "\tTolerance -> Automatic   numeric tolerance for approximate matrices.\n"
        "\n"
        "With Tolerance -> t, sub-diagonal entries e are taken to be zero\n"
        "when Abs[e] <= t evaluates to True.  Without a tolerance the test\n"
        "is structural: only literal numeric zeros (Integer 0, Real 0.0,\n"
        "BigInt 0) count as zero.  Returns False on non-matrix, ragged,\n"
        "empty (i.e. {}), or higher-rank tensor inputs; an n-by-0 matrix\n"
        "(e.g. {{}, {}}) is vacuously upper triangular.");
    symtab_set_docstring("PositiveDefiniteMatrixQ",
        "PositiveDefiniteMatrixQ[m]\n"
        "\tgives True if m is explicitly positive definite, and False\n"
        "\totherwise.\n"
        "\n"
        "A matrix m is positive definite if Re[Conjugate[x] . m . x] > 0\n"
        "for every nonzero vector x.  Equivalently, the Hermitian part\n"
        "(m + ConjugateTranspose[m]) / 2 has only positive eigenvalues.\n"
        "The test is performed by attempting a Cholesky factorisation of\n"
        "the Hermitian part; on numeric matrices this is dispatched to\n"
        "BLAS/LAPACK's dpotrf (real) or zpotrf (complex) when available.\n"
        "Returns False on non-numeric, non-square, ragged, empty, or\n"
        "higher-rank tensor inputs.");
    symtab_set_docstring("NegativeDefiniteMatrixQ",
        "NegativeDefiniteMatrixQ[m]\n"
        "\tgives True if m is explicitly negative definite, and False\n"
        "\totherwise.\n"
        "\n"
        "A matrix m is negative definite if Re[Conjugate[x] . m . x] < 0\n"
        "for every nonzero vector x.  Equivalently, -m is positive\n"
        "definite, i.e. the negated Hermitian part has only positive\n"
        "eigenvalues.  The test is performed by attempting a Cholesky\n"
        "factorisation of -(m + ConjugateTranspose[m]) / 2; on numeric\n"
        "matrices this is dispatched to BLAS/LAPACK's dpotrf (real) or\n"
        "zpotrf (complex) when available.  Returns False on non-numeric,\n"
        "non-square, ragged, empty, or higher-rank tensor inputs.");

    // Trigonometric (all Listable, NumericFunction; exact reductions at
    // rational multiples of Pi via the standard table; numeric inputs route
    // to libm / MPFR; symbolic arguments stay unevaluated).
    symtab_set_docstring("Sin",
        "Sin[z]\n"
        "\tgives the sine of z (argument in radians).\n"
        "Sin is Listable. Numeric inputs are evaluated via libm (Real) or MPFR\n"
        "(arbitrary precision); rational multiples of Pi reduce to exact values.");
    symtab_set_docstring("Cos",
        "Cos[z]\n"
        "\tgives the cosine of z (argument in radians).\n"
        "Cos is Listable. Numeric inputs route to libm / MPFR; rational\n"
        "multiples of Pi reduce to exact values.");
    symtab_set_docstring("Tan",
        "Tan[z]\n"
        "\tgives the tangent of z. Equivalent to Sin[z] / Cos[z].\n"
        "Tan is Listable. Singularities at z = Pi/2 + k Pi yield ComplexInfinity.");
    symtab_set_docstring("Cot",
        "Cot[z]\n"
        "\tgives the cotangent of z. Equivalent to Cos[z] / Sin[z].\n"
        "Cot is Listable. Singularities at z = k Pi yield ComplexInfinity.");
    symtab_set_docstring("Sec",
        "Sec[z]\n"
        "\tgives the secant of z (= 1 / Cos[z]).\n"
        "Sec is Listable. Singularities at z = Pi/2 + k Pi yield ComplexInfinity.");
    symtab_set_docstring("Csc",
        "Csc[z]\n"
        "\tgives the cosecant of z (= 1 / Sin[z]).\n"
        "Csc is Listable. Singularities at z = k Pi yield ComplexInfinity.");
    symtab_set_docstring("ArcSin",
        "ArcSin[z]\n"
        "\tgives the principal inverse sine of z, in [-Pi/2, Pi/2] for real z\n"
        "\tin [-1, 1].\n"
        "ArcSin is Listable. Branch cuts run along the real axis with |z| > 1.");
    symtab_set_docstring("ArcCos",
        "ArcCos[z]\n"
        "\tgives the principal inverse cosine of z, in [0, Pi] for real z\n"
        "\tin [-1, 1].\n"
        "ArcCos is Listable. Branch cuts run along the real axis with |z| > 1.");
    symtab_set_docstring("ArcSec",
        "ArcSec[z]\n"
        "\tgives the inverse secant of z, ArcCos[1/z]; in [0, Pi] for real |z| >= 1.\n"
        "ArcSec is Listable. The branch cut runs along the real axis between -1 and 1.");
    symtab_set_docstring("ArcCsc",
        "ArcCsc[z]\n"
        "\tgives the inverse cosecant of z, ArcSin[1/z]; in [-Pi/2, Pi/2] for real |z| >= 1.\n"
        "ArcCsc is Listable. The branch cut runs along the real axis between -1 and 1.");
    symtab_set_docstring("ArcCot",
        "ArcCot[z]\n"
        "\tgives the inverse cotangent of z, ArcTan[1/z]; in (-Pi/2, Pi/2] for real z.\n"
        "ArcCot is Listable. The branch cut runs along the imaginary axis between -I and I.");
    symtab_set_docstring("ArcTan",
        "ArcTan[z]\n"
        "\tgives the principal inverse tangent of z, in (-Pi/2, Pi/2).\n"
        "ArcTan[y, x]\n"
        "\tgives the argument of the complex number x + I y, in (-Pi, Pi]\n"
        "\t(two-argument atan2 form).\n"
        "ArcTan is Listable.");

    // Hyperbolic (Listable, NumericFunction; numeric inputs route to libm /
    // MPFR; integer / Pi-multiple arguments reduce when applicable).
    symtab_set_docstring("Sinh",
        "Sinh[z]\n"
        "\tgives the hyperbolic sine of z, (Exp[z] - Exp[-z]) / 2.\n"
        "Sinh is Listable.");
    symtab_set_docstring("Cosh",
        "Cosh[z]\n"
        "\tgives the hyperbolic cosine of z, (Exp[z] + Exp[-z]) / 2.\n"
        "Cosh is Listable.");
    symtab_set_docstring("Tanh",
        "Tanh[z]\n"
        "\tgives the hyperbolic tangent of z, Sinh[z] / Cosh[z].\n"
        "Tanh is Listable.");

    symtab_set_docstring("Coth",
        "Coth[z]\n"
        "\tgives the hyperbolic cotangent of z, Cosh[z] / Sinh[z].\n"
        "Coth is Listable.");
    symtab_set_docstring("Sech",
        "Sech[z]\n"
        "\tgives the hyperbolic secant of z, 1 / Cosh[z].\n"
        "Sech is Listable.");
    symtab_set_docstring("Csch",
        "Csch[z]\n"
        "\tgives the hyperbolic cosecant of z, 1 / Sinh[z].\n"
        "Csch is Listable.");
    symtab_set_docstring("ArcSinh",
        "ArcSinh[z]\n"
        "\tgives the inverse hyperbolic sine of z, Log[z + Sqrt[z^2 + 1]];\n"
        "\tbranch cuts along the imaginary axis outside (-I, I).\n"
        "ArcSinh is Listable.");
    symtab_set_docstring("ArcCosh",
        "ArcCosh[z]\n"
        "\tgives the inverse hyperbolic cosine of z; branch cut along the real\n"
        "\taxis to the left of 1.\n"
        "ArcCosh is Listable.");
    symtab_set_docstring("ArcTanh",
        "ArcTanh[z]\n"
        "\tgives the inverse hyperbolic tangent of z, (Log[1 + z] - Log[1 - z])/2;\n"
        "\tbranch cuts along the real axis outside (-1, 1).\n"
        "ArcTanh is Listable.");
    symtab_set_docstring("ArcCoth",
        "ArcCoth[z]\n"
        "\tgives the inverse hyperbolic cotangent of z, ArcTanh[1/z];\n"
        "\tbranch cut along the real axis on [-1, 1].\n"
        "ArcCoth is Listable.");
    symtab_set_docstring("ArcSech",
        "ArcSech[z]\n"
        "\tgives the inverse hyperbolic secant of z, ArcCosh[1/z].\n"
        "ArcSech is Listable.");
    symtab_set_docstring("ArcCsch",
        "ArcCsch[z]\n"
        "\tgives the inverse hyperbolic cosecant of z, ArcSinh[1/z].\n"
        "ArcCsch is Listable.");

    // Log/Exp
    symtab_set_docstring("Log",
        "Log[z]\n"
        "\tgives the principal natural logarithm of z, with branch cut along\n"
        "\tthe negative real axis.\n"
        "Log[b, z]\n"
        "\tgives the logarithm to base b, i.e. Log[z] / Log[b].\n"
        "Log is Listable. Log[1] = 0, Log[E] = 1, Log[E^n] = n for real numeric n\n"
        "(Log[E^x] stays for symbolic x).\n"
        "Numeric inputs route to libm / MPFR; negative reals yield I Pi + Log[|z|].");
    symtab_set_docstring("Log10",
        "Log10[z]\n"
        "\tgives the base-10 logarithm of z, Log[10, z] = Log[z] / Log[10].\n"
        "Exact powers of 10 give exact results (Log10[1000] = 3); a symbolic z\n"
        "gives Log[z]/Log[10]. Listable; maps packed arrays and compiles.");
    symtab_set_docstring("Log2",
        "Log2[z]\n"
        "\tThe base-2 logarithm of z, Log[2, z] = Log[z]/Log[2].\n"
        "\tExact powers of 2 give integers (Log2[2^1000] = 1000, Log2[1/8] = -3); other exact or symbolic\n"
        "\tz gives Log[z]/Log[2]. Log2[Infinity] = Log2[ComplexInfinity] = Infinity.\n"
        "\tA positive machine real uses log2 itself, so Log2[8.] is exactly 3.; negative reals give\n"
        "\tcomplex values. Packed arrays, NDArray and Compile share that kernel. Listable, NumericFunction.");
    symtab_set_docstring("Exp",
        "Exp[z]\n"
        "\tgives the exponential E^z.\n"
        "Exp is Listable. Exp[0] = 1, Exp[Log[x]] -> x, Exp[I Pi] = -1.\n"
        "Numeric inputs route to libm / MPFR.");

    // Trig simplification / conversion
    symtab_set_docstring("TrigToExp",
        "TrigToExp[expr]\n\trewrites circular and hyperbolic trigonometric functions (and their\n\tinverses) in expr in terms of exponentials and logarithms.");
    symtab_set_docstring("ExpToTrig",
        "ExpToTrig[expr]\n\trewrites exponentials and logarithms in expr in terms of circular and\n\thyperbolic trigonometric functions when possible.");
    symtab_set_docstring("ComplexExpand",
        "ComplexExpand[expr]\n\texpands expr assuming that all variables are real.\n"
        "ComplexExpand[expr, {x1, x2, ...}]\n\texpands expr assuming that variables "
        "matching any of the xi are complex; the xi may be patterns.\n"
        "\tComplexExpand rewrites expr into explicit real and imaginary parts, "
        "propagating through Plus, Times, Power, Exp, Log, the circular and "
        "hyperbolic functions and their inverses, and the "
        "Re/Im/Abs/Arg/Conjugate/Sign/ReIm heads.\n"
        "\tThe option TargetFunctions -> {Re, Im} (default), {Abs, Arg}, or "
        "Conjugate chooses the output basis.\n"
        "\tComplexExpand automatically threads over lists, equations, "
        "inequalities, and logic functions.");
    symtab_set_docstring("TrigExpand",
        "TrigExpand[expr]\n\texpands out trigonometric functions in expr.\n\tTrigExpand operates on both circular and hyperbolic functions.\n\tTrigExpand splits up sums and integer multiples that appear in arguments of\n\ttrigonometric functions, and then expands out products of trigonometric\n\tfunctions into sums of powers, using trigonometric identities when possible.\n\tTrigExpand automatically threads over lists, as well as equations,\n\tinequalities, and logic functions.");
    symtab_set_docstring("TrigFactor",
        "TrigFactor[expr]\n\tfactors trigonometric functions in expr.\n\tTrigFactor operates on both circular and hyperbolic functions.\n\tTrigFactor factors polynomials in trigonometric functions and collapses\n\tPythagorean, angle-addition, and double-angle identities where possible,\n\tbroadly acting as the inverse of TrigExpand.\n\tTrigFactor automatically threads over lists, as well as equations,\n\tinequalities, and logic functions.");
    symtab_set_docstring("TrigReduce",
        "TrigReduce[expr]\n"
        "\trewrites products and powers of trigonometric functions in expr in\n"
        "\tterms of trigonometric functions with combined arguments.\n"
        "TrigReduce operates on both circular and hyperbolic functions; given a\n"
        "trigonometric polynomial it typically yields a linear expression\n"
        "involving trigonometric functions with more complicated arguments\n"
        "(broadly the inverse of TrigExpand).\n"
        "TrigReduce automatically threads over lists, equations, inequalities,\n"
        "and logic functions.");

    // Piecewise / Rounding
    symtab_set_docstring("Floor",
        "Floor[x]\n"
        "\tgives the greatest integer less than or equal to x.\n"
        "Floor[x, a]\n"
        "\tgives the greatest multiple of a less than or equal to x.\n"
        "Floor is Listable. Exact (Integer / BigInt / Rational) inputs return\n"
        "exact integers; Real / MPFR inputs are rounded toward -Infinity at\n"
        "the input precision; symbolic inputs stay unevaluated.");
    symtab_set_docstring("Ceiling",
        "Ceiling[x]\n"
        "\tgives the smallest integer greater than or equal to x.\n"
        "Ceiling[x, a]\n"
        "\tgives the smallest multiple of a greater than or equal to x.\n"
        "Ceiling is Listable. Exact inputs return exact integers; Real / MPFR\n"
        "inputs are rounded toward +Infinity at the input precision.");
    symtab_set_docstring("ContinuedFraction",
        "ContinuedFraction[x, n] gives the first n terms of the continued-fraction expansion of x, "
        "the list {a1, a2, ...} standing for a1 + 1/(a2 + 1/(a3 + ...)); truncating it gives the "
        "convergents, the best rational approximations to x.\n"
        "ContinuedFraction[x]\n"
        "\tgives all terms determinable from the precision of x.\n"
        "Exact rationals give a finite (canonical, last term >= 2) expansion.  For Sqrt[d] with d a "
        "non-square integer the no-count form returns {a1, ..., {b1, ...}}, the bracketed block "
        "repeating cyclically -- every quadratic irrational is eventually periodic (Lagrange).  "
        "Inexact Real / MPFR inputs yield terms only as far as the precision determines them.  "
        "ContinuedFraction is Listable.");
    symtab_set_docstring("Convergents",
        "Convergents[{a0, a1, ..., an}] gives the convergents p_k/q_k of the continued fraction with "
        "those terms, from p_k = a_k p_(k-1) + p_(k-2) and q_k = a_k q_(k-1) + q_(k-2) with numerator "
        "and denominator expanded; the terms may be symbolic.\n"
        "Convergents[x] gives the convergents of ContinuedFraction[x] for a rational or inexact x.\n"
        "Convergents[x, n] gives the first n (of the first n terms of a list).\n"
        "A periodic expansion has no finite list and stays unevaluated.");
    symtab_set_docstring("FromContinuedFraction",
        "FromContinuedFraction[{a1, a2, ..., an}] reconstructs a1 + 1/(a2 + 1/(a3 + ... + 1/an)), the "
        "convergent of a continued fraction, in nested (un-expanded) form; the inverse of "
        "ContinuedFraction.\n"
        "FromContinuedFraction[{a1, ..., am, {b1, ..., bk}}]\n"
        "\tgives the exact quadratic irrational whose continued-fraction terms\n"
        "\tbegin with the ai then cycle through the bi forever; all ai and bi\n"
        "\tmust be integers. FromContinuedFraction[{}] is 0.  The terms may be\n"
        "\tsymbolic.");
    symtab_set_docstring("Round",
        "Round[x]\n"
        "\trounds x to the nearest integer, breaking ties to the nearest even\n"
        "\tinteger (banker's rounding).\n"
        "Round[x, a]\n"
        "\trounds x to the nearest multiple of a.\n"
        "Round is Listable. Exact inputs return exact integers; Real / MPFR\n"
        "inputs round at the input precision.");
    symtab_set_docstring("IntegerPart",
        "IntegerPart[x]\n"
        "\tgives the integer part of x, truncated toward zero, so that\n"
        "\tIntegerPart[2.7] is 2 and IntegerPart[-2.7] is -2.\n"
        "IntegerPart is Listable. Exact (Integer / BigInt / Rational) inputs\n"
        "return exact integers; Real / MPFR inputs are truncated at the input\n"
        "precision; symbolic inputs stay unevaluated. It satisfies\n"
        "IntegerPart[x] + FractionalPart[x] == x.");
    symtab_set_docstring("FractionalPart",
        "FractionalPart[x]\n"
        "\tgives the fractional part x - IntegerPart[x], carrying the sign of\n"
        "\tx, so that FractionalPart[2.7] is 0.7 and FractionalPart[-2.7] is\n"
        "\t-0.7.\n"
        "FractionalPart is Listable and preserves the precision of x. Exact\n"
        "inputs stay exact; symbolic inputs stay unevaluated.");
    symtab_set_docstring("UnitStep",
        "UnitStep[x]\n"
        "\tgives 0 for x < 0 and 1 for x >= 0 (the value at 0 is 1).\n"
        "UnitStep[x1, x2, ...]\n"
        "\tgives 1 only when none of the xi are negative, otherwise 0.\n"
        "UnitStep[] is 1. The result is always exact. Exact symbolic real\n"
        "arguments are resolved by numerical certification; non-real or\n"
        "unresolved arguments are left unevaluated. UnitStep is Listable and\n"
        "Orderless.");
    symtab_set_docstring("Ramp",
        "Ramp[x]\n"
        "\tgives x for x >= 0 and 0 for x < 0 -- the positive part of x, and\n"
        "\tthe standard spelling of a rectified linear unit.\n"
        "\n"
        "The zero returned for a negative argument carries the argument's own\n"
        "exactness: Ramp[-1.] is 0. and Ramp[-3] is the exact 0, so a Real\n"
        "list maps to a Real list and an integer list to an integer one.\n"
        "Non-real arguments, and symbolic ones whose sign cannot be decided,\n"
        "are left unevaluated. Ramp is Listable and a NumericFunction.");
    symtab_set_docstring("UnitBox",
        "UnitBox[x]\n"
        "\tgives 1 for -1/2 <= x <= 1/2 and 0 otherwise -- the rectangular\n"
        "\tpulse (box) function, closed at both endpoints.\n"
        "The result is always exact. Exact symbolic real arguments are resolved\n"
        "by the same numerical certification UnitStep and Ramp use; non-real or\n"
        "unresolved arguments are left unevaluated. UnitBox is Listable.");
    symtab_set_docstring("UnitTriangle",
        "UnitTriangle[x]\n"
        "\tgives the triangle pulse Max[0, 1 - Abs[x]]: 1 at 0, falling linearly\n"
        "\tto 0 at x = -1 and x = 1, and 0 outside.\n"
        "UnitTriangle[x1, x2, ...]\n"
        "\tgives the product of UnitTriangle[xi].\n"
        "The value carries the argument's exactness (UnitTriangle[1/2] is 1/2,\n"
        "UnitTriangle[0.25] is 0.75). Non-real or undecidable arguments are left\n"
        "unevaluated. Listable, NumericFunction, Orderless.");
    symtab_set_docstring("HeavisideLambda",
        "HeavisideLambda[x]\n"
        "\tgives the triangle distribution Max[0, 1 - Abs[x]], the same function\n"
        "\tas UnitTriangle (continuous, so it has a value everywhere).\n"
        "HeavisideLambda[x1, x2, ...]\n"
        "\tgives the product of HeavisideLambda[xi].\n"
        "Listable, NumericFunction, Orderless.");
    symtab_set_docstring("HeavisidePi",
        "HeavisidePi[x]\n"
        "\tgives the box distribution: 1 for Abs[x] < 1/2 and 0 for Abs[x] > 1/2.\n"
        "\tAt the jump points x = -1/2 and x = 1/2 it has no value and is left\n"
        "\tunevaluated (UnitBox is the closed box that is 1 there).\n"
        "HeavisidePi[x1, x2, ...]\n"
        "\tgives the product of HeavisidePi[xi].\n"
        "The result is the exact Integer 0 or 1. Listable, NumericFunction,\n"
        "Orderless.");
    symtab_set_docstring("Unitize",
        "Unitize[x]\n"
        "\tgives 0 when x is zero and 1 when x is any other number.\n"
        "Unitize[x, dx]\n"
        "\tgives 0 when Abs[x] < dx and 1 otherwise; dx must be a positive\n"
        "\treal (Unitize::post otherwise).\n"
        "The result is always the exact Integer 0 or 1, for exact, machine,\n"
        "arbitrary-precision and complex x alike. Closed-form numeric x (Pi,\n"
        "Sqrt[2] - ...) is decided by an exact or certified numeric zero test;\n"
        "symbolic or undecidable x is left unevaluated. Unitize is Listable;\n"
        "a packed or NDArray argument maps to a packed Integer array.");
    symtab_set_docstring("Chop",
        "Chop[expr]\n"
        "\treplaces approximate real numbers in expr that are close to zero\n"
        "\tby the exact integer 0.\n"
        "Chop[expr, delta]\n"
        "\treplaces numbers smaller in absolute magnitude than delta by 0.\n"
        "\tdelta is any real number: 10^-6, 1/1000, 1.*^-8, Pi/10^6, ...\n"
        "\n"
        "The default tolerance is 10^-10. Chop walks the entire expression\n"
        "tree, so small real-valued subterms inside arbitrary heads, lists,\n"
        "and held forms are all chopped. Exact numbers -- integers, bigints,\n"
        "rationals, and symbolic constants -- pass through untouched.\n"
        "\n"
        "For machine complex numbers Complex[re, im] whose real and imaginary\n"
        "parts are both machine reals: if only the imaginary part is below\n"
        "tolerance the whole Complex wrapper is dropped and the real part\n"
        "is returned; if only the real part is below tolerance the result\n"
        "is Complex[0., im], preserving the machine-complex shape with a\n"
        "machine zero. If both parts are below tolerance the result is the\n"
        "exact integer 0.");
    symtab_set_docstring("Clip",
        "Clip[x]\n"
        "\tgives x clipped to be between -1 and +1.\n"
        "Clip[x, {min, max}]\n"
        "\tgives x for min <= x <= max, min for x < min, and max for x > max.\n"
        "Clip[x, {min, max}, {vmin, vmax}]\n"
        "\tgives vmin for x < min and vmax for x > max.\n"
        "\n"
        "Clip threads over lists in its first argument and works at machine\n"
        "or arbitrary precision (via N). Symbolic constants such as Pi are\n"
        "numericalized only to decide which side of the interval x lies on;\n"
        "the original symbolic x is returned unchanged when min <= x <= max.\n"
        "\n"
        "Infinity and -Infinity are clipped to the upper and lower\n"
        "replacement values respectively. Clip is not defined for non-real\n"
        "complex values: Clip::ncompl is issued and the call is returned\n"
        "unevaluated. Clip[a] for an otherwise undetermined a also stays\n"
        "unevaluated so user-supplied rules can intercept it.");

    // Calculus
    symtab_set_docstring("D", "D[f, x] gives the partial derivative of f with respect to x.\nD[f, {x, n}] gives the nth partial derivative.\nD[f, x, y, ...] gives the mixed derivative.\nD[f, x, NonConstants -> {y, ...}] treats the listed symbols as implicit functions of x.\nDistributes over Equal: D[a == b, x] gives D[a, x] == D[b, x].");
    symtab_set_docstring("Dt", "Dt[f] gives the total derivative of f.\nDt[f, x] gives the total derivative of f with respect to x.\nDt[f, {x, n}] gives the nth total derivative.");
    symtab_set_docstring("DSolve",
        "DSolve[eqn, y, x] solves a differential equation for the function y with\n"
        "independent variable x, returning {{y -> Function[{x}, ...]}}.\n"
        "DSolve[eqn, y[x], x] returns {{y[x] -> expr}} with the solution as an\n"
        "expression in x.\n"
        "DSolve[{eqn1, ...}, {y1, ...}, x] solves a system; DSolve[eqn, u, {x, y}]\n"
        "solves a partial differential equation.\n"
        "Initial/boundary conditions are given as equations at points, e.g.\n"
        "y[0] == a, y'[x0] == b; DSolve fits the generated constants C[k] to them.\n"
        "Every returned branch is verified by back-substitution before it is kept.\n"
        "An automatic DSolve returns only solutions: never a truncated series and\n"
        "never a relation still carrying a derivative of the unknown (those come\n"
        "only from an explicitly pinned series or first-integral Method).\n"
        "\n"
        "DSolve is a cascade polyalgorithm: DSolve[eqn, y, x, Method -> \"<Name>\"]\n"
        "dispatches directly to one method (strict, no fallback), and every method is\n"
        "also callable on its own as DSolve`<Name>[...] with its own ?-documentation.\n"
        "Methods (tried roughly in this order):\n"
        "\n"
        "First order:\n"
        "  Quadrature              y^(n)[x] == f(x): integrate n times.\n"
        "  LinearFirstOrder        y'[x] + p y == q: integrating factor.\n"
        "  Separable               y'[x] == g(x)h(y).\n"
        "  Bernoulli               y'[x] == A y[x] + B y^n[x].\n"
        "  Homogeneous             y'[x] == F(y[x]/x).\n"
        "  Exact                   M + N y'[x] == 0, M_y == N_x (+ mu(x)/mu(y) factor search).\n"
        "  Clairaut                y[x] == x y'[x] + f(y'[x]) (+ singular envelope).\n"
        "  Riccati                 y'[x] == q0 + q1 y[x] + q2 y[x]^2: linearize to 2nd-order.\n"
        "  Lagrange                y == x phi(y'[x]) + psi(y'[x]) (parametric solution).\n"
        "  Chini                   y'[x] == f y[x]^n + g y[x] + h (reducible-to-autonomous).\n"
        "  Abel                    y'[x] == f3 y[x]^3 + f2 y[x]^2 + f1 y[x] + f0.\n"
        "  FirstOrderSubstitution  y'[x] == F(a x + b y[x] + c).\n"
        "  Factorable              factor in y'[x], solve each factor.\n"
        "  NthAlgebraic            algebraic in the top derivative.\n"
        "  AlmostLinear            f(x)g(y[x])y'[x] + k(x)l(y[x]) + m(x) == 0.\n"
        "  LinearCoefficients      y'[x] == (a1 x + b1 y[x] + c1)/(a2 x + b2 y[x] + c2).\n"
        "  SeparableReduced        x y'[x]/y == G(x^n y[x]).\n"
        "  LieSymmetry (LieGroup)  heuristic Lie point-symmetry backstop.\n"
        "Linear constant-coefficient:\n"
        "  LinearConstantCoefficients   any order, homogeneous + inhomogeneous.\n"
        "  UndeterminedCoefficients     tidy particular for poly/exp/sinusoid forcing.\n"
        "Linear variable-coefficient / 2nd order:\n"
        "  EulerCauchy             a_n x^n y[x]^(n) + ... == g.\n"
        "  ExactODE                higher-order exact linear equation.\n"
        "  NormalForm              y''[x] + P y'[x] + Q y[x] -> z'' == r z (Kovacic prerequisite).\n"
        "  SpecialFunctionForm     Airy/Bessel/Kummer/Gauss recognizers.\n"
        "  Kovacic                 Liouvillian solutions of z''==r z.\n"
        "  FrobeniusSeries         series about a regular singular point (pinned-only).\n"
        "  PowerSeries             series about an ordinary point (pinned-only).\n"
        "  FirstOrderPowerSeries   order-1 power series (pinned-only).\n"
        "  OperatorFactor (DFactor)  factor a linear operator into first-order factors.\n"
        "Nonlinear higher-order:\n"
        "  ReductionOfOrder        y''[x] == F(x,y'[x]) (missing y).\n"
        "  AutonomousReduction     y''[x] == f(y[x],y'[x]) (missing x).\n"
        "  Liouville               y''[x] + g(y[x]) y'[x]^2 + h(x) y'[x] == 0.\n"
        "  ReducibleFirstIntegral  first integral R(x,y,y') == C[1] (pinned-only).\n"
        "Systems (nfun>1):\n"
        "  DecoupleSystem          each equation involves one function.\n"
        "  TriangularSystem        dependency graph is a DAG.\n"
        "  LinearFirstOrderSystem  Y'==A Y+b(x), any constant A (Jordan e^{Ax}).\n"
        "First-order PDE:\n"
        "  PDELinearFirstOrder     a u_{v1}+b u_{v2}+c u==f (characteristics).\n"
        "\n"
        "Options: GeneratedParameters (constant head, default C), Assumptions, Method,\n"
        "IncludeSingularSolutions.  Attributes: Protected.");
    symtab_set_docstring("Derivative",
        "f' represents the derivative of a function f of one argument.\n"
        "Derivative[n1, n2, ...][f] is the general form, representing a function\n"
        "obtained from f by differentiating n1 times with respect to the first\n"
        "argument, n2 times with respect to the second argument, and so on.\n"
        "\n"
        "f' is equivalent to Derivative[1][f]; f'' evaluates to Derivative[2][f].\n"
        "Derivative is a functional operator acting on functions to give derivative\n"
        "functions. Derivative is generated when D is applied to functions whose\n"
        "derivatives the system does not know.\n"
        "\n"
        "Mathilda attempts to convert Derivative[n1,...,nm][f] to a pure function.\n"
        "When f is a symbol carrying DownValues, the evaluator rewrites the head\n"
        "as Function[{t1,...,tm}, f[t1,...,tm]] with the rule expanded into the\n"
        "body, then differentiates that pure function. If no DownValue matches,\n"
        "the original Derivative form is returned.\n"
        "\n"
        "Attributes: NHoldAll (not Protected: rules such as Derivative[1][f] = g\n"
        "may be attached).");

    // Control Flow
    symtab_set_docstring("Do",
        "Do[expr, n] evaluates expr n times.\n"
        "Do[expr, {i, imax}] evaluates expr with i successively taking on values 1 through imax.\n"
        "Do[expr, {i, imin, imax}] starts with i = imin.\n"
        "Do[expr, {i, imin, imax, di}] uses steps di.\n"
        "Do[expr, {i, {i1, i2, ...}}] uses the successive values i1, i2, ....\n"
        "Do[expr, {n}] evaluates expr n times with no iteration variable.\n"
        "Do[expr, iter1, iter2, ...] iterates over multiple variables, with the rightmost varying fastest.\n"
        "Do has attribute HoldAll: expr and the iterator specifications are held unevaluated until each iteration.\n"
        "Break[] inside expr exits the Do (all of a multi-iterator Do).\n"
        "Continue[] inside expr skips the rest of expr and proceeds to the next iteration.\n"
        "Return[v] inside expr exits the Do (all of a multi-iterator Do), which then gives v; "
        "it does not leave the enclosing function. Otherwise Do returns Null.");
    symtab_set_docstring("For",
        "For[start, test, incr, body] executes start, then repeatedly evaluates body and incr until test fails to give True.\n"
        "For[start, test, incr] runs with an empty body, useful when incr or test carries the side-effect.\n"
        "For has attribute HoldAll: start, test, incr, and body are all held unevaluated until For drives them.\n"
        "Break[] inside body exits the loop.\n"
        "Continue[] inside body skips the rest of body and re-evaluates incr then test.\n"
        "Return[v] inside body stops the loop and leaves the enclosing function with v; "
        "Return[v, For] leaves only the For, which then gives v. Otherwise For returns Null.");
    symtab_set_docstring("While",
        "While[test, body] evaluates test, then body, repeatedly, until test first fails to give True.\n"
        "While[test] does the loop with a Null body, which is useful when test has side-effects.\n"
        "While has attribute HoldAll.\n"
        "Break[] inside body exits the loop.\n"
        "Continue[] inside body skips the rest of body and re-evaluates test.\n"
        "Return[v] inside body stops the loop and leaves the enclosing function with v; "
        "Return[v, While] leaves only the While, which then gives v. Otherwise While returns Null.");
    symtab_set_docstring("Break",
        "Break[] exits the nearest enclosing Do, For, or While loop.\n"
        "After Break[], the enclosing loop returns Null.\n"
        "Break[] takes effect as soon as it is evaluated.\n"
        "Break has attribute Protected.");
    symtab_set_docstring("Continue",
        "Continue[] proceeds to the next iteration of the nearest enclosing Do, For, or While loop.\n"
        "Continue[] skips the remainder of the current loop body.\n"
        "Continue[] takes effect as soon as it is evaluated.\n"
        "Continue has attribute Protected.");
    symtab_set_docstring("If",
        "If[cond, t]\n"
        "\tgives t if cond evaluates to True; gives Null otherwise.\n"
        "If[cond, t, f]\n"
        "\tgives t if cond is True, f if False, and is left unevaluated\n"
        "\tif cond is neither.\n"
        "If[cond, t, f, u]\n"
        "\talso supplies u as the result when cond is neither True nor False.\n"
        "If has attribute HoldRest: only the branch chosen by cond is evaluated.");
    symtab_set_docstring("Which",
        "Which[test1, value1, test2, value2, ...]\n"
        "\tevaluates each test_i in turn, returning the corresponding value_i\n"
        "\tfor the first test that yields True.\n"
        "Which has attribute HoldAll, so the tests and values are not\n"
        "evaluated until Which examines them.\n"
        "If a test evaluates to neither True nor False, a Which object\n"
        "containing that test (in evaluated form) and the remaining\n"
        "elements is returned unevaluated.\n"
        "If all tests evaluate to False (or no tests are supplied), Which\n"
        "returns Null.\n"
        "Use True as the final test to supply a default value.");
    symtab_set_docstring("Switch",
        "Switch[expr, form_1, value_1, form_2, value_2, ...]\n"
        "\tevaluates expr, then compares it with each of the form_i in turn,\n"
        "\tevaluating and returning the value_i corresponding to the first\n"
        "\tmatch found.\n"
        "Only the value_i corresponding to the first form_i that matches\n"
        "expr is evaluated. Each form_i is itself evaluated only when the\n"
        "match is tried.\n"
        "If the last form_i is the pattern _, then the corresponding\n"
        "value_i is always returned if this case is reached -- it acts as\n"
        "a default branch.\n"
        "If none of the form_i match expr, the Switch is returned\n"
        "unevaluated.\n"
        "Switch has attribute HoldRest, so the form/value pairs are not\n"
        "evaluated until Switch examines them.\n"
        "Break, Return, and Throw inside the chosen value behave as they\n"
        "do in any other held context.");
    symtab_set_docstring("InterpolatingFunction",
        "InterpolatingFunction[domain, table]\n"
        "\trepresents an approximate function whose values are found by\n"
        "\tinterpolation. domain is {{x1min, x1max}, ...} with one interval\n"
        "\tper dimension; table is a list of {coord, value} data points on a\n"
        "\tfull tensor grid (coord is a scalar for 1-D, an {x1, ..., xm} list\n"
        "\tfor m-D).\n"
        "InterpolatingFunction[...][x1, ..., xm]\n"
        "\tgives the interpolated value using tensor-product piecewise-\n"
        "\tpolynomial (default order 3) interpolation. Arguments outside the\n"
        "\tdomain are extrapolated with a warning.\n"
        "Derivative[d1, ..., dm][InterpolatingFunction[...]]\n"
        "\tgives an InterpolatingFunction for the mixed partial derivative.\n"
        "InterpolatingFunction[...][\"prop\"] gives a property: \"Domain\",\n"
        "\t\"Coordinates\", \"Grid\", \"ValuesOnGrid\", \"InterpolationOrder\",\n"
        "\t\"Properties\".\n"
        "In standard output only the domain is shown; the rest is <>.");
    symtab_set_docstring("Interpolation",
        "Interpolation[data]\n"
        "\tconstructs an InterpolatingFunction that interpolates data, given\n"
        "\tas {f1, f2, ...} (values at x = 1, 2, ...), {{x1, f1}, ...} (values\n"
        "\tat given abscissae), or {{{x1, y1, ...}, f1}, ...} (an m-D tensor\n"
        "\tgrid).\n"
        "Interpolation[data, x]\n"
        "\tbuilds the interpolating function and evaluates it at x (a number,\n"
        "\tor a coordinate list in m-D).\n"
        "Interpolation[{{{x1,...}, f1, df1, ddf1, ...}, ...}]\n"
        "\treproduces supplied derivatives at the nodes (df = gradient, ddf =\n"
        "\tHessian, ...) by tensor-product Hermite interpolation.\n"
        "Interpolation[data, InterpolationOrder -> n]\n"
        "\tuses piecewise-polynomial pieces of degree n (default 3; 0 gives a\n"
        "\tpiecewise-constant and 1 a piecewise-linear interpolant).\n"
        "Interpolation[data, Method -> m]\n"
        "\tselects \"Spline\" (natural/cyclic cubic spline) or \"Hermite\"\n"
        "\t(piecewise cubic Hermite with estimated slopes).\n"
        "Interpolation[data, PeriodicInterpolation -> True]\n"
        "\tbuilds a periodic interpolant (period = the data span; the data must\n"
        "\trepeat its first sample at the last). A per-dimension {True, False}\n"
        "\tlist selects periodicity per axis.\n"
        "Vector- or array-valued samples (f_i a list) are interpolated\n"
        "component-wise and return an array of the same shape.\n"
        "Works at machine or arbitrary (MPFR) precision, matching the data.");
    symtab_set_docstring("ListInterpolation",
        "ListInterpolation[array]\n"
        "\tconstructs an InterpolatingFunction interpolating the values in\n"
        "\tarray, taken to lie on a regular grid at integer positions 1, 2, ...\n"
        "\tin each direction. array may be nested to any depth; the nesting\n"
        "\tdepth is the number of dimensions.\n"
        "ListInterpolation[array, {{xmin, xmax}, {ymin, ymax}, ...}]\n"
        "\tplaces the grid lines equally spaced across the given interval in\n"
        "\teach direction (one {min, max} pair per dimension).\n"
        "ListInterpolation[array, {{x1, x2, ...}, ...}]\n"
        "\tuses explicit lists of grid-line positions in each direction.\n"
        "ListInterpolation[array, ..., InterpolationOrder -> n]\n"
        "\tsets the piecewise-polynomial degree (default 3; 0 constant, 1\n"
        "\tlinear); Method -> \"Spline\" | \"Hermite\" selects the method and\n"
        "\tPeriodicInterpolation -> True builds a periodic interpolant.\n"
        "A fast path for List, packed, and NDArray value tensors; works at\n"
        "machine or arbitrary (MPFR) precision, matching the data.");
    symtab_set_docstring("InterpolatingPolynomial",
        "InterpolatingPolynomial[{f1, f2, ...}, x]\n"
        "\tgives the single polynomial in x reproducing the values fi at\n"
        "\tx = 1, 2, ..., in nested (Horner) form. With n values the degree is\n"
        "\tn-1.\n"
        "InterpolatingPolynomial[{{x1, f1}, {x2, f2}, ...}, x]\n"
        "\tinterpolates the values fi at the abscissae xi (arbitrary real,\n"
        "\tcomplex, or -- in 1-D -- symbolic).\n"
        "InterpolatingPolynomial[{{{x1, y1, ...}, f1}, ...}, {x, y, ...}]\n"
        "\tgives the multidimensional interpolating polynomial of lowest total\n"
        "\tdegree.\n"
        "InterpolatingPolynomial[{{xi, fi, dfi, ...}, ...}, x]\n"
        "\treproduces derivatives as well as values (the n-th derivative in m-D\n"
        "\tis a tensor shaped like D[f, {{x, ...}, n}]).\n"
        "A value or derivative given as Automatic is filled in from the other\n"
        "conditions. The option Modulus -> n finds the polynomial over the\n"
        "integers modulo n. Exact data give an exact polynomial.");
    symtab_set_docstring("Piecewise",
        "Piecewise[{{val_1, cond_1}, {val_2, cond_2}, ...}]\n"
        "\trepresents a piecewise function with values val_i in the regions\n"
        "\tdefined by the conditions cond_i.\n"
        "Piecewise[{{val_1, cond_1}, ...}, val]\n"
        "\tuses the default value val if none of the cond_i apply. The\n"
        "\tdefault for val is 0.\n"
        "\n"
        "The cond_i are evaluated in turn until one yields True. If all\n"
        "preceding cond_i yield False, the corresponding val_i of the\n"
        "first True cond_i is returned. If any preceding cond_i does not\n"
        "literally yield False, the Piecewise expression is returned in\n"
        "symbolic form.\n"
        "\n"
        "Only those val_i explicitly included in the returned form are\n"
        "evaluated (Piecewise has attribute HoldAll). Pairs of the form\n"
        "{val_i, False} are dropped, and all clauses after the first\n"
        "{val_i, True} are dropped together with the default value.\n"
        "Consecutive clauses with structurally identical values are\n"
        "merged: their conditions are combined with Or.\n"
        "\n"
        "Piecewise[conds] automatically evaluates to Piecewise[conds, 0].");
    symtab_set_docstring("TrueQ", "TrueQ[expr] yields True if expr is True, and False otherwise.");
    symtab_set_docstring("Boole",
        "Boole[expr]\n"
        "\tyields 1 if expr is True and 0 if it is False.\n"
        "Boole is also known as the Iverson bracket, indicator function, and characteristic function.\n"
        "Boole is typically used to express integrals and sums over regions given by logical combinations of predicates, and as a dummy-variable encoding for categorical variables in statistics.\n"
        "Boole[expr] remains unchanged if expr is neither True nor False.\n"
        "Boole[expr] is effectively equivalent to If[expr, 1, 0].\n"
        "Boole has attributes {Listable, Protected}, so Boole[{e1, e2, ...}] automatically threads to {Boole[e1], Boole[e2], ...}.");
    symtab_set_docstring("ConditionalExpression",
        "ConditionalExpression[expr, cond]\n"
        "\tis a symbolic construct that represents expr when cond is True.\n"
        "ConditionalExpression[expr, True] evaluates to expr.\n"
        "ConditionalExpression[expr, False] evaluates to Undefined.\n"
        "Nested forms collapse: ConditionalExpression[ConditionalExpression[e, c1], c2] evaluates to ConditionalExpression[e, c1 && c2].\n"
        "ConditionalExpression has attribute Protected.");
    symtab_set_docstring("Evaluate", "Evaluate[expr]\n\tcauses expr to be evaluated even if it appears as the argument of a function whose attributes specify that it should be held unevaluated.\nEvaluate only overrides HoldFirst, HoldRest, and HoldAll attributes when it appears directly as the head of the function argument that would otherwise be held.\nEvaluate does not override HoldAllComplete.\nEvaluate with other than one argument reduces to Sequence: Evaluate[] gives Sequence[] and Evaluate[a, b] gives Sequence[a, b].");
    symtab_set_docstring("ReleaseHold", "ReleaseHold[expr]\n\tremoves Hold, HoldForm, HoldPattern, and HoldComplete in expr.\nReleaseHold removes only one layer of Hold etc.; it does not remove inner occurrences in nested Hold etc. functions.");
    symtab_set_docstring("HoldPattern",
        "HoldPattern[expr]\n"
        "\tis equivalent to expr for pattern matching, but maintains expr in an unevaluated form.\n"
        "HoldPattern has attributes {HoldAll, Protected}.\n"
        "The left-hand sides of rules and assignments are normally evaluated before being used for matching; wrap the LHS in HoldPattern to stop that evaluation (e.g. HoldPattern[_+_] -> 0 matches any two-term sum, whereas _+_ -> 0 would match a pattern simplified by Plus before the rule is applied).\n"
        "HoldPattern is removed by one layer of ReleaseHold.");
    symtab_set_docstring("Literal",
        "Literal[expr]\n"
        "\tis an obsolete synonym of HoldPattern: equivalent to expr for pattern matching, with expr kept unevaluated.\n"
        "Literal is a distinct symbol -- it prints as Literal, and ReleaseHold does not remove it -- but every pattern consumer (rules, assignments, ReplaceAll, Cases, MatchQ) treats it exactly as HoldPattern.\n"
        "Literal has attributes {HoldAll, Protected}. New code should use HoldPattern.");
    symtab_set_docstring("Unevaluated",
        "Unevaluated[expr]\n"
        "\trepresents the unevaluated form of expr when it appears as the argument to a function.\n"
        "f[Unevaluated[expr]] effectively works by temporarily holding that argument, then evaluating f[expr] with the wrapper removed.\n"
        "The wrapper is NOT removed when the argument is held (e.g. when f has HoldAll, HoldFirst, or HoldRest applies) or when f has attribute HoldAllComplete.\n"
        "Sequence expressions directly inside Unevaluated are NOT flattened: Length[Unevaluated[Sequence[a, b]]] gives 2.\n"
        "Unevaluated has attributes {HoldAllComplete, Protected}, so its own argument is itself protected from evaluation, Sequence flattening, and wrapper stripping.");
    symtab_set_docstring("Hold",
        "Hold[expr]\n"
        "\tmaintains expr in an unevaluated form.\n"
        "Hold has attribute HoldAll: its arguments are not evaluated.\n"
        "Evaluate[expr] inside Hold overrides the hold and evaluates expr once.\n"
        "Sequence expressions inside Hold are flattened; use HoldComplete to prevent this.");
    symtab_set_docstring("HoldComplete",
        "HoldComplete[expr]\n"
        "\tshields expr completely from evaluation.\n"
        "HoldComplete has attribute HoldAllComplete: it prevents argument evaluation, Sequence flattening, Unevaluated stripping, and Evaluate from firing.\n"
        "Substitution (via ReplaceAll, etc.) still happens inside HoldComplete.\n"
        "HoldComplete is removed by one level of ReleaseHold.");
    symtab_set_docstring("HoldAllComplete",
        "HoldAllComplete\n"
        "\tis an attribute which specifies that all arguments to a function are not to be modified or looked at in any way in the process of evaluation.\n"
        "HoldAllComplete prevents argument evaluation, Sequence flattening inside arguments, Unevaluated wrapper stripping, and application of Evaluate.\n"
        "Evaluate cannot override HoldAllComplete.");
    symtab_set_docstring("HoldAll",
        "HoldAll\n"
        "\tis an attribute that specifies that all arguments to a function are to be maintained in an unevaluated form.\n"
        "You can use Evaluate to evaluate the arguments of a HoldAll function in a controlled way.\n"
        "Even when a function has attribute HoldAll, Sequence objects that appear in its arguments are still by default flattened; Unevaluated wrappers on a held argument are, however, left intact (use HoldComplete/HoldAllComplete to also suppress Sequence flattening).");
    symtab_set_docstring("HoldFirst",
        "HoldFirst\n"
        "\tis an attribute that specifies that the first argument to a function is to be maintained in an unevaluated form.\n"
        "Use Evaluate to evaluate a held first argument in a controlled way.");
    symtab_set_docstring("HoldRest",
        "HoldRest\n"
        "\tis an attribute that specifies that all but the first argument to a function are to be maintained in an unevaluated form.\n"
        "Use Evaluate to evaluate a held argument in a controlled way.");
    symtab_set_docstring("Set",
        "lhs = rhs or Set[lhs, rhs]\n"
        "\tevaluates rhs once and assigns the result to lhs.  When lhs is a\n"
        "\tsymbol, the assignment is stored as an OwnValue; when lhs has the\n"
        "\tform f[args...] it is stored as a DownValue on f.  Set has attribute\n"
        "\tHoldFirst so lhs is not evaluated before the assignment.");

    // Options machinery
    symtab_set_docstring("Options",
        "Options[f] gives the list of default option rules for the symbol f.\n"
        "\tOptions[expr] gives the options explicitly set in an expression such\n"
        "\tas a graphics object.  Options[obj, name] gives the setting for the\n"
        "\tnamed option; Options[obj, {names}] gives a list of settings.  Assign\n"
        "\tto Options[f] to redefine all default options at once.");
    symtab_set_docstring("SetOptions",
        "SetOptions[s, name -> value, ...] sets default options for the symbol\n"
        "\ts and returns the new Options[s]; the rules may also come as a list.\n"
        "SetOptions[{s1, s2, ...}, rules] sets them on every symbol and returns\n"
        "\tthe list of the new options.  It can change Protected symbols,\n"
        "\tand only changes existing options -- an unknown name raises\n"
        "\tSetOptions::optnf.  Use AppendTo[Options[s], ...] to add one.\n"
        "\tA built-in function uses its changed defaults in every user-level\n"
        "\tcall that does not give the option itself.");
    symtab_set_docstring("OptionValue",
        "OptionValue[name] gives the value of an option named name in the\n"
        "\toptions matched by OptionsPattern[] in the enclosing rule.\n"
        "\tOptionValue[f, name] uses options associated with the head f;\n"
        "\tOptionValue[f, opts, name] resolves from the explicit rules opts then\n"
        "\tthe defaults from f; a trailing Hold wraps the result in Hold.");

    symtab_set_docstring("OptionQ",
        "OptionQ[e]\n"
        "\tgives True if e is a rule or delayed rule with a symbol or string name, or a\n"
        "\tpossibly nested list of such rules ({} included), and False otherwise.\n"
        "\tTypical use: f[x_, opts___?OptionQ] := ...");
    symtab_set_docstring("FilterRules",
        "FilterRules[rules, spec]\n"
        "\tgives the rules whose left-hand sides match spec, in order.  spec may be a\n"
        "\tname (symbol or string; \"b\" and b select the same rule), a list of specs,\n"
        "\ta list of rules such as Options[f] (selecting by their names), Except[spec],\n"
        "\tor any pattern.  rules may be nested lists; a non-rule element gives\n"
        "\tFilterRules::rep and leaves the call unevaluated.");

    // Numeric display formatting
    symtab_set_docstring("NumberForm",
        "NumberForm[expr, n] prints approximate real numbers in expr to n-digit\n"
        "\tprecision; NumberForm[expr, {n, f}] uses n digits with f to the right\n"
        "\tof the decimal point; NumberForm[expr] uses the default options.\n"
        "\tWorks on integers as well.  It is an inert print wrapper: the head\n"
        "\tremains in the expression and only changes how it is displayed.\n"
        "\tOptions: DefaultPrintPrecision, DigitBlock, ExponentFunction,\n"
        "\tExponentStep, NumberFormat, NumberMultiplier, NumberPadding,\n"
        "\tNumberPoint, NumberSeparator, NumberSigns, ScientificNotationThreshold,\n"
        "\tSignPadding.");
    symtab_set_docstring("Row",
        "Row[{e1, e2, ...}] displays the ei concatenated together in a row.\n"
        "\tRow[{e1, e2, ...}, s] inserts the string s between successive\n"
        "\telements.  Strings are shown without quotes.");

    // In-place numeric assignment operators
    symtab_set_docstring("Increment",
        "Increment[x] or x++\n"
        "\tincreases the value of x by 1, returning the old value of x.\n"
        "\n"
        "Increment has attribute HoldFirst. In Increment[x], x can be a symbol\n"
        "or a Part expression referring to an existing value (e.g. list[[2]]++).\n"
        "Increment threads over list values because Plus is Listable.\n"
        "If x has no assigned value, Increment::rvalue is emitted and the\n"
        "expression is left unevaluated.");
    symtab_set_docstring("Decrement",
        "Decrement[x] or x--\n"
        "\tdecreases the value of x by 1, returning the old value of x.\n"
        "\n"
        "Decrement has attribute HoldFirst. In Decrement[x], x can be a symbol\n"
        "or a Part expression referring to an existing value (e.g. list[[2]]--).\n"
        "If x has no assigned value, Decrement::rvalue is emitted and the\n"
        "expression is left unevaluated.");
    symtab_set_docstring("PreIncrement",
        "PreIncrement[x] or ++x\n"
        "\tincreases the value of x by 1, returning the new value of x.\n"
        "\t++x is equivalent to x = x + 1.\n"
        "\n"
        "PreIncrement has attribute HoldFirst. In PreIncrement[x], x can be a\n"
        "symbol or a Part expression referring to an existing value.\n"
        "If x has no assigned value, PreIncrement::rvalue is emitted and the\n"
        "expression is left unevaluated.");
    symtab_set_docstring("PreDecrement",
        "PreDecrement[x] or --x\n"
        "\tdecreases the value of x by 1, returning the new value of x.\n"
        "\t--x is equivalent to x = x - 1.\n"
        "\n"
        "PreDecrement has attribute HoldFirst. In PreDecrement[x], x can be a\n"
        "symbol or a Part expression referring to an existing value.\n"
        "If x has no assigned value, PreDecrement::rvalue is emitted and the\n"
        "expression is left unevaluated.");
    symtab_set_docstring("AddTo",
        "AddTo[x, dx] or x += dx\n"
        "\tadds dx to x and returns the new value of x.\n"
        "\tx += dx is equivalent to x = x + dx.\n"
        "\n"
        "AddTo has attribute HoldFirst. The first argument x can be a symbol or\n"
        "a Part expression referring to an existing value; dx may be a number,\n"
        "a symbolic expression, or a list (combined element-wise via the Listable\n"
        "attribute of Plus). If x has no assigned value, AddTo::rvalue is emitted\n"
        "and the expression is left unevaluated.");
    symtab_set_docstring("SubtractFrom",
        "SubtractFrom[x, dx] or x -= dx\n"
        "\tsubtracts dx from x and returns the new value of x.\n"
        "\tx -= dx is equivalent to x = x - dx.\n"
        "\n"
        "SubtractFrom has attribute HoldFirst. The first argument x can be a\n"
        "symbol or a Part expression referring to an existing value; dx may be a\n"
        "number, a symbolic expression, or a list. If x has no assigned value,\n"
        "SubtractFrom::rvalue is emitted and the expression is left unevaluated.");
    symtab_set_docstring("TimesBy",
        "TimesBy[x, dx] or x *= dx\n"
        "\tmultiplies x by dx and returns the new value of x.\n"
        "\tx *= dx is equivalent to x = x dx.\n"
        "\n"
        "TimesBy has attribute HoldFirst. The first argument x can be a symbol or\n"
        "a Part expression referring to an existing value; dx may be a number, a\n"
        "symbolic expression, or a list (combined element-wise via the Listable\n"
        "attribute of Times). If x has no assigned value, TimesBy::rvalue is\n"
        "emitted and the expression is left unevaluated.");
    symtab_set_docstring("DivideBy",
        "DivideBy[x, dx] or x /= dx\n"
        "\tdivides x by dx and returns the new value of x.\n"
        "\tx /= dx is equivalent to x = x/dx.\n"
        "\n"
        "DivideBy has attribute HoldFirst. The first argument x can be a symbol\n"
        "or a Part expression referring to an existing value. If x has no\n"
        "assigned value, DivideBy::rvalue is emitted and the expression is left\n"
        "unevaluated.");
    symtab_set_docstring("SetDelayed",
        "lhs := rhs or SetDelayed[lhs, rhs]\n"
        "\tassigns rhs to lhs as a delayed rule: rhs is held and evaluated\n"
        "\teach time the rule fires (with bindings from lhs substituted in),\n"
        "\tnot at assignment time.  SetDelayed has attribute HoldAll.");
    symtab_set_docstring("Default",
        "Default[f]\n"
        "\tgives the default value supplied for a missing optional argument of\n"
        "\tf when the pattern _. (Optional[Blank[]]) appears in a rule.\n"
        "Default[f, i]\n"
        "\tgives the default value for the i-th argument position of f.");
    symtab_set_docstring("Optional",
        "patt:def or Optional[patt, def]\n"
        "\tis a pattern object that matches patt if it is present; if patt is\n"
        "\tomitted from the argument sequence, def is used in its place.\n"
        "patt_. (sugar for Optional[patt_, Default[f]]) draws the default value\n"
        "from Default[f] at the call site.");
    symtab_set_docstring("Longest", "Longest[p] is a pattern object that matches the longest sequence consistent with the pattern p.");
    symtab_set_docstring("Shortest", "Shortest[p] is a pattern object that matches the shortest sequence consistent with the pattern p.");
    symtab_set_docstring("Verbatim", "Verbatim[expr] is a pattern object that matches expr taken literally: the pattern constructs inside expr (Blank, Pattern, ...) are not interpreted, so Verbatim[x_] matches only the literal expression x_.");
    symtab_set_docstring("PatternSequence", "PatternSequence[p1, p2, ...] is a pattern object that matches a sequence of arguments, each in turn matching p1, p2, ....\nx:PatternSequence[...] binds x to the matched sequence.\nPatternSequence[] matches an empty (zero-length) sequence of arguments.");
    symtab_set_docstring("OrderlessPatternSequence", "OrderlessPatternSequence[p1, p2, ...] is a pattern object that matches a sequence of arguments, in any order, that together match p1, p2, ....");
    symtab_set_docstring("Repeated", "p.. or Repeated[p] is a pattern object that represents a sequence of one or more expressions, each matching p.\nRepeated[p, max] represents from 1 to max expressions matching p.\nRepeated[p, {min, max}] represents between min and max expressions matching p.\nRepeated[p, {n}] represents exactly n expressions matching p.");
    symtab_set_docstring("RepeatedNull", "p... or RepeatedNull[p] is a pattern object that represents a sequence of zero or more expressions, each matching p.\nRepeatedNull[p, max] represents from 0 to max expressions matching p.\nRepeatedNull[p, {min, max}] represents between min and max expressions matching p.\nRepeatedNull[p, {n}] represents exactly n expressions matching p.");
    symtab_set_docstring("Blank", "_ or Blank[] represents any single expression.\n_h or Blank[h] represents any single expression with head h.");
    symtab_set_docstring("BlankSequence", "__ or BlankSequence[] represents a sequence of one or more expressions.");
    symtab_set_docstring("BlankNullSequence", "___ or BlankNullSequence[] represents a sequence of zero or more expressions.");
    symtab_set_docstring("Clear",
        "Clear[s1, s2, ...]\n"
        "\tclears all OwnValues and DownValues attached to the named symbols,\n"
        "\tleaving attributes and the symbol itself intact.\n"
        "Clear has attribute HoldAll; Protected symbols are skipped with a\n"
        "diagnostic.");
    symtab_set_docstring("Unset",
        "Unset[lhs] or lhs =.\n"
        "\tremoves any rule whose left-hand side is lhs, up to renaming of\n"
        "\tpattern variables. A bare symbol clears its value; a function form\n"
        "\tclears the matching definition on the head symbol.\n"
        "Unset has attribute HoldFirst; Protected symbols are not affected.");
    symtab_set_docstring("ClearAll",
        "ClearAll[s1, s2, ...]\n"
        "\tclears all values, definitions, attributes and messages for the\n"
        "\tnamed symbols. ClearAll[{s1, s2, ...}] accepts a list of specs.\n"
        "ClearAll has attribute HoldAll; symbols with attribute Protected\n"
        "are not affected.");
    symtab_set_docstring("Remove",
        "Remove[s1, s2, ...]\n"
        "\tremoves the named symbols completely, deleting their definitions\n"
        "\tfrom the symbol table. Remove[{s1, s2, ...}] accepts a list of specs.\n"
        "Remove has attribute HoldAll; symbols with attribute Protected\n"
        "are not affected.");
    symtab_set_docstring("Protect",
        "Protect[s1, s2, ...]\n"
        "\tsets the attribute Protected for the named symbols and returns the\n"
        "\tlist of their names. Protect[{s1, s2, ...}] accepts a list of specs.\n"
        "Protect has attribute HoldAll.");
    symtab_set_docstring("Unprotect",
        "Unprotect[s1, s2, ...]\n"
        "\tremoves the attribute Protected from the named symbols and returns\n"
        "\tthe list of their names. Unprotect[{s1, ...}] accepts a list of specs.\n"
        "Unprotect has attribute HoldAll.");
    symtab_set_docstring("Flat", "Flat is an attribute that can be assigned to a symbol f to indicate that all expressions involving nested functions f should be flattened out. This property is accounted for in pattern matching.");
    symtab_set_docstring("Orderless", "Orderless is an attribute that can be assigned to a symbol f to indicate that the elements e_i in expressions of the form f[e_1, e_2, ...] should automatically be sorted into canonical order. This property is accounted for in pattern matching.");
    symtab_set_docstring("OneIdentity", "OneIdentity is an attribute that can be assigned to a symbol f to indicate that f[x], f[f[x]], etc. are all equivalent to x for the purpose of pattern matching.");
    symtab_set_docstring("Information",
        "Information[symbol] or ??symbol gives the usage message of symbol, then its\n"
        "attributes, definitions (OwnValues, DownValues, UpValues, SubValues, ...) and options.\n"
        "?symbol gives the usage message alone; for a symbol with no usage it gives the\n"
        "definitions instead.  ?symbol is Information[symbol, LongForm -> False] and\n"
        "??symbol is Information[symbol, LongForm -> True] (the default).\n"
        "?pattern and ??pattern (with * or @ wildcards) give the list of matching names.");
    symtab_set_docstring("Names",
        "Names[\"string\"] gives a sorted list of the names of symbols matching "
        "the string. Names[patt] matches a string pattern with metacharacters "
        "* (zero or more characters) and @ (one or more non-uppercase "
        "characters), or a RegularExpression[\"re\"]. Names[{p1, p2, ...}] "
        "matches any of the patterns. Names[] lists all symbol names. Names are "
        "returned as they print: without their context when it is $Context or "
        "on $ContextPath.");
    symtab_set_docstring("OwnValues", "OwnValues[s] gives a list of own-value rules for s.");
    symtab_set_docstring("DownValues", "DownValues[s] gives a list of down-value rules for s.");
    symtab_set_docstring("FormatValues",
        "FormatValues[s] gives the list of display rules for s, defined by Format[...] := ...\n"
        "\tor s /: MakeBoxes[..., form] := .... FormatValues[s] = {...} replaces them.");
    symtab_set_docstring("DefaultValues",
        "DefaultValues[s] gives the list of default values of s for optional arguments,\n"
        "\tdefined by Default[s] = v, Default[s, i] = v or Default[s, i, n] = v, as\n"
        "\t{HoldPattern[Default[s, ...]] :> v, ...}.");
    symtab_set_docstring("NValues",
        "NValues[s] gives the list of values N gives s or calls of s, defined by\n"
        "\tN[s] = v, s /: N[s] = v or N[s[...], p_] := .... NValues[s] = {...} replaces\n"
        "\tthem; an N[s] rule is listed as N[s, {MachinePrecision, MachinePrecision}].");
    symtab_set_docstring("Format",
        "Format[expr] := rhs (or Format[expr, form] := rhs) makes expr display as rhs.\n"
        "\tThe rules are FormatValues of expr's symbol; ToString and the REPL\n"
        "\tapply them, InputForm and FullForm do not.");
    symtab_set_docstring("MakeBoxes",
        "MakeBoxes[expr, form] constructs boxes without evaluating expr.\n"
        "\tThe default form is StandardForm. TraditionalForm is also supported.\n"
        "\t" BOX_KEEP_OPTION " -> True saves the held input until its boxes change.\n"
        "\ts /: MakeBoxes[..., form] := boxes defines a formatting rule for s.");
    symtab_set_docstring("ToBoxes",
        "ToBoxes[expr, form] evaluates expr and constructs boxes.\n"
        "\tThe default is StandardForm. TraditionalForm returns a FormBox.\n"
        "\t" BOX_KEEP_OPTION " -> True saves the evaluated value until its boxes change.");
    symtab_set_docstring("MakeExpression",
        "MakeExpression[boxes, form] reads boxes into HoldComplete[expr].\n"
        "\tThe default is StandardForm. TraditionalForm is also supported.");
#if UP_VALUES
    symtab_set_docstring("UpValues",
        "UpValues[s] gives a list of up-value rules for s (values for g[..,s,..] or "
        "g[..,s[..],..]).");
    symtab_set_docstring("UpSet",
        "lhs ^= rhs assigns rhs and associates the assignment with the symbols at "
        "level one of lhs (UpValues).");
    symtab_set_docstring("UpSetDelayed",
        "lhs ^:= rhs assigns rhs as a delayed value and associates it with the "
        "symbols at level one of lhs (UpValues).");
    symtab_set_docstring("TagSet",
        "f /: lhs = rhs assigns rhs and associates the assignment with the symbol f "
        "(as an up-, down- or own-value as appropriate).");
    symtab_set_docstring("TagSetDelayed",
        "f /: lhs := rhs assigns rhs as a delayed value associated with the symbol f.");
    symtab_set_docstring("TagUnset",
        "f /: lhs =. removes the rule for lhs associated with the symbol f.");
    symtab_set_docstring("Definition",
        "Definition[s] prints the own-, down- and up-values associated with s.");
#endif
    symtab_set_docstring("Attributes", "Attributes[s] gives the list of attributes for s.");
    symtab_set_docstring("SetAttributes", "SetAttributes[s, attr] sets the attributes for s.");
    symtab_set_docstring("ClearAttributes",
        "ClearAttributes[s, attr] removes attr from the list of attributes of s.\n"
        "ClearAttributes[s, {attr1, attr2, ...}] removes several attributes at a time.\n"
        "ClearAttributes[{s1, s2, ...}, attrs] removes attributes from several symbols at a time.");
    symtab_set_docstring("CompoundExpression", "expr1; expr2; ... evaluates its arguments in sequence, returning the last result.");
    symtab_set_docstring("Module", "Module[{x, y, ...}, expr] specifies that x, y, ... are local variables. "
        "Module[{x = x0, ...}, expr] gives x the initial value x0; Module[{x := x0, ...}, expr] the delayed value x0, "
        "evaluated at each use (referring to the symbols outside the Module).");
    symtab_set_docstring("Block", "Block[{x, y, ...}, expr] evaluates expr with local values for x, y, .... "
        "Block[{x = x0, ...}, expr] gives x the value x0 for the duration; Block[{x := x0, ...}, expr] the delayed value x0.");
    symtab_set_docstring("With", "With[{x = x0, ...}, expr] specifies that x should be replaced by x0 throughout expr.");
    symtab_set_docstring("Unique", "Unique[x] generates a new symbol x$nnn (numbered by $ModuleNumber); Unique[\"x\"] generates xnnn; Unique[] generates $nnn; Unique[{x, ...}] gives a list of fresh symbols. Each is Temporary and never previously used.");
    symtab_set_docstring("Return",
        "Return[expr]\n"
        "\treturns the value expr from a function.\n"
        "Return[]\n"
        "\treturns the value Null.\n"
        "Return[expr, h]\n"
        "\treturns expr from the nearest enclosing construct whose head is h.\n"
        "\n"
        "Return[expr] exits control structures within the definition of a function,\n"
        "and gives the value expr for the whole function. It passes through If,\n"
        "Which, Switch, CompoundExpression, Module, Block, With, Catch, While, For\n"
        "and pure functions. It is consumed by the definition (a DownValue,\n"
        "OwnValue, SubValue or UpValue), or by an enclosing Do or Scan, which then\n"
        "gives expr. Elsewhere it stays a value: Table[Return[1], {2}] is\n"
        "{Return[1], Return[1]}.\n"
        "\n"
        "Return[expr, h] exits at once, through any builtin, to the nearest\n"
        "enclosing Module, Block, With, Function, Do, For, While, Scan or\n"
        "definition of h.");

    // Rules and Replacements
    symtab_set_docstring("Rule",
        "lhs -> rhs or Rule[lhs, rhs]\n"
        "\trepresents an immediate rewrite rule: rhs is evaluated when the\n"
        "\trule object is constructed, then matched against lhs at use.");
    symtab_set_docstring("RuleDelayed",
        "lhs :> rhs or RuleDelayed[lhs, rhs]\n"
        "\trepresents a delayed rewrite rule: rhs is held and evaluated only\n"
        "\teach time the rule fires, after the pattern bindings on lhs are\n"
        "\tsubstituted into rhs.");
    symtab_set_docstring("Replace",
        "Replace[expr, rules]\n"
        "\ttries to match expr at the top level against rules and returns the\n"
        "\trewritten form; if no rule matches, returns expr unchanged.\n"
        "Replace[expr, rules, levelspec]\n"
        "\tapplies rules only at the parts of expr specified by levelspec.\n"
        "Matching tries each rule in order and uses the first that succeeds;\n"
        "rules may be a single rule or a list of rules.");
    symtab_set_docstring("ReplaceAll",
        "expr /. rules or ReplaceAll[expr, rules]\n"
        "\ttraverses expr top-down and applies the first matching rule at each\n"
        "\tsubexpression. A matched subexpression is replaced and NOT recursed\n"
        "\tinto further -- ReplaceAll is a single pass, not a fixed point.");
    symtab_set_docstring("ReplaceRepeated",
        "expr //. rules or ReplaceRepeated[expr, rules]\n"
        "\trepeatedly applies ReplaceAll[expr, rules] until the result stops\n"
        "\tchanging, then returns the fixed point.  Useful for chained rewrite\n"
        "\tsystems; subject to the same recursion-limit guard as evaluator\n"
        "\tfixed-point iteration.");
    symtab_set_docstring("Print",
        "Print[expr1, expr2, ...]\n"
        "\tprints each argument to stdout, concatenated without separator and\n"
        "\tfollowed by a newline, and returns Null.  Arguments are formatted in\n"
        "\tthe default output form (matching the REPL's Out display).");

    // File I/O
    symtab_set_docstring("Get",
        "Get[\"filename\"]\n"
        "\treads expressions from a file, evaluates them in order, and returns the last result.\n"
        "Expressions are separated by a newline or a semicolon; a trailing ; is not required.\n"
        "A line break inside (), [], {} or <||> is insignificant, so one expression may span lines.\n"
        "Returns $Failed (with Get::noopen) if the file cannot be opened.\n"
        "It is conventional to use names ending in .m for files containing Mathilda input.\n"
        "Get[\"context`\"]\n"
        "\treads the file holding the package context`: \"A`B`\" is looked for as\n"
        "\tA/B.m, A/B.wl, A/B/init.m, A/B/init.wl, A/B/Kernel/init.m, A/B/Kernel/init.wl\n"
        "\tunder each directory of $Path in turn. A relative file name that does not\n"
        "\topen as given is also searched for along $Path.");
    symtab_set_docstring("$Path",
        "$Path is the list of directories (strings) that Get and Needs search, in\n"
        "order, for a relative file name or a package context. Default\n"
        "{\".\", $UserBaseDirectory, $BaseDirectory}, each base directory followed by its\n"
        "Applications folder; extend it with AppendTo[$Path, \"dir\"].");
    symtab_set_docstring("Needs",
        "Needs[\"context`\"]\n"
        "\tloads the package for context` with Get[\"context`\"] unless context` is\n"
        "\talready in $Packages, then adds context` to $ContextPath.\n"
        "Needs[\"context`\", \"file\"]\n"
        "\tloads file instead when context` is not already in $Packages.\n"
        "Needs[\"context`\" -> \"alias`\"]\n"
        "\tloads context` without adding it to $ContextPath and adds\n"
        "\t\"alias`\" -> \"context`\" to $ContextAliases, so alias`sym names context`sym.\n"
        "Needs[\"context`\" -> None]\n"
        "\tloads context` and changes neither $ContextPath nor $ContextAliases.\n"
        "Returns Null. If loading does not create context`, Needs::nocont is issued\n"
        "and the value of the Get is returned ($Failed when no file was found).");
    symtab_set_docstring("$Packages",
        "$Packages is the list of contexts of the packages loaded in this session,\n"
        "most recent first. BeginPackage[\"ctx`\"] puts \"ctx`\" at its front; Needs\n"
        "loads a context only when it is not listed here.");
    symtab_set_docstring("$ContextAliases",
        "$ContextAliases is an Association of context aliases \"alias`\" -> \"ctx`\":\n"
        "a symbol written alias`name is read as ctx`name. Needs[\"ctx`\" -> \"alias`\"]\n"
        "adds entries; it may also be assigned directly.");
    symtab_set_docstring("Put",
        "Put[expr, \"filename\"] or expr >> \"filename\"\n"
        "\twrites expr to the file, replacing any prior contents.\n"
        "Put[expr1, expr2, ..., \"filename\"]\n"
        "\twrites a sequence of expressions to the file, each followed by a newline.\n"
        "Put[\"filename\"]\n"
        "\tcreates an empty file with the specified name (or truncates an existing one).\n"
        "expr >> \"filename\" is equivalent to Put[expr, \"filename\"]; the bare-word form\n"
        "expr >> filename is equivalent to expr >> \"filename\".\n"
        "Returns Null on success and $Failed if the file cannot be opened.");
    symtab_set_docstring("PutAppend",
        "PutAppend[expr, \"filename\"] or expr >>> \"filename\"\n"
        "\tappends expr to the end of the file, creating the file if it does not exist.\n"
        "PutAppend[expr1, expr2, ..., \"filename\"]\n"
        "\tappends a sequence of expressions, one per line.\n"
        "PutAppend works the same as Put, except that it preserves any existing\n"
        "contents of the file rather than truncating them.\n"
        "expr >>> filename is equivalent to expr >>> \"filename\".\n"
        "Returns Null on success and $Failed if the file cannot be opened.");
    symtab_set_docstring("ReadList",
        "ReadList[\"file\"]\n"
        "\treads all remaining expressions from a file and returns them as a list.\n"
        "ReadList[\"file\", type]\n"
        "\treads objects of the given type until end of file, returning the list read.\n"
        "ReadList[\"file\", {type1, type2, ...}]\n"
        "\treads one object of each type per pass, grouping each pass into a sublist,\n"
        "\tuntil end of file. If end of file is reached partway through a pass, the\n"
        "\tunread slots are filled with EndOfFile.\n"
        "ReadList[\"file\", types, n]\n"
        "\treads only the first n objects (or passes) of the specified types.\n"
        "Types: Byte (integer code), Character (one-character string), Expression\n"
        "\t(a complete evaluated expression), Number (integer, or real if it has a\n"
        "\tdecimal point), Real (always an approximate number, C/Fortran E notation\n"
        "\taccepted), Record (characters up to a record separator), String (a line),\n"
        "\tWord (characters delimited by word separators).\n"
        "Options RecordSeparators, WordSeparators, TokenWords, NullRecords and\n"
        "\tNullWords control tokenisation; see Options[ReadList].\n"
        "ReadList also accepts an open InputStream. A named file that is not\n"
        "\talready open is opened and closed by ReadList. Returns $Failed if the\n"
        "\tfile cannot be opened.");
    symtab_set_docstring("Read",
        "Read[stream]\n"
        "\treads one expression from an open input stream and returns it.\n"
        "Read[stream, type]\n"
        "\treads one object of the specified type.\n"
        "Read[stream, {type1, type2, ...}]\n"
        "\treads a sequence of objects of the specified types into a list.\n"
        "Read[stream, structure]\n"
        "\treads into any nested type structure (for example {{Number, Number}, ...}\n"
        "\tor Hold[Expression]), filled by a depth-first traversal.\n"
        "The stream may be an InputStream from OpenRead, a \"file\", or File[\"file\"];\n"
        "\ta named file that is not already open is opened and left open, so\n"
        "\tsuccessive Read calls advance the same current point.\n"
        "Types are Byte, Character, Expression, Number, Real, Record, String and\n"
        "\tWord, as for ReadList; options RecordSeparators, WordSeparators,\n"
        "\tTokenWords, NullRecords and NullWords control tokenisation.\n"
        "Read returns EndOfFile past end of file, and $Failed for a stream that is\n"
        "\tnot open or a token that is not of the requested type.");
    symtab_set_docstring("OpenRead",
        "OpenRead[\"file\"]\n"
        "\topens a file for reading and returns an InputStream object; also accepts\n"
        "\tFile[\"file\"]. Returns $Failed if the file cannot be opened.");
    symtab_set_docstring("OpenWrite",
        "OpenWrite[\"file\"]\n"
        "\topens a file for writing (truncating it) and returns an OutputStream\n"
        "\tobject; also accepts File[\"file\"]. Returns $Failed on failure.");
    symtab_set_docstring("OpenAppend",
        "OpenAppend[\"file\"]\n"
        "\topens a file for appending and returns an OutputStream object; also\n"
        "\taccepts File[\"file\"]. Returns $Failed on failure.");
    symtab_set_docstring("Close",
        "Close[stream]\n"
        "\tcloses an open input or output stream and returns its file name.\n"
        "Close[\"file\"] closes a stream opened for that file. Returns $Failed if\n"
        "\tthe stream is not open.");
    symtab_set_docstring("Streams",
        "Streams[]\n"
        "\tgives a list of all currently open streams.\n"
        "Streams[\"file\"] lists only the open streams for the named file.");
    symtab_set_docstring("StreamPosition",
        "StreamPosition[stream]\n"
        "\tgives the position of the current point in an open stream, as an integer\n"
        "\tbyte offset.");
    symtab_set_docstring("SetStreamPosition",
        "SetStreamPosition[stream, n]\n"
        "\tsets the current point of a stream to byte offset n and returns the new\n"
        "\tposition. SetStreamPosition[stream, Infinity] moves to the end.");
    symtab_set_docstring("Write",
        "Write[stream, expr1, expr2, ...]\n"
        "\twrites the expressions to an output stream in input form, followed by a\n"
        "\tnewline. The stream may be an OutputStream, a \"file\", or File[\"file\"];\n"
        "\ta named file that is not already open is opened for writing and left open.");
    symtab_set_docstring("WriteString",
        "WriteString[stream, str1, str2, ...]\n"
        "\twrites the strings to an output stream with no added quotes or newline.\n"
        "\tNon-string arguments are written in input form.");

    /* Read/ReadList type specifications. */
    symtab_set_docstring("Byte",
        "Byte\n"
        "\tis a type specification in Read and ReadList that reads a single byte,\n"
        "\treturned as an integer code from 0 to 255.");
    symtab_set_docstring("Character",
        "Character\n"
        "\tis a type specification in Read and ReadList that reads a single\n"
        "\tcharacter, returned as a one-character string.");
    symtab_set_docstring("Expression",
        "Expression\n"
        "\tis a type specification in Read and ReadList that reads one complete\n"
        "\tMathilda expression.");
    symtab_set_docstring("Number",
        "Number\n"
        "\tis a type specification in Read and ReadList that reads a number,\n"
        "\treturned as an integer when the token has no decimal point or exponent\n"
        "\tand as an approximate number otherwise.");
    symtab_set_docstring("Real",
        "Real\n"
        "\tis the head of approximate real numbers. As a type specification in Read\n"
        "\tand ReadList it reads a number, always returned as an approximate number\n"
        "\t(C/Fortran E notation is accepted).");
    symtab_set_docstring("Record",
        "Record\n"
        "\tis a type specification in Read and ReadList that reads a sequence of\n"
        "\tcharacters delimited by record separators (see RecordSeparators).");
    symtab_set_docstring("String",
        "String\n"
        "\tis the head of string objects. As a type specification in Read and\n"
        "\tReadList it reads a line, up to a newline.");
    symtab_set_docstring("Word",
        "Word\n"
        "\tis a type specification in Read and ReadList that reads a sequence of\n"
        "\tcharacters delimited by word separators (see WordSeparators).");
    symtab_set_docstring("EndOfFile",
        "EndOfFile\n"
        "\tis the symbol returned by Read at the end of a file. ReadList uses it to\n"
        "\tfill the unread slots of a type sequence truncated by end of file.");

    /* Read/ReadList tokenisation options. */
    symtab_set_docstring("RecordSeparators",
        "RecordSeparators\n"
        "\tis an option for Read and ReadList giving the list of strings that\n"
        "\tseparate records. The default is {\"\\r\\n\", \"\\n\", \"\\r\"}.");
    symtab_set_docstring("WordSeparators",
        "WordSeparators\n"
        "\tis an option for Read and ReadList giving the list of strings that\n"
        "\tseparate words. The default is {\" \", \"\\t\"}.");
    symtab_set_docstring("TokenWords",
        "TokenWords\n"
        "\tis an option for Read and ReadList giving strings to be read as separate\n"
        "\twords even when not surrounded by word separators. The default is {}.");
    symtab_set_docstring("NullRecords",
        "NullRecords\n"
        "\tis an option for Read and ReadList specifying whether a null record is\n"
        "\tassumed between two adjacent record separators. The default is False.");
    symtab_set_docstring("NullWords",
        "NullWords\n"
        "\tis an option for Read and ReadList specifying whether a null word is\n"
        "\tassumed between two adjacent word separators. The default is False.");

    /* Stream objects. */
    symtab_set_docstring("InputStream",
        "InputStream[\"name\", n]\n"
        "\tis an object representing an open input stream, as returned by OpenRead.\n"
        "\tThe integer n is an internal handle into the stream registry.");
    symtab_set_docstring("OutputStream",
        "OutputStream[\"name\", n]\n"
        "\tis an object representing an open output stream, as returned by OpenWrite\n"
        "\tor OpenAppend. The integer n is an internal handle into the stream registry.");
    symtab_set_docstring("File",
        "File[\"name\"]\n"
        "\tis a symbolic wrapper for a file name, accepted wherever Read, ReadList,\n"
        "\tOpenRead, OpenWrite, OpenAppend, and Close take a file.");

    symtab_set_docstring("FileExistsQ",
        "FileExistsQ[\"name\"]\n"
        "\tgives True if the file with the specified name exists, and gives False otherwise.\n"
        "In FileExistsQ[\"name\"], name is interpreted relative to your current directory.\n"
        "FileExistsQ does not search $Path.\n"
        "FileExistsQ tests for files, directories, or any other filesystem objects.");
    symtab_set_docstring("FileExtension",
        "FileExtension[\"file\"]\n"
        "\tgives the file extension for a file name.\n"
        "FileExtension[\"name.ext\"] gives \"ext\".\n"
        "FileExtension gives the extension that appears after the last . in a file name.\n"
        "If there are multiple endings to a file name, separated by ., FileExtension gives only the last one.\n"
        "FileExtension gives \"\" if there is no file extension, if the file name has the form of a directory name, or ends with a . character.\n"
        "FileExtension ignores any directory specification.\n"
        "FileExtension by default assumes pathname separators and other conventions suitable for your operating system.");
    symtab_set_docstring("FileBaseName",
        "FileBaseName[\"file\"]\n"
        "\tgives the base name for a file without its extension.\n"
        "FileBaseName[\"name.ext\"] gives \"name\".\n"
        "FileBaseName drops all directory specifications.\n"
        "FileBaseName[\"file.tar.gz\"] gives \"file.tar\" — only the final extension is split off.\n"
        "FileBaseName by default assumes pathname separators and other conventions suitable for your operating system.");
    symtab_set_docstring("DirectoryName",
        "DirectoryName[\"name\"]\n"
        "\tgives the directory portion of a file name, including its final separator.\n"
        "DirectoryName[\"name\", n] goes n levels up.\n"
        "DirectoryName[\"/a/b/c.txt\"] gives \"/a/b/\"; a trailing separator names a directory, so DirectoryName[\"/a/b/\"] gives \"/a/\".\n"
        "DirectoryName gives \"\" when there is no directory portion. It is a pure string operation.");
    symtab_set_docstring("FileNames",
        "FileNames[]\n"
        "\tlists all files in the current working directory.\n"
        "FileNames[forms] lists the files whose names match forms: a string pattern such as \"*.m\", a StringExpression, a RegularExpression, or a list of these.\n"
        "FileNames[forms, dirs] searches the directory or list of directories dirs and prefixes each name with its directory.\n"
        "FileNames[forms, dirs, n] searches subdirectories down to depth n (an integer or Infinity).\n"
        "Directories count as entries. A form containing a separator, e.g. \"sub/*.m\", searches that subdirectory. The result is sorted.\n"
        "Option: IgnoreCase -> Automatic (case-insensitive on macOS and Windows).");
    symtab_set_docstring("Directory",
        "Directory[]\n"
        "\tgives the current working directory.");
    symtab_set_docstring("SetDirectory",
        "SetDirectory[\"dir\"]\n"
        "\tsets the current working directory to dir, pushing the previous one onto DirectoryStack[], and returns the new directory.\n"
        "SetDirectory[] sets it to $HomeDirectory. A directory that cannot be entered gives SetDirectory::cdir and $Failed.");
    symtab_set_docstring("ResetDirectory",
        "ResetDirectory[]\n"
        "\treturns to the directory before the most recent SetDirectory, popping it from DirectoryStack[].");
    symtab_set_docstring("DirectoryStack",
        "DirectoryStack[]\n"
        "\tgives the directories SetDirectory has left, most recent first.");
    symtab_set_docstring("Environment",
        "Environment[\"var\"]\n"
        "\tgives the value of the operating-system environment variable var as a string, or $Failed if it is not set.");
    symtab_set_docstring("Run",
        "Run[\"command\"]\n"
        "\truns command in the operating system's shell and returns its exit status, 0 for success.\n"
        "Run[e1, e2, ...] runs the OutputForm of the ei, separated by spaces.\n"
        "The command shares Mathilda's terminal: its output is displayed, not returned. The status is the one the system reports, so exit code n is 256 n on Unix and n on Windows.\n"
        "Use RunProcess to capture output or to pass arguments without a shell.");
    symtab_set_docstring("RunProcess",
        "RunProcess[\"prog\"]\n"
        "\truns the external program prog, waits for it, and gives <|\"ExitCode\" -> n, \"StandardOutput\" -> \"...\", \"StandardError\" -> \"...\"|>.\n"
        "RunProcess[{\"prog\", arg1, arg2, ...}] passes command-line arguments.\n"
        "RunProcess[cmd, \"prop\"] gives only \"ExitCode\", \"StandardOutput\" or \"StandardError\"; All gives the association.\n"
        "RunProcess[cmd, prop, input] feeds input to the program's standard input.\n"
        "The program is started directly, not through a shell, so *, ~, | and > have no special meaning. One that cannot be found gives RunProcess::pnfd and $Failed.\n"
        "Options: ProcessDirectory -> Inherited (working directory), ProcessEnvironment -> Inherited (an association that replaces the environment, PATH included).");
    symtab_set_docstring("ProcessDirectory",
        "ProcessDirectory\n"
        "\tis an option for RunProcess that gives the program's working directory. The default, Inherited, is Directory[].");
    symtab_set_docstring("ProcessEnvironment",
        "ProcessEnvironment\n"
        "\tis an option for RunProcess that gives the program's environment variables, as an association or list of rules between strings. They replace the inherited environment. The default is Inherited.");
    symtab_set_docstring("ParentDirectory",
        "ParentDirectory[]\n"
        "\tgives the parent of the current working directory.\n"
        "ParentDirectory[\"dir\"] gives the parent of the existing directory dir, as an absolute path.\n"
        "ParentDirectory[\"dir\", n] goes n levels up; the root is its own parent.\n"
        "A path that is not an existing directory gives ParentDirectory::dirnex.");
    symtab_set_docstring("FileNameTake",
        "FileNameTake[\"name\"]\n"
        "\tgives the last component of a file name.\n"
        "FileNameTake[\"name\", n] gives the first n components; -n the last n; {k} the k-th;\n"
        "{m, n} components m through n.  Components are those of FileNameSplit.");
    symtab_set_docstring("AbsoluteFileName",
        "AbsoluteFileName[\"name\"]\n"
        "\tgives the absolute, canonical path of an existing file or directory, or $Failed\n"
        "\twith AbsoluteFileName::fdnfnd if it does not exist.");
    symtab_set_docstring("FileType",
        "FileType[\"name\"]\n"
        "\tgives File, Directory, or None if nothing exists at name.  Symbolic links are followed.");
    symtab_set_docstring("ToFileName",
        "ToFileName[{\"dir1\", \"dir2\", ...}, \"name\"]\n"
        "\tassembles a full file name from directory names and a file name.\n"
        "ToFileName[dirs] gives the directory with a trailing separator.  Superseded by FileNameJoin.");
    symtab_set_docstring("DeleteFile",
        "DeleteFile[\"file\"]\n"
        "\tdeletes a file.\n"
        "DeleteFile[{\"file1\", ...}] deletes several.  Returns Null, or $Failed with a message if a\n"
        "file is missing or is a directory.");
    symtab_set_docstring("$PathnameSeparator",
        "$PathnameSeparator\n"
        "\tgives the separator between directory names in a file name: \"/\", or \"\\\\\" on Windows.");
    symtab_set_docstring("$HomeDirectory",
        "$HomeDirectory\n"
        "\tgives your \"home\" directory, as the full name of the directory as a string.\n"
        "\tOn multi-user operating systems it gives the main directory for the current user\n"
        "\t(read from HOME; on Windows USERPROFILE, or HOMEDRIVE + HOMEPATH).");
    symtab_set_docstring("DirectoryQ",
        "DirectoryQ[\"name\"]\n"
        "\tgives True if the directory name exists (\"~\" and File[\"name\"] accepted), and False otherwise.");
    symtab_set_docstring("$BaseDirectory",
        "$BaseDirectory\n"
        "\tgives the base directory in which system-wide files to be loaded by Mathilda are\n"
        "\tconventionally placed (configuration files, packages, kernel init files), as a string:\n"
        "\t/Library/Mathilda on macOS, /usr/share/Mathilda on Unix, %PROGRAMDATA%\\Mathilda on\n"
        "\tWindows. The MATHILDA_BASE environment variable overrides it. Its folders\n"
        "\tApplications, Autoload and Kernel are created at startup when permitted, and\n"
        "\tKernel/init.m is evaluated each time Mathilda starts.");
    symtab_set_docstring("$UserBaseDirectory",
        "$UserBaseDirectory\n"
        "\tgives the base directory in which user-specific files to be loaded by Mathilda are\n"
        "\tconventionally placed, as a string: ~/Library/Mathilda on macOS, ~/.Mathilda on Unix,\n"
        "\t%APPDATA%\\Mathilda on Windows. The MATHILDA_USERBASE environment variable overrides it.\n"
        "\tIts folders Applications, Autoload and Kernel are created at startup, and\n"
        "\tKernel/init.m is evaluated each time Mathilda starts, after that of $BaseDirectory.");
    symtab_set_docstring("$PreferencesDirectory",
        "$PreferencesDirectory\n"
        "\tgives the directory in which user preferences for Mathilda are stored, as a string:\n"
        "\tthe per-user base directory ($UserBaseDirectory), e.g. ~/Library/Mathilda on macOS.");
    symtab_set_docstring("$UserDocumentsDirectory",
        "$UserDocumentsDirectory\n"
        "\tgives the user's default directory for documents, as a string: ~/Documents (or\n"
        "\tXDG_DOCUMENTS_DIR on Unix), else the home directory when there is no Documents folder.");
    symtab_set_docstring("$AddOnsDirectory",
        "$AddOnsDirectory\n"
        "\tgives the system-wide directory for add-ons to Mathilda; the same as $BaseDirectory.");
    symtab_set_docstring("$UserAddOnsDirectory",
        "$UserAddOnsDirectory\n"
        "\tgives the per-user directory for add-ons to Mathilda; the same as $UserBaseDirectory.");
    symtab_set_docstring("$BasePacletsDirectory",
        "$BasePacletsDirectory\n"
        "\tgives the system-wide directory for installed paclets: the Paclets folder of $BaseDirectory.");
    symtab_set_docstring("$UserBasePacletsDirectory",
        "$UserBasePacletsDirectory\n"
        "\tgives the per-user directory for installed paclets: the Paclets folder of $UserBaseDirectory.");
    symtab_set_docstring("$CacheBaseDirectory",
        "$CacheBaseDirectory\n"
        "\tgives the per-user directory for cached data: ~/Library/Caches/Mathilda on macOS,\n"
        "\t$XDG_CACHE_HOME/Mathilda (else ~/.cache/Mathilda) on Unix, %LOCALAPPDATA%\\Mathilda on\n"
        "\tWindows. The MATHILDA_CACHE environment variable overrides it.");
    symtab_set_docstring("$RootDirectory",
        "$RootDirectory\n"
        "\tgives the root directory of the file system: \"/\", or the system drive's root on Windows.");
    symtab_set_docstring("$InitialDirectory",
        "$InitialDirectory\n"
        "\tgives the working directory at the time Mathilda was started, as a string.");
    symtab_set_docstring("$TemporaryDirectory",
        "$TemporaryDirectory\n"
        "\tgives the directory for temporary files, from TMPDIR (or TEMP / TMP), else /tmp.");
    symtab_set_docstring("$InputFileName",
        "$InputFileName\n"
        "\tis the absolute path of the file currently being read by -file or Get, or \"\" when no file is being read.\n"
        "System`Private`$InputFileName carries the same value.");
    symtab_set_docstring("$Input",
        "$Input\n"
        "\tis the name of the file currently being read by Get, as given to Get, or \"\" when no file is being read.");
    symtab_set_docstring("FileNameJoin",
        "FileNameJoin[{\"name1\", \"name2\", ...}]\n"
        "\tjoins the namei into a file name suitable for your current operating system.\n"
        "The namei can be individual names or file paths containing pathname separators.\n"
        "FileNameJoin[{\"\", \"name1\", ...}] gives an absolute file path beginning with a pathname separator.\n"
        "FileNameJoin[\"name\"] canonicalizes name, making pathname separators appropriate for your operating system.\n"
        "FileNameJoin[..., OperatingSystem->\"os\"] yields a file name in the format for the specified operating system; possible choices are \"Windows\", \"MacOSX\", and \"Unix\".\n"
        "FileNameJoin just assembles a file name; it does not search for the file specified.");
    symtab_set_docstring("FileNameSplit",
        "FileNameSplit[\"name\"]\n"
        "\tsplits a file name into a list of parts.\n"
        "FileNameSplit by default uses pathname separators and other conventions suitable for your operating system.\n"
        "FileNameSplit[..., OperatingSystem->\"os\"] uses the conventions of the specified operating system; possible choices are \"Windows\", \"MacOSX\", and \"Unix\".\n"
        "Absolute file names that begin with a pathname separator yield a list of parts that starts with \"\".\n"
        "Under Windows, the drive or share name is treated as the first part of the file name.\n"
        "FileNameSplit just operates on names of files; it does not actually search for the file specified.");
    symtab_set_docstring("FilePrint",
        "FilePrint[\"file\"]\n"
        "\tprints out the raw textual contents of file.\n"
        "FilePrint[\"file\", n]\n"
        "\tprints out the first n raw textual lines of file.\n"
        "FilePrint[\"file\", -n]\n"
        "\tprints out the last n raw textual lines of file.\n"
        "FilePrint[\"file\", m;;n]\n"
        "\tprints out lines m through n of file.\n"
        "FilePrint[\"file\", m;;n;;s]\n"
        "\tprints out lines m through n of file in steps of s; s may be negative\n"
        "\tto walk the range backwards.\n"
        "FilePrint returns Null on success and $Failed if the file cannot be opened.\n"
        "Negative indices inside the Span count from the end of the file (-1 is the last line).");
    symtab_set_docstring("FileSize",
        "FileSize[\"name\"]\n"
        "\tgives the number of bytes in the file with the specified name.\n"
        "In FileSize[\"name\"], name is interpreted relative to your current directory.\n"
        "FileSize does not search $Path.\n"
        "FileSize follows symbolic links, reporting the size of the target file.\n"
        "FileSize gives the size as an integer count of bytes, not a Quantity.\n"
        "FileSize returns $Failed and prints a message if the file cannot be found.");

    symtab_set_docstring("InputForm",
        "InputForm[expr]\n"
        "\tprints expr in a form suitable to be re-read by the parser, using\n"
        "\toperator syntax (a + b, not Plus[a, b]) and explicit string quotes.\n"
        "Like FullForm, InputForm is a printer wrapper: it is consumed during\n"
        "output and does not appear in the printed result.");
    symtab_set_docstring("TraditionalForm",
        "TraditionalForm[expr]\n"
        "\tdisplays expr in textbook notation: sin(x), log(x), |x|, e^x, x = 1.\n"
        "TraditionalForm is a display wrapper: the notebook typesets its argument\n"
        "in that notation (in the math font); as text it prints as expr itself.\n"
        "TraditionalForm can be nested to switch notation for one subexpression.");
    symtab_set_docstring("StandardForm",
        "StandardForm[expr]\n"
        "\tdisplays expr in Mathilda's own typeset notation: Sin[x], Log[x],\n"
        "\tAbs[x], with 2D fractions, powers and radicals.\n"
        "StandardForm is the notebook's default output form, set in Arial. As a\n"
        "display wrapper it switches the notation back inside TraditionalForm[...];\n"
        "as text it prints as expr itself.");
    symtab_set_docstring("TeXForm",
        "TeXForm[expr]\n"
        "\tprints as a TeX version of expr.\n"
        "TeXForm produces AMS-LaTeX-compatible TeX output.\n"
        "When an input evaluates to TeXForm[expr], TeXForm does not appear in the output.\n"
        "TeXForm translates standard mathematical functions and operations.\n"
        "Following standard mathematical conventions, single-character symbol names are given in italic font, while multiple character names are given in roman font.");
    symtab_set_docstring("FortranForm",
        "FortranForm[expr]\n"
        "\tprints as a Fortran language version of expr: x**2, f(x,y), (0,1) for I,\n"
        "\ta.eq.b, .and./.or./.not.; rationals as reals (a/100.), Sqrt(x).\n"
        "Written to a stream opened with FormatType -> FortranForm (or ToString[expr,\n"
        "FormatType -> FortranForm, PageWidth -> n]), an expression wider than the page\n"
        "is laid out as fixed-form Fortran with \"     -\" continuation lines.\n"
        "Format[f[...], FortranForm] := rhs rules apply.");
    symtab_set_docstring("LeanForm",
        "LeanForm[expr]\n"
        "\tprints as Lean 4 syntax for expr: x ^ 2, a * b, (3 / 4) for rationals,\n"
        "\t= ≠ < ≤ ∧ ∨ ¬ → ↔, ∀ x y, body for ForAll, fun x => b for Function,\n"
        "\t[a, b] for lists, Real.log x for Log[x], f x y for f[x, y]; other symbols as\n"
        "\t«name». ToString[expr, LeanForm] gives the text as a string.\n"
        "Format[f[...], LeanForm] := rhs rules apply.");
    symtab_set_docstring("CForm",
        "CForm[expr]\n"
        "\tprints as a C language version of expr: Power(x,2), f(x,y), Complex(0,1),\n"
        "\ta == b, &&, ||, !, a % b for Mod, a[i] for Part; rationals as reals.\n"
        "Format[f[...], CForm] := rhs rules apply.");
    symtab_set_docstring("HoldForm", "HoldForm[expr] prints as the expression expr, with expr maintained in an unevaluated form.");
    symtab_set_docstring("ToString",
        "ToString[expr]\n"
        "\tgives the printed form of expr (as OutputForm) as a String;\n"
        "\tstrings inside expr appear without quotes, ToString[\"s\"] is \"s\".\n"
        "ToString[expr, form]\n"
        "\tuses the specified output form.\n"
        "Supported forms: OutputForm (default, linear), InputForm, FullForm, TeXForm.");
    symtab_set_docstring("SyntaxQ",
        "SyntaxQ[\"string\"]\n"
        "\tgives True if the string reads as a sequence of complete, syntactically valid\n"
        "\tstatements, and False otherwise.  Nothing is evaluated.  SyntaxQ[\"\"] is False.");
    symtab_set_docstring("ToExpression",
        "ToExpression[input]\n"
        "\tparses input (a String) as Mathilda input and returns the resulting\n"
        "\texpression after evaluation. Statements on separate lines are\n"
        "\tevaluated in turn and the last result is returned.\n"
        "ToExpression[input, form]\n"
        "\tuses interpretation rules for the specified form: InputForm or\n"
        "\tFullForm (a line break ends a statement) or StandardForm (line\n"
        "\tbreaks are whitespace).\n"
        "ToExpression[boxes] or ToExpression[boxes, form]\n"
        "\treads and evaluates StandardForm (the default) or TraditionalForm\n"
        "\tboxes; boxes that do not parse give ToExpression::esntx and $Failed.\n"
        "ToExpression[input, form, h]\n"
        "\twraps the head h around the parsed statements before evaluation:\n"
        "\tToExpression[\"a = 2\\n b = 3\", InputForm, Hold] is Hold[a = 2, b = 3].\n"
        "Returns $Failed, with ToExpression::sntx, on a syntax error.");
    symtab_set_docstring("Symbol",
        "Symbol[\"name\"]\n"
        "\trefers to the symbol with the specified name, creating it in\n"
        "\t$Context if none yet exists.\n"
        "\n"
        "All symbols, whether explicitly entered using Symbol or not, have head\n"
        "Symbol; x_Symbol matches any symbol. The name string may contain\n"
        "letters, letter-like forms, or digits but must not start with a digit.\n"
        "A backtick (`) separates context prefixes; a leading backtick makes the\n"
        "name relative to the current context $Context.\n"
        "\n"
        "Attributes: Protected.");
    symtab_set_docstring("ReplaceList", "ReplaceList[expr, rules] attempts to transform the entire expression expr by applying a rule or list of rules in all possible ways, and returns a list of the results obtained.\nReplaceList[expr, rules, n] gives a list of at most n results.");
    symtab_set_docstring("Cases", "Cases[{e1, e2, ...}, pattern] gives a list of the ei that match the pattern.\nCases[{e1, ...}, pattern -> rhs] gives a list of the values of rhs corresponding to the ei that match the pattern.\nCases[expr, pattern, levelspec] gives a list of all parts of expr on levels specified by levelspec that match the pattern.\nCases[expr, pattern -> rhs, levelspec] gives the values of rhs that match the pattern.\nCases[expr, pattern, levelspec, n] gives the first n parts in expr that match the pattern.\nCases[pattern] represents an operator form of Cases that can be applied to an expression.");
    symtab_set_docstring("DeleteCases", "DeleteCases[expr, pattern] removes all elements of expr that match pattern.\nDeleteCases[expr, pattern, levelspec] removes all parts of expr on levels specified by levelspec that match pattern.\nDeleteCases[expr, pattern, levelspec, n] removes the first n parts of expr that match pattern.\nDeleteCases[pattern] represents an operator form of DeleteCases that can be applied to an expression.\nThe default levelspec is {1}. With Heads -> True, the heads of expressions are also tested; deleting a head is equivalent to applying FlattenAt at that location.\nDeleteCases traverses expr in depth-first post-order (leaves before roots).");
    symtab_set_docstring("Position", "Position[expr, pattern] gives a list of the positions at which objects matching pattern appear in expr.\nPosition[expr, pattern, levelspec] finds only objects that appear on levels specified by levelspec.\nPosition[expr, pattern, levelspec, n] gives the positions of the first n objects found.\nPosition[pattern] represents an operator form of Position that can be applied to an expression.");
    symtab_set_docstring("FirstPosition", "FirstPosition[expr, pattern] gives the position of the first element in expr matching pattern (in depth-first order), or Missing[\"NotFound\"] if no such element is found.\nFirstPosition[expr, pattern, default] gives default if no element matching pattern is found; default is evaluated only when it is returned.\nFirstPosition[expr, pattern, default, levelspec] finds only objects on the levels specified by levelspec.\nOver an association, the position is a key, e.g. {Key[k], ...}. The default level specification is {0, Infinity} with Heads -> True; a position of {} represents the whole of expr.");
    symtab_set_docstring("OrderedQ", "OrderedQ[h[e1, e2, ...]] gives True if the elements are in canonical order, and False otherwise.\nOrderedQ[expr, p] uses the ordering function p to determine whether each pair of elements is in order.");
    symtab_set_docstring("Order", "Order[e1, e2] gives 1 if e1 is before e2 in canonical order, -1 if e1 is after e2, and 0 if e1 is identical to e2.\nOrder compares structurally (the same canonical order as Sort), not by numerical value, and is compilable.");
    symtab_set_docstring("Sort", "Sort[list] sorts the elements of list into canonical order.\nSort[list, p] sorts using the ordering function p.");
    symtab_set_docstring("Ordering", "Ordering[list] gives the positions in list at which each successive element of Sort[list] appears, so that list[[Ordering[list]]] is Sort[list].\nOrdering[list, n] gives the positions of the n smallest elements; Ordering[list, -n] gives the positions of the n largest.\nOrdering[list, seq] is equivalent to Take[Ordering[list], seq], where seq may be an integer n or -n, a {m, n} or {m, n, s} span, UpTo[k], or All.\nOrdering[list, seq, p] orders using the ordering function p, as in Sort[list, p].\nWithout p, ties are broken by original position (Ordering is stable). Ordering works on an expression with any head, and on an Association (ordering its values), always returning a list of integer positions. Ordering has a packed-array fast path and is compilable.");
    symtab_set_docstring("MemberQ", "MemberQ[list, form] returns True if an element of list matches form, and False otherwise.\nMemberQ[list, form, levelspec] tests all parts of list specified by levelspec.\nMemberQ[form] represents an operator form of MemberQ that can be applied to an expression.");
    symtab_set_docstring("Count", "Count[list, pattern] gives the number of elements in list that match pattern.\nCount[expr, pattern, levelspec] gives the total number of subexpressions matching pattern that appear at the levels in expr specified by levelspec.\nCount[pattern] represents an operator form of Count that can be applied to an expression.");

    // Series
    symtab_set_docstring("Series",
        "Series[f, {x, x0, n}]\n"
        "\tgenerates a power-series expansion of f about x = x0 up to order (x - x0)^n.\n"
        "Series[f, x -> x0]\n"
        "\tgenerates the leading term of a power-series expansion of f about x = x0.\n"
        "Series[f, {x, x0, nx}, {y, y0, ny}, ...]\n"
        "\titeratively expands f, first in x, then in y, etc.\n"
        "Series handles Taylor, Laurent (negative powers), and Puiseux (fractional powers)\n"
        "\texpansions, as well as logarithmic and symbolic-exponent cases such as x^x\n"
        "\tand (1+x)^n.\n"
        "Series[f, {x, Infinity, n}] expands around x = Infinity by substituting x -> 1/u.\n"
        "The Assumptions -> assm option (also read from an ambient Assuming[...] scope or\n"
        "\t$Assumptions) uses the sign/reality/domain of parameters and the expansion\n"
        "\tvariable to simplify coefficients (Sqrt[a^2] -> a, Abs[a] -> a, Log[a^p] ->\n"
        "\tp Log[a] for a > 0), pick the Log branch of the integral family at x = 0, and\n"
        "\texpand non-analytic heads (Abs[x], Sign[x], UnitStep[x], Conjugate[x]).\n"
        "The result of Series is a SeriesData object; use Normal to convert it back to\n"
        "\tan ordinary expression by dropping the O-term.\n"
        "Series is Protected and does not hold its arguments; the expansion variable\n"
        "\tmust evaluate to a symbol, or the call is left unevaluated with Series::ivar.");
    symtab_set_docstring("SeriesCoefficient",
        "SeriesCoefficient[f, {x, x0, k}]\n"
        "\tgives the coefficient of (x - x0)^k in the power-series expansion of f\n"
        "\tabout x = x0, for any f that Series can expand. k is an integer, or a\n"
        "\trational exponent of a Puiseux series; at x0 = Infinity k indexes the\n"
        "\tpowers of 1/x. Protected; the expansion variable must evaluate to a symbol.\n"
        "SeriesCoefficient[f, {x, x0, m}, {y, y0, n}, ...]\n"
        "\tthe coefficient of x^m, then of y^n in that, ...; left unevaluated when a\n"
        "\tlevel cannot be computed.\n"
        "SeriesCoefficient[f, spec, Assumptions -> assm]\n"
        "\texpands under the assumptions assm.\n"
        "SeriesCoefficient[series, {x, x0, k}] reads the coefficient out of a SeriesData\n"
        "\tin x about x0 (unevaluated past its O-term).\n"
        "SeriesCoefficient[series, n]\n"
        "\tgives the coefficient of (x - x0)^n in an existing SeriesData: 0 below the\n"
        "\tfirst term, Indeterminate at or past the O-term. {n1, n2, ...} indexes a\n"
        "\tnested multivariate series.");
    symtab_set_docstring("Normal",
        "Normal[expr]\n"
        "\tconverts expr to a normal expression. If expr is a SeriesData object, the\n"
        "\tO-term is dropped and the truncated polynomial (or Laurent/Puiseux sum) is\n"
        "\treturned. Normal[s] gives the dense array a SparseArray represents (packed\n"
        "\twhen its values and background are machine numbers of one type), Normal[assoc]\n"
        "\tits list of rules and Normal[ndarray] its nested List. SparseArrays and\n"
        "\tSeriesData nested inside expr are converted too. Other expressions pass\n"
        "\tthrough unchanged.");
    symtab_set_docstring("SparseArray",
        "SparseArray[{pos1 -> v1, pos2 -> v2, ...}] gives a sparse array whose elements are\n"
        "\tzero except the vi at positions posi.\n"
        "SparseArray[list] gives a sparse array version of list.\n"
        "SparseArray[data, {d1, d2, ...}] gives a d1 x d2 x ... sparse array.\n"
        "SparseArray[data, dims, val] takes unspecified elements to be val.\n"
        "Rules may be {pos1, pos2, ...} -> {v1, v2, ...}, a pattern patt -> v or patt :> v\n"
        "\t(every matching position), or Band[start(, end(, step))] -> v (a diagonal, vector\n"
        "\tor subblocks); the first rule for a position wins. SparseArray[s] removes explicit\n"
        "\tbackground entries. The result is a raw object in the standard form\n"
        "\tSparseArray[Automatic, dims, val, {1, {rowptr, colidx}, vals}]; Normal gives the\n"
        "\tdense array, and Listable functions (Plus, Times, Sin, ...) act element-wise.\n"
        "\ts[\"prop\"] gives a property: \"NonzeroPositions\", \"NonzeroValues\",\n"
        "\t\"Background\", \"Density\", \"RowPointers\", \"ColumnIndices\", \"Properties\", ...");
    symtab_set_docstring("ArrayRules",
        "ArrayRules[s] gives the rules {pos1 -> v1, ..., {_, _, ...} -> val} specifying\n"
        "\tthe sparse array s (or the array a list represents).\n"
        "ArrayRules[s, val] gives the rules with val as the default element.");
    symtab_set_docstring("ArrayQ",
        "ArrayQ[expr] gives True if expr is a full array (a list, or a SparseArray, with\n"
        "\tevery element at the same depth).\n"
        "ArrayQ[expr, patt] requires the depth to match patt.\n"
        "ArrayQ[expr, patt, test] requires test to give True on every part at the\n"
        "\tlevel tested (Lists included): level n for an integer patt n, else the\n"
        "\tdeepest level to which expr is rectangular.");
    symtab_set_docstring("ArrayDepth",
        "ArrayDepth[expr] gives the depth to which expr is a full array (0 for an atom).");
    symtab_set_docstring("Band",
        "Band[{i, j, ...}] represents the positions on a diagonal starting at {i, j, ...}.\n"
        "Band[start, end] and Band[start, end, step] bound the band and set its stride.\n"
        "Used in SparseArray[Band[...] -> v, dims].");
    symtab_set_docstring("SeriesData",
        "SeriesData[x, x0, {a0, a1, ...}, nmin, nmax, den]\n"
        "\trepresents a power series in the variable x about the point x0.\n"
        "\tThe ai are the coefficients in the power series. The powers of\n"
        "\t(x - x0) that appear are nmin/den, (nmin+1)/den, ..., (nmax-1)/den,\n"
        "\tand an O[x - x0]^(nmax/den) term represents the omitted higher-order terms.\n"
        "SeriesData objects are generated by Series.\n"
        "SeriesData objects print as sums of coefficients multiplied by powers of x - x0;\n"
        "\tInputForm prints the literal SeriesData[...] form instead.\n"
        "Normal[expr] converts a SeriesData object into a normal expression, dropping the O-term.");

    // Polynomials
    symtab_set_docstring("Expand", "Expand[expr] expands out products and powers in expr.\nExpand[expr, patt] leaves unexpanded any parts of expr that are free of the pattern patt.");
    symtab_set_docstring("PowerExpand",
        "PowerExpand[expr]\n\texpands (a b)^c to a^c b^c and (a^b)^c to a^(b c), and expands\n"
        "\tLog and Arg of products and powers.\n"
        "PowerExpand[expr, {x1, x2, ...}]\n\texpands only with respect to the listed variables.\n"
        "The transformations are correct in general only when c is an integer or a and b\n"
        "\tare positive reals; PowerExpand otherwise disregards branch cuts.\n"
        "With the Assumptions option, Assumptions->True gives a universally-correct result\n"
        "\tand Assumptions->assum a result valid under assum.\n"
        "PowerExpand threads over lists, equations, inequalities, and logic functions.");
    symtab_set_docstring("ExpandNumerator",
        "ExpandNumerator[expr]\n\texpands out products and powers that appear in the numerator of expr.\n"
        "ExpandNumerator works on terms that have positive integer exponents.\n"
        "ExpandNumerator applies only to the top level in expr.\n"
        "ExpandNumerator does not separate the fraction; Expand does.\n"
        "ExpandNumerator leaves the denominator unexpanded.\n"
        "ExpandNumerator automatically threads over lists, as well as equations,\n"
        "\tinequalities, and logic functions.");
    symtab_set_docstring("ExpandDenominator",
        "ExpandDenominator[expr]\n\texpands out products and powers that appear as denominators in expr.\n"
        "ExpandDenominator works only on negative integer powers.\n"
        "ExpandDenominator applies only to the top level in expr.\n"
        "ExpandDenominator leaves the numerator unexpanded.\n"
        "ExpandDenominator automatically threads over lists, as well as equations,\n"
        "\tinequalities, and logic functions.");
    symtab_set_docstring("ExpandAll",
        "ExpandAll[expr]\n\texpands out all products and integer powers in any part of expr.\n"
        "ExpandAll[expr, patt]\n\tavoids expanding parts of expr that do not contain terms matching patt.\n"
        "ExpandAll effectively maps Expand and ExpandDenominator onto every part of expr,\n"
        "\tincluding function heads, arguments, exponents, and denominators.\n"
        "ExpandAll automatically threads over lists, as well as equations,\n"
        "\tinequalities, and logic functions.");
    symtab_set_docstring("Coefficient",
        "Coefficient[expr, form]\n"
        "\tgives the coefficient of form^1 in expr.  form is matched\n"
        "\tstructurally against the bases of products in the expanded form\n"
        "\tof expr.\n"
        "Coefficient[expr, form, n]\n"
        "\tgives the coefficient of form^n.  n may be a non-negative integer\n"
        "\tor (for Laurent / Puiseux expressions) a rational.");
    symtab_set_docstring("CoefficientList", "CoefficientList[poly, var] gives a list of coefficients of powers of var in poly, starting with power 0.\nCoefficientList[poly, {var1, var2, ...}] gives an array of coefficients of the variables.");
    symtab_set_docstring("MonomialList",
        "MonomialList[poly] gives the list of monomials of poly, using Variables[poly].\n"
        "MonomialList[poly, {x1, x2, ...}] uses the given variables; MonomialList[poly, vars, order]\n"
        "sorts by order. order is \"Lexicographic\" (default), \"DegreeLexicographic\",\n"
        "\"DegreeReverseLexicographic\", \"NegativeLexicographic\", \"NegativeDegreeLexicographic\",\n"
        "\"NegativeDegreeReverseLexicographic\", or an explicit weight matrix. Modulus -> m reduces\n"
        "coefficients modulo m. vars may be All (equivalent to Variables[poly]).");
    symtab_set_docstring("CoefficientRules",
        "CoefficientRules[poly, {x1, x2, ...}] gives {expvec -> coeff, ...} for the monomials of poly.\n"
        "CoefficientRules[poly] uses Variables[poly]; CoefficientRules[poly, vars, order] sorts by order\n"
        "(same settings as MonomialList). Modulus -> m reduces coefficients modulo m. Works whether or\n"
        "not poly is expanded. FromCoefficientRules is the inverse.");
    symtab_set_docstring("FromCoefficientRules",
        "FromCoefficientRules[{expvec -> coeff, ...}, {x1, x2, ...}] reconstructs the polynomial\n"
        "Sum[coeff * x1^e1 * x2^e2 * ..., over rules]. The exponent vectors must match the number of\n"
        "variables. Inverse of CoefficientRules.");
    symtab_set_docstring("PolynomialReduce",
        "PolynomialReduce[poly, {p1, ..., pn}, {x1, ..., xk}] gives {{a1, ..., an}, b} with\n"
        "a1 p1 + ... + an pn + b == poly and b minimal: no term of b is divisible by any leading\n"
        "term of the pi. PolynomialReduce[poly, polys] uses Variables. Options as for GroebnerBasis:\n"
        "MonomialOrder (Lexicographic default), CoefficientDomain (RationalFunctions default;\n"
        "Rationals), Modulus -> p (over GF(p)), ParameterVariables. Free symbols outside the\n"
        "variable list are coefficient-field parameters. If the pi are a Groebner basis, b is the\n"
        "unique normal form.");
    symtab_set_docstring("Exponent",
        "Exponent[expr, form] gives the maximum power with which form appears in the\n"
        "expanded form of expr.\n"
        "Exponent[expr, form, h] applies h to the set of exponents (default Max).\n"
        "form may be a symbol, a kernel, or a product of terms; expr need not be\n"
        "expanded.  Exponent is purely syntactic (no zero-coefficient recognition).\n"
        "Exponent[0, x] is -Infinity.  Exponent[expr, {f1, f2, ...}] gives the list of\n"
        "exponents for each fi.");
    symtab_set_docstring("PolynomialGCD",
        "PolynomialGCD[poly1, poly2, ...] gives the greatest common divisor of the polynomials.\n"
        "Option Extension -> alpha computes the GCD over Q(alpha); Extension -> Automatic\n"
        "detects the extension from the operands. Coefficients in a number field are\n"
        "handled in either spelling, radical or AlgebraicNumber, in any number of\n"
        "variables. The result is determined only up to a constant of the field.\n"
        "Modulus -> p (p prime) gives the monic GCD over GF(p), in any number of variables.");
    symtab_set_docstring("PolynomialLCM",
        "PolynomialLCM[poly1, poly2, ...] gives the least common multiple of the polynomials.\n"
        "Option Extension -> alpha computes the LCM over Q(alpha) via\n"
        "lcm(a, b) = a*b / PolynomialGCD[a, b, Extension -> alpha].\n"
        "Default Extension -> None computes over the rationals.\n"
        "Modulus -> p (p prime) computes the LCM over GF(p).");
    symtab_set_docstring("PolynomialExtendedGCD", "PolynomialExtendedGCD[poly1, poly2, x] gives the extended GCD of poly1 and poly2 treated as univariate polynomials in x.");
    symtab_set_docstring("PolynomialQuotient",
        "PolynomialQuotient[p, q, x] gives the quotient of p and q, treated as polynomials in x, with any remainder dropped.\n"
        "Option: Extension -> alpha (default None) divides over Q(alpha) using the Q(alpha)[x] long-division substrate; Sqrt[c], c^(1/n), and I are recognised forms for alpha.\n"
        "Extension -> None and Extension -> Automatic are accepted and currently behave as the default (no extension).");
    symtab_set_docstring("PolynomialRemainder",
        "PolynomialRemainder[p, q, x] gives the remainder from dividing p by q, treated as polynomials in x.\n"
        "Option: Extension -> alpha (default None) computes the remainder over Q(alpha); see PolynomialQuotient for the recognised alpha forms.");
    symtab_set_docstring("Collect",
        "Collect[expr, x]\n"
        "\texpands expr and gathers terms with the same power of x, returning\n"
        "\ta sum of the form Sum[c_k x^k] with each c_k free of x.\n"
        "Collect[expr, {x1, x2, ...}]\n"
        "\tcollects with respect to each xi in turn (nested grouping).\n"
        "Collect[expr, x, f]\n"
        "\tapplies f to each coefficient before re-assembling the sum, useful\n"
        "\tfor f = Simplify or f = Factor.");
    symtab_set_docstring("PolynomialMod",
        "PolynomialMod[poly, m]\n"
        "\treduces poly modulo m.  If m is an integer, each coefficient of\n"
        "\tpoly is reduced to a canonical residue in {0, ..., m-1}.  If m is a\n"
        "\tpolynomial, multiples of m are subtracted without ever dividing:\n"
        "\ta step needs the leading coefficient of m to divide the term's\n"
        "\tcoefficient (unlike PolynomialRemainder), so PolynomialMod[x^3, 2x - 1]\n"
        "\tis x^3.\n"
        "PolynomialMod[poly, {m1, m2, ...}]\n"
        "\treduces modulo each mi in turn.  Attributes: Protected (not\n"
        "\tListable, so a List of moduli is one modulus set); a List, equation\n"
        "\tor logical combination as poly is threaded over.");
    symtab_set_docstring("FactorSquareFree",
        "FactorSquareFree[poly]\n"
        "\twrites poly as a product of pairwise coprime square-free factors, each\n"
        "\traised to its multiplicity.  Options:\n"
        "\t  Extension -> None | alpha | {a1, ...}   decompose over Q(alpha)\n"
        "\t  Modulus -> 0 | p                         over GF(p), p prime\n"
        "\tA rational function decomposes its numerator and denominator; the\n"
        "\tfunction threads over lists, equations, inequalities and logical\n"
        "\tcombinations.  The numerical content stands in front and each factor\n"
        "\thas a positive leading coefficient.  Cheaper than Factor when only\n"
        "\tmultiplicities are wanted.\n"
        "Method: FLINT's multivariate square-free decomposition over Q or GF(p);\n"
        "Yun's algorithm on expressions without FLINT.");
    symtab_set_docstring("Factor",
        "Factor[poly]\n"
        "\tfactors a polynomial over the rationals into irreducible factors:\n"
        "\tthe numerical content in front, then each factor primitive over the\n"
        "\tintegers with a positive leading coefficient (lexicographic, the\n"
        "\tvariables in canonical order), repeated factors as powers.\n"
        "Factor[poly, opts]\n"
        "\t  Extension -> None | Automatic | alpha | {a1, ...}\n"
        "\t\tfactor over Q(alpha) (alpha algebraic, e.g. Sqrt[2], 2^(1/3), I);\n"
        "\t\tAutomatic uses the algebraic numbers in poly.  The generators rank\n"
        "\t\tabove the variables in the leading term, so the term in alpha\n"
        "\t\tleads and is positive: x^2 - 2 over Q(Sqrt[2]) is\n"
        "\t\t-((Sqrt[2] - x) (Sqrt[2] + x)).  I is a coefficient, not a\n"
        "\t\tgenerator: x^2 + 1 over Q(I) is (-I + x) (I + x)\n"
        "\t  GaussianIntegers -> True   factor over the Gaussian rationals Q(I)\n"
        "\t  Modulus -> 0 | p           factor over GF(p) for a prime p of any size\n"
        "\t\t(monic factors, coefficients in [0, p))\n"
        "\t  Trig -> False | True       accepted; no trigonometric rewriting\n"
        "A rational function factors its numerator and denominator; Factor threads\n"
        "over lists, equations, inequalities and logical combinations.  Products\n"
        "and powers factor base by base without expansion.  Non-polynomial\n"
        "subexpressions (Sin[x], E^x, x^(1/3), f[x]) act as independent\n"
        "variables.  Inexact coefficients are made exact, factored, and numericalised.\n"
        "Messages: nonopt, optx, modp, bmod, mext, facim, nmod, lrgexp (a\n"
        "variable exponent of 2^20 or more).\n"
        "Method: FLINT (fmpz_poly / fmpq_mpoly / fmpz_mod_mpoly factorisation,\n"
        "cyclotomic splitting of x^n +- 1) and Trager's norm method for algebraic\n"
        "extensions; Berlekamp-Zassenhaus and Hensel lifting without FLINT.");
    symtab_set_docstring("FactorList",
        "FactorList[poly]\n"
        "\tgives the irreducible factors of poly with their exponents, as\n"
        "\t{{c, 1}, {f1, e1}, ...}.  The first entry is the numerical factor; a\n"
        "\trational one p/q is listed as {p, 1}, {q, -1} ({p, 1} omitted when p\n"
        "\tis 1).  Denominator factors have negative exponents.  Takes Factor's\n"
        "\toptions (Extension, GaussianIntegers, Modulus, Trig).  FactorList does\n"
        "\tnot thread: a list or an equation is a single factor of itself.");
    symtab_set_docstring("FactorSquareFreeList",
        "FactorSquareFreeList[poly]\n"
        "\tgives the square-free factors of poly with their multiplicities, as\n"
        "\t{{c, 1}, {f1, e1}, ...}, the numerical factor first (a rational one as\n"
        "\t{p, 1}, {q, -1}).  Takes FactorSquareFree's options (Extension,\n"
        "\tModulus, Trig) and does not thread over lists or equations.");
    symtab_set_docstring("FactorTerms",
        "FactorTerms[poly]\n"
        "\tpulls out the overall numerical factor of poly, signed so that the\n"
        "\tremaining polynomial has a positive leading term.\n"
        "FactorTerms[poly, x]\n"
        "\talso pulls out the factor that does not depend on x (the content).\n"
        "FactorTerms[poly, {x1, x2, ...}]\n"
        "\tpulls out the factor free of all the xi, then of progressively fewer.\n"
        "Modulus -> p reduces the coefficients mod p first.  FactorTerms threads\n"
        "over lists, equations, inequalities and logical combinations.");
    symtab_set_docstring("FactorTermsList",
        "FactorTermsList[poly]\n"
        "\tgives {c, rest}: the overall numerical factor c (rational, signed so\n"
        "\tthat rest has a positive leading term, including the integer content\n"
        "\tof a denominator) and poly / c.  FactorTermsList[0] is {1, 0}.\n"
        "FactorTermsList[poly, {x1, x2, ...}]\n"
        "\tgives {c, f0, f1, ..., rest}: c numerical, f0 free of all the xi,\n"
        "\tand each further factor depending on progressively more of them.\n"
        "Modulus -> p reduces the coefficients mod p first.");
    symtab_set_docstring("Variables",
        "Variables[poly]\n"
        "\tgives the sorted list of independent variables that appear as bases\n"
        "\tof non-numeric subexpressions in poly.\n"
        "Walks the expression tree and collects symbols and compound forms\n"
        "(e.g. Sin[x], a[i]) that occur outside numeric arithmetic; duplicates\n"
        "are removed via canonical order.");
    symtab_set_docstring("Decompose",
        "Decompose[poly, x]\n"
        "\tdecomposes the univariate polynomial poly into the deepest possible\n"
        "\tcomposition {p1, p2, ..., pk} such that poly == p1[p2[...[pk[x]]...]],\n"
        "\twith each pi a polynomial of degree >= 2 in x.\n"
        "\tReturns {poly} if no nontrivial decomposition exists.");
    symtab_set_docstring("HornerForm",
        "HornerForm[poly]\n"
        "\trewrites the univariate polynomial poly in nested (Horner) form,\n"
        "\twhich evaluates in n multiplications and n additions instead of\n"
        "\tthe naive 2n.\n"
        "HornerForm[poly, var]\n"
        "\tuses var as the recursion variable for multivariate poly.\n"
        "HornerForm[poly1 / poly2, vars1, vars2]\n"
        "\tputs a rational function in Horner form, nested with respect to\n"
        "\tvars1 in the numerator and vars2 in the denominator.");
    symtab_set_docstring("MinimalPolynomial",
        "MinimalPolynomial[s, x]\n"
        "\tgives the lowest-degree polynomial in x with integer coefficients,\n"
        "\tpositive leading coefficient and content 1, having the algebraic\n"
        "\tnumber s as a root.  s may be built from rationals, radicals, the\n"
        "\timaginary unit, roots of unity, and Root[] objects.\n"
        "MinimalPolynomial[s]\n"
        "\tgives the minimal polynomial as a pure function.\n"
        "MinimalPolynomial[s, x, Extension -> a]\n"
        "\tgives the characteristic polynomial of s in Q(a) over Q(a).\n"
        "\tComputed by resultant elimination of the radicals; threads over\n"
        "\tlists.");
    symtab_set_docstring("Resultant",
        "Resultant[p, q, var]\n"
        "\tgives the resultant of p and q as polynomials in var: the unique\n"
        "\tinteger / polynomial scalar that vanishes iff p and q share a\n"
        "\troot in var.  Computed via a Sylvester-matrix determinant or, in\n"
        "\tthe exact path, a subresultant pseudo-remainder sequence.");
    symtab_set_docstring("Discriminant",
        "Discriminant[poly, var]\n"
        "\tgives the discriminant of poly with respect to var: up to sign and\n"
        "\tleading-coefficient scaling, Resultant[poly, D[poly, var], var] /\n"
        "\tlc[poly, var].  Vanishes iff poly has a repeated root in var.");
    symtab_set_docstring("Subresultants",
        "Subresultants[poly1, poly2, var]\n"
        "\tgives the list of principal subresultant coefficients of poly1 and\n"
        "\tpoly2 with respect to var.  The list has length\n"
        "\tMin[Exponent[poly1, var], Exponent[poly2, var]] + 1, its first\n"
        "\telement is Resultant[poly1, poly2, var], and the first k entries\n"
        "\tvanish exactly when the polynomials share k roots (with\n"
        "\tmultiplicity).  Computed by a subresultant polynomial-remainder\n"
        "\tsequence, or a Sylvester-minor determinant for algebraic\n"
        "\tcoefficients.");
    symtab_set_docstring("SubresultantPolynomials",
        "SubresultantPolynomials[poly1, poly2, var]\n"
        "\tgives the list of subresultant polynomials {S_0, ..., S_m} of\n"
        "\tpoly1 and poly2 with respect to var, where m = Exponent[poly2,\n"
        "\tvar].  The list has length m + 1, its first element is\n"
        "\tResultant[poly1, poly2, var], and the coefficient of var^j in S_j\n"
        "\tis the j-th principal subresultant coefficient.  Requires\n"
        "\tExponent[poly1, var] >= Exponent[poly2, var] and exact\n"
        "\tcoefficients.  Computed by a subresultant polynomial-remainder\n"
        "\tsequence, with a determinant-polynomial fallback for algebraic\n"
        "\tcoefficients.");
    symtab_set_docstring("GroebnerBasis",
        "GroebnerBasis[{p1, p2, ...}, {x1, x2, ...}]\n"
        "\tgives a list of polynomials that form a Gröbner basis for the\n"
        "\tideal generated by the pi over Q[x1, x2, ...].\n"
        "GroebnerBasis[{p1, ...}, {x1, ...}, {y1, ...}]\n"
        "\teliminates the yi and returns a Gröbner basis of the elimination\n"
        "\tideal in {x1, ...}.\n"
        "Free symbols in pi that are not in vars (and not a known constant\n"
        "\tlike Pi, E, EulerGamma, ...) are auto-promoted to coefficient-ring\n"
        "\tparameters and survive in the basis polynomials.\n"
        "Options: MonomialOrder -> Lexicographic (default) |\n"
        "\tDegreeReverseLexicographic | EliminationOrder | a weight matrix\n"
        "\t{{...}, ...} of integers (one column per variable, defining a\n"
        "\tcustom term order); CoefficientDomain -> Rationals (default) |\n"
        "\tIntegers | RationalFunctions | InexactNumbers[prec];\n"
        "\tModulus -> p (a prime below 2^31) computes the basis over GF(p);\n"
        "\tSort -> True reverses the main-variable list;\n"
        "\tParameterVariables -> p or {p1, ...} marks parameters explicitly\n"
        "\t(the main-variable list is then optional and is auto-derived\n"
        "\tfrom the polys).\n"
        "Method -> Automatic (default) | \"F4\" | \"F5\" | \"Buchberger\" |\n"
        "\t\"GroebnerWalk\".  Automatic runs Faugere's F4 for every GF(p)\n"
        "\tbasis (Modulus -> p, and each prime of the multi-modular routes\n"
        "\tover Q, combined by CRT and rational reconstruction) and\n"
        "\tBuchberger's algorithm elsewhere; \"F4\" forces the modular\n"
        "\troutes over Q (GroebnerBasis::f4na when F4 cannot apply, e.g.\n"
        "\tCoefficientDomain -> Integers or MonomialOrder ->\n"
        "\tEliminationOrder); \"Buchberger\" switches F4 off;\n"
        "\t\"GroebnerWalk\" converts a degree-reverse-lexicographic basis to\n"
        "\tthe target order; \"F5\" is \"F4\" with the signature-based F5\n"
        "\t(rewrite-basis form) as the GF(p) engine instead of F4: no\n"
        "\tS-pair of a regular sequence reduces to zero (GroebnerBasis::f5na\n"
        "\twhen it cannot apply).  The basis is the same reduced basis\n"
        "\twhatever the method.\n"
        "Method -> {method, \"Certify\" -> False} (method optional, default\n"
        "\tAutomatic) skips the exact proof over Q: the lifted basis is\n"
        "\taccepted once it reproduces one more prime's image and every\n"
        "\tinput reduces to 0 by it.  The result is correct with high\n"
        "\tprobability but NOT proven (a basis of a larger ideal, or with\n"
        "\twrong coefficients, is possible in principle); a failed input\n"
        "\tcheck falls back to more primes and then to the certified route.\n"
        "\tThe default, \"Certify\" -> True, is proven.  Applies to this call\n"
        "\tonly (never to Solve, Reduce, ... run inside or after it); a\n"
        "\tno-op over GF(p).  Other settings emit\n"
        "\tGroebnerBasis::nimpl and fall back; a non-prime Modulus emits\n"
        "\tGroebnerBasis::modnotimpl and the basis is computed over Q.\n"
        "Polynomial equations (Equal[a, b]) are accepted in place of\n"
        "\tpolynomials; each is rewritten as a - b before computation.\n"
        "TimeConstrained[GroebnerBasis[...], t] aborts cleanly via the\n"
        "\tcooperative deadline hook.  Lex order can be exponentially slow\n"
        "\ton systems with 3+ variables; switch to MonomialOrder ->\n"
        "\tDegreeReverseLexicographic for hard inputs.");
    symtab_set_docstring("Eliminate",
        "Eliminate[eqns, vars]\n"
        "\teliminates vars between a list/conjunction of simultaneous\n"
        "\tequations lhs == rhs, returning a balanced Equal[] or an\n"
        "\tAnd[] of Equal[]s in the remaining variables (True if the\n"
        "\telimination ideal is empty, False if the system is\n"
        "\tinconsistent). Works on polynomial equations over Q via a\n"
        "\tlexicographic Gröbner basis with elimination block. A\n"
        "\tprincipal-branch inverse-function pre-pass peels single Sin/\n"
        "\tCos/Tan/Sinh/Cosh/Tanh/Exp/Log wrappers and emits\n"
        "\tEliminate::ifun; non-polynomial systems otherwise return\n"
        "\tunevaluated with Eliminate::nlin.\n"
        "Method -> Automatic (default) | \"F4\" | \"F5\" | \"Buchberger\" |\n"
        "\t\"GroebnerWalk\" selects the engine of that basis, with the\n"
        "\tmeanings of GroebnerBasis's Method option; the eliminant is the\n"
        "\tsame whatever the method.  {method, \"Certify\" -> False} takes\n"
        "\tthe unproven lift over Q, as for GroebnerBasis (this call only).");
    symtab_set_docstring("SolveAlways",
        "SolveAlways[eqns, vars]\n"
        "\tfinds values of parameters appearing in eqns but not in vars\n"
        "\tsuch that eqns hold for every value of vars.\n"
        "Equations may be Equal[lhs, rhs] or a List/And of such.\n"
        "Reduction: each lhs - rhs is treated as a polynomial in vars\n"
        "\tvia CoefficientList; every coefficient must vanish, and the\n"
        "\tresulting system is passed to Solve with the remaining\n"
        "\tsymbols (the parameters) as unknowns.  Returns {} when there\n"
        "\tare no parameters to solve for.");
    symtab_set_docstring("AlgebraicNumber",
        "AlgebraicNumber[theta, {c0, c1, ..., cn}]\n"
        "\trepresents the algebraic number c0 + c1 theta + ... + cn theta^n in the\n"
        "\tfield Q(theta).\n"
        "The generator theta may be given as a radical, a Root object, or another\n"
        "\tAlgebraicNumber; the coefficients ci must be integers or rationals.\n"
        "The object is automatically reduced so that theta is an algebraic integer\n"
        "\tand the coefficient list has length equal to the degree of the minimal\n"
        "\tpolynomial of theta.  AlgebraicNumber objects in the same field are\n"
        "\tcombined by arithmetic; those representing a rational number reduce to\n"
        "\texplicit rational form.  They are treated as numeric quantities: N gives\n"
        "\ttheir value to any precision and RootReduce converts them to Root\n"
        "\tobjects.  Attributes: NHoldAll, Protected.");
    symtab_set_docstring("ToNumberField",
        "ToNumberField[a, theta]\n"
        "\texpresses the algebraic number a in the field Q(theta) as an\n"
        "\tAlgebraicNumber object, or remains unevaluated if a is not in Q(theta).\n"
        "ToNumberField[{a1, a2, ...}, theta] expresses each ai in Q(theta).\n"
        "ToNumberField[{a1, a2, ...}] expresses the ai in a common extension field\n"
        "\tgenerated by a single algebraic number; ToNumberField[{a1, ...}, All]\n"
        "\tuses the smallest common extension field.\n"
        "ToNumberField[x] converts any algebraic number to an explicit\n"
        "\tAlgebraicNumber object.  The ai and theta may be radicals, Root objects,\n"
        "\tor AlgebraicNumber objects.  Attribute: Protected.");
    symtab_set_docstring("AlgebraicNumberPolynomial",
        "AlgebraicNumberPolynomial[a, x]\n"
        "\tgives the polynomial in x corresponding to the AlgebraicNumber object a.\n"
        "For a = AlgebraicNumber[theta, {c0, c1, ..., cn}], the result is the\n"
        "\tpolynomial c0 + c1 x + ... + cn x^n, from which a is recovered by\n"
        "\treplacing x with theta.  An integer or rational a is the constant\n"
        "\tpolynomial and is returned unchanged; any other argument stays\n"
        "\tunevaluated.  Threads over lists.  Attributes: Listable, Protected.");
    symtab_set_docstring("AlgebraicNumberDenominator",
        "AlgebraicNumberDenominator[a]\n"
        "\tgives the smallest positive integer n such that n a is an algebraic\n"
        "\tinteger.  a may be a rational, a radical, a Root object, or an\n"
        "\tAlgebraicNumber object; for an algebraic integer the denominator is 1.\n"
        "\tThreads over lists.  Requires FLINT.  Attributes: Listable, Protected.");
    symtab_set_docstring("AlgebraicNumberNorm",
        "AlgebraicNumberNorm[a]\n"
        "\tThe field norm of the algebraic number a over the rationals: the product of its\n"
        "\tconjugates, i.e. of the roots of its minimal polynomial.\n"
        "AlgebraicNumberNorm[a, Extension -> theta]\n"
        "\tThe norm relative to Q(theta), for a in Q(theta) (else ToNumberField::nnfel).\n"
        "\ta may be a rational, a radical expression, GoldenRatio, a Root or an AlgebraicNumber;\n"
        "\tanything else gives AlgebraicNumberNorm::nalg and stays unevaluated.\n"
        "\tOption: Extension -> None (default) | Automatic | theta. Listable.");
    symtab_set_docstring("AlgebraicNumberTrace",
        "AlgebraicNumberTrace[a]\n"
        "\tgives the field trace of the algebraic number a: the sum of the\n"
        "\tconjugates of a over the rationals, equivalently the sum of the\n"
        "\troots of a's minimal polynomial.  a may be an integer, a rational, a\n"
        "\tradical, GoldenRatio, a Root object, or an AlgebraicNumber object.\n"
        "\tAlgebraicNumberTrace[a, Extension -> theta] gives the trace relative to\n"
        "\tthe field Q(theta), for a an element of Q(theta).  Threads over lists.\n"
        "\tRequires FLINT.  Attributes: Listable, Protected.");
    symtab_set_docstring("NumberFieldIntegralBasis",
        "NumberFieldIntegralBasis[a]\n"
        "\tgives an integral basis for the field Q(a) generated by the algebraic\n"
        "\tnumber a: a list of algebraic integers that generate the ring of\n"
        "\tintegers O_K of Q(a) as a module over the integers.  The equation order\n"
        "\tZ[a] is enlarged to O_K by Round 2 (Pohst-Zassenhaus) when it is not\n"
        "\talready maximal, so the basis is correct for non-monogenic fields.  a\n"
        "\tmay be a radical, a Root object, or an AlgebraicNumber object; the basis\n"
        "\tit produces may not be unique.  Threads over lists.  Requires FLINT.\n"
        "\tAttributes: Listable, Protected.");
    symtab_set_docstring("AlgebraicIntegerQ",
        "AlgebraicIntegerQ[x]\n"
        "\tgives True if x is an algebraic integer (a root of a monic polynomial\n"
        "\twith integer coefficients) and False otherwise.  Rational integers are\n"
        "\talgebraic integers; non-integer rationals and non-algebraic quantities\n"
        "\tare not.  Requires FLINT.  Attribute: Protected.");
    symtab_set_docstring("ToRadicals",
        "ToRadicals[expr]\n"
        "\tattempts to express all Root objects in expr in terms of radicals.\n"
        "\n"
        "ToRadicals can always give expressions in terms of radicals when the\n"
        "\thighest degree of the polynomial that appears in any Root object is\n"
        "\tfour.  Binomial Root objects of the form Root[Function[a #^n + b], k]\n"
        "\tare also reduced to radicals for any degree n.  Other Root objects\n"
        "\tof degree five or higher are returned unchanged.\n"
        "If Root objects in expr contain parameters, ToRadicals[expr] may yield\n"
        "\ta result that is not equal to expr for all values of the parameters.\n"
        "ToRadicals automatically threads over lists, equations, inequalities,\n"
        "\tand logic functions.");
    symtab_set_docstring("Numerator",
        "Numerator[expr]\n"
        "\tgives the numerator of expr regarded as a rational expression.\n"
        "\tPicks out factors of expr that do not carry a superficially negative\n"
        "\texponent; constants and symbols pass through as-is.");
    symtab_set_docstring("Denominator",
        "Denominator[expr]\n"
        "\tgives the denominator of expr regarded as a rational expression.\n"
        "\tCollects factors of expr that carry a superficially negative\n"
        "\texponent, inverted; returns 1 when no such factors exist.");
    symtab_set_docstring("Cancel",
        "Cancel[expr]\n"
        "\tcancels out common factors in the numerator and denominator of expr.\n"
        "Cancel[expr, opts]\n"
        "\tcancels with the options opts.\n"
        "\n"
        "Cancel acts on each term of a sum separately and does not combine the terms; a term "
        "with nothing to cancel is returned unchanged. Factors are kept as given and split only "
        "as far as a common factor requires: Cancel[(x^2 - 1)^2/((x - 1)(x + 5))] gives "
        "(-1 + x) (1 + x)^2/(5 + x).\n"
        "Variables may be symbols, Log, inverse trigonometric functions, E^u (powers E^(k u) "
        "count as powers of E^u) and inert indexed variables such as x[3].\n"
        "Options: Extension -> None (default) treats algebraic numbers such as Sqrt[2] as "
        "independent; Extension -> alpha or Automatic cancels over Q(alpha) or over the field "
        "generated by the algebraic numbers in expr. Gaussian coefficients (I) are always "
        "reduced over Q(I). Modulus -> p (p prime) cancels over the integers modulo p; a "
        "composite modulus gives Cancel::modp. Trig -> False is the default and only setting.\n"
        "Cancel is Listable and threads over equations, inequalities and logical operators.");
    symtab_set_docstring("Together",
        "Together[expr]\n"
        "\tputs the terms of a sum over a common denominator and cancels common factors in "
        "the result.\n"
        "Together[expr, opts]\n"
        "\tcombines with the options opts.\n"
        "\n"
        "Nested sums of fractions are combined at every level. The common denominator is the "
        "least common multiple of the denominators; the numerator is expanded, the denominator is "
        "kept as a product of its factors and the result is in lowest terms: "
        "Together[1/(x - 1) + 1/(x + 1)] gives (2 x)/((-1 + x) (1 + x)). An expression with no denominator is expanded, so like terms "
        "combine: Together[(a + b) f[c] - a f[c]] gives b f[c].\n"
        "Variables may be symbols, Log, inverse trigonometric functions, E^u (E^(2 u) - 1 "
        "factors as (E^u - 1)(E^u + 1)) and inert indexed variables such as x[3]; other "
        "functions are opaque, and their arguments are not combined.\n"
        "Options: Extension -> None (default) treats algebraic numbers such as Sqrt[2] as "
        "independent; Extension -> alpha or Automatic combines and cancels over Q(alpha) or over "
        "the field generated by the algebraic numbers in expr. Gaussian coefficients (I) are "
        "always reduced over Q(I). Modulus -> p (p prime) works over the integers modulo p; a "
        "composite modulus gives Together::modp. Trig -> False is the default and only setting.\n"
        "Together is Listable and threads over equations, inequalities, logical operators and rules.");
    symtab_set_docstring("Rationalize",
        "Rationalize[x]\n"
        "\tconverts an approximate number x to a nearby rational with small denominator.\n"
        "Rationalize[x, dx]\n"
        "\tyields the rational number with smallest denominator that lies within dx of x.\n"
        "\n"
        "Rationalize[x] yields x unchanged if there is no rational number close enough to x to satisfy |p/q - x| < c/q^2, with c = 10^-4.\n"
        "Rationalize[x, dx] works with exact numbers x: the value is first numericalised, then rationalised.\n"
        "Rationalize[x, 0] forces conversion of any inexact number x to rational form, using a tolerance derived from the precision of x.\n"
        "Rationalize threads over compound expressions and Complex[re, im], so e.g. Rationalize[1.2 + 6.7 x] gives 6/5 + (67 x)/10.");
    symtab_set_docstring("Apart",
        "Apart[expr]\n"
        "\trewrites a rational expression as a sum of terms with minimal denominators.\n"
        "Apart[expr, var]\n"
        "\ttreats all variables other than var as constants.\n"
        "Apart[expr, var, opts]\n"
        "\tdecomposes with the options opts.\n"
        "\n"
        "The result is the polynomial part in var plus, for each irreducible factor p of the "
        "denominator with multiplicity k, terms c_j/p^j (j = 1..k) with deg c_j < deg p. Other "
        "variables are parameters: Apart[1/((x + a)(x + b)), x] gives "
        "1/((-a + b)(a + x)) + 1/((a - b)(b + x)). Without var, the last variable in canonical "
        "order is used. A radical of var (Sqrt[x], x^(1/3)) is decomposed through a new "
        "generator.\n"
        "The denominator is factored over the rationals, over Q(I) when expr has Gaussian "
        "coefficients, over Q(alpha) with Extension -> alpha (Automatic: the field of the "
        "algebraic numbers in expr), and over the integers modulo p with Modulus -> p "
        "(p prime; one variable). Trig -> False is the default and only setting.\n"
        "Apart is Listable and threads over equations, inequalities and logical operators.");
    symtab_set_docstring("Simplify",
        "Simplify[expr]\n\tperforms a sequence of algebraic and other transformations on expr and returns the simplest form it finds.\n"
        "Simplify[expr, assum]\n\tdoes simplification using assumptions assum.\n"
        "\n"
        "Options:\n"
        "  Assumptions (default $Assumptions) -- facts assumed while simplifying.\n"
        "  ComplexityFunction (default: leaf count plus integer-digit count, matching Mathematica) -- ranks candidate forms; the lowest-scoring form is returned.\n"
        "  TransformationFunctions (default Automatic) -- the functions applied to try to transform parts of expr. Automatic uses the built-in collection; {f1, f2, ...} uses only the fi; {Automatic, f1, ...} uses the built-in functions together with the fi.\n"
        "  TimeConstraint (default Infinity) -- a per-sub-expression wall-clock budget in seconds; when a sub-expression's search exceeds it, the best form found so far is returned instead of continuing. A list {tLoc, ...} uses tLoc as the per-sub-expression budget.\n"
        "\n"
        "The built-in collection tries Together, Cancel, Expand, Factor, FactorSquareFree, Apart, TrigExpand, TrigFactor, and a TrigToExp/ExpToTrig roundtrip, keeping the smallest result.\n"
        "Under positivity / reality assumptions Simplify also applies Log/Power identities -- Log[a b] -> Log[a] + Log[b], (a b)^c -> a^c b^c, (a^p)^q -> a^(p q), Log[a^p] -> p Log[a] and the like -- whenever the operand-domain conditions are provable from the assumption set.\n"
        "Assumptions can be equations, inequalities, domain specifications such as Element[x, Integers], or logical combinations of these. Lists of assumptions are converted to conjunctions.\n"
        "Simplify automatically threads over lists, equations, inequalities, and logic functions.");
    symtab_set_docstring("TransformationFunctions",
        "TransformationFunctions\n\tis an option for Simplify giving the list of functions to apply to try to transform parts of an expression.\n"
        "TransformationFunctions -> Automatic uses the built-in collection of transformation functions.\n"
        "TransformationFunctions -> {f1, f2, ...} uses only the functions fi.\n"
        "TransformationFunctions -> {Automatic, f1, ...} uses the built-in transformation functions together with the fi.\n"
        "Each function is applied to the whole expression and to its subexpressions; the lowest-complexity result (per ComplexityFunction) is kept.");
    symtab_set_docstring("Assuming",
        "Assuming[assum, expr]\n\tevaluates expr with assum appended to $Assumptions, so that assum is included in the default assumptions used by functions such as Simplify.\n"
        "Assuming converts lists of assumptions to conjunctions.\n"
        "Assuming[assum, expr] is effectively equivalent to Block[{$Assumptions = $Assumptions && assum}, expr], so nested invocations compose and the rebinding of $Assumptions is restored on exit.");
    symtab_set_docstring("Refine",
        "Refine[expr, assum]\n\tgives the form of expr that would be obtained if the symbols in it were replaced by explicit values satisfying the assumptions assum.\n"
        "Refine[expr]\n\tuses the default assumptions specified by any enclosing Assuming constructs ($Assumptions).\n"
        "\n"
        "Options:\n"
        "  Assumptions (default $Assumptions) -- default assumptions to append to assum. Given as an option value, it prevents Refine from also using $Assumptions.\n"
        "  TimeConstraint (default 30) -- how many seconds to spend on any single condition check before giving up on that transformation.\n"
        "\n"
        "Assumptions can be equations, inequalities, domain specifications such as Element[x, Integers], or logical combinations of these. Quantities appearing algebraically in inequalities are assumed to be real.\n"
        "Refine can be applied to expressions, and to equations, inequalities, and domain specifications, which it decides to True or False when they provably follow from (or contradict) the assumptions.\n"
        "Refine is one of the transformations tried by Simplify; use Simplify or FullSimplify for a broader search.");
    symtab_set_docstring("$Assumptions",
        "$Assumptions\n\tis the default setting for the Assumptions option used in Simplify and other functions that take assumptions.\n"
        "$Assumptions defaults to True (no assumptions). Functions like Assuming temporarily extend $Assumptions for the duration of their body.");
    symtab_set_docstring("Element",
        "Element[x, dom]\n\treturns True if x is provably an element of the domain dom under the current $Assumptions, False if it is provably not, and stays unevaluated otherwise.\n"
        "Supported domains: Integers, Rationals, Reals, Algebraics, Complexes, Booleans, Primes, Composites.\n"
        "Numeric and structural literals decide directly: Element[5, Integers] -> True, Element[5/2, Integers] -> False, Element[1+I, Reals] -> False, Element[2.5, Integers] -> False.\n"
        "Element consults $Assumptions for symbolic queries, so under Assuming[Element[x, Integers], ...] a query Element[x, Reals] returns True via the Integer => Real lattice.\n"
        "Element[{x1, ..., xN}, dom] and Element[x1 | ... | xN, dom] are shorthand for the conjunction Element[x1, dom] && ... && Element[xN, dom]: True/False if every component decides, otherwise unevaluated and treated as a joint per-variable fact by Simplify.");
    symtab_set_docstring("LeafCount", "LeafCount[expr] gives the total number of indivisible subexpressions in expr.");
    symtab_set_docstring("ByteCount", "ByteCount[expr] gives the number of bytes used internally by Mathilda to store expr.");
    symtab_set_docstring("Hash",
        "Hash[expr] gives an integer hash code for expr (the \"Expression\" hash).\n"
        "Hash[expr, type] gives the hash of the given type; only \"Expression\" is supported.\n"
        "Hash[expr, type, \"format\"] gives the code in the given format.\n"
        "The \"Expression\" hash is computed from the internal representation of expr and may\n"
        "vary between computer systems and between versions of Mathilda.\n"
        "Supported formats: \"Integer\" (default), \"DecimalString\", \"HexString\",\n"
        "\"HexStringLittleEndian\", \"Base36String\". Unsupported hash types or formats stay unevaluated.");
    symtab_set_docstring("Level",
        "Level[expr, levelspec]\n"
        "\tgives a list of all subexpressions of expr on levels specified by levelspec.\n"
        "Level[expr, levelspec, f]\n"
        "\tapplies f to the sequence of subexpressions.\n\n"
        "Level uses standard level specifications:\n"
        "  n            levels 1 through n\n"
        "  Infinity     levels 1 through Infinity\n"
        "  {n}          level n only\n"
        "  {n1, n2}     levels n1 through n2\n\n"
        "Level[expr, {-1}] gives a list of all \"atomic\" objects in expr.\n"
        "A positive level n consists of all parts of expr specified by n indices.\n"
        "A negative level -n consists of all parts of expr with depth n.\n"
        "Level 0 corresponds to the whole expression.\n"
        "With the option setting Heads->True, Level includes heads of expressions and their parts.\n"
        "Level traverses expressions in depth-first order, so that the subexpressions in the final list are ordered lexicographically by their indices.");

    // Time and Date
    symtab_set_docstring("Timing", "Timing[expr] evaluates expr, and returns a list of the time in seconds used, together with the result obtained.\nTiming reports CPU time summed over threads; use AbsoluteTiming to measure elapsed time.");
    symtab_set_docstring("EchoTiming", "EchoTiming[expr] evaluates expr, prints the elapsed wall-clock seconds as >> t, and returns the result.\nEchoTiming[expr, label] prints >> label t.");
    symtab_set_docstring("Echo", "Echo[expr] prints >> expr and returns expr.\nEcho[expr, label] prints >> label expr.\nEcho[expr, label, f] prints >> label f[expr] and returns expr.");
    symtab_set_docstring("AbsoluteTiming", "AbsoluteTiming[expr] evaluates expr, and returns a list of the absolute number of seconds of elapsed wall-clock time, together with the result obtained.");
    symtab_set_docstring("RepeatedTiming", "RepeatedTiming[expr] evaluates expr repeatedly and returns a list of the average time in seconds used, together with the result obtained.\nRepeatedTiming[expr, t] does repeated evaluation for at least t seconds.");
    symtab_set_docstring("Pause", "Pause[n] pauses for at least n seconds.\nPause is accurate only down to a granularity of at least $TimeUnit seconds.\nThe time elapsed during the execution of Pause is counted in SessionTime and AbsoluteTiming, but not in TimeUsed or Timing.\nAn interactive interrupt ends the pause.");
    symtab_set_docstring("SessionTime", "SessionTime[] gives the total number of seconds of wall-clock time elapsed since the beginning of the current Mathilda session.");
    symtab_set_docstring("TimeUsed", "TimeUsed[] gives the total number of seconds of CPU time used so far in the current Mathilda session.");
    symtab_set_docstring("$TimeUnit", "$TimeUnit gives the minimum time interval in seconds recorded on the computer system.");
    symtab_set_docstring("TimeConstrained",
        "TimeConstrained[expr, t]\n"
        "\tevaluates expr, stopping after t seconds.\n"
        "TimeConstrained[expr, t, failexpr]\n"
        "\treturns failexpr if the time constraint is not met.\n"
        "\n"
        "TimeConstrained generates an interrupt to abort the evaluation of\n"
        "expr if the evaluation is not completed within the specified time.\n"
        "TimeConstrained evaluates failexpr only if the evaluation is\n"
        "aborted. TimeConstrained returns $Aborted if the evaluation is\n"
        "aborted and no failexpr is specified.\n"
        "\n"
        "TimeConstrained[expr, Infinity] imposes no time constraint.\n"
        "TimeConstrained may give different results on different occasions\n"
        "within a single session, for example as a result of different\n"
        "conditions of internal system caches.\n"
        "TimeConstrained takes account only of CPU time spent inside the\n"
        "main Mathilda kernel process; it does not include additional\n"
        "threads or processes.");
    symtab_set_docstring("MemoryConstrained",
        "MemoryConstrained[expr, b]\n"
        "\tevaluates expr, stopping if more than b bytes of memory are requested.\n"
        "MemoryConstrained[expr, b, failexpr]\n"
        "\treturns failexpr if the memory constraint is not met.\n"
        "\n"
        "MemoryConstrained generates an interrupt to stop the evaluation of expr\n"
        "if the amount of additional memory requested during the evaluation of\n"
        "expr exceeds b bytes; the count is net (memory freed again inside expr\n"
        "is not charged), and a large request is refused before it is made.\n"
        "MemoryConstrained evaluates failexpr only if the evaluation is aborted,\n"
        "and returns $Aborted if it is aborted and no failexpr is specified.\n"
        "Aborts generated by MemoryConstrained can be overruled by an AbortProtect\n"
        "inside expr (the abort then takes effect when it ends), but not by one\n"
        "enclosing the MemoryConstrained. CheckAbort can catch them.\n"
        "MemoryConstrained[expr, Infinity] imposes no memory constraint.\n"
        "Counted: expression nodes, strings, array buffers and big-number limbs\n"
        "of the main kernel thread.");
    symtab_set_docstring("AbsoluteTime",
        "AbsoluteTime[]\n"
        "\tgives the total number of seconds since the beginning of January 1, 1900, in your time zone.\n"
        "AbsoluteTime[date]\n"
        "\tgives the absolute time specification corresponding to the given date specification.\n"
        "\n"
        "The supported date specifications are:\n"
        "\t{y, m, d, h, m, s}\tDateList specification\n"
        "\ttime\t\t\tAbsoluteTime specification (a number, returned unchanged)\n"
        "\n"
        "DateList entries may be elided from the right: {y}, {y, m}, {y, m, d}, etc. fill the\n"
        "missing fields with {_, 1, 1, 0, 0, 0}. Day, hour, minute, and second values may be\n"
        "noninteger; the year and month must be integers. Date lists are converted to standard\n"
        "normalized form, so e.g. AbsoluteTime[{2022, 2, 31}] = AbsoluteTime[{2022, 3, 3}].\n"
        "\n"
        "AbsoluteTime[] uses whatever date and time have been set on your computer system. It\n"
        "performs no corrections for time zones, daylight saving time, or leap seconds.");
    symtab_set_docstring("DateList",
        "DateList[]\n"
        "\tgives the current local date and time in the form {y, m, d, h, m, s}.\n"
        "DateList[date]\n"
        "\tgives a date list corresponding to the given date specification.\n"
        "\n"
        "The supported date specifications are:\n"
        "\t{y, m, d, h, m, s}\tDateList specification\n"
        "\ttime\t\t\tAbsoluteTime specification (a number of seconds since 1900)\n"
        "\t\"string\"\t\tDateString specification\n"
        "\t{\"string\", {e1, ...}}\tdate string parsed with the given format elements\n"
        "\n"
        "In {y, m, ...} entries may be elided from the right: {y} is {y,1,1,0,0,0}, {y,m} is\n"
        "{y,m,1,0,0,0}, and so on. Values of m, d, h, m, s outside their normal ranges are\n"
        "reduced (m=0 is the previous December, d=0 the last day of the previous month); d, h,\n"
        "m, s may be noninteger, but the year and month must be integers.\n"
        "\n"
        "The format elements are \"Year\", \"YearShort\", \"Quarter\", \"Month\", \"MonthName\",\n"
        "\"Day\", \"DayName\", \"Hour\", \"Hour12\", \"AMPM\", \"Minute\", \"Second\", and\n"
        "\"Millisecond\". Elements are read from the string in the order given, separated by any\n"
        "non-alphanumeric characters (or by explicit separator strings placed between them).\n"
        "Fields not filled default to {current year, 1, 1, 0, 0, 0}.\n"
        "\n"
        "DateList uses the local date and time with no correction for time zones, daylight\n"
        "saving time, or leap seconds.");
    symtab_set_docstring("UnixTime",
        "UnixTime[]\n"
        "\tgives the total number of seconds since the beginning of January 1, 1970, GMT.\n"
        "UnixTime[date]\n"
        "\tgives the Unix time corresponding to the given date specification.\n"
        "\n"
        "The supported date specifications are:\n"
        "\t{y, m, d, h, m, s}\tDateList specification\n"
        "\ttime\t\t\tAbsoluteTime specification (a number of seconds since 1900)\n"
        "\t\"string\"\t\tDateString specification\n"
        "\t{\"string\", {e1, ...}}\tdate string parsed with the given format elements\n"
        "\n"
        "UnixTime[] gives the number of seconds elapsed since {1970, 1, 1, 0, 0, 0} GMT, not\n"
        "counting leap seconds, and always returns the nearest whole second as an integer. In\n"
        "{y, m, ...} entries may be elided from the right ({y} is {y,1,1,0,0,0}, {y,m} is\n"
        "{y,m,1,0,0,0}, and so on); values outside their normal ranges are reduced and the\n"
        "result is rounded to the nearest second. The year and month must be integers.\n"
        "\n"
        "UnixTime interprets a date the same way DateList does and applies no correction for\n"
        "time zones, daylight saving time, or leap seconds; it is AbsoluteTime shifted by the\n"
        "fixed 1900-to-1970 epoch offset of 2208988800 seconds.");

    // Comparisons
    symtab_set_docstring("SameQ",
        "lhs === rhs or SameQ[lhs, rhs]\n"
        "\tyields True if lhs and rhs are structurally identical (head-by-head,\n"
        "\targument-by-argument), and False otherwise.  Numerically equal but\n"
        "\tdistinct heads (e.g. 1 and 1.) are NOT considered same.\n"
        "SameQ tests structure, not value, so unlike Equal it holds for\n"
        "Indeterminate === Indeterminate.");
    symtab_set_docstring("UnsameQ",
        "lhs =!= rhs or UnsameQ[lhs, rhs]\n"
        "\tis the negation of SameQ: True iff lhs and rhs are not structurally\n"
        "\tidentical.");
    symtab_set_docstring("Equal",
        "lhs == rhs or Equal[lhs, rhs]\n"
        "\ttests mathematical equality. Numeric arguments decide directly\n"
        "\t(Integer / Rational exact comparison; approximate numbers agree when\n"
        "\tthey differ by at most the uncertainty of the less accurate one, its\n"
        "\tlast 7 bits ignored); structurally identical symbolic forms decide\n"
        "\tTrue; otherwise the call stays unevaluated as a symbolic equation.\n"
        "Equal threads over Lists pairwise; chained Equal becomes Inequality.\n"
        "Following IEEE 754 / ISO 60559, Indeterminate is unordered with every\n"
        "value including itself, so any Indeterminate argument gives False.");
    symtab_set_docstring("Unequal",
        "lhs != rhs or Unequal[lhs, rhs]\n"
        "\tis the negation of Equal: True if lhs and rhs can be decided unequal,\n"
        "\tFalse if they can be decided equal, otherwise unevaluated.\n"
        "Per IEEE 754, an Indeterminate argument gives True.");
    symtab_set_docstring("Less",
        "x < y or Less[x, y]\n"
        "\tyields True if x is strictly less than y on numeric inputs, False\n"
        "\tif strictly greater or equal, otherwise unevaluated.\n"
        "Chained forms (x < y < z) become Inequality, decided pairwise.\n"
        "Per IEEE 754, an Indeterminate argument gives False.");
    symtab_set_docstring("Greater",
        "x > y or Greater[x, y]\n"
        "\tyields True if x is strictly greater than y on numeric inputs,\n"
        "\tFalse if strictly less or equal, otherwise unevaluated.\n"
        "Chained forms become Inequality.\n"
        "Per IEEE 754, an Indeterminate argument gives False.");
    symtab_set_docstring("LessEqual",
        "x <= y or LessEqual[x, y]\n"
        "\tyields True if x is less than or equal to y on numeric inputs,\n"
        "\tFalse if strictly greater, otherwise unevaluated.\n"
        "Per IEEE 754, an Indeterminate argument gives False.");
    symtab_set_docstring("GreaterEqual",
        "x >= y or GreaterEqual[x, y]\n"
        "\tyields True if x is greater than or equal to y on numeric inputs,\n"
        "\tFalse if strictly less, otherwise unevaluated.\n"
        "Per IEEE 754, an Indeterminate argument gives False.");
    symtab_set_docstring("Inequality",
        "Inequality[v0, op0, v1, op1, v2, ...] is the canonical form for a "
        "chained comparison such as a < b <= c. It returns True if every "
        "adjacent pair holds, False if any pair fails, and otherwise the "
        "residual chain with decidable pairs dropped.");

    symtab_set_docstring("IntegerDigits",
        "IntegerDigits[n] gives the list of the decimal digits of the integer n (sign ignored).\n"
        "IntegerDigits[n, b]\n"
        "\tgives the base b digits, b an integer > 1 (IntegerDigits::ibase otherwise).\n"
        "IntegerDigits[n, b, len]\n"
        "\tpads on the left with zeros to length len, or keeps the len least-significant\n"
        "\tdigits; len must be a non-negative machine integer (IntegerDigits::intnm).\n"
        "\tSubquadratic for big n (GMP radix conversion for b <= 62). Listable; a packed\n"
        "\tlist is read straight off its buffer.");

    symtab_set_docstring("IntegerLength",
        "IntegerLength[n] gives the number of decimal digits in the integer n.\n"
        "IntegerLength[n, b] gives the number of base b digits in n.\n"
        "IntegerLength ignores the sign of n; IntegerLength[0] is 0.");

    symtab_set_docstring("BitLength",
        "BitLength[n] gives the number of binary bits needed to represent the "
        "integer n.\n"
        "For n > 0, BitLength[n] is Floor[Log[2, n]] + 1; BitLength[0] is 0.\n"
        "For n < 0, BitLength[n] is equivalent to BitLength[BitNot[n]].");

    symtab_set_docstring("BitXor",
        "BitXor[n1, n2, ...] gives the bitwise XOR of the integers ni: the "
        "integer whose binary representation has ones at positions where an odd "
        "number of the ni have ones.\n"
        "Negative integers are taken in two's complement; integers of any size "
        "are exact. BitXor[] is 0. BitXor threads over lists.\n"
        "Identical arguments cancel in pairs (BitXor[x, x] is 0), integers "
        "combine (BitXor[1, 2, x] is BitXor[3, x]) and a -1 becomes BitNot "
        "(BitXor[-1, x] is BitNot[x]).");

    symtab_set_docstring("BitAnd",
        "BitAnd[n1, n2, ...] gives the bitwise AND of the integers ni: the "
        "integer whose binary representation has ones at positions where all "
        "of the ni have ones.\n"
        "Negative integers are taken in two's complement; integers of any size "
        "are exact. BitAnd[] is -1. BitAnd threads over lists.\n"
        "Identical arguments collapse (BitAnd[x, x] is x), integers combine "
        "(BitAnd[3, 5, x] is BitAnd[1, x]), a 0 absorbs everything "
        "(BitAnd[1, 2, x] is 0) and a -1 is dropped (BitAnd[-1, x] is x).");

    symtab_set_docstring("BitOr",
        "BitOr[n1, n2, ...] gives the bitwise OR of the integers ni: the "
        "integer whose binary representation has ones at positions where any "
        "of the ni have ones.\n"
        "Negative integers are taken in two's complement; integers of any size "
        "are exact. BitOr[] is 0. BitOr threads over lists.\n"
        "Identical arguments collapse (BitOr[x, x] is x), integers combine "
        "(BitOr[1, 2, x] is BitOr[3, x]), a -1 absorbs everything "
        "(BitOr[-1, 2, x] is -1) and a 0 is dropped (BitOr[0, x] is x).");

    symtab_set_docstring("BitNot",
        "BitNot[n] gives the bitwise NOT of the integer n: ones become zeros "
        "and vice versa.\n"
        "Integers are taken in two's complement with an unlimited number of "
        "digits, so BitNot[n] is -1 - n (BitNot[0] is -1); integers of any "
        "size are exact. BitNot threads over lists.\n"
        "BitNot[BitNot[x]] is x; non-integer arguments are left unevaluated.");

    symtab_set_docstring("BitSet",
        "BitSet[n, k] sets to 1 the bit corresponding to the coefficient of "
        "2^k in the integer n, the bit k places from the right.\n"
        "Integers are taken in two's complement with an unlimited number of "
        "digits: the result grows to the size it needs (BitSet[42, 9] is 554) "
        "and a negative n already has every high bit set (BitSet[-1, 100] is "
        "-1). BitSet threads over lists.\n"
        "BitSet[n, k] with k < 0 or a non-integer argument is left "
        "unevaluated.");

    symtab_set_docstring("BitClear",
        "BitClear[n, k] sets to 0 the bit corresponding to the coefficient of "
        "2^k in the integer n, the bit k places from the right.\n"
        "Integers are taken in two's complement with an unlimited number of "
        "digits: a non-negative n already has every high bit clear "
        "(BitClear[5, 100] is 5), and clearing a high bit of a negative n "
        "subtracts 2^k (BitClear[-1, 64] is -1 - 2^64). BitClear threads over "
        "lists.\n"
        "BitClear[n, k] with k < 0 or a non-integer argument is left "
        "unevaluated.");

    symtab_set_docstring("BitGet",
        "BitGet[n, k] gets the bit corresponding to the coefficient of 2^k in "
        "the integer n, the bit k places from the right, as 0 or 1.\n"
        "Integers are taken in two's complement with an unlimited number of "
        "digits, so every high bit of a negative n is 1 (BitGet[-1, 100] is "
        "1). BitGet threads over lists.\n"
        "BitGet[n, k] with k < 0 or a non-integer argument is left "
        "unevaluated.");

    symtab_set_docstring("BitShiftLeft",
        "BitShiftLeft[n, k] shifts the binary bits in the integer n to the left "
        "by k places, padding with zeros on the right.\n"
        "BitShiftLeft[n]\n"
        "shifts one bit to the left.\n"
        "BitShiftLeft[n, k] is n 2^k, for integers of any size. A negative k "
        "shifts to the right, truncating toward zero. A non-integer number n is "
        "scaled by 2^k (each part of a complex n separately). k must be a "
        "machine-sized integer. BitShiftLeft threads over lists.");

    symtab_set_docstring("BitShiftRight",
        "BitShiftRight[n, k] shifts the binary bits in the integer n to the right "
        "by k places, dropping bits shifted past the units position.\n"
        "BitShiftRight[n]\n"
        "shifts one bit to the right.\n"
        "BitShiftRight[n, k] is IntegerPart[n / 2^k], for integers of any size, "
        "so a negative n rounds toward zero (BitShiftRight[-5, 1] is -2). A "
        "negative k shifts to the left. A non-integer number n is scaled by "
        "2^-k (each part of a complex n separately). k must be a machine-sized "
        "integer. BitShiftRight threads over lists.");

    symtab_set_docstring("IntegerExponent",
        "IntegerExponent[n, b] gives the highest power of b that divides n.\n"
        "IntegerExponent[n]\n"
        "\tis IntegerExponent[n, 10]: the number of trailing decimal zeros of n.\n"
        "\tThe sign of n is ignored; IntegerExponent[0, b] is Infinity. A base that is not an\n"
        "\tinteger > 1 draws IntegerExponent::ibase, a non-integer n ::int. Listable;\n"
        "\tpacked lists and Compile have machine paths.");

    symtab_set_docstring("DigitCount",
        "DigitCount[n] gives the counts of digits 1, 2, ..., 9, 0 in the decimal digits of n.\n"
        "DigitCount[n, b]\n"
        "\tgives the counts of 1, 2, ..., b-1, 0 in base b.\n"
        "DigitCount[n, b, d]\n"
        "\tgives the number of digits d; a list of d gives a list of counts.\n"
        "\tThe sign of n is ignored. 0 is the single digit 0 (but has no digits in base 2).\n"
        "\tA real n counts the digits of RealDigits[n, b]. A bad base draws\n"
        "\tDigitCount::base, a bad digit ::digp, a rational n ::int.");

    symtab_set_docstring("DigitSum",
        "DigitSum[n] gives the sum of the decimal digits of the integer n.\n"
        "DigitSum[n, b] gives the sum of the base-b digits of n.\n"
        "The sign of n is discarded; DigitSum[0] is 0.");

    symtab_set_docstring("IntegerString",
        "IntegerString[n] gives a string consisting of the decimal digits "
        "in the integer n.\n"
        "IntegerString[n, b] gives a string consisting of the base-b digits "
        "in n; digit values 10 to 35 use the letters a-z.\n"
        "IntegerString[n, b, len] pads the string on the left with zero "
        "digits to give a string of length len; if len is less than the "
        "number of digits in n, the len least-significant digits are "
        "returned.\n"
        "IntegerString[n, \"Roman\"] gives |n| as a Roman numeral (\"N\" for 0); "
        "|n| must be below 5000.\n"
        "The maximum allowed base is 36; the sign of n is discarded.");

    symtab_set_docstring("RealDigits",
        "RealDigits[x] gives a list {digits, exp} of the digits in the "
        "approximate real number x together with the exponent such that "
        "the first digit is the coefficient of 10^(exp - 1).\n"
        "RealDigits[x, b] gives base-b digits.\n"
        "RealDigits[x, b, len] gives len digits.\n"
        "RealDigits[x, b, len, n] gives len digits starting from the "
        "coefficient of b^n.\n"
        "For rationals with non-terminating expansions the digit list "
        "ends in a nested list of the recurring block.  For inexact "
        "(machine or MPFR) reals, digits beyond the available precision "
        "are returned as Indeterminate.  The sign of x is discarded.");

    symtab_set_docstring("MantissaExponent",
        "MantissaExponent[x] gives a list {m, e} containing the mantissa "
        "and exponent of the real number x, such that x = m * 10^e and "
        "1/10 <= |m| < 1 (or m = 0 when x = 0).\n"
        "MantissaExponent[x, b] gives the base-b mantissa and exponent; "
        "the mantissa then lies in 1/b <= |m| < 1.\n"
        "Works for exact (Integer, Rational) and approximate (Real, MPFR) "
        "numeric inputs.  For exact inputs the mantissa is an exact "
        "Rational; for inexact inputs the mantissa carries the same "
        "precision as x.  Currently only integer bases >= 2 are supported.");

    symtab_set_docstring("RealExponent",
        "RealExponent[x] gives Log[10, |x|] -- the base-10 real exponent "
        "of x.\n"
        "RealExponent[x, b] gives Log[b, |x|] in the specified base b.\n"
        "Accepts Integer, BigInt, Rational, Real, and (with USE_MPFR) MPFR "
        "inputs, plus symbolic numeric values such as Pi, E, or Pi^Pi.  "
        "Result is a machine Real unless an MPFR input lifts it to MPFR "
        "at that precision.  Exact zero gives -Infinity; machine 0. gives "
        "Log[b, $MinMachineNumber] (~ -307.65 in base 10); MPFR 0 with "
        "precision p digits gives -p / Log10[b].  Threads over lists.");

    symtab_set_docstring("FromDigits",
        "FromDigits[list] constructs a number from a list of decimal digits, most significant first.\n"
        "FromDigits[list, b]\n"
        "\ttakes the digits in base b -- any base: integer, rational, symbolic, even 0 or -10.\n"
        "FromDigits[{list, e}, b]\n"
        "\tplaces the point so the value is sum d_i b^(e - i); a trailing sublist of list\n"
        "\trepeats forever (FromDigits[{{1, 2, {3, 4}}, 2}] is 1222/99), inverting RealDigits.\n"
        "FromDigits[\"string\", b]\n"
        "\treads digits 0-9 and letters a-z (A-Z) as 10-35.\n"
        "FromDigits[\"string\", \"Roman\"]\n"
        "\treads a Roman numeral (FromRomanNumeral::nrom and $Failed if it is not one).\n"
        "\tSymbolic digits in a numeric base give the Horner form 10 (10 a + b) + c; a\n"
        "\tsymbolic base the expanded sum. Subquadratic for long digit lists.");

    // Primes
    symtab_set_docstring("Divisors",
        "Divisors[n] gives the ascending list of the positive integers dividing n (the sign of n\n"
        "\tis ignored); Divisors[1] is {1}, Divisors[0] stays unevaluated.\n"
        "Divisors[n, GaussianIntegers -> True]\n"
        "\tgives the Gaussian-integer divisors, one first-quadrant representative per\n"
        "\tassociate class; a non-real Gaussian integer n switches to Z[i] automatically.\n"
        "\tDivisors[] draws Divisors::argx; a bad option ::nonopt / ::optx / ::opttf.\n"
        "\tListable; Options: GaussianIntegers -> False.");
    symtab_set_docstring("DivisorSigma",
        "DivisorSigma[k, n]\n"
        "\tThe divisor function sigma_k(n): the sum of d^k over the positive divisors d of n.\n"
        "DivisorSigma[k, n, GaussianIntegers -> True]\n"
        "\tSums over the Gaussian-integer divisors of n (first-quadrant associates).\n"
        "\tInteger k gives an exact Integer (k >= 0) or Rational (k < 0); k = 0 counts the divisors.\n"
        "\tMachine-real k gives a Real; rational, symbolic or complex k gives the closed form\n"
        "\tProduct over p^e || n of (p^((e+1) k) - 1)/(p^k - 1).\n"
        "\tn must be a nonzero integer (its sign is ignored); a Gaussian integer n switches to Z[i]\n"
        "\tautomatically. Other n, and n = 0, stay unevaluated.\n"
        "\tOption: GaussianIntegers -> False (default) | True. Listable.");
    symtab_set_docstring("MoebiusMu",
        "MoebiusMu[n] gives the Moebius function mu(n).\n"
        "\tmu(n) is 0 if n has a squared prime factor, else (-1)^k for k distinct prime factors;\n"
        "\tmu(1) = 1, mu(0) = 0, and the sign of n is ignored.\n"
        "\tA non-real Gaussian integer is factored over Z[i] (units do not count).\n"
        "\tNon-integers stay unevaluated. Listable.");
    symtab_set_docstring("LiouvilleLambda", "LiouvilleLambda[n] gives the Liouville function lambda(n) = (-1)^Omega(n), where Omega(n) counts the prime factors of n with multiplicity. Completely multiplicative. A non-real Gaussian-integer argument, or GaussianIntegers -> True, is handled over Z[i].");
    symtab_set_docstring("PrimeOmega",
        "PrimeOmega[n] gives Omega(n), the number of prime factors of n counted with multiplicity.\n"
        "PrimeOmega[n, GaussianIntegers -> True]\n"
        "\tcounts Gaussian prime factors (automatic for a non-real Gaussian integer n).\n"
        "\tPrimeOmega[1] is 0; PrimeOmega[0] and non-integers stay unevaluated. An inexact\n"
        "\targument draws PrimeOmega::exact. Listable;\n"
        "\tOptions: GaussianIntegers -> False.");
    symtab_set_docstring("PrimeNu",
        "PrimeNu[n] gives nu(n), the number of distinct prime factors of n.\n"
        "PrimeNu[n, GaussianIntegers -> True]\n"
        "\tcounts distinct Gaussian prime factors (automatic for a non-real Gaussian integer n).\n"
        "\tPrimeNu[1] is 0; PrimeNu[0] stays unevaluated. An inexact argument draws\n"
        "\tPrimeNu::exact. Listable; Options: GaussianIntegers -> False.");
    /* FactorInteger and FactorInteger`<Method>: docstrings set in fi_init()
     * (src/numbertheory/factorinteger/fi_builtin.c), next to the method table. */
    symtab_set_docstring("EulerPhi",
        "EulerPhi[n] gives the Euler totient phi(n): the number of 1 <= k <= n coprime to n,\n"
        "\tthe order of the unit group (Z/nZ)*, so a^phi(n) == 1 (mod n) when gcd(a, n) == 1.\n"
        "\tphi(0) = 0 and the sign of n is ignored. A non-integer number draws EulerPhi::int;\n"
        "\tsymbolic arguments stay unevaluated. Listable.");
    symtab_set_docstring("PrimePi",
        "PrimePi[x] gives the number of primes p <= x, for any real x.\n"
        "\tA non-integer x is floored (exactly, for Pi or E^10); PrimePi[Infinity] is Infinity.\n"
        "\tExact for x up to 5*10^13 (larger x stays unevaluated), by a tuned Deleglise-Rivat\n"
        "\t(PrimePi[10^12] in about 0.2 s).\n"
        "\tOptions: Method -> Automatic | \"DelegliseRivat\" | \"LMO\" | \"Lehmer\" | \"Meissel\" |\n"
        "\t\"Legendre\" | \"LucyHedgehog\" | \"Sieve\"; ProgressReporting (accepted). Listable.");
    symtab_set_docstring("Prime",
        "Prime[n] gives the n-th prime.\n"
        "\tSmall n is read from a table; larger n estimates p_n from Riemann's R, counts the\n"
        "\tprimes there exactly (PrimePi) and sieves the short gap. Defined up to\n"
        "\tp_n <= 5*10^13 (n ~ 1.6*10^12); beyond that the call stays unevaluated.\n"
        "\tA non-positive or non-integer argument draws Prime::intpp. Listable; a packed\n"
        "\tlist of indices is answered from one sieve.");
    symtab_set_docstring("NextPrime",
        "NextPrime[x] gives the smallest prime above x.\n"
        "NextPrime[x, k]\n"
        "\tgives the k-th prime above x (k > 0) or below x (k < 0).\n"
        "\tNegative primes count: NextPrime[-10] is -7, NextPrime[3, -2] is -2.\n"
        "\tx may be any real number; NextPrime[x, 0] is x for a (signed) prime and stays\n"
        "\tunevaluated otherwise. Lists are threaded (NextPrime is not Listable).");
    symtab_set_docstring("Distribute",
        "Distribute[f[x1, x2, ...]]\n"
        "\tdistributes f over Plus appearing in any of the xi, building the sum\n"
        "\tof f applied to every Cartesian-product selection of summands.\n"
        "Distribute[expr, g]\n"
        "\tdistributes over the head g instead of Plus.\n"
        "Distribute[expr, g, f]\n"
        "\tperforms the distribution only if the head of expr is f.\n"
        "Distribute[expr, g, f, gp, fp]\n"
        "\tgives gp and fp in place of g and f respectively in the result.");
    symtab_set_docstring("Inner", "Inner[f,list1,list2,g]\n\tis a generalization of Dot in which f plays the role of multiplication and g of addition.\nInner[f,list1,list2]\n\tuses Plus for g.\nInner[f,list1,list2,g,n]\n\tcontracts index n of the first tensor with the first index of the second tensor.");
    symtab_set_docstring("Outer", "Outer[f,list1,list2,...]\n\tgives the generalized outer product of the listi, forming all possible combinations of the lowest-level elements in each of them, and feeding them as arguments to f.\nOuter[f,list1,list2,...,n]\n\ttreats as separate elements only sublists at level n in the listi.\nOuter[f,list1,list2,...,n1,n2,...]\n\ttreats as separate elements only sublists at level ni in the corresponding listi.");
    symtab_set_docstring("Tuples", "Tuples[list,n]\n\tgenerates a list of all possible n-tuples of elements from list.\nTuples[{list1,list2,...}]\n\tgenerates a list of all possible tuples whose ith element is from listi.\nTuples[list,{n1,n2,...}]\n\tgenerates a list of all possible n1 x n2 x ... arrays of elements in list.");
    symtab_set_docstring("Signature",
        "Signature[list]\n"
        "\tgives the signature of the permutation needed to put the elements of list into\n"
        "\tcanonical order: 1 if it is even, -1 if it is odd, and 0 if two elements are equal.");
    symtab_set_docstring("Permute",
        "Permute[expr, perm]\n"
        "\tpermutes the elements of expr: the element at position i moves to position perm[[i]].\n"
        "perm is a permutation list {p1, ..., pk} or Cycles[{{c1, c2, ...}, ...}], under which the\n"
        "element at c1 moves to c2, c2 to c3, and the last back to c1.  The head of expr is kept.");
    symtab_set_docstring("Permutations", "Permutations[list]\n\tgenerates a list of all possible permutations of the elements in list.\nPermutations[list,n]\n\tgives all permutations containing at most n elements.\nPermutations[list,{n}]\n\tgives all permutations containing exactly n elements.");
    symtab_set_docstring("Min", "Min[x1, x2, ...]\n\tyields the numerically smallest of the xi.\nMin[{x1, x2, ...}, {y1, ...}, ...]\n\tyields the smallest element of any of the lists.");
    symtab_set_docstring("Max", "Max[x1, x2, ...]\n\tyields the numerically largest of the xi.\nMax[{x1, x2, ...}, {y1, ...}, ...]\n\tyields the largest element of any of the lists.");
    symtab_set_docstring("RankedMin", "RankedMin[list, n]\n\tgives the n-th smallest element of list.\nRankedMin[list, -n]\n\tgives the n-th largest element of list.\n\tRankedMin[list, 1] is Min[list] and RankedMin[list, -1] is Max[list]. Yields a definite result when every element is a real number; +-Infinity are ordered as +-infinity. Has a packed-array fast path and is compilable.");
    symtab_set_docstring("RankedMax", "RankedMax[list, n]\n\tgives the n-th largest element of list.\nRankedMax[list, -n]\n\tgives the n-th smallest element of list.\n\tRankedMax[list, n] is RankedMin[list, -n]; RankedMax[list, 1] is Max[list] and RankedMax[list, -1] is Min[list]. Yields a definite result when every element is a real number. Has a packed-array fast path and is compilable.");
    symtab_set_docstring("Median", "Median[data]\n\tgives the median estimate of the elements in data.\nMedian[dist]\n\tgives the median of the distribution dist.");

    symtab_set_docstring("Quartiles", "Quartiles[data]\n\tgives the {q_1/4, q_2/4, q_3/4} quantile estimates of the elements in data.\nQuartiles[data,{{a,b},{c,d}}]\n\tuses the quantile definition specified by parameters a, b, c, d.\nQuartiles[dist]\n\tgives the {q_1/4, q_2/4, q_3/4} quantiles of the distribution dist.");
    symtab_set_docstring("Quantile", "Quantile[data,q]\n\tgives the q-th quantile estimate of the elements in data.\nQuantile[data,{q1,q2,...}]\n\tgives a list of quantile estimates.\nQuantile[data,q,{{a,b},{c,d}}]\n\tuses the quantile definition specified by parameters a, b, c, d.");
    symtab_set_docstring("InterquartileRange", "InterquartileRange[data]\n\tgives the difference between the upper and lower quartiles of the elements in data.");
    symtab_set_docstring("MeanDeviation", "MeanDeviation[data]\n\tgives the mean absolute deviation from the mean of the elements in data.");
    symtab_set_docstring("MedianDeviation", "MedianDeviation[data]\n\tgives the median absolute deviation from the median of the elements in data.");

    // Random
    symtab_set_docstring("RandomInteger",
        "RandomInteger[{imin, imax}]\n\tgives a pseudorandom integer in the range {imin, ..., imax}.\n"
        "RandomInteger[imax]\n\tgives a pseudorandom integer in the range {0, ..., imax}.\n"
        "RandomInteger[]\n\tpseudorandomly gives 0 or 1.\n"
        "RandomInteger[range, n]\n\tgives a list of n pseudorandom integers.\n"
        "RandomInteger[range, {n1, n2, ...}]\n\tgives an n1 x n2 x ... array of pseudorandom integers.");
    symtab_set_docstring("RandomReal",
        "RandomReal[]\n\tgives a pseudorandom real number in the range 0 to 1.\n"
        "RandomReal[{xmin, xmax}]\n\tgives a pseudorandom real number in the range xmin to xmax.\n"
        "RandomReal[xmax]\n\tgives a pseudorandom real number in the range 0 to xmax.\n"
        "RandomReal[range, n]\n\tgives a list of n pseudorandom reals.\n"
        "RandomReal[range, {n1, n2, ...}]\n\tgives an n1 x n2 x ... array of pseudorandom reals.\n"
        "RandomReal[spec, WorkingPrecision -> n]\n\tyields reals with n digits of precision.\n"
        "\tLeading or trailing digits of the generated number can be 0.\n"
        "\tn may be MachinePrecision (the default) or a positive number of decimal digits.");
    symtab_set_docstring("Random",
        "Random[]\n\tgives a uniformly distributed pseudorandom Real in the range 0 to 1.\n"
        "Random[type]\n\tgives a pseudorandom number of the given type: Real (0 to 1), Integer (0 or 1, each with probability 1/2) or Complex (in the unit square, real and imaginary parts 0 to 1).\n"
        "Random[type, {min, max}]\n\tgives a pseudorandom number of the given type in the range min to max: for Integer, an integer from min to max inclusive; for Complex, a number in the rectangle with corners min and max.\n"
        "Random[type, max]\n\tgives a pseudorandom number in the range 0 to max (for Complex, the rectangle with corners 0 and max).\n"
        "Random[type, range, n]\n\tgives a Real or Complex number with n digits of precision.\n"
        "\tRandom is a superseded form, kept so that older programs run. Random[] and Random[Real, ...] are RandomReal[...], Random[Integer, ...] is RandomInteger[...] and Random[Complex, ...] is RandomComplex[...]; precision n becomes WorkingPrecision -> n.\n"
        "\tRandom draws from the same generator as RandomReal, RandomInteger and RandomComplex, so SeedRandom[s] makes its results repeatable, and a seeded Random[Real, range] gives the same number as RandomReal[range].\n"
        "\tAny other argument list is returned unevaluated. New code should use RandomReal, RandomInteger, RandomComplex, RandomChoice or RandomVariate.");
    symtab_set_docstring("SeedRandom",
        "SeedRandom[n]\n\tseeds the pseudorandom generator with the integer n.\n"
        "SeedRandom[]\n\treseeds the pseudorandom generator from system entropy.");
    symtab_set_docstring("RandomComplex",
        "RandomComplex[]\n\tgives a pseudorandom complex number with real and imaginary parts in the range 0 to 1.\n"
        "RandomComplex[{zmin, zmax}]\n\tgives a pseudorandom complex number in the rectangle with corners given by the complex numbers zmin and zmax.\n"
        "RandomComplex[zmax]\n\tgives a pseudorandom complex number in the rectangle whose corners are the origin and zmax.\n"
        "RandomComplex[range, n]\n\tgives a list of n pseudorandom complex numbers.\n"
        "RandomComplex[range, {n1, n2, ...}]\n\tgives an n1 x n2 x ... array of pseudorandom complex numbers.\n"
        "RandomComplex[spec, WorkingPrecision -> n]\n\tyields complex numbers whose real and imaginary parts have n digits of precision.\n"
        "\tLeading or trailing digits of the generated parts can be 0.\n"
        "\tn may be MachinePrecision (the default) or a positive number of decimal digits.");
    symtab_set_docstring("RandomChoice",
        "RandomChoice[{e1, e2, ...}]\n\tgives a pseudorandom choice of one of the ei.\n"
        "RandomChoice[list, n]\n\tgives a list of n pseudorandom choices.\n"
        "RandomChoice[list, {n1, n2, ...}]\n\tgives an n1 x n2 x ... array of pseudorandom choices.\n"
        "RandomChoice[{w1, w2, ...} -> {e1, e2, ...}]\n\tgives a pseudorandom choice weighted by the wi.\n"
        "RandomChoice[wlist -> elist, n]\n\tgives a list of n weighted choices.\n"
        "RandomChoice[wlist -> elist, {n1, n2, ...}]\n\tgives an n1 x n2 x ... array of weighted choices.");
    symtab_set_docstring("RandomSample",
        "RandomSample[{e1, e2, ...}, n]\n\tgives a pseudorandom sample of n of the ei, without replacement.\n"
        "RandomSample[{w1, w2, ...} -> {e1, e2, ...}, n]\n\tgives a weighted pseudorandom sample of n of the ei.\n"
        "RandomSample[{e1, e2, ...}]\n\tgives a pseudorandom permutation of the ei.\n"
        "RandomSample[list, UpTo[n]]\n\tgives a sample of n of the ei, or as many as are available.\n"
        "RandomSample never samples any element more than once.\n"
        "Use SeedRandom to seed the pseudorandom generator for reproducible results.");
    symtab_set_docstring("RandomPrime",
        "RandomPrime[{imin, imax}]\n\tgives a pseudorandom prime number in the range imin to imax.\n"
        "RandomPrime[imax]\n\tgives a pseudorandom prime number in the range 2 to imax.\n"
        "RandomPrime[range, n]\n\tgives a list of n pseudorandom primes.\n"
        "RandomPrime[range, {n1, n2, ...}]\n\tgives an n1 x n2 x ... array of pseudorandom primes.\n"
        "Primes in the range are chosen with equal probability; primality is PrimeQ's test.\n"
        "If no prime exists in the range, a RandomPrime::noprime message is issued and the input is returned unevaluated.");

    // Optimisation switches (registered in eval.c's eval_init).
    symtab_set_docstring("$AutoCompilation",
        "$AutoCompilation\n"
        "\tcontrols whether Mathilda compiles numeric bodies to bytecode\n"
        "\tbehind the scenes. True by default; set it to False to force every\n"
        "\tsuch body through the interpreter.\n"
        "\n"
        "Covers both automatic mechanisms: the adapter that compiles a held\n"
        "body once for many sample points (Plot, Plot3D, Table, NIntegrate,\n"
        "NSum, FindRoot, the plot samplers) and the numeric-loop compiler for\n"
        "Do, For, While, Map, Nest, Fold and FixedPoint bodies. Compile[] and\n"
        "any CompiledFunction the user built explicitly are NOT affected -- those\n"
        "were asked for.\n"
        "\n"
        "A compiled body is contracted to give the interpreter's answer, so this\n"
        "changes speed and nothing else; it exists so the two paths can be\n"
        "compared. Reads back False in a session started with the environment\n"
        "variable MATHILDA_NO_AUTOCOMPILE set. Only True or False is accepted.");
    symtab_set_docstring("InitializationValue",
        "InitializationValue[$name]\n"
        "\tgives the value saved for the setting $name, or Missing[...] if there is none.\n"
        "InitializationValue[$name] = value\n"
        "\tsaves the value $name has at the start of every later session.\n"
        "InitializationValue[$name] =.\n"
        "\tremoves the saved value.\n"
        "\n"
        "The settings are $AllowInternet, $AutoArrayPacking, $AutoCompilation,\n"
        "$MaxExtraPrecision and $RecursionLimit; a name can also be a string. They are\n"
        "kept in Kernel/settings.m of $UserBaseDirectory. The current session's value\n"
        "does not change.");
    symtab_set_docstring("$AllowInternet",
        "$AllowInternet\n"
        "\tcontrols whether Mathilda may access the Internet. True by default.\n"
        "\n"
        "While it is anything but True, Import of a URL gives Import::nfurl and\n"
        "$Failed without opening a connection (ImportString never opens one). Programs started with Run or\n"
        "RunProcess are not restricted.");
    symtab_set_docstring("$AutoArrayPacking",
        "$AutoArrayPacking\n"
        "\tcontrols whether Mathilda stores large lists of machine numbers as\n"
        "\tdense buffers (packed arrays). True by default; set it to False to\n"
        "\tbuild every list one element at a time.\n"
        "\n"
        "A packed list is an ordinary List -- same Head, printed form, elements,\n"
        "ordering and pattern matches -- and only NDArrayQ tells the two apart.\n"
        "So this changes storage and speed, not answers. Does not affect\n"
        "ToNDArray or ToPackedArray, which are explicit requests, nor the\n"
        "explicit NDArray[...] head.\n"
        "\n"
        "Reads back False in a session started with the environment variable\n"
        "MATHILDA_NO_PACK set. Only True or False is accepted.");
    symtab_set_docstring("$RaylibVerbose",
        "$RaylibVerbose\n"
        "\tcontrols whether the Raylib graphics backend prints its diagnostic\n"
        "\tlog (window and OpenGL initialisation lines) to the terminal. False\n"
        "\tby default, so opening a Show/Plot window or exporting an image stays\n"
        "\tquiet; set it to True to see Raylib's full trace log.\n"
        "\n"
        "Affects only the terminal chatter from the renderer, never the graphics\n"
        "produced. Has no effect in a build without graphics (USE_GRAPHICS=0).\n"
        "Only True or False is accepted.");

    // Numerical option keywords shared by the numerical-calculus operations.
    symtab_set_docstring("AccuracyGoal",
        "AccuracyGoal\n"
        "\tis an option for numerical operations (NLimit, NSum, NProduct,\n"
        "\tNIntegrate, NDSolve, NResidue, ND, NSeries, FindRoot, NRoots,\n"
        "\tNSolve) specifying how many digits of ABSOLUTE accuracy to seek.\n"
        "\n"
        "With AccuracyGoal -> a and PrecisionGoal -> p, Mathilda seeks a result\n"
        "whose numerical error in a value of size x is below 10^-a + |x| 10^-p:\n"
        "a is the absolute term, p the relative term, of the combined tolerance.\n"
        "AccuracyGoal effectively bounds the absolute error.\n"
        "\n"
        "AccuracyGoal -> MachinePrecision (the default) seeks ~$MachinePrecision\n"
        "(about 15.95) digits. AccuracyGoal -> Automatic seeks near-full working\n"
        "precision (two digits below WorkingPrecision). AccuracyGoal -> Infinity\n"
        "disables the absolute criterion, leaving PrecisionGoal to govern\n"
        "termination.\n"
        "\n"
        "Each operation refines adaptively -- growing its term count, sampling,\n"
        "or recursion up to a resource cap -- until the goal is met. If it\n"
        "cannot be met at the cap, a Head::accgl message is issued and the best\n"
        "approximation obtained is returned. Set WorkingPrecision at least as\n"
        "large as AccuracyGoal; otherwise the result may fall well short of it.");
    symtab_set_docstring("PrecisionGoal",
        "PrecisionGoal\n"
        "\tis an option for numerical operations (NIntegrate, NDSolve, NLimit,\n"
        "\tNSum, and the others accepting AccuracyGoal) specifying how many\n"
        "\tdigits of RELATIVE precision to seek.\n"
        "\n"
        "With PrecisionGoal -> p and AccuracyGoal -> a, Mathilda seeks a result\n"
        "whose numerical error in a value of size x is below 10^-a + |x| 10^-p;\n"
        "p is the relative term of that combined tolerance and effectively\n"
        "bounds the relative error.\n"
        "\n"
        "PrecisionGoal -> Automatic (the default) seeks near-full working\n"
        "precision (two digits below WorkingPrecision). PrecisionGoal -> Infinity\n"
        "disables the relative criterion, leaving AccuracyGoal to govern\n"
        "termination.\n"
        "\n"
        "When the goal cannot be met the operation issues a Head::accgl message\n"
        "and returns its best approximation. Set WorkingPrecision at least as\n"
        "large as PrecisionGoal.");

    // System floating-point constants (registered in core.c).
    symtab_set_docstring("$MachinePrecision",
        "$MachinePrecision\n"
        "\tgives the number of decimal digits of precision used for\n"
        "\tmachine-precision numbers.\n"
        "\n"
        "Derived from the platform's DBL_MANT_DIG -- typically 53*Log[10,2]\n"
        "(~ 15.9546) on IEEE 754 systems.");
    symtab_set_docstring("$MaxExtraPrecision",
        "$MaxExtraPrecision\n"
        "\tgives the most decimal digits of working precision beyond the\n"
        "\trequested precision that N[expr, n] (and other adaptive numeric\n"
        "\tsearches) may add to compensate for cancellation. Default 50.\n"
        "\n"
        "When n + $MaxExtraPrecision digits do not certify n correct digits,\n"
        "N issues N::meprec and returns what the last precision gave (a zero\n"
        "part as 0., another part at the digits it can claim). Settable, e.g.\n"
        "Block[{$MaxExtraPrecision = 1000}, N[expr, 30]].");
    symtab_set_docstring("$MachineEpsilon",
        "$MachineEpsilon\n"
        "\tgives the difference between 1.0 and the next-nearest number\n"
        "\trepresentable as a machine-precision number.\n"
        "\n"
        "Equals the platform's DBL_EPSILON; measures the granularity of\n"
        "machine-precision numbers.");
    symtab_set_docstring("$MinMachineNumber",
        "$MinMachineNumber\n"
        "\tgives the smallest positive machine-precision number that can\n"
        "\tbe represented in normalized form on this computer system.\n"
        "\n"
        "Equals the platform's DBL_MIN.");
    symtab_set_docstring("$MaxMachineNumber",
        "$MaxMachineNumber\n"
        "\tgives the largest machine-precision number that can be used on\n"
        "\tthis computer system.\n"
        "\n"
        "Equals the platform's DBL_MAX.");
    symtab_set_docstring("$MaxNumber",
        "$MaxNumber\n"
        "\tgives the maximum arbitrary-precision number that can be\n"
        "\trepresented on this computer system.\n"
        "\n"
        "With USE_MPFR builds, this is the largest finite value at machine\n"
        "precision under MPFR's current exponent range; otherwise it equals\n"
        "$MaxMachineNumber.");
    symtab_set_docstring("$MinNumber",
        "$MinNumber\n"
        "\tgives the minimum positive arbitrary-precision number that can\n"
        "\tbe represented on this computer system.\n"
        "\n"
        "With USE_MPFR builds, this is the smallest positive value at\n"
        "machine precision under MPFR's current exponent range; otherwise\n"
        "it equals $MinMachineNumber.");

    // Graphics options
    symtab_set_docstring("AspectRatio",
        "AspectRatio\n"
        "\tis an option for Graphics and Plot that specifies the ratio of\n"
        "\theight to width of the rendered plot.\n"
        "\n"
        "AspectRatio -> Automatic sets the ratio from the actual coordinate\n"
        "values (true geometry); AspectRatio -> Full stretches the graphics to\n"
        "fill the enclosing region; AspectRatio -> a uses the explicit\n"
        "height-to-width ratio a. Plot defaults to 1/GoldenRatio.");
    symtab_set_docstring("ImageSize",
        "ImageSize\n"
        "\tis an option for Graphics and Plot that specifies the overall size\n"
        "\tof the image to display.\n"
        "\n"
        "ImageSize -> w sets the width to w pixels, with the height following\n"
        "from AspectRatio; ImageSize -> {w, h} fixes both the width and height\n"
        "in pixels. The default is a width of 800.");
    symtab_set_docstring("Frame",
        "Frame\n"
        "\tis an option for Graphics and Plot that specifies whether to draw a\n"
        "\tframe with ticks and labels around the plot.\n"
        "\n"
        "Frame -> True boxes all four edges; Frame -> False (or None) draws no\n"
        "frame; Frame -> {{left, right}, {bottom, top}} toggles each edge with\n"
        "True or False. In Plot a frame takes the place of the default Axes.");
    symtab_set_docstring("FrameTicks",
        "FrameTicks\n"
        "\tis an option for Graphics and Plot that specifies the tick marks on\n"
        "\tthe edges of a frame.\n"
        "\n"
        "FrameTicks -> Automatic (the default) draws major and minor ticks with\n"
        "labels on every drawn frame edge; FrameTicks -> None keeps the frame\n"
        "box but draws no ticks; the {{left, right}, {bottom, top}} form selects\n"
        "Automatic or None per edge.");
    symtab_set_docstring("FrameStyle",
        "FrameStyle\n"
        "\tis an option for Graphics and Plot that specifies the style of the\n"
        "\tframe box, its ticks and its labels.\n"
        "\n"
        "FrameStyle -> RGBColor[...] or GrayLevel[...] sets the colour. The\n"
        "default is a neutral gray.");
    symtab_set_docstring("CMYKColor",
        "CMYKColor[c, m, y, k]\n"
        "\trepresents a color in the CMYK (cyan, magenta, yellow, black) space.\n"
        "CMYKColor[c, m, y, k, a] specifies opacity a; CMYKColor[c, m, y] takes\n"
        "k = 0. The list forms CMYKColor[{c, m, y, k}] and CMYKColor[{c, m, y, k,\n"
        "a}] are also accepted. Components and opacity outside [0,1] are clipped.\n"
        "A style directive: sets the colour of subsequent graphics primitives,\n"
        "converted to RGB as r=(1-c)(1-k), g=(1-m)(1-k), b=(1-y)(1-k).");

    /* Named colour constants. Each is an OwnValue (set in graphics_init) that
     * evaluates to its RGBColor[...]/GrayLevel[...] literal; the docstrings
     * are kept here, centrally, like CMYKColor. */
    symtab_set_docstring("Red",
        "Red\n\tThe named colour RGBColor[1, 0, 0].");
    symtab_set_docstring("Green",
        "Green\n\tThe named colour RGBColor[0, 1, 0].");
    symtab_set_docstring("Blue",
        "Blue\n\tThe named colour RGBColor[0, 0, 1].");
    symtab_set_docstring("Black",
        "Black\n\tThe named colour GrayLevel[0].");
    symtab_set_docstring("White",
        "White\n\tThe named colour GrayLevel[1].");
    symtab_set_docstring("Gray",
        "Gray\n\tThe named colour GrayLevel[0.5].");
    symtab_set_docstring("Cyan",
        "Cyan\n\tThe named colour RGBColor[0, 1, 1].");
    symtab_set_docstring("Magenta",
        "Magenta\n\tThe named colour RGBColor[1, 0, 1].");
    symtab_set_docstring("Yellow",
        "Yellow\n\tThe named colour RGBColor[1, 1, 0].");
    symtab_set_docstring("Brown",
        "Brown\n\tThe named colour RGBColor[0.6, 0.4, 0.2].");
    symtab_set_docstring("Orange",
        "Orange\n\tThe named colour RGBColor[1, 0.5, 0].");
    symtab_set_docstring("Pink",
        "Pink\n\tThe named colour RGBColor[1, 0.5, 0.5].");
    symtab_set_docstring("Purple",
        "Purple\n\tThe named colour RGBColor[0.5, 0, 0.5].");
    symtab_set_docstring("LightRed",
        "LightRed\n\tThe named colour RGBColor[1, 0.85, 0.85].");
    symtab_set_docstring("LightGreen",
        "LightGreen\n\tThe named colour RGBColor[0.88, 1, 0.88].");
    symtab_set_docstring("LightBlue",
        "LightBlue\n\tThe named colour RGBColor[0.87, 0.94, 1].");
    symtab_set_docstring("LightGray",
        "LightGray\n\tThe named colour GrayLevel[0.85].");
    symtab_set_docstring("LightCyan",
        "LightCyan\n\tThe named colour RGBColor[0.9, 1, 1].");
    symtab_set_docstring("LightMagenta",
        "LightMagenta\n\tThe named colour RGBColor[1, 0.9, 1].");
    symtab_set_docstring("LightYellow",
        "LightYellow\n\tThe named colour RGBColor[1, 1, 0.85].");
    symtab_set_docstring("LightBrown",
        "LightBrown\n\tThe named colour RGBColor[0.94, 0.91, 0.88].");
    symtab_set_docstring("LightOrange",
        "LightOrange\n\tThe named colour RGBColor[1, 0.9, 0.8].");
    symtab_set_docstring("LightPink",
        "LightPink\n\tThe named colour RGBColor[1, 0.925, 0.925].");
    symtab_set_docstring("LightPurple",
        "LightPurple\n\tThe named colour RGBColor[0.94, 0.88, 0.94].");

    symtab_set_docstring("StringDrop",
        "StringDrop[\"string\", n]\n"
        "\tGives \"string\" with its first n characters dropped.\n"
        "StringDrop[\"string\", -n]\n"
        "\tGives \"string\" with its last n characters dropped.\n"
        "StringDrop[\"string\", {n}]\n"
        "\tGives \"string\" with its nth character dropped.\n"
        "StringDrop[\"string\", {m, n}]\n"
        "\tGives \"string\" with characters m through n dropped.\n"
        "StringDrop[\"string\", {m, n, s}]\n"
        "\tDrops characters m through n in steps of s.\n"
        "StringDrop[\"string\", UpTo[n]]\n"
        "\tDrops n characters, or as many as are available.\n"
        "StringDrop[{s1, s2, ...}, spec]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tNegative indices count from the end.");

    symtab_set_docstring("StringReverse",
        "StringReverse[\"string\"]\n"
        "\tReverses the order of the characters in \"string\".\n"
        "StringReverse[{s1, s2, ...}]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tStringReverse is Listable, so it threads automatically over lists.");

    symtab_set_docstring("StringInsert",
        "StringInsert[\"string\", \"snew\", n]\n"
        "\tInserts \"snew\" so its first character is the nth character of the\n"
        "\tresult.\n"
        "StringInsert[\"string\", \"snew\", -n]\n"
        "\tInserts \"snew\" so its last character is the nth character from the\n"
        "\tend of the result.\n"
        "StringInsert[\"string\", \"snew\", {n1, n2, ...}]\n"
        "\tInserts a copy of \"snew\" at each of the positions ni.\n"
        "StringInsert[{s1, s2, ...}, \"snew\", spec]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tPositions refer to \"string\" before any insertion is done.");

    symtab_set_docstring("StringReplacePart",
        "StringReplacePart[\"string\", \"snew\", {m, n}]\n"
        "\tReplaces the characters at positions m through n in \"string\" by\n"
        "\t\"snew\".\n"
        "StringReplacePart[\"string\", \"snew\", {{m1, n1}, {m2, n2}, ...}]\n"
        "\tInserts copies of \"snew\" at several positions.\n"
        "StringReplacePart[\"string\", {\"snew1\", \"snew2\", ...}, {{m1, n1}, ...}]\n"
        "\tReplaces the characters at each range by the corresponding new\n"
        "\tstring; the two lists must be the same length.\n"
        "StringReplacePart[new, part]\n"
        "\tis the operator form: StringReplacePart[new, part][old] ==\n"
        "\tStringReplacePart[old, new, part].\n\n"
        "\tPositions use the form returned by StringPosition and refer to\n"
        "\t\"string\" before any replacement is done. Negative positions count\n"
        "\tfrom the end. Positions may not overlap. An empty new string\n"
        "\tdeletes the selected characters.");

    symtab_set_docstring("RegularExpression",
        "RegularExpression[\"regex\"]\n"
        "\tRepresents a class of strings given by the PCRE regular expression\n"
        "\t\"regex\", for use in StringMatchQ, StringCases, StringReplace and\n"
        "\tStringSplit.  It is an inert head: it evaluates to itself.\n\n"
        "\tSupported syntax includes . [c1c2] [c1-c2] [^...] p* p+ p? p{m,n},\n"
        "\tnon-greedy *? +? ??, groups (...) and alternation |; the classes\n"
        "\t\\d \\D \\s \\S \\w \\W and [[:name:]]; the anchors ^ $ \\b \\B; and\n"
        "\tinline options (?i) (?m) (?s).  In a replacement right-hand side $n\n"
        "\tstands for the n-th captured group and $0 for the whole match.");

    symtab_set_docstring("StringMatchQ",
        "StringMatchQ[\"string\", patt]\n"
        "\tGives True if the whole \"string\" matches patt, and False otherwise.\n"
        "StringMatchQ[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tpatt may be any string pattern, RegularExpression[\"re\"], a literal\n"
        "\tstring, or a list of alternatives. In a literal string * matches any\n"
        "\trun of characters and @ one or more non-uppercase characters (\\\\* and\n"
        "\t\\\\@ are literal). Options: IgnoreCase -> True.");

    symtab_set_docstring("StringContainsQ",
        "StringContainsQ[\"string\", patt]\n"
        "\tGives True if any substring of \"string\" matches the string\n"
        "\texpression patt, and False otherwise.\n"
        "StringContainsQ[\"string\", {p1, p2, ...}]\n"
        "\tGives True if any substring matches any of the pi.\n"
        "StringContainsQ[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n"
        "StringContainsQ[patt]\n"
        "\tRepresents an operator form that can be applied to a string.\n\n"
        "\tEquivalent to !StringFreeQ[\"string\", patt], and to\n"
        "\tStringMatchQ[\"string\", ___ ~~ patt ~~ ___].\n"
        "\tOptions: IgnoreCase -> True treats upper/lowercase as equivalent.");

    symtab_set_docstring("StringFreeQ",
        "StringFreeQ[\"string\", patt]\n"
        "\tGives True if no substring of \"string\" matches the string\n"
        "\texpression patt, and False otherwise.\n"
        "StringFreeQ[\"string\", {p1, p2, ...}]\n"
        "\tGives True if no substring matches any of the pi.\n"
        "StringFreeQ[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n"
        "StringFreeQ[patt]\n"
        "\tRepresents an operator form that can be applied to a string.\n\n"
        "\tEquivalent to !StringContainsQ[\"string\", patt].\n"
        "\tOptions: IgnoreCase -> True treats upper/lowercase as equivalent.");

    symtab_set_docstring("StringStartsQ",
        "StringStartsQ[\"string\", patt]\n"
        "\tGives True if a prefix of \"string\" matches the string expression\n"
        "\tpatt, and False otherwise.\n"
        "StringStartsQ[\"string\", {p1, p2, ...}]\n"
        "\tGives True if a prefix matches any of the pi.\n"
        "StringStartsQ[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n"
        "StringStartsQ[patt]\n"
        "\tRepresents an operator form that can be applied to a string.\n\n"
        "\tEquivalent to StringContainsQ[\"string\", StartOfString ~~ patt].\n"
        "\tOptions: IgnoreCase -> True treats upper/lowercase as equivalent.");

    symtab_set_docstring("StringEndsQ",
        "StringEndsQ[\"string\", patt]\n"
        "\tGives True if a suffix of \"string\" matches the string expression\n"
        "\tpatt, and False otherwise.\n"
        "StringEndsQ[\"string\", {p1, p2, ...}]\n"
        "\tGives True if a suffix matches any of the pi.\n"
        "StringEndsQ[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n"
        "StringEndsQ[patt]\n"
        "\tRepresents an operator form that can be applied to a string.\n\n"
        "\tEquivalent to StringContainsQ[\"string\", patt ~~ EndOfString].\n"
        "\tOptions: IgnoreCase -> True treats upper/lowercase as equivalent.");

    symtab_set_docstring("StringCases",
        "StringCases[\"string\", patt]\n"
        "\tGives the list of non-overlapping substrings of \"string\" that match\n"
        "\tpatt, from left to right.\n"
        "StringCases[\"string\", patt -> rhs]\n"
        "\tGives rhs for each match, with the pattern names of patt bound to\n"
        "\tthe text they matched (x__ ~~ \"1\" :> x). For a RegularExpression\n"
        "\tpattern a string rhs may use $n (n-th group) and $0 (whole match).\n"
        "StringCases[\"string\", {p1, p2, ...}]\n"
        "\tGives the matches of any of the pi.\n"
        "StringCases[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tOptions: Overlaps -> False (default; overlapping substrings are not\n"
        "\ttreated as separate), True (overlaps separate, one substring per\n"
        "\tstart), or All (every matching substring at every start);\n"
        "\tIgnoreCase -> True treats upper/lowercase as equivalent.");

    symtab_set_docstring("StringCount",
        "StringCount[\"string\", \"sub\"]\n"
        "\tGives the number of times \"sub\" appears as a substring of \"string\".\n"
        "StringCount[\"string\", patt]\n"
        "\tGives the number of substrings of \"string\" matching the string\n"
        "\texpression patt.\n"
        "StringCount[\"string\", {p1, p2, ...}]\n"
        "\tCounts the occurrences of any of the pi.\n"
        "StringCount[{s1, s2, ...}, patt]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tEquivalent to Length[StringCases[...]] but does not build the\n"
        "\tmatched substrings. Options: Overlaps -> False (default; overlapping\n"
        "\tsubstrings are not counted as separate), True (overlaps counted\n"
        "\tseparately, one substring per start), or All (every matching\n"
        "\tsubstring at every start); IgnoreCase -> True treats upper/lowercase\n"
        "\tas equivalent.");

    symtab_set_docstring("StringReplace",
        "StringReplace[\"string\", patt -> rep]\n"
        "\tReplaces each non-overlapping match of patt in \"string\" by rep,\n"
        "\twith the pattern names of patt bound to the text they matched; a\n"
        "\tnon-string rep makes the result a StringExpression. For a\n"
        "\tRegularExpression pattern a string rep may use $n and $0.\n"
        "StringReplace[\"string\", {patt1 -> rep1, patt2 -> rep2, ...}]\n"
        "\tApplies a list of replacement rules; at each position the leftmost\n"
        "\tmatch wins, ties broken by rule order.\n"
        "StringReplace[{s1, s2, ...}, rules]\n"
        "\tGives the list of results for each of the si.");

    symtab_set_docstring("StringTrim",
        "StringTrim[\"string\"]\n"
        "\tTrims whitespace from the beginning and end of \"string\".\n"
        "StringTrim[\"string\", patt]\n"
        "\tRemoves one substring matching the string pattern patt from the\n"
        "\tbeginning and one from the end (use patt.. to remove runs).\n"
        "StringTrim[{s1, s2, ...}, ...]\n"
        "\tGives the list of results for each of the si.\n\n"
        "\tWhitespace covers runs of spaces, tabs, and newlines.\n"
        "\tOptions: IgnoreCase -> True.");
    symtab_set_docstring("StringExtract",
        "StringExtract[\"string\", n]\n"
        "\tExtracts the nth whitespace-delimited block of \"string\" (-n counts\n"
        "\tfrom the end).\n"
        "StringExtract[\"string\", spec]\n"
        "\tSelects blocks with spec: n, -n, {n1, n2, ...}, n1;;n2, or All.\n"
        "StringExtract[\"string\", sep -> pos]\n"
        "\tDelimits blocks with the string pattern sep. sep -> All equals\n"
        "\tStringSplit[\"string\", sep].\n"
        "StringExtract[\"string\", pos1, pos2, ...]\n"
        "\tExtracts across levels: whitespace at the lowest level, then \"\\n\",\n"
        "\tthen \"\\n\\n\", and so on for higher levels.\n"
        "StringExtract[\"string\", sep1 -> pos1, sep2 -> pos2, ...]\n"
        "\tUses sepi as the separator for successive levels.\n\n"
        "\tAbsent blocks yield Missing[\"PartAbsent\", pos]. A list of strings\n"
        "\tthreads.");

    symtab_set_docstring("StringPosition",
        "StringPosition[\"string\", patt]\n"
        "\tGives a list of the {start, end} character positions at which\n"
        "\tsubstrings matching the string pattern patt occur in \"string\".\n"
        "StringPosition[\"string\", patt, n]\n"
        "\tIncludes only the first n occurrences.\n"
        "StringPosition[\"string\", {p1, p2, ...}]\n"
        "\tGives positions of all the pi.\n"
        "StringPosition[{s1, s2, ...}, patt]\n"
        "\tThreads over a list of strings.\n\n"
        "\tPositions use the form consumed by StringTake / StringReplacePart.\n"
        "\tOptions: Overlaps -> True (default; overlaps allowed, one substring\n"
        "\tper start), False (no overlaps), or All (every matching substring);\n"
        "\tIgnoreCase -> True treats upper/lowercase as equivalent.");

    symtab_set_docstring("StringPartition",
        "StringPartition[\"string\", n]\n"
        "\tPartitions string into non-overlapping substrings of length n.\n"
        "StringPartition[\"string\", n, d]\n"
        "\tGenerates length-n substrings with offset d (all of length n; some\n"
        "\ttrailing or middle characters may be omitted).\n"
        "StringPartition[\"string\", UpTo[n]]\n"
        "\tPartitions into substrings of length up to n, allowing a shorter\n"
        "\tfinal substring so every character appears.\n"
        "StringPartition[{s1, s2, ...}, spec]\n"
        "\tThreads over a list of strings.");

    symtab_set_docstring("StringRepeat",
        "StringRepeat[\"string\", n]\n"
        "\tGives a string with \"string\" repeated n times.\n"
        "StringRepeat[\"string\", n, max]\n"
        "\tGives up to n copies of \"string\", truncated to a total length of\n"
        "\tat most max characters.");

    symtab_set_docstring("StringPadLeft",
        "StringPadLeft[\"string\", n]\n"
        "\tMakes \"string\" length n, padding on the left with spaces or\n"
        "\ttruncating (keeping the last n characters) as needed.\n"
        "StringPadLeft[\"string\", n, \"padding\"]\n"
        "\tPads with repeated copies of \"padding\".\n"
        "StringPadLeft[{s1, s2, ...}]\n"
        "\tPads each string on the left with spaces to the length of the\n"
        "\tlongest, making them all the same length.\n"
        "StringPadLeft[{s1, s2, ...}, n, ...]\n"
        "\tPads or truncates each string to length n.");

    symtab_set_docstring("StringPadRight",
        "StringPadRight[\"string\", n]\n"
        "\tMakes \"string\" length n, padding on the right with spaces or\n"
        "\ttruncating (keeping the first n characters) as needed.\n"
        "StringPadRight[\"string\", n, \"padding\"]\n"
        "\tPads with repeated copies of \"padding\".\n"
        "StringPadRight[{s1, s2, ...}]\n"
        "\tPads each string on the right with spaces to the length of the\n"
        "\tlongest, making them all the same length.\n"
        "StringPadRight[{s1, s2, ...}, n, ...]\n"
        "\tPads or truncates each string to length n.");

    symtab_set_docstring("StringRiffle",
        "StringRiffle[{s1, s2, ...}]\n"
        "\tJoins the si into a string with spaces between them; nested lists\n"
        "\tuse spaces at the lowest level and increasing numbers of newlines\n"
        "\tat higher levels. Non-string elements are converted with ToString.\n"
        "StringRiffle[list, sep]\n"
        "\tInserts the string sep between the top-level elements.\n"
        "StringRiffle[list, {\"left\", \"sep\", \"right\"}]\n"
        "\tJoins with sep and wraps the result in the left/right delimiters.\n"
        "StringRiffle[list, sep1, sep2, ...]\n"
        "\tInserts separator sep_i (a string or {left, sep, right}) between\n"
        "\telements at level i.");
    /* StringSplit's docstring lives in regex_init() (regex_init.c), next to the
     * string-pattern class heads it shares. */
}
