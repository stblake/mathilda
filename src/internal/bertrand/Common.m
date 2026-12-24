(* ::Package:: *)

(* ========================================================================== *)
(* Common.m -- options and small helpers of the Bertrand package.            *)
(*                                                                            *)
(* The failure protocol is Trager's (trager/Common.m): a stage throws         *)
(* throwNonElementary (a certificate, only where a theorem proves it),        *)
(* throwDecline (out of scope, no verdict), throwIncomplete or throwInternal; *)
(* BertrandIntegrate catches with catchTrager and returns failToList.          *)
(* ========================================================================== *)

btOption::usage = "btOption[name] is a setting of the Bertrand package: \"FirstPrime\" (the smallest prime tried for the reduction of the divisors, 3), \"Primes\" (how many good primes fix the torsion order, 2), \"MaxPrimeTries\" (how many primes are examined before the search for good ones is given up as an internal error, 2000), \"PresentationTime\" (CPU seconds for the optional real-form presentation, 5), \"OrbitThreshold\" (the per-orbit log part runs first when the product of the factorials of the factor degrees of the residue polynomial exceeds it, 8 -- Trager's rule), \"ScreenPrimes\" (the further good primes at which a candidate torsion order must kill the divisor too, 3), \"RepairTime\" (CPU seconds for the continuity repair of an answer whose ArcTans jump on the real line, 4), \"RootSumTime\" (CPU seconds for writing the small RootSums of an answer as real terms and repairing them, 10), \"JumpCheckTime\" (CPU seconds for RealJumps on the presented answer in the Automatic cascade, which declines an answer seen to jump, 3), \"MaxMultiple\" (the largest multiple n of a divisor A built in characteristic 0 -- A^n for a basis coordinate or a torsion order; past it the method declines, 10000).";
btOption["FirstPrime"] = 3;
btOption["Primes"] = 2;
btOption["MaxPrimeTries"] = 2000;
btOption["PresentationTime"] = 5;
btOption["OrbitThreshold"] = 8;
btOption["ScreenPrimes"] = 3;
btOption["RepairTime"] = 4;
btOption["RootSumTime"] = 10;
btOption["JumpCheckTime"] = 3;
btOption["MaxMultiple"] = 10000;
(* CPU seconds for one generator of n E (btGenerator): over a number field the *)
(* Hensel lift and the half-gcd of degree n deg A grow with n and the field's   *)
(* degree (78 E over a sextic field, Appendix A.1, did not finish in minutes)  *)
btOption["GeneratorTime"] = 30;

(* -------------------------------------------------------------------------- *)
(* The verbose trace, Bertrand`$VerboseLevel: the shared trace of the         *)
(* integration methods (src/internal/algebraic/MethodVerbose.m) under the     *)
(* name Bertrand.  Bertrand runs on Trager's machinery (canonicalForm,        *)
(* realForm, the failure protocol), so its entry (btDescent) turns            *)
(* Trager`$VerboseLevel off for its duration: Trager's flag no longer traces  *)
(* Bertrand, while Bertrand's own trace, when on, is inherited by that        *)
(* machinery and shows its stages (and every throw) under Bertrand's.        *)
(* -------------------------------------------------------------------------- *)

btVerboseQ::usage = "btVerboseQ[level] is True when Bertrand`$VerboseLevel (or an enclosing traced run) reaches level.";
btVerboseQ[level_Integer] := MethodVerbose`TraceOnQ[Bertrand`$VerboseLevel, level];

btVerbose::usage = "btVerbose[level, stage, items...] prints a stage of the Bertrand trace with its items (\"label\" -> value or a string) when the trace reaches level. HoldRest: nothing after level is evaluated while the trace is off.";
SetAttributes[btVerbose, HoldRest];
btVerbose[level_Integer, stage_, items___] := If[btVerboseQ[level],
  MethodVerbose`TraceEmit["Bertrand", MethodVerbose`TraceLevel[Bertrand`$VerboseLevel], stage, {items}]];

btDescent::usage = "btDescent[body] is the entry scope of BertrandIntegrate: Trager`$VerboseLevel off (Trager's flag does not trace Bertrand), Trager's per-descent memos (tragerDescent), and the Bertrand trace one level deeper (MethodVerbose`TraceNest: with Bertrand`$VerboseLevel on it ends with the value returned and the total CPU time). HoldAll.";
SetAttributes[btDescent, HoldAll];
btDescent[body_] := Block[{Trager`$VerboseLevel = False},
  tragerDescent[MethodVerbose`TraceNest["Bertrand", Bertrand`$VerboseLevel, "BertrandIntegrate", body]]];

btVerboseContinuous::usage = "btVerboseContinuous[F, expr] is expr, the shared continuity repair of the answer F (btContinuous); with the trace on it prints whether a repair was kept, with the leaf counts. HoldRest.";
SetAttributes[btVerboseContinuous, HoldRest];
btVerboseContinuous[F_, expr_] := If[!btVerboseQ[1], expr,
  With[{H = expr},
    btVerbose[1, "presentation: continuity repair (btContinuous: RootSumPresent`PresentContinuous / PresentRootSums)",
      If[H === F, "unchanged (no ArcTan jump or RootSum to repair, or no verified repair)",
        "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[H]] <> " leaves"],
      If[btVerboseQ[2] && H =!= F, "form" -> H, Sequence @@ {}]];
    H]];

btDeg::usage = "btDeg[p, x] is the degree of the polynomial p in x, -Infinity for 0.";
btDeg[p_, x_Symbol] := With[{q = Expand[p]}, If[q === 0, -Infinity, Exponent[q, x]]];

btLC::usage = "btLC[p, x] is the leading coefficient of the nonzero polynomial p in x (0 for 0).";
btLC[p_, x_Symbol] := With[{q = Expand[p]}, If[q === 0, 0, Coefficient[q, x, Exponent[q, x]]]];

btGenus::usage = "btGenus[f, x] is the genus Floor[(deg f - 1)/2] of the hyperelliptic curve y^2 = f, f squarefree.";
btGenus[f_, x_Symbol] := Floor[(Exponent[f, x] - 1)/2];

(* -------------------------------------------------------------------------- *)
(* GF(p)[x]: integer coefficients in 0..p-1, every result canonical.         *)
(* The builtins take Modulus -> p (FLINT nmod_poly underneath).               *)
(* -------------------------------------------------------------------------- *)

btPC::usage = "btPC[e, p] is the canonical form of the polynomial e (integer or rational coefficients) over GF(p): every coefficient in 0..p-1. A rational coefficient's denominator must be prime to p.";
btPC[e_, p_Integer] := PolynomialMod[Expand[e /. r_Rational :> Mod[Numerator[r] PowerMod[Denominator[r], -1, p], p]], p];

btPMonic::usage = "btPMonic[a, x, p] is the monic associate of the nonzero polynomial a over GF(p) (0 for 0).";
btPMonic[a_, x_Symbol, p_Integer] := Module[{q = btPC[a, p]},
  If[q === 0, 0, btPC[q PowerMod[Coefficient[q, x, Exponent[q, x]], -1, p], p]]];

btPRem::usage = "btPRem[a, b, x, p] is the remainder of a by the nonzero b over GF(p).";
btPRem[a_, b_, x_Symbol, p_Integer] := btPC[PolynomialRemainder[a, b, x, Modulus -> p], p];

btPQuo::usage = "btPQuo[a, b, x, p] is the quotient of a by the nonzero b over GF(p).";
btPQuo[a_, b_, x_Symbol, p_Integer] := btPC[PolynomialQuotient[a, b, x, Modulus -> p], p];

btPXGCD::usage = "btPXGCD[a, b, x, p] is {g, s, t} over GF(p) with s a + t b = g, g the monic gcd of a and b.";
btPXGCD[a_, b_, x_Symbol, p_Integer] := Module[{aa = btPC[a, p], bb = btPC[b, p], eg, g, inv},
  Which[
    aa === 0 && bb === 0, {0, 0, 0},
    bb === 0, inv = PowerMod[Coefficient[aa, x, Exponent[aa, x]], -1, p]; {btPC[aa inv, p], inv, 0},
    aa === 0, inv = PowerMod[Coefficient[bb, x, Exponent[bb, x]], -1, p]; {btPC[bb inv, p], 0, inv},
    True,
      eg = PolynomialExtendedGCD[aa, bb, x, Modulus -> p];
      g = btPC[eg[[1]], p];
      inv = PowerMod[Coefficient[g, x, Exponent[g, x]], -1, p];
      {btPC[g inv, p], btPC[eg[[2, 1]] inv, p], btPC[eg[[2, 2]] inv, p]}]];
