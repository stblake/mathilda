(* ::Package:: *)

(* ========================================================================== *)
(* Common.m -- the failure protocol and small shared predicates.              *)
(*                                                                            *)
(* A stage that cannot continue THROWS a tragerFail[class, reason, info]       *)
(* object with tag "TragerFail"; the public entry point catches it and turns   *)
(* it into the list it returns.  There are five classes:                      *)
(*                                                                            *)
(*   "NonElementary" -- a proof that the integral is not elementary (the      *)
(*                      reason names the certificate);                        *)
(*   "Incomplete"    -- the integrand is outside the class the procedure      *)
(*                      decides (nested radicals, a radical compositum, a     *)
(*                      general algebraic function): "implementation          *)
(*                      incomplete", reported to the user;                    *)
(*   "Unimplemented" -- inside that class, but a branch of the algorithm is    *)
(*                      not written yet.  Reported like "Incomplete"; each    *)
(*                      site carries an id that tools/check_bronstein_        *)
(*                      completeness.py ratchets to zero;                     *)
(*   "Decline"       -- a resource bound or a budget gave out: no verdict,    *)
(*                      silent;                                               *)
(*   "Internal"      -- an invariant failed.  This is a bug; the entry point   *)
(*                      still only declines, so a bug can never become a       *)
(*                      wrong answer or a false certificate.                  *)
(* ========================================================================== *)

tragerFail::usage = "tragerFail[class, reason, info] is the inert object thrown (tag \"TragerFail\") when a stage stops: class is \"NonElementary\", \"Decline\" or \"Internal\", reason a short string naming the cause, info an Association of diagnostic data.";

throwNonElementary::usage = "throwNonElementary[reason, info] throws tragerFail[\"NonElementary\", reason, info]: a certificate that the integral is not elementary. Use it only where a theorem of [T] proves non-elementarity.";
throwNonElementary[reason_String, info_Association : <||>] :=
  (tragerVerboseFail["NonElementary", reason, info]; Throw[tragerFail["NonElementary", reason, info], "TragerFail"]);

throwDecline::usage = "throwDecline[reason, info] throws tragerFail[\"Decline\", reason, info]: the integral is out of scope or a resource bound was reached; no verdict is claimed.";
throwDecline[reason_String, info_Association : <||>] :=
  (tragerVerboseFail["Decline", reason, info]; Throw[tragerFail["Decline", reason, info], "TragerFail"]);

throwIncomplete::usage = "throwIncomplete[reason, info] throws tragerFail[\"Incomplete\", reason, info]: the integrand is outside the class the procedure decides (one simple radical over an elementary tower). Integrate reports it as \"implementation incomplete\".";
throwIncomplete[reason_String, info_Association : <||>] :=
  (tragerVerboseFail["Incomplete", reason, info]; Throw[tragerFail["Incomplete", reason, info], "TragerFail"]);

throwUnimplemented::usage = "throwUnimplemented[site, reason, info] throws tragerFail[\"Unimplemented\", reason, <|\"site\" -> site, ...|>]: the integrand is inside the decided class but this branch of the algorithm is not implemented yet. Integrate reports it as \"implementation incomplete\". site is a stable id (\"File:tag\") counted by the completeness gate, which ratchets the sites to zero.";
throwUnimplemented[site_String, reason_String, info_Association : <||>] :=
  (tragerVerboseFail["Unimplemented", reason <> " (site " <> site <> ")", info]; Throw[tragerFail["Unimplemented", reason, Append[info, "site" -> site]], "TragerFail"]);

throwInternal::usage = "throwInternal[invariant, info] throws tragerFail[\"Internal\", invariant, info]: an invariant that the mathematics guarantees has failed. The entry point declines on it, so a bug cannot become a wrong answer.";
throwInternal[invariant_String, info_Association : <||>] :=
  (tragerVerboseFail["Internal", invariant, info]; Throw[tragerFail["Internal", invariant, info], "TragerFail"]);

catchTrager::usage = "catchTrager[expr] evaluates expr and returns its value, or the tragerFail[...] object thrown by any stage inside it.";
SetAttributes[catchTrager, HoldFirst];
catchTrager[expr_] := Catch[expr, "TragerFail"];

(* -------------------------------------------------------------------------- *)
(* The library in the public context.  Every function of the package (a      *)
(* private symbol with definitions and a usage) is also visible as            *)
(* Trager`Name -- its name with the first letter capitalised, the convention  *)
(* of Risch` (Risch`HermiteReduce, ...) -- so that ?Trager`* lists the whole  *)
(* library and every step can be called on its own.  The public symbol is an *)
(* alias: same attributes (a HoldFirst function stays one), the call passed   *)
(* on unchanged, the usage of the function, Protected.  The implementation   *)
(* stays in the private context, where the package's own code calls it by    *)
(* its short name.  A name that already exists elsewhere (System`, Mathilda`, *)
(* or the public context itself) is not exported.  Bronstein.m exports its     *)
(* package the same way.                                                      *)
(* Inside the package a stage throws its failure (Throw[tragerFail[...],      *)
(* "TragerFail"]) and the entry point catches it.  A public alias is an entry *)
(* point of its own, so it catches the throw (tragerPublicValue): an order    *)
(* function (tragerPublicOrderQ) answers Infinity for a NonElementary         *)
(* certificate -- the orders modulo two primes disagree, the divisor has      *)
(* infinite order --, every other alias returns the tragerFail[class, reason, *)
(* info] object itself (tragerFailQ), as catchTrager does.  Without it the    *)
(* user saw an uncaught Hold[Throw[...]].  The private function keeps its     *)
(* Throw: the package's own callers never go through the alias.               *)
(* A public value holds no private symbol either (tragerPublicForm): the       *)
(* failure object is returned as Trager`TragerFailure[class, reason, info], a  *)
(* private function inside a value (a pure function's body) as its public     *)
(* alias, and any other private symbol -- the Unique variables of a record,   *)
(* the pattern variables of a rule -- as its twin of the same name in the     *)
(* public context.  The twins are registered, and an alias maps them (and    *)
(* TragerFailure) back on the way in (tragerPublicInbound), so a value passed *)
(* from one public function to another reaches the implementation unchanged.  *)
(* A private symbol with definitions and no alias is left as it is: a twin    *)
(* would not carry its definitions.                                          *)
(* -------------------------------------------------------------------------- *)
tragerPublicOrderQ::usage = "tragerPublicOrderQ[short] is True for the private functions whose value is the order of a divisor class (torsionOrder, torsionOrderSpec, torsionOrderWith, paramTorsionOrderSpec, generalTorsionOrder): their public aliases answer Infinity where the function throws a NonElementary certificate (the divisor has infinite order).";
tragerPublicOrderQ[short_String] := MemberQ[{"torsionOrder", "torsionOrderSpec", "torsionOrderWith", "paramTorsionOrderSpec", "generalTorsionOrder"}, short];

tragerPublicValue::usage = "tragerPublicValue[short, v] is the value of the public alias of the private function short, given v = Catch[short[args], \"TragerFail\"]: Infinity when short is an order function (tragerPublicOrderQ) and v is a NonElementary certificate, v otherwise (a thrown failure is returned as its tragerFail[class, reason, info] object).";
tragerPublicValue[short_String, v : tragerFail["NonElementary", _, _]] := Infinity /; tragerPublicOrderQ[short];
tragerPublicValue[_String, v_] := v;

tragerPublicNote::usage = "tragerPublicNote[short] is the sentence appended to the usage of the public alias of short: what the alias returns where the function throws.";
tragerPublicNote[short_String] := If[tragerPublicOrderQ[short],
  " As a public function it returns Infinity where the implementation throws a NonElementary certificate (the divisor has infinite order), and the tragerFail[class, reason, info] object for any other failure it throws.",
  " As a public function it returns the Trager`TragerFailure[class, reason, info] object of any failure the implementation throws (Trager`TragerFailQ), never an uncaught Throw, and no Trager`Private` symbol in its value (tragerPublicForm)."];

Trager`TragerFailure::usage = "Trager`TragerFailure[class, reason, info] is the failure a public Trager` (or Bronstein`) library function returns where its implementation throws one: class is \"NonElementary\" (a certificate), \"Decline\", \"Incomplete\", \"Unimplemented\", \"ConstantField\" or \"Internal\", reason a string and info an association of details. Trager`TragerFailQ tests for it; passed back to a public function it is the package's own failure object again. TragerIntegrate and Integrate report failures as lists instead.";

tragerPublicTwin::usage = "tragerPublicTwin[pub, full] is the full name of the public twin (or alias) in context pub that stands for the symbol of full name full in public values, registered by tragerPublicForm for the whole session (None before); tragerPublicBack[pubFull] the symbol (HoldComplete) behind a public twin or alias, for tragerPublicInbound. The two are inverse maps (tragerPublicTwinName): no public name stands for two symbols.";
tragerPublicBack::usage = tragerPublicTwin::usage;
tragerPublicAliasOf::usage = "tragerPublicAliasOf[privFull] is the full name of the public alias of the private function privFull (tragerExportLibrary), Missing otherwise.";
tragerPublicAliasOf[_] := Missing[];

tragerPublicSymbols::usage = "tragerPublicSymbols[e, ctxs] is the list of the distinct symbols of e (heads included, held parts included) whose context is one of the strings ctxs, each as HoldComplete[s].";
tragerPublicSymbols[e_, ctxs_List] := Select[
  DeleteDuplicates[Cases[HoldComplete[e], s_Symbol :> HoldComplete[s], {0, Infinity}, Heads -> True]],
  MemberQ[ctxs, Context @@ #] &];

tragerHeldName::usage = "tragerHeldName[h] is the short name of the symbol in h = HoldComplete[s], read without evaluating s (SymbolName @@ h evaluates a Module variable with a value: SymbolName[29]); tragerHeldFullName[h] its context and name.";
tragerHeldName[HoldComplete[s_Symbol]] := SymbolName[Unevaluated[s]];
tragerHeldFullName::usage = tragerHeldName::usage;
tragerHeldFullName[h:HoldComplete[_Symbol]] := (Context @@ h) <> tragerHeldName[h];

tragerDefinedQ::usage = "tragerDefinedQ[h] is True when the symbol in h = HoldComplete[s] has definitions (own, down or sub values).";
tragerDefinedQ[HoldComplete[s_Symbol]] := Length[OwnValues[s]] > 0 || Length[DownValues[s]] > 0 || Length[SubValues[s]] > 0;

tragerPublicForm::usage = "tragerPublicForm[pub, priv, v] is the value v of a public alias with no symbol of the private context priv (nor tragerFail): tragerFail[c, r, info] -> Trager`TragerFailure[c, r, info], a private function with a public alias -> the alias, any other private symbol without definitions -> its twin (tragerPublicTwinName: pub <> name, a counter name made by Unique (Z15, t9) without its counter (Z, t), followed by 1, 2, ... when that name stands for another symbol already, is used by another symbol of the value or has definitions; registered session-wide for tragerPublicInbound, so a symbol keeps its twin and a twin keeps its symbol). tragerPublicForm[pub, priv, v, HoldComplete[inputs]] also renames the fresh symbols of v: Global` symbols with a counter name (Unique[\"Z\"] in the library makes Global`Z8) that are not among the inputs, so that a public value does not depend on the session. A Module variable (Temporary, with a value) inside a held part is replaced by its value. A private function without an alias stays as it is.";
tragerPublicForm[pub_String, priv_String, v_] := tragerPublicForm[pub, priv, v, None];
(* keep = HoldComplete[inputs]: the fresh symbols are the counter-named Global`
   symbols of v (Unique["Z"] inside the library makes Global`Z8) that do not
   occur in the inputs: made by the call, so their names say only how many
   symbols the session had made *)
tragerPublicForm[pub_String, priv_String, v_, keep_] := Module[{hs, fresh, rules = {}, used},
  hs = tragerPublicSymbols[v, DeleteDuplicates[{priv, "Trager`Private`"}]];
  fresh = If[keep === None, {},
    With[{inputs = tragerPublicSymbols[keep, {"Global`"}]},
      Select[tragerPublicSymbols[v, {"Global`"}],
        tragerCounterNameQ[tragerHeldName[#]] && !tragerDefinedQ[#] && !MemberQ[inputs, #] &]]];
  hs = Join[hs, fresh];
  If[hs === {}, Return[v, Module]];
  (* the short names a twin must not take: every symbol of v that keeps its
     name (neither renamed here nor a private function, which keeps its own) *)
  used = tragerHeldName /@ Select[DeleteDuplicates[Cases[HoldComplete[v], s_Symbol :> HoldComplete[s], {0, Infinity}, Heads -> True]],
    !MemberQ[hs, #] || tragerDefinedQ[#] &];
  Do[
    Module[{full = tragerHeldFullName[h], tgt = None},
      Which[
        h === HoldComplete[tragerFail], tgt = "Trager`TragerFailure",
        StringQ[tragerPublicAliasOf[full]], tgt = tragerPublicAliasOf[full],
        (* a Module variable held in a pure function (back of UnnestRadicals):
           its value, which is all it stands for *)
        Context @@ h === priv && MemberQ[Attributes @@ h, Temporary] && Length[OwnValues @@ h] === 1,
          AppendTo[rules, Replace[{h, OwnValues @@ h}, {HoldComplete[a_], {_ :> b_}} :> (HoldPattern[a] :> b)]],
        Context @@ h =!= priv && !MemberQ[fresh, h] || tragerDefinedQ[h], tgt = None,
        True,
          tgt = tragerPublicTwinName[pub, h, used];
          used = Append[used, StringDrop[tgt, StringLength[pub]]]];
      If[StringQ[tgt],
        tragerPublicBack[tgt] = h;
        tragerPublicTwin[pub, full] = tgt;
        AppendTo[rules, Replace[{h, ToExpression[tgt, InputForm, HoldComplete]},
          {HoldComplete[a_], HoldComplete[b_]} :> (HoldPattern[a] :> b)]]]],
    {h, hs}];
  If[rules === {}, v, v /. rules]];

tragerCounterNameQ::usage = "tragerCounterNameQ[name] is True for a symbol name made by Unique (letters followed by a counter: t9, Z15, tg26), whose number depends on the session.";
tragerCounterNameQ[name_String] := StringMatchQ[name, RegularExpression["[A-Za-z]+[0-9]+"]];
tragerPublicStableName::usage = "tragerPublicStableName[name] is the short name a public twin of the private symbol name is first offered: name itself, except for a counter name (tragerCounterNameQ: t9, Z15) -- then its letters (t, Z) -- so that a public value does not depend on how many symbols the session made before it. tragerPublicTwinName adds 1, 2, ... when that name is taken.";
tragerPublicStableName[name_String] :=
  If[tragerCounterNameQ[name], StringReplace[name, RegularExpression["[0-9]+$"] -> ""], name];

(* The twin registry is a bijection for the whole session.  A counter name
   loses its counter (t9 -> t), so two different private symbols would share
   the public name t if each call chose it afresh; a public value passed back
   would then reach the implementation as whichever symbol registered t last
   -- the residue-field generator t of one call standing for the t of another,
   a silent wrong answer (v0.7328: Trager`JacMultiple on the divisor of
   Trager`ComponentResidues found every multiple principal).  So a private
   symbol keeps the twin it was first given, and a public name, once given,
   stands for that one private symbol: the second distinct private t is t1. *)
tragerPublicTwinName::usage = "tragerPublicTwinName[pub, h, used] is the full name of the public twin of the symbol h = HoldComplete[s] (a private symbol, or a fresh symbol of a public call): the twin registered for it before (tragerPublicTwin[pub, full]), else the first of pub <> base, pub <> base <> \"1\", pub <> base <> \"2\", ... (base = tragerPublicStableName of its name) that is not the twin of another symbol (tragerPublicBack), not among the short names used by the other symbols of the value, and has no definitions. The registry is session-wide and first-come, so the map from twins to the symbols they stand for is a bijection and a public value passed back reaches the implementation exactly as the implementation made it.";
tragerPublicTwin[_String, _String] := None;
tragerPublicTwinName[pub_String, h_HoldComplete, used_List] := Module[
  {full = tragerHeldFullName[h], base, k = 0, c},
  If[StringQ[tragerPublicTwin[pub, full]], Return[tragerPublicTwin[pub, full], Module]];
  base = tragerPublicStableName[tragerHeldName[h]];
  c = base;
  While[MemberQ[used, c] || MatchQ[tragerPublicBack[pub <> c], HoldComplete[_]] ||
        tragerDefinedQ[ToExpression[pub <> c, InputForm, HoldComplete]],
    k++; c = base <> ToString[k]];
  pub <> c];

tragerPublicInbound::usage = "tragerPublicInbound[pub, hc] is the held argument sequence hc = HoldComplete[args] of a public alias with every public twin or alias registered by tragerPublicForm (Trager`TragerFailure included) replaced by the private symbol it stands for, so that a public value passed back reaches the implementation as the implementation made it.";
tragerPublicInbound[pub_String, hc_HoldComplete] := Module[{hs, rules},
  hs = Select[tragerPublicSymbols[hc, DeleteDuplicates[{pub, "Trager`"}]],
    MatchQ[tragerPublicBack[tragerHeldFullName[#]], HoldComplete[_]] &];
  If[hs === {}, Return[hc, Module]];
  rules = Replace[{#, tragerPublicBack[tragerHeldFullName[#]]},
    {HoldComplete[a_], HoldComplete[b_]} :> (HoldPattern[a] :> b)] & /@ hs;
  hc /. rules];
tragerPublicBack["Trager`TragerFailure"] = HoldComplete[tragerFail];

tragerPublicCall::usage = "tragerPublicCall[pub, priv, short, HoldComplete[full], hc] is the call of a public alias: the held arguments hc mapped back (tragerPublicInbound), the private function full applied to them under Catch[..., \"TragerFail\"], the value made public (tragerPublicValue, then tragerPublicForm).";
tragerPublicCall[pub_String, priv_String, short_String, HoldComplete[full_Symbol], hc_HoldComplete] :=
  tragerPublicForm[pub, priv, tragerPublicValue[short, Catch[Apply[full, tragerPublicInbound[pub, hc]], "TragerFail"]], hc];
tragerExportLibrary::usage = "tragerExportLibrary[pub, priv] makes every function of the private context priv (a symbol with DownValues and a usage message) visible in the public context pub as an alias pub <> Name, Name the short name with its first letter capitalised: the same attributes, the call passed on, the usage of the function, Protected. The alias catches a thrown \"TragerFail\" and returns tragerPublicValue of it (Infinity for an order function's NonElementary certificate, else the tragerFail object), so no internal Throw escapes a public call. Names that exist already in pub, System` or Mathilda` are skipped. Returns the list of public names made.";
tragerAliasUsage::usage = "tragerAliasUsage[P, short, full, u] is the usage of the public alias P of the library function short (full name full) whose usage is u: u with its leading call form short[...] written with P (as the usage of Risch`PolyDivide begins Risch`PolyDivide[a, b, t]), or P: u when u does not begin with it, followed by the implementation's name.";
tragerAliasUsage[P_String, short_String, full_String, u_String] :=
  If[StringStartsQ[u, short <> "["], P <> StringDrop[u, StringLength[short]], P <> ": " <> u] <>
    " (Implementation: " <> full <> ".)";

tragerExportLibrary[pub_String, priv_String] := Module[{made = {}, taken},
  (* the names in use, read once (a Names call per candidate cost ~1 s per package) *)
  (* a public name is taken only when it already means something (definitions
     or attributes: TragerIntegrate, the predicates set in C).  A bare symbol
     made by mentioning Trager`Hnf before the package loaded is not: it gets
     the alias like any other *)
  taken = Association[(Last[StringSplit[#, "`"]] -> True) & /@ Join[
    Select[Names[pub <> "*"], Function[nm, With[{q = If[StringStartsQ[nm, pub], nm, pub <> nm]},
      TrueQ[ToExpression["Length[DownValues[" <> q <> "]] > 0 || Length[OwnValues[" <> q <> "]] > 0 || Attributes[" <> q <> "] =!= {}"]]]]],
    Names["System`*"], Names["Mathilda`*"]]];
  Do[
    Module[{short, cap, P, full = name},
      (* Names gives the short name for the current context (the package is
         being loaded in it) and the full name otherwise *)
      If[StringStartsQ[name, priv], short = StringDrop[name, StringLength[priv]], short = name; full = priv <> name];
      If[StringLength[short] > 0 && LetterQ[StringTake[short, 1]] &&
         TrueQ[ToExpression["Length[DownValues[" <> full <> "]] > 0 && StringQ[MessageName[" <> full <> ", \"usage\"]]"]],
        cap = ToUpperCase[StringTake[short, 1]] <> StringDrop[short, 1];
        P = pub <> cap;
        If[!KeyExistsQ[taken, cap],
          tragerPublicAliasOf[full] = P;
          ToExpression[
            "Attributes[" <> P <> "] = Attributes[" <> full <> "]; " <>
            P <> "[Trager`Private`tragerExportArgs___] := Trager`Private`tragerPublicCall[\"" <> pub <> "\", \"" <> priv <> "\", \"" <>
              short <> "\", HoldComplete[" <> full <> "], HoldComplete[Trager`Private`tragerExportArgs]]; " <>
            P <> "::usage = tragerAliasUsage[\"" <> P <> "\", \"" <> short <> "\", \"" <> full <> "\", MessageName[" <> full <> ", \"usage\"]] <> " <>
              "Trager`Private`tragerPublicNote[\"" <> short <> "\"]; " <>
            "Protect[" <> P <> "]"];
          AppendTo[made, P]]]],
    {name, Names[priv <> "*"]}];
  made];

tragerFailQ::usage = "tragerFailQ[e] is True when e is a tragerFail[...] object.";
tragerFailQ[e_] := MatchQ[e, _tragerFail];

tragerRetryableQ::usage = "tragerRetryableQ[e] is True when e is a tragerFail[...] object that proves nothing (class Decline, Unimplemented or Incomplete), so that a caller may try another construction; False for a certificate (NonElementary), an Internal error, or a non-failure.";
tragerRetryableQ[tragerFail["Decline" | "Unimplemented" | "Incomplete" | "ConstantField", _, _]] := True;
tragerRetryableQ[_] := False;

failToList::usage = "failToList[tragerFail[class, reason, info]] is the list returned to Integrate: {\"not elementary\", reason} for a certificate, {\"implementation incomplete\", reason} for an Incomplete or Unimplemented stop, {\"failed\", reason} otherwise (an internal error is reported as {\"failed\", \"internal: \" <> invariant}).";
(* the failure list, and Trager`$LastOutcome recording its class and whether
   the integrand is outside the class the method decides ("outside" in the
   failure's info: "Bronstein" for a transcendental function, the Log/Exp
   towers Method -> "Bronstein" takes; "plain" for an integrand that is not an
   algebraic function at all).  The list itself is unchanged, so every caller
   (Bronstein, the Kummer pieces, the cascade) behaves as before; only the
   explicit method's message reads the record (Trager`TragerOutsideClass,
   Integrate`Trager in src/calculus/integrate.c) *)
failToList[e : tragerFail[cls_, _, info_]] := (
  Trager`$LastOutcome = <|"Class" -> cls, "Outside" -> If[AssociationQ[info], Lookup[info, "outside", None], None]|>;
  failToListBase[failWitnessGate[e]]);
(* A certificate with a witness (Witness.m) goes out only when its checker
   accepts it: a rejection is an internal error (the decider and the replay of
   its own hypotheses disagree), an undecided check no verdict.  Every
   certificate, witnessed or not, is recorded in Trager`$LastCertificate. *)
failWitnessGate::usage = "failWitnessGate[e] is the failure e, except that a NonElementary certificate whose info carries a \"witness\" (certificateWitness) is replayed by certificateCheck first: rejected -> tragerFail[\"Internal\", ...], undecided -> tragerFail[\"Incomplete\", ...]. It records the certificate, its witness and the check in Trager`$LastCertificate.";
failWitnessGate[e : tragerFail["NonElementary", reason_, info_]] := Module[
  {w = If[AssociationQ[info], Lookup[info, "witness", None], None], chk},
  chk = If[w === None, "unwitnessed", certificateCheck[w]];
  Trager`$LastCertificate = <|"Reason" -> reason, "Witness" -> w, "Check" -> chk|>;
  Which[
    chk === "accepted" || chk === "unwitnessed", e,
    MatchQ[chk, {"rejected", _}],
      tragerFail["Internal", "certificate witness rejected (" <> chk[[2]] <> "): " <> reason, info],
    True,
      tragerFail["Incomplete", "certificate not confirmed by its witness (" <> chk[[2]] <> "): " <> reason, info]]];
failWitnessGate[e_] := e;
failToListBase::usage = "failToListBase[tragerFail[class, reason, info]] is the list of failToList, without the record.";
failToListBase[tragerFail["NonElementary", reason_, _]] := {"not elementary", reason};
failToListBase[tragerFail["Incomplete", reason_, _]] := {"implementation incomplete", reason};
failToListBase[tragerFail["Unimplemented", reason_, _]] := {"implementation incomplete", reason};
(* "ConstantField": the general record found dim L(0) > 1, the signal that
   TragerIntegrateCurve answers by the constant-field route; reported as
   incomplete only where no caller takes that route *)
failToListBase[tragerFail["ConstantField", reason_, _]] := {"implementation incomplete", reason};
failToListBase[tragerFail["Decline", reason_, _]] := {"failed", reason};
failToListBase[tragerFail["Internal", reason_, _]] := {"failed", "internal: " <> reason};

(* -------------------------------------------------------------------------- *)
(* Predicates on the base field Q.                                            *)
(* -------------------------------------------------------------------------- *)

rationalNumberQ::usage = "rationalNumberQ[c] is True for an explicit integer or rational number.";
rationalNumberQ[c_] := IntegerQ[c] || Head[c] === Rational;

rationalPolyQ::usage = "rationalPolyQ[p, x] is True when p is a polynomial in x with coefficients in the constant field (after expansion): rationals, and Gaussian rationals under tragerConstantI.";
rationalPolyQ[p_, x_Symbol] :=
  PolynomialQ[p, x] && AllTrue[CoefficientList[Expand[p], x], constantFieldNumberQ];

constantFieldNumberQ::usage = "constantFieldNumberQ[c] is True when c is in the constant field in use: a rational number; a Gaussian rational while tragerConstantI is True (Q(i), Phase 4.1); an explicit algebraic number built from rationals and radicals of rationals while tragerAlgConstants is non-empty (Phase 4.3).";
constantFieldNumberQ[c_] := rationalNumberQ[c] ||
  (* Phase 4.4: with symbolic parameters the constant field is Q(params); a
     coefficient of a numerator or denominator is a polynomial in them *)
  (tragerParams =!= {} && !NumericQ[c] && PolynomialQ[c, tragerParams] &&
    AllTrue[Flatten[{CoefficientList[Expand[c], tragerParams]}], rationalNumberQ]) ||
  (TrueQ[tragerConstantI] && MatchQ[c, Complex[(_Integer | _Rational), (_Integer | _Rational)]]) ||
  (tragerAlgConstants =!= {} && NumericQ[c] &&
    FreeQ[c, Pi | E | EulerGamma | Catalan | _Log | _Real | _AlgebraicNumber] &&
    FreeQ[c, r_Root /; !tragerConstAtomQ[r]] &&
    FreeQ[c, p : Power[b_, e_] /; ! (rationalNumberQ[b] && rationalNumberQ[e]) && ! (rationalNumberQ[e] && IntegerQ[e]) &&
      !tragerConstAtomQ[p]] &&
    (TrueQ[tragerConstantI] || FreeQ[c, _Complex]));

rationalFunctionQ::usage = "rationalFunctionQ[e, x] is True when e is a rational function of x with coefficients in the constant field (constantFieldNumberQ).";
rationalFunctionQ[e_, x_Symbol] := Module[{t = Together[e]},
  rationalPolyQ[Numerator[t], x] && rationalPolyQ[Denominator[t], x]];

algebraicNumberQ::usage = "algebraicNumberQ[c] is True when c is an explicit algebraic number: rationals and Gaussian rationals combined with radicals of rationals by + - * / and rational powers (no symbol, no transcendental constant, no inexact number).";
algebraicNumberQ[c_] := NumericQ[c] && FreeQ[c, Pi | E | EulerGamma | Catalan | _Log | _Exp | _Real] &&
  FreeQ[c, Complex[a_, b_] /; !(rationalNumberQ[a] && rationalNumberQ[b])] &&
  FreeQ[c, Power[b_, e_] /; !rationalNumberQ[e]];

algebraicRationalFunctionQ::usage = "algebraicRationalFunctionQ[e, x] is True when e is a rational function of x whose coefficients are algebraic numbers (algebraicNumberQ): a rational function over a number field Q(theta).";
algebraicRationalFunctionQ[e_, x_Symbol] := Module[{t = Together[e], num, den},
  num = Expand[Numerator[t]]; den = Expand[Denominator[t]];
  PolynomialQ[num, x] && PolynomialQ[den, x] &&
    AllTrue[Join[CoefficientList[num, x], CoefficientList[den, x]], algebraicNumberQ]];

rationalInXYQ::usage = "rationalInXYQ[e, x, y] is True when e is a rational function of the two symbols x, y with coefficients in the constant field (constantFieldNumberQ).";
rationalInXYQ[e_, x_Symbol, y_Symbol] := Module[{t = Together[e], num, den},
  num = Expand[Numerator[t]]; den = Expand[Denominator[t]];
  PolynomialQ[num, {x, y}] && PolynomialQ[den, {x, y}] &&
    AllTrue[Flatten[{CoefficientList[num, {x, y}], CoefficientList[den, {x, y}]}],
      constantFieldNumberQ]];

rdeg::usage = "rdeg[r, x] is the degree of the rational function r in x (degree of numerator minus degree of denominator); -Infinity for 0.";
rdeg[r_, x_Symbol] := Module[{t = Together[r]},
  If[t === 0, -Infinity,
    Exponent[Numerator[t], x] - Exponent[Denominator[t], x]]];

tragerOption::usage = "tragerOption[name] is the default value of an internal setting. None of them limits the problems the method decides: searches (shift points, good primes, torsion orders, residue fields) run as long as the problem needs. \"KauersMaxPower\" (largest ideal power tried by Kauers' heuristic, a heuristic method by definition), \"RealFormMaxLeaves\" and \"RealFormTime\" (size and time limits of the real-form presentation; the verified answer is returned either way), \"DirectPowerMaxOrder\" (largest torsion order whose generator is found from the ideal power directly rather than by reduced class arithmetic: a choice of method), \"TorsionScreenPrimes\" (extra good primes at which N delta-bar must vanish before the characteristic-0 principality test of N delta is attempted; a nonzero class there proves N delta is not principal), \"NativeKernels\" (True: Hermite forms, Popov forms, determinants/adjugates and Q(theta)[x] division and gcds go through the FLINT` polynomial-matrix kernels first, the package routines remaining the fallback; False: package routines only, the reference for tests and A/B timing), \"ModularIdeals\" (True: the Hermite forms of an ideal inverse, and of a residue ideal whose generators include D (idealFromGenerators[F, B, gens, D]), are taken modulo a known multiple of the determinant, the residue supports reduce the norm modulo D before the resultant, and the class mod p of a divisor with large coefficients goes through the degree-0 lattice (generalClassModPLattice); False: the plain routes, the reference for tests -- ideals, supports and orders are the same), \"DirectClassMaxCoefficient\" (largest |c_i| for which the class of Sum c_i delta_i mod p is reduced from the ideal product itself rather than by the degree-0 lattice: a choice of method), \"LazyClassNumber\" (True: at a good prime with p^genus > \"EagerClassNumberMaxOrder\" the class number is computed only when an order needs it -- an order found among the first \"SmallOrderSearch\" multiples, the second prime of the two-prime rule and the screening prime do without it; False: every good prime computes it, the reference for tests -- the orders, N and certificates are the same), \"TracePrincipalPrecheck\" (True: a trace functional divisor of the general trace certificate with entries <= 6 is first tested for principality exactly, over Q(gamma); False: its order comes from the reductions alone -- the verdicts are the same, see generalTraceCertificateAt), \"GeneralOrbitsFirst\" (True: on a general curve of positive genus whose residues span a field larger than one residue's, the orbit construction is tried first and kept when every orbit divisor is principal; False: the Q-basis construction first, as before -- either is complete and verified, the logands may differ by constants), \"IntegrandField\" (True: a radical tower whose integrand generates a smaller field than the primitive element Sum t_i goes on the curve of the integrand's own minimal polynomial, from resultants (curveFromIntegrandField); False: the primitive-element curve from the lex Groebner basis only), \"ModularWeakPopov\" (True: the weak Popov form of a Hermite-form ideal basis over Q or Q(theta) (normalizeAtInfinity) is computed from images modulo primes by the certified multi-modular kernel -- the same form; False: the direct reduction, the reference for tests), \"ModularPrincipalTest\" (True: principalGenerator first reduces the ideal modulo one prime of the field -- a reduced module without elements regular at infinity proves the divisor non-principal -- and otherwise reconstructs only the regular row of the weak Popov form from images modulo primes, certified to be a generator (principalRowModular); False: the full form only -- the verdicts and generators are the same), \"ModularSmallMultiples\" (True: where no frame mod p exists, the least principal multiple N delta of a Q-basis divisor and its generator are read from images modulo primes (generalSmallMultipleModular), checked by the exact residual of the logarithmic part, with a rerun without shortcuts when it fails; False: the exact ideal powers over the residue field, the reference -- the generators are the same), \"TwoGeneratorProducts\" (True: the Q-basis divisors' ideals are accumulated with each factor written by two checked generators (idealTimesTwoGenerator), 2m products instead of m^2; False: idealTimes -- the ideals are the same canonical forms), \"SplitFrame\" (True: at a prime where the general curve has no inert fibre, the frame mod p sits over any unramified fibre, several places at infinity, and jacReduce takes an element of unit leading part at infinity (generalFrameModPSplit, jacUnitLeadingRow); False: such a prime is rejected, as before -- the orders mod p are the same, only more primes are good), \"ResidueExtension\" (True: when the residue field of the general torsion has no prime of degree 1 over p, its data are reduced at a prime of the least degree f <= \"ResidueExtensionMaxDegree\" into GF(p^f) (fieldGFq), the class group order over GF(p^f) from the same L-polynomial (generalClassNumber with f); False: such a prime is rejected, as before -- the two-prime rule holds at any prime of good reduction of the residue field, so the verdicts are the same, only smaller primes are good), \"ConstantLinearSplit\" (True: TragerIntegrate first splits an integrand whose constants -- radicals of rationals, I -- only multiply, over a curve over Q, by linearity over Q(constants) into integrals over Q (constantLinearSplit); a coordinate without a verdict falls back to the usual route; False: the constants go into the constant field, as before), \"NativeGFq\" (True: over GF(p^f) (fieldGFq) the FLINT` polynomial-matrix kernels run natively (fq_nmod: Hermite and weak Popov forms, products, determinants and adjugates, division, gcds); False: the package routines over GF(p^f), the reference for tests -- the same forms), \"ResidueExtensionFirst\" (True, with the native GF(p^f) kernels: the good-prime search takes primes of degree f <= \"ResidueExtensionMaxDegree\" of the residue field in its first pass, so a small prime of degree 2 comes before a large prime of degree 1; False: degree 1 first, GF(p^f) only as the Q-basis construction's last resort, as before), \"ConstantSplitParamBudget\" (seconds for the coordinates of constantLinearSplit beside symbolic parameters, which the former route declined at once; on expiry the former route runs: a choice of method, never a verdict), \"ConjugateComponents\" (True: a curve over Q that is not absolutely irreducible, whose antiderivative on one component has constants beyond the constant field, is integrated on every conjugate component and answered by the interpolation in gamma(x, y) of the component answers (integrateGeneralCurveConjugates); False: such a case is incomplete, as before), \"SecondPrimeUnbounded\" (True: in the general torsion only the first prime of a pair needs its class number, so only it is kept to p^genus <= 4*10^7; the second prime and the screening prime read no class number (the Weil bound, generalOrderModPGiven) and may be larger -- genus >= 13 curves get a pair at p = 3 and a larger q; False: every prime within the range, as before), \"InfinityFrame\" (True: when no finite point b of GF(p) gives a frame mod p, the record's own infinity -- the shift point, ordinary and without residues -- serves when it stays ordinary mod p, inert or split; False: such a prime is rejected, as before), \"GeneralTorsionFallback\" and \"RadicalTorsionBudget\" (the radical torsion searches the order at its first prime p by baby-step giant-step, about p^(genus/2) class operations; past the budget (20000) TragerIntegrate decides the integrand by the general engine on the curve q Y^n = p instead (generalTorsionFallback), whose class numbers come from the L-polynomial; False: the search runs to the end, as before), \"NativeScalars\" (True: the scalar reductions over GF(p) and GF(p^f) -- kc, gfModQ -- go through FLINT`FiniteFieldReduce first, the package routines remaining the fallback for constants, parameters and anything out of its scope; False: the package routines only, the reference for tests -- the same canonical forms), \"ParamTraceCertificate\" (True: over Q(parameters) the trace certificate of non-elementarity runs at a good specialisation of the parameters (paramTraceCertificate), whose divisor of infinite order proves the generic one of infinite order; False: no trace certificate over Q(parameters), as before), \"GeneralConstantsAbsoluteRoot\" (True: with a general constant field (Root objects, nested radicals) the field of one residue is always built absolute over K0, even for a residue factor over Q, since a literal Root beside a relative Q[t]/(q) is never reduced by the evaluator; False: the relative field over Q for a factor free of constants, as before), \"LogPartPassFallback\" (True: a decline of the radical torsion past its budget inside the Q-basis construction is passed on to TragerIntegrate, which answers it by the general engine (generalTorsionFallback); False: it ends as Trager:logpart when every residue is rational, as before), \"ComplexRadicalRoots\" (True: TragerIntegrate writes complex radical constants -- even roots of negative rationals other than -1, radicals of non-rational complex numbers -- as powers of Root objects first and maps the answer back (complexRadicalRoots); False: they stay radicals, as before), \"GaussianConstantField\" (True: the constant field K0 of a curve over Q that splits over Q(i) or Q(Sqrt[-3]) is presented by I (tragerConstantI) and its radical atoms, and the general engine runs over constNF[] with I; False: the quadratic Root object, which the evaluator turns back into I and radicals (integralBasis, constant outside the residue field), as before), \"CurveConstants\" (True: TragerIntegrateCurve declares the radical constants and I of a curve that is not over Q as the constant field (tragerAlgConstants, tragerConstantI), so the general engine runs over constNF[]; False: such a curve reaches the integral basis over Q and declines, as before), \"KedlayaLPolynomial\" (True: in the general torsion the class number of a curve of degree 2 in y, or a binomial in y, above the place-count range comes from its L-polynomial by p-adic cohomology (c[\"LPolynomial\", Modulus -> p]: Kedlaya, Gaudry-Guerel), so a first prime exists at any genus; False: such a prime is rejected, as before (genus >= 14 at p = 5 had none)), \"KedlayaMixed\" (True: a superelliptic model w^m = Prod f_i^e_i mod p with mixed exponents e_i mod m, every e_i prime to m (the radical ((x^4 + 1)^2 (x + 2))^(1/3)), gets its L-polynomial from the R-pole generalisation of Gaudry-Guerel (c[\"LPolynomial\", Modulus -> p], kernel kd_lpoly_mixed); False: only squarefree models, as before -- such a curve above the place-count range had no first prime), \"CompleteCurveZero\" (True: when curveZeroQ's reduction by the constants' relations leaves a nonzero remainder, every coefficient of it in x and y is tested by RootReduce, so the test is complete for algebraic-number constants (relations such as 2^(1/4)^2 = Sqrt[2] are not missed); False: the reduction only, as before -- a false negative there was the only way to the former site TragerGeneral:constantFieldAnswer), \"KedlayaAbove\" (the least p^genus at which generalLPolynomial takes the p-adic L-polynomial instead of the place counts (default the place-count range, where the counts stay the reference)), \"ConstantPrimitiveElement\" (True: when ToNumberField gives no primitive element for the constants of the integrand, the field of its coefficients (constCoefficientField) or Trager's primitive element built one generator at a time (constPrimitiveElement) presents it by one Root object; False: such an integrand is incomplete (Trager:algebraic-constant), as before), \"QuadraticOrbitBasis\" (True: over a general constant field, residues +-gamma (one even quadratic factor of R) get the Q-basis construction over the orbit field K0(gamma) (quadraticOrbitBasisLogPart); False: the splitting field is rebuilt by the K0 tower, as before), \"TraceIntegralLogPart\" (True: after the orbit construction fails and before the Q-basis construction over the splitting field, the log part is assembled from the generators of the trace divisors over Q(gamma) by a linear system (Combot 2021, Thm 1; TraceIntegrals.m), returned only with a zero exact residual, never a verdict; \"TraceIntegralMinDegree\" (4) is the least degree of a factor of R for which it is tried over Q -- an order of constructions, measured), \"MinimalFieldLogPart\" (True: on the radical engine over the constant field Q, when the field of all residues is larger than the field of one, the logarithmic part is first built one Galois orbit of residues at a time over K(gamma), deg gamma = deg q, and the Q-basis construction over the splitting field runs only when an orbit divisor is not shown torsion; False: the Q-basis construction first in positive genus and for small multiquadratic fields in genus 0, as before -- both are complete and verified, the answers differ in their constant field), \"SymmetrisedOrbits\" (True: when the plain orbit divisor fails and the residues are closed under multiplication by the e-th roots of unity, e composite, the symmetrised divisor Sum_{d | rad e} (rad e/d) mu(d) Delta(Z^d - gamma^d) is tried before the splitting field; False: not tried), \"ScaledOrbits\" (True: factors of the residue polynomial whose roots are rational multiples of one another form one orbit class over Q(gamma), with the divisor Sum_j L c_j Delta(c_j gamma) (orbitScaleGroups); False: each factor alone, as before), \"LogPresentation\" (True: the verified answer of the radical engine is presented as FriCAS and Goursat present theirs (presentLogs, LogToArcTan.m): the algebraic part collected in the powers of the radicals, RootSum content and reference poles removed, logarithms with coefficients equal up to sign combined, conjugate pairs as ArcTanh, half angles, logands in the radical alone, each step kept only when no larger and verified again; False: the former presentation), \"MinimalFieldConstants\" (True: the minimal-field log part also over I and radical constants, with the orbit fields absolute over the constant field; only its verified answer is taken, any throw or a run past \"MinimalFieldConstantsBudget\" (CPU seconds) hands back to the former route, which alone certifies; False: over Q only, as before), \"ConjugateComponentCheck\" (True: the conjugate-component interpolation of a curve that is not absolutely irreducible is proved component by component -- gamma = c_k on F_k exactly, and the component answer there -- before the whole interpolation is differentiated; False: the global check only), \"LinearRadicandRational\" (True: radicals that are all powers of one radicand linear in x, at least two of them different, are integrated on the rational curve t^N = a x + b and mapped back, verified (linearRadicandRational); False: the usual route), \"LinearRadicandRootSum\" and \"RootSumOverRealForm\" (True: for an integrand with one radical of a radicand linear in x, f dx = (q + R/Q) dt on t^N = a x + b with Q a squarefree binomial t^m - c0 with an irreducible factor of degree >= 3, the verified Integrate[q, t] + RootSum[Q, c Log[t - #] &] (linearRadicandRootSum; also on the u = x^k route) replaces the usual answer when that has a RootSum or more than \"RootSumOverRealForm\" (256) leaves: presentation only; False: the usual answer), \"RadicandNormal\" (True: the presentation pass writes every radical over the integrand's own polynomial radicand first; False: as computed), \"ArcIntegerMultiples\" (True: ArcTan/ArcTanh terms whose coefficients are in a ratio 2 or 3 are offered to the addition formula; False: equal coefficients up to sign only), \"RootSumNormalize\" (True: the presentation pass writes each RootSum over a monic integral polynomial, the root scaled by the least integer that does it, with primitive logands (rootSumNormalize); False: as computed), \"TowerNormalAlgebraic\" (True: the presentation pass first writes the algebraic part in the normal form of the radical tower of the integrand -- triangular reduction, one denominator per basis monomial, an additive constant dropped (towerNormalAlgebraic) -- and the general surface engine (nested radicals, composita) presents its answers; False: as before), \"CheckPresented\" (True: the radical engine checks its presented answer exactly (PossibleZeroQ) and returns it, the raw answer checked and returned only when that check fails; False: the raw answer checked, then presented), \"CurvePresentation\" (True: TragerIntegrateCurve answers go through the presentation pass, verified again modulo the curve (presentCurveAnswer); False: as computed), \"ReducedSpecClass\" (True: the class mod p of a divisor spec with a coefficient |b_k| > 2 is assembled from the reduced classes of its single residue divisors by doubling and adding (specFrameClass); False: the ideal of the whole divisor is formed and reduced once, the reference -- the reduced class is unique, so the orders are the same), \"DirectScalars\" (True: FLINT`FiniteFieldReduce maps every leaf into GF(p) and reduces modulo mu during the ring operations; False: it expands over Q first and reduces once, the reference -- the same canonical forms), \"ParamLinearSplit\" (True: an integrand polynomial in its symbolic parameters, which occur in the numerator only, is integrated one monomial coordinate at a time over Q and the verified sum returned when every coordinate is elementary (paramLinearSplit); otherwise, and with False, the parametric route over Q(params)), \"NativeParamExtension\" (True: a residue field Q(params)[t]/(mu) whose minimal polynomial involves the parameters runs in the FLINT` ffield kernels (ff_fnx_ctx_init_param); False: the package routines over such a field, the reference -- the same canonical forms), \"AdjugateInverse\" and \"AdjugateInverseMaxDegree\" (True: an inverse modulo mu over Q(params) is the first cofactor column of the multiplication matrix over its determinant (fnAdjugateInverse), for deg mu up to the maximum (8); False: the extended Euclidean algorithm -- the same element), \"KummerRationalize\" (True: over Q(params) a compositum with a radical denominator is cleared in the Kummer ring (KummerRationalize) and split by Kummer class, a piece alone in its class certifying the integrand; False: such a compositum declines, as before), \"KummerScreenBudget\" (CPU seconds per piece of the certificate screen of the rationalised compositum: a choice of order, never a verdict), \"CanonicalLogands\" (True: the presentation writes every Log, ArcTan and ArcTanh argument as one element Sum q_i(x) y^i of the function field, its rational factors split off into the answer's rational logarithms, factored and merged, a logand r(x) h^2 on a square-root curve as 2 Log[h] (canonicalLogands, LogToArcTan.m), verified with no size test; False: the arguments as the earlier passes leave them), \"CompactGeneratorMaxOrder\" (the largest Total[Abs[e]] of a compact generator Prod u^e (reduced class arithmetic, Jacobian.m) that combineGenerator multiplies out into one element (128); a larger one stays a sum of logarithms: presentation only), \"ConstantFieldNorm\" (True: the norm over Q of a residue factor with radical constants, with or without I, is one resultant over the constant field K0 = constNF[] (gaussianRootObjects), of degree [K0 : Q] deg q; False: one resultant per radical atom, as before -- Sqrt[6] beside Sqrt[2] and Sqrt[3] then counted as independent, a norm of degree 256 for a residue of degree 16: the same roots, found in 0.13 s instead of over 600 s), \"RealForm\" (True: the presentation writes complex logarithms and RootSums in real form -- the formal real part of each complex logarithm (presentReal), I k Log[u] with |u| constant as an ArcTan (unitLogArcTan), small RootSums as explicit real ArcTan, ArcTanh and Log terms with the continuity repair (RootSumPresent`PresentRootSums); False: none of the three, so the answer keeps the complex logarithms and RootSums the construction found; the other identities of the presentation still apply (an ArcTanh of a conjugate pair, a half angle), and the answer is verified either way), \"ContinuityRepair\" (True: the ArcTan summands of the real form that jump on the real domain of f are replaced by forms with the same derivative and fewer jumps, and jumps left are pinned by UnitStep cuts proved exact (RootSumPresent`ContinuityRepair, StepCertificate); False: the smallest verified real candidate as it is built, before any repair -- it may jump where f is continuous; Trager`RealJumps lists the jumps), \"FactoredLogands\" and \"FactoredLogandsDigits\" (True: an orbit answer that loses more than \"FactoredLogandsDigits\" (8) digits in machine arithmetic near the real poles of f (answerDigitsLost) is written with its constants spelled stably, or computed again with every orbit generator kept as a product of small factors by doubling and adding over a frame at a root of G (FactoredLogands.m, Miller), taken when that answer is well conditioned; False: the single logand as computed), \"ReduceByAdjugate\" (True: a reduced class over a number field divides by the determinant of the multiplication matrix in F[t] rather than by its norm over Q (jacReduceAdjugate), the same canonical form; False: the norm route, the reference), \"EvenQuarticDenest\" (True: an even quartic RootSum c4 Z^4 + c2 Z^2 + c0 over Q(params) is also written with the denested roots +-(A +- B)/2, A^2 = -c2/c4 + 2 q, B^2 = -c2/c4 - 2 q, q^2 = c0/c4 (TRAGER_PARAMETERS section 24, Lemma B), and the smaller verified real form is kept; False: only the nested roots +-Sqrt[(-c2 +- Sqrt[c2^2 - 4 c0 c4])/(2 c4)])).";
tragerOption["KauersMaxPower"] = 16;
tragerOption["RealFormMaxLeaves"] = 1500;
tragerOption["RealFormTime"] = 5;
tragerOption["DirectPowerMaxOrder"] = 12;
tragerOption["NativeKernels"] = True;
(* Phase 4.5: rational function fields fieldFn through the native kernels
   (src/poly/ffield/); on since the certified multi-modular Hermite form and
   extended gcd removed the coefficient-growth regression (v0.6570) *)
tragerOption["NativeFn"] = True;
tragerOption["TorsionScreenPrimes"] = 3;
tragerOption["ModularIdeals"] = True;
tragerOption["DirectClassMaxCoefficient"] = 8;
tragerOption["LazyClassNumber"] = True;
tragerOption["EagerClassNumberMaxOrder"] = 10^6;
tragerOption["SmallOrderSearch"] = 12;
tragerOption["TracePrincipalPrecheck"] = False;
tragerOption["GeneralOrbitsFirst"] = True;
tragerOption["IntegrandField"] = True;
tragerOption["ModularWeakPopov"] = True;
tragerOption["ModularPrincipalTest"] = True;
tragerOption["ModularSmallMultiples"] = True;
tragerOption["TwoGeneratorProducts"] = True;
(* Trager completeness: the general torsion mod p without an inert fibre *)
tragerOption["SplitFrame"] = True;
tragerOption["ResidueExtension"] = True;
tragerOption["ResidueExtensionMaxDegree"] = 4;
tragerOption["ConstantLinearSplit"] = True;
tragerOption["NativeGFq"] = True;
tragerOption["ConstantSplitParamBudget"] = 20;
tragerOption["ConjugateComponents"] = True;
tragerOption["SecondPrimeUnbounded"] = True;
tragerOption["InfinityFrame"] = True;
(* "RadicalInfinityFrame" (True: on a radical curve Y^m = G with gcd(deg G, m)
   = 1 the single place at infinity is the frame of the reduced class
   arithmetic when there is no rational root of G (characteristic 0,
   generatorTerms) and at every good prime without the image of one
   (goodPrime), Jacobian.m; False: a root of G only, as before -- the orders
   and verdicts are the same, more primes are good and large orders get the
   reduced generator).  "TraceFactorPattern" (True: the trace certificate
   factors the residue polynomial over Q(gamma) by its predicted pattern --
   the gcds with gamma^phi(d) Phi_d(Z/gamma), d | e, then the cofactors --
   each piece certified irreducible by degrees modulo primes of degree 1 of
   Q(gamma), factorOverField only for a piece without a certificate,
   traceFactorsOverField; False: factorOverField of every factor -- the same
   irreducible factors) *)
tragerOption["RadicalInfinityFrame"] = True;
tragerOption["TraceFactorPattern"] = True;
tragerOption["GeneralTorsionFallback"] = True;
tragerOption["RadicalTorsionBudget"] = 20000;
tragerOption["NativeScalars"] = True;
tragerOption["ParamTraceCertificate"] = True;
tragerOption["GeneralConstantsAbsoluteRoot"] = True;
tragerOption["LogPartPassFallback"] = True;
tragerOption["ComplexRadicalRoots"] = True;
tragerOption["GaussianConstantField"] = True;
tragerOption["CurveConstants"] = True;
tragerOption["KedlayaLPolynomial"] = True;
tragerOption["KedlayaAbove"] = 4*10^7;
tragerOption["KedlayaMixed"] = True;
tragerOption["CompleteCurveZero"] = True;
tragerOption["MinimalFieldConstants"] = True;
tragerOption["MinimalFieldConstantsBudget"] = 25;
tragerOption["ConjugateComponentCheck"] = True;
tragerOption["LinearRadicandRational"] = True;
tragerOption["RadicandNormal"] = True;
tragerOption["CurvePresentation"] = True;
tragerOption["CheckPresented"] = True;
tragerOption["TowerNormalAlgebraic"] = True;
tragerOption["RootSumNormalize"] = True;
tragerOption["ArcIntegerMultiples"] = True;
tragerOption["ConstantPrimitiveElement"] = True;
tragerOption["QuadraticOrbitBasis"] = True;
tragerOption["MinimalFieldLogPart"] = True;
tragerOption["SymmetrisedOrbits"] = True;
tragerOption["ScaledOrbits"] = True;
tragerOption["LogPresentation"] = True;
(* the three presentation switches the reader of SI II, Ch. 15, turns off one
   at a time: the real form, the continuity repair, the even-quartic denesting *)
tragerOption["RealForm"] = True;
tragerOption["ContinuityRepair"] = True;
tragerOption["EvenQuarticDenest"] = True;
(* unreleased: Trager fast ideals (TRAGER_PLAN.md, "Fast ideal and divisor
   arithmetic: literature and design") *)
tragerOption["ReducedSpecClass"] = True;
tragerOption["DirectScalars"] = True;
tragerOption["ParamLinearSplit"] = True;
(* unreleased (adversarial C15): radicals of perfect powers reduced (perfectPowerRadicals, Pipeline.m) *)
tragerOption["PerfectPowerRadicals"] = True;

paramPointNote::usage = "paramPointNote[site, sigma, reason] appends {site, sigma, reason} to Trager`$ParamPointLog when it is a list (None by default: nothing is done, no cost): site names the specialisation search, sigma the candidate point (rules for the parameters, in public form), reason \"good\" (or \"good: ...\") or why the point was rejected.";
paramPointNote[site_String, sigma_, reason_] := If[ListQ[Trager`$ParamPointLog],
  Trager`$ParamPointLog = Append[Trager`$ParamPointLog, {site, tragerPublicForm["Trager`", "Trager`Private`", sigma], reason}]; Null];

tragerLogRoutes::usage = "tragerLogRoutes is the list of the constructions that built the logarithmic parts since it was last reset to {} (a diagnostic for tests and tools/trager_form_compare.py): \"Orbit\", \"SymmetrisedOrbit\" (one Galois orbit of residues at a time over K(gamma)), \"OrbitFailed\" (an orbit divisor not shown torsion; the former route follows), \"QBasis\" (Trager's Q-basis over the field of all residues), \"QuadraticOrbitBasis\", \"TraceIntegral\" (the trace integrals over the field of one residue, TraceIntegrals.m), \"TraceIntegralFailed\" (no answer from them; the former route follows) -- both on the radical and on the general engine --, \"GeneralQBasis\" (the general engine's Q-basis construction over the field of all residues).";
tragerLogRoutes = {};
tragerRoutesMark::usage = "tragerRoutesMark is the length of tragerLogRoutes when the last outermost Trager integration began (tragerRouteScope): logRoutes[] reads the routes after it.";
tragerRoutesMark = 0;
tragerRouteScope::usage = "tragerRouteScope[body] evaluates body as one outermost integration for logRoutes: the first (outermost) scope sets tragerRoutesMark to the current length of tragerLogRoutes; nested scopes evaluate body directly. HoldAll.";
SetAttributes[tragerRouteScope, HoldAll];
tragerRouteScope[body_] := If[TrueQ[tragerRoutesOpen], body,
  Block[{tragerRoutesOpen = True}, tragerRoutesMark = Length[tragerLogRoutes]; body]];
logRoutes::usage = "logRoutes[] is the list of the constructions that built the logarithmic parts (the strings of tragerLogRoutes: \"Orbit\", \"QBasis\", \"TraceIntegral\", \"GeneralQBasis\", \"ParamRadicals\", ...) recorded by the last outermost TragerIntegrate, TragerIntegrateCurve or Integrate[f, x, Method -> \"Trager\"] call, in the order they were taken; {} when it recorded none.";
logRoutes[] := Drop[tragerLogRoutes, Min[tragerRoutesMark, Length[tragerLogRoutes]]];
tragerNoteRoute::usage = "tragerNoteRoute[s] appends s to tragerLogRoutes.";
tragerNoteRoute[s_String] := (tragerLogRoutes = Append[tragerLogRoutes, s]; tragerVerbose[1, "route", "construction" -> s]; Null);
tragerOption["ResidueExtensionFirst"] = False;   (* measured slower: see TRAGER_PLAN.md, round 3 (r) *)

tragerConstantI::usage = "tragerConstantI is True while an integrand with Gaussian-rational constants is integrated (constant field Q(i), Bronstein Phase 4.1). Factorisations are then over Q(i) (tragerFactorList), every number field built contains i or is relative over Q(i), and reduction mod p refuses the data (goodPrimes).";
tragerConstantI = False;

tragerFactorList::usage = "tragerFactorList[p] is FactorList[p] over the constant field: over Q(i) (Extension -> I) when tragerConstantI is True, so an irreducible factor is irreducible over the constants actually in use (a factor irreducible over Q but split over Q(i), z^2 + 1, would make Q(i)[t]/(mu) a ring with zero divisors and its zero tests wrong). Over Q otherwise.";
tragerFactorList[p_] := With[{ext = tragerExtension[]},
  If[ext === {}, FactorList[p], FactorList[p, Extension -> ext]]];

tragerTogether::usage = "tragerTogether[e] is Together[e] over the constant field in use: with radical constants (tragerAlgConstants non-empty) the exact normal form over Q(constants) in the primitive element of constNF[] (denominators rationalised), since a cancellation that needs Sqrt[2]^2 = 2 is otherwise missed and a combined zero reads as a non-zero sum (Phase 4.3b). The same as rc[fieldQ[], e].";
tragerTogether[e_] := Which[
  tragerAlgConstants === {}, Together[e],
  FreeQ[e, (_Power | _Root)?tragerConstAtomQ], Together[e],
  True, Module[{r = Together[e, Extension -> Automatic]},
    (* over the extension Together combines AND cancels over Q(constants)
       (Trager's Hermite divides D0 by V^j through it); on a multivariate sum
       it can return the sum uncombined, and then the exact combination over
       Q[g] is used (tragerCombineConstNF) *)
    If[tragerCombinedQ[r], r, tragerCombineConstNF[e]]]];

tragerCombinedQ::usage = "tragerCombinedQ[r] is True when r is a single fraction num/den with num and den free of reciprocals of non-numeric expressions (an uncombined sum hides one inside the numerator, whatever the head at the top).";
tragerCombinedQ[r_] := FreeQ[{Numerator[r], Denominator[r]}, Power[b_, k_?Negative] /; !NumericQ[b]];

tragerCombineConstNF::usage = "tragerCombineConstNF[e] combines e over Q(constants) exactly: the constants in the primitive element g of constNF[], Together over Q[g], numerator and denominator reduced mod mu(g), g mapped back (an exact zero is 0). It combines but does not cancel factors that divide only modulo mu.";
tragerCombineConstNF[e_] := Module[{F = constNF[], t, mu, g, num, den},
  g = F["t"]; mu = F["mu"];
  t = Together[fieldSubI[F, e]];
  num = Expand[PolynomialRemainder[Expand[Numerator[t]], mu, g]];
  If[num === 0, Return[0, Module]];
  den = Expand[PolynomialRemainder[Expand[Denominator[t]], mu, g]];
  constFieldReadback[F, num]/constFieldReadback[F, den]];

tragerGCD::usage = "tragerGCD[a, b] is PolynomialGCD[a, b] over the constant field in use (Extension -> Automatic with radical constants, Phase 4.3b).";
tragerGCD[a_, b_] := If[tragerAlgConstants === {}, PolynomialGCD[a, b], PolynomialGCD[a, b, Extension -> Automatic]];

tragerMonic::usage = "tragerMonic[p, Z] is the polynomial p(Z) divided by its leading coefficient, in canonical form over the constant field in use (Phase 4.3b C4): kc[fieldQ[], .] rationalises the coefficients over Q(constants) (kcConstQ), where Expand left 1/(2^(1/3) ...) coefficients and two equal factors could differ in shape. Over Q (or Q(i)) it is Expand[p/lc].";
tragerMonic[p_, Z_Symbol] := With[{m = p/Coefficient[p, Z, Exponent[p, Z]]},
  If[tragerAlgConstants === {} && tragerParams === {}, Expand[m], kc[baseField[], m]]];

tragerRadicalContent::usage = "tragerRadicalContent[b] is the absolute value |c| of the rational content c of the radicand b (numerator content over denominator content): b = |c| u with u free of a rational content.";
tragerRadicalContent[b_] := Module[{t = Together[b], cn, cd},
  cn = First[FactorTermsList[Numerator[t]]]; cd = First[FactorTermsList[Denominator[t]]];
  If[rationalNumberQ[cn/cd] && cn/cd =!= 0, Abs[cn/cd], 1]];

tragerExtractRadicalContent::usage = "tragerExtractRadicalContent[f, x] writes every radical b^r of f (r a non-integer rational, b depending on x) with a positive rational content |c| != 1 as |c|^r (b/|c|)^r: an identity on EVERY branch, since multiplying by a positive real number does not change the argument (a negative content keeps its sign inside). Radicals equal over a larger constant field, Sqrt[2 x] and Sqrt[x], become one radical over Q(Sqrt[2]) (Phase 4.3b C7, G-nf-2). The constants |c|^r join the constant field of the integrand.";
tragerExtractRadicalContent[f_, x_Symbol] := Module[{g, nb},
  g = f /. Power[b_, r_Rational] /; !FreeQ[b, x] :>
    With[{c = tragerRadicalContent[b]},
      If[c === 1, Power[b, r], c^r Power[Expand[Together[b/c]], r]]];
  (* only when it MERGES radicands: a lone (3 x)^(-4/5) is one radical over Q
     already, and 3^(-4/5) x^(-4/5) would only enlarge the constant field
     (a degree-5 extension; trager_integrate_tests) *)
  nb[e_] := Length[DeleteDuplicates[Together[First[#]] & /@
    Cases[e, Power[b_, _Rational] /; !FreeQ[b, x], {0, Infinity}],
    Together[#1 - #2] === 0 || Together[#1 #2 - 1] === 0 &]];
  If[nb[g] < nb[f], g, f]];

tragerSquareFreeList::usage = "tragerSquareFreeList[p] is FactorSquareFreeList[p] over the constant field in use (Extension -> tragerExtension[] when it is not Q). Without the extension a polynomial with algebraic coefficients is not decomposed at all (FactorSquareFreeList[z^2 - Sqrt[2] z^3] is the polynomial itself, multiplicity 1), and Hermite reduction then saw no repeated factor: a false certificate for (x - 2^(1/3))^(-2/3) (Phase 4.3b, G-nf-8).";
tragerSquareFreeList[p_] := With[{ext = tragerExtension[]},
  If[ext === {}, FactorSquareFreeList[p], FactorSquareFreeList[p, Extension -> ext]]];

tragerAlgConstants::usage = "tragerAlgConstants is the list of the algebraic constants of the integrand other than I -- radicals of rational numbers such as Sqrt[2], 2^(1/3) -- while it is integrated (constant field Q(i?, constants), Bronstein Phase 4.3): factorisations are over the field they generate (tragerFactorList), residue fields contain them, and reduction mod p refuses them (gfMod).";
tragerAlgConstants = {};
tragerAlgebraicPart::usage = "tragerAlgebraicPart is how the general-curve engine finds the algebraic part of an integral: \"Trager\" (the default: Hermite reduction on the integral basis, van Hoeij's over Q and number fields, Round 2 over Q(params)) or \"BronsteinLazy\" (Bronstein's lazy Hermite reduction, INRIA RR-3562, LazyHermite.m: on a suitable basis, extended only where the reduction needs it; when the remainder is zero the integral is algebraic and the integral basis is never built, otherwise the integral-basis route runs as usual). Set for one call by TragerIntegrate[f, x, method, \"AlgebraicPart\" -> ap], TragerIntegrateCurve[f, {F, y}, x, method, \"AlgebraicPart\" -> ap] and Integrate[f, x, Method -> {\"Trager\", \"AlgebraicPart\" -> ap}].";
tragerAlgebraicPart = "Trager";
tragerLastAlgebraicPart::usage = "tragerLastAlgebraicPart is \"BronsteinLazy\" when the last general-curve base stage was answered by the lazy route, \"Trager\" when it built the integral basis, None before any (a diagnostic for tests, like $LastEngine).";
tragerLastAlgebraicPart = None;
tragerParams::usage = "tragerParams is the list of the symbolic parameters of the integrand (Phase 4.4: transcendental constants, D = 0), set for the duration of an integration; {} without parameters.";
tragerParams = {};

tragerParamGuardOpen::usage = "tragerParamGuardOpen is True inside the outermost TragerIntegrate or BronsteinIntegrate of an integrand with parameters (tragerParamGuard).";
tragerParamGuardOpen = False;

tragerParamGuard::usage = "tragerParamGuard[call, f, x] evaluates the integration call of f, and withdraws a non-elementarity certificate that depends on a branch chosen by the sign of a parameter (Bronstein`ParameterBranchFreeQ[f, x] not True): the engines read branches at positive sample values, and a certificate is a claim for generic parameters.";
tragerParamProved::usage = "tragerParamProved is the list of the integrands the general engine certified, inside the current tragerParamGuard, over a field it built without a parameter-dependent branch.";
tragerParamProved = {};
SetAttributes[tragerParamGuard, HoldFirst];
tragerParamGuard[call_, f_, x_Symbol] := Block[{tragerParamGuardOpen = True, tragerParamProved = {}},
  With[{r = call},
    If[MatchQ[r, {"not elementary", _}] && !TrueQ[Bronstein`ParameterBranchFreeQ[f, x]],
      failToList[tragerFail["Unimplemented", "not elementary for positive parameters only: a branch of the integrand depends on the sign of a parameter", <|"site" -> "Parameters:branch"|>]],
      r]]];

tragerParamsOf::usage = "tragerParamsOf[f, x] is the list of the symbolic parameters of f: every symbol of f other than x that is not a System` constant (Pi, E, I, ...) or a function head, sorted.";
tragerParamsOf[f_, x_Symbol] := Sort[DeleteDuplicates[Cases[{f}, s_Symbol /; s =!= x && Context[s] =!= "System`" &&
    !MemberQ[Attributes[s], Protected], {0, Infinity}, Heads -> False]]];

baseField::usage = "baseField[] is the base constant field of the integration: fieldQ[] without symbolic parameters, fieldFn[tragerParams] = Q(params) with them (Phase 4.4).";
baseField[] := Which[tragerBaseOverride =!= None, tragerBaseOverride,
  tragerParams === {}, fieldQ[], True, fieldFn[tragerParams]];

tragerBaseOverride::usage = "tragerBaseOverride is None, or a number field that baseField[] returns instead of Q: the general engine runs its base stages (curve record, Hermite reduction, residue norm) over the constant field constNF[] as a number field (kc a remainder modulo mu) instead of Q with radical constants (GeneralPipeline.m, integrateGeneralCurve).";
tragerBaseOverride = None;

tragerAbsoluteFields::usage = "tragerAbsoluteFields is True while the general engine builds the field of a residue (fieldOfRoot): over Q(constants) the field is then always absolute (\"consts\", \"rel\"), even for a residue polynomial free of the constants, so that its arithmetic stays in the FLINT kernels.";
tragerAbsoluteFields = False;

extField::usage = "extField[t, mu] is the simple extension of the base field by a root t of the monic irreducible polynomial mu(t): fieldNF[t, mu, None] over Q, fieldFn[tragerParams, {t, mu, None}] over Q(params) (Phase 4.4).";
extField[t_Symbol, mu_] := If[tragerParams === {}, fieldNF[t, mu, None],
  fieldFn[tragerParams, {t, Collect[Together[mu/Coefficient[mu, t, Exponent[mu, t]]], t, Together], None}]];

tragerExtension::usage = "tragerExtension[] is the list of algebraic generators of the constant field in use, for FactorList's Extension option: I when tragerConstantI is True, then tragerAlgConstants.";
tragerExtension[] := Join[If[TrueQ[tragerConstantI], {I}, {}], tragerAlgConstants];

tragerConstantsOf::usage = "tragerConstantsOf[f] is a generating set of the field of the radical constants of f (every Power[r, q] with r a rational number and q a non-integer rational: Sqrt[2], 2^(1/3), (-3)^(1/4)), canonicalised by canonicalRadicalGenerators: each radical b^(p/q) as b^(1/q), generators the others already give dropped; with a general constant field in use (tragerGeneralConstants) the other constant atoms (tragerConstAtomQ) follow unchanged.";
tragerConstantsOf[f_] := With[{atoms = DeleteDuplicates[Cases[{f}, p : (_Power | _Root)?tragerConstAtomQ, Infinity]]},
  Join[canonicalRadicalGenerators[Select[atoms, radicalOfRationalQ]], Select[atoms, !radicalOfRationalQ[#] &]]];

radicalOfRationalQ::usage = "radicalOfRationalQ[c] is True for b^q with b a rational number and q a non-integer rational.";
radicalOfRationalQ[c_] := Head[c] === Power && Length[c] === 2 && rationalNumberQ[c[[1]]] && Head[c[[2]]] === Rational;

canonicalRadicalGenerators::usage = "canonicalRadicalGenerators[atoms] is a canonical generating set of Q(atoms), atoms radicals b^(p/q) of rationals (radicalOfRationalQ, p/q in lowest terms). (1) Each atom b^(p/q) is replaced by b^(1/q): on the principal branch b^(p/q) = (b^(1/q))^p, and b^(1/q) = (b^(p/q))^s b^t with p s + q t = 1, so the two generate the same field. The evaluator writes 2^(2/3)/2 as 2^(-1/3), so 2^(1/3), 2^(-1/3), 2^(-2/3) all occur as atoms of one integrand: three 'generators' of the cubic field, whose primitive element was then a Root object (Root[-16 + #^3 &, 1]) instead of 2^(1/3), and the reductions through it disagreed (kExactQuoRemainder, no good prime at all, a false certificate; C01). (2) A generator lying in the field of those before it (Sqrt[6] after Sqrt[2], Sqrt[3]; degrees from constFieldDegree, sorted by LeafCount) is dropped. An atom whose b^(1/q) does not stay a radical of a rational (the evaluator writes (-1)^(1/2) as I) is kept as it is. Memoised; parameter-agnostic (constants only).";
canonicalRadicalGenerators[{}] := {};
canonicalRadicalGenerators[atoms_List] := canonicalRadicalGenerators[atoms] = Module[{gens, chosen = {}, deg = 1, nd},
  gens = Map[With[{g = #[[1]]^(1/Denominator[#[[2]]])}, If[radicalOfRationalQ[g], g, #]] &, atoms];
  gens = SortBy[DeleteDuplicates[gens], {LeafCount, Identity}];
  If[Length[gens] < 2, Return[gens, Module]];
  Do[
    nd = Quiet[catchTrager[constFieldDegree[Append[chosen, g]]]];
    (* no degree (an invariant: radicals of rationals always have a primitive
       element): keep the generator *)
    If[!IntegerQ[nd] || nd > deg, chosen = Append[chosen, g]; If[IntegerQ[nd], deg = nd]],
    {g, gens}];
  chosen];

slotSubstitute::usage = "slotSubstitute[body, v] is the body of a pure function (a RootSum summand) with its slot #1 replaced by v, leaving the slots of NESTED pure functions alone: a Root object among the constants, Root[#^3 - # - 1 &, 1], has a slot of its own, and body /. Slot[1] -> s rewrote it as Root[-1 - s + s^3 &, 1], a malformed number that leaked into the answer when the summand was taken apart (C02).";
slotSubstitute[body_, v_] := body /. {fn_Function :> fn, Slot[1] -> v};

tragerGeneralConstants::usage = "tragerGeneralConstants is True while the constant field of the integrand is a number field that radicals of rationals do not present: nested radicals (Sqrt[1 + Sqrt[2]]), Root objects, AlgebraicNumber (prepareConstantField, Constants.m). It widens the constant atoms (tragerConstAtomQ) from radicals of rationals to every exact algebraic atom of the constant field; False otherwise, so the radical-of-rational pipeline is unchanged.";
tragerGeneralConstants = False;

tragerConstAtomQ::usage = "tragerConstAtomQ[c] is True when c is an ATOM of the constant field in use: a radical b^q of a rational b (q a non-integer rational, the Phase 4.3 constants) and, under tragerGeneralConstants, also a radical b^q of an exact algebraic non-rational constant b (Sqrt[1 + Sqrt[2]], (1 + Sqrt[2])^(3/2), 1/Sqrt[3 - Sqrt[2]]) and a Root object among the declared generators tragerAlgConstants. Every algebraic constant of the data is a polynomial in these atoms; the field layer maps each into the primitive element (fieldConstRep, gfConstImage).";
tragerConstAtomQ[c_] := (Head[c] === Power && Length[c] === 2 && rationalNumberQ[c[[1]]] && Head[c[[2]]] === Rational) ||
  (TrueQ[tragerGeneralConstants] && tragerNestedAtomQ[c]);

tragerNestedAtomQ::usage = "tragerNestedAtomQ[c] is True for the atoms a general constant field adds (tragerConstAtomQ): b^q with q a non-integer rational and b an exact algebraic, non-rational constant (algebraicNumberQ; Gaussian only under tragerConstantI), or a Root object listed in tragerAlgConstants.";
tragerNestedAtomQ[c_] := Switch[Head[c],
  Power, Length[c] === 2 && Head[c[[2]]] === Rational && !rationalNumberQ[c[[1]]] &&
    algebraicNumberQ[c[[1]]] && (TrueQ[tragerConstantI] || FreeQ[c[[1]], _Complex]),
  Root, MemberQ[tragerAlgConstants, c],
  _, False];

(* nfDemoteCertificate (Phase 4.3: every non-elementarity verdict over a
   number field of radical constants demoted to Unimplemented, site
   NF:certificate) was removed in Phase 4.3b C8 (v0.6566), once the base-field,
   residue-field, torsion and k arithmetic were exact over Q(constants) and an
   adversarial review (191 sweeps), two elementary batteries (160 cases) and a
   FriCAS / group-law cross-check of 34 certificates found no false one. *)

(* -------------------------------------------------------------------------- *)
(* The verbose trace (Trager`$VerboseLevel, Trager.m).                         *)
(*                                                                            *)
(* Off (False or 0, the default) nothing is printed and nothing is computed:   *)
(* tragerVerbose holds every argument after the level, so a call site costs   *)
(* one comparison of a symbol's value.  On, a call site prints one stage      *)
(* header -- its label and the CPU time since the previous trace line,        *)
(* indented by the descent depth (tragerVerboseNest: nested TragerIntegrate   *)
(* calls, Kummer pieces, unnested images, constant splits) -- and one line    *)
(* per item, "label" -> value in InputForm or a string.  Level 1 prints the   *)
(* stages and their key results, a long value cut to its first characters    *)
(* and its leaf count; level 2 adds intermediate objects (bases, ideals, the  *)
(* torsion search per prime, presentation attempts) and prints every value   *)
(* in full.  Print is the channel: an opt-in trace, not a message (Quiet      *)
(* does not silence it).  No call site changes a value the algorithm          *)
(* computes, so the answer is the same with the trace on or off.             *)
(* -------------------------------------------------------------------------- *)

tragerVerboseLevel::usage = "tragerVerboseLevel[] is the effective trace level of Trager`$VerboseLevel as an integer: 0 for False, 0 or any other value, 1 for True or 1, n for an integer n >= 1 -- or the level inherited from an enclosing traced run of another method (MethodVerbose`TraceLevel), if larger.";
tragerVerboseLevel[] := MethodVerbose`TraceLevel[Trager`$VerboseLevel];

tragerVerboseQ::usage = "tragerVerboseQ[level] is True when the effective level of Trager`$VerboseLevel reaches level (tragerVerboseLevel[] >= level; MethodVerbose`TraceOnQ). Its first two tests, $VerboseLevel =!= False and no enclosing traced run, are the whole cost of a trace site while the trace is off.";
tragerVerboseQ[level_Integer] := MethodVerbose`TraceOnQ[Trager`$VerboseLevel, level];

tragerVerbose::usage = "tragerVerbose[level, stage, items...] prints the trace of a stage when Trager`$VerboseLevel reaches level: the stage label (a string) with the CPU seconds since the previous trace line, indented by the descent depth, then one line per item -- \"label\" -> value (value in InputForm, cut to a leaf-count summary below level 2) or a string. HoldRest: nothing after level is evaluated while the trace is off. Returns Null.";
SetAttributes[tragerVerbose, HoldRest];
tragerVerbose[level_Integer, stage_, items___] :=
  If[tragerVerboseQ[level], tragerVerbosePrint[stage, {items}]];

(* The printing, nesting and clock are the shared trace of the integration
   methods (src/internal/algebraic/MethodVerbose.m); these are its Trager
   wrappers, kept under their names for the call sites and other packages. *)
tragerVerbosePrint::usage = "tragerVerbosePrint[stage, items] prints one trace stage (see tragerVerbose) and records it as the last stage reached (tragerVerboseStage[]); MethodVerbose`TraceEmit under the name Trager.";
tragerVerbosePrint[stage_, items_List] := MethodVerbose`TraceEmit["Trager", tragerVerboseLevel[], stage, items];

tragerVerboseSeconds::usage = "tragerVerboseSeconds[t] is the CPU time t (seconds) as a string with three decimals.";
tragerVerboseSeconds[t_] := MethodVerbose`TraceSeconds[t];

tragerVerboseItem::usage = "tragerVerboseItem[item] is the printed line of one trace item: \"label = value\" for a rule \"label\" -> value, the string itself for a string, the value in InputForm otherwise.";
tragerVerboseItem[it_] := MethodVerbose`TraceItem[it, tragerVerboseLevel[]];

tragerVerboseForm::usage = "tragerVerboseForm[v] is v in InputForm (a string as it is); below trace level 2 a form longer than 240 characters is cut to its first 200 and its leaf count.";
tragerVerboseForm[v_] := MethodVerbose`TraceForm[v, tragerVerboseLevel[]];

tragerVerboseDepthNow::usage = "tragerVerboseDepthNow[] is the nesting depth of the trace (0 outside any tragerVerboseNest or another method's traced run).";
tragerVerboseDepthNow[] := MethodVerbose`TraceDepth[];

tragerVerboseStage::usage = "tragerVerboseStage[] is the label of the last trace stage printed (\"\" before any): the stage a failure is reported after.";
tragerVerboseStage[] := MethodVerbose`TraceLastStage[];

tragerVerboseNest::usage = "tragerVerboseNest[label, body] evaluates body one descent level deeper in the trace (its lines indented once more) and, with the trace on, prints label with the value body returned (the answer or the failure). The outermost level starts the trace clock and prints the total CPU time. With the trace off it is body. HoldRest.";
SetAttributes[tragerVerboseNest, HoldRest];
tragerVerboseNest[label_, body_] := MethodVerbose`TraceNest["Trager", Trager`$VerboseLevel, label, body];

tragerVerboseValue::usage = "tragerVerboseValue[level, stage, expr] evaluates expr, prints its value and leaf count under the stage at that trace level and returns it; with the trace off it is expr. HoldRest.";
SetAttributes[tragerVerboseValue, HoldRest];
tragerVerboseValue[level_Integer, stage_, expr_] := If[!tragerVerboseQ[level], expr,
  With[{r = expr}, tragerVerbose[level, stage, "value" -> r, "leaves" -> LeafCount[r]]; r]];

tragerVerbosePass::usage = "tragerVerbosePass[F, {label, pass}] is pass[F], one presentation pass (a Fold step); with the trace on it prints whether the pass returned a new form (kept, with the leaf counts before and after; the form at level 2) or F itself (unchanged: no smaller form that verifies).";
tragerVerbosePass[F_, {label_String, pass_}] := If[!tragerVerboseQ[1], pass[F],
  With[{G = pass[F]},
    tragerVerbose[1, "presentation: " <> label,
      If[G === F, "unchanged (no smaller form that verifies, or nothing to do)",
        "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"],
      If[tragerVerboseQ[2] && G =!= F, "form" -> G, Sequence @@ {}]];
    G]];

tragerVerboseRootSums::usage = "tragerVerboseRootSums[f, G, x, expr] is expr, the shared RootSum presentation and continuity repair of G (RootSumPresent`PresentRootSums), under tragerOption[\"ContinuityRepair\"] and [\"EvenQuarticDenest\"]; G itself under tragerOption[\"RealForm\"] -> False; with the trace on it prints whether the result was kept and its leaf count, whether it is continuous on the real domain of f or which jumps are left unrepaired (RootSumPresent`RealJumps, under 5 CPU seconds), and at level 2 the jumps of the ArcTans on the real domain of f before and after (RootSumPresent`RealJumps, a numeric diagnostic). HoldRest.";
SetAttributes[tragerVerboseRootSums, HoldRest];
(* the switches of the shared package are read here, at its one Trager call:
   "RealForm" -> False leaves G as it is (no real form, no repair);
   "ContinuityRepair" and "EvenQuarticDenest" scope RootSumPresent's own
   settings, which are tragerOption-free *)
tragerVerboseRootSums[f_, G_, x_, expr_] := If[!TrueQ[tragerOption["RealForm"]], G,
  (* either the Trager switch or the package's own setting turns a step off *)
  Block[{RootSumPresent`Private`$ContinuityRepair = TrueQ[tragerOption["ContinuityRepair"]] && TrueQ[RootSumPresent`Private`$ContinuityRepair],
         RootSumPresent`Private`$ParamBiquadraticDenest = TrueQ[tragerOption["EvenQuarticDenest"]] && TrueQ[RootSumPresent`Private`$ParamBiquadraticDenest]},
    tragerVerboseRootSums0[f, G, x, expr]]];
tragerVerboseRootSums0::usage = "tragerVerboseRootSums0[f, G, x, expr] is tragerVerboseRootSums inside the scope of its switches. HoldRest.";
SetAttributes[tragerVerboseRootSums0, HoldRest];
tragerVerboseRootSums0[f_, G_, x_, expr_] := If[!tragerVerboseQ[1], expr,
  With[{H = expr},
    (* the jumps left are measured whenever the trace is on: "unchanged" used *)
    (* to read "no jump to repair" while RealJumps saw one (fix C04)         *)
    With[{jH = Quiet[Internal`CPUTimeConstrained[RootSumPresent`RealJumps[f, H, x], 5, $Failed]]},
      tragerVerbose[1, "PresentRootSums (explicit real RootSums, ArcTan continuity repair; RootSumPresent.m)",
        If[H === G, "unchanged (no smaller verified real form)",
          "kept: " <> ToString[LeafCount[G]] <> " -> " <> ToString[LeafCount[H]] <> " leaves"],
        Which[jH === {}, "continuous on the real domain of f (RealJumps)",
              ListQ[jH], "JUMPS LEFT UNREPAIRED: " <> ToString[Length[jH]] <> " on the real domain of f, at x = " <>
                ToString[InputForm[jH[[All, 1]]]] <> " (no continuous form found within the repair's budget)",
              True, "jumps not measured (symbolic parameters, or out of time)"],
        If[tragerVerboseQ[2], Sequence @@ {"real jumps before" -> Quiet[RootSumPresent`RealJumps[f, G, x]],
          "real jumps after" -> jH}, Sequence @@ {}]]];
    H]];

tragerVerboseFail::usage ="tragerVerboseFail[class, reason, info] prints a failure where it is thrown (throwNonElementary, throwDecline, ...): its class, the reason (for a NonElementary verdict, the certificate) and the trace stage it was thrown after; info at level 2.";
tragerVerboseFail[cls_String, reason_String, info_] := MethodVerbose`TraceFail["Trager", Trager`$VerboseLevel, cls, reason, info];

tragerVerboseCheck::usage = "tragerVerboseCheck[f, F, x, what] is antiderivativeQ[f, F, x]; with the trace on it prints the verdict of that check of what (a string naming the answer checked).";
tragerVerboseCheck[f_, F_, x_Symbol, what_String] := If[!tragerVerboseQ[1], antiderivativeQ[f, F, x],
  With[{v = antiderivativeQ[f, F, x]},
    tragerVerbose[1, "verification of " <> what, "PossibleZeroQ[D[F, x] - f]" -> v, "leaves of F" -> LeafCount[F]]; v]];

