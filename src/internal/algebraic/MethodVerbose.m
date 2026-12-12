(* ::Package:: *)

(* ========================================================================== *)
(* MethodVerbose.m -- the stage trace shared by the integration methods.      *)
(*                                                                            *)
(* Each traced method has its own level symbol (Trager`$VerboseLevel,         *)
(* Bertrand`$VerboseLevel, GeneralisedGoursat`$VerboseLevel,                  *)
(* GeneralisedGunther`$VerboseLevel, ParallelMixed`$VerboseLevel) and a few   *)
(* thin wrappers in its own package that pass that symbol's value and the     *)
(* method's name to the functions below.  The semantics are those of the     *)
(* first traced method, Trager (v0.7079):                                     *)
(*                                                                            *)
(*   False or 0 (the default)  off: nothing is printed and, because every     *)
(*                             wrapper holds its arguments, nothing computed; *)
(*   True or 1                 each stage with its key results and the CPU    *)
(*                             seconds since the previous trace line; a value *)
(*                             longer than 240 characters is cut to its first *)
(*                             200 and its leaf count;                        *)
(*   2                         also the intermediate objects, every value in  *)
(*                             full.                                          *)
(*                                                                            *)
(* Lines are indented by the nesting depth (Nest: a method's own recursion,   *)
(* or another method's machinery called from inside it); the outermost Nest   *)
(* starts the clock and ends with the total CPU time.  Print is the channel   *)
(* (an opt-in trace, not a message: Quiet does not silence it).               *)
(*                                                                            *)
(* Nesting.  While a traced method runs, its level is the INHERITED level     *)
(* ($TraceActive) of every method it calls: TraceOnQ is True for a method whose own     *)
(* symbol is off when an enclosing traced run is on, so Bertrand calling into *)
(* Trager's machinery, or GeneralisedGunther into Trager's presentation       *)
(* pipeline, shows those sub-stages indented under its own, without the       *)
(* inner method's flag and without printing anything twice.  Outside every    *)
(* traced run $TraceActive is 0 and only the method's own symbol counts.           *)
(*                                                                            *)
(* The off path of a trace site is TraceOnQ[v, level]: two comparisons of values   *)
(* (v =!= False, $TraceActive =!= 0).  No function here changes a value the        *)
(* algorithm computes, so the answer is the same at every level.              *)
(* ========================================================================== *)

BeginPackage["MethodVerbose`", {"Mathilda`"}];

TraceLevelValue::usage = "MethodVerbose`TraceLevelValue[v] is the trace level a method's $VerboseLevel value v stands for: 1 for True, n for an integer n >= 1, 0 for False, 0 or anything else.";
TraceLevel::usage = "MethodVerbose`TraceLevel[v] is the effective trace level of a method whose $VerboseLevel has the value v: the larger of TraceLevelValue[v] and the level $TraceActive inherited from an enclosing traced run.";
TraceOnQ::usage = "MethodVerbose`TraceOnQ[v, level] is True when the effective trace level of a method whose $VerboseLevel has the value v reaches level (TraceLevel[v] >= level). While every trace is off its first two tests, v =!= False and $TraceActive =!= 0, are its whole cost.";
TraceEmit::usage = "MethodVerbose`TraceEmit[name, lvl, stage, items] prints one trace stage of the method name at the effective level lvl: \"name: stage   [t s]\" (t the CPU seconds since the previous trace line), indented by the nesting depth (one level more when name is not the innermost traced run: another method's machinery called from it), then one line per item -- \"label\" -> value (Form) or a string. Records stage as the last stage reached (TraceLastStage[]). Returns Null.";
TraceForm::usage = "MethodVerbose`TraceForm[v, lvl] is v in InputForm (a string as it is), private symbols without their context; below level 2 a form longer than 240 characters is cut to its first 200 characters and its leaf count.";
TraceItem::usage = "MethodVerbose`TraceItem[item, lvl] is the printed line of one trace item: \"label = value\" for a rule \"label\" -> value, the string itself for a string, TraceForm[item, lvl] otherwise.";
TraceSeconds::usage = "MethodVerbose`TraceSeconds[t] is the CPU time t (seconds) as a string with three decimals.";
TraceDepth::usage = "MethodVerbose`TraceDepth[] is the nesting depth of the trace (0 outside every Nest).";
TraceLastStage::usage = "MethodVerbose`TraceLastStage[] is the label of the last trace stage printed (\"\" before any): the stage a failure is reported after.";
TraceMethod::usage = "MethodVerbose`TraceMethod[default] is the name of the innermost traced run (Nest), default outside every one: the name a failure thrown by shared machinery is reported under.";
TraceNest::usage = "MethodVerbose`TraceNest[name, v, label, body] evaluates body one nesting level deeper in the trace of the method name (v the value of its $VerboseLevel): its lines indented once more, the effective level inherited by every method body calls ($TraceActive). With the trace on it then prints \"name: label returns\" with the value body returned; the outermost Nest starts the trace clock and also prints the total CPU time. With the trace off it is body. HoldAll after v.";
TraceValue::usage = "MethodVerbose`TraceValue[name, v, level, stage, expr] evaluates expr and, when TraceOnQ[v, level], prints its value and leaf count under the stage; it returns the value. HoldAll after level.";
TracePass::usage = "MethodVerbose`TracePass[name, v, F, {label, pass}] is pass[F], one presentation pass (a Fold step); with the trace on it prints whether the pass returned a new form (kept, with the leaf counts before and after; the form at level 2) or F itself.";
TraceFail::usage = "MethodVerbose`TraceFail[name, v, cls, reason, info] prints a failure where it is thrown or returned when the trace is on: its class cls, the reason (a non-elementarity certificate, a decline's cause) and the stage it came after; info at level 2 (unless it is <||> or None). Reported under the innermost traced run's name (TraceMethod[name]).";
$TraceActive::usage = "MethodVerbose`$TraceActive is the trace level inherited from the innermost enclosing traced run (0 outside every one); Nest Blocks it.";

Begin["`Private`"];

If[!ValueQ[MethodVerbose`$TraceActive], MethodVerbose`$TraceActive = 0];

TraceLevelValue[v_] := Which[v === True, 1, IntegerQ[v] && v > 0, v, True, 0];

TraceLevel[v_] := Max[TraceLevelValue[v], If[IntegerQ[$TraceActive], $TraceActive, 0]];

TraceOnQ[v_, level_Integer] := (v =!= False || $TraceActive =!= 0) && TraceLevel[v] >= level;

TraceSeconds[t_] := With[{ms = Round[1000 Max[0, t]]},
  ToString[Quotient[ms, 1000]] <> "." <> StringTake["00" <> ToString[Mod[ms, 1000]], -3]];

TraceForm[v_String, _] := v;
(* a package's private symbols print without their context (the Module locals
   and scratch symbols of a stage, x$67 rather than Pkg`Private`x$67): the
   trace is read, not re-entered *)
TraceForm[v_, lvl_] := Module[{s = StringReplace[ToString[v, InputForm],
    RegularExpression["(?:[A-Za-z][A-Za-z0-9]*`)+Private`"] -> ""]},
  If[lvl < 2 && StringLength[s] > 240,
    StringTake[s, 200] <> " ... <<" <> ToString[LeafCount[v]] <> " leaves>>", s]];

TraceItem[lbl_String -> v_, lvl_] := lbl <> " = " <> TraceForm[v, lvl];
TraceItem[s_String, _] := s;
TraceItem[v_, lvl_] := TraceForm[v, lvl];

TraceDepth[] := If[IntegerQ[mvDepth], mvDepth, 0];

TraceLastStage[] := If[StringQ[mvLastStage], mvLastStage, ""];

TraceMethod[default_] := If[StringQ[mvMethod], mvMethod, default];

TraceEmit[name_String, lvl_, stage_, items_List] := Module[{t = TimeUsed[], dt, ind = StringRepeat["  ", TraceDepth[] + If[StringQ[mvMethod] && mvMethod =!= name, 1, 0]]},
  dt = If[NumberQ[mvClock], t - mvClock, 0.];
  mvClock = t;
  mvLastStage = ToString[stage];
  Print[ind <> name <> ": " <> ToString[stage] <> "   [" <> TraceSeconds[dt] <> " s]"];
  Do[Print[ind <> "    " <> TraceItem[it, lvl]], {it, items}];
  Null];

SetAttributes[TraceNest, HoldRest];
(* The traced definition carries the condition and the plain one is body
   itself: an evaluation degraded by a $RecursionLimit overflow (each call
   rewritten once, conditions possibly left unevaluated) then falls through to
   body, never to an unevaluated If around it. *)
TraceNest[name_String, v_, label_, body_] /; TrueQ[TraceOnQ[v, 1]] :=
  Module[{d = TraceDepth[], t0 = TimeUsed[], lvl = TraceLevel[v], r},
    If[d === 0, mvClock = t0; mvLastStage = ""];
    r = Block[{mvDepth = d + 1, $TraceActive = lvl, mvMethod = name}, body];
    Block[{mvDepth = d + 1, mvMethod = name},
      TraceEmit[name, lvl, ToString[label] <> " returns",
        {"value" -> r, If[d === 0, "total CPU seconds = " <> TraceSeconds[TimeUsed[] - t0], Sequence @@ {}]}]];
    r];
TraceNest[name_String, v_, label_, body_] := body;

SetAttributes[TraceValue, HoldAll];
TraceValue[name_, v_, level_, stage_, expr_] := With[{vv = v},
  If[!TraceOnQ[vv, level], expr,
    With[{r = expr}, TraceEmit[name, TraceLevel[vv], stage, {"value" -> r, "leaves" -> LeafCount[r]}]; r]]];

TracePass[name_String, v_, F_, {label_String, pass_}] := If[!TraceOnQ[v, 1], pass[F],
  With[{G = pass[F], lvl = TraceLevel[v]},
    TraceEmit[name, lvl, "presentation: " <> label,
      {If[G === F, "unchanged (no smaller form that verifies, or nothing to do)",
         "kept: " <> ToString[LeafCount[F]] <> " -> " <> ToString[LeafCount[G]] <> " leaves"],
       If[lvl >= 2 && G =!= F, "form" -> G, Sequence @@ {}]}];
    G]];

TraceFail[name_String, v_, cls_String, reason_, info_] := If[TraceOnQ[v, 1],
  With[{lvl = TraceLevel[v]},
    TraceEmit[TraceMethod[name], lvl, cls <> " thrown",
      {"reason" -> reason, "after stage" -> TraceLastStage[],
       If[lvl >= 2 && info =!= <||> && info =!= None, "info" -> info, Sequence @@ {}]}]]];

End[];
EndPackage[];
