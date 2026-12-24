(* SignalLTI.m -- the linear time-invariant system models of the signal
   subsystem: TransferFunctionModel, StateSpaceModel and their algebra.

   Loaded lazily by src/signal/lti.c on the first call of one of the model
   heads; the C builtins then call the SignalLTI`* programs below, each of
   which returns $Failed for an input outside its coverage (the builtin then
   stays unevaluated).

   MODEL FORMS:
     TransferFunctionModel[{num, den}, v, opts]
         num a matrix of polynomials in v, den a common denominator
         polynomial (or a matrix of them); this is the normal form a rational
         expression or a matrix of rational expressions is put in.
     TransferFunctionModel[{{{zeros}}, {{poles}}, {{gain}}}, v, "ZeroPoleGain", opts]
         the zero-pole-gain form, kept as given.
     StateSpaceModel[{a, b, c, d}, opts]
     opts: SamplingPeriod -> tau marks a discrete-time model (absent or None:
         continuous time).
   Applying a model, tf[x], gives the matrix of its transfer functions at x.

   NUMERICS: the C kernels (FrequencyResponse, GroupDelay, RecurrenceFilter on a
   model, OutputResponse) ask SignalLTI`Coefficients for a SISO model's
   numerator and denominator coefficients (descending powers, machine
   numbers) and do the arithmetic themselves. *)

Begin["SignalLTI`Private`"];

(* ---- recognising forms ---------------------------------------------------- *)

SignalLTI`SamplingPeriodOf[opts___] :=
  Module[{r = Cases[{opts}, (SamplingPeriod -> t_) :> t]},
    If[r === {} || r[[1]] === None, None, r[[1]]]];

isPolyIn[p_, v_] := PolynomialQ[p, v];

(* {num matrix, den} with den a scalar or a matrix *)
isNormalPair[{n_?MatrixQ, d_}, v_] :=
  AllTrue[Flatten[n], isPolyIn[#, v] &] &&
  (isPolyIn[d, v] || (MatrixQ[d] && AllTrue[Flatten[d], isPolyIn[#, v] &]));
isNormalPair[___] := False;


(* ---- normal form ------------------------------------------------------------ *)

(* A matrix of rational functions -> {num matrix, common denominator}. *)
toPair[m_?MatrixQ, v_] :=
  Module[{t = Map[Together, m, {2}], dens, den},
    dens = Map[Denominator, t, {2}];
    den = If[Length[Union[Flatten[dens]]] == 1, dens[[1, 1]], PolynomialLCM @@ Flatten[dens]];
    {Map[Expand[Cancel[# den]] &, t, {2}], den}];

(* {"Residues", r, p, k} (scipy invres / invresz): consecutive equal poles
   (within 1e-3) take increasing powers; a discrete model expands in powers of
   1/(1 - p z^-1) with k in powers of z^-1 *)
SignalLTI`TFNormal[{"Residues", r_List, p_List, k_List}, v_Symbol, opts___] /; Length[r] == Length[p] :=
  Module[{tau = SignalLTI`SamplingPeriodOf[opts], m = 0, terms},
    terms = Table[
      m = If[i > 1 && Abs[p[[i]] - p[[i - 1]]] <= 10^-3, m + 1, 1];
      If[tau === None, r[[i]]/(v - p[[i]])^m, r[[i]]/(1 - p[[i]]/v)^m], {i, Length[p]}];
    TransferFunctionModel[toPair[{{Together[Total[terms] +
        If[tau === None, If[k === {}, 0, k . v^Range[Length[k] - 1, 0, -1]],
                         If[k === {}, 0, k . v^-Range[0, Length[k] - 1]]]]}}, v], v, opts]];

SignalLTI`TFNormal[r_, v_Symbol, opts___] /; !ListQ[r] && !MatchQ[r, _StateSpaceModel] :=
  TransferFunctionModel[toPair[{{r}}, v], v, opts];
SignalLTI`TFNormal[m_?MatrixQ, v_Symbol, opts___] /; !isNormalPair[m, v] :=
  TransferFunctionModel[toPair[m, v], v, opts];
SignalLTI`TFNormal[ss_StateSpaceModel] := SignalLTI`TFFromSS[ss];
SignalLTI`TFNormal[___] := $Failed;

(* The transfer functions as a matrix of rational functions of the model's
   own variable. *)
SignalLTI`RationalForm[TransferFunctionModel[{n_, d_}, v_, ___]] /; isNormalPair[{n, d}, v] := n/d;
(* the zero and pole entries are lists (a matrix of root lists), the gains a
   matrix of the same shape; anything else is not this form *)
zpkShapeQ[z_, p_, k_] :=
  MatrixQ[k] && ArrayDepth[z] >= 2 && ArrayDepth[p] >= 2 &&
  Dimensions[z][[1 ;; 2]] === Dimensions[k] && Dimensions[p][[1 ;; 2]] === Dimensions[k] &&
  AllTrue[Flatten[z, 1], ListQ] && AllTrue[Flatten[p, 1], ListQ];
SignalLTI`RationalForm[TransferFunctionModel[{z_, p_, k_}, v_, "ZeroPoleGain", ___]] /; zpkShapeQ[z, p, k] :=
  MapThread[#3 (Times @@ (v - #1))/(Times @@ (v - #2)) &, {z, p, k}, 2];
SignalLTI`RationalForm[___] := $Failed;

SignalLTI`VariableOf[TransferFunctionModel[_, v_, ___]] := v;
SignalLTI`OptionsOf[TransferFunctionModel[_, _, rest___]] := Cases[{rest}, _Rule];
SignalLTI`OptionsOf[StateSpaceModel[_, rest___]] := Cases[{rest}, _Rule];

(* tf[x] *)
SignalLTI`ApplyModel[tf_TransferFunctionModel, x_] :=
  Module[{r = SignalLTI`RationalForm[tf]},
    If[r === $Failed, $Failed, Map[Together, r /. SignalLTI`VariableOf[tf] -> x, {2}]]];
SignalLTI`ApplyModel[ss_StateSpaceModel, x_] := SignalLTI`ApplyModel[SignalLTI`TFFromSS[ss], x];
SignalLTI`ApplyModel[___] := $Failed;

(* ---- poles, zeros, gain -------------------------------------------------------- *)

rootsOf[p_, v_] := Module[{q = Expand[p]},
  If[FreeQ[q, v] || Exponent[q, v] < 1, {}, v /. Solve[q == 0, v]]];

SignalLTI`Poles[tf_TransferFunctionModel] :=
  Module[{r = SignalLTI`RationalForm[tf], v = SignalLTI`VariableOf[tf]},
    If[r === $Failed, $Failed, Map[rootsOf[Denominator[Together[#]], v] &, r, {2}]]];
SignalLTI`Zeros[tf_TransferFunctionModel] :=
  Module[{r = SignalLTI`RationalForm[tf], v = SignalLTI`VariableOf[tf]},
    If[r === $Failed, $Failed, Map[rootsOf[Numerator[Together[#]], v] &, r, {2}]]];
SignalLTI`Poles[ss_StateSpaceModel] := SignalLTI`Poles[SignalLTI`TFFromSS[ss]];
SignalLTI`Zeros[ss_StateSpaceModel] := SignalLTI`Zeros[SignalLTI`TFFromSS[ss]];

(* {zeros, poles, gain} of a SISO model; the gain is the ratio of the leading
   coefficients. *)
SignalLTI`ZeroPoleGain[tf_TransferFunctionModel] :=
  Module[{r = SignalLTI`RationalForm[tf], v = SignalLTI`VariableOf[tf], n, d},
    If[r === $Failed || Dimensions[r] =!= {1, 1}, Return[$Failed]];
    {n, d} = {Numerator[#], Denominator[#]} &[Together[r[[1, 1]]]];
    {rootsOf[n, v], rootsOf[d, v],
     Coefficient[Expand[n], v, Exponent[Expand[n], v]]/Coefficient[Expand[d], v, Exponent[Expand[d], v]]}];
SignalLTI`ZeroPoleGain[ss_StateSpaceModel] := SignalLTI`ZeroPoleGain[SignalLTI`TFFromSS[ss]];

(* ---- state space ------------------------------------------------------------------ *)

SignalLTI`SSNormal[{a_?MatrixQ, b_?MatrixQ, c_?MatrixQ}, opts___] :=
  StateSpaceModel[{a, b, c, ConstantArray[0, {Length[c], Length[First[b]]}]}, opts];
SignalLTI`SSNormal[tf_TransferFunctionModel, opts___] := SignalLTI`SSFromTF[tf, opts];
SignalLTI`SSNormal[___] := $Failed;

(* The controllable canonical realisation of a SISO transfer function:
   (s + 2)/(s^2 + 3 s + 1) -> {{{0, 1}, {-1, -3}}, {{0}, {1}}, {{2, 1}}, {{0}}}). *)
SignalLTI`SSFromTF[tf_TransferFunctionModel, opts___] :=
  Module[{r = SignalLTI`RationalForm[tf], v = SignalLTI`VariableOf[tf], n, d, nc, dc, k, dd, a, b, c},
    If[r === $Failed || Dimensions[r] =!= {1, 1}, Return[$Failed]];
    {n, d} = {Numerator[#], Denominator[#]} &[Together[r[[1, 1]]]];
    dc = CoefficientList[Expand[d], v]; nc = CoefficientList[Expand[n], v];
    k = Length[dc] - 1;
    If[Length[nc] > Length[dc], Return[$Failed]];       (* improper *)
    dc = dc/Last[dc]; nc = nc/Last[CoefficientList[Expand[d], v]];
    nc = PadRight[nc, k + 1];
    dd = nc[[k + 1]];                                     (* the direct feedthrough *)
    nc = Take[nc - dd dc, k];
    If[k == 0, Return[StateSpaceModel[{{{}}, {{}}, {{}}, {{dd}}},
                        Sequence @@ Join[SignalLTI`OptionsOf[tf], {opts}]]]];
    a = Append[Table[UnitVector[k, i + 1], {i, 1, k - 1}], -Take[dc, k]];
    b = Append[ConstantArray[{0}, k - 1], {1}];
    c = {nc};
    StateSpaceModel[{a, b, c, {{dd}}}, Sequence @@ Join[SignalLTI`OptionsOf[tf], {opts}]]];

(* C (v I - A)^-1 B + D, in a formal variable. *)
SignalLTI`TFFromSS[StateSpaceModel[{a_, b_, c_, d_}, opts___]] :=
  Module[{v = If[SignalLTI`SamplingPeriodOf[opts] === None, System`\[FormalS], System`\[FormalZ]], m},
    m = If[a === {{}} || a === {}, d,
           Map[Together, c . Inverse[v IdentityMatrix[Length[a]] - a] . b + d, {2}]];
    TransferFunctionModel[toPair[m, v], v, opts]];

(* ---- discretisation -------------------------------------------------------------- *)

(* A method spec: "Name" or {"Name", "CriticalFrequency" -> w}. *)
methodName[m_String] := m;
methodName[{m_String, ___}] := m;
methodName[Automatic] := "BilinearTransform";
methodName[_] := $Failed;
critFreq[{_, ___, "CriticalFrequency" -> w_, ___}] := w;
critFreq[_] := None;

SignalLTI`ToDiscrete[tf_TransferFunctionModel, tau_, z_, method_] :=
  Module[{r = SignalLTI`RationalForm[tf], s = SignalLTI`VariableOf[tf], m = methodName[method], w, sub, opts},
    If[r === $Failed || SignalLTI`SamplingPeriodOf @@ SignalLTI`OptionsOf[tf] =!= None, Return[$Failed]];
    opts = Append[DeleteCases[SignalLTI`OptionsOf[tf], SamplingPeriod -> _], SamplingPeriod -> tau];
    Switch[m,
      "BilinearTransform",
        w = critFreq[method];
        sub = If[w === None, (2/tau) (z - 1)/(z + 1), (w/Tan[w tau/2]) (z - 1)/(z + 1)];
        TransferFunctionModel[toPair[Map[Together, r /. s -> sub, {2}], z], z, Sequence @@ opts],
      "ForwardRectangularRule",
        TransferFunctionModel[toPair[Map[Together, r /. s -> (z - 1)/tau, {2}], z], z, Sequence @@ opts],
      "BackwardRectangularRule",
        TransferFunctionModel[toPair[Map[Together, r /. s -> (z - 1)/(tau z), {2}], z], z, Sequence @@ opts],
      "ZeroOrderHold" | "FirstOrderHold" | "ImpulseInvariant",
        SignalLTI`TFFromSS[SignalLTI`ToDiscreteSS[SignalLTI`SSFromTF[tf], tau, m]] /.
          System`\[FormalZ] -> z,
      "ZeroPoleMapping",
        zpm[tf, tau, z, opts],
      _, $Failed]];
SignalLTI`ToDiscrete[ss_StateSpaceModel, tau_, z_, method_] :=
  Module[{m = methodName[method]},
    If[MemberQ[{"ZeroOrderHold", "FirstOrderHold", "ImpulseInvariant"}, m],
       SignalLTI`ToDiscreteSS[ss, tau, m],
       Module[{r = SignalLTI`ToDiscrete[SignalLTI`TFFromSS[ss], tau, z, method]},
         If[r === $Failed, $Failed, SignalLTI`SSFromTF[r]]]]];

(* exact discretisations of a state-space model by block matrix exponentials *)
SignalLTI`ToDiscreteSS[StateSpaceModel[{a_, b_, c_, d_}, opts___], tau_, m_] :=
  Module[{n = Length[a], mI = Length[First[b]], e, ad, bd, cd = c, dd = d, newopts},
    newopts = Append[DeleteCases[{opts}, SamplingPeriod -> _], SamplingPeriod -> tau];
    Switch[m,
      "ZeroOrderHold",
        e = MatrixExp[ArrayFlatten[{{a, b}, {ConstantArray[0, {mI, n}], ConstantArray[0, {mI, mI}]}}] tau];
        ad = e[[1 ;; n, 1 ;; n]]; bd = e[[1 ;; n, n + 1 ;; n + mI]],
      "FirstOrderHold",
        Module[{g1, g2},
          e = MatrixExp[ArrayFlatten[{{a, b, ConstantArray[0, {n, mI}]},
                                      {ConstantArray[0, {mI, n}], ConstantArray[0, {mI, mI}], IdentityMatrix[mI]/tau},
                                      {ConstantArray[0, {mI, n}], ConstantArray[0, {mI, mI}], ConstantArray[0, {mI, mI}]}}] tau];
          ad = e[[1 ;; n, 1 ;; n]]; g1 = e[[1 ;; n, n + 1 ;; n + mI]]; g2 = e[[1 ;; n, n + mI + 1 ;; n + 2 mI]];
          bd = g1 + ad . g2 - g2;
          dd = d + c . g2],
      "ImpulseInvariant",
        (* scipy cont2discrete(method='impulse'): ad = e^(a tau), bd = ad b tau,
           cd = c, dd = c b tau (MATLAB impinvar's scaling by tau) *)
        ad = MatrixExp[a tau]; bd = ad . b tau; dd = c . b tau,
      _, Return[$Failed]];
    StateSpaceModel[{ad, bd, cd, dd}, Sequence @@ newopts]];

(* zero-pole mapping: z = Exp[s tau] for every zero and pole; zeros at
   infinity map to z = -1; the gain matched at s = 0 (z = 1). *)
zpm[tf_, tau_, z_, opts_] :=
  Module[{zpk = SignalLTI`ZeroPoleGain[tf], s = SignalLTI`VariableOf[tf], zz, pp, k, h, hd},
    If[zpk === $Failed, Return[$Failed]];
    zz = Exp[zpk[[1]] tau]; pp = Exp[zpk[[2]] tau];
    zz = Join[zz, ConstantArray[-1, Max[0, Length[pp] - Length[zz] - 1]]];
    h = SignalLTI`RationalForm[tf][[1, 1]] /. s -> 0;
    hd = (Times @@ (1 - zz))/(Times @@ (1 - pp));
    k = h/hd;
    TransferFunctionModel[toPair[{{Together[k (Times @@ (z - zz))/(Times @@ (z - pp))]}}, z], z,
      Sequence @@ opts]];

SignalLTI`ToContinuous[tf_TransferFunctionModel, s_, method_] :=
  Module[{r = SignalLTI`RationalForm[tf], z = SignalLTI`VariableOf[tf], tau, m = methodName[method], sub, opts},
    tau = SignalLTI`SamplingPeriodOf @@ SignalLTI`OptionsOf[tf];
    If[r === $Failed || tau === None, Return[$Failed]];
    opts = DeleteCases[SignalLTI`OptionsOf[tf], SamplingPeriod -> _];
    sub = Switch[m,
      "BilinearTransform", (1 + s tau/2)/(1 - s tau/2),
      "ForwardRectangularRule", 1 + s tau,
      "BackwardRectangularRule", 1/(1 - s tau),
      _, Return[$Failed]];
    TransferFunctionModel[toPair[Map[Together, r /. z -> sub, {2}], s], s, Sequence @@ opts]];
SignalLTI`ToContinuous[ss_StateSpaceModel, s_, method_] :=
  Module[{r = SignalLTI`ToContinuous[SignalLTI`TFFromSS[ss], s, method]},
    If[r === $Failed, $Failed, SignalLTI`SSFromTF[r]]];

(* ---- numerics for the C kernels -------------------------------------------------- *)

(* {numerator coefficients, denominator coefficients} of a SISO model,
   descending powers, machine numbers; $Failed when not numeric. *)
SignalLTI`Coefficients[sys_] :=
  Module[{tf = If[MatchQ[sys, _StateSpaceModel], SignalLTI`TFFromSS[sys], sys], r, v, n, d, nc, dc},
    r = SignalLTI`RationalForm[tf];
    If[r === $Failed || Dimensions[r] =!= {1, 1}, Return[$Failed]];
    v = SignalLTI`VariableOf[tf];
    {n, d} = {Numerator[#], Denominator[#]} &[Together[r[[1, 1]]]];
    nc = N[Reverse[CoefficientList[Expand[n], v]]];
    dc = N[Reverse[CoefficientList[Expand[d], v]]];
    If[VectorQ[nc, NumericQ] && VectorQ[dc, NumericQ], {nc, dc}, $Failed]];

SignalLTI`IsDiscrete[sys_] := SignalLTI`SamplingPeriodOf @@ SignalLTI`OptionsOf[sys];

(* {zeros, poles, gain} as machine numbers, for SecondOrderSections. *)
SignalLTI`NumericZPK[sys_] :=
  Module[{tf = If[MatchQ[sys, _StateSpaceModel], SignalLTI`TFFromSS[sys], sys], z},
    z = SignalLTI`ZeroPoleGain[tf];
    If[z === $Failed, $Failed, N[z]]];

End[];
