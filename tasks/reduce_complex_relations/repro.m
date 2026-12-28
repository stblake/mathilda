(* Reduce reads a relation on a real-valued function of a complex variable
   (Im[x], Re[x], Abs[x]) as forcing x itself real. *)
Print[Reduce[Exp[x] == 1 && -10 < Im[x] < 10, x]];   (* x == 0; expected x == -2 I Pi || x == 0 || x == 2 I Pi *)
Print[Reduce[Exp[x] == 1 && Abs[x] < 10, x]];        (* x == 0; same expected *)
