(* Simplify merges order relations without assumptions but not with them. *)
Print[Simplify[1 < t && 2 < t]];          (* t > 2 *)
Print[Simplify[1 < t && 2 < t, t > 0]];   (* 1 < t && 2 < t; expected t > 2 *)
