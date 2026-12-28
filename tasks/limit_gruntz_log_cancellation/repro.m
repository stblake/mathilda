(* The Gruntz layer reads a cancelling logarithmic difference as -Infinity. *)
Print[Limit[2 ArcTanh[1 - 2 z] - Log[1 - z], z -> 1, Direction -> "FromAbove", Method -> "Gruntz"]];  (* -Infinity; expected 0 *)
Print[Limit[2 ArcTanh[1 - 2 z] - Log[1 - z], z -> 1, Direction -> "FromAbove"]];                      (* 0 (series layer) *)
