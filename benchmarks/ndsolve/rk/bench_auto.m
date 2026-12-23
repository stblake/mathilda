(* Method -> Automatic over the problem set at goals 3 ... 13 (the README's
   "Automatic" table): ./Mathilda -file benchmarks/ndsolve/rk/bench_auto.m *)
methods = {"Automatic"}; tols = Range[3, 13];
Get[FileNameJoin[{DirectoryName[$InputFileName], "bench_mathilda.m"}]];
