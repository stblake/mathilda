(* ==========================================================================
   278-hypergeometric-vectorised -- the hypergeometric heads over machine
   buffers (issue #195), Mathilda and the Wolfram Language.  Twin:
   hypergeometric_vectorised.py (NumPy + scipy.special; mpmath where SciPy
   has no equivalent).

   Run by hand:  cd benchmarks/278-hypergeometric-vectorised &&
                 ../../Mathilda -file hypergeometric_vectorised.m

   Label  F.shape.surface.n:
     F        0F1, 1F1, U, 2F1
     shape    z   machine-real z on a uniform grid, parameters fixed
              zc  the same grid + 0.5 I (machine complex)
              p   one PARAMETER varying on a uniform grid, z fixed
     surface  packed  a packed List        nd  a visible NDArray
              (the Python half times the same NumPy call under both labels)
     n        1e4, 1e5, 1e6 points
   The grids are lo + (hi - lo) k/(n - 1), formed in machine arithmetic in
   both halves.  CHECK: Round[10^6 Mean[Re v + Im v] / Mean[Abs[v]]], a
   scale-free 6-digit summary of every value.  Timing: bench (min of 3) at
   1e4 and 1e5, benchOnce at 1e6.
   ========================================================================== *)

Get["../harness.m"];
require[{"Hypergeometric0F1", "Hypergeometric1F1", "HypergeometricU", "Hypergeometric2F1"}];

grid[lo_, hi_, n_] := lo + (hi - lo) N[Range[0, n - 1]]/(n - 1);
chk[v_] := Round[10^6 Mean[Re[v] + Im[v]]/Mean[Abs[v]]];

(* {label, head call as a function of the varying buffer, lo, hi, complex shift} *)
cases = {
  {"0F1.z",  Hypergeometric0F1[1.5, #] &,           -50., 50., 0},
  {"0F1.zc", Hypergeometric0F1[1.5, #] &,           -50., 50., 0.5},
  {"0F1.p",  Hypergeometric0F1[#, -7.3] &,          0.5, 20., 0},
  {"1F1.z",  Hypergeometric1F1[0.7, 1.5, #] &,      -30., 30., 0},
  {"1F1.zc", Hypergeometric1F1[0.7, 1.5, #] &,      -30., 30., 0.5},
  {"1F1.p",  Hypergeometric1F1[#, 1.5, 3.2] &,      -5., 5., 0},
  {"U.z",    HypergeometricU[0.7, 1.3, #] &,        0.01, 50., 0},
  {"U.zc",   HypergeometricU[0.7, 1.3, #] &,        0.01, 50., 0.5},
  {"U.p",    HypergeometricU[#, 1.3, 2.4] &,        0.1, 5., 0},
  {"2F1.z",  Hypergeometric2F1[0.7, 1.3, 2.5, #] &, -5., 0.95, 0},
  {"2F1.zc", Hypergeometric2F1[0.7, 1.3, 2.5, #] &, -5., 0.95, 0.5},
  {"2F1.p",  Hypergeometric2F1[#, 1.3, 2.5, 0.6] &, -3., 3., 0}};

Do[
  Module[{lab = c[[1]], f = c[[2]], g, nd, r, tag},
    g = grid[c[[3]], c[[4]], n];
    If[c[[5]] =!= 0, g = g + c[[5]] I];
    nd = NDArray[g];
    tag = Switch[n, 10^4, "1e4", 10^5, "1e5", 10^6, "1e6"];
    If[n < 10^6,
      bench[lab <> ".packed." <> tag, r = f[g]];
      bench[lab <> ".nd." <> tag, f[nd]],
      benchOnce[lab <> ".packed." <> tag, r = f[g]];
      benchOnce[lab <> ".nd." <> tag, f[nd]]];
    check[lab <> ".packed." <> tag, chk[r]];
    check[lab <> ".nd." <> tag, chk[r]]],
  {n, {10^4, 10^5, 10^6}}, {c, cases}];
