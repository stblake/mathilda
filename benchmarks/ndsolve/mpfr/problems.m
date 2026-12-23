(* High-precision NDSolve problem set (benchmarks/ndsolve/mpfr).  Each
   problem: {name, equations, unknowns (as applied functions u[t]), T}.  The
   reference values at T are in truth.m (mpmath odefun at 120+ digits, or
   the cross-checked high-precision runs described in README.md). *)
mu = 12277471/1000000000; mup = 1 - mu;
TA = 170652165601579625588917206249/10^28;
problems = {
 {"arenstorf",
  {y1''[t] == y1[t] + 2 y2'[t] - mup (y1[t] + mu)/((y1[t] + mu)^2 + y2[t]^2)^(3/2) - mu (y1[t] - mup)/((y1[t] - mup)^2 + y2[t]^2)^(3/2),
   y2''[t] == y2[t] - 2 y1'[t] - mup y2[t]/((y1[t] + mu)^2 + y2[t]^2)^(3/2) - mu y2[t]/((y1[t] - mup)^2 + y2[t]^2)^(3/2),
   y1[0] == 994/1000, y1'[0] == 0, y2[0] == 0, y2'[0] == -200158510637908252240537862224/10^29},
  {y1[t], y2[t], y1'[t], y2'[t]}, TA},
 {"twobody",
  {q1''[t] == -q1[t]/(q1[t]^2 + q2[t]^2)^(3/2), q2''[t] == -q2[t]/(q1[t]^2 + q2[t]^2)^(3/2),
   q1[0] == 1/10, q1'[0] == 0, q2[0] == 0, q2'[0] == Sqrt[19]},
  {q1[t], q2[t], q1'[t], q2'[t]}, 2 Pi},
 {"lorenz",
  {x'[t] == 10 (y[t] - x[t]), y'[t] == x[t] (28 - z[t]) - y[t], z'[t] == x[t] y[t] - 8/3 z[t],
   x[0] == 1, y[0] == 1, z[0] == 1},
  {x[t], y[t], z[t]}, 20},
 {"lotka",
  {x'[t] == x[t] - x[t] y[t], y'[t] == x[t] y[t] - y[t], x[0] == 2, y[0] == 1},
  {x[t], y[t]}, 10},
 {"vdp10",
  {u'[t] == v[t], v'[t] == 10 (1 - u[t]^2) v[t] - u[t], u[0] == 2, v[0] == 0},
  {u[t], v[t]}, 2},
 {"vdp100",
  {u'[t] == v[t], v'[t] == 100 (1 - u[t]^2) v[t] - u[t], u[0] == 2, v[0] == 0},
  {u[t], v[t]}, 2},
 {"robertson",
  {a'[t] == -4/100 a[t] + 10^4 b[t] c[t], b'[t] == 4/100 a[t] - 10^4 b[t] c[t] - 3 10^7 b[t]^2,
   c'[t] == 3 10^7 b[t]^2, a[0] == 1, b[0] == 0, c[0] == 0},
  {a[t], b[t], c[t]}, 1000}
};
