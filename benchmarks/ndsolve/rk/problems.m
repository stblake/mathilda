(* The non-stiff problem set of the explicit-method benchmark (see problems.py):
   prob[name] = {eqns, unknowns, {t, t0, t1}}; the truth values are read from
   truth.m (written by mktruth.py). *)
mu = 0.012277471; mup = 1 - mu;
D1[x_, y_] := ((x + mu)^2 + y^2)^(3/2); D2[x_, y_] := ((x - mup)^2 + y^2)^(3/2);
prob["arenstorf"] = {{x1'[t] == v1[t], x2'[t] == v2[t],
   v1'[t] == x1[t] + 2 v2[t] - mup (x1[t] + mu)/D1[x1[t], x2[t]] - mu (x1[t] - mup)/D2[x1[t], x2[t]],
   v2'[t] == x2[t] - 2 v1[t] - mup x2[t]/D1[x1[t], x2[t]] - mu x2[t]/D2[x1[t], x2[t]],
   x1[0] == 0.994, x2[0] == 0, v1[0] == 0, v2[0] == -2.00158510637908252240537862224},
  {x1, x2, v1, v2}, {t, 0, 17.0652165601579625588917206249}};
prob["twobody"] = {{q1'[t] == p1[t], q2'[t] == p2[t],
   p1'[t] == -q1[t]/(q1[t]^2 + q2[t]^2)^(3/2), p2'[t] == -q2[t]/(q1[t]^2 + q2[t]^2)^(3/2),
   q1[0] == 1/10, q2[0] == 0, p1[0] == 0, p2[0] == Sqrt[19]}, {q1, q2, p1, p2}, {t, 0, 6 Pi}};
prob["scalar"] = {{y'[t] == y[t] Cos[t], y[0] == 1}, {y}, {t, 0, 20}};
prob["lotka"] = {{x'[t] == 3/2 x[t] - x[t] y[t], y'[t] == -3 y[t] + x[t] y[t], x[0] == 10, y[0] == 5}, {x, y}, {t, 0, 15}};
prob["bruss"] = {{u'[t] == 1 + u[t]^2 v[t] - 4 u[t], v'[t] == 3 u[t] - u[t]^2 v[t], u[0] == 3/2, v[0] == 3}, {u, v}, {t, 0, 20}};
prob["lorenz"] = {{x'[t] == 10 (y[t] - x[t]), y'[t] == x[t] (28 - z[t]) - y[t], z'[t] == x[t] y[t] - 8/3 z[t],
   x[0] == 1, y[0] == 1, z[0] == 1}, {x, y, z}, {t, 0, 20}};
Module[{xs = Table[Symbol["px" <> ToString[i]], {i, 7}], ys = Table[Symbol["py" <> ToString[i]], {i, 7}],
        us = Table[Symbol["pu" <> ToString[i]], {i, 7}], ws = Table[Symbol["pw" <> ToString[i]], {i, 7}],
        x0 = {3, 3, -1, -3, 2, -2, 2}, y0 = {3, -3, 2, 0, 0, -4, 4},
        u0 = {0, 0, 0, 0, 0, 7/4, -3/2}, w0 = {0, 0, 0, -5/4, 1, 0, 0}},
  prob["pleiades"] = {Join[
     Table[xs[[i]]'[t] == us[[i]][t], {i, 7}], Table[ys[[i]]'[t] == ws[[i]][t], {i, 7}],
     Table[us[[i]]'[t] == Sum[If[j == i, 0, j (xs[[j]][t] - xs[[i]][t])/((xs[[j]][t] - xs[[i]][t])^2 + (ys[[j]][t] - ys[[i]][t])^2)^(3/2)], {j, 7}], {i, 7}],
     Table[ws[[i]]'[t] == Sum[If[j == i, 0, j (ys[[j]][t] - ys[[i]][t])/((xs[[j]][t] - xs[[i]][t])^2 + (ys[[j]][t] - ys[[i]][t])^2)^(3/2)], {j, 7}], {i, 7}],
     Table[xs[[i]][0] == x0[[i]], {i, 7}], Table[ys[[i]][0] == y0[[i]], {i, 7}],
     Table[us[[i]][0] == u0[[i]], {i, 7}], Table[ws[[i]][0] == w0[[i]], {i, 7}]],
    Join[xs, ys, us, ws], {t, 0, 3}}];
nlin = 500;
Module[{xs = Table[Symbol["lx" <> ToString[k]], {k, nlin}], vs = Table[Symbol["lv" <> ToString[k]], {k, nlin}]},
  prob["linear1000"] = {Join[
     Table[xs[[k]]'[t] == -(k/(10 nlin)) xs[[k]][t] + (1 + k/nlin) vs[[k]][t], {k, nlin}],
     Table[vs[[k]]'[t] == -(1 + k/nlin) xs[[k]][t] - (k/(10 nlin)) vs[[k]][t], {k, nlin}],
     Table[xs[[k]][0] == 1, {k, nlin}], Table[vs[[k]][0] == 0, {k, nlin}]],
    Riffle[xs, vs], {t, 0, 10}}];
