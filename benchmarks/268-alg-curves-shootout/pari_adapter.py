"""pari_adapter.py -- PARI/GP as referee and as an independent second opinion (benchmark 268).

PARI has no general plane-curve package, so it is used where it has its own algorithm, and to
check Mathilda's (and FriCAS's) answers with arithmetic of its own.  Every check computes in
GP, from the corpus polynomial, and compares; nothing here trusts a Mathilda routine beyond
the answer under test.

  ib        the Q[x]-module spanned by Mathilda's integral basis equals FriCAS's: T = M_F M_M^-1
            has polynomial entries and constant nonzero determinant
  j         ellj(ellinit(ellfromeqn(f))) == JInvariant
  weier     ellj of Mathilda's v^2 = u^3 + A u + B == the same
  tau       ellj(tau) for tau = RiemannMatrix (30 digits) == the same
  lattice   Weierstrass long-form models: PeriodMatrix spans E.omega's lattice (unimodular change)
  abel      Weierstrass long-form models: (ellpointtoz(P) - ellpointtoz(P0))/A - AbelMap in Z + tau Z
  igusa     genus 2: theta constants of Mathilda's Omega, summed in GP, give Igusa-Clebsch
            (I2, I4, I10) proportional to genus2igusa of Mathilda's HyperellipticForm; the
            proportionality constants are universal, so they must agree across all curves
  intersect a generic projective change of coordinates, Res_y, factor: every root's multiplicity
            equals Mathilda's I_P at the point above it
  mono      branch points = roots of disc_y(f) lc_y(f); the local monodromy of each by tracking
            polroots around a small circle (and around infinity): cycle types against Mathilda's,
            and a numerical genus by Riemann-Hurwitz
"""
import concurrent.futures as cf
import json
import os
import re
import subprocess
import sys
import tempfile
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
GP = "/usr/local/bin/gp"


def num(s):
    """A Mathilda number string (InputForm) as GP text."""
    if isinstance(s, int):
        return str(s)
    s = str(s).strip()
    m = re.fullmatch(r"(-?[\d.]+)(?:`[\d.]*)?(?:\*\^(-?\d+))?", s)
    if not m:
        return s
    mant, ex = m.group(1), m.group(2)
    if mant.endswith("."):
        mant += "0"
    return f"{mant}E{ex}" if ex else mant


def cnum(v):
    if isinstance(v, dict):
        re_, im = num(v["re"]), num(v["im"])
        return f"({re_} + I*({im}))"
    if isinstance(v, (int, float)):
        return str(v)
    return f"({str(v)})"


def mexpr(s):
    """Mathilda InputForm of a rational function in x, y as GP text."""
    return str(s).replace("Sqrt", "sqrt").replace(" ", "")


def load(path):
    out = {}
    if not os.path.exists(path):
        return out
    for l in open(path):
        r = json.loads(l)
        out[(r["id"], r["test"])] = r
    return out


PRELUDE = r"""
default(realprecision, 60);
default(parisizemax, 2000000000);
\\ coefficient vectors of elements of Q(x)[y] w.r.t. 1, y, ..., y^(n-1)
cvec(e, n) = my(d = denominator(e), u = numerator(e)); \
   if (poldegree(d, y) > 0, error("y in denominator")); vector(n, k, polcoef(u, k - 1, y) / d);
ibcheck(B1, B2, n) = { my(M1 = matrix(n, n, i, j, cvec(B1[i], n)[j]), M2 = matrix(n, n, i, j, cvec(B2[i], n)[j]), T, dt);
   if (matdet(M1) == 0 || matdet(M2) == 0, return("singular"));
   T = M2 * M1^-1;
   for (i = 1, n, for (j = 1, n, if (poldegree(denominator(T[i, j]), x) > 0, return(Str("T not polynomial at ", i, ",", j)))));
   dt = matdet(T); if (poldegree(numerator(dt), x) > 0 || poldegree(denominator(dt), x) > 0, return(Str("det T = ", dt)));
   "ok"; }
\\ theta constant with characteristic [a; b] (a, b in {0,1/2}^2) by direct summation
thc(W, a, b) = { my(Y = imag(W), lam = vecmin(real(qfjacobi(Y)[1])), N, s = 0., v);
   N = ceil(sqrt(150 / (Pi * lam))) + 2;
   for (n1 = -N, N, for (n2 = -N, N, v = [n1 + a[1], n2 + a[2]]~;
      s += exp(Pi * I * (v~ * W * v) + 2 * Pi * I * (v~ * b))));
   s; }
evenchars() = { my(L = List()); forvec(c = vector(4, i, [0, 1]), if ((c[1]*c[3] + c[2]*c[4]) % 2 == 0, listput(L, c))); Vec(L); }
igusa_theta(W) = { my(C = evenchars(), th, h4, h10, h12, Q);
   th = vector(10, i, thc(W, [C[i][1], C[i][2]] / 2, [C[i][3], C[i][4]]~ / 2));
   h4 = sum(i = 1, 10, th[i]^8); h10 = prod(i = 1, 10, th[i]^2);
   h12 = 0; forsubset([10, 4], S, my(ok = 1); for (k = 1, 4, if (sum(t = 1, 4, C[S[t]][k]) % 2, ok = 0));
      if (ok, my(p = 1); for (i = 1, 10, if (!setsearch(Set(Vec(S)), i), p *= th[i]^4)); h12 += p));
   [h4, h10, h12]; }
igusa_curve(P) = { my(J = genus2igusa(P), J2 = J[1], J4 = J[2], I2, I4, I10);
   I2 = 8 * J2; I4 = 4 * J2^2 - 96 * J4; I10 = 4096 * J[5]; [I2, I4, I10]; }
\\ permutation sending the roots R0 to R1 (nearest neighbour), as a vector
perm_of(R0, R1) = vector(#R0, i, my(b = 1, d = abs(R1[1] - R0[i])); for (j = 2, #R1, if (abs(R1[j] - R0[i]) < d, d = abs(R1[j] - R0[i]); b = j)); b);
cyctype(p) = { my(n = #p, seen = vector(n), L = List()); for (i = 1, n, if (!seen[i], my(j = i, l = 0);
   while (!seen[j], seen[j] = 1; j = p[j]; l++); listput(L, l))); vecsort(Vec(L)); }
\\ continue the roots of f(x0, y) around x = c + r e^(it); returns the cycle type
loopmono(f, c, r) = { my(K = 64, R0, Rc, t, Rn, p = [1..poldegree(f, y)], ok, sep, mv, dt);
   R0 = polroots(subst(f, x, c + r)); Rc = R0; t = 0.;
   while (t < 2 * Pi - 1e-12, dt = min(2 * Pi / K, 2 * Pi - t);
      Rn = polroots(subst(f, x, c + r * exp(I * (t + dt))));
      sep = vecmin(vector(#Rc, i, vecmin(concat(vector(#Rc, j, if (j == i, 1e100, abs(Rc[i] - Rc[j]))), [1e100]))));
      my(q = perm_of(Rc, Rn)); mv = vecmax(vector(#Rc, i, abs(Rn[q[i]] - Rc[i])));
      if (mv > sep / 4 && dt > 1e-9, K *= 2; next);
      Rc = vector(#Rc, i, Rn[q[i]]); t += dt);
   cyctype(perm_of(R0, Rc)); }
"""


def gp_run(script, timeout):
    try:
        p = subprocess.run([GP, "-q", "-f", "-D", "colors=no"], input=script, capture_output=True, text=True,
                           timeout=timeout)
        return p.stdout + p.stderr, False
    except subprocess.TimeoutExpired as e:
        return (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or ""), True


def case_script(c, M, F):
    """GP commands for case c; each check prints  @@P <test> <status> <detail>."""
    cid = c["id"]
    L = [PRELUDE, f"f = {c['f']};"]
    tests = []

    def get(t):
        r = M.get((cid, t))
        return r["value"] if r and r["status"] in ("OK", "MSG") else None

    # integral basis module equality
    mib, fib = get("ib"), F.get((cid, "ib"))
    if mib and isinstance(mib, list) and fib and fib.get("status") == "OK":
        n = len(mib)
        frows = []
        for row in fib["value"]:
            parts = [p for p in row.split(";") if p]
            yy = f"(({c['lc']})*y)" if c.get("lc") else "y"      # FriCAS answered for the monic model in w = lc y
            frows.append("+".join(f"({p})*{yy}^{k}" for k, p in enumerate(parts)))
        if len(frows) == n:
            L.append(f'print("@@P ib ", ibcheck([{",".join(mexpr(s) for s in mib)}], [{",".join(frows)}], {n}));')
            tests.append("ib")
    # genus one
    if "j" in c["tests"]:
        L.append("E = ellinit(ellfromeqn(f)); jP = E.j;")
        L.append('print("@@V jpari ", jP);')
        jm = get("j")
        if isinstance(jm, str) and not jm.startswith("JInvariant"):
            L.append(f'print("@@P j ", if (jP == ({jm}), "ok", Str("pari ", jP, " vs ", {jm})));')
            tests.append("j")
        w = get("weier")
        if isinstance(w, list) and len(w) >= 2:
            L.append(f'jw = ellinit([0, 0, 0, {w[0]}, {w[1]}]).j; '
                     f'print("@@P weier ", if (jw == jP, "ok", Str("weier j ", jw, " vs ", jP)));')
            tests.append("weier")
        tau = get("tau30")
        if isinstance(tau, list):
            t = cnum(tau[0][0])
            L.append(f'tt = {t}; if (imag(tt) < 0, tt = -tt); jt = ellj(tt); '
                     f'print("@@P tau ", if (abs(jt - jP) < 1e-18 * max(1, abs(jP)), "ok", Str("ellj(tau) ", jt, " vs ", jP)));')
            tests.append("tau")
        per = get("periods30")
        a = weier_coeffs(c)
        if isinstance(per, list) and a:
            p1, p2 = cnum(per[0][0]), cnum(per[0][1])
            L.append(f"E2 = ellinit({a}); w = E2.omega; p = [{p1}, {p2}];")
            L.append('m = matsolve([real(w[1]), real(w[2]); imag(w[1]), imag(w[2])], '
                     '[real(p[1]), real(p[2]); imag(p[1]), imag(p[2])]); '
                     'print("@@P lattice ", if (vecmax(abs(round(m) - m)) < 1e-15 && abs(abs(matdet(round(m))) - 1) == 0, '
                     '"ok", Str("not a basis change: ", m)));')
            tests.append("lattice")
            for k in (1, 2):
                ab = get(f"abel{k}")
                if isinstance(ab, list) and "abel_pts" in c:
                    P0 = c["abel_pts"][0].strip("{}")
                    Pk = c["abel_pts"][k].strip("{}")
                    taum = get("tau30")
                    if not isinstance(taum, list):
                        continue
                    L.append(f"z0 = ellpointtoz(E2, [{P0}]); zk = ellpointtoz(E2, [{Pk}]); "
                             f"u = (zk - z0) / p[1] - {cnum(ab[0])}; tm = {cnum(taum[0][0])}; "
                             "mn = matsolve([1, real(tm); 0, imag(tm)], [real(u), imag(u)]~); "
                             f'print("@@P abel{k} ", if (vecmax(abs(round(mn) - mn)) < 1e-18, "ok", Str("not in lattice: ", mn)));')
                    tests.append(f"abel{k}")
    # genus two: Igusa invariants
    om, hf = get("omega30"), get("hform")
    if isinstance(om, list) and len(om) == 2 and isinstance(hf, list) and isinstance(hf[0], str):
        W = "[" + ";".join(",".join(cnum(e) for e in row) for row in om) + "]"
        P = mexpr(hf[0]).replace("u", "x")
        L.append(f"W = {W}; H = igusa_theta(W); IC = igusa_curve({P});")
        # weight-zero invariants with I10 (never 0 for a smooth genus-2 curve) alone in the denominator;
        # the theta-side normalisation (h12/h10, h4, h10) <-> (I2, I4, I10) has constants 1
        L.append('vt = [(H[3]/H[2])^5 / H[2], (H[3]/H[2])^3 * H[1] / H[2], H[1]^5 / H[2]^2]; '
                 'vc = [IC[1]^5 / IC[3], IC[1]^3 * IC[2] / IC[3], IC[2]^5 / IC[3]^2]; '
                 'er = vecmax(vector(3, i, abs(vt[i] - vc[i]) / max(1, abs(vc[i])))); '
                 'print("@@P igusa ", if (er < 1e-15, "ok", Str("theta ", vt, " curve ", vc)));')
        tests.append("igusa")
    # intersections
    if c["family"] == "intersect":
        pts = get("intersect")
        if isinstance(pts, list):
            L.append(f"F3 = {c['F']}; G3 = {c['G']};")
            arr = []
            for p in pts:
                arr.append("[[" + ",".join(cnum(t) for t in p[0]) + f"], {p[1]}]")
            L.append(f"MP = [{','.join(arr)}];")
            L.append(INTERSECT_GP.replace("DEG", str(c["deg"] * c["deg2"])))
            tests.append("intersect")
    # monodromy
    mono = get("mono")
    if (isinstance(mono, list) and len(mono) == 2 and isinstance(mono[1], list)
            and all(isinstance(b, list) and len(b) >= 3 for b in mono[1])):
        bl = "[" + ",".join(f"[{cnum(b[0])} + I*{cnum(b[1])}, {json.dumps(b[2])}]" for b in mono[1]) + "]"
        L.append(f"MB = {bl};")
        L.append(MONO_GP)
        tests.append("mono")
    return "\n".join(L) + "\n", tests


INTERSECT_GP = r"""
{ my(Ms = [[2, 1, 1; 1, 3, -1; 1, -1, 4], [3, -1, 2; 1, 2, 5; -2, 1, 1], [5, 2, -3; 1, 4, 1; 2, -1, 3]], done = 0);
  for (t = 1, #Ms, my(A = Ms[t], Fx, Gx, R, Fa, roots = List(), pts, bad = "", d = DEG);
    Fx = subst(substvec(F3, [x, y, z], Vec(A * [x, y, z]~)), z, 1); Gx = subst(substvec(G3, [x, y, z], Vec(A * [x, y, z]~)), z, 1);
    R = polresultant(Fx, Gx, y);
    if (poldegree(R, x) != d || poldegree(Fx, y) != poldegree(substvec(F3, [x, y, z], Vec(A * [x, y, z]~)), y), next);
    Fa = factor(R);
    for (i = 1, #Fa~, if (poldegree(Fa[i, 1], x) > 0, my(rr = polroots(Fa[i, 1])); for (k = 1, #rr, listput(roots, [rr[k], Fa[i, 2]]))));
    pts = vector(#MP, i, my(q = A^-1 * MP[i][1]~); [q[1] / q[3], MP[i][2]]);
    \\ distinct points must project to distinct x'
    for (i = 1, #pts, for (j = i + 1, #pts, if (abs(pts[i][1] - pts[j][1]) < 1e-12, bad = "collision")));
    if (bad != "", next);
    my(used = vector(#roots)); for (i = 1, #pts, my(b = 0, dd = 1e100);
      for (k = 1, #roots, my(e = abs(roots[k][1] - pts[i][1])); if (e < dd, dd = e; b = k));
      if (dd > 1e-12, bad = Str(bad, " point ", i, " not a root (", dd, ")"), used[b] = 1;
        if (roots[b][2] != pts[i][2], bad = Str(bad, " point ", i, " mult ", pts[i][2], " vs ", roots[b][2]))));
    if (vecsum(used) != #roots, bad = Str(bad, " ", #roots - vecsum(used), " roots unmatched"));
    print("@@P intersect ", if (bad == "", "ok", bad)); done = 1; break);
  if (!done, print("@@P intersect na no generic chart")); }
"""

MONO_GP = r"""
{ my(lc = pollead(f, y), D = poldisc(f, y), Q, B, n = poldegree(f, y), Rmax, ind = 0, bad = "", seen);
  Q = (D * lc) / gcd(D * lc, deriv(D * lc, x)); B = if (poldegree(Q, x) > 0, polroots(Q), []);
  seen = vector(#MB);
  for (i = 1, #B, my(b = B[i], r = 1e100, ct, k = 0);
    for (j = 1, #B, if (j != i, r = min(r, abs(B[j] - b))));
    r = min(r / 3, 0.25); ct = loopmono(f, b, r); ind += n - #ct;
    for (j = 1, #MB, if (abs(MB[j][1] - b) < 1e-8, k = j));
    if (k, seen[k] = 1; if (vecsort(MB[k][2]) != ct, bad = Str(bad, " at ", b, ": ", MB[k][2], " vs ", ct)),
       if (#ct < n, bad = Str(bad, " branch point ", b, " missing (", ct, ")"))));
  for (j = 1, #MB, if (!seen[j], bad = Str(bad, " extra point ", MB[j][1])));
  Rmax = 2 * (if (#B, vecmax(abs(B)), 0)) + 2;
  my(cinf = loopmono(f, 0, Rmax)); ind += n - #cinf;
  print("@@V pgenus ", (ind - 2 * n + 2) / 2);
  print("@@P mono ", if (bad == "", "ok", bad)); }
"""


def weier_coeffs(c):
    """[a1, a2, a3, a4, a6] when f = y^2 + a1 x y + a3 y - (x^3 + a2 x^2 + a4 x + a6) (a GP expression), else None."""
    nm = c["id"]
    if not nm.startswith(("g1-ws", "g1-11", "g1-37", "g1-389", "g1-5077")):
        return None
    f = c["f"]
    return (f"[polcoef(polcoef({f}, 1, y), 1, x), -polcoef(polcoef({f}, 0, y), 2, x), "
            f"polcoef(polcoef({f}, 1, y), 0, x), -polcoef(polcoef({f}, 0, y), 1, x), -polcoef(polcoef({f}, 0, y), 0, x)]")


def parse(out):
    P, V = {}, {}
    for m in re.finditer(r"@@P (\S+) (.*)", out):
        P[m.group(1)] = m.group(2).strip()
    for m in re.finditer(r"@@V (\S+) (.*)", out):
        V[m.group(1)] = m.group(2).strip()
    return P, V


def run_one(c, M, F, timeout):
    try:
        script, tests = case_script(c, M, F)
    except Exception as e:  # a Mathilda value of an unexpected shape: report, do not abort the run
        return [{"id": c["id"], "test": "adapter", "status": "ERROR", "value": f"{type(e).__name__}: {e}"}]
    if not tests and "j" not in c["tests"]:
        return []
    out, to = gp_run(script, timeout)
    P, V = parse(out)
    recs = []
    for t in tests:
        if t in P:
            st = "OK" if P[t] == "ok" else ("NA" if P[t].startswith("na") else "FAIL")
            recs.append({"id": c["id"], "test": t, "status": st, "value": P[t]})
        elif t in V:
            recs.append({"id": c["id"], "test": t, "status": "OK", "value": V[t]})
        else:
            err = re.findall(r"\*\*\*.*", out)
            recs.append({"id": c["id"], "test": t, "status": "TIMEOUT" if to else "ERROR",
                         "value": " | ".join(err[:3]) if err else out[-300:]})
    for k in ("jpari", "pgenus"):
        if k in V:
            recs.append({"id": c["id"], "test": k, "status": "OK", "value": V[k]})
    return recs


def run(cases, timeout, jobs):
    M = load(os.path.join(RES, "mathilda.jsonl"))
    F = load(os.path.join(RES, "fricas.jsonl"))
    recs = []
    with cf.ThreadPoolExecutor(jobs) as ex:
        for r in ex.map(lambda c: run_one(c, M, F, timeout * 3), cases):
            recs += r
    with open(os.path.join(RES, "pari.jsonl"), "w") as fh:
        for r in recs:
            fh.write(json.dumps(r) + "\n")
    return recs
