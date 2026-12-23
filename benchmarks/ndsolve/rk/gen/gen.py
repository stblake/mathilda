"""Generate src/numerical_calculus/ndsolve_tableau.c: explicit RK pairs, exact
and double, with order-condition verification."""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from qr import QR, check
import mpmath
mpmath.mp.dps = 60
HERE = os.path.dirname(os.path.abspath(__file__))
REFDIR = os.path.join(HERE, "data")

def load_txt(path):
    s = None; A = {}; b = {}; c = {}; e = {}; r = 6
    for line in open(path):
        w = line.split()
        if not w: continue
        if w[0] == "s": s = int(w[1])
        elif w[0] == "r": r = int(w[1])
        elif w[0] == "a": A[(int(w[1]), int(w[2]))] = (w[3], w[4])
        elif w[0] in "bce": {"b": b, "c": c, "e": e}[w[0]][int(w[1])] = (w[2], w[3])
    if all(F(v[1]) == 0 for d in (A, b, c, e) for v in d.values()): r = 1
    mk = lambda t: QR(F(t[0]), F(t[1]), r)
    AA = [[QR(0, 0, r) for _ in range(s)] for _ in range(s)]
    for (i, j), v in A.items(): AA[i-1][j-1] = mk(v)
    return dict(s=s, r=r, A=AA, b=[mk(b[i]) for i in range(1, s+1)],
                c=[mk(c[i]) for i in range(1, s+1)], e=[mk(e[i]) for i in range(1, s+1)])

def rat_tab(A, b, c, e, r=1):
    s = len(b)
    q = lambda x: QR(F(x), 0, r)
    AA = [[q(0) for _ in range(s)] for _ in range(s)]
    for i, row in enumerate(A):
        for j, v in enumerate(row): AA[i][j] = q(v)
    return dict(s=s, r=r, A=AA, b=[q(x) for x in b], c=[q(x) for x in c], e=[q(x) for x in e])

def verify(name, T, p, qe, exact=True):
    zero = QR(0, 0, T["r"]); one = QR(1, 0, T["r"])
    s = T["s"]; A = T["A"]
    # row sums
    for i in range(s):
        rs = zero
        for j in range(i): rs = rs + A[i][j]
        if not (rs - T["c"][i]).iszero(): raise SystemExit(f"{name}: row sum {i}")
    bad = check(A, T["b"], T["c"], p, zero, one)
    if bad: raise SystemExit(f"{name}: order {p} fails {bad[:3]}")
    if check(A, T["b"], T["c"], p+1, zero, one) == []: print(f"  note: {name} has order > {p}")
    bh = [T["b"][i] - T["e"][i] for i in range(s)]
    bad = check(A, bh, T["c"], qe, zero, one)
    if bad:
        bh2 = [T["b"][i] + T["e"][i] for i in range(s)]
        if check(A, bh2, T["c"], qe, zero, one): raise SystemExit(f"{name}: embedded order {qe} fails")
        T["e"] = [zero - x for x in T["e"]]
        print(f"  {name}: e sign flipped to b - bhat")
    if not check(A, [T["b"][i] - T["e"][i] for i in range(s)], T["c"], qe+1, zero, one) == []:
        pass
    print(f"verified {name}: s={s} order {p}({qe})")

def fsal(T):
    s = T["s"]
    return T["c"][s-1] == 1 and T["b"][s-1].iszero() and all(T["A"][s-1][j] == T["b"][j] for j in range(s-1))

# ---------------------------------------------------------------- pairs
pairs = []
def add(cname, title, T, p, qe, dense=None):
    verify(cname, T, p, qe)
    T.update(cname=cname, title=title, p=p, q=qe, fsal=fsal(T), dense=dense, exact=True)
    pairs.append(T)

# Bogacki-Shampine 3(2) (scipy RK23), FSAL, cubic dense output.
bs = rat_tab([[], [F(1,2)], [0, F(3,4)], [F(2,9), F(1,3), F(4,9)]],
             [F(2,9), F(1,3), F(4,9), 0], [0, F(1,2), F(3,4), 1],
             [F(2,9)-F(7,24), F(1,3)-F(1,4), F(4,9)-F(1,3), -F(1,8)])
bsP = [[1, F(-4,3), F(5,9)], [0, 1, F(-2,3)], [0, F(4,3), F(-8,9)], [0, -1, 1]]
# Dormand-Prince 5(4) (scipy RK45), FSAL, quartic dense output (Shampine).
dpA = [[], [F(1,5)], [F(3,40), F(9,40)], [F(44,45), F(-56,15), F(32,9)],
       [F(19372,6561), F(-25360,2187), F(64448,6561), F(-212,729)],
       [F(9017,3168), F(-355,33), F(46732,5247), F(49,176), F(-5103,18656)],
       [F(35,384), 0, F(500,1113), F(125,192), F(-2187,6784), F(11,84)]]
dp = rat_tab(dpA, [F(35,384), 0, F(500,1113), F(125,192), F(-2187,6784), F(11,84), 0],
             [0, F(1,5), F(3,10), F(4,5), F(8,9), 1, 1],
             [F(71,57600), 0, F(-71,16695), F(71,1920), F(-17253,339200), F(22,525), F(-1,40)])
dpP = [[1, F(-8048581381,2820520608), F(8663915743,2820520608), F(-12715105075,11282082432)],
       [0, 0, 0, 0],
       [0, F(131558114200,32700410799), F(-68118460800,10900136933), F(87487479700,32700410799)],
       [0, F(-1754552775,470086768), F(14199869525,1410260304), F(-10690763975,1880347072)],
       [0, F(127303824393,49829197408), F(-318862633887,49829197408), F(701980252875,199316789632)],
       [0, F(-282668133,205662961), F(2019193451,616988883), F(-1453857185,822651844)],
       [0, F(40617522,29380423), F(-110615467,29380423), F(69997945,29380423)]]

add("nd_erk_heuneuler21", "Heun-Euler 2(1)", load_txt(os.path.join(REFDIR, "erk2.txt")), 2, 1)
add("nd_erk_bs32", "Bogacki-Shampine 3(2)", bs, 3, 2, dense=("poly", bsP))
add("nd_erk_erk43", "4(3) pair", load_txt(os.path.join(REFDIR, "erk4.txt")), 4, 3)
add("nd_erk_dp54", "Dormand-Prince 5(4)", dp, 5, 4, dense=("poly", dpP))
add("nd_erk_bs54", "Bogacki-Shampine 5(4)", load_txt(os.path.join(REFDIR, "erk5.txt")), 5, 4)
add("nd_erk_verner65", "Verner 6(5)", load_txt(os.path.join(REFDIR, "erk6.txt")), 6, 5)
add("nd_erk_verner76", "Verner 7(6)", load_txt(os.path.join(REFDIR, "erk7.txt")), 7, 6)
add("nd_erk_verner87", "Verner 8(7)", load_txt(os.path.join(REFDIR, "erk8.txt")), 8, 7)
add("nd_erk_verner98", "Verner 9(8)", load_txt(os.path.join(REFDIR, "erk9.txt")), 9, 8)
add("nd_erk_ref32", "3(2) pair (radical nodes)", load_txt(os.path.join(REFDIR, "erk3.txt")), 3, 2)

# DOP853 (Hairer), coefficients from the decimal tables (double only).
import importlib.util
spec = importlib.util.spec_from_file_location("dop", sys.argv[1])
dop = importlib.util.module_from_spec(spec); spec.loader.exec_module(dop)

def dverify(A, b, c, p):
    import numpy as np
    s = len(b)
    class Fl(float):
        def iszero(self): return abs(self) < 1e-13
    zero = Fl(0.0); one = Fl(1.0)
    AA = [[Fl(A[i][j]) for j in range(s)] for i in range(s)]
    bad = check(AA, [Fl(x) for x in b], [Fl(x) for x in c], p, zero, one, tol=1e-13)
    return bad

ns = dop.N_STAGES
A13 = [list(dop.A[i][:13]) for i in range(13)]
b13 = list(dop.B) + [0.0]
c13 = list(dop.C[:13])
A13[12] = [float(x) for x in b13]   # the FSAL stage: f(t + h, y_{n+1})
bad = dverify(A13, b13, c13, 8)
if bad: raise SystemExit(f"DOP853 order 8 fails: {bad[:3]}")
print("verified DOP853 order 8 (double)")

def cdbl(x):
    v = float(x.mp()) if isinstance(x, QR) else float(x)
    r = repr(v)
    if "e" not in r and "." not in r and "inf" not in r: r += ".0"
    return r

def cq(x):
    return '{ "%s", "%s" }' % (str(x.a), str(x.b))

out = []
w = out.append
w("/* Mathilda -- explicit Runge-Kutta tableaux (GENERATED: benchmarks/ndsolve/rk/gen/gen.py).\n"
  " *\n"
  " * Every pair below except DOP853 is held twice: as doubles (each the correctly\n"
  " * rounded value of the exact coefficient) for the machine integrator, and\n"
  " * exactly, as a + b*sqrt(r) with a and b rationals \"num/den\" (mpq_set_str\n"
  " * syntax) and r = NdErkTableau.radicand, for the arbitrary-precision one.  The\n"
  " * generator checks every Butcher order condition of the stated order (and of\n"
  " * the embedded order for b - e) in exact arithmetic before writing this file.\n"
  " * DOP853's coefficients are known only as decimals: double only (exact = NULL),\n"
  " * its order-8 conditions checked to 1e-13. */\n")
w('#include "ndsolve_tableau.h"\n#include <stddef.h>\n')
for T in pairs:
    n = T["cname"]; s = T["s"]
    w(f"\n/* ---- {T['title']}: order {T['p']}({T['q']}), {s} stages{', FSAL' if T['fsal'] else ''} ---- */")
    w(f"static const double {n}_A[{s*s}] = {{")
    w(",\n".join("    " + ", ".join(cdbl(T["A"][i][j]) for j in range(s)) for i in range(s)) + " };")
    for k in "bce":
        w(f"static const double {n}_{k}[{s}] = {{ " + ", ".join(cdbl(x) for x in T[k]) + " };")
    w(f"static const NdErkExact {n}_Aq[{s*s}] = {{")
    w(",\n".join("    " + ", ".join(cq(T["A"][i][j]) for j in range(s)) for i in range(s)) + " };")
    for k in "bce":
        w(f"static const NdErkExact {n}_{k}q[{s}] = {{ " + ", ".join(cq(x) for x in T[k]) + " };")
    dense = "ND_ERK_DENSE_NONE"; deg = 0; P = "NULL"; Pq = "NULL"
    if T["dense"]:
        kind, PP = T["dense"]; dense = "ND_ERK_DENSE_POLY"; deg = len(PP[0])
        # pad to s rows (FSAL stage included in P for DP5 / BS3: P has s rows)
        rows = [list(r) for r in PP] + [[0]*deg for _ in range(s - len(PP))]
        w(f"static const double {n}_P[{s*deg}] = {{ " + ", ".join(cdbl(F(x)) for r in rows for x in r) + " };")
        w(f"static const NdErkExact {n}_Pq[{s*deg}] = {{ " + ", ".join(cq(QR(F(x), 0, T['r'])) for r in rows for x in r) + " };")
        P = f"{n}_P"; Pq = f"{n}_Pq"
    w(f"const NdErkTableau {n} = {{\n    \"{T['title']}\", {s}, {T['p']}, {T['q']}, {1 if T['fsal'] else 0},\n"
      f"    {n}_A, {n}_b, {n}_c, {n}_e, NULL,\n"
      f"    {dense}, {deg}, {P}, 0, NULL, NULL, NULL,\n"
      f"    {T['r']}, {n}_Aq, {n}_bq, {n}_cq, {n}_eq, {Pq}\n}};")

# DOP853 block
s = 12
w("\n/* ---- DOP853 (Hairer): order 8, error estimators 5 and 3, 12 stages + FSAL\n"
  " * stage 13, 3 extra stages for the degree-7 dense output ---- */")
S = 13
w(f"static const double nd_erk_dop853_A[{S*S}] = {{")
w(",\n".join("    " + ", ".join(repr(float(A13[i][j])) for j in range(S)) for i in range(S)) + " };")
w(f"static const double nd_erk_dop853_b[{S}] = {{ " + ", ".join(repr(float(x)) for x in b13) + " };")
w(f"static const double nd_erk_dop853_c[{S}] = {{ " + ", ".join(repr(float(x)) for x in c13) + " };")
E5 = list(dop.E5) + [0.0]*(S - len(dop.E5)); E3 = list(dop.E3) + [0.0]*(S - len(dop.E3))
w(f"static const double nd_erk_dop853_e[{S}] = {{ " + ", ".join(repr(float(x)) for x in E5) + " };")
w(f"static const double nd_erk_dop853_e3[{S}] = {{ " + ", ".join(repr(float(x)) for x in E3) + " };")
NE = dop.N_STAGES_EXTENDED
w(f"static const double nd_erk_dop853_Ax[{3*NE}] = {{")
w(",\n".join("    " + ", ".join(repr(float(dop.A[i][j])) for j in range(NE)) for i in range(S, NE)) + " };")
w(f"static const double nd_erk_dop853_cx[3] = {{ " + ", ".join(repr(float(dop.C[i])) for i in range(S, NE)) + " };")
D = dop.D
w(f"static const double nd_erk_dop853_D[{D.shape[0]*D.shape[1]}] = {{")
w(",\n".join("    " + ", ".join(repr(float(x)) for x in D[i]) for i in range(D.shape[0])) + " };")
w(f"const NdErkTableau nd_erk_dop853 = {{\n    \"DOP853\", {S}, 8, 7, 1,\n"
  f"    nd_erk_dop853_A, nd_erk_dop853_b, nd_erk_dop853_c, nd_erk_dop853_e, nd_erk_dop853_e3,\n"
  f"    ND_ERK_DENSE_DOP853, 7, NULL, 3, nd_erk_dop853_Ax, nd_erk_dop853_cx, nd_erk_dop853_D,\n"
  f"    0, NULL, NULL, NULL, NULL, NULL\n}};")
print("D shape", D.shape, "E5 len", len(dop.E5), "E3 len", len(dop.E3))
open(sys.argv[2], "w").write("\n".join(out) + "\n")
