# The README's "Automatic" table: python3 make_auto_table.py [goals, e.g. 3,6,8,10,13]
import sys, collections
def load(f, ref=False):
    D = {}
    for l in open(f):
        r = l.rstrip("\n").split("\t")
        if len(r) < 6 or r[0] == "problem": continue
        if ref:
            p, m, k, st, fe, er = r[:6]; ms = None
            er = er.replace("CForm[", "").replace("]", "")
        else:
            p, m, k, st, rj, fe, er, ms = r[:8]
        er = float(er.replace("*^", "e"))
        D[(p, k)] = (st, fe, er, ms)
    return D
B = load("results_auto_before.tsv"); A = load("results_auto.tsv"); R = load("results_reference_auto.tsv", True)
probs = ["scalar", "lotka", "arenstorf", "twobody", "bruss", "lorenz", "pleiades", "linear1000"]
ks = sys.argv[1].split(",") if len(sys.argv) > 1 else ["3", "6", "8", "10", "13"]
def f(x):
    if not x: return "-"
    st, fe, er, ms = x
    s = "%s / %s / %.1e" % (st, fe, er)
    if ms: s += " / %.2g" % (float(ms) * 1000)
    return s
print("| problem | goal | before (DOPRI5) steps / fev / err / ms | now steps / fev / err / ms | reference Automatic (LSODA) steps / fev / err |")
print("|---|---|---|---|---|")
for p in probs:
    for k in ks:
        key = (p, "1e-" + k)
        print("| %s | %s | %s | %s | %s |" % (p, k, f(B.get(key)), f(A.get(key)), f(R.get(key))))
