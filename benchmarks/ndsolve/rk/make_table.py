"""Join results_{mathilda,scipy,reference}.tsv into the README tables:
for each problem, pair and tolerance, steps / evaluations / end-point error /
time on each side.  Usage: python -I make_table.py [tols...] > tables.md"""
import csv, os, sys, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))

def load(name):
    p = os.path.join(HERE, name)
    rows = {}
    if not os.path.exists(p): return rows
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        hdr = None
        for row in r:
            if not row or row[0] in ("problem",) or len(row) < 6: continue
            rows[(row[0], row[1], norm_tol(row[2]))] = row
    return rows

def norm_tol(s):
    s = s.strip()
    if s.startswith("1e-"): return int(s[3:])
    return int(round(-math.log10(float(s))))

def num(s):
    s = s.strip().replace("*^", "e")
    if s.startswith("CForm[") and s.endswith("]"): s = s[6:-1]
    try: return float(s)
    except ValueError: return float("nan")

M = load("results_mathilda.tsv"); S = load("results_scipy.tsv"); R = load("results_reference.tsv")
PAIRS = [("RK23", "RK23", "ERK3"), ("RK45", "RK45", "ERK5"), ("DOP853", "DOP853", "ERK8"),
         ("ExplicitRungeKutta", "LSODA", "ExplicitRungeKutta"), ("Extrapolation", None, "Extrapolation")]
tols = [int(a) for a in sys.argv[1:]] or [4, 6, 8, 10, 12]
probs = []
for k in M:
    if k[0] not in probs: probs.append(k[0])
def cell(row, kind):
    if row is None: return "-"
    if kind == "M": steps, nfev, err, tm = row[3], row[5], row[6], row[7]
    else: steps, nfev, err, tm = row[3], row[4], row[5], row[6]
    return "%s / %s / %.1e / %.2g" % (steps, nfev, num(err), num(tm) * 1000)
for p in probs:
    print(f"\n#### {p}\n")
    print("| pair | tol | Mathilda steps/fev/err/ms | scipy | reference |")
    print("|---|---|---|---|---|")
    for mm, ss, rr in PAIRS:
        for k in tols:
            m = M.get((p, mm, k)); s = S.get((p, ss, k)) if ss else None; r = R.get((p, rr, k))
            if m is None and s is None and r is None: continue
            label = mm + (" vs " + ss if ss and ss != mm else "")
            print(f"| {label} | 1e-{k} | {cell(m, 'M')} | {cell(s, 'S')} | {cell(r, 'R')} |")
