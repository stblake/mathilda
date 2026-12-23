# Envelope ratios of the work-precision sweep (results_auto_pairs.tsv):
#   python3 analyse_auto.py results_auto_pairs.tsv m5,m6,m9s8,DOP853,DOPRI5,Auto
import sys, math, collections
# rows: problem method tol steps nfev err
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip() and not l.startswith("problem")]
D = collections.defaultdict(list)
for r in rows:
    if len(r) != 6: continue
    p, m, k, st, fe, er = r
    try:
        er = float(er.replace("*^", "e")); fe = float(fe)
    except ValueError:
        continue
    D[(p, m)].append((float(k), fe, max(er, 1e-17)))
probs = sorted({p for p, _ in D}); meths = sorted({m for _, m in D})
cand = sys.argv[2].split(",") if len(sys.argv) > 2 else meths
def work_at(p, m, E):
    """fevs needed by m on p to reach error E (log-log interpolation along increasing work)"""
    pts = sorted(D[(p, m)], key=lambda r: r[1])
    best = None
    # monotone envelope: min work achieving err <= E
    for i in range(len(pts)):
        if pts[i][2] <= E:
            if i == 0: return pts[0][1]
            (f0, e0), (f1, e1) = (pts[i-1][1], pts[i-1][2]), (pts[i][1], pts[i][2])
            if e0 <= E or e1 >= e0: return f1
            a = (math.log(E) - math.log(e0)) / (math.log(e1) - math.log(e0))
            return math.exp(math.log(f0) + a * (math.log(f1) - math.log(f0)))
    return None
# Criterion A: work to reach error 10^-k (achieved), geometric mean over problems, per method
print("Criterion A: work to reach end-point error 10^-E; geometric mean over problems, relative to the best")
Es = [x/2 for x in range(4, 27)]
for E in Es:
    g = {}
    for m in cand:
        ws = [work_at(p, m, 10**-E) for p in probs]
        if any(w is None for w in ws): continue
        g[m] = math.exp(sum(math.log(w) for w in ws) / len(ws))
    if not g: continue
    b = min(g.values())
    print("E=%4.1f " % E + " ".join("%s:%.2f" % (m, g[m]/b) for m in cand if m in g) + "   best " + min(g, key=g.get))
# Criterion B: at tolerance k, method m's point; envelope ratio = W_m(k)/min_m' W_m'(err_m(k))
print("\nCriterion B: at tol 10^-k, work of m over the least work any candidate needs for m's achieved error (gmean)")
ks = sorted({r[0] for v in D.values() for r in v})
for k in ks:
    out = {}
    for m in cand:
        rs = []
        for p in probs:
            pt = [r for r in D[(p, m)] if r[0] == k]
            if not pt: break
            _, fe, er = pt[0]
            ws = [work_at(p, m2, er) for m2 in cand]
            ws = [w for w in ws if w is not None]
            rs.append(fe / min(ws + [fe]))
        if len(rs) == len(probs): out[m] = math.exp(sum(math.log(r) for r in rs) / len(rs))
    print("k=%4.1f " % k + " ".join("%s:%.2f" % (m, out[m]) for m in cand if m in out))
# Criterion C: at tol k, gmean fevs and gmean err/tol per method
print("\nCriterion C: at tol 10^-k, gmean fevs | gmean (err / tol)")
for k in ks:
    s = []
    for m in cand:
        pts = [[r for r in D[(p, m)] if r[0] == k] for p in probs]
        if any(not x for x in pts): continue
        gf = math.exp(sum(math.log(x[0][1]) for x in pts) / len(pts))
        ge = math.exp(sum(math.log(x[0][2] / 10**-k) for x in pts) / len(pts))
        s.append("%s:%.0f|%.1g" % (m, gf, ge))
    print("k=%4.1f " % k + " ".join(s))
