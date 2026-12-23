import re, sys, ast
import os
D = os.path.dirname(os.path.abspath(__file__)) + '/'
def split_top(x):
    out, depth, cur = [], 0, ''
    for ch in x:
        if ch == '{': depth += 1
        if ch == '}': depth -= 1
        if ch == ',' and depth == 0: out.append(cur.strip()); cur = ''
        else: cur += ch
    out.append(cur.strip()); return out
def num(x):
    x = x.strip()
    if '/' in x and x.replace('/', '').isdigit():
        a, b = x.split('/'); return float(a) / float(b)
    try: return float(x.replace('*^', 'e'))
    except: return x
ABBR = {'{Extrapolation, Method -> LinearlyImplicitEuler}': 'SEULEX',
        '{ImplicitRungeKutta, Coefficients -> ImplicitRungeKuttaRadauIIACoefficients, DifferenceOrder -> 9}': 'IRK RadauIIA p=9',
        '{ImplicitRungeKutta, Coefficients -> ImplicitRungeKuttaRadauIIACoefficients, DifferenceOrder -> 5}': 'IRK RadauIIA p=5'}
def parse_math(path):
    rows = {}
    for line in open(path):
        line = line.strip()
        if not (line.startswith('{') and line.endswith('}')): continue
        f = split_top(line[1:-1])
        if len(f) < 4: continue
        name, meth, rt = f[0], ABBR.get(f[1], f[1]), num(f[2])
        rows[(name, meth, rt)] = [num(x) for x in f[3:]]
    return rows
def parse_py(path):
    rows = {}
    for line in open(path):
        line = line.strip()
        if not line.startswith("('"): continue
        line = re.sub(r'np\.float64\(([^)]*)\)', r'\1', line); line = re.sub(r'np\.int32\(([^)]*)\)', r'\1', line)
        try: t = ast.literal_eval(line)
        except Exception: continue
        rows[(t[0], t[1], float(t[2]))] = list(t[3:])
    return rows
M = parse_math(D + sys.argv[1]); S = parse_py(D + 'results_scipy.txt')
R = parse_math(D + 'results_reference.txt') if len(sys.argv) > 2 else {}
def fe(x): return ('%.1e' % x) if isinstance(x, float) else str(x)
def ft(x): return ('%.4f' % x) if isinstance(x, float) else str(x)
probs = ['Robertson', 'VdP_1e3', 'VdP_1e6', 'HIRES', 'Oregonator', 'E5']
for p in probs:
    print('\n#### %s\n' % p)
    print('| method | rtol | error | steps | rejected | f | J | LU | time s | scipy (method) error / steps / f / J / LU / time | reference error / steps / time |')
    print('|---|---|---|---|---|---|---|---|---|---|---|')
    for (name, meth, rt), v in sorted(M.items(), key=lambda kv: (kv[0][1], kv[0][2])):
        if name != p: continue
        if len(v) < 7: print('| %s | %.0e | %s | | | | | | | | |' % (meth, rt, v[0])); continue
        err, steps, rej, nf, nj, nlu, tm = v[:7]
        smap = {'Radau': 'Radau', 'BDF': 'BDF', 'NDF': 'BDF', 'LSODA': 'LSODA', 'VODE': 'vode/bdf'}
        sc = ''
        if meth in smap:
            k = (p, smap[meth], rt)
            if k in S:
                sv = S[k]
                if len(sv) >= 6: sc = '%s: %s / %s / %s / %s / %s / %s' % (smap[meth], fe(sv[0]), sv[1], sv[2], sv[3], sv[4], ft(sv[5]))
                elif len(sv) >= 3: sc = '%s: %s / - / %s / - / - / %s' % (smap[meth], fe(sv[0]), sv[1], ft(sv[2]))
        rmap = {'Automatic': 'Automatic', 'BDF': 'BDF', 'StiffnessSwitching': 'StiffnessSwitching', 'LSODA': 'LSODA', 'Radau': 'IRK RadauIIA p=5', 'SEULEX': 'SEULEX'}
        rc = ''
        if meth in rmap and (p, rmap[meth], rt) in R:
            rv = R[(p, rmap[meth], rt)]
            if len(rv) >= 3: rc = '%s / %s / %s' % (fe(rv[0]), rv[1], ft(rv[2]))
            else: rc = str(rv[0])
        print('| %s | %.0e | %s | %d | %d | %d | %d | %d | %s | %s | %s |' % (meth, rt, fe(err), steps, rej, nf, nj, nlu, ft(tm), sc, rc))
