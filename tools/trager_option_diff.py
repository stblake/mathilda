#!/usr/bin/env python3
"""tools/trager_option_diff.py -- a differential test of Trager tragerOption routes.

Collects the integrands of the Trager test fixtures (tests/test_trager_*.c:
the arguments of TR_ANTIDERIV(..., "Trager") and of Trager`TragerIntegrate[f, x])
and integrates each one twice, in separate processes:

  new  the default settings
  old  the reference settings given by --old (default: the routes of the
       "Fast ideal and divisor arithmetic" work switched off,
       {"ReducedSpecClass" -> False, "DirectScalars" -> False,
        "ParamLinearSplit" -> False})

and compares the two results: SAME (identical expressions), BOTH-OK (both are
antiderivatives, checked by PossibleZeroQ, but written differently), VERDICT
(the verdicts differ: one elementary, the other not -- a soundness failure),
TIMEOUT (either side ran past --time seconds) or ERROR.  Every process gets an
RSS cap (--mem GB) and is killed with its children on breach.

  python3 tools/trager_option_diff.py [--jobs 3] [--time 60] [--filter REGEX]

Exit status 1 when any case is VERDICT or ERROR.  See docs/notes/TRAGER_PLAN.md,
"Fast ideal and divisor arithmetic: literature and design".
"""
import argparse, glob, os, re, signal, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OLD = '{"ReducedSpecClass" -> False, "DirectScalars" -> False, "ParamLinearSplit" -> False}'

PROG = r'''
f = ToExpression[Environment["TOD_F"]];
Quiet[Integrate[Sqrt[x^3 + 1]/(x - 2), x, Method -> "Trager"]];
Scan[(Trager`Private`tragerOption[#[[1]]] = #[[2]]) &, ToExpression[Environment["TOD_OPTS"]]];
r = TimeConstrained[Quiet[Trager`TragerIntegrate[f, x]], ToExpression[Environment["TOD_T"]], $Aborted];
v = Which[r === $Aborted, "TIMEOUT", ListQ[r], "LIST:" <> ToString[r[[1]], InputForm],
  TrueQ[Quiet[TimeConstrained[PossibleZeroQ[D[r, x] - f], 60, False]]], "OK", True, "UNVERIFIED"];
Print["TODRESULT ", v];
Print["TODEXPR ", ToString[If[ListQ[r], r[[1]], r], InputForm]];
'''


def balanced_arg(s, i):
    """the first argument of a call whose '[' is at s[i-1]: text up to the
    top-level comma"""
    depth, j = 0, i
    while j < len(s):
        c = s[j]
        if c in '[({':
            depth += 1
        elif c in '])}':
            if depth == 0:
                return None
            depth -= 1
        elif c == ',' and depth == 0:
            return s[i:j].strip()
        j += 1
    return None


def collect(files):
    cases = []
    for fn in files:
        txt = open(fn).read()
        # join adjacent C string literals so expressions split over lines read whole
        txt = re.sub(r'"\s*\n\s*"', '', txt)
        for m in re.finditer(r'TR_ANTIDERIV\("([^"]*)",\s*"Trager"\)', txt):
            cases.append(m.group(1))
        for m in re.finditer(r'TragerIntegrate\[', txt):
            a = balanced_arg(txt, m.end())
            if a and '"' not in a and '#' not in a and 'ctx' not in a:
                rest = txt[m.end() + len(a):m.end() + len(a) + 6]
                if re.match(r',\s*x\s*[\],]', rest):
                    cases.append(a.replace('\\"', '"'))
    seen, out = set(), []
    # a bare variable (the fixture's own Module local) or a printf template is
    # no integrand
    cases = [c for c in cases if '%' not in c and not re.fullmatch(r'[A-Za-z][A-Za-z0-9]*', c)]
    for c in cases:
        k = re.sub(r'\s+', '', c)
        if k not in seen:
            seen.add(k)
            out.append(c)
    return out


def run_one(binary, f, opts, tlim, mem):
    with tempfile.NamedTemporaryFile('w', suffix='.m', delete=False) as fh:
        fh.write(PROG)
        prog = fh.name
    env = dict(os.environ, TOD_F=f, TOD_OPTS=opts, TOD_T=str(tlim))
    t0 = time.time()
    p = subprocess.Popen([binary, '-file', prog], env=env, cwd=ROOT, stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=True, start_new_session=True)
    out, killed = '', None
    while p.poll() is None:
        time.sleep(0.5)
        rss = 0
        try:
            o = subprocess.run(['ps', '-o', 'rss=', '-g', str(p.pid)], capture_output=True, text=True).stdout
            rss = sum(int(v) for v in o.split()) * 1024
        except Exception:
            pass
        if rss > mem * 1e9 or time.time() - t0 > tlim + 120:
            killed = 'MEM' if rss > mem * 1e9 else 'WALL'
            os.killpg(p.pid, signal.SIGKILL)
            break
    out = p.communicate()[0] or ''
    os.unlink(prog)
    dt = time.time() - t0
    if killed:
        return 'TIMEOUT' if killed == 'WALL' else 'ERROR(mem)', '', dt
    res = re.search(r'^TODRESULT (.*)$', out, re.M)
    ex = re.search(r'^TODEXPR (.*)$', out, re.M)
    return (res.group(1) if res else 'ERROR'), (ex.group(1) if ex else ''), dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--binary', default=os.path.join(ROOT, 'Mathilda'))
    ap.add_argument('--old', default=OLD)
    ap.add_argument('--jobs', type=int, default=3)
    ap.add_argument('--time', type=float, default=60)
    ap.add_argument('--mem', type=float, default=6)
    ap.add_argument('--filter', default=None)
    ap.add_argument('files', nargs='*')
    a = ap.parse_args()
    files = a.files or sorted(glob.glob(os.path.join(ROOT, 'tests', 'test_trager_*.c')))
    cases = collect(files)
    if a.filter:
        cases = [c for c in cases if re.search(a.filter, c)]
    print(f'{len(cases)} integrands; old = {a.old}', flush=True)

    def job(f):
        n = run_one(a.binary, f, '{}', a.time, a.mem)
        o = run_one(a.binary, f, a.old, a.time, a.mem)
        if 'TIMEOUT' in (n[0], o[0]):
            cls = 'TIMEOUT'
        elif n[0].startswith('ERROR') or o[0].startswith('ERROR'):
            cls = 'ERROR'
        elif (n[0] == 'OK') != (o[0] == 'OK') or (n[0].startswith('LIST:') and o[0].startswith('LIST:') and n[0] != o[0]):
            cls = 'VERDICT' if 'UNVERIFIED' not in (n[0], o[0]) else 'ERROR'
        elif n[1] == o[1]:
            cls = 'SAME'
        else:
            cls = 'BOTH-OK'
        return cls, f, n, o

    counts = {}
    bad = 0
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        for cls, f, n, o in ex.map(job, cases):
            counts[cls] = counts.get(cls, 0) + 1
            if cls in ('VERDICT', 'ERROR'):
                bad += 1
            print(f'{cls:8s} new {n[0][:30]:30s} {n[2]:6.1f}s  old {o[0][:30]:30s} {o[2]:6.1f}s  {f[:90]}', flush=True)
    print('summary:', ', '.join(f'{k} {v}' for k, v in sorted(counts.items())))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
