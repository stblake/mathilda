#!/usr/bin/env python3
"""Stress harness for Integrate's Method -> "GeneralisedGunther".

Runs every problem of tests/data/gunther_stress.jsonl (the 333-problem corpus of
the Guenther paper, Appendix A, exported by export_corpus.py) through the
binary, one process per problem, at most -j processes at a time, each under a
wall-clock limit and an RSS watchdog, and compares with the sympy reference.

Per problem:
  * every class but "elliptic": GeneralisedGunther`GuntherIntegrate[f, x] (the
    reduction and its exact verification, timed as "time": the quantity compared
    with the reference) then GuntherPresent (the shared presentation pass, timed
    separately as "present_time"), as Integrate`GeneralisedGunther runs them;
  * "elliptic": GeneralisedGunther`GuntherElliptic[f, r, x] (Section 7).
Every answer is checked again here, independently of the method: exactly
(PossibleZeroQ[D[F, x] - f], GuntherVerify) and numerically (|F' - f| at two
complex points, 30 digits).  An answer failing either is WRONG.

Output: a JSONL of results (--out) and a summary on stdout: status agreement
with the reference, verified answers, wrong answers, the time ratio and the
answer form (RootSum count, I-free, ArcTan/ArcTanh/Log).

    python3 tools/gunther/gunther_stress.py [-j 4] [--timeout 40] [--ids 0-49]
"""
import argparse
import json
import os
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
CORPUS = os.path.join(ROOT, 'tests', 'data', 'gunther_stress.jsonl')
BINARY = os.path.join(ROOT, 'Mathilda')

SCRIPT = r'''
LoadModule["gunther/GeneralisedGunther.m"];
LoadModule["trager/Trager.m"];
f = %(integrand)s;
t0 = AbsoluteTime[];
F = TimeConstrained[%(call)s, %(budget)s, "TIMEOUT"];
t1 = AbsoluteTime[] - t0;
t0 = AbsoluteTime[];
If[%(present)s && !AtomQ[F], F = TimeConstrained[GeneralisedGunther`GuntherPresent[f, F, x], 6, F]];
t2 = AbsoluteTime[] - t0;
(* the derivative of an answer that may carry CarlsonRF[x - e1, x - e2, x - e3]: the *)
(* core has no derivative rule for it, so each such term is a function H_k[x] with *)
(* H_k' = -1/(2 Sqrt[x - e1] Sqrt[x - e2] Sqrt[x - e3]) (DLMF 19.16.1 under the     *)
(* common shift) and H_k itself a free symbol h_k (exact check: the identity must    *)
(* hold for every h_k) or its numerical value (numerical check).                   *)
rfD[e_, exact_] := Module[{rfs = Union[Cases[e, _CarlsonRF, {0, Infinity}]], hs, e1, d},
  hs = Table[Unique["rfH"], {Length[rfs]}];
  e1 = e /. Thread[rfs -> (#[x] & /@ hs)];
  d = D[e1, x];
  d /. Flatten[Table[{Derivative[1][hs[[k]]][x] -> -D[rfs[[k, 1]], x]/(2 Sqrt[rfs[[k, 1]]] Sqrt[rfs[[k, 2]]] Sqrt[rfs[[k, 3]]]),
                      hs[[k]][x] -> If[exact, Unique["rfh"], rfs[[k]]]}, {k, Length[rfs]}]]];
ok = If[F === "TIMEOUT", "timeout", If[AtomQ[F] || !FreeQ[F, $Failed | Integrate`GeneralisedGunther], "no",
  Module[{cl = F /. Inactive[Integrate][__] -> 0, ia = Total[Cases[F, Inactive[Integrate][g_, x] :> g, {0, Infinity}]], ex, nm},
    ex = TrueQ[Quiet[TimeConstrained[PossibleZeroQ[rfD[cl, True] + ia - f, Assumptions -> Element[x, Complexes]], 60, False]]];
    nm = Quiet[Max[Abs[N[(rfD[cl, False] + ia - f) /. x -> #, 30]] & /@ {37/100 + 61/100 I, -13/10 + 9/20 I}]];
    If[ex, "ok", "WRONG"] <> "|" <> ToString[CForm[N[nm]]]]]];
Print["GUNTHER-RESULT\t", ok, "\t", CForm[t1], "\t", Count[F, _RootSum, {0, Infinity}], "\t",
  If[FreeQ[F, Complex], 1, 0], "\t", Count[F, _ArcTan, {0, Infinity}], "\t", Count[F, _ArcTanh, {0, Infinity}], "\t",
  Count[F, _Log, {0, Infinity}], "\t", Count[F, _CarlsonRF, {0, Infinity}], "\t", Count[F, _Inactive, {0, Infinity}], "\t",
  LeafCount[F], "\t", CForm[t2]];
'''


def rss_kb(pid):
    try:
        out = subprocess.run(['ps', '-o', 'rss=', '-p', str(pid)], capture_output=True, text=True).stdout.strip()
        return int(out) if out else 0
    except Exception:
        return 0


def run_one(rec, timeout, budget, rss_limit_kb, keep):
    if rec['cls'] == 'elliptic':
        call = 'GeneralisedGunther`GuntherElliptic[%s, %s, x]' % (rec['f'], rec['r'])
        present = 'False'
    else:
        call = 'GeneralisedGunther`GuntherIntegrate[f, x]'
        present = 'True'
    src = SCRIPT % dict(integrand=rec['integrand'], call=call, budget=budget, present=present)
    fd, path = tempfile.mkstemp(suffix='.m', dir=keep)
    with os.fdopen(fd, 'w') as fh:
        fh.write(src)
    t0 = time.time()
    proc = subprocess.Popen([BINARY, '-file', path], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    killed = [None]

    def watchdog():
        while proc.poll() is None:
            if time.time() - t0 > timeout:
                killed[0] = 'timeout'; proc.kill(); return
            if rss_kb(proc.pid) > rss_limit_kb:
                killed[0] = 'memory'; proc.kill(); return
            time.sleep(0.5)
    th = threading.Thread(target=watchdog, daemon=True); th.start()
    out, _ = proc.communicate()
    th.join()
    wall = time.time() - t0
    os.unlink(path)
    res = dict(id=rec['id'], cls=rec['cls'], wall=round(wall, 2), ref_status=rec['ref_status'], ref_time=rec.get('ref_time'))
    line = [l for l in out.splitlines() if l.startswith('GUNTHER-RESULT')]
    if killed[0]:
        res['status'] = killed[0]
    elif not line:
        res['status'] = 'error'; res['msg'] = out[-300:]
    else:
        p = line[-1].split('\t')
        st = p[1].split('|')
        res.update(status=st[0], numerr=st[1] if len(st) > 1 else None, time=float(p[2]),
                   rootsums=int(p[3]), real=p[4] == '1', arctan=int(p[5]), arctanh=int(p[6]), logs=int(p[7]),
                   carlson=int(p[8]), inactive=int(p[9]), leaves=int(p[10]), present_time=float(p[11]))
        if res['status'] == 'ok':
            try:
                if float(res['numerr']) > 1e-12:
                    res['status'] = 'WRONG'
            except (TypeError, ValueError):
                pass
    return res


def parse_ids(s, n):
    if not s:
        return set(range(n))
    out = set()
    for part in s.split(','):
        if '-' in part:
            a, b = part.split('-'); out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(part))
    return out


def summary(results):
    def by(cls_filter):
        return [r for r in results if cls_filter(r)]
    print('%-11s %5s %5s %5s %5s %6s %6s %8s %8s %6s %5s' % ('class', 'probs', 'ok', 'no', 'TO', 'WRONG', 'refok', 'med t', 'med ref', 'RSum', 'real'))
    classes = sorted(set(r['cls'] for r in results))
    for c in classes + ['ALL']:
        R = by(lambda r: c == 'ALL' or r['cls'] == c)
        ok = [r for r in R if r['status'] == 'ok']
        ts = [r.get('time', r['wall']) for r in R if r['status'] in ('ok', 'no')]
        rts = [r['ref_time'] for r in R if r.get('ref_time') is not None]
        print('%-11s %5d %5d %5d %5d %6d %6d %8.2f %8.2f %6d %5d' % (
            c, len(R), len(ok), sum(r['status'] == 'no' for r in R), sum(r['status'] in ('timeout', 'memory') for r in R),
            sum(r['status'] in ('WRONG', 'error') for r in R), sum(r['ref_status'] == 'ok' for r in R),
            statistics.median(ts) if ts else 0, statistics.median(rts) if rts else 0,
            sum(r.get('rootsums', 0) > 0 for r in ok), sum(r.get('real', False) and r.get('rootsums', 1) == 0 for r in ok)))
    pts = [r['present_time'] for r in results if r['status'] == 'ok' and 'present_time' in r]
    if pts:
        print('presentation pass: median %.2f s, max %.2f s' % (statistics.median(pts), max(pts)))
    agree = sum((r['status'] == 'ok') == (r['ref_status'] == 'ok') for r in results)
    print('status agreement with the reference: %d / %d' % (agree, len(results)))
    both = [r for r in results if r['status'] == 'ok' and r['ref_status'] == 'ok' and r.get('ref_time')]
    if both:
        ratios = [r['time'] / max(r['ref_time'], 0.01) for r in both]
        print('time ratio Mathilda/sympy on problems both solve: median %.2f, mean %.2f (n = %d)' % (
            statistics.median(ratios), statistics.mean(ratios), len(both)))
    print('ok here, not in the reference:', [r['id'] for r in results if r['status'] == 'ok' and r['ref_status'] != 'ok'])
    print('ok in the reference, not here:', [(r['id'], r['status']) for r in results if r['status'] != 'ok' and r['ref_status'] == 'ok'])
    print('WRONG / error:', [r['id'] for r in results if r['status'] in ('WRONG', 'error')])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-j', type=int, default=4)
    ap.add_argument('--timeout', type=float, default=150.0, help='wall seconds per problem (process)')
    ap.add_argument('--budget', type=float, default=40.0, help='wall seconds of the reduction (the reference had 40)')
    ap.add_argument('--rss-gb', type=float, default=4.0)
    ap.add_argument('--ids', default='')
    ap.add_argument('--out', default=os.path.join(ROOT, 'tools', 'gunther', 'stress_results_mathilda.jsonl'))
    ap.add_argument('--scratch', default=None)
    args = ap.parse_args()
    recs = [json.loads(l) for l in open(CORPUS)]
    ids = parse_ids(args.ids, len(recs))
    recs = [r for r in recs if r['id'] in ids]
    keep = args.scratch or tempfile.mkdtemp(prefix='gunther_stress_')
    results = []
    with ThreadPoolExecutor(max_workers=args.j) as ex:
        futs = [ex.submit(run_one, r, args.timeout, args.budget, int(args.rss_gb * 1024 * 1024), keep) for r in recs]
        for fu in futs:
            res = fu.result()
            results.append(res)
            print(json.dumps(res), flush=True)
    results.sort(key=lambda r: r['id'])
    with open(args.out, 'w') as fh:
        for r in results:
            fh.write(json.dumps(r, sort_keys=True) + '\n')
    summary(results)


if __name__ == '__main__':
    main()
