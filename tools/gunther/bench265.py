#!/usr/bin/env python3
"""Benchmark 265 (the GeneralisedGoursat stress corpora) through GeneralisedGunther.

Correctness mode: every case of benchmarks/265-goursat-stress/corpus.tsv is given
to GeneralisedGunther`GuntherIntegrate (the reduction and its exact verification,
timed), its answer re-verified here by PossibleZeroQ[D[F, x] - f] (60 s), and then
presented (GuntherPresent, 6 s, timed separately).  The result is set against the
last recorded benchmark run (benchmarks/265-goursat-stress/results/<date>.json:
Mathilda:GeneralisedGoursat and Mathilda:Trager): which cases each method answers,
which only GeneralisedGunther answers, and how fast.

Cases run in batches of --batch per process (each case under TimeConstrained and
MemoryConstrained), at most -j processes at a time, each under an RSS watchdog;
a batch that dies is re-run one case per process.

    python3 tools/gunther/bench265.py [-j 4] [--timeout 30] [--ids-regex s7]
"""
import argparse
import json
import os
import re
import statistics
import subprocess
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
BENCH = os.path.join(ROOT, 'benchmarks', '265-goursat-stress')
BINARY = os.path.join(ROOT, 'Mathilda')

HEAD = r'''
LoadModule["gunther/GeneralisedGunther.m"];
LoadModule["trager/Trager.m"];
guRun[id_String, f_, tmo_] := Module[{t0, F, t1, ok, t2, P},
  t0 = AbsoluteTime[];
  F = MemoryConstrained[TimeConstrained[GeneralisedGunther`GuntherIntegrate[f, x], tmo, "TIMEOUT"], 4*10^9, "MEMORY"];
  t1 = AbsoluteTime[] - t0;
  ok = Which[F === "TIMEOUT" || F === "MEMORY", F, AtomQ[F], "DECLINE",
    TrueQ[Quiet[TimeConstrained[PossibleZeroQ[D[F, x] - f, Assumptions -> Element[x, Complexes]], 60, False]]], "ELEM",
    True, "WRONG"];
  t0 = AbsoluteTime[];
  P = If[ok === "ELEM", TimeConstrained[GeneralisedGunther`GuntherPresent[f, F, x], 6, F], F];
  t2 = AbsoluteTime[] - t0;
  Print["BENCH-RESULT\t", id, "\t", ok, "\t", CForm[t1], "\t", CForm[t2], "\t",
    If[ok === "ELEM", Count[P, _RootSum, {0, Infinity}], -1], "\t", If[ok === "ELEM" && FreeQ[P, Complex], 1, 0], "\t",
    If[ok === "ELEM", LeafCount[P], -1]]];
'''


def load_cases():
    out = []
    for line in open(os.path.join(BENCH, 'corpus.tsv')):
        p = line.rstrip('\n').split('\t')
        if p[0] != 'CASE':
            continue
        out.append(dict(id=p[1], family=p[3], expect=p[4], f=p[5]))
    return out


def rss_kb(pid):
    try:
        s = subprocess.run(['ps', '-o', 'rss=', '-p', str(pid)], capture_output=True, text=True).stdout.strip()
        return int(s) if s else 0
    except Exception:
        return 0


def run_batch(cases, tmo, rss_limit_kb, scratch):
    src = HEAD + ''.join('guRun["%s", %s, %s];\n' % (c['id'], c['f'], tmo) for c in cases)
    fd, path = tempfile.mkstemp(suffix='.m', dir=scratch)
    with os.fdopen(fd, 'w') as fh:
        fh.write(src)
    t0 = time.time()
    limit = len(cases) * (tmo + 80) + 30
    proc = subprocess.Popen([BINARY, '-file', path], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    killed = [None]

    def watchdog():
        while proc.poll() is None:
            if time.time() - t0 > limit:
                killed[0] = 'TIMEOUT'; proc.kill(); return
            if rss_kb(proc.pid) > rss_limit_kb:
                killed[0] = 'MEMORY'; proc.kill(); return
            time.sleep(0.5)
    th = threading.Thread(target=watchdog, daemon=True); th.start()
    out, _ = proc.communicate()
    th.join()
    os.unlink(path)
    res = {}
    for l in out.splitlines():
        if l.startswith('BENCH-RESULT'):
            p = l.split('\t')
            res[p[1]] = dict(status=p[2], time=float(p[3]), present=float(p[4]), rootsums=int(p[5]),
                             real=p[6] == '1', leaves=int(p[7]))
    missing = [c for c in cases if c['id'] not in res]
    return res, missing, killed[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-j', type=int, default=4)
    ap.add_argument('--timeout', type=float, default=30.0)
    ap.add_argument('--batch', type=int, default=10)
    ap.add_argument('--rss-gb', type=float, default=6.0)
    ap.add_argument('--ids-regex', default='')
    ap.add_argument('--reference', default=os.path.join(BENCH, 'results', '2026-12-08.json'))
    ap.add_argument('--out', default=os.path.join(HERE, 'bench265_gunther.jsonl'))
    ap.add_argument('--scratch', default=None)
    a = ap.parse_args()
    cases = load_cases()
    if a.ids_regex:
        cases = [c for c in cases if re.search(a.ids_regex, c['id'])]
    scratch = a.scratch or tempfile.mkdtemp(prefix='gunther265_')
    rss = int(a.rss_gb * 1024 * 1024)
    batches = [cases[i:i + a.batch] for i in range(0, len(cases), a.batch)]
    results = {}

    def job(b):
        res, missing, killed = run_batch(b, a.timeout, rss, scratch)
        for c in missing:   # re-run alone
            r1, m1, k1 = run_batch([c], a.timeout, rss, scratch)
            res.update(r1)
            if m1:
                res[c['id']] = dict(status=k1 or 'ERROR', time=a.timeout, present=0, rootsums=-1, real=False, leaves=-1)
        return res
    with ThreadPoolExecutor(max_workers=a.j) as ex:
        for res in ex.map(job, batches):
            results.update(res)
            for k, v in res.items():
                print(json.dumps(dict(id=k, **v)), flush=True)
    with open(a.out, 'w') as fh:
        for c in cases:
            fh.write(json.dumps(dict(id=c['id'], family=c['family'], expect=c['expect'], **results[c['id']]), sort_keys=True) + '\n')
    report(cases, results, a.reference)


def report(cases, results, refpath):
    ref = {}
    if os.path.exists(refpath):
        for row in json.load(open(refpath))['rows']:
            ref[row['id']] = row
    gu = {c['id'] for c in cases if results[c['id']]['status'] == 'ELEM'}
    wrong = [c['id'] for c in cases if results[c['id']]['status'] == 'WRONG']
    print('GeneralisedGunther: %d of %d cases answered (verified), %d WRONG, %d timeouts' % (
        len(gu), len(cases), len(wrong), sum(results[c['id']]['status'] in ('TIMEOUT', 'MEMORY') for c in cases)))
    for lab in ('Mathilda:GeneralisedGoursat', 'Mathilda:Trager'):
        el = {i for i, r in ref.items() if r['runs'].get(lab) in ('ELEM',) and i in results}
        both = gu & el
        tg = [results[i]['time'] for i in both]
        to = [ref[i]['raw'][lab]['time'] for i in both if ref[i]['raw'].get(lab, {}).get('time') is not None]
        print('%s: %d ELEM; GeneralisedGunther answers %d of them (median %.2f s vs %.2f s); %d only by GeneralisedGunther' % (
            lab, len(el), len(both), statistics.median(tg) if tg else 0, statistics.median(to) if to else 0, len(gu - el)))
    dec = [results[c['id']]['time'] for c in cases if results[c['id']]['status'] == 'DECLINE']
    if dec:
        print('declines: %d, median %.2f s, 90th pct %.2f s, max %.2f s' % (
            len(dec), statistics.median(dec), sorted(dec)[int(0.9 * len(dec))], max(dec)))
    ok = [results[i] for i in gu]
    if ok:
        print('answers: %d without RootSum and I-free, %d with a RootSum; presentation median %.2f s' % (
            sum(r['rootsums'] == 0 and r['real'] for r in ok), sum(r['rootsums'] > 0 for r in ok),
            statistics.median([r['present'] for r in ok])))
    print('WRONG:', wrong)


if __name__ == '__main__':
    main()
