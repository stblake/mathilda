#!/usr/bin/env python3
"""
branchaudit.py -- the real-line derivative audit of the integral tables.

Usage:
    python3 -I tools/gr/branchaudit.py gr  [--chunk 40] [-j 3] > gr.tsv
    python3 -I tools/gr/branchaudit.py crc [--chunk 60] [-j 3] > crc.tsv
    python3 -I tools/gr/branchaudit.py grdef [--chunk 20] [-j 3] > grdef.tsv

Runs tools/gr/branchaudit.m over every indefinite G&R record
(src/internal/GRTables/Indefinite.m) or every case of
tests/CRCIntegralsCorpus.m, one chunk per ./Mathilda process.  Each answer is
checked by IntegralTableCheck`RealLineQ, the table's own run-time check:
D[F, x] == f at sample points on every real component of the integrand's real
domain (both signs of x, several periods).  See src/internal/IntegralTableCheck.m.

grdef checks the definite records of DefOther.m with a parameter end s and an
integrand free of s, which are antiderivatives in s: d/ds value = +-f(s) at
every sample point inside the record's own conditions (the declared domain of
that end).

Each child is capped in wall time (--timeout, per chunk) and resident memory
(--mem-mb): TimeConstrained cannot interrupt one long GMP call, and a probe
driver without an RSS cap once reached 47 GB.  A chunk that is killed is
re-run one item per process, so one bad record cannot hide its neighbours.

Output: one tab-separated line per record, id verdict ok-points detail
(verdicts PASS, FAIL, NODOMAIN, NOINST, UNEVAL, TIMEOUT, KILLED).
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = os.path.join(ROOT, 'Mathilda')
AUDIT = os.path.join(ROOT, 'tools', 'gr', 'branchaudit.m')
CORPUS = os.path.join(ROOT, 'tests', 'CRCIntegralsCorpus.m')
INDEF = os.path.join(ROOT, 'src', 'internal', 'GRTables', 'Indefinite.m')
DEFOTHER = os.path.join(ROOT, 'src', 'internal', 'GRTables', 'DefOther.m')


def rss_mb(pid):
    try:
        out = subprocess.run(['ps', '-o', 'rss=', '-p', str(pid)],
                             capture_output=True, text=True).stdout.strip()
        return int(out) / 1024 if out else 0
    except (ValueError, OSError):
        return 0


def run(script, timeout, mem_mb):
    fd, path = tempfile.mkstemp(suffix='.m')
    with os.fdopen(fd, 'w') as fh:
        fh.write(script)
    outf = tempfile.TemporaryFile('w+')
    try:
        p = subprocess.Popen([BIN, '-file', path], stdout=outf, stderr=subprocess.DEVNULL,
                             text=True, cwd=ROOT)
        t0, err = time.time(), None
        while p.poll() is None:
            if rss_mb(p.pid) > mem_mb:
                err = 'MEMCAP'
            elif time.time() - t0 > timeout:
                err = 'TIMEOUT'
            if err:
                p.kill()
                p.wait()
                break
            time.sleep(0.5)
        outf.seek(0)
        rows = [l[4:].rstrip('\n') for l in outf if l.startswith('@@B\t')]
    finally:
        os.unlink(path)
        outf.close()
    return rows, err


def prelude(mode):
    s = 'LoadModule["IntegralTableCheck.m"];\nGet["%s"];\n' % AUDIT
    if mode == 'gr':
        s += 'LoadModule["GRTable.m"];\nGRTable`Private`need["Indefinite.m"];\n'
    elif mode == 'grdef':
        s += 'LoadModule["GRTable.m"];\nGRTable`Private`need["DefOther.m"];\n'
    else:
        s += ('Quiet[Integrate[x^2, x, Method -> "CRCTable"]];\n'
              'baCases = Get["%s"];\n' % CORPUS)
    return s


def items(mode):
    if mode == 'gr':
        return re.findall(r'GRTable`Private`add\["[^"]*", "([^"]+)"', open(INDEF).read())
    if mode == 'grdef':
        # a record with a parameter end carries "p" for it in its dispatch key
        return re.findall(r'GRTable`Private`add\["D\|[^"|]*\|(?:p\|[^"|]*|[^"|]*\|p)", "([^"]+)"',
                          open(DEFOTHER).read())
    fd, path = tempfile.mkstemp(suffix='.m')
    with os.fdopen(fd, 'w') as fh:
        fh.write('Print["@@N\\t", Length[Get["%s"]]];\n' % CORPUS)
    try:
        p = subprocess.run([BIN, '-file', path], capture_output=True, text=True, cwd=ROOT)
    finally:
        os.unlink(path)
    n = int([l for l in p.stdout.splitlines() if l.startswith('@@N\t')][0].split('\t')[1])
    return list(range(1, n + 1))


def body(mode, chunk):
    if mode == 'gr':
        return 'baGR[{%s}];\n' % ', '.join('"%s"' % i for i in chunk)
    if mode == 'grdef':
        return 'baGRDef[{%s}];\n' % ', '.join('"%s"' % i for i in chunk)
    return 'baCRC[baCases, {%s}];\n' % ', '.join(str(i) for i in chunk)


def key(mode, i):
    return 'CRC%d' % i if mode == 'crc' else i


def do_chunk(mode, chunk, a):
    rows, err = run(prelude(mode) + body(mode, chunk), a.timeout, a.mem_mb)
    got = {r.split('\t', 1)[0] for r in rows}
    missing = [i for i in chunk if key(mode, i) not in got]
    if err and missing and len(chunk) > 1:
        for i in missing:
            rows += do_chunk(mode, [i], a)
    elif missing:
        rows += ['%s\tKILLED\t0\t%s' % (key(mode, i), err or 'no output') for i in missing]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['gr', 'grdef', 'crc'])
    ap.add_argument('--chunk', type=int, default=40)
    ap.add_argument('-j', type=int, default=3)
    ap.add_argument('--timeout', type=float, default=600)
    ap.add_argument('--mem-mb', type=float, default=2048)
    ap.add_argument('--only', default='', help='comma-separated ids (gr) or indices (crc)')
    a = ap.parse_args()
    its = items(a.mode)
    if a.only:
        want = set(a.only.split(','))
        its = [i for i in its if str(i) in want]
    chunks = [its[k:k + a.chunk] for k in range(0, len(its), a.chunk)]
    with ThreadPoolExecutor(max_workers=min(a.j, 4)) as ex:
        for rows in ex.map(lambda c: do_chunk(a.mode, c, a), chunks):
            for r in rows:
                print(r)
            sys.stdout.flush()


if __name__ == '__main__':
    main()
