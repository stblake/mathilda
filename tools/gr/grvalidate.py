#!/usr/bin/env python3
"""
grvalidate.py -- run the parameter-point validator of the definite G&R table
records (tools/gr/grvalidate.m) over every table file, in parallel.

Usage:
    python3 -I tools/gr/grvalidate.py [--table src/internal/GRTables] [-j 4]
        [--chunk 25] [--timeout 3600] [--mem-mb 3072] [--only id,id,...]
        [--rec-time 100] [--fix out.fix] > out.tsv

One ./Mathilda -file process per chunk of record ids, each capped in wall time
(--timeout, per chunk) and resident memory (--mem-mb): TimeConstrained cannot
interrupt one long GMP call, and a probe driver without an RSS cap once
reached 47 GB.  A chunk that is killed is re-run one record per process, so
one bad record cannot hide its neighbours.

Output (stdout): the @@V lines of grvalidate.m without the tag, one per record:
    id verdict adm agree disagree diverges complexval vnf inconc viol
    viol-expected viol-agrees first-problem
plus KILLED lines for a record whose process was killed.  A summary goes to
stderr; the exit status is 1 when any record is WRONG.

With --fix out.fix, every WRONG record is also re-validated under candidate
corrections (grvalidate.m, AUTOMATIC CORRECTION): out.fix gets
id<TAB>condition for each one corrected (a --cond-fix file for
tools/gr/build_table.py) and out.fix.wrong id<TAB>reason for the rest (a
--book-wrong file).

The checked-in result is tools/gr/audit/grvalidate.tsv.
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
VALIDATOR = os.path.join(ROOT, 'tools', 'gr', 'grvalidate.m')
FILES = ['DefHalfLine.m', 'DefWholeLine.m', 'DefUnit.m', 'DefTrig.m', 'DefOther.m']
ADD = re.compile(r'^GRTable`Private`add\["[^"]*", "([^"]+)", .*, \{([^{}]*)\}, Hold\[\{.*\}\]\];$')


def rss_mb(pid):
    try:
        out = subprocess.run(['ps', '-o', 'rss=', '-p', str(pid)],
                             capture_output=True, text=True).stdout.strip()
        return int(out) / 1024 if out else 0
    except (ValueError, OSError):
        return 0


def records(tdir):
    """(file, id) of every definite record with parameters"""
    out = []
    for fn in FILES:
        for line in open(os.path.join(tdir, fn)):
            m = ADD.match(line.strip())
            if m and m.group(2).strip():
                out.append((fn, m.group(1)))
    return out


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
        rows = [l.rstrip('\n') for l in outf if l.startswith('@@V\t') or l.startswith('@@F\t')]
    finally:
        os.unlink(path)
        outf.close()
    return rows, err


def script(tdir, chunk, fix, rec_time):
    files = sorted({fn for fn, _ in chunk})
    return ('gvDir = "%s";\ngvFiles = {%s};\ngvIds = {%s};\ngvFix = %s;\ngvRecTime = %d;\nGet["%s"];\n' % (
        os.path.abspath(tdir), ', '.join('"%s"' % f for f in files),
        ', '.join('"%s"' % i for _, i in chunk), 'True' if fix else 'False', rec_time, VALIDATOR))


def do_chunk(tdir, chunk, a):
    rows, err = run(script(tdir, chunk, bool(a.fix), a.rec_time), a.timeout, a.mem_mb)
    got = {r.split('\t')[1] for r in rows if r.startswith('@@V')}
    missing = [c for c in chunk if c[1] not in got]
    if err and missing and len(chunk) > 1:
        for c in missing:
            rows += do_chunk(tdir, [c], a)
    elif missing:
        rows += ['@@V\t%s\tKILLED\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t%s' % (c[1], err or 'no output')
                 for c in missing]
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--table', default=os.path.join(ROOT, 'src', 'internal', 'GRTables'))
    ap.add_argument('--chunk', type=int, default=25)
    ap.add_argument('-j', type=int, default=4)
    ap.add_argument('--timeout', type=float, default=3600)
    ap.add_argument('--mem-mb', type=float, default=3072)
    ap.add_argument('--only', default='', help='comma-separated record ids')
    ap.add_argument('--fix', default='', help='write automatic corrections here (and FILE.wrong)')
    ap.add_argument('--rec-time', type=int, default=100, help='seconds per record (TIMEOUT past it)')
    a = ap.parse_args()
    recs = records(a.table)
    if a.only:
        want = set(a.only.split(','))
        recs = [r for r in recs if r[1] in want]
    chunks = [recs[k:k + a.chunk] for k in range(0, len(recs), a.chunk)]
    verdicts = {}
    # corrections are written as they arrive, so a run that is stopped keeps
    # what it has found
    fh = open(a.fix, 'w') if a.fix else None
    fw = open(a.fix + '.wrong', 'w') if a.fix else None
    with ThreadPoolExecutor(max_workers=a.j) as ex:
        for rows in ex.map(lambda c: do_chunk(a.table, c, a), chunks):
            for r in rows:
                f = r.split('\t')
                if f[0] == '@@F':
                    if f[2] == 'NONE':
                        fw.write('%s\tgrvalidate: wrong at a point its conditions admit, '
                                 'no verified restriction\n' % f[1])
                    else:
                        fh.write('%s\t%s\n' % (f[1], f[2]))
                    fh.flush()
                    fw.flush()
                    continue
                print('\t'.join(f[1:]))
                verdicts[f[2]] = verdicts.get(f[2], 0) + 1
            sys.stdout.flush()
    if fh:
        fh.close()
        fw.close()
    print('grvalidate: %d parametric records; %s' % (
        len(recs), ', '.join('%s %d' % kv for kv in sorted(verdicts.items()))), file=sys.stderr)
    sys.exit(1 if verdicts.get('WRONG') else 0)


if __name__ == '__main__':
    main()
