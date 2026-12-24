#!/usr/bin/env python3
"""tools/laurent/compare.py -- join Mathilda's Algorithm L runs with the sympy reference.

    python3 tools/laurent/compare.py tests/data/laurent/reference_sympy.json

The reference file is the sympy reference implementation's run_suites.py output on
tests/data/laurent (status and time per integrand, 2026-12-24, this machine);
the Mathilda side is tests/data/laurent/mathilda_<suite>.tsv (tools/laurent/run_suites.m).
Prints, per suite, the solved counts, the median/mean/max times (the reference's t
against Mathilda's "core" and "full"), and every integrand one side solves and the
other does not.  Exit status 1 if Mathilda solves fewer of either suite."""
import csv, json, statistics, sys

SOLVED = {'elementary'}


def main():
    ref = json.load(open(sys.argv[1]))
    worse = False
    for suite in ('comparisonIntegrands', 'mapleIntegrands'):
        rr = {r['i']: r for r in ref[suite + '.m']}
        mm = {int(r['id']): r for r in csv.DictReader(open('tests/data/laurent/mathilda_%s.tsv' % suite), delimiter='\t')}
        n = len(mm)
        rs = sum(1 for r in rr.values() if r['status'] in SOLVED)
        ms = sum(1 for r in mm.values() if r['status'] in SOLVED and r['verified'] == 'True')
        tr = [r['t'] for r in rr.values() if r['status'] != 'notform']
        tc = [float(r['core']) for r in mm.values()]
        tf = [float(r['full']) for r in mm.values()]
        print('%s (%d): reference %d, Mathilda %d (verified)' % (suite, n, rs, ms))
        for lab, t in (('reference', tr), ('Mathilda core', tc), ('Mathilda full', tf)):
            print('   %-14s median %.4f  mean %.4f  max %.3f' % (lab, statistics.median(t), statistics.mean(t), max(t)))
        for i in sorted(mm):
            a = rr.get(i, {}).get('status') in SOLVED
            b = mm[i]['status'] in SOLVED and mm[i]['verified'] == 'True'
            if a != b:
                print('   %s %4d  reference %-12s Mathilda %-10s verified=%s  %s' % (
                    'LOST' if a else 'GAIN', i, rr.get(i, {}).get('status'), mm[i]['status'],
                    mm[i]['verified'], rr.get(i, {}).get('integrand', '')[:90]))
        worse = worse or ms < rs
    sys.exit(1 if worse else 0)


if __name__ == '__main__':
    main()
