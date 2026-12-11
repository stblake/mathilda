#!/usr/bin/env python3
"""Export the GeneralisedGunther stress corpus into the repository.

Reads the reference results of the sympy implementation (stress_results.jsonl,
written by stress_corpus.py beside gunther.py in the author's research directory)
and writes tests/data/gunther_stress.jsonl: one record per problem, with the
integrand in Mathilda syntax and the reference's verdict, time and fibre data.

The export is deterministic: records keep the corpus order (field "id"), keys
are sorted, and only the reference's own data are copied.  Re-run it only when
the reference corpus changes:

    python3 tools/gunther/export_corpus.py /path/to/stress_results.jsonl
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'tests', 'data', 'gunther_stress.jsonl')


def msyntax(s):
    """sympy's str() of a rational function in x (and d) -> Mathilda input form."""
    return s.replace('**', '^')


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else None
    if not src or not os.path.exists(src):
        sys.exit('usage: export_corpus.py stress_results.jsonl')
    rows = [json.loads(l) for l in open(src)]
    rows.sort(key=lambda r: r['id'])
    with open(OUT, 'w') as out:
        for r in rows:
            n, m = r['n'], r['m']
            f, rad = msyntax(r['f']), msyntax(r['r'])
            rec = dict(
                id=r['id'], cls=r['cls'], n=n, m=m, f=f, r=rad,
                # the integrand the algorithm is given: f r^(-m/n)
                integrand='(%s)*((%s)^(-%d/%d))' % (f, rad, m, n),
                ref_status=r['status'], ref_time=r.get('time'),
            )
            for k in ('j', 'N', 'd', 'alg', 'Z', 'genus', 'certified', 'hermite', 'mobius',
                      'expectN', 'logs', 'special', 'note'):
                if k in r:
                    rec['ref_' + k] = r[k]
            out.write(json.dumps(rec, sort_keys=True) + '\n')
    print('wrote %d records to %s' % (len(rows), os.path.normpath(OUT)))


if __name__ == '__main__':
    main()
