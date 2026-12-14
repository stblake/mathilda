#!/usr/bin/env python3.11
"""gen_corpus.py -- cases.py -> corpus.jsonl, the exact values evaluated with
mpmath at 50 digits (stored as 40-digit strings).  Needs mpmath only.

    /usr/local/bin/python3.11 benchmarks/275-nintegrate-piecewise/gen_corpus.py
"""
import json
import os
import re
import sys

import mpmath
from mpmath import mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cases import CASES  # noqa: E402

mp.dps = 50
NS = {k: getattr(mpmath, k) for k in dir(mpmath) if not k.startswith("_")}
NS["sum"] = sum


def main():
    with open(os.path.join(HERE, "corpus.jsonl"), "w") as fh:
        for cid, group, expr, exact in CASES:
            v = eval(exact, NS)  # noqa: S307 -- the checked-in case table
            m = re.search(r"WorkingPrecision -> (\d+)", expr)
            dim = len(re.findall(r"\{[a-z], [-\w/ ]+, [-\w/ ]+\}", expr))
            fh.write(json.dumps({"id": cid, "group": group, "expr": expr, "dim": dim,
                                 "wp": int(m.group(1)) if m else None, "exact": exact,
                                 "ref": mpmath.nstr(mpmath.mpf(v), 40)}) + "\n")
    print(f"{len(CASES)} cases")


if __name__ == "__main__":
    main()
