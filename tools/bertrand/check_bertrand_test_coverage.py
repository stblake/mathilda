#!/usr/bin/env python3
"""check_bertrand_test_coverage.py -- every routine of the Bertrand package
(each `name::usage` in src/internal/bertrand/*.m) has a direct unit test: its
name occurs as a whole word, outside a comment, in one of tests/test_bertrand_*.c.

Assert-empty, with an EXEMPT list (one-line reason each); a stale EXEMPT entry
(now tested, or gone) fails too.  Usage: python3 tools/bertrand/check_bertrand_test_coverage.py
"""
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

EXEMPT = {
    # name: reason
    "btIntegrate": "the body of BertrandIntegrate, which every end-to-end test calls",
    "btScopeCheck": "exercised through the decline cases of test_bertrand_integrate.c (BT_DECLINE)",
    "btPresent": "presentation step of btIntegrate; its effect is pinned by the exact-answer TR_EQ checks",
    "btEIQVerdict": "the body of Bertrand`ElementaryIntegralQ, tested by name",
    "btOrbitResidual": "the residual of btOrbitLogPart, which the orbit tests call",
    "btOrbitTerm": "the presentation of an orbit term, pinned by the end-to-end Q(Sqrt[2]) / Q(Sqrt[3]) cases",
    "btResidueFieldTower": "reached from btResidueFieldOver for irrational residues over Q(theta) (B5 cases, end to end)",
    "btRender": "presentation of field elements, pinned by the exact-answer TR_EQ checks",
    "btRenderNumber": "presentation of field elements, pinned by the exact-answer TR_EQ checks",
    "btAssemble": "assembly of btCore's result, exercised by every end-to-end antiderivative",
    "btPullBack": "the even-degree pull-back, exercised by every even-degree end-to-end case",
    "btCore": "the per-curve driver of btIntegrate, exercised by every end-to-end case",
    "btLogTerms": "the log terms of the Q-basis construction, exercised by every elementary end-to-end case",
    "btLogDerivative": "inside btResidual / btOrbitResidual",
    "btImage": "inside btGoodPrimeData, tested directly",
    "btLC": "a one-line helper of the field layer",
}


def strip_c_comments(src):
    src = re.sub(r"/\*.*?\*/", " ", src, flags=re.S)
    return re.sub(r"//[^\n]*", " ", src)


def main():
    names = set()
    for path in sorted(glob.glob(os.path.join(ROOT, "src", "internal", "bertrand", "*.m"))):
        names |= set(re.findall(r"^(\w+)::usage", open(path).read(), flags=re.M))
    names.discard("BertrandIntegrate")
    tests = " ".join(strip_c_comments(open(p).read())
                     for p in glob.glob(os.path.join(ROOT, "tests", "test_bertrand_*.c")))
    tests += " " + open(os.path.join(ROOT, "tests", "bertrand_test_utils.h")).read()
    missing = sorted(n for n in names if n not in EXEMPT and not re.search(r"\b" + n + r"\b", tests))
    stale = sorted(n for n in EXEMPT if n not in names or re.search(r"\b" + n + r"\b", tests))
    for n in missing:
        print(f"UNTESTED: {n} (add a unit test in tests/test_bertrand_*.c, or an EXEMPT entry with a reason)")
    for n in stale:
        print(f"STALE EXEMPT: {n}")
    print(f"{len(names)} routines, {len(names) - len(missing)} covered or exempt")
    return 1 if (missing or stale) else 0


if __name__ == "__main__":
    sys.exit(main())
