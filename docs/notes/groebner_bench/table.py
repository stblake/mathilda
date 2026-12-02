#!/usr/bin/env python3
"""The review's table from msolve.txt, mathilda_before.txt, mathilda_after.txt.
Usage: table.py DIR  (prints Markdown)."""
import os
import sys


def load(path):
    d = {}
    if not os.path.exists(path):
        return d
    for line in open(path):
        w = line.split()
        if len(w) < 4:
            continue
        if w[2] in ("gb", "solve"):                     # msolve: case dom mode t
            d[(w[0], w[1], w[2])] = w[3]
        else:                                            # case dom ord method t [n]
            d[(w[0], w[1], w[2], w[3])] = w[4] if len(w) > 4 else "?"
    return d


def cell(d, k):
    v = d.get(k)
    if v is None:
        return "—"
    if v == "FAIL(152)":                                 # SIGXCPU: the 60 s CPU cap
        return "> 60"
    return {"TIMEOUT": "> 60", "HANG": "hang"}.get(v, v)


def main():
    root = sys.argv[1]
    ms = load(os.path.join(root, "msolve.txt"))
    be = load(os.path.join(root, "mathilda_before.txt"))
    af = load(os.path.join(root, "mathilda_after.txt"))
    cases = []
    for k in list(be) + list(af):
        if k[0] not in cases:
            cases.append(k[0])
    print("| case | msolve GF(p) DRL | before | after | F4 | F5 | Lex GF(p) before | after "
          "| msolve Q solve | Q DRL before | after | Q Lex before | after |")
    print("|---" * 13 + "|")
    for c in cases:
        row = [c, cell(ms, (c, "p", "gb")),
               cell(be, (c, "p", "drl", "Automatic")), cell(af, (c, "p", "drl", "Automatic")),
               cell(af, (c, "p", "drl", "F4")), cell(af, (c, "p", "drl", "F5")),
               cell(be, (c, "p", "lex", "Automatic")), cell(af, (c, "p", "lex", "Automatic")),
               cell(ms, (c, "q", "solve")),
               cell(be, (c, "q", "drl", "Automatic")), cell(af, (c, "q", "drl", "Automatic")),
               cell(be, (c, "q", "lex", "Automatic")), cell(af, (c, "q", "lex", "Automatic"))]
        print("| " + " | ".join(row) + " |")


if __name__ == "__main__":
    main()
