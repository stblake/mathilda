#!/usr/bin/env python3
"""Print results/*.jsonl as markdown, every time as a ratio to grobx.

    python3 table.py results/raw.jsonl [more.jsonl ...] [--summary-only]

No absolute time is printed: the JSONL keeps the seconds (the ratios need
them), the tables show only `system / grobx`, as grobx.com's own page does.
A ratio below 1 is faster than grobx.  A run that did not finish shows its
status instead: `>limit` (timeout), `oom`, `fail` (error or unevaluated),
`WRONG` (a basis that differs from the reference), `n/a` (not run), and
`grobx >limit` / `grobx fail` where the reference itself did not finish.

Several files merge: a row's time is the best over all of them (the machine is
shared, so a re-run only adds samples); a finished run wins over a failed one.

Reference basis: grobx `checker=0` (exact) where it finished, else grobx's
default.  Means follow grobx.com: the geometric mean over the instances both
programs finished, and a PAR-2 mean that counts a timeout or memory-out as
twice the time limit and leaves out an instance both failed or either got
wrong or crashed on.  The `published` columns are the same ratios computed
from grobx.json (grobx.com's machine, grobx 0.202, Macaulay2 1.26.06), a
sanity check on the local ones; `grobx local/published` calibrates this
machine against theirs.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FIELDS = ((0, "Q"), (2, "GF(2)"), (65521, "GF(65521)"))
SETS = ("tuning", "holdout", "extra", "long", "verylong")
LOCAL = (("mathilda", "Mathilda"), ("grobx-exact", "grobx checker=0"),
         ("m2", "Macaulay2"), ("m2-f4", "Macaulay2 F4"))
PUB = (("Macaulay2", "Macaulay2 (pub.)"), ("Macaulay2 F4", "Macaulay2 F4 (pub.)"))


def load(files):
    merged = {}
    for fn in files:
        for line in open(fn):
            if not line.strip():
                continue
            r = json.loads(line)
            k = (r["id"], r["system"])
            m = merged.get(k)
            if m is None:
                merged[k] = r
                continue
            if r["status"] == "ok" and m["status"] == "ok" and m.get("digest") != r.get("digest"):
                r["unstable"] = m["unstable"] = True
            if r["status"] == "ok" and (m["status"] != "ok" or r["time"] < m["time"]):
                merged[k] = r
    by = {}
    for (i, s), r in merged.items():
        by.setdefault(i, {})[s] = r
    return by


def manifest():
    with open(os.path.join(HERE, "data", "instances.json")) as fh:
        return {e["id"]: e for e in json.load(fh)["instances"]}


def reference(rs):
    for s in ("grobx-exact", "grobx"):
        if s in rs and rs[s]["status"] == "ok":
            return rs[s]["digest"], s
    return None, None


def wrong(r, ref):
    return r is not None and r["status"] == "ok" and ref is not None and r.get("digest") != ref


def status_cell(r):
    if r is None:
        return "n/a"
    return {"TIMEOUT": ">limit", "OOM": "oom"}.get(r["status"], "fail")


def ratio_cell(a, b, ref):
    """a over b as a table cell (b is the reference column, usually grobx)."""
    if wrong(a, ref):
        return "**WRONG**"
    if a is None or a["status"] != "ok":
        return status_cell(a)
    if b is None or b["status"] != "ok":
        return "grobx " + status_cell(b)
    return fmt(max(a["time"], 1e-6) / max(b["time"], 1e-6))


def fmt(x):
    if x is None:
        return "—"
    return "%.3g" % x if x < 100 else "%.0f" % x


def gmean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


def pair(rs, a, b):
    """('fin'|'par'|None, ratio) for one instance, grobx.com's rules."""
    ra, rb = rs.get(a), rs.get(b)
    if ra is None or rb is None:
        return None, None
    ref, _ = reference(rs)
    if wrong(ra, ref) or wrong(rb, ref):
        return None, None
    ok_a, ok_b = ra["status"] == "ok", rb["status"] == "ok"
    if ok_a and ok_b:
        return "fin", max(ra["time"], 1e-6) / max(rb["time"], 1e-6)
    lim_ok = ("TIMEOUT", "OOM")
    if (ok_a or ra["status"] in lim_ok) and (ok_b or rb["status"] in lim_ok) and (ok_a or ok_b):
        lim = 2 * max(ra.get("timeout", 600), rb.get("timeout", 600))
        ta = max(ra["time"], 1e-6) if ok_a else lim
        tb = max(rb["time"], 1e-6) if ok_b else lim
        return "par", ta / tb
    return None, None


def means(sel, a, b="grobx"):
    fin, par = [], []
    for rs in sel:
        kind, x = pair(rs, a, b)
        if kind == "fin":
            fin.append(x)
        if kind:
            par.append(x)
    return gmean(fin), len(fin), gmean(par), len(par)


def pub_ratio(e, prog):
    pub = e.get("published", {})
    g, m = pub.get("grobx", {}).get("1"), pub.get(prog, {}).get("1")
    if g and m and g.get("seconds") and m.get("seconds"):
        return m["seconds"] / g["seconds"]
    return None


def mean_cell(sel, a):
    g, n, p, npar = means(sel, a)
    if not n and not npar:
        return "—"
    return "%s (%d) / %s (%d)" % (fmt(g), n, fmt(p), npar)


def main():
    files = [a for a in sys.argv[1:] if not a.startswith("--")]
    summary_only = "--summary-only" in sys.argv
    by = load(files)
    man = manifest()
    ids = [i for i in by if i in man]
    present = {s for rs in by.values() for s in rs}
    local = [(s, n) for s, n in LOCAL if s in present]

    print("## Summary (grevlex; ratio to grobx's default mode, below 1 is faster)\n")
    print("Each cell: geometric mean over the instances both finished (n) / PAR-2 mean (n).\n")
    print("| field | instances | " + " | ".join(n + " / grobx" for _, n in local)
          + " | " + " | ".join(n + " / grobx" for _, n in PUB) + " | grobx local/published |")
    print("|---|---|" + "---|" * (len(local) + len(PUB) + 1))
    for p, name in FIELDS:
        sel_ids = [i for i in ids if man[i]["prime"] == p]
        if not sel_ids:
            continue
        sel = [by[i] for i in sel_ids]
        cells = [mean_cell(sel, s) for s, _ in local]
        for prog, _ in PUB:
            xs = [pub_ratio(man[i], prog) for i in sel_ids]
            xs = [x for x in xs if x]
            cells.append("%s (%d)" % (fmt(gmean(xs)), len(xs)) if xs else "—")
        cal = []
        for i in sel_ids:
            g = by[i].get("grobx")
            pg = man[i].get("published", {}).get("grobx", {}).get("1", {}).get("seconds")
            if g and g["status"] == "ok" and pg:
                cal.append(max(g["time"], 1e-6) / pg)
        cells.append("%s (%d)" % (fmt(gmean(cal)), len(cal)) if cal else "—")
        print("| %s | %d | %s |" % (name, len(sel), " | ".join(cells)))

    print("\n## Outcomes\n")
    print("| field | system | finished | agree | WRONG | >limit | oom | fail |")
    print("|---|---|---|---|---|---|---|---|")
    for p, name in FIELDS:
        for s, n in [("grobx", "grobx")] + local:
            st = dict(ok=0, agree=0, wrong=0, TIMEOUT=0, OOM=0, fail=0)
            for i in ids:
                if man[i]["prime"] != p or s not in by[i]:
                    continue
                r = by[i][s]
                ref, _ = reference(by[i])
                if r["status"] == "ok":
                    st["ok"] += 1
                    if ref is not None:
                        st["wrong" if r["digest"] != ref else "agree"] += 1
                elif r["status"] in ("TIMEOUT", "OOM"):
                    st[r["status"]] += 1
                else:
                    st["fail"] += 1
            if sum(st.values()):
                print("| %s | %s | %d | %d | %d | %d | %d | %d |" % (
                    name, n, st["ok"], st["agree"], st["wrong"], st["TIMEOUT"], st["OOM"], st["fail"]))

    print("\n## Disagreements\n")
    k = 0
    for i in sorted(ids):
        rs = by[i]
        ref, rsys = reference(rs)
        for s, r in sorted(rs.items()):
            if wrong(r, ref):
                k += 1
                print("- **%s**: %s's basis (%s elements) differs from %s's (%s elements)"
                      % (i, s, r.get("basis_len"), rsys, rs[rsys].get("basis_len")))
            if r.get("unstable"):
                k += 1
                print("- %s: %s returned different bases on different runs" % (i, s))
    if not k:
        print("None: every finished basis equals the reference.")

    print("\n## Failures other than timeouts\n")
    k = 0
    for i in sorted(ids):
        for s, r in sorted(by[i].items()):
            if r["status"] not in ("ok", "TIMEOUT"):
                k += 1
                print("- %s, %s (%s vars, p = %d): %s %s" % (
                    i, s, man[i].get("nvars"), man[i]["prime"], r["status"], r.get("msg", "")))
    if not k:
        print("None.")

    print("\n## By family (finished geometric mean (n) / PAR-2 (n))\n")
    print("| field | family | instances | " + " | ".join(n + " / grobx" for _, n in local) + " |")
    print("|---|---|---|" + "---|" * len(local))
    for p, name in FIELDS:
        fams = sorted({man[i]["family"] for i in ids if man[i]["prime"] == p})
        for f in fams:
            sel = [by[i] for i in ids if man[i]["prime"] == p and man[i]["family"] == f]
            print("| %s | %s | %d | %s |" % (name, f, len(sel),
                                            " | ".join(mean_cell(sel, s) for s, _ in local)))
    if summary_only:
        return

    for p, name in FIELDS:
        for cset in SETS:
            sel = sorted((i for i in ids if man[i]["prime"] == p and man[i]["set"] == cset),
                         key=lambda i: (man[i]["family"], i))
            if not sel:
                continue
            print("\n### %s, grevlex, %s set\n" % (name, cset))
            cols = ["instance", "vars", "basis"] + [n + " / grobx" for _, n in local] \
                + [n + " / grobx" for _, n in PUB]
            print("| " + " | ".join(cols) + " |")
            print("|" + "---|" * len(cols))
            for i in sel:
                rs = by[i]
                ref, _ = reference(rs)
                g = rs.get("grobx")
                bl = next((r.get("basis_len") for r in (rs.get("grobx-exact"), g, rs.get("mathilda"))
                           if r and r.get("basis_len")), "—")
                c = [i, str(man[i].get("nvars", "—")), str(bl)]
                for s, _ in local:
                    if (s == "grobx-exact" and p) or (s == "m2-f4" and not p):
                        c.append("—")
                    else:
                        c.append(ratio_cell(rs.get(s), g, ref))
                for prog, _ in PUB:
                    c.append(fmt(pub_ratio(man[i], prog)))
                print("| " + " | ".join(c) + " |")


if __name__ == "__main__":
    main()
