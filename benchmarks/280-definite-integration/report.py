#!/usr/bin/env python3.11
"""report.py -- benchmark 280: tables from a run.py results file.

    PY=/usr/local/bin/python3.11; B=benchmarks/280-definite-integration
    $PY $B/report.py results/run.jsonl                 # markdown to stdout
    $PY $B/report.py results/run.jsonl --section wrong # one section only

Sections: counts (per verdict, family, difficulty), wrong, divergence, failures
(crash/timeout/memory), uneval (by family), slow (correct but > 10 s), form
(correct but LeafCount > 2x expected + 10), numeric.
"""
import argparse
import collections
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
VERDICTS = ["CORRECT", "CORRECT-COND", "WRONG", "WRONG-DIVERGENCE", "UNEVAL", "PARTIAL", "UNCHECKED",
            "NUMERIC", "TIMEOUT", "MEMORY", "CRASH"]
ABBR = {"CORRECT": "OK", "CORRECT-COND": "OK-C", "WRONG": "WRONG", "WRONG-DIVERGENCE": "W-DIV",
        "UNEVAL": "UNEV", "PARTIAL": "PART", "UNCHECKED": "UNCHK", "NUMERIC": "NUM", "TIMEOUT": "T/O",
        "MEMORY": "MEM", "CRASH": "CRASH"}


def load(path):
    rows = {}
    for line in open(path):
        if line.strip():
            r = json.loads(line)
            rows[r["id"]] = r
    return rows


def esc(s, n=None):
    s = (s or "").replace("|", "\\|").replace("\n", " ")
    if n and len(s) > n:
        s = s[: n - 1] + "…"
    return s


def counts(rows, key):
    groups = collections.OrderedDict()
    for r in rows.values():
        groups.setdefault(r.get(key, "?"), collections.Counter())[r["verdict"]] += 1
    cols = [v for v in VERDICTS if any(c[v] for c in groups.values())]
    out = [f"| {key} | n | " + " | ".join(ABBR[c] for c in cols) + " | correct % |",
           "|---|---|" + "---|" * len(cols) + "---|"]
    tot = collections.Counter()
    for g, c in groups.items():
        n = sum(c.values())
        tot.update(c)
        ok = c["CORRECT"] + c["CORRECT-COND"]
        out.append(f"| {g} | {n} | " + " | ".join(str(c[v]) for v in cols) + f" | {100 * ok / n:.0f} |")
    n = sum(tot.values())
    ok = tot["CORRECT"] + tot["CORRECT-COND"]
    out.append(f"| **all** | **{n}** | " + " | ".join(f"**{tot[v]}**" for v in cols) + f" | **{100 * ok / n:.0f}** |")
    return "\n".join(out)


def section_counts(rows):
    tot = collections.Counter(r["verdict"] for r in rows.values())
    head = ["| verdict | count |", "|---|---|"] + [f"| {v} | {tot[v]} |" for v in VERDICTS if tot[v]]
    return "\n".join(["### By verdict", "", *head, "", "### By family", "", counts(rows, "family"), "",
                      "### By difficulty", "", counts(rows, "difficulty")])


def table(rows, pred, cols):
    sel = [r for r in rows.values() if pred(r)]
    out = ["| " + " | ".join(c for c, _ in cols) + " |", "|" + "---|" * len(cols)]
    for r in sel:
        out.append("| " + " | ".join(esc(str(f(r))) for _, f in cols) + " |")
    return f"{len(sel)} cases\n\n" + "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--section")
    a = ap.parse_args()
    path = a.results if os.path.isabs(a.results) else os.path.join(HERE, a.results)
    rows = load(path)
    secs = collections.OrderedDict()
    secs["counts"] = section_counts(rows)
    secs["wrong"] = table(rows, lambda r: r["verdict"] == "WRONG", [
        ("id", lambda r: r["id"]), ("input", lambda r: f"`{r['expr']}`"), ("got", lambda r: f"`{esc(r.get('raw'), 300)}`"),
        ("expected", lambda r: f"`{r['expected']}`"),
        ("rel err (N / mpmath)", lambda r: "; ".join(f"{s.get('rel_N')!s:.8}/{s.get('rel_mp')!s:.8}" for s in r.get("samples", []))),
        ("note", lambda r: r.get("note", ""))])
    secs["divergence"] = table(rows, lambda r: r["verdict"] == "WRONG-DIVERGENCE", [
        ("id", lambda r: r["id"]), ("kind", lambda r: r["kind"]), ("input", lambda r: f"`{r['expr']}`"),
        ("got", lambda r: f"`{esc(r.get('raw'), 200)}`"), ("expected", lambda r: f"`{r['expected']}`"),
        ("note", lambda r: r.get("note", ""))])
    secs["failures"] = table(rows, lambda r: r["verdict"] in ("CRASH", "TIMEOUT", "MEMORY"), [
        ("id", lambda r: r["id"]), ("verdict", lambda r: r["verdict"]), ("input", lambda r: f"`{r['expr']}`"),
        ("peak MB", lambda r: r.get("peak_mb", "")), ("note", lambda r: r.get("note", ""))])
    secs["uneval"] = table(rows, lambda r: r["verdict"] in ("UNEVAL", "PARTIAL", "UNCHECKED"), [
        ("id", lambda r: r["id"]), ("verdict", lambda r: r["verdict"]), ("input", lambda r: f"`{r['expr']}`"),
        ("expected", lambda r: f"`{r['expected']}`"), ("time", lambda r: r.get("time_s", ""))])
    secs["slow"] = table(rows, lambda r: r["verdict"].startswith("CORRECT") and (r.get("time_s") or 0) > 10, [
        ("id", lambda r: r["id"]), ("time s", lambda r: r.get("time_s")), ("input", lambda r: f"`{r['expr']}`")])
    secs["form"] = table(rows, lambda r: r["verdict"].startswith("CORRECT") and r.get("unsimplified"), [
        ("id", lambda r: r["id"]), ("leaves (got/expected)", lambda r: "/".join(map(str, r.get("leaf", [])))),
        ("input", lambda r: f"`{r['expr']}`"), ("got", lambda r: f"`{esc(r.get('raw'), 200)}`"),
        ("expected", lambda r: f"`{r['expected']}`")])
    secs["numeric"] = table(rows, lambda r: r["verdict"] == "NUMERIC", [
        ("id", lambda r: r["id"]), ("input", lambda r: f"`{r['expr']}`"), ("got", lambda r: f"`{esc(r.get('raw'), 200)}`"),
        ("note", lambda r: r.get("note", ""))])
    for k, v in secs.items():
        if a.section and k != a.section:
            continue
        print(f"## {k}\n\n{v}\n")


if __name__ == "__main__":
    main()
