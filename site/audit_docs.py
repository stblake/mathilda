#!/usr/bin/env python3
"""Audit the reference documentation of every builtin against the binary.

``coverage_report.py`` asks whether the hand-written files exist. This asks
whether a page is *enough*, and takes the list of builtins and their options
from the running system instead of from the pages:

  nopage    a System symbol with a docstring and no reference page
  nodoc     a System symbol that has a builtin or rules and no docstring
  overlay   no worked examples and notes   (site/overlays/<Name>.md)
  impl      no implementation note         (site/impl/<Name>.md)
  thin      an implementation note under MIN_IMPL words
  examples  fewer verified examples than the page's kind needs
  options   an option in Options[f] that the page never mentions

Constants, options and other symbols that are not functions need fewer
examples (MIN_SYMBOL) than functions do (MIN_FUNCTION).

Usage:
  python3 site/audit_docs.py                 # totals, per category
  python3 site/audit_docs.py <category>      # every gap in one category
  python3 site/audit_docs.py --json FILE     # all gaps, machine readable
Honours $MATHILDA_BIN. Run it after `make docs`: it reads the generated pages.
"""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import generate  # noqa: E402

SITE = Path(__file__).resolve().parent
DOC = SITE / "docs" / "documentation"
MIN_FUNCTION, MIN_SYMBOL, MIN_IMPL = 5, 2, 60


def words(path):
    return len(path.read_text(errors="replace").split()) if path.exists() else 0


def ask(exprs, chunk=400):
    """Evaluate `exprs`, a fresh session per chunk."""
    out = []
    for i in range(0, len(exprs), chunk):
        part = exprs[i:i + chunk]
        res = generate.run_session_sandboxed(part, timeout=300)
        if res is None:
            sys.exit("audit_docs: the binary timed out")
        out += res[0]
    return out


def system_names():
    got = ask(['StringJoin[Riffle[Names["System`*"], " "]]'])[0]
    return [n.split("`")[-1] for n in got.strip('"').split()]


def audit():
    pages = {p.stem: p for p in DOC.glob("*/*.md")
             if p.name != "index.md" and p.parent.name != "flint"}
    names = sorted(set(system_names()) | set(pages))
    q = []
    for n in names:
        q.append('StringQ[%s::usage]' % n)
        q.append('StringJoin[Riffle[Map[ToString[First[#]] &, '
                 'Quiet[Options[%s]]], " "]]' % n)
        q.append('Attributes[%s]' % n)
    ans = ask(q)
    gaps = {}
    for i, n in enumerate(names):
        usage, opts, attrs = (a.strip() for a in ans[3 * i:3 * i + 3])
        if n not in pages:
            if usage == "True":
                gaps[n] = {"category": "(none)", "nopage": True}
            elif "Protected" in attrs:
                gaps[n] = {"category": "(none)", "nodoc": True}
            continue
        text = pages[n].read_text(errors="replace")
        g = {}
        if not (SITE / "overlays" / f"{n}.md").exists():
            g["overlay"] = True
        k = words(SITE / "impl" / f"{n}.md")
        if k == 0:
            g["impl"] = True
        elif k < MIN_IMPL:
            g["thin"] = k
        ex = len(re.findall(r"^In\[\d+\]:=", text, re.M))
        called = re.search(re.escape(n) + r"\[", text) is not None
        if ex < (MIN_FUNCTION if called else MIN_SYMBOL):
            g["examples"] = ex
        missing = [o for o in opts.strip('"').split()
                   if re.fullmatch(r"[$\w`]+", o)
                   and not re.search(r"(?<!\w)%s(?!\w)"
                                     % re.escape(o.split("`")[-1]), text)]
        if missing:
            g["options"] = missing
        if g:
            gaps[n] = {"category": pages[n].parent.name, **g}
    return pages, gaps


def main():
    pages, gaps = audit()
    arg = sys.argv[1] if len(sys.argv) > 1 else None
    if arg == "--json":
        Path(sys.argv[2]).write_text(json.dumps(gaps, indent=1, sort_keys=True))
    elif arg:
        for n, g in sorted(gaps.items()):
            if g["category"] == arg:
                print(n, {k: v for k, v in g.items() if k != "category"})
        return
    kinds = ["nopage", "nodoc", "overlay", "impl", "thin", "examples", "options"]
    per = defaultdict(lambda: defaultdict(int))
    for g in gaps.values():
        for k in kinds:
            if k in g:
                per[g["category"]][k] += 1
                per["TOTAL"][k] += 1
        per[g["category"]]["any"] += 1
        per["TOTAL"]["any"] += 1
    print(f"{'category':<28}" + "".join(f"{k:>10}" for k in kinds + ["any"]))
    for c in sorted(per, key=lambda c: (c == "TOTAL", c)):
        print(f"{c:<28}" + "".join(f"{per[c][k]:>10}" for k in kinds + ["any"]))
    print(f"{len(pages)} pages, {len(gaps)} symbols with a gap")


if __name__ == "__main__":
    main()
