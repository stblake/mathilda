#!/usr/bin/env python3
"""fricas.py -- run the corpus through FriCAS for comparison (not an oracle).

    python3 fricas.py [--engine DIR] [--filter REGEX] [--cat C] [--time 60] [--jobs 2]
                      [--out results.json] [--compare ../results/general.json]

The integrands are exported from corpus.m by Mathilda (FullForm) and written in
FriCAS syntax by tools/integration_shootout/translate.py.  Verdicts:
  ELEM         an elementary closed form (field "check": D(r, x) - f at
               x = 37/17 to 30 digits: ok | BAD | ? when FriCAS cannot evaluate)
  SPECIAL      a closed form with erf, Ei, li, dilog, elliptic functions, ...
  UNEVAL       an unevaluated integral: FriCAS's claim that there is none
  INCOMPLETE   its own "implementation incomplete" and other errors: no verdict
  TIMEOUT, MEMORY
"seconds" is the wall time minus the start-up time measured on an empty session.
"""
import argparse, json, os, re, shutil, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "tools" / "integration_shootout")]
import run, translate
FRICAS = os.environ.get("FRICAS") or shutil.which("fricas") or os.path.expanduser("~/.local/bin/fricas")
SPECIAL = re.compile(r"\b(erf|erfi|Ei|li|Si|Ci|Shi|Chi|dilog|polylog|fresnelS|fresnelC|ellipticE|ellipticF|ellipticPi|"
                     r"weierstrass\w*|lambertW|Gamma|hypergeometricF|kernel)\(")

def session(f):
    q = "" if f is None else f"""zf : Expression(Integer) := {f};
zr := integrate(zf, x);
ze := (if zr case List(Expression(Integer)) then first(zr) else zr)::Expression(Integer);
unparse(ze::InputForm)
complexNumeric(eval(D(ze, x) - zf, x = 37/17), 30)
"""
    return ")set messages autoload off\n)set messages type off\n)set output algebra on\n" + q + ")quit\n"

def go(f, cap, rss):
    out, st, secs, mb = run.capped([FRICAS, "-nosman"], "/tmp", None, cap, rss, stdin=session(f))
    return out.split("(1) ->", 1)[-1], st, secs, mb

def verdict(out, st):
    if st in ("TIMEOUT", "MEMORY"): return st, "", ""
    m = re.search(r'\(4\)\s*"(.*?)"\s*\(5\)', out, re.S)
    if not m:
        e = re.search(r">> Error detected within library code:\s*(.*)", out)
        return "INCOMPLETE", "", (e.group(1).strip() if e else out.strip()[-200:])
    s = re.sub(r"\n\s\s?", "", m.group(1))
    if "integral(" in s: return "UNEVAL", "", s[:300]
    c = re.search(r"\(5\)\s+(-?[\d_ .E+\-%i*]+)\n", out)
    ck = "?"
    if c:
        nums = [float(re.sub(r"[_ ]", "", t)) for t in re.findall(r"-?[\d_ ]+\.[\d_ ]*(?:E ?-?\d+)?|\d+", c.group(1).replace("%i", ""))]
        ck = "ok" if all(abs(v) < 1e-15 for v in nums) else "BAD"
    return ("SPECIAL" if SPECIAL.search(s) else "ELEM"), ck, s[:600]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default=str(HERE.parents[2])); ap.add_argument("--corpus", default=str(HERE.parent / "corpus.m"))
    ap.add_argument("--filter"); ap.add_argument("--cat"); ap.add_argument("--time", type=float, default=60); ap.add_argument("--rss", type=int, default=3000)
    ap.add_argument("--jobs", type=int, default=2); ap.add_argument("--out"); ap.add_argument("--compare"); ap.add_argument("--expr", nargs="*", help="integrands in FriCAS syntax")
    a = ap.parse_args()
    if a.expr:
        for e in a.expr:
            o, st, t, mb = go(e, a.time, a.rss); print(verdict(o, st), round(t, 2)); 
        return
    boot = min(go(None, 60, a.rss)[2] for _ in range(3))
    ver = re.search(r"Version: (.*)", run.capped([FRICAS, "-nosman"], "/tmp", None, 60, a.rss, stdin=")quit\n")[0]).group(1).strip()
    recs = run.select(run.export(a), a.filter, a.cat)
    ours = {r["id"]: r for r in json.load(open(a.compare))} if a.compare else {}
    def one(r):
        try: f = translate.emit(translate.parse(r["full"]), "fricas").replace("%i", "sqrt(-1)")
        except translate.Untranslatable as e: return {"id": r["id"], "expect": r["expect"], "verdict": "UNTRANSLATABLE", "check": "", "seconds": 0, "mb": 0, "detail": str(e)}
        o, st, t, mb = go(f, a.time, a.rss); v, ck, d = verdict(o, st)
        return {"id": r["id"], "expect": r["expect"], "verdict": v, "check": ck, "seconds": round(max(0, t - boot), 2), "mb": mb, "f": f, "detail": d}
    res = []
    with ThreadPoolExecutor(a.jobs) as ex:
        for q in ex.map(one, recs):
            res.append(q); o = ours.get(q["id"])
            print(f"{q['verdict']:11s}{q['check']:4s}{q['id']:14s}{q['expect'][:7]:8s}{q['seconds']:7.2f}s  " + (f"ours {o['class']} {o['seconds']}s  " if o else "") + q["detail"][:90], flush=True)
            if a.out:
                old = {x["id"]: x for x in json.loads(Path(a.out).read_text())["results"]} if Path(a.out).exists() else {}
                old[q["id"]] = q
                Path(a.out).write_text(json.dumps({"version": ver, "startup": round(boot, 2), "cap": a.time, "results": list(old.values())}, indent=1))
if __name__ == "__main__":
    main()
