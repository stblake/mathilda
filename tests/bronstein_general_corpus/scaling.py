#!/usr/bin/env python3
"""scaling.py -- families with a size parameter: seconds of the general engine
and of FriCAS against n, each run capped; a family stops at the first size over
the cap.
    python3 scaling.py --engine DIR [--family REGEX] [--time 300] [--no-fricas] [--out scaling.json]"""
import argparse, json, re, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import run
sys.path[:0] = [str(run.HERE / "fricas"), str(run.HERE.parent.parent / "tools" / "integration_shootout")]
import fricas, translate

def nest(n, inner): 
    s = inner
    for _ in range(n): s = f"Sqrt[1 + {s}]"
    return s
def logs(n):
    s = "x"
    for _ in range(n): s = f"Log[{s}]"
    return s
def exps(n):
    s = "x"
    for _ in range(n): s = f"E^({s})"
    return s
L = "Log[x]"
# name -> (what n is, integrand(n), expected, sizes)
FAM = {
 "height-log": ("tower height", lambda n: f"D[Sqrt[x + {logs(n)}], x]", "elementary", [1, 2, 3, 4, 5, 6, 8, 10]),
 "height-exp": ("tower height", lambda n: f"D[Sqrt[x + {exps(n)}], x]", "elementary", [1, 2, 3, 4, 5]),
 "height-logs": ("number of independent logarithms", lambda n: "D[Sqrt[" + " + ".join(f"{i} Log[x + {i}]" for i in range(1, n + 1)) + " + x], x]", "elementary", [1, 2, 3, 4, 6, 8, 10]),
 "rad-depth": ("nested square roots over Log[x]", lambda n: f"D[{nest(n, L)}, x]", "elementary", [1, 2, 3, 4, 5]),
 "rad-depth-log": ("the same inside a logarithm", lambda n: f"D[Log[x + {nest(n, L)}], x]", "elementary", [1, 2, 3, 4]),
 "rad-index": ("index of the root", lambda n: f"D[x (x + {L})^(1/{n}), x]", "elementary", [2, 3, 4, 5, 6, 8, 10, 12, 16, 20]),
 "compositum": ("number of square roots Sqrt[Log[x] + i]", lambda n: "D[" + " + ".join(f"Sqrt[{L} + {i}]" for i in range(1, n + 1)) + ", x]", "elementary", [1, 2, 3, 4, 5]),
 "compositum-exp": ("number of square roots Sqrt[E^x + i x]", lambda n: "D[" + " + ".join(f"Sqrt[E^x + {i} x]" for i in range(1, n + 1)) + ", x]", "elementary", [1, 2, 3, 4]),
 "pole-order": ("pole order", lambda n: f"D[Sqrt[x + {L}]/({L} - x)^{n}, x]", "elementary", [1, 2, 4, 8, 12, 16, 24, 32]),
 "pole-order-nested": ("pole order", lambda n: f"D[Sqrt[1 + Sqrt[{L}]]/({L} - x)^{n}, x]", "elementary", [1, 2, 4, 8, 12, 16]),
 "poly-degree": ("degree in Log[x]", lambda n: f"D[{L}^{n} Sqrt[x + {L}], x]", "elementary", [1, 2, 4, 8, 16, 32, 64]),
 "poly-degree-exp": ("degree in E^x", lambda n: f"D[E^({n} x) Sqrt[x + E^x], x]", "elementary", [1, 2, 4, 8, 16, 32]),
 "poly-degree-ne": ("degree in Log[x], non-elementary", lambda n: f"{L}^{n} Sqrt[x + {L}]", "nonelementary", [1, 2, 4, 8, 16, 32]),
 "rde-pole": ("pole order of v in v E^Sqrt[1 + x^3]", lambda n: f"D[E^Sqrt[1 + x^3]/x^{n}, x]", "elementary", [1, 2, 4, 8, 16, 32]),
 "rde-nested": ("degree of v in v E^Sqrt[x + Sqrt[x]]", lambda n: f"D[x^{n} E^Sqrt[x + Sqrt[x]], x]", "elementary", [1, 2, 4, 8, 16, 32]),
 "genus": ("Y^2 = t^n + (x t + 1)^2, t = Log[x], torsion n", lambda n: f"D[Log[(Sqrt[{L}^{n} + (x {L} + 1)^2] - x {L} - 1)/(Sqrt[{L}^{n} + (x {L} + 1)^2] + x {L} + 1)], x]", "elementary", [3, 5, 7, 9, 11, 13]),
 "residues": ("number of logarithms with different residues", lambda n: "D[" + " + ".join(f"{i} Log[{L} + {i} x + Sqrt[{L} + x]]" for i in range(1, n + 1)) + ", x]", "elementary", [1, 2, 3, 4, 5, 6]),
 "residue-degree": ("1/(x (Log[x]^n - 2) Sqrt[1 + Log[x]])", lambda n: f"1/(x ({L}^{n} - 2) Sqrt[1 + {L}])", "elementary", [1, 2, 3, 4, 5, 6]),
 "coefficients": ("digits of the coefficients", lambda n: f"D[Log[x + Sqrt[{7 ** n % 10 ** n + 10 ** n} {L} + {3 ** (2 * n) % 10 ** n + 10 ** n} Sqrt[{L}] + {11 ** n % 10 ** n + 10 ** n}]], x]", "elementary", [1, 2, 4, 8, 16, 32, 64, 128]),
 "base-degree": ("square roots of x in the field below, Sqrt[Log[x] + Sqrt[x] + Sqrt[x + 1] + ...]", lambda n: "D[Sqrt[Log[x] + " + " + ".join(f"Sqrt[x + {i}]" if i else "Sqrt[x]" for i in range(n)) + "], x]", "elementary", [1, 2, 3, 4]),
 "constant-degree": ("degree of the constant field, Sqrt[Log[x] + 2^(1/n)]", lambda n: f"D[x Sqrt[Log[x] + 2^(1/{n})], x]", "elementary", [2, 3, 4, 5, 6, 8, 12]),
 "nested-logpart": ("exponent in Log[x^n + Sqrt[Log[x] + Sqrt[Log[x]]]]", lambda n: f"D[Log[x^{n} + Sqrt[{L} + Sqrt[{L}]]], x]", "elementary", [1, 2, 4, 8, 16, 32]),
}

def full(a, e):
    f = Path(run.os.environ.get("TMPDIR", "/tmp")) / f"gc_ff_{run.os.getpid()}.m"
    f.write_text(f'Print["@@", ToString[FullForm[{e}]]];')
    out = run.capped(["./Mathilda", "-file", str(f)], a.engine, None, 60, 3000)[0]; f.unlink()
    return next(l[2:] for l in out.splitlines() if l.startswith("@@"))

ap = argparse.ArgumentParser()
ap.add_argument("--engine", required=True); ap.add_argument("--family"); ap.add_argument("--time", type=float, default=300)
ap.add_argument("--rss", type=int, default=3000); ap.add_argument("--no-fricas", action="store_true"); ap.add_argument("--out")
a = ap.parse_args(); a.mode = "general"; a.corpus = ""
res = json.loads(Path(a.out).read_text()) if a.out and Path(a.out).exists() else {}
for name, (what, mk, expect, sizes) in FAM.items():
    if a.family and not re.search(a.family, name): continue
    rows, alive = [], {"m": True, "f": not a.no_fricas}
    print(f"\n{name}: n = {what}", flush=True)
    for n in sizes:
        if not (alive["m"] or alive["f"]): break
        e = mk(n)
        def m(): 
            if not alive["m"]: return None
            r = run.run_case(a, {"id": f"{name}-{n}", "expr": e, "expect": expect})
            alive["m"] = r["class"] not in ("TIMEOUT", "MEMORY"); return [r["class"], r["seconds"], r["mb"], r["leaves"], r["reason"]]
        def fr():
            if not alive["f"]: return None
            f = translate.emit(translate.parse(full(a, e)), "fricas")
            o, st, t, mb = fricas.go(f, a.time, a.rss); v, ck, d = fricas.verdict(o, st)
            alive["f"] = v not in ("TIMEOUT", "MEMORY"); return [v, ck, round(max(0, t - 0.4), 2), mb, d[:120]]
        with ThreadPoolExecutor(2) as ex: x, y = ex.submit(m), ex.submit(fr); mr, fq = x.result(), y.result()
        rows.append({"n": n, "mathilda": mr, "fricas": fq})
        print(f"  n={n:<4d} engine {mr and mr[:4]}   FriCAS {fq and fq[:3]}", flush=True)
        res[name] = {"what": what, "rows": rows}
        if a.out: Path(a.out).write_text(json.dumps(res, indent=1))
