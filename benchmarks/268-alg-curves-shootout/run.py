"""run.py -- benchmark 268: the algebraic-curves package against AXIOM, FriCAS and PARI/GP.

    python3 run.py [--systems mathilda,fricas,axiom,pari] [--only REGEX] [--jobs N] [--timeout S]

Each system answers the corpus (corpus.jsonl, from corpus.py) in its own terms and writes
results/<system>.jsonl, one JSON record per (case, test):

    {"id", "test", "status": OK|MSG|TIMEOUT|ERROR|NA, "time", "value"}

compare.py joins the files and writes REPORT.md.  Nothing is translated between systems
except polynomials (every system reads "x^3*y+2*x" alike) and numbers.

  mathilda  batches of cases per process, a per-test TimeConstrained limit (mathilda_prelude.m)
  fricas    one process per case: AlgebraicFunctionField genus() and integralBasis()
  axiom     one process per case: PAFF over PseudoAlgebraicClosureOfRationalNumber (genus by
            blow-ups, singularPoints, lBasis dimensions) and AlgebraicFunctionField genus()
  pari      needs Mathilda's results (it referees them): see pari_adapter.py
"""
import argparse
import concurrent.futures as cf
import json
import os
import re
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MATHILDA = os.environ.get("AC_MATHILDA", os.path.join(REPO, "Mathilda"))
FRICAS = "/opt/local/bin/fricas"
AXIOM_ROOT = os.path.expanduser("~/axiom/mnt/MACOSX")
AXIOM = os.path.join(AXIOM_ROOT, "bin", "AXIOMsys")
GP = "/usr/local/bin/gp"
RES = os.path.join(HERE, "results")


def load_corpus(only=None):
    cs = [json.loads(l) for l in open(os.path.join(HERE, "corpus.jsonl"))]
    if only:
        cs = [c for c in cs if re.search(only, c["id"])]
    return cs


def run_proc(cmd, timeout, stdin=None, env=None, cwd=None):
    t0 = time.time()
    try:
        p = subprocess.run(cmd, input=stdin, capture_output=True, text=True, timeout=timeout,
                           env=env, cwd=cwd or HERE, errors="replace")
        return p.stdout, p.stderr, False, time.time() - t0
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode(errors="replace") if isinstance(e.stdout, bytes) else (e.stdout or "")
        return out, "", True, time.time() - t0


# ------------------------------------------------------------------------------------------ Mathilda
def mathilda_case_code(c):
    cid = json.dumps(c["id"])
    L = []
    if c["family"] == "intersect":
        L.append(f'c = AlgebraicCurve[{c["f"]}, {{x, y}}];')
        L.append(f'run[{cid}, "intersect", pts20[AlgebraicCurveIntersections[c, {c["g"]}]]];')
        return "\n".join(L)
    L.append(f'c = AlgebraicCurve[{c["f"]}, {{x, y}}];')
    T = set(c["tests"])
    g = c["expect"].get("genus")
    if "genus" in T:
        L.append(f'run[{cid}, "genus", AlgebraicCurveGenus[c]];')
        L.append(f'run[{cid}, "genusRH", AlgebraicCurveGenus[c, Method -> "RiemannHurwitz"]];')
        L.append(f'run[{cid}, "genusPl", AlgebraicCurveGenus[c, Method -> "Plucker"]];')
    if "sing" in T:
        L.append(f'run[{cid}, "sing", singData[AlgebraicCurveSingularities[c]]];')
    if "ib" in T:
        L.append(f'run[{cid}, "ib", IntegralBasis[c]];')
    if "diff" in T:
        L.append(f'run[{cid}, "diff", Length[HolomorphicDifferentials[c]]];')
    if "hyp" in T:
        L.append(f'run[{cid}, "hyp", HyperellipticCurveQ[c]];')
        L.append(f'run[{cid}, "hform", If[TrueQ[HyperellipticCurveQ[c]], hformData[HyperellipticForm[c, {{u, v}}]], Null]];')
    if "gaps" in T and g is not None:
        L.append(f'run[{cid}, "gaps", Table[Length[RiemannRochBasis[c, <|{c["gap_point"]} -> k|>]], {{k, 0, {2 * g + 1}}}]];')
    if "j" in T:
        L.append(f'run[{cid}, "j", JInvariant[c]];')
    if "weier" in T:
        L.append(f'run[{cid}, "weier", weierData[WeierstrassForm[c, {{u, v}}]]];')
    if "periods" in T:
        L.append(f'run[{cid}, "periods", PeriodMatrix[c]];')
        L.append(f'run[{cid}, "periods30", PeriodMatrix[c, WorkingPrecision -> 30]];')
        L.append(f'run[{cid}, "tau30", c["RiemannMatrix", WorkingPrecision -> 30]];')
    if "abel" in T:
        P = c["abel_pts"]
        for k in range(1, len(P)):
            L.append(f'run[{cid}, "abel{k}", AbelMap[c, {P[0]}, {P[k]}, WorkingPrecision -> 30]];')
    # genus 2 (by Mathilda's own count, so that curves without a closed-form genus are included)
    L.append(f'If[AlgebraicCurveGenus[c] === 2, run[{cid}, "omega30", c["RiemannMatrix", WorkingPrecision -> 30]]];')
    if "mono" in T:
        L.append(f'run[{cid}, "mono", monoData[MonodromyGroup[c]]];')
    return "\n".join(L)


def parse_records(out):
    recs = []
    for line in out.splitlines():
        if line.startswith("@@R "):
            try:
                a = json.loads(line[4:])
                recs.append({"id": a[0], "test": a[1], "status": a[2], "time": a[3], "value": a[4]})
            except Exception as e:  # noqa
                recs.append({"id": "?", "test": "?", "status": "ERROR", "time": 0, "value": line[:300]})
    return recs


def mathilda_batch(cases, limit, tmpdir):
    prelude = open(os.path.join(HERE, "mathilda_prelude.m")).read()
    body = [prelude, f"$lim = {limit};"]
    for c in cases:
        body.append(mathilda_case_code(c))
        body.append('Print["@@DONE ' + c["id"] + '"];')
    fn = os.path.join(tmpdir, f"b{abs(hash(cases[0]['id']))}.m")
    open(fn, "w").write("\n".join(body) + "\n")
    ntests = sum(mathilda_case_code(c).count("run[") for c in cases)
    out, err, to, wall = run_proc([MATHILDA, "-file", fn], timeout=limit * 2 * ntests + 60)
    recs = parse_records(out)
    done = set(re.findall(r"^@@DONE (\S+)", out, re.M))
    return recs, done, out, err


def run_mathilda(cases, limit, jobs):
    os.makedirs(RES, exist_ok=True)
    tmpdir = tempfile.mkdtemp(prefix="ac268-")
    batches = [cases[i:i + 6] for i in range(0, len(cases), 6)]
    allrecs = []

    def one(b):
        recs, done, out, err = mathilda_batch(b, limit, tmpdir)
        missing = [c for c in b if c["id"] not in done]
        for c in missing:            # crash or hang mid-batch: rerun alone
            r2, d2, o2, e2 = mathilda_batch([c], limit, tmpdir)
            recs = [r for r in recs if r["id"] != c["id"]] + r2
            if c["id"] not in d2:
                tail = (e2 or o2)[-400:]
                recs.append({"id": c["id"], "test": "CRASH", "status": "ERROR", "time": 0, "value": tail})
        return recs

    with cf.ThreadPoolExecutor(jobs) as ex:
        for i, recs in enumerate(ex.map(one, batches)):
            allrecs += recs
            print(f"  mathilda batch {i + 1}/{len(batches)}", file=sys.stderr)
    write(RES + "/mathilda.jsonl", allrecs)
    return allrecs


def write(path, recs):
    with open(path, "w") as fh:
        for r in recs:
            fh.write(json.dumps(r) + "\n")


# ------------------------------------------------------------------------------------------ FriCAS / AXIOM
AFF_DOMAIN = "AlgebraicFunctionField(FRAC INT, UP(x, FRAC INT), UP(y, FRAC UP(x, FRAC INT)), {f})"


def spad_session(c, system):
    """Commands; each answer is printed on its own line as  @@V <test> <InputForm text>."""
    L = [")set messages time off", ")set output length 2000"]
    if system == "axiom":
        L.insert(0, ")set quit unprotected")
    L.append(f"F := {AFF_DOMAIN.format(f=c.get('fm', c['f']))}")

    def emit(name, expr):
        L.append(f'output(concat("@@V {name} ", unparse(({expr})::InputForm)))')

    if c["family"] != "intersect":
        emit("genusAFF", "genus()$F")
        if system == "fricas":
            emit("absirr", "absolutelyIrreducible?()$F")
            L.append("ib := integralBasis()$F")
            L.append(f'tf : TextFile := open("{c["_ibfile"]}", "output")')
            L.append('for b in entries ib repeat writeLine!(tf, concat [concat(["(", unparse((numer(q)::POLY(FRAC INT))::InputForm), ")/(", unparse((denom(q)::POLY(FRAC INT))::InputForm), ");"]) for q in entries coordinates(b)])')
            L.append('writeLine!(tf, "@@IBEND")')
            L.append("close!(tf)")
    if system == "axiom":
        L += ["K := PACRAT", "P := PAFF(K, [x,y,z], BLQT)",
              f"C : DMP([x,y,z], K) := {c['F']}", "setCurve(C)$P"]
        if c["family"] != "intersect":
            emit("genusPAFF", "genus()$P")
            L.append("sp := singularPoints()$P")
            emit("nsingPAFF", "#sp")
            emit("gsingPAFF", "reduce(+, [degree(p) for p in sp], 0)")
            L.append('output("@@SP")')
            L.append("sp")
            L.append('output("@@SPEND")')
            if "gaps" in c["tests"] and c["expect"].get("genus") is not None:
                g = c["expect"]["genus"]
                pt = c["gap_point"].strip("{}").split(",")
                L += [f"pl := first placesAbove(projectivePoint([{pt[0]}::K, {pt[1]}::K, {pt[2]}::K])$P)$P",
                      "DP := pl :: Divisor(Places(K))"]
                emit("gaps", f"[#((lBasis(k*DP)$P).num) for k in 0..{2 * g + 1}]")
        else:
            L.append(f"G : DMP([x,y,z], K) := {c['G']}")
            L.append("D := intersectionDivisor(G)$P")
            emit("intdeg", "degree D")
            L.append('output("@@DIV")')
            L.append("D")
            L.append('output("@@DIVEND")')
    L.append(")quit")
    return "\n".join(L) + "\n"


def spad_parse(c, out, system):
    recs = {}
    for m in re.finditer(r"@@V (\S+) (.*)$", out, re.M):
        recs[m.group(1)] = m.group(2).strip()
    fn = c.get("_ibfile")
    if fn and os.path.exists(fn):
        lines = open(fn).read().splitlines()
        os.unlink(fn)
        if lines and lines[-1] == "@@IBEND":
            recs["ib"] = lines[:-1]
    for tag, key in (("SP", "singPAFF"), ("DIV", "intersect")):
        m = re.search(r"@@" + tag + r"\s*\n(.*?)@@" + tag + "END", out, re.S | re.M)
        if m:
            txt = re.sub(r"^\s*(Type|Time):.*$", "", m.group(1), flags=re.M)
            txt = re.sub(r"Type:.*$", "", txt, flags=re.M)
            recs[key] = txt.strip()
    return recs


def run_spad_one(c, system, limit):
    import uuid
    c = dict(c)
    c["_ibfile"] = os.path.join(tempfile.gettempdir(), "ac268ib" + uuid.uuid4().hex + ".txt")
    script = spad_session(c, system)
    if system == "fricas":
        out, err, to, wall = run_proc([FRICAS, "-nosman"], limit, stdin=script)
    else:
        out, err, to, wall = run_proc([AXIOM, "-noclef"], limit, stdin=script,
                                      env=dict(os.environ, AXIOM=AXIOM_ROOT))
    parsed = spad_parse(c, out, system)
    want = ["genusAFF"] if c["family"] != "intersect" else []
    if system == "fricas" and c["family"] != "intersect":
        want += ["absirr", "ib"]
    if system == "axiom":
        want += ["genusPAFF", "nsingPAFF", "gsingPAFF", "singPAFF"] if c["family"] != "intersect" else ["intdeg", "intersect"]
        if "gaps" in c["tests"]:
            want.append("gaps")
    recs = []
    for nm in want:
        if nm in parsed:
            recs.append({"id": c["id"], "test": nm, "status": "OK", "time": wall, "value": parsed[nm]})
        else:
            errm = re.findall(r"(?:Error|error|Cannot|cannot|failed|>> System error)[^\n]*", out)
            recs.append({"id": c["id"], "test": nm, "status": "TIMEOUT" if to else "ERROR", "time": wall,
                         "value": None if to else (errm[0][:300] if errm else out[-300:])})
    return recs


def run_spad(system, cases, limit, jobs):
    recs = []
    with cf.ThreadPoolExecutor(jobs) as ex:
        futs = {ex.submit(run_spad_one, c, system, limit): c for c in cases}
        for i, f in enumerate(cf.as_completed(futs)):
            recs += f.result()
            if (i + 1) % 20 == 0:
                print(f"  {system} {i + 1}/{len(cases)}", file=sys.stderr)
    recs.sort(key=lambda r: r["id"])
    write(RES + f"/{system}.jsonl", recs)
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--systems", default="mathilda,fricas,axiom,pari")
    ap.add_argument("--only")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=60)
    a = ap.parse_args()
    cases = load_corpus(a.only)
    os.makedirs(RES, exist_ok=True)
    systems = a.systems.split(",")
    for s in systems:
        t0 = time.time()
        if s == "mathilda":
            run_mathilda(cases, a.timeout, a.jobs)
        elif s in ("fricas", "axiom"):
            run_spad(s, cases, a.timeout * 3, a.jobs)
        elif s == "pari":
            import pari_adapter
            pari_adapter.run(cases, a.timeout, a.jobs)
        print(f"{s}: {time.time() - t0:.0f}s", file=sys.stderr)


if __name__ == "__main__":
    main()
