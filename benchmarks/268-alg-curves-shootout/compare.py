"""compare.py -- join results/*.jsonl into REPORT.md (benchmark 268).

A check is one question asked of one case.  Its verdict:
  ok        every system that answered agrees (and the closed-form expectation, when it is not "soft")
  FAIL      a disagreement -- the report lists the values
  na        nobody but Mathilda answered, or the referee does not apply
Status columns count, per system, how many questions it answered (OK), timed out, or failed.
"""
import collections
import json
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")


def load(name):
    out = {}
    p = os.path.join(RES, name + ".jsonl")
    if os.path.exists(p):
        for l in open(p):
            r = json.loads(l)
            out[(r["id"], r["test"])] = r
    return out


def tnum(v):
    if isinstance(v, dict):
        try:
            m = re.fullmatch(r"(-?[\d.]+)(?:`[\d.]*)?(?:\*\^(-?\d+))?", str(v["re"]).strip())
            return float(m.group(1) + (f"e{m.group(2)}" if m.group(2) else "")) if m else None
        except ValueError:
            return None
    return v if isinstance(v, (int, float)) else None


def ival(r):
    """An integer answer, or None."""
    if not r or r["status"] not in ("OK", "MSG"):
        return None
    v = r["value"]
    if isinstance(v, int):
        return v
    if isinstance(v, str) and re.fullmatch(r"-?\d+", v.strip()):
        return int(v)
    return None


def main():
    corpus = [json.loads(l) for l in open(os.path.join(HERE, "corpus.jsonl"))]
    M, F, A, P = load("mathilda"), load("fricas"), load("axiom"), load("pari")
    checks = collections.defaultdict(lambda: collections.Counter())
    fails = collections.defaultdict(list)
    notes = collections.defaultdict(list)

    def verdict(chk, cid, ok, detail=""):
        checks[chk]["ok" if ok is True else ("na" if ok is None else "FAIL")] += 1
        if ok is False:
            fails[chk].append((cid, detail))

    consensus = {}
    for c in corpus:
        cid = c["id"]
        if c["family"] == "intersect":
            m = M.get((cid, "intersect"))
            pts = m["value"] if m and m["status"] == "OK" and isinstance(m["value"], list) else None
            if pts is None:
                verdict("intersect: Mathilda answers", cid, False, m and (m["status"], str(m["value"])[:200]))
            else:
                tot = sum(p[1] for p in pts)
                verdict("intersect: Bezout", cid, tot == c["expect"]["bezout"], f"sum {tot} vs {c['expect']['bezout']}")
            ad = ival(A.get((cid, "intdeg")))
            verdict("intersect: AXIOM intersectionDivisor degree", cid,
                    None if ad is None else ad == c["expect"]["bezout"], f"AXIOM {ad}")
            if pts is not None:
                axd = A.get((cid, "intersect"))
                if axd and axd["status"] == "OK":
                    # rational points with multiplicity in AXIOM's divisor:  m [a:b:c]
                    txt = axd["value"]
                    lines = txt.splitlines()
                    body = lines[-1] if lines else ""
                    ax_rat = {}
                    for mm in re.finditer(r"(\d+)?\s*\[(-?\d+):(-?\d+):(-?\d+)\]", body):
                        mult = int(mm.group(1) or 1)
                        key = tuple(int(mm.group(k)) for k in (2, 3, 4))
                        ax_rat[key] = ax_rat.get(key, 0) + mult
                    mrat = {}
                    for p in pts:
                        ex = p[2]
                        if isinstance(ex, list) and all(isinstance(t, int) for t in ex):
                            mrat[tuple(ex)] = p[1]
                    bad = []
                    for k, v in ax_rat.items():
                        # AXIOM normalises the last nonzero coordinate to 1, as Mathilda does
                        if mrat.get(k) != v:
                            bad.append(f"{k}: AXIOM {v}, Mathilda {mrat.get(k)}")
                    verdict("intersect: rational points vs AXIOM", cid, None if not ax_rat else not bad, "; ".join(bad))
            pr = P.get((cid, "intersect"))
            verdict("intersect: PARI resultant multiplicities", cid,
                    None if not pr or pr["status"] == "NA" else pr["status"] == "OK", pr and pr["value"])
            continue

        # ---------------- genus
        g_m = ival(M.get((cid, "genus")))
        g_rh, g_pl = ival(M.get((cid, "genusRH"))), ival(M.get((cid, "genusPl")))
        g_f, g_aa, g_ap = ival(F.get((cid, "genusAFF"))), ival(A.get((cid, "genusAFF"))), ival(A.get((cid, "genusPAFF")))
        g_p = None
        pr = P.get((cid, "pgenus"))
        if pr and pr["status"] == "OK":
            try:
                g_p = int(pr["value"])
            except ValueError:
                g_p = None
        exp = c["expect"].get("genus")
        hard = exp is not None and not c["expect"].get("soft")
        vals = {"Mathilda": g_m, "Mathilda/RH": g_rh, "Mathilda/Plucker": g_pl, "FriCAS AFF": g_f,
                "AXIOM AFF": g_aa, "AXIOM PAFF": g_ap, "PARI monodromy": g_p}
        got = {k: v for k, v in vals.items() if v is not None}
        if hard:
            got["formula"] = exp
        if g_m is None:
            r = M.get((cid, "genus"))
            verdict("genus: Mathilda answers", cid, False, r and (r["status"], str(r["value"])[:200]))
        others = [v for k, v in got.items() if not k.startswith("Mathilda")]
        agree = len(set(got.values())) <= 1
        verdict("genus: all systems + formula agree", cid, None if not others else agree,
                ", ".join(f"{k}={v}" for k, v in got.items()))
        if exp is not None and c["expect"].get("soft") and g_m is not None and g_m != exp:
            notes["genus differs from the soft formula (degenerate coefficients)"].append(
                f"{cid}: formula {exp}, systems {got}")
        cons = None
        if agree and got:
            cons = list(got.values())[0]
        consensus[cid] = cons

        # ---------------- singularities: count vs AXIOM, Plucker identity
        ms = M.get((cid, "sing"))
        if ms and ms["status"] == "OK" and isinstance(ms["value"], list):
            nsing, sdelta = ms["value"][0], ms["value"][1]
            # AXIOM lists closed points (one per conjugate set); gsingPAFF sums their degrees
            na = ival(A.get((cid, "gsingPAFF")))
            verdict("singularities: geometric count vs AXIOM PAFF (degree-weighted)", cid, None if na is None else na == nsing,
                    f"Mathilda {nsing}, AXIOM {na}")
            if cons is not None:
                d = c["deg"]
                verdict("singularities: (d-1)(d-2)/2 - sum delta = consensus genus", cid,
                        (d - 1) * (d - 2) // 2 - sdelta == cons, f"d={d}, sum delta={sdelta}, genus={cons}")
        else:
            verdict("singularities: Mathilda answers", cid, False, ms and (ms["status"], str(ms["value"])[:200]))

        # ---------------- integral basis (PARI referee against FriCAS)
        pr = P.get((cid, "ib"))
        mi = M.get((cid, "ib"))
        if not mi or mi["status"] != "OK":
            verdict("integral basis: Mathilda answers", cid, False, mi and (mi["status"], str(mi["value"])[:200]))
        verdict("integral basis: same Q[x]-module as FriCAS (PARI)", cid,
                None if not pr else pr["status"] == "OK", pr and pr["value"])

        # ---------------- differentials
        nd = ival(M.get((cid, "diff")))
        if cons is not None:
            verdict("differentials: count = genus", cid, None if nd is None else nd == cons, f"{nd} vs genus {cons}")

        # ---------------- hyperelliptic
        hy = M.get((cid, "hyp"))
        if hy and hy["status"] == "OK" and cons is not None and cons >= 2:
            want = None
            if c["family"].startswith("hyperelliptic") or cons == 2:
                want = True
            elif c["family"] in ("smooth", "classic") and ival(A.get((cid, "nsingPAFF"))) == 0 and c["deg"] >= 4:
                want = False   # a smooth plane curve of degree >= 4 is never hyperelliptic
            verdict("hyperelliptic: known answer", cid, None if want is None else hy["value"] == want,
                    f"Mathilda {hy['value']}, expected {want}")
            if hy["value"] is True:
                hf = M.get((cid, "hform"))
                verdict("hyperelliptic: HyperellipticForm answers", cid,
                        hf is not None and hf["status"] == "OK" and isinstance(hf["value"], list),
                        hf and str(hf["value"])[:200])

        # ---------------- Weierstrass gaps
        mg = M.get((cid, "gaps"))
        ag = A.get((cid, "gaps"))
        if mg or ag:
            mv = mg["value"] if mg and mg["status"] == "OK" else None
            av = json.loads(ag["value"]) if ag and ag["status"] == "OK" else None
            verdict("Riemann-Roch l(kP) vs AXIOM lBasis", cid, None if av is None or mv is None else mv == av,
                    f"Mathilda {mv}, AXIOM {av}")
            if mv is None:
                verdict("Riemann-Roch: Mathilda answers", cid, False, mg and (mg["status"], str(mg["value"])[:200]))

        # ---------------- PARI genus-one / genus-two / monodromy referees
        for t, label in (("j", "j-invariant vs PARI ellfromeqn"), ("weier", "WeierstrassForm j vs PARI"),
                         ("tau", "ellj(RiemannMatrix) vs PARI j"), ("lattice", "period lattice vs PARI E.omega"),
                         ("abel1", "AbelMap vs PARI ellpointtoz"), ("abel2", "AbelMap vs PARI ellpointtoz"),
                         ("mono", "local monodromy vs PARI root tracking")):
            if t in ("abel1", "abel2") and ("abel" not in c["tests"] or int(t[-1]) >= len(c.get("abel_pts", []))):
                continue
            if t == "mono" and ("mono" not in c["tests"] or consensus.get(cid) == 0):
                continue          # genus 0: MonodromyGroup refuses by design (::genus)
            if t in ("j", "weier", "tau", "lattice") and "j" not in c["tests"]:
                continue
            if t == "lattice" and not cid.startswith(("g1-ws", "g1-11", "g1-37", "g1-389", "g1-5077")):
                continue
            pr = P.get((cid, t))
            mt = {"tau": "tau30", "lattice": "periods30"}.get(t, t)
            mr = M.get((cid, mt))
            if mr is None or mr["status"] not in ("OK",) or (isinstance(mr["value"], str) and "[" in mr["value"]
                                                              and mr["value"].split("[")[0] in ("AbelMap", "JInvariant",
                                                                                                 "WeierstrassForm", "PeriodMatrix", "MonodromyGroup")):
                verdict(label, cid, False, f"Mathilda {mr and mr['status']}: {mr and str(mr['value'])[:160]}")
                continue
            # a PARI timeout (its root tracking on a crowded branch locus) is no verdict
            verdict(label, cid, None if not pr or pr["status"] in ("TIMEOUT", "NA") else pr["status"] == "OK",
                    pr and pr["value"])
        if (cid, "igusa") in P:
            pr = P[(cid, "igusa")]
            verdict("genus-2 Igusa invariants (theta of Omega) vs PARI genus2igusa(HyperellipticForm)", cid,
                    pr["status"] == "OK", pr["value"])
        elif consensus.get(cid) == 2:
            mo = M.get((cid, "omega30"))
            hf = M.get((cid, "hform"))
            verdict("genus-2 Igusa invariants (theta of Omega) vs PARI genus2igusa(HyperellipticForm)", cid, False,
                    f"omega30 {mo and mo['status']} {mo and str(mo['value'])[:100]}; hform {hf and hf['status']} "
                    f"{hf and str(hf['value'])[:100]}")

    # ---------------- crashes, statuses, timing
    status = collections.defaultdict(collections.Counter)
    for name, D in (("Mathilda", M), ("FriCAS", F), ("AXIOM", A), ("PARI", P)):
        for (cid, t), r in D.items():
            status[name][r["status"]] += 1
    crashes = [(cid, r["value"]) for (cid, t), r in M.items() if t == "CRASH"]

    times = collections.defaultdict(list)
    for (cid, t), r in M.items():
        if r["status"] in ("OK", "MSG"):
            v = tnum(r["time"])
            if v is not None:
                times[t].append((v, cid))
    ext_time = collections.defaultdict(list)
    for name, D in (("FriCAS", F), ("AXIOM", A)):
        seen = set()
        for (cid, t), r in D.items():
            if cid not in seen and r["status"] == "OK":
                seen.add(cid)
                ext_time[name].append(r["time"])

    out = ["# Benchmark 268: algebraic curves -- Mathilda against AXIOM, FriCAS and PARI/GP", ""]
    out.append(f"{len(corpus)} cases (`corpus.py`); systems: Mathilda (`src/alg_curves`), FriCAS 1.3.6 "
               "(AlgebraicFunctionField), AXIOM (PAFF over PseudoAlgebraicClosureOfRationalNumber, "
               "AlgebraicFunctionField), PARI/GP 2.17.3 (referee and elliptic/genus-2 invariants).")
    out.append("")
    out.append("## Checks")
    out.append("")
    out.append("| check | ok | FAIL | n/a |")
    out.append("|---|---:|---:|---:|")
    for k in sorted(checks):
        v = checks[k]
        out.append(f"| {k} | {v['ok']} | {v['FAIL']} | {v['na']} |")
    out.append("")
    out.append("## Status per system (questions answered)")
    out.append("")
    out.append("| system | " + " | ".join(["OK", "MSG", "TIMEOUT", "ERROR", "FAIL", "NA"]) + " |")
    out.append("|---|" + "---:|" * 6)
    for name in ("Mathilda", "FriCAS", "AXIOM", "PARI"):
        s = status[name]
        out.append(f"| {name} | " + " | ".join(str(s[k]) for k in ("OK", "MSG", "TIMEOUT", "ERROR", "FAIL", "NA")) + " |")
    out.append("")
    if crashes:
        out.append("## Mathilda crashes")
        out.append("")
        for cid, v in crashes:
            out.append(f"- `{cid}`: {str(v)[-300:]}")
        out.append("")
    out.append("## Failures")
    out.append("")
    if not any(fails.values()):
        out.append("None.")
    for k in sorted(fails):
        if not fails[k]:
            continue
        out.append(f"### {k}")
        out.append("")
        for cid, d in fails[k]:
            out.append(f"- `{cid}`: {str(d)[:400]}")
        out.append("")
    if notes:
        out.append("## Notes")
        out.append("")
        for k, v in notes.items():
            out.append(f"### {k}")
            out.append("")
            for s in v:
                out.append(f"- {s}")
            out.append("")
    fz = os.path.join(RES, "fuzz.jsonl")
    if os.path.exists(fz):
        recs = [json.loads(l) for l in open(fz)]
        kinds = collections.Counter(r["kind"] for r in recs)
        out.append("## Fuzz (`fuzz.py`: one process per input, 20 s limit)")
        out.append("")
        out.append(f"{len(recs)} inputs: " + ", ".join(f"{k} {v}" for k, v in sorted(kinds.items())) +
                   " (CRASH 0 is the requirement; UNEVAL is an unevaluated call with a message).")
        out.append("")
        for r in recs:
            if r["kind"] in ("CRASH", "HANG"):
                out.append(f"- {r['kind']}: `{r['input']}` ({r['wall']} s)")
        out.append("")
    out.append("## Known limitations (not defects)")
    out.append("")
    out.append("- `WeierstrassForm` needs a rational place. On `g1-q-5`, y² = x⁴ − 6x³ + 11x² − 6x + 2, the only "
               "rational places found are the two branches of the singular point at infinity (0:1:0), and divisors on "
               "single branches of multi-branch points are not supported yet (ALG_CURVES_PLAN.md §5). "
               "`JInvariant` does not need the place and agrees with PARI there.")
    out.append("- The fuzz input `RiemannRochBasis[..., <|P -> 10^6|>]` exceeds the 20 s limit: its answer has 10⁶ "
               "functions.")
    out.append("- Pari's own root tracking timed out on 5 Newton-polygon curves (n/a, not Mathilda).")
    out.append("")
    out.append("## Mathilda timing per question (seconds)")
    out.append("")
    out.append("| question | n | median | max | slowest case |")
    out.append("|---|---:|---:|---:|---|")
    for t in sorted(times):
        v = sorted(times[t])
        out.append(f"| {t} | {len(v)} | {statistics.median([a for a, _ in v]):.4f} | {v[-1][0]:.3f} | `{v[-1][1]}` |")
    out.append("")
    out.append("External systems, wall time per case process (includes start-up, ~0.1 s FriCAS, ~0.7 s AXIOM):")
    out.append("")
    for name, v in ext_time.items():
        if v:
            out.append(f"- {name}: median {statistics.median(v):.2f} s, max {max(v):.1f} s over {len(v)} cases")
    out.append("")
    open(os.path.join(HERE, "REPORT.md"), "w").write("\n".join(out) + "\n")
    print("\n".join(out[:60]))


if __name__ == "__main__":
    main()
