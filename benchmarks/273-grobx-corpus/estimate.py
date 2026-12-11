#!/usr/bin/env python3
"""Estimate the wall time of the full timed run, for scheduling.

    python3 estimate.py results/correctness.jsonl [--timeout 600] [--reps 3]
                        [--systems mathilda,grobx,grobx-exact,m2] [--scale 3]

Model, per instance and system (seconds on this machine):
  grobx        published grobx 0.202 time x c, where c = local/published
               grobx, measured on the correctness rows;
  grobx-exact  grobx x the geometric-mean exact/default ratio measured (Q);
  mathilda     grobx x the measured Mathilda/grobx geometric mean of the field;
  m2           published Macaulay2 1.26.06 time x c where grobx.com has one
               (a timeout there counts as one here); elsewhere grobx x the
               field's geometric-mean published Macaulay2/grobx ratio (grobx
               .com ran Macaulay2 on 176 of the 571 instances).
A measured row (any status) replaces the model for its instance.  Each run
costs its time capped at the limit, plus process overhead (Mathilda 1.2 s,
grobx 0.3 s, M2 1.6 s), times the repetitions (3 below 5 s, else 1).  A
timeout costs the limit plus the kill slack.  --scale multiplies the
measured Mathilda and grobx-exact ratios: the correctness rows are the small
instances, and the ratio grows with size (experiment 272: about 3x more on
its larger cases), so --scale 3 is a pessimistic bound.  Instances with no published
grobx time are assumed to time out for every system.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OVER = {"mathilda": 1.2, "grobx": 0.3, "grobx-exact": 0.3, "m2": 1.6}
SLACK = {"mathilda": 5, "grobx": 1, "grobx-exact": 1, "m2": 5}


def gmean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else None


def main():
    args = sys.argv[1:]
    opt = {"--timeout": 600.0, "--reps": 3, "--systems": "mathilda,grobx,grobx-exact,m2",
           "--scale": 1.0}
    files = []
    i = 0
    while i < len(args):
        if args[i] in opt:
            opt[args[i]] = type(opt[args[i]])(args[i + 1])
            i += 2
        else:
            files.append(args[i])
            i += 1
    T, reps, systems = opt["--timeout"], opt["--reps"], opt["--systems"].split(",")
    man = json.load(open(os.path.join(HERE, "data", "instances.json")))["instances"]
    meas = {}
    for fn in files:
        for line in open(fn):
            if line.strip():
                r = json.loads(line)
                meas.setdefault(r["id"], {})[r["system"]] = r

    def pub(e, prog):
        r = e["published"].get(prog, {})
        r = r.get("1") or r.get("8")
        return r.get("seconds") if r else None

    cal, rat = [], {}
    for e in man:
        m = meas.get(e["id"], {})
        g = m.get("grobx")
        if g and g["status"] == "ok":
            pg = pub(e, "grobx")
            if pg:
                cal.append(max(g["time"], 1e-4) / max(pg, 1e-4))
            for s in ("mathilda", "grobx-exact", "m2"):
                x = m.get(s)
                if x and x["status"] == "ok":
                    rat.setdefault((s, e["prime"]), []).append(max(x["time"], 1e-4) / max(g["time"], 1e-4))
    c = gmean(cal) or 2.5
    pm2 = {}
    for e in man:
        a, b = pub(e, "Macaulay2"), pub(e, "grobx")
        if a and b:
            pm2.setdefault(e["prime"], []).append(a / b)
    pm2 = {k: gmean(v) for k, v in pm2.items()}
    for k, v in sorted(pm2.items()):
        print("published Macaulay2/grobx, p=%d: %.1f" % (k, v))
    ratio = {k: gmean(v) for k, v in rat.items()}
    print("calibration local/published grobx: %.2f (%d rows)" % (c, len(cal)))
    for k, v in sorted(ratio.items()):
        print("measured %s/grobx, p=%d: %.2f (%d rows)" % (k[0], k[1], v, len(rat[k])))

    def cost(s, t):
        if t is None or t >= T:
            return T + SLACK[s] + OVER[s], True
        n = reps if t < 5 else 1
        return n * (t + OVER[s]), False

    tot, touts = {}, {}
    for e in man:
        p = e["prime"]
        pg = pub(e, "grobx")
        g = pg * c if pg is not None else None
        m = meas.get(e["id"], {})
        for s in systems:
            if s == "grobx-exact" and p:
                continue
            x = m.get(s)
            if x is not None and x.get("timeout", 0) >= T:
                t = x["time"] if x["status"] == "ok" else None
            elif s == "grobx":
                t = g
            elif s == "m2":
                pr = e["published"].get("Macaulay2", {}).get("1")
                if pr:
                    t = pr["seconds"] * c if pr.get("seconds") else None
                else:
                    t = g * pm2.get(p, 100) if g is not None else None
            else:
                r = (ratio.get((s, p)) or ratio.get((s, 0)) or 10.0) * opt["--scale"]
                t = g * r if g is not None else None
            sec, to = cost(s, t)
            tot[s] = tot.get(s, 0) + sec
            touts[s] = touts.get(s, 0) + to
    print("\n| system | estimated wall (h) | estimated timeouts |\n|---|---|---|")
    for s in systems:
        if s in tot:
            print("| %s | %.1f | %d |" % (s, tot[s] / 3600, touts[s]))
    print("| total | %.1f | |" % (sum(tot.values()) / 3600))


if __name__ == "__main__":
    main()
