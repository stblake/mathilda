"""Run the NIntegrate battery: one Mathilda process per case under gtimeout + RSS cap."""
import os, re, sys, json, time, subprocess, concurrent.futures as cf
from mpmath import mp, mpf, mpc, log10, fabs, nstr
import cases

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = "/Users/user/Mathilda_dev/Mathilda"
TMO = 60
RSS_CAP_KB = 4 * 1024 * 1024
mp.dps = 50

def child_rss_kb(pid):
    try:
        kids = subprocess.run(["pgrep", "-P", str(pid)], capture_output=True, text=True).stdout.split()
        tot = 0
        for p in [str(pid)] + kids:
            out = subprocess.run(["ps", "-o", "rss=", "-p", p], capture_output=True, text=True).stdout.strip()
            if out:
                tot += int(out)
        return tot
    except Exception:
        return 0

def run_case(c):
    path = os.path.join(HERE, "scripts", c["id"] + ".m")
    with open(path, "w") as f:
        f.write(c.get("setup", "") + "\n")
        f.write("nintRes = " + c["expr"] + ";\n")
        f.write('Print["@@BEGIN"];\nPrint[InputForm[nintRes]];\nPrint["@@END"];\n')
    t0 = time.time()
    p = subprocess.Popen(["gtimeout", "-s", "KILL", str(TMO), "./Mathilda", "-file", path], cwd=REPO,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    memout = False
    peak = 0
    import threading
    outs = {}
    def comm():
        outs["o"], outs["e"] = p.communicate()
    th = threading.Thread(target=comm); th.start()
    while th.is_alive():
        th.join(0.25)
        r = child_rss_kb(p.pid)
        peak = max(peak, r)
        if r > RSS_CAP_KB:
            memout = True
            subprocess.run(["pkill", "-KILL", "-P", str(p.pid)])
    wall = time.time() - t0
    return dict(rc=p.returncode, stdout=outs.get("o", ""), stderr=outs.get("e", ""), wall=wall, memout=memout, peak_mb=peak / 1024)

NUM = re.compile(r"(\d+\.?\d*|\.\d+)(?:`[\d.]*)?(?:\*\^([-+]?\d+))?")

def parse_val(s):
    s = s.strip()
    if not s or "NIntegrate" in s or "Integrate" in s:
        return None
    if re.search(r"[A-Za-z]", re.sub(r"\bI\b|True|False", "", s)):
        return None
    if s in ("True", "False"):
        return s == "True"
    def rep(m):
        mant, ex = m.group(1), m.group(2)
        return "mpf('%s%s')" % (mant, ("e" + ex) if ex else "")
    py = NUM.sub(rep, s)
    py = re.sub(r"\bI\b", "mpc(0,1)", py).replace("{", "[").replace("}", "]")
    py = re.sub(r"\)\s+(?=mp)", ")*", py)
    try:
        return eval(py, {"mpf": mpf, "mpc": mpc})
    except Exception:
        return None

def flat(v):
    if isinstance(v, list):
        out = []
        for x in v:
            out += flat(x)
        return out
    return [v]

def digits(val, ref, absmode=False):
    vs, rs = flat(val), flat(ref)
    if len(vs) != len(rs):
        return None, None
    worst_d, worst_rel = 99.0, mpf(0)
    for v, r in zip(vs, rs):
        if isinstance(v, bool):
            return None, None
        err = abs(mpc(v) - mpc(r))
        if absmode or abs(r) < mpf("1e-30"):
            rel = err
        else:
            rel = err / abs(r)
        d = 99.0 if rel == 0 else float(-log10(rel))
        worst_d = min(worst_d, d)
        worst_rel = max(worst_rel, rel)
    return worst_d, worst_rel

def msgs_of(o, e):
    txt = o + "\n" + e
    return sorted(set(re.findall(r"\b([A-Za-z$`]+::[A-Za-z]+)", txt)))

def classify(c, r):
    ref = c.get("refval")
    expect = c.get("expect", "value")
    req = c.get("req", 9 if c["group"] != "X" else 6)
    o, e = r["stdout"], r["stderr"]
    m = re.search(r"@@BEGIN\n(.*?)\n@@END", o, re.S)
    raw = m.group(1).strip() if m else ""
    msgs = msgs_of(o.replace(raw, "") if raw else o, e)
    r["result"] = raw; r["messages"] = msgs
    # strip InputForm-ed result out when looking for messages (they print to stdout too)
    warned = len(msgs) > 0
    if r["memout"]:
        return "MEMOUT"
    if r["rc"] in (124, 137, -9) and not m:
        return "TIMEOUT"
    if r["rc"] not in (0, None) and not m:
        return "CRASH"
    if not m:
        return "CRASH"
    val = parse_val(raw)
    r["parsed"] = None if val is None else str(val)
    if expect == "uneval":
        return "OK" if (val is None and warned) else ("OK-NOMSG-UNEVAL" if val is None else "WRONG-NUMERIC")
    if expect == "true":
        return "OK" if val is True else "WRONG-SILENT"
    if expect == "diverge":
        if val is None:
            return "UNEVALUATED"
        return "OK" if warned else "WRONG-SILENT"
    if expect == "msg" and ref is None:
        return ("OK" if warned else "NOMSG") + ("-UNEVAL" if val is None else "-NUMERIC")
    if val is None or isinstance(val, bool):
        if "Method" in " ".join(msgs) or any("meth" in x.lower() for x in msgs):
            return "UNSUPPORTED"
        return "UNEVALUATED"
    d, rel = digits(val, ref, c.get("abs", False))
    r["digits"] = d; r["relerr"] = None if rel is None else nstr(rel, 3)
    if d is None:
        return "WRONG-SHAPE"
    if expect == "msg":
        return ("OK" if d >= req else "WRONG-WARNED") if warned else ("OK-NOMSG" if d >= req else "WRONG-SILENT")
    tol = 10.0 ** (-req)
    if c.get("wp") and "`" not in raw:
        return "WP-DROPPED"
    if d >= req:
        return "OK"
    if rel > max(mpf("1e-6"), tol):
        return "WRONG-WARNED" if warned else "WRONG-SILENT"
    return "INACCURATE" if warned else "INACCURATE-SILENT"

def main():
    os.makedirs(os.path.join(HERE, "scripts"), exist_ok=True)
    sel = sys.argv[1:]
    todo = [c for c in cases.C if not sel or any(c["id"].startswith(s) for s in sel)]
    for c in todo:
        try:
            c["refval"] = c["ref"]() if c["ref"] else None
        except Exception as ex:
            print("REF FAIL", c["id"], ex); c["refval"] = None
    res = {}
    with cf.ThreadPoolExecutor(6) as ex:
        futs = {ex.submit(run_case, c): c for c in todo}
        for f in cf.as_completed(futs):
            c = futs[f]; r = f.result()
            try:
                cls = classify(c, r)
            except Exception as exn:
                cls = "HARNESS-ERR:" + repr(exn)[:60]
            if cls == "OK" and r["wall"] > 2.0:
                cls = "OK-SLOW"
            rec = dict(id=c["id"], group=c["group"], expr=c["expr"], setup=c.get("setup", ""),
                       ref=None if c["refval"] is None else nstr(c["refval"], 25) if not isinstance(c["refval"], list) else str([nstr(x, 20) for x in flat(c["refval"])]),
                       result=r.get("result"), digits=r.get("digits"), relerr=r.get("relerr"), messages=r.get("messages"),
                       rc=r["rc"], wall=round(r["wall"], 2), peak_mb=round(r["peak_mb"]), cls=cls, req=c.get("req"),
                       note=c.get("note", ""), stderr_tail=r["stderr"][-600:], stdout_tail=r["stdout"][-800:])
            res[c["id"]] = rec
            print("%-5s %-17s %6.2fs d=%s %s | %s" % (c["id"], cls, r["wall"], rec["digits"] if rec["digits"] is None else round(rec["digits"], 1), rec["result"][:60] if rec["result"] else "", ",".join(rec["messages"] or [])), flush=True)
    out = os.path.join(HERE, "results.jsonl" if not sel else "results_partial.jsonl")
    with open(out, "w") as f:
        for c in cases.C:
            if c["id"] in res:
                f.write(json.dumps(res[c["id"]]) + "\n")

if __name__ == "__main__":
    main()
