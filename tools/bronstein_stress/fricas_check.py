#!/usr/bin/env python3
"""fricas_check.py -- cross-check Bronstein verdicts against FriCAS.

Reads a stress.py JSON results file, sends every case classed CERT ("not
elementary": on the random family a claim to check), FALSE_CERT, DECLINE or
TIMEOUT to FriCAS (integrate(f, x), 60 s each, one process per case), and
reports:
  DISAGREE     we certified "not elementary" but FriCAS returned an elementary
               closed form;
  AGREE        both say not elementary (FriCAS returns an unevaluated integral,
               or a closed form in a non-elementary special function: erf, Ei,
               li, ...);
  UNCHECKED    we certified and FriCAS gave no verdict (an error or a timeout):
               the certificate has NOT been cross-checked, and is not counted
               as an agreement;
  FRICAS-ONLY  we declined, FriCAS closed it elementarily (a coverage gap).
"""
import json, re, subprocess, sys

FRICAS = "/opt/local/bin/fricas"
# the non-elementary functions FriCAS's integrator answers in
SPECIAL = re.compile(r"\b(erf|erfi|Ei|li|Si|Ci|Shi|Chi|dilog|polylog|fresnelS|fresnelC|"
                     r"ellipticE|ellipticF|ellipticPi|lambertW|Gamma|besselJ|besselY|besselI|besselK)\s*\(")

def to_fricas(f):
    s = f.replace("Sqrt[", "sqrt(").replace("Log[", "log(").replace("E^", "%e^")
    s = s.replace("[", "(").replace("]", ")")
    return s

def fricas(f, timeout=60):
    """CLOSED (an elementary closed form), SPECIAL (a closed form in a
    non-elementary special function), UNEVAL (integral(...) left), ERROR
    (FriCAS's own 'implementation incomplete' and the like), TIMEOUT."""
    src = f")set messages autoload off\nr := integrate({to_fricas(f)}, x)\n)quit\n"
    try:
        p = subprocess.run([FRICAS, "-nosman"], input=src, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return "TIMEOUT"
    out = p.stdout.split("(1) ->", 1)[-1]
    if ">> Error" in out: return "ERROR"
    # an unevaluated integral prints as the integral sign with a dummy variable
    # (d%A), not as the word "integral"
    if "integral" in out or "%A" in out or "++" in out: return "UNEVAL"
    if "Type:" in out:
        # a closed form in a special function is FriCAS's own proof that the
        # integral is not elementary, not an elementary answer
        return "SPECIAL" if SPECIAL.search(out) else "CLOSED"
    return "ERROR"

def check(res):
    """Cross-check the stress results res (a list of dicts with cls/f/detail);
    records each verdict in r["fricas"] and returns the tag counts."""
    n = {"DISAGREE": 0, "AGREE": 0, "UNCHECKED": 0, "FRICAS-ONLY": 0, "BOTH-OPEN": 0}
    for r in res:
        if r["cls"] not in ("CERT", "FALSE_CERT", "DECLINE", "TIMEOUT"): continue
        fr = fricas(r["f"])
        if r["cls"] in ("CERT", "FALSE_CERT"):
            tag = {"CLOSED": "DISAGREE", "UNEVAL": "AGREE", "SPECIAL": "AGREE"}.get(fr, "UNCHECKED")
        else:
            tag = "FRICAS-ONLY" if fr == "CLOSED" else "BOTH-OPEN"
        n[tag] += 1
        r["fricas"] = tag
        if tag in ("DISAGREE", "FRICAS-ONLY", "UNCHECKED"):
            print(f"{tag:11s} fricas={fr:7s} ours={r['cls']}:{r['detail'][:80]}\n    {r['f'][:200]}", flush=True)
    print(n)
    return n

def main():
    n = check(json.load(open(sys.argv[1])))
    sys.exit(1 if n["DISAGREE"] else 0)

if __name__ == "__main__":
    main()
