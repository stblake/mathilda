#!/usr/bin/env python3
"""Certificate-witness ratchet (Bronstein campaign II, Phase 0).

Every "not elementary" certificate of the Bronstein and Trager packages is
thrown by throwNonElementary[reason, info].  A site is WITNESSED when its info
carries a replayable proof witness (src/internal/trager/Witness.m): a literal
"witness" -> key, a certificateRelayInfo[...] (a re-thrown inner certificate
whose witness is replayed), or a br*Witness[...] / *Witness[...] constructor.
failToList replays every witness before the certificate leaves the package,
so a witnessed certificate is checked by independent code.

This gate lists the UNWITNESSED sites, keyed by "file: reason prefix", and
diffs them against BASELINE.  A new unwitnessed site fails (a new certificate
path must ship with its witness); a BASELINE entry that is now witnessed (or
gone) is reported so the line can be deleted.  The ratchet only moves down;
the campaign's item 7 is done when BASELINE is empty.

Usage:  python3 tools/check_certificate_witnesses.py [--list]
"""
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
M_GLOBS = ["src/internal/bronstein/*.m", "src/internal/trager/*.m"]

# Unwitnessed certificate sites, "file: first 60 characters of the reason".
BASELINE = {
    # 2027-01-02, first run (witnessed then: the resultant criterion of
    # Residues.m and the relays).  Delete a line when its site gets a witness.
    'bronstein/BaseAlgebraic.m: non-constant residues (resultant criterion over the algebrai',
    'bronstein/BaseAlgebraic.m: why]',
    "bronstein/BaseCurve.m: no algebraic part: the Risch DE D b + j h' b = c has no solu",
    'bronstein/BaseCurve.m: no algebraic part: the limited integration problem has no so',
    'bronstein/BaseCurve.m: non-constant residues (resultant criterion over the algebrai',
    "bronstein/BaseTower.m: no algebraic part: the Risch DE D b + i w' b = p_i has no so",
    'bronstein/BaseTower.m: no algebraic part: the limited integration problem has no so',
    'bronstein/GeneralIntegrate.m: a coefficient of the polynomial part has no integral in the ',
    'bronstein/GeneralIntegrate.m: a principal part at a special place is not a derivative (Bro',
    'bronstein/GeneralIntegrate.m: the integrand minus its logarithmic part is not a derivative',
    'bronstein/GeneralLogPart.m: a residue at a special place is not constant (Bronstein 1990',
    'bronstein/GeneralLogPart.m: no relative differential with the residues and the expansion',
    'bronstein/GeneralLogPart.m: no residue at a place over th = infinity (Bronstein 1990, De',
    'bronstein/GeneralLogPart.m: the expansion of the logarithmic part at a special place doe',
    'bronstein/GeneralResidues.m: a residue is not constant (Bronstein 1990, Prop. 2.9)',
    'bronstein/Hypertangent.m: no algebraic part: the theta^1 coefficient of a weight-1 pol',
    'bronstein/LogPart.m: residue divisor is not torsion (N delta not principal at the',
    'bronstein/LogPart.m: residue divisor with special places is not torsion (N delta ',
    'bronstein/Pipeline.m: no algebraic part: the Risch DE D b + s b = c has no solutio',
    'bronstein/Pipeline.m: radicals equal up to a locally constant sign: the integrand ',
    'bronstein/Pipeline.m: reducible logarithm: a coefficient of the locally constant b',
    'bronstein/Pipeline.m: reducible logarithms: on the region where the branch differe',
    'bronstein/Pipeline.m: transcendental part has no elementary integral (ParallelMixe',
    'bronstein/Pipeline.m: transcendental part has no elementary integral (Risch)',
    'bronstein/Pipeline.m: transcendental part has no elementary integral (Risch, on th',
    'bronstein/Residues.m: residue at a special place undefined ([B] Def 2.21): an alge',
    'bronstein/Residues.m: residue at a special place undefined ([B] Def 2.21, Prop 2.2',
    'bronstein/Residues.m: residue at infinity undefined ([B] Def 2.10): a logarithm ov',
    'bronstein/Residues.m: residue at infinity undefined ([B] Def 2.10, Prop 2.11)',
    'bronstein/Residues.m: special residue undefined: ',
    'bronstein/Special.m: no reduction at theta = 0 ([B] Prop 2.18)',
    'bronstein/Special.m: no reduction at theta = infinity ([B] Prop 2.18)',
    'trager/ConstPoint.m: the Hermite remainder has a pole at infinity',
    'trager/ConstPoint.m: the Hermite remainder is a nonzero holomorphic differential ',
    'trager/ConstPoint.m: tragerConstPointHit]',
    'trager/GeneralPipeline.m: a trace functional of the residues gives a divisor of infini',
    'trager/GeneralPipeline.m: residue divisor of infinite order over Q(parameters): N delt',
    'trager/GeneralPipeline.m: residue divisor of infinite order: N delta is not principal ',
    'trager/GeneralPipeline.m: the Hermite remainder has a pole at infinity',
    'trager/GeneralPipeline.m: the Hermite remainder is a nonzero holomorphic differential ',
    'trager/GeneralPipeline.m: the remainder minus the logarithmic part is a nonzero holomo',
    'trager/GroebnerLogPart.m:  If[d["Engine"] === "Hermite", gbCertificateText[d["Ce',
    'trager/Pipeline.m: a trace functional of the residues gives a divisor of infini',
    'trager/Pipeline.m: the Hermite remainder has a pole at infinity',
    'trager/Pipeline.m: the Hermite remainder is a nonzero holomorphic differential ',
    'trager/Pipeline.m: the remainder minus the logarithmic part is a nonzero holomo',
    'trager/TorsionGeneral.m: residue divisor of infinite order: its only possible order ',
    'trager/TorsionGeneral.m: residue divisor of infinite order: its orders modulo ',
    'trager/TorsionModP.m: residue divisor of infinite order: its orders modulo ',
    'trager/TragerLogTerms.m: residue divisor is not a torsion point of the Jacobian',
}

WITNESS_MARKS = ('"witness"', "certificateRelayInfo[", "Witness[")


def strip_m_comments(text):
    """Blank (* ... *) comments (nested), keeping string literals and offsets."""
    out, depth, i, in_str = [], 0, 0, False
    while i < len(text):
        c = text[i]
        if depth == 0 and c == '"' and (i == 0 or text[i - 1] != "\\"):
            in_str = not in_str
        if not in_str and text.startswith("(*", i):
            depth += 1; out.append("  "); i += 2; continue
        if not in_str and depth and text.startswith("*)", i):
            depth -= 1; out.append("  "); i += 2; continue
        out.append(c if depth == 0 or c == "\n" else " ")
        i += 1
    return "".join(out)


def balanced_call(text, start):
    """The text of the call whose '[' is at text[start], brackets balanced
    outside string literals."""
    depth, i, in_str = 0, start, False
    while i < len(text):
        c = text[i]
        if c == '"' and text[i - 1] != "\\":
            in_str = not in_str
        elif not in_str:
            if c == "[":
                depth += 1
            elif c == "]":
                depth -= 1
                if depth == 0:
                    return text[start:i + 1]
        i += 1
    return text[start:]


def sites():
    """{key: (witnessed, line)} for every throwNonElementary call site."""
    res = {}
    for pat in M_GLOBS:
        for path in sorted(glob.glob(os.path.join(ROOT, pat))):
            rel = os.path.relpath(path, os.path.join(ROOT, "src/internal"))
            text = strip_m_comments(open(path, encoding="utf-8").read())
            for m in re.finditer(r"throwNonElementary\[", text):
                line_start = text.rfind("\n", 0, m.start()) + 1
                line = text[line_start:text.find("\n", m.start())]
                # the definition and the usage string, not call sites
                if "::usage" in line or re.match(r"\s*throwNonElementary\[reason_", line):
                    continue
                call = balanced_call(text, m.end() - 1)
                lit = re.match(r'\[\s*"((?:[^"\\]|\\.)*)"', call)
                reason = lit.group(1) if lit else re.sub(r"\s+", " ", call[1:61])
                key = "%s: %s" % (rel, reason[:60])
                witnessed = any(mark in call for mark in WITNESS_MARKS)
                lineno = text.count("\n", 0, m.start()) + 1
                prev = res.get(key)
                # several calls with one key: unwitnessed if any is
                res[key] = (witnessed and (prev is None or prev[0]), lineno)
    return res


def main():
    s = sites()
    unwitnessed = {k for k, (w, _) in s.items() if not w}
    witnessed = {k for k, (w, _) in s.items() if w}
    if "--list" in sys.argv:
        for k in sorted(unwitnessed):
            print("    %r," % k)
        return 0
    new = sorted(unwitnessed - BASELINE)
    stale = sorted(BASELINE - unwitnessed)
    print("certificate witnesses: %d sites, %d witnessed, %d unwitnessed (baseline %d)"
          % (len(s), len(witnessed), len(unwitnessed), len(BASELINE)))
    for k in stale:
        print("  witnessed now (delete from BASELINE): %s" % k)
    for k in new:
        print("  NEW unwitnessed certificate site: %s (line %d)" % (k, s[k][1]))
    if new:
        print("A new certificate path must carry a witness (certificateWitness, "
              "src/internal/trager/Witness.m), or a relay (certificateRelayInfo).")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
