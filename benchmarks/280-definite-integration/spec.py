"""spec.py -- the record constructor shared by the family files of benchmark 280.

A family file (families/<name>.py) defines FAMILY (the id prefix and corpus file
name), TITLE, and RECORDS, a list built with rec():

    rec("1/(1 + x^2)", ("x", "-Infinity", "Infinity"), "Pi", src="classical")
    rec("Exp[-a x]", ("x", "0", "Infinity"), "1/a", assum="a > 0",
        samples=[{"a": "2"}, {"a": "7/3"}], src="classical")
    rec("1/x", ("x", "0", "1"), DIVERGENT, src="classical")
    rec("1/(x (x^2 + 1))", ("x", "-1", "2"), "Log[2]/2 ...", opts=["PrincipalValue -> True"],
        pv=["0"])

Arguments (all surface-syntax strings, the language's own InputForm):
  f         the integrand;
  lim       ("x", lo, hi) or a list of such triples (an iterated integral, outer
            variable first, exactly as Integrate takes them);
  exp       the exact value, DIVERGENT for a divergent integral, or a
            ConditionalExpression for a GenerateConditions record;
  assum     the Assumptions (put into the Integrate call too); "True" for none;
  samples   parameter points inside the assumptions at which the value is
            checked (required when f or exp has a free parameter);
  outside   parameter points where the integral diverges (cond records: the
            returned condition must be False there);
  opts      extra Integrate options (PrincipalValue -> True, GenerateConditions -> True);
  pts       interior points where the integrand is singular or not smooth
            (breakpoints for the numeric oracles);
  pv        interior poles for a principal-value record (the mpmath oracle
            integrates the symmetrised integrand around each);
  osc       angular frequency for mpmath.quadosc on an infinite oscillatory range;
  per       a period P for an integrand with infinitely many kinks or jumps on
            [a, oo): the mpmath oracle sums quad over [a + k P, a + (k+1) P]
            with mpmath.nsum (series acceleration);
  src       the table entry or "derived"/"classical", with the derivation when
            not obvious;
  d         difficulty: easy, medium, hard.
"""

DIVERGENT = "DIVERGENT"


def rec(f, lim, exp, assum="True", samples=None, outside=None, opts=None, pts=None, pv=None, osc=None,
        src="classical", d="medium", note="", tol=None, kind=None, per=None):
    if isinstance(lim, tuple):
        lims = [list(lim)]
    else:
        lims = [list(t) for t in lim]
    opts = list(opts or [])
    if kind is None:
        if exp == DIVERGENT:
            kind = "divergent"
        elif any(o.replace(" ", "").startswith("PrincipalValue->True") for o in opts):
            kind = "pv"
        elif exp.startswith("ConditionalExpression["):
            kind = "cond"
        else:
            kind = "value"
    assert d in ("easy", "medium", "hard"), d
    return {
        "integrand": f, "lims": lims, "expected": exp, "assumptions": assum,
        "samples": samples or [], "outside": outside or [], "opts": opts,
        "pts": pts or [], "pv": pv or [], "osc": osc, "source": src, "difficulty": d,
        "kind": kind, "note": note, "tol": tol, "per": per,
    }


def integrate_text(r):
    """The held Integrate call of a record, as surface syntax."""
    lims = ", ".join("{" + ", ".join(t) + "}" for t in r["lims"])
    extra = list(r["opts"])
    if r["assumptions"] not in ("True", "", None):
        extra.append(f"Assumptions -> {r['assumptions']}")
    tail = "".join(", " + o for o in extra)
    return f"Integrate[{r['integrand']}, {lims}{tail}]"


def without(records, dupes):
    """records minus those whose integrand text (or (integrand, assumptions)
    pair) is in dupes: records kept in another family file instead, listed so the
    corpus has no duplicate."""
    def hit(r):
        return r["integrand"] in dupes or (r["integrand"], r["assumptions"]) in dupes
    return [r for r in records if not hit(r)]
