"""corpus.py -- the algebraic-curves stress corpus (benchmark 268).

Writes corpus.jsonl: one curve (or curve pair) per line,

    {"id", "family", "f": "<poly in x, y>", "F": "<homogenised in x, y, z>", "deg",
     "expect": {"genus": g, "src": "<why>"} | {}, "tests": [...], ...task data}

Deterministic: every random family draws from its own seeded generator, so the
corpus is identical run to run and a case id always names the same curve.

The "expect" genus, when present, comes from a closed formula that none of the
systems under test is asked to evaluate: (d-1)(d-2)/2 for a smooth plane curve,
floor((n-1)/2) for y^2 = squarefree P of degree n, the superelliptic
Riemann-Hurwitz count, and Baker's interior-point count for a Newton polygon
(that one is only an upper bound unless the coefficients are non-degenerate,
so it is marked "soft").

Tests named per case:
  genus sing ib diff hyp   -- every curve
  j weier periods abel     -- genus 1
  igusa                    -- genus 2 hyperelliptic models (Pari genus2igusa)
  gaps                     -- dimensions l(kP), k = 0..2g+1, at a rational place P (AXIOM lBasis)
  mono                     -- monodromy cycle types vs Puiseux ramification (genus >= 1)
  intersect                -- curve pairs (FriCAS-free: Pari resultants, AXIOM intersectionDivisor)
"""
import json
import os
import random
import sys
from fractions import Fraction

import sympy as sp

x, y, z = sp.symbols("x y z")
HERE = os.path.dirname(os.path.abspath(__file__))


def s(e):
    """A polynomial as text every system parses: explicit * and ^, no spaces."""
    t = str(sp.expand(e)).replace("**", "^").replace(" ", "")
    return t


def homog(f):
    p = sp.Poly(sp.expand(f), x, y)
    d = p.total_degree()
    return sp.expand(sum(c * x**i * y**j * z**(d - i - j) for (i, j), c in p.terms())), d


def irreducible(f):
    fl = sp.factor_list(sp.expand(f))[1]
    return len(fl) == 1 and fl[0][1] == 1


def rand_poly_x(rng, deg, lo=-4, hi=4, monic=False):
    while True:
        cs = [rng.randint(lo, hi) for _ in range(deg + 1)]
        if monic:
            cs[-1] = 1
        if cs[-1] != 0:
            return sum(c * x**i for i, c in enumerate(cs))


def rational_points(f, box=6, want=3):
    """Small rational affine points of f, by x0 = p/q with |p|, q <= box."""
    pts = []
    seen = set()
    for q in range(1, box + 1):
        for p in range(-box, box + 1):
            x0 = sp.Rational(p, q)
            if x0 in seen:
                continue
            seen.add(x0)
            g = sp.Poly(sp.expand(f.subs(x, x0)), y)
            if g.degree() <= 0:
                continue
            for r in sp.roots(g, filter="Q"):
                pt = (x0, sp.Rational(r))
                # smooth point only
                fx, fy = sp.diff(f, x).subs({x: pt[0], y: pt[1]}), sp.diff(f, y).subs({x: pt[0], y: pt[1]})
                if fx != 0 or fy != 0:
                    pts.append(pt)
                if len(pts) >= want:
                    return pts
    return pts


def ptxt(pt):
    return "{" + ",".join(str(c) for c in pt) + "}"


CASES = []


def add(cid, family, f, expect=None, tests=None, **extra):
    f = sp.expand(f)
    F, d = homog(f)
    rec = {"id": cid, "family": family, "f": s(f), "F": s(F), "deg": int(d),
           "ydeg": int(sp.Poly(f, y).degree()), "expect": expect or {},
           "tests": tests or ["genus", "sing", "ib", "diff", "hyp"]}
    lc = sp.Poly(f, y).LC()
    if sp.Poly(lc, x).degree() > 0 or lc not in (1, -1):
        n = sp.Poly(f, y).degree()
        fm = sp.expand(sp.cancel(lc**(n - 1) * f.subs(y, y / lc)))
        rec["fm"], rec["lc"] = s(fm), s(lc)
    rec.update(extra)
    CASES.append(rec)


def base_tests(g):
    t = ["genus", "sing", "ib", "diff", "hyp"]
    if g is not None and g >= 1:
        t.append("mono")
    return t


# ---------------------------------------------------------------- smooth plane curves
def smooth_family():
    rng = random.Random(1001)
    for d in (3, 4, 5, 6):
        for k in range(5 if d < 6 else 4):
            while True:
                f = sum(rng.choice([c for c in range(-3, 4) if c != 0]) * x**i * y**j
                        for i in range(d + 1) for j in range(d + 1 - i))
                if irreducible(f):
                    break
            g = (d - 1) * (d - 2) // 2
            add(f"smooth-d{d}-{k}", "smooth", f, {"genus": g, "src": "smooth plane (if nonsingular)", "soft": True},
                base_tests(g))


# ---------------------------------------------------------------- hyperelliptic y^2 = P
def hyper_family():
    rng = random.Random(2002)
    for n in range(3, 11):
        for k in range(2):
            while True:
                P = rand_poly_x(rng, n)
                if sp.degree(sp.gcd(P, sp.diff(P, x)), x) == 0:
                    break
            g = (n - 1) // 2
            add(f"hyper-n{n}-{k}", "hyperelliptic", y**2 - P, {"genus": g, "src": "y^2 = squarefree P"},
                base_tests(g) + (["igusa"] if g == 2 else []), P=s(P))
    # y^2 + Q y = P (Pari's [P, Q] model), genus 2
    for k in range(4):
        while True:
            P = rand_poly_x(rng, 5 + (k % 2))
            Q = rand_poly_x(rng, rng.randint(1, 3), -2, 2)
            D = sp.expand(Q**2 + 4 * P)
            if sp.degree(D, x) in (5, 6) and sp.degree(sp.gcd(D, sp.diff(D, x)), x) == 0:
                break
        add(f"hyperPQ-{k}", "hyperelliptic", y**2 + Q * y - P, {"genus": 2, "src": "y^2+Qy=P, Q^2+4P squarefree"},
            base_tests(2) + ["igusa"], P=s(P), Q=s(Q))
    # a singular model: y^2 = P * S^2 (nodes at the roots of S)
    for k in range(4):
        while True:
            P = rand_poly_x(rng, 5 + (k % 3))
            S = rand_poly_x(rng, 1 + k % 2, -3, 3, monic=True)
            if sp.degree(sp.gcd(P * S, sp.diff(P * S, x)), x) == 0:
                break
        n = sp.degree(P, x)
        g = (n - 1) // 2
        add(f"hyperSing-{k}", "hyperelliptic-singular", y**2 - sp.expand(P * S**2),
            {"genus": g, "src": "y^2 = P S^2, P squarefree"}, base_tests(g))


# ---------------------------------------------------------------- superelliptic y^m = prod (x - a_i)^k_i
def super_family():
    rng = random.Random(3003)
    from math import gcd
    for m in (3, 4, 5, 6, 7):
        for k in range(3):
            while True:
                r = rng.randint(2, 5)
                roots = rng.sample(range(-5, 6), r)
                mults = [rng.randint(1, m - 1) for _ in range(r)]
                gg = m
                for e in mults:
                    gg = gcd(gg, e)
                if gg == 1:
                    break
            P = sp.expand(sp.prod([(x - a)**e for a, e in zip(roots, mults)]))
            N = sum(mults)
            ram = sum(m - gcd(m, e) for e in mults) + (m - gcd(m, N))
            g = int((ram - 2 * m + 2) // 2)
            add(f"super-m{m}-{k}", "superelliptic", y**m - P, {"genus": g, "src": "superelliptic Riemann-Hurwitz"},
                base_tests(g))


# ---------------------------------------------------------------- singular curves
def singular_family():
    from math import gcd
    for p, q in [(2, 3), (2, 5), (3, 4), (3, 5), (3, 7), (4, 5), (5, 7), (4, 9), (6, 7)]:
        add(f"cusp-{p}-{q}", "singular", y**p - x**q, {"genus": 0, "src": "y^p = x^q, gcd 1"}, base_tests(0))
    # higher Puiseux characteristic: (y^2 - x^3)^2 - x^a y^b
    for a, b in [(5, 1), (7, 0), (6, 1), (4, 2)]:
        f = (y**2 - x**3)**2 - x**a * y**b
        if irreducible(f):
            add(f"char2-{a}-{b}", "singular", f, {}, base_tests(1))
    # ordinary k-fold points + generic higher terms
    rng = random.Random(4004)
    for k in (2, 3, 4):
        for d in (k + 1, k + 2):
            while True:
                slopes = rng.sample(range(-4, 5), k)
                f = sp.prod([y - a * x for a in slopes]) + sum(
                    rng.choice([-2, -1, 1, 2]) * x**i * y**(d - i) for i in range(d + 1))
                if irreducible(f):
                    break
            g = (d - 1) * (d - 2) // 2 - k * (k - 1) // 2
            add(f"ordinary-k{k}-d{d}", "singular", f,
                {"genus": g, "src": "one ordinary k-fold point (if otherwise smooth)", "soft": True}, base_tests(g))
    named = [
        ("tacnode", y**2 - x**4 + y**3, None),
        ("ramphoid", (y - x**2)**2 - x**5, 0),
        ("lemniscate", (x**2 + y**2)**2 - (x**2 - y**2), 0),
        ("cardioid", (x**2 + y**2 + 2 * x)**2 - 4 * (x**2 + y**2), 0),
        ("deltoid", (x**2 + y**2)**2 + 18 * (x**2 + y**2) - 8 * x**3 + 24 * x * y**2 - 27, 0),
        ("rose4", (x**2 + y**2)**3 - 4 * x**2 * y**2, 0),
        ("trifolium", (x**2 + y**2)**2 - x**3 + 3 * x * y**2, 0),
        ("bicorn", y**2 * (1 - x**2) - (x**2 + 2 * y - 1)**2, 0),
        ("ampersand", (y**2 - x**2) * (x - 1) * (2 * x - 3) - 4 * (x**2 + y**2 - 2 * x)**2, 0),
        ("dp-1", y**3 + 2 * x**3 * y - x**7, None),          # Deconinck-Patterson style
        ("dp-2", y**5 + x**4 * y**2 + x**3, None),
        ("nodal-cubic", y**2 - x**3 - x**2, 0),
        ("cuspidal-quartic-inf", x**4 - y**3, 0),
        ("sing-at-inf", x**2 * y**2 - x**2 - y**2 + 1 + x * y, None),
        ("vertical-asym", x * y**3 + y + x**2, None),
        ("nonmonic-1", (x**2 + 1) * y**3 + x * y + 1, None),
        ("nonmonic-2", (x - 1)**2 * y**2 - x**3 - 1, None),
        ("highmult", y**6 - x**4 * (x - 1)**3 + x**7 * y, None),
    ]
    for nm, f, g in named:
        add(f"named-{nm}", "singular", f, {"genus": g, "src": "classical"} if g is not None else {},
            base_tests(g if g is not None else 1))


# ---------------------------------------------------------------- Newton polygon (Baker)
def lattice_interior(pts):
    """# interior lattice points of the convex hull of pts (Pick: A = I + B/2 - 1)."""
    from sympy import convex_hull, Point2D
    hull = convex_hull(*[Point2D(a, b) for a, b in pts])
    if not hasattr(hull, "vertices"):
        return 0
    vs = hull.vertices
    A2 = abs(sum(vs[i].x * vs[(i + 1) % len(vs)].y - vs[(i + 1) % len(vs)].x * vs[i].y for i in range(len(vs))))
    B = sum(sp.gcd(abs(vs[(i + 1) % len(vs)].x - vs[i].x), abs(vs[(i + 1) % len(vs)].y - vs[i].y))
            for i in range(len(vs)))
    return int((A2 - B + 2) // 2)


def newton_family():
    rng = random.Random(5005)
    k = 0
    while k < 20:
        m = rng.randint(4, 7)
        supp = set()
        supp.add((0, rng.randint(2, 5)))        # some pure y power
        supp.add((rng.randint(2, 7), 0))        # some pure x power
        for _ in range(m):
            supp.add((rng.randint(0, 6), rng.randint(0, 5)))
        f = sum(rng.choice([-3, -2, -1, 1, 2, 3]) * x**i * y**j for i, j in supp)
        if sp.degree(f, y) < 2 or not irreducible(f):
            continue
        g = lattice_interior(list(sp.Poly(f, x, y).monoms()))
        add(f"newton-{k}", "newton", f, {"genus": int(g), "src": "Baker interior points", "soft": True}, base_tests(g))
        k += 1


# ---------------------------------------------------------------- classic named curves of positive genus
def classic_family():
    for n in range(3, 9):
        g = (n - 1) * (n - 2) // 2
        add(f"fermat-{n}", "classic", x**n + y**n - 1, {"genus": g, "src": "Fermat"},
            base_tests(g) + (["gaps"] if 2 <= g <= 6 else []), gap_point="{1,0,1}")
    add("klein", "classic", x**3 * y + y**3 + x, {"genus": 3, "src": "Klein quartic"}, base_tests(3) + ["gaps"],
        gap_point="{0,0,1}")
    add("trott", "classic", 144 * (x**4 + y**4) - 225 * (x**2 + y**2) + 350 * x**2 * y**2 + 81,
        {"genus": 3, "src": "smooth quartic"}, base_tests(3))
    add("picard-1", "classic", y**3 - x**4 - 1, {"genus": 3, "src": "Picard curve"}, base_tests(3) + ["gaps"],
        gap_point="{0,1,0}")
    add("picard-2", "classic", y**3 - (x**4 - 2 * x + 1), {"genus": 3, "src": "Picard curve"}, base_tests(3))
    add("wiman-6", "classic", x**6 + y**6 + 1 + (x**2 + y**2 + 1) * (x**4 + y**4 + 1 - y**2 - x**2 * y**2 - x**2)
        - 12 * x**2 * y**2, {}, base_tests(10))
    add("bring-like", "classic", y**5 - x * (x - 1) * (x + 1), {"genus": 4, "src": "superelliptic"},
        base_tests(4))
    add("hurwitz-7", "classic", y**7 - x * (x - 1)**2, {"genus": 3, "src": "superelliptic"}, base_tests(3))
    # Weierstrass gaps on hyperelliptic models
    add("gap-hyp5", "classic", y**2 - x**5 + x - 1, {"genus": 2, "src": "hyperelliptic"}, base_tests(2) + ["gaps"],
        gap_point="{0,1,0}")
    add("gap-hyp7", "classic", y**2 - x**7 - 2 * x + 3, {"genus": 3, "src": "hyperelliptic"},
        base_tests(3) + ["gaps"], gap_point="{1,0,1}")
    add("gap-hyp6", "classic", y**2 - x**6 - x - 1, {"genus": 2, "src": "hyperelliptic"}, base_tests(2) + ["gaps"],
        gap_point="{0,1,1}")


# ---------------------------------------------------------------- genus one (Pari ellfromeqn / ellj / periods)
def genus_one_family():
    weier = [
        ("11a1", y**2 + y - (x**3 - x**2 - 10 * x - 20)),
        ("37a1", y**2 + y - (x**3 - x)),
        ("389a1", y**2 + y - (x**3 + x**2 - 2 * x)),
        ("5077a1", y**2 + y - (x**3 - 7 * x + 6)),
        ("ws-1", y**2 - (x**3 - x)),
        ("ws-2", y**2 - (x**3 + 17)),
        ("ws-3", y**2 - (x**3 - 2 * x + 1)),
        ("ws-4", y**2 + x * y - (x**3 - x**2 - 2 * x)),
        ("ws-5", y**2 - (x**3 + x**2 + x + 1)),
        ("ws-6", y**2 + x * y + y - (x**3 - x**2)),
        ("ws-cm-1728", y**2 - x**3 - 4 * x),
        ("ws-cm-0", y**2 - x**3 - 7),
    ]
    quart = [
        ("q-1", y**2 - (x**4 + 1)),
        ("q-2", y**2 - (x**4 - 2 * x**3 + 3 * x + 1)),
        ("q-3", y**2 - (2 * x**4 - x**2 + 2 * x + 1)),
        ("q-4", y**2 - (x**4 + x**3 + x**2 + x + 1)),
        ("q-5", y**2 - (x * (x - 1) * (x - 2) * (x - 3) + 2)),
    ]
    cubics = [
        ("c-fermat3", x**3 + y**3 - 1),
        ("c-1", x**3 + y**3 + x * y - 1),
        ("c-2", x**3 + 2 * y**3 - 3 * x * y + x - 1),
        ("c-3", x**2 * y + y**2 * x + x + y + 1 + x**3),
        ("c-4", x**3 - y**3 + x**2 - 2 * y + 1),
        ("c-5", y**3 + x**2 * y - x**3 + 2 * x * y + y + 1),
    ]
    biquad = [
        ("bq-1", x**2 * y**2 + x**2 + y**2 - 3),
        ("bq-2", x**2 * y**2 - 2 * x**2 + 3 * y**2 + x * y - 1),
    ]
    for nm, f in weier + quart + cubics + biquad:
        pts = rational_points(f, 6, 3)
        t = base_tests(1) + ["j", "weier", "periods"]
        extra = {}
        if len(pts) >= 2 and nm.startswith(("ws", "11", "37", "389", "5077")):
            t.append("abel")
            extra["abel_pts"] = [ptxt(p) for p in pts[:3]]
        if pts:
            extra["wpoint"] = ptxt(pts[0])
        add(f"g1-{nm}", "genus1", f, {"genus": 1, "src": "genus-one model"}, t, **extra)


# ---------------------------------------------------------------- intersections
def intersect_family():
    pairs = [
        ("tangent-line", y**2 - x**3 - x - 1, y - 1),            # (0,1): tangent
        ("flex-line", y - x**3, y),                              # I = 3
        ("highcontact", y - x**2, y - x**2 - x**5),              # I = 5 at 0, plus at infinity
        ("cusp-parabola", y**2 - x**3, y - x**2),
        ("node-line", y**2 - x**2 - x**3, y - 2 * x),
        ("two-cusps", y**2 - x**3, x**2 - y**3),                  # I = 4 at 0
        ("circle-cubic", y**2 - x**3 - 1, x**2 + y**2 - 4),
        ("conic-conic", x**2 + 2 * y**2 - 3, 2 * x**2 + y**2 - 3),
        ("tangent-conics", x**2 + y**2 - 1, x**2 + 4 * y**2 + 2 * x - 3),  # touch at (1,0)? (-1? check)
        ("klein-line", x**3 * y + y**3 + x, x),
        ("quartic-quartic", x**4 + y**4 - 1, x**4 - y**4 - x * y),
        ("tacnode-line", y**2 - x**4 + y**3, y),
        ("inf-common", y**2 - x**3 - x, y**2 - x**3 + 2 * x),     # common points at infinity
        ("fermat-cubic-quartic", x**3 + y**3 - 1, x**4 + y**4 - 2),
        ("lemniscate-circle", (x**2 + y**2)**2 - (x**2 - y**2), x**2 + y**2 - sp.Rational(1, 2)),
    ]
    rng = random.Random(6006)
    for k in range(10):
        while True:
            d1, d2 = rng.randint(2, 4), rng.randint(1, 4)
            f = sum(rng.randint(-3, 3) * x**i * y**j for i in range(d1 + 1) for j in range(d1 + 1 - i))
            g = sum(rng.randint(-3, 3) * x**i * y**j for i in range(d2 + 1) for j in range(d2 + 1 - i))
            if (sp.degree(f, y) >= 1 and sp.Poly(f, x, y).total_degree() == d1 and
                    sp.Poly(g, x, y).total_degree() == d2 and irreducible(f) and sp.gcd(f, g) == 1):
                break
        pairs.append((f"random-{k}", f, g))
    for nm, f, g in pairs:
        f, g = sp.expand(f), sp.expand(g)
        Fh, d1 = homog(f)
        Gh, d2 = homog(g)
        CASES.append({"id": f"int-{nm}", "family": "intersect", "f": s(f), "g": s(g), "F": s(Fh), "G": s(Gh),
                      "deg": int(d1), "deg2": int(d2), "ydeg": int(sp.Poly(f, y).degree()),
                      "expect": {"bezout": int(d1 * d2)}, "tests": ["intersect"]})


def main():
    smooth_family()
    hyper_family()
    super_family()
    singular_family()
    newton_family()
    classic_family()
    genus_one_family()
    intersect_family()
    ids = [c["id"] for c in CASES]
    assert len(ids) == len(set(ids)), "duplicate ids"
    out = os.path.join(HERE, "corpus.jsonl")
    with open(out, "w") as fh:
        for c in CASES:
            fh.write(json.dumps(c, default=lambda o: int(o) if getattr(o, "is_Integer", False) else str(o)) + "\n")
    fams = {}
    for c in CASES:
        fams[c["family"]] = fams.get(c["family"], 0) + 1
    print(f"{len(CASES)} cases -> {out}: " + ", ".join(f"{k} {v}" for k, v in fams.items()))


if __name__ == "__main__":
    main()
