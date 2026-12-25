"""fullform.py -- read a FullForm string printed by Mathilda and evaluate it with
mpmath, independently of Mathilda's own numerics.

Used twice by benchmark 280: by verify.py, to integrate each corpus integrand with
mpmath.quad and to evaluate each expected closed form, and by run.py, to evaluate
Mathilda's answer as a second opinion beside Mathilda's own N[].

    tree = parse("Plus[1, Times[-1, Power[x, 2]]]")
    f = compile_fn(tree, ["x"])          # f(mpf) -> mpc/mpf
    v = evaluate(tree, {})               # closed form, no free variables

Branch conventions follow the principal branches of the surface language
(Power via exp(w log z), Log principal, ArcTan with one argument, EllipticK[m]
in the parameter m, FresnelS/C normalised with pi/2, Gamma[a, z] upper
incomplete).  An unknown head raises Unsupported.
"""
import re

import mpmath
from mpmath import mp

TOKEN = re.compile(r'\s*(?:(?P<num>-?\d+\.?\d*(?:`[\d.]*)?(?:\*\^-?\d+)?)|(?P<str>"(?:[^"\\]|\\.)*")|'
                   r'(?P<sym>[A-Za-z$][A-Za-z0-9$`]*)|(?P<p>[\[\],]))')


class Unsupported(Exception):
    pass


def parse(s):
    """FullForm text -> nested tuples: ('Head', [args]) for a call, int/str/float
    leaves, ('sym', name) for a symbol."""
    pos = 0
    toks = []
    s = s.strip()
    while pos < len(s):
        m = TOKEN.match(s, pos)
        if not m or m.end() == pos:
            raise Unsupported(f"cannot tokenise at {s[pos:pos + 30]!r}")
        pos = m.end()
        if m.group("num") is not None:
            t = m.group("num")
            if re.fullmatch(r"-?\d+", t):
                toks.append(("int", int(t)))
            else:
                t = re.sub(r"`[\d.]*", "", t).replace("*^", "e")
                toks.append(("real", t))
        elif m.group("str") is not None:
            toks.append(("str", m.group("str")[1:-1]))
        elif m.group("sym") is not None:
            toks.append(("sym", m.group("sym")))
        else:
            toks.append(("p", m.group("p")))
    i = 0

    def expr():
        nonlocal i
        t = toks[i]
        i += 1
        if t[0] == "p":
            raise Unsupported("unexpected punctuation")
        node = t
        while i < len(toks) and toks[i] == ("p", "["):
            i += 1
            args = []
            if toks[i] == ("p", "]"):
                i += 1
            else:
                while True:
                    args.append(expr())
                    if toks[i] == ("p", ","):
                        i += 1
                        continue
                    if toks[i] == ("p", "]"):
                        i += 1
                        break
                    raise Unsupported("bad argument list")
            node = ("call", node, args)
        return node

    out = expr()
    if i != len(toks):
        raise Unsupported("trailing tokens")
    return out


def head_name(node):
    if node[0] == "call" and node[1][0] == "sym":
        return node[1][1]
    return None


INF = mpmath.inf


def _cmp(op):
    def f(*a):
        a = [mpmath.re(x) if isinstance(x, mpmath.mpc) and x.imag == 0 else x for x in a]
        return all(op(a[k], a[k + 1]) for k in range(len(a) - 1))
    return f


def _power(b, e):
    if b == 0:
        if isinstance(e, (int,)) or (mpmath.im(e) == 0 and mpmath.re(e) > 0):
            return mpmath.mpf(0) if mpmath.re(e) > 0 else (mpmath.mpf(1) if e == 0 else mpmath.inf)
    if isinstance(e, int):
        return mpmath.mpmathify(b) ** e
    if isinstance(b, int) and isinstance(e, mpmath.mpf) is False and isinstance(e, mpmath.mpc) is False:
        pass
    b = mpmath.mpmathify(b)
    e = mpmath.mpmathify(e)
    if mpmath.im(b) == 0 and mpmath.re(b) > 0 and mpmath.im(e) == 0:
        return mpmath.power(mpmath.re(b), mpmath.re(e))
    if mpmath.im(e) == 0 and mpmath.re(e) == int(mpmath.re(e)):
        return mpmath.power(b, int(mpmath.re(e)))
    return mpmath.exp(e * mpmath.log(b))


def _sign(x):
    x = mpmath.mpmathify(x)
    if mpmath.im(x) == 0:
        return mpmath.sign(mpmath.re(x))
    return x / abs(x)


def _real(x):
    x = mpmath.mpmathify(x)
    if mpmath.im(x) != 0:
        raise Unsupported("real function of a complex number")
    return mpmath.re(x)


def _piecewise(pairs, default=0):
    raise AssertionError  # handled lazily in ev()


def _arctan(*a):
    if len(a) == 1:
        return mpmath.atan(a[0])
    x, y = a
    return mpmath.atan2(_real(y), _real(x))


def _log(*a):
    if len(a) == 1:
        return mpmath.log(a[0])
    return mpmath.log(a[1]) / mpmath.log(a[0])


def _gamma(*a):
    if len(a) == 1:
        return mpmath.gamma(a[0])
    if len(a) == 2:
        return mpmath.gammainc(a[0], a[1])
    return mpmath.gammainc(a[0], a[1], a[2])


def _zeta(*a):
    return mpmath.zeta(*a)


def _polygamma(*a):
    if len(a) == 1:
        return mpmath.digamma(a[0])
    return mpmath.psi(a[0], a[1])


def _round(x):
    x = _real(x)
    return mpmath.nint(x)


def _clip(x, lim=None):
    lo, hi = (-1, 1) if lim is None else lim
    x = _real(x)
    return lo if x < lo else (hi if x > hi else x)


def _ellk(m):
    return mpmath.ellipk(m)


def _beta(*a):
    if len(a) == 2:
        return mpmath.beta(*a)
    return mpmath.betainc(a[1], a[2], 0, a[0])


def _fresnels(x):
    return mpmath.fresnels(x)


def _surd(x, n):
    x = _real(x)
    n = int(n)
    if x < 0 and n % 2 == 1:
        return -mpmath.root(-x, n)
    return mpmath.root(x, n)


def _unitstep(*a):
    return 1 if all(_real(x) >= 0 for x in a) else 0


def _theta(*a):
    return 1 if all(_real(x) > 0 for x in a) else (mpmath.mpf(1) / 2 if any(_real(x) == 0 for x in a) else 0)


def _root_unsupported(*a):
    raise Unsupported("Root")


FUN = {
    "Sin": mpmath.sin, "Cos": mpmath.cos, "Tan": mpmath.tan, "Cot": mpmath.cot, "Sec": mpmath.sec,
    "Csc": mpmath.csc, "Sinh": mpmath.sinh, "Cosh": mpmath.cosh, "Tanh": mpmath.tanh,
    "Coth": mpmath.coth, "Sech": mpmath.sech, "Csch": mpmath.csch,
    "ArcSin": mpmath.asin, "ArcCos": mpmath.acos, "ArcTan": _arctan, "ArcCot": mpmath.acot,
    "ArcSec": mpmath.asec, "ArcCsc": mpmath.acsc, "ArcSinh": mpmath.asinh, "ArcCosh": mpmath.acosh,
    "ArcTanh": mpmath.atanh, "ArcCoth": mpmath.acoth, "ArcSech": mpmath.asech, "ArcCsch": mpmath.acsch,
    "Exp": mpmath.exp, "Log": _log, "Sqrt": mpmath.sqrt,
    "Gamma": _gamma, "LogGamma": mpmath.loggamma, "Beta": _beta, "Zeta": _zeta,
    "PolyLog": lambda s, z: mpmath.polylog(s, z), "PolyGamma": _polygamma,
    "Erf": lambda *a: mpmath.erf(a[0]) if len(a) == 1 else mpmath.erf(a[1]) - mpmath.erf(a[0]),
    "Erfc": mpmath.erfc, "Erfi": mpmath.erfi,
    "ExpIntegralEi": mpmath.ei, "ExpIntegralE": lambda n, z: mpmath.expint(n, z),
    "SinIntegral": mpmath.si, "CosIntegral": mpmath.ci, "SinhIntegral": mpmath.shi,
    "CoshIntegral": mpmath.chi, "LogIntegral": mpmath.li,
    "BesselJ": mpmath.besselj, "BesselY": mpmath.bessely, "BesselI": mpmath.besseli,
    "BesselK": mpmath.besselk,
    "HankelH1": mpmath.hankel1, "HankelH2": mpmath.hankel2,
    "SphericalBesselJ": lambda n, z: mpmath.spherical_besselj(n, z) if hasattr(mpmath, "spherical_besselj")
    else mpmath.sqrt(mpmath.pi / (2 * z)) * mpmath.besselj(n + mpmath.mpf(1) / 2, z),
    "StruveH": mpmath.struveh, "StruveL": mpmath.struvel,
    "AiryAi": mpmath.airyai, "AiryBi": mpmath.airybi,
    "AiryAiPrime": lambda z: mpmath.airyai(z, derivative=1),
    "AiryBiPrime": lambda z: mpmath.airybi(z, derivative=1),
    "EllipticK": _ellk, "EllipticE": lambda *a: mpmath.ellipe(*a),
    "EllipticF": mpmath.ellipf, "EllipticPi": lambda *a: mpmath.ellippi(*a),
    "FresnelS": _fresnels, "FresnelC": mpmath.fresnelc,
    "Hypergeometric2F1": mpmath.hyp2f1, "Hypergeometric1F1": mpmath.hyp1f1,
    "Hypergeometric0F1": mpmath.hyp0f1,
    "HypergeometricPFQ": lambda a, b, z: mpmath.hyper(a, b, z),
    "HypergeometricU": mpmath.hyperu,
    "ProductLog": lambda *a: mpmath.lambertw(a[0]) if len(a) == 1 else mpmath.lambertw(a[1], int(a[0])),
    "Abs": lambda x: abs(x), "Sign": _sign, "Floor": lambda x: mpmath.floor(_real(x)),
    "Ceiling": lambda x: mpmath.ceil(_real(x)), "Round": _round,
    "IntegerPart": lambda x: int(_real(x)), "FractionalPart": lambda x: _real(x) - int(_real(x)),
    "Max": lambda *a: max(_real(x) for x in a), "Min": lambda *a: min(_real(x) for x in a),
    "Clip": _clip, "UnitStep": _unitstep, "HeavisideTheta": _theta,
    "Ramp": lambda x: max(_real(x), 0), "Surd": _surd, "CubeRoot": lambda x: _surd(x, 3),
    "Re": mpmath.re, "Im": mpmath.im, "Conjugate": mpmath.conj, "Arg": mpmath.arg,
    "Binomial": mpmath.binomial, "Factorial": mpmath.factorial, "Pochhammer": mpmath.rf,
    "HarmonicNumber": mpmath.harmonic, "Boole": lambda b: 1 if b else 0,
    "Less": _cmp(lambda a, b: a < b), "Greater": _cmp(lambda a, b: a > b),
    "LessEqual": _cmp(lambda a, b: a <= b), "GreaterEqual": _cmp(lambda a, b: a >= b),
    "Equal": _cmp(lambda a, b: a == b), "Unequal": _cmp(lambda a, b: a != b),
    "Not": lambda b: not b, "Root": _root_unsupported,
    "Sinc": lambda x: mpmath.sinc(x), "LerchPhi": mpmath.lerchphi,
    "DirichletBeta": lambda s: (mpmath.zeta(s, mpmath.mpf(1) / 4) - mpmath.zeta(s, mpmath.mpf(3) / 4)) / 4 ** s,
    "LegendreP": lambda *a: mpmath.legendre(a[0], a[1]) if len(a) == 2 else mpmath.legenp(*a),
    "LegendreQ": lambda *a: mpmath.legenq(*a),
    "ChebyshevT": mpmath.chebyt, "ChebyshevU": mpmath.chebyu, "HermiteH": mpmath.hermite,
    "LaguerreL": lambda *a: mpmath.laguerre(a[0], 0, a[1]) if len(a) == 2 else mpmath.laguerre(*a),
    "GegenbauerC": lambda *a: mpmath.gegenbauer(*a), "JacobiP": mpmath.jacobi,
    "GammaRegularized": lambda a, z: mpmath.gammainc(a, z, regularized=True),
    "BetaRegularized": lambda z, a, b: mpmath.betainc(a, b, 0, z, regularized=True),
    "StieltjesGamma": mpmath.stieltjes, "BarnesG": mpmath.barnesg, "KelvinBer": mpmath.ber,
    "KelvinBei": mpmath.bei, "KelvinKer": mpmath.ker, "KelvinKei": mpmath.kei,
    "AngerJ": mpmath.angerj, "WeberE": mpmath.webere, "ParabolicCylinderD": mpmath.pcfd,
    "DawsonF": lambda x: mpmath.sqrt(mpmath.pi) / 2 * mpmath.exp(-x * x) * mpmath.erfi(x),
    "MeijerG": lambda a, b, z: mpmath.meijerg(a, b, z), "EllipticTheta": mpmath.jtheta,
    "Hypergeometric0F1Regularized": lambda b, z: mpmath.hyp0f1(b, z) / mpmath.gamma(b),
    "Hypergeometric1F1Regularized": lambda a, b, z: mpmath.hyp1f1(a, b, z) / mpmath.gamma(b),
    "Hypergeometric2F1Regularized": lambda a, b, c, z: mpmath.hyp2f1(a, b, c, z) / mpmath.gamma(c),
    "SphericalBesselY": lambda n, z: mpmath.sqrt(mpmath.pi / (2 * z)) * mpmath.bessely(n + mpmath.mpf(1) / 2, z),
    "Log10": lambda x: mpmath.log10(x), "Log2": lambda x: mpmath.log(x, 2),

    "DirichletEta": mpmath.altzeta, "Haversine": lambda x: (1 - mpmath.cos(x)) / 2,
}

CONST = {
    "Pi": lambda: +mp.pi, "E": lambda: +mp.e, "EulerGamma": lambda: +mp.euler, "Catalan": lambda: +mp.catalan,
    "GoldenRatio": lambda: +mp.phi, "Glaisher": lambda: +mp.glaisher, "Khinchin": lambda: +mp.khinchin,
    "Degree": lambda: mp.pi / 180, "I": lambda: mpmath.mpc(0, 1), "Infinity": lambda: mpmath.inf,
    "True": lambda: True, "False": lambda: False, "ComplexInfinity": lambda: mpmath.inf,
}


def ev(node, env):
    k = node[0]
    if k == "int":
        return node[1]
    if k == "real":
        return mpmath.mpf(node[1])
    if k == "str":
        raise Unsupported("string")
    if k == "sym":
        n = node[1]
        if n in env:
            return env[n]
        if n in CONST:
            return CONST[n]()
        raise Unsupported(f"free symbol {n}")
    h = head_name(node)
    args = node[2]
    if h is None:
        raise Unsupported("compound head")
    if h == "Plus":
        s = mpmath.mpf(0)
        for a in args:
            s += ev(a, env)
        return s
    if h == "Times":
        s = mpmath.mpf(1)
        for a in args:
            s *= ev(a, env)
        return s
    if h == "Power":
        return _power(ev(args[0], env), ev(args[1], env))
    if h == "Rational":
        return mpmath.mpf(ev(args[0], env)) / ev(args[1], env)
    if h == "Complex":
        return mpmath.mpc(ev(args[0], env), ev(args[1], env))
    if h == "DirectedInfinity":
        if not args:
            return mpmath.inf
        d = ev(args[0], env)
        if d == 1:
            return mpmath.inf
        if d == -1:
            return -mpmath.inf
        raise Unsupported("complex infinity direction")
    if h == "List":
        return [ev(a, env) for a in args]
    if h == "ConditionalExpression":
        return ev(args[0], env)
    if h == "And":
        return all(ev(a, env) for a in args)
    if h == "Or":
        return any(ev(a, env) for a in args)
    if h == "Inequality":
        vals = [ev(args[j], env) for j in range(0, len(args), 2)]
        ops = [args[j][1] for j in range(1, len(args), 2)]
        for j, op in enumerate(ops):
            if not FUN[op](vals[j], vals[j + 1]):
                return False
        return True
    if h == "Piecewise":
        pairs = args[0][2]
        for pr in pairs:
            v, c = pr[2]
            if ev(c, env):
                return ev(v, env)
        return ev(args[1], env) if len(args) > 1 else 0
    if h == "If":
        return ev(args[1], env) if ev(args[0], env) else ev(args[2], env)
    if h == "Element":
        raise Unsupported("Element")
    if h in FUN:
        vals = [ev(a, env) for a in args]
        return FUN[h](*vals)
    raise Unsupported(f"head {h}")


def free_symbols(node, out=None):
    if out is None:
        out = set()
    if node[0] == "sym" and node[1] not in CONST and node[1] not in FUN:
        out.add(node[1])
    elif node[0] == "call":
        if node[1][0] != "sym":
            free_symbols(node[1], out)
        for a in node[2]:
            free_symbols(a, out)
    return out


def compile_fn(tree, vars_):
    def f(*xs):
        env = dict(zip(vars_, xs))
        v = ev(tree, env)
        if isinstance(v, bool):
            return 1 if v else 0
        return v
    return f


def evaluate(text_or_tree, env=None):
    tree = parse(text_or_tree) if isinstance(text_or_tree, str) else text_or_tree
    v = ev(tree, env or {})
    if isinstance(v, mpmath.mpc) and v.imag == 0:
        v = v.real
    return v
