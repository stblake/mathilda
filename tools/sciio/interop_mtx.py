"""Matrix Market interoperability between Mathilda and scipy.io, both directions.

Called by tools/sciio/interop.py:  run(mathilda, workdir) -> [(name, passed, detail)].

Direction A (scipy -> Mathilda -> scipy): scipy.io.mmwrite writes matrices of
every field (real with exponents over the whole double range, 64-bit
integers, complex, pattern) and every storage (general, symmetric,
skew-symmetric, Hermitian), plus dense array files. Mathilda imports each one
and exports it twice -- with general storage forced, and with its own
structure detection. scipy reads both back, and they must equal the original
BIT FOR BIT (the values go through Mathilda's text parser and its shortest
round-trip printer), and the detected structure must be the one scipy wrote.

Direction B (Mathilda -> scipy): Mathilda builds random symmetric,
skew-symmetric, Hermitian and general SparseArrays and dense matrices itself,
exports them with structure detection and with general storage, and scipy
must read the two files as the same matrix, the first with the expected
symmetry in its banner; Mathilda's Total of the entries must match scipy's to
the last bit for the integer case and to 1e-12 relative for the others.

Mathilda is run as [mathilda, "-file", script]; only numpy and scipy are
needed on the Python side.
"""
import os
import subprocess

import numpy as np
import scipy.io
import scipy.sparse as sp


def _dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def _bits_equal(a, b):
    if a.shape != b.shape:
        return False
    if a.dtype != b.dtype:
        return np.array_equal(a, b)
    return np.array_equal(a.view(np.uint8), b.view(np.uint8))


def _banner(path):
    with open(path) as f:
        return f.readline().strip()


def _run_m(mathilda, workdir, code, name):
    p = os.path.join(workdir, name)
    with open(p, "w") as f:
        f.write(code)
    r = subprocess.run([mathilda, "-file", p], capture_output=True, text=True, timeout=600)
    return r.stdout, r.stderr


def run(mathilda, workdir):
    os.makedirs(workdir, exist_ok=True)
    D = os.path.join(workdir, "mtx_")
    rng = np.random.default_rng(2026)
    res = []

    def rnd(m, n, dens, kind):
        a = sp.random(m, n, density=dens, format="coo", random_state=rng)
        if kind == "integer":
            a.data = rng.integers(-10 ** 15, 10 ** 15, a.nnz).astype(np.int64)
        elif kind == "complex":
            a = a.astype(complex)
            a.data = rng.standard_normal(a.nnz) + 1j * rng.standard_normal(a.nnz)
        else:
            a.data = rng.standard_normal(a.nnz) * 10.0 ** rng.integers(-300, 300, a.nnz)
        return a

    # ---- direction A
    cases = {}
    for kind in ["real", "integer", "complex"]:
        cases["general_" + kind] = (rnd(60, 41, 0.2, kind), "general")
        s = rnd(45, 45, 0.1, kind)
        cases["symmetric_" + kind] = ((s + s.T).tocoo(), "symmetric")
        k = rnd(45, 45, 0.1, kind)
        k = (k - k.T).tocoo()
        k.eliminate_zeros()
        cases["skew_" + kind] = (k, "skew-symmetric")
    h = rnd(30, 30, 0.2, "complex")
    h = (h + h.conj().T).tocoo()
    h.data[h.row == h.col] = h.data[h.row == h.col].real
    cases["hermitian_complex"] = (h, "hermitian")
    cases["pattern"] = (rnd(20, 25, 0.2, "real"), "pattern")
    cases["array_real"] = (rng.standard_normal((7, 5)), "array")
    cases["array_integer"] = (rng.integers(-99, 99, (6, 6)), "array")
    cases["array_complex"] = (rng.standard_normal((4, 3)) + 1j * rng.standard_normal((4, 3)), "array")

    prog = []
    for name, (a, sym) in cases.items():
        f = D + name + ".mtx"
        if sym == "pattern":
            scipy.io.mmwrite(f, a, field="pattern")
        elif sym == "array":
            scipy.io.mmwrite(f, a)
        else:
            scipy.io.mmwrite(f, a, symmetry=sym)
        prog.append('Export["%s.gen.mtx", Import["%s"], "MatrixStructure" -> "General"];' % (D + name, f))
        prog.append('Export["%s.auto.mtx", Import["%s"]];' % (D + name, f))
    out, err = _run_m(mathilda, workdir, "\n".join(prog) + "\n", "interop_mtx_a.m")
    for name, (a, sym) in cases.items():
        ref = _dense(scipy.io.mmread(D + name + ".mtx"))
        for suf in ["gen", "auto"]:
            path = "%s.%s.mtx" % (D + name, suf)
            if not os.path.exists(path):
                res.append(("mtx A %s %s" % (name, suf), False, "not written: " + (out + err)[-300:]))
                continue
            b = _dense(scipy.io.mmread(path))
            ok = np.array_equal(b != 0, ref != 0) if sym == "pattern" else _bits_equal(ref, b)
            ban = _banner(path)
            if suf == "auto" and sym not in ("pattern", "array", "general"):
                ok = ok and ban.endswith(sym)
            res.append(("mtx A %s %s" % (name, suf), bool(ok), ban))

    # ---- direction B
    code = r'''
SeedRandom[7];
mtxB = "%s";
mtxR = RandomReal[{-1, 1}, {40, 40}]; mtxR = mtxR Table[Boole[RandomReal[] < 0.1], {40}, {40}];
mtxSym = SparseArray[mtxR + Transpose[mtxR]];
mtxSkew = SparseArray[mtxR - Transpose[mtxR]];
mtxC = mtxR + I RandomReal[{-1, 1}, {40, 40}] Unitize[mtxR];
mtxHerm = SparseArray[mtxC + ConjugateTranspose[mtxC]];
mtxInt = SparseArray[RandomInteger[{-10^12, 10^12}, {30, 50}] Table[Boole[RandomReal[] < 0.1], {30}, {50}]];
mtxDense = mtxR + Transpose[mtxR];
mtxCases = {"sym" -> mtxSym, "skew" -> mtxSkew, "herm" -> mtxHerm, "int" -> mtxInt, "dense" -> mtxDense};
Do[
  Export[mtxB <> c[[1]] <> ".auto.mtx", c[[2]]];
  Export[mtxB <> c[[1]] <> ".gen.mtx", c[[2]], "MatrixStructure" -> "General"];
  Print["TOTAL\t", c[[1]], "\t", ToString[InputForm[Total[Flatten[Normal[c[[2]]]]]]]],
  {c, mtxCases}]
''' % D
    out, err = _run_m(mathilda, workdir, code, "interop_mtx_b.m")
    totals = {}
    for ln in out.splitlines():
        if ln.startswith("TOTAL\t"):
            _, k, v = ln.split("\t", 2)
            totals[k] = v
    expect = {"sym": "symmetric", "skew": "skew-symmetric", "herm": "hermitian",
              "int": "general", "dense": "symmetric"}
    for k, want in expect.items():
        pa, pg = D + k + ".auto.mtx", D + k + ".gen.mtx"
        if not (os.path.exists(pa) and os.path.exists(pg)):
            res.append(("mtx B " + k, False, "not written: " + (out + err)[-300:]))
            continue
        a, g = _dense(scipy.io.mmread(pa)), _dense(scipy.io.mmread(pg))
        ok = _bits_equal(a, g) and _banner(pa).endswith(want)
        detail = _banner(pa)
        tv = totals.get(k)
        if tv is None:
            ok = False
            detail += "; no total"
        else:
            s = g.sum()
            if k == "int":
                ok = ok and int(tv) == int(s)
            else:
                t = complex(tv.replace("*I", "j").replace(" ", "").replace("*^", "e")) if "I" in tv \
                    else float(tv.replace("*^", "e"))
                ok = ok and abs(t - s) <= 1e-12 * max(1.0, abs(s))
            detail += "; total %s vs %r" % (tv, s)
        res.append(("mtx B " + k, bool(ok), detail))
    return res


if __name__ == "__main__":
    import sys
    m = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "..", "Mathilda")
    wd = sys.argv[2] if len(sys.argv) > 2 else "/tmp/mathilda_interop_mtx"
    r = run(m, wd)
    for name, ok, detail in r:
        print("%-28s %s  %s" % (name, "PASS" if ok else "FAIL", detail))
    print("%d checks, %d failed" % (len(r), sum(not ok for _, ok, _ in r)))
    sys.exit(1 if any(not ok for _, ok, _ in r) else 0)
