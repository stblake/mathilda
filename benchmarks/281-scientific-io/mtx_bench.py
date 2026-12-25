#!/usr/bin/env python3
"""281-scientific-io / Matrix Market -- the numpy column.

Twin of ``mtx_bench.m``: same labels, same shapes, same settings, warm medians.

  read   ``scipy.io.mmread(f)`` -> a COO matrix (scipy >= 1.12 parses with the
         multithreaded fast_matrix_market backend)
  write  ``scipy.io.mmwrite(f, A)``
  [fmm]       the same with the fast_matrix_market package directly
  [fmm csr]   read plus ``.tocsr()``: the sorted, deduplicated form the
              Mathilda side returns

Usage:  python mtx_bench.py [--max 100000000]
"""
import os
import statistics
import sys
import tempfile
import time

import numpy as np
import scipy.io
import scipy.sparse as sp

try:
    import fast_matrix_market as fmm
except ImportError:
    fmm = None

mtx_MAX = 10 ** 7
if "--max" in sys.argv:
    mtx_MAX = int(sys.argv[sys.argv.index("--max") + 1])
mtx_DIR = os.path.join(tempfile.gettempdir(), "numpy_mtx_bench")
os.makedirs(mtx_DIR, exist_ok=True)


def mtx_median(fn, reps):
    fn()
    ts = []
    for _ in range(reps):
        t = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t)
    return statistics.median(ts)


def mtx_emit(label, secs):
    print("BENCH\t%s\t%.3f" % (label, 1000.0 * secs), flush=True)


def mtx_reps(n):
    return 11 if n <= 10 ** 5 else 3


def mtx_dim(n):
    return {10 ** 5: 10 ** 4, 10 ** 7: 10 ** 6}.get(n, 10 ** 7)


def mtx_tag(n):
    return "1e%d" % round(np.log10(n))


mtx_rng = np.random.default_rng(281)


def mtx_random(n, field):
    m = mtx_dim(n)
    r = mtx_rng.integers(0, m, n)
    c = mtx_rng.integers(0, m, n)
    v = mtx_rng.integers(-10 ** 6, 10 ** 6, n) if field == "integer" else mtx_rng.uniform(-1, 1, n)
    a = sp.coo_matrix((v, (r, c)), shape=(m, m)).tocsr()   # duplicates summed, row-major
    return a.tocoo()


def mtx_banded(n):
    m = n // 10
    b = sp.diags([mtx_rng.uniform(-1, 1, m - k) for k in range(10)], [-k for k in range(10)],
                 shape=(m, m), format="csr")
    return (b + b.T).tocoo()


def mtx_colmajor(a):
    o = np.lexsort((a.row, a.col))
    return sp.coo_matrix((a.data[o], (a.row[o], a.col[o])), shape=a.shape)


def main():
    f = os.path.join(mtx_DIR, "b.mtx")
    w = os.path.join(mtx_DIR, "w.mtx")
    for n in [x for x in (10 ** 5, 10 ** 7, 10 ** 8) if x <= mtx_MAX]:
        cases = [("general", "real")] if n > 10 ** 7 else \
            [("general", "real"), ("general", "integer"), ("symmetric", "real")]
        for structure, field in cases:
            a = mtx_banded(n) if structure == "symmetric" else mtx_random(n, field)
            sym = "symmetric" if structure == "symmetric" else "general"
            lab = "mtx %%s %s %s %s" % (mtx_tag(n), structure, field)
            scipy.io.mmwrite(f, a, symmetry=sym)
            reps = mtx_reps(n)
            mtx_emit(lab % "read" + " rowmajor", mtx_median(lambda: scipy.io.mmread(f), reps))
            mtx_emit(lab % "write", mtx_median(lambda: scipy.io.mmwrite(w, a, symmetry=sym), reps))
            if fmm is not None:
                mtx_emit(lab % "read" + " rowmajor [fmm]", mtx_median(lambda: fmm.mmread(f), reps))
                mtx_emit(lab % "read" + " rowmajor [fmm csr]", mtx_median(lambda: fmm.mmread(f).tocsr(), reps))
                mtx_emit(lab % "write" + " [fmm]", mtx_median(lambda: fmm.mmwrite(w, a, symmetry=sym), reps))
            if (structure, field) == ("general", "real"):
                scipy.io.mmwrite(f, mtx_colmajor(a))
                mtx_emit(lab % "read" + " colmajor", mtx_median(lambda: scipy.io.mmread(f), reps))
                if fmm is not None:
                    mtx_emit(lab % "read" + " colmajor [fmm csr]", mtx_median(lambda: fmm.mmread(f).tocsr(), reps))
            os.remove(f)
            os.remove(w)


if __name__ == "__main__":
    main()
