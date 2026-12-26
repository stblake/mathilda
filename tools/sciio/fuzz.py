#!/usr/bin/env python3
"""fuzz.py -- adversarial fuzzing of Mathilda's scientific array I/O.

Three modes, each self-checking (exit status 1 on any failure):

  numfmt     Matrix Market real round trips. Random doubles (normal, subnormal,
             float32-derived, integers, random bit patterns, the classic
             strtod killers) are written as text in several spellings
             (Python's shortest repr, %.17g, %.25e, long exact decimals of
             rounding midpoints) to an array-format .mtx file; Mathilda
             Imports and re-Exports it; every value Mathilda reads must be the
             correctly rounded double, and every value it writes must read
             back (in Python) to the same bits.

  roundtrip  Type fidelity against the Python stacks. Random arrays of every
             dtype (int8..uint64, float16/32/64, complex64/128, bool,
             strings), ranks 0-4, empty and singleton dimensions, and edge
             values (int64 min/max, uint64 >= 2^63, -0.0, subnormals, +-inf,
             NaN, FLT_MAX, doubles with no float) are written with h5py,
             netCDF4, pyarrow and scipy.io; Mathilda Imports each file and
             Exports it again with the "DataFormat" Import reported; Python
             reads Mathilda's file back and compares shape, dtype and values
             bit for bit (NaN payloads excepted: NaN is Indeterminate, which
             has no payload).

  mutate     Hostile files. Valid seed files of every format are mutated (bit
             flips, overwritten words, truncation, deletion, insertion, damage
             concentrated in footers) and Imported, many per process; a crash
             (signal exit), a hang (wall timeout) or an RSS blowup is a
             failure, and the offending file is kept.

Every Mathilda process runs with a wall timeout and an RSS cap (default
4000 MB), so a hostile size field cannot take the machine down.

Usage:
    python3 tools/sciio/fuzz.py numfmt    [--cases N] [--seed S]
    python3 tools/sciio/fuzz.py roundtrip [--cases N] [--seed S] [--formats h5,nc,pq,mtx]
    python3 tools/sciio/fuzz.py mutate    [--cases N] [--seed S] [--formats h5,nc,pq,mtx,grib]
Common options: --mathilda PATH (default ./Mathilda), --workdir DIR (default a
temporary directory, removed unless --keep), --rss-mb MB, --timeout SECS,
--jobs N (concurrent Mathilda processes, default 4).

Needs numpy; the roundtrip/mutate modes use whichever of h5py, netCDF4,
pyarrow, scipy and eccodes are importable and skip the rest.
"""
import argparse
import math
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, getcontext

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


# ------------------------------------------------------------ running Mathilda

class Runner:
    def __init__(self, binary, timeout, rss_mb, workdir):
        self.binary = binary
        self.timeout = timeout
        self.rss_mb = rss_mb
        self.workdir = workdir
        self.n = 0
        self.lock = threading.Lock()

    def run(self, code, timeout=None):
        """Run Mathilda source; returns (returncode, output, killed-reason, peak MB)."""
        with self.lock:
            self.n += 1
            path = os.path.join(self.workdir, "probe_%d.m" % self.n)
        with open(path, "w") as f:
            f.write(code)
        p = subprocess.Popen([self.binary, "-file", path], cwd=ROOT,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        out = []
        th = threading.Thread(target=lambda: out.append(p.stdout.read()))
        th.start()
        t0, peak, killed = time.time(), 0, None
        limit = timeout or self.timeout
        while p.poll() is None:
            try:
                rss = int(subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)],
                                         capture_output=True, text=True).stdout.strip() or 0) // 1024
            except (OSError, ValueError):
                rss = 0
            peak = max(peak, rss)
            if rss > self.rss_mb:
                killed = "RSS above %d MB" % self.rss_mb
                p.kill()
                break
            if time.time() - t0 > limit:
                killed = "timeout after %.0f s" % limit
                p.kill()
                break
            time.sleep(0.05)
        p.wait()
        th.join()
        os.remove(path)
        text = out[0].decode("utf-8", "replace") if out else ""
        return p.returncode, text, killed, peak


def mstr(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


# ------------------------------------------------------------------ numfmt

KILLERS = [
    "2.2250738585072011e-308", "2.2250738585072012e-308", "4.9406564584124654e-324",
    "2.4703282292062327e-324", "2.4703282292062328e-324", "1.7976931348623157e308",
    "1.7976931348623158e308", "9007199254740993", "9007199254740992.5", "0.1", "1e23",
    "8.98846567431158e307", "1e-400", "123456789012345678901234567890e-30", "7.2057594037927933e16",
    "1.00000000000000011102230246251565404236316680908203125",
    "1.00000000000000011102230246251565404236316680908203124",
    "1.00000000000000011102230246251565404236316680908203126",
    "2.4703282292062327208828439643411068618252990130716238221279284125033775364e-324",
    "30000000000000000000000000000000000000000000000000000000001e-58",
]


def rand_double(r):
    k = r.randrange(6)
    if k == 0:
        bits = r.getrandbits(64)
    elif k == 1:
        bits = r.getrandbits(52)                     # subnormal
    elif k == 2:
        bits = (r.getrandbits(1) << 63) | (r.randint(1, 2046) << 52) | r.getrandbits(52)
    elif k == 3:
        return float(r.getrandbits(53)) * r.choice([1, -1])
    elif k == 4:
        return float(np.float32(struct.unpack("<f", struct.pack("<I", r.getrandbits(32)))[0]))
    else:
        return r.uniform(-1, 1) * 10 ** r.randint(-30, 30)
    d = struct.unpack("<d", struct.pack("<Q", bits))[0]
    return d if math.isfinite(d) else 0.5


def midpoint_text(d):
    n = math.nextafter(d, math.inf)
    if not math.isfinite(n):
        return repr(d)
    getcontext().prec = 1200
    return format((Decimal(d) + Decimal(n)) / 2, "e")


def mode_numfmt(a, runner):
    r = random.Random(a.seed)
    texts, wants = [], []
    for s in KILLERS:
        texts.append(s)
        wants.append(float(s))
    while len(texts) < a.cases:
        d = rand_double(r)
        for t in (repr(d), "%.17g" % d, "%.25e" % d):
            texts.append(t)
            wants.append(float(t))
        t = midpoint_text(d)
        texts.append(t)
        wants.append(float(t))
    n = len(texts)
    src = os.path.join(a.workdir, "nf_in.mtx")
    out = os.path.join(a.workdir, "nf_out.mtx")
    with open(src, "w") as f:
        f.write("%%%%MatrixMarket matrix array real general\n%d 1\n" % n)
        f.write("\n".join(texts) + "\n")
    rc, text, killed, peak = runner.run(
        "m = Import[%s]; Print[\"rows\", Length[m]]; Export[%s, m];" % (mstr(src), mstr(out)), timeout=600)
    if killed or rc != 0 or not os.path.exists(out):
        print("numfmt: Mathilda failed (%s, rc=%s)\n%s" % (killed, rc, text[-2000:]))
        return 1
    with open(out) as f:
        lines = f.read().split("\n")
    body = [x for x in lines[2:] if x.strip()]
    bad = 0
    longer = 0
    for i, (t, want) in enumerate(zip(texts, wants)):
        got = float(body[i])
        if struct.pack("<d", got) != struct.pack("<d", want):
            bad += 1
            if bad <= 10:
                print("numfmt MISMATCH: %r -> Mathilda wrote %r (%r), want %r" % (t, body[i], got, want))
        if len(body[i].lstrip("-")) > len(repr(want).lstrip("-")) + 1:
            longer += 1
    print("numfmt: %d values, %d wrong, %d printed more than one character longer than shortest" % (n, bad, longer))
    return 1 if bad or len(body) != n else 0


# --------------------------------------------------------------- roundtrip

INT_TYPES = ["int8", "int16", "int32", "int64", "uint8", "uint16", "uint32", "uint64"]


def edge_values(dt):
    dt = np.dtype(dt)
    if dt.kind in "iu":
        ii = np.iinfo(dt)
        return [ii.min, ii.max, 0, 1, ii.max - 1] + ([-1, ii.min + 1] if dt.kind == "i" else [2 ** (ii.bits - 1)])
    if dt.kind == "f":
        fi = np.finfo(dt)
        v = [0.0, -0.0, float(fi.max), -float(fi.max), float(fi.tiny), float(fi.tiny) / 2 ** 3,
             float(np.nextafter(dt.type(0), dt.type(1))), math.inf, -math.inf, math.nan, 1.0 / 3]
        if dt == np.float64:
            v += [1e300, 3.4028235677973366e38, 0.1, 2.0 ** 53 + 2]
        return v
    if dt.kind == "c":
        return [complex(0, -0.0), complex(1, -1), complex(math.inf, 0), complex(math.nan, 1), complex(1e-310, 3)]
    if dt.kind == "b":
        return [True, False]
    return []


def rand_array(r, dt, shape):
    rng = np.random.default_rng(r.getrandbits(32))
    n = int(np.prod(shape)) if shape else 1
    dt = np.dtype(dt)
    if dt.kind in "iu":
        ii = np.iinfo(dt)
        a = rng.integers(ii.min, ii.max, size=n, dtype=dt, endpoint=True)
    elif dt.kind == "f":
        a = rng.standard_normal(n).astype(dt) * dt.type(10.0) ** rng.integers(-5, 5, n).astype(dt)
    elif dt.kind == "c":
        a = (rng.standard_normal(n) + 1j * rng.standard_normal(n)).astype(dt)
    elif dt.kind == "b":
        a = rng.integers(0, 2, n).astype(bool)
    else:
        raise ValueError(dt)
    ev = edge_values(dt)
    if ev and n:
        for k in range(min(n, r.randint(0, len(ev)))):
            a[r.randrange(n)] = ev[r.randrange(len(ev))]
    return a.reshape(shape) if shape else a.reshape(())


def rand_shape(r, maxrank=4):
    rank = r.randint(0, maxrank)
    shape = []
    for _ in range(rank):
        k = r.random()
        shape.append(0 if k < 0.04 else 1 if k < 0.15 else r.randint(2, 9))
    return tuple(shape)


def same_values(a, b):
    """Bit-for-bit equality of two numpy arrays (NaN == NaN, -0.0 != 0.0)."""
    a, b = np.asarray(a), np.asarray(b)
    if a.size == 0 and b.size == 0:
        # documented: an empty array is the nested empty List, whose shape
        # stops at the first zero ({0, 3} imports as {} and exports as {0})
        return True, ""
    if a.shape != b.shape:
        return False, "shape %s vs %s" % (a.shape, b.shape)
    if a.dtype.kind == "c" or b.dtype.kind == "c":
        # documented (scientific_io.md section 5): an infinite complex number
        # keeps only its direction (or is ComplexInfinity when its other part
        # is NaN), and a NaN one is Indeterminate; the other part is not kept
        def canon(z):
            re, im = float(z.real), float(z.imag)
            if math.isinf(re) or math.isinf(im):
                if math.isnan(re) or math.isnan(im):
                    return ("ComplexInfinity",)
                return ("inf", (re > 0) - (re < 0) if math.isinf(re) else 0, (im > 0) - (im < 0) if math.isinf(im) else 0)
            if math.isnan(re) or math.isnan(im):
                return ("Indeterminate",)
            # the sign of a zero imaginary part is not kept when the array
            # is boxed (an element is non-finite): the system reads a complex
            # number with a zero imaginary part as the Real
            return (re, math.copysign(1, re), im, math.copysign(1, im) if im != 0 else 0)
        for idx, (x, y) in enumerate(zip(np.asarray(a, dtype=np.complex128).ravel(), np.asarray(b, dtype=np.complex128).ravel())):
            if canon(x) != canon(y):
                return False, "element %d: %r vs %r" % (idx, x, y)
        return True, ""
    if a.dtype.kind in "fc" or b.dtype.kind in "fc":
        ar, br = np.asarray(a, dtype=np.complex128), np.asarray(b, dtype=np.complex128)
        for x, y in ((ar.real, br.real), (ar.imag, br.imag)):
            both_nan = np.isnan(x) & np.isnan(y)
            eq = (x == y) & (np.signbit(x) == np.signbit(y))
            if not np.all(both_nan | eq):
                i = np.argwhere(~(both_nan | eq))[0]
                return False, "value at %s: %r vs %r" % (tuple(i), x[tuple(i)], y[tuple(i)])
        return True, ""
    if a.dtype.kind in "SUO" or b.dtype.kind in "SUO":
        la = [x.decode() if isinstance(x, bytes) else str(x) for x in a.ravel()]
        lb = [x.decode() if isinstance(x, bytes) else str(x) for x in b.ravel()]
        return (la == lb), "" if la == lb else "strings differ"
    ok = np.array_equal(a.astype(object), b.astype(object))
    return ok, "" if ok else "values differ"


class Case:
    def __init__(self, fmt, src, dst, desc, want, want_dtype, mathilda_import, mathilda_export):
        self.fmt, self.src, self.dst, self.desc = fmt, src, dst, desc
        self.want, self.want_dtype = want, want_dtype
        self.imp, self.exp = mathilda_import, mathilda_export


def gen_h5(r, i, wd):
    import h5py
    dt = r.choice(INT_TYPES + ["float16", "float32", "float64", "complex64", "complex128", "bool", "str"])
    shape = rand_shape(r)
    src, dst = os.path.join(wd, "rt%d.h5" % i), os.path.join(wd, "rt%d_out.h5" % i)
    with h5py.File(src, "w") as f:
        if dt == "str":
            n = int(np.prod(shape)) if shape else 1
            vals = np.array(["s%d\u03b1" % r.randint(0, 99) if r.random() < 0.9 else "" for _ in range(n)], dtype=object)
            want = vals.reshape(shape) if shape else vals.reshape(())
            f.create_dataset("x", data=want, dtype=h5py.string_dtype())
            want_dtype = "str"
        else:
            want = rand_array(r, dt, shape)
            f.create_dataset("x", data=want)
            want_dtype = "float32" if dt == "float16" else dt
            if dt == "float16":
                want = want.astype(np.float32)
    imp = 'Import[%s, {"Datasets", "/x"}]' % mstr(src)
    exp = ('Export[%s, {"/x" -> d}, "Datasets", "DataFormat" -> '
           'Replace[Import[%s, "DataFormat"]["/x"], "Real16" -> "Real32"]]') % (mstr(dst), mstr(src))
    return Case("h5", src, dst, "%s %s" % (dt, shape), want, want_dtype, imp, exp)


def read_h5(path):
    import h5py
    with h5py.File(path, "r") as f:
        d = f["x"]
        if h5py.check_string_dtype(d.dtype):
            return d.asstr()[()], "str"
        a = d[()]
        return a, str(np.asarray(a).dtype)


NC_TYPES = INT_TYPES + ["float32", "float64", "str"]


def gen_nc(r, i, wd):
    import netCDF4
    dt = r.choice(NC_TYPES)
    shape = tuple(s if s else 1 for s in rand_shape(r, 3))
    src, dst = os.path.join(wd, "rt%d.nc" % i), os.path.join(wd, "rt%d_out.nc" % i)
    ds = netCDF4.Dataset(src, "w", format="NETCDF4")
    dims = []
    for k, s in enumerate(shape):
        ds.createDimension("d%d" % k, s)
        dims.append("d%d" % k)
    if dt == "str":
        n = int(np.prod(shape)) if shape else 1
        want = np.array(["v%d" % r.randint(0, 999) for _ in range(n)], dtype=object).reshape(shape)
        v = ds.createVariable("x", str, dims)
        v[...] = want
    else:
        # fill off: no element is masked, so the values are compared as stored
        v = ds.createVariable("x", dt, dims, fill_value=False)
        want = rand_array(r, dt, shape)
        v.set_auto_mask(False)
        v[...] = want
    ds.close()
    imp = 'Import[%s, {"Datasets", "/x"}, "MissingValues" -> None]' % mstr(src)
    exp = 'Export[%s, {"/x" -> d}, "Datasets", "DataFormat" -> Import[%s, "DataFormat"]["/x"]]' % (mstr(dst), mstr(src))
    return Case("nc", src, dst, "%s %s" % (dt, shape), want, dt, imp, exp)


def read_nc(path):
    import netCDF4
    ds = netCDF4.Dataset(path)
    v = ds.variables["x"]
    v.set_auto_mask(False)
    a = v[...]
    dt = "str" if v.dtype == str else str(v.dtype)
    ds.close()
    return np.asarray(a), dt


def gen_pq(r, i, wd):
    import pyarrow as pa
    import pyarrow.parquet as pq
    dt = r.choice(INT_TYPES + ["float32", "float64", "bool", "str"])
    n = r.choice([0, 1, 2, 7, 100, 1000])
    src, dst = os.path.join(wd, "rt%d.parquet" % i), os.path.join(wd, "rt%d_out.parquet" % i)
    if dt == "str":
        want = np.array(["p%d" % r.randint(0, 50) for _ in range(n)], dtype=object)
        arr = pa.array(list(want), type=pa.string())
    else:
        want = rand_array(r, dt, (n,))
        arr = pa.array(want)
    t = pa.table({"x": arr})
    pq.write_table(t, src, compression=r.choice(["none", "snappy", "zstd", "gzip"]),
                   use_dictionary=r.random() < 0.5, data_page_version=r.choice(["1.0", "2.0"]),
                   row_group_size=r.choice([None, 3, 64]))
    imp = 'Import[%s]' % mstr(src)
    exp = 'Export[%s, d, "DataFormat" -> {"x" -> Import[%s, "ColumnTypes"][[1]]}]' % (mstr(dst), mstr(src))
    return Case("pq", src, dst, "%s n=%d" % (dt, n), want, dt, imp, exp)


def read_pq(path):
    import pyarrow.parquet as pq
    t = pq.read_table(path)
    c = t.column("x")
    if str(c.type) in ("string", "large_string"):
        return np.array(c.to_pylist(), dtype=object), "str"
    a = c.to_numpy(zero_copy_only=False)
    return a, str(a.dtype)


def gen_mtx(r, i, wd):
    import scipy.io
    import scipy.sparse
    kind = r.choice(["real", "integer", "complex"])
    m, n = r.randint(1, 12), r.randint(1, 12)
    rng = np.random.default_rng(r.getrandbits(32))
    if kind == "integer":
        dense = rng.integers(-10 ** 12, 10 ** 12, (m, n))
    elif kind == "complex":
        dense = rng.standard_normal((m, n)) + 1j * rng.standard_normal((m, n))
    else:
        dense = rng.standard_normal((m, n)) * 10.0 ** rng.integers(-300, 300, (m, n))
    dense[rng.random((m, n)) < 0.5] = 0
    src, dst = os.path.join(wd, "rt%d.mtx" % i), os.path.join(wd, "rt%d_out.mtx" % i)
    if r.random() < 0.5:
        scipy.io.mmwrite(src, scipy.sparse.coo_matrix(dense), precision=17)
    else:
        scipy.io.mmwrite(src, dense, precision=17)
    want = scipy.io.mmread(src)
    want = want.toarray() if scipy.sparse.issparse(want) else np.asarray(want)
    imp = 'Import[%s]' % mstr(src)
    exp = 'Export[%s, d]' % mstr(dst)
    return Case("mtx", src, dst, "%s %dx%d" % (kind, m, n), want, None, imp, exp)


def read_mtx(path):
    import scipy.io
    import scipy.sparse
    a = scipy.io.mmread(path)
    return (a.toarray() if scipy.sparse.issparse(a) else np.asarray(a)), None


GENERATORS = {"h5": (gen_h5, read_h5, "h5py"), "nc": (gen_nc, read_nc, "netCDF4"),
              "pq": (gen_pq, read_pq, "pyarrow"), "mtx": (gen_mtx, read_mtx, "scipy")}


def available(mod):
    try:
        __import__(mod)
        return True
    except ImportError:
        return False


def mode_roundtrip(a, runner):
    r = random.Random(a.seed)
    fmts = [f for f in a.formats.split(",") if f in GENERATORS and available(GENERATORS[f][2])]
    cases = []
    for i in range(a.cases):
        f = fmts[i % len(fmts)]
        try:
            cases.append(GENERATORS[f][0](r, i, a.workdir))
        except Exception as e:          # a stack refusing a value is not a Mathilda failure
            print("skip (%s generator: %s)" % (f, e))
    fails = 0
    batches = [cases[k:k + 50] for k in range(0, len(cases), 50)]

    def do(batch):
        code = "".join('Print["@@%d ", Quiet[Check[d = %s; %s, $Failed]]];\n' % (k, c.imp, c.exp)
                       for k, c in enumerate(batch))
        return batch, runner.run(code, timeout=300)

    with ThreadPoolExecutor(a.jobs) as ex:
        for batch, (rc, text, killed, peak) in ex.map(do, batches):
            if killed or rc != 0:
                print("roundtrip: Mathilda died (%s, rc=%s) in a batch starting with %s" % (killed, rc, batch[0].src))
                fails += len(batch)
                continue
            for c in batch:
                if not os.path.exists(c.dst):
                    fails += 1
                    print("roundtrip FAIL %s [%s]: Mathilda did not write it\n%s" % (c.fmt, c.desc, c.src))
                    continue
                got, got_dt = GENERATORS[c.fmt][1](c.dst)
                ok, why = same_values(c.want, got)
                if ok and c.want_dtype and got_dt and np.asarray(c.want).size and c.want_dtype != got_dt:
                    ok, why = False, "dtype %s became %s" % (c.want_dtype, got_dt)
                if not ok:
                    fails += 1
                    print("roundtrip FAIL %s [%s]: %s\n  %s" % (c.fmt, c.desc, why, c.src))
    print("roundtrip: %d cases (%s), %d failures" % (len(cases), ",".join(fmts), fails))
    return 1 if fails else 0


# ------------------------------------------------------------------ mutate

def seeds_for(fmt, wd):
    out = []
    rng = np.random.default_rng(7)
    if fmt == "pq" and available("pyarrow"):
        import pyarrow as pa
        import pyarrow.parquet as pq
        t = pa.table({"i": pa.array(rng.integers(-1000, 1000, 300)), "f": pa.array(rng.standard_normal(300)),
                      "s": pa.array(["a", "bb", None] * 100), "b": pa.array([True, False, None] * 100),
                      "n": pa.array([None if k % 7 == 0 else float(k) for k in range(300)])})
        for k, kw in enumerate([dict(compression="none", use_dictionary=False), dict(compression="snappy"),
                                dict(compression="zstd", data_page_version="2.0"), dict(compression="gzip"),
                                dict(compression="none", use_dictionary=False, row_group_size=40,
                                     column_encoding={"i": "DELTA_BINARY_PACKED", "s": "DELTA_BYTE_ARRAY"})]):
            p = os.path.join(wd, "seed%d.parquet" % k)
            pq.write_table(t, p, **kw)
            out.append(p)
    if fmt == "h5" and available("h5py"):
        import h5py
        p = os.path.join(wd, "seed.h5")
        with h5py.File(p, "w") as f:
            f["a"] = rng.standard_normal((20, 10))
            f.create_dataset("g/b", data=rng.integers(0, 9, (50,)).astype(np.int16), compression="gzip", chunks=(10,))
            f["s"] = np.array([b"x", b"yy"])
            f["a"].attrs["u"] = "m"
        out.append(p)
    if fmt == "nc" and available("netCDF4"):
        import netCDF4
        p = os.path.join(wd, "seed.nc")
        ds = netCDF4.Dataset(p, "w")
        ds.createDimension("t", None)
        ds.createDimension("x", 8)
        v = ds.createVariable("v", "f4", ("t", "x"), fill_value=-999.0, zlib=True)
        v[0:3, :] = rng.standard_normal((3, 8))
        v.scale_factor = 2.0
        ds.close()
        out.append(p)
        p2 = os.path.join(wd, "seed_classic.nc")
        ds = netCDF4.Dataset(p2, "w", format="NETCDF3_CLASSIC")
        ds.createDimension("x", 16)
        ds.createVariable("w", "i4", ("x",))[:] = np.arange(16)
        ds.close()
        out.append(p2)
    if fmt == "mtx":
        p = os.path.join(wd, "seed.mtx")
        with open(p, "w") as f:
            f.write("%%MatrixMarket matrix coordinate real symmetric\n% c\n6 6 8\n")
            for i, j, v in [(1, 1, 1.5), (2, 1, -2), (3, 3, 1e-300), (4, 2, 7), (5, 5, 0), (6, 1, 3), (6, 6, 2), (5, 4, 1)]:
                f.write("%d %d %r\n" % (i, j, v))
        out.append(p)
        p = os.path.join(wd, "seed_arr.mtx")
        with open(p, "w") as f:
            f.write("%%MatrixMarket matrix array complex general\n2 3\n" + "".join("%d %d\n" % (k, -k) for k in range(6)))
        out.append(p)
    if fmt == "grib" and available("eccodes"):
        import eccodes
        p = os.path.join(wd, "seed.grib2")
        with open(p, "wb") as f:
            for ed in (2, 1):
                h = eccodes.codes_grib_new_from_samples("regular_ll_sfc_grib%d" % ed)
                eccodes.codes_set_values(h, rng.standard_normal(eccodes.codes_get(h, "numberOfValues")) + 280)
                eccodes.codes_write(h, f)
                eccodes.codes_release(h)
        out.append(p)
    return out


def mutate_bytes(b, r):
    b = bytearray(b)
    if not b:
        return bytes(b)
    k = r.randrange(7)
    if k == 0:
        for _ in range(r.randint(1, 8)):
            i = r.randrange(len(b))
            b[i] ^= 1 << r.randrange(8)
    elif k == 1:
        for _ in range(r.randint(1, 8)):
            b[r.randrange(len(b))] = r.choice([0, 0xff, 0x7f, 0x80, r.randrange(256)])
    elif k == 2:
        b = b[:r.randrange(len(b))]
    elif k == 3:
        i = r.randrange(len(b))
        b = b[:i] + b[i + r.randint(1, 64):]
    elif k == 4:
        i = r.randrange(len(b))
        b = b[:i] + bytes(r.randrange(256) for _ in range(r.randint(1, 32))) + b[i:]
    elif k == 5:
        i = r.randrange(max(1, len(b) - 8))
        w = r.choice([b"\xff\xff\xff\x7f", b"\x00\x00\x00\x80", b"\xff" * 8, b"\x00\x00\x00\x40"])
        b[i:i + len(w)] = w
    else:
        for _ in range(r.randint(1, 6)):
            i = len(b) - 1 - r.randrange(min(len(b), 1024))
            b[i] ^= 1 << r.randrange(8)
    return bytes(b)


EXT = {"pq": ".parquet", "h5": ".h5", "nc": ".nc", "mtx": ".mtx", "grib": ".grib2"}
ELEMENTS = {"pq": ["Data", "Schema"], "h5": ["Data", "Attributes"], "nc": ["Data", "Metadata"],
            "mtx": ["Data", "Comments"], "grib": ["Data", "Metadata"]}


def mode_mutate(a, runner):
    r = random.Random(a.seed)
    fmts = [f for f in a.formats.split(",") if f in EXT]
    seeds = {f: seeds_for(f, a.workdir) for f in fmts}
    fmts = [f for f in fmts if seeds[f]]
    files = []
    for i in range(a.cases):
        f = fmts[i % len(fmts)]
        b = open(r.choice(seeds[f]), "rb").read()
        m = mutate_bytes(b, r)
        if r.random() < 0.3:
            m = mutate_bytes(m, r)
        p = os.path.join(a.workdir, "mut%05d%s" % (i, EXT[f]))
        with open(p, "wb") as fh:
            fh.write(m)
        files.append((p, f))
    failures = []

    def work(batch):
        res = []
        while batch:
            # an allocation no memory can meet is General::nomem and a
            # SystemException, the kernel's answer everywhere: caught, it is
            # a refusal, not a failure
            code = "".join('Print["@@%d"]; Catch[Quiet[Import[%s]; Import[%s, %s]], _SystemException];\n'
                           % (k, mstr(p), mstr(p), mstr(r.choice(ELEMENTS[f]))) for k, (p, f) in enumerate(batch))
            code += 'Print["@@done"];\n'
            rc, text, killed, peak = runner.run(code, timeout=120)
            if rc == 0 and not killed and "@@done" in text:
                break
            last = 0
            for line in text.splitlines():
                if line.startswith("@@") and line[2:].isdigit():
                    last = int(line[2:])
            res.append((batch[last][0], rc, killed, text[-300:]))
            batch = batch[last + 1:]
        return res

    batches = [files[k:k + 40] for k in range(0, len(files), 40)]
    with ThreadPoolExecutor(a.jobs) as ex:
        for res in ex.map(work, batches):
            failures.extend(res)
    keep = {f for f, _, _, _ in failures}
    for p, _ in files:
        if p not in keep:
            os.remove(p)
    for p, rc, killed, tail in failures:
        print("mutate FAIL %s rc=%s %s\n  %s" % (p, rc, killed or "", tail.strip().replace("\n", "\n  ")))
    print("mutate: %d cases (%s), %d failures" % (len(files), ",".join(fmts), len(failures)))
    return 1 if failures else 0


# -------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["numfmt", "roundtrip", "mutate"])
    ap.add_argument("--cases", type=int, default=None)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--formats", default="h5,nc,pq,mtx,grib")
    ap.add_argument("--mathilda", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--keep", action="store_true")
    ap.add_argument("--rss-mb", type=int, default=4000)
    ap.add_argument("--timeout", type=float, default=120)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    if a.cases is None:
        a.cases = {"numfmt": 200000, "roundtrip": 400, "mutate": 1000}[a.mode]
    tmp = a.workdir is None
    a.workdir = os.path.abspath(a.workdir or tempfile.mkdtemp(prefix="sciio_fuzz_"))
    os.makedirs(a.workdir, exist_ok=True)
    runner = Runner(os.path.abspath(a.mathilda), a.timeout, a.rss_mb, a.workdir)
    try:
        rc = {"numfmt": mode_numfmt, "roundtrip": mode_roundtrip, "mutate": mode_mutate}[a.mode](a, runner)
    finally:
        if tmp and not a.keep:
            shutil.rmtree(a.workdir, ignore_errors=True)
    print("seed %d, workdir %s%s" % (a.seed, a.workdir, " (kept)" if a.keep or not tmp else ""))
    sys.exit(rc)


if __name__ == "__main__":
    main()
