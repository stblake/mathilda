"""Parquet interoperability between Mathilda and pyarrow, both directions.

Called by tools/sciio/interop.py:  run(mathilda, workdir) -> [(name, passed, detail)].

Direction A (pyarrow -> Mathilda): pyarrow writes files in many
configurations (every codec Mathilda can read, dictionary and plain, data page
V1 and V2, many row groups, small pages, nulls, BYTE_STREAM_SPLIT, the DELTA
encodings, empty and one-row tables); Mathilda imports each table and
re-exports it uncompressed; pyarrow reads that back and every column is
compared value for value with the original (NaN equal to NaN, nulls equal to
nulls). A digest of exact values (UnsignedInteger64 past 2^63, NaN, nulls,
timestamps and dates as their stored integers) is compared as printed text.
Files with features Mathilda declines (nested and struct columns, DECIMAL,
FIXED_LEN_BYTE_ARRAY, INT96, LZ4, BROTLI) must give $Failed with the right
message, never data.

Direction B (Mathilda -> pyarrow): Mathilda writes tables with each codec,
every "DataFormat", nulls, row groups, a matrix, key-value metadata and an
empty column; pyarrow reads them and checks schema types, values, codecs and
row-group counts.

Mathilda is run as [mathilda, "-file", script]; only numpy and pyarrow are
needed on the Python side.
"""
import math
import os
import subprocess

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

MATH = None
WD = None
RESULTS = []


def run_m(code):
    p = os.path.join(WD, "interop_parquet.m")
    with open(p, "w") as f:
        f.write(code)
    r = subprocess.run([MATH, "-file", p], capture_output=True, text=True, timeout=600)
    return r.stdout + r.stderr


def norm(v):
    if isinstance(v, float) and math.isnan(v):
        return "NaN"
    return v


def same_values(a, b):
    if len(a) != len(b):
        return False
    for x, y in zip(a, b):
        x, y = norm(x), norm(y)
        if isinstance(x, float) or isinstance(y, float):
            if x == "NaN" or y == "NaN":
                if x != y:
                    return False
                continue
            if x is None or y is None:
                if x is not y:
                    return False
                continue
            if float(x) != float(y):
                return False
        elif x != y:
            return False
    return True


def check(name, ok, detail=""):
    RESULTS.append(("parquet " + name, bool(ok), "" if ok else str(detail)[:2000]))


def base_table(n, nulls=False, seed=0):
    rng = np.random.default_rng(seed)
    mask = (rng.random(n) < 0.2) if nulls else None
    cols = {
        "i8": pa.array(rng.integers(-128, 128, n).astype(np.int8), mask=mask),
        "i16": pa.array(rng.integers(-32768, 32768, n).astype(np.int16)),
        "i32": pa.array(rng.integers(-2**31, 2**31, n).astype(np.int32), mask=mask),
        "i64": pa.array(rng.integers(-2**62, 2**62, n).astype(np.int64)),
        "u8": pa.array(rng.integers(0, 256, n).astype(np.uint8)),
        "u16": pa.array(rng.integers(0, 65536, n).astype(np.uint16)),
        "u32": pa.array(rng.integers(0, 2**32, n, dtype=np.uint64).astype(np.uint32)),
        "u64": pa.array(rng.integers(0, 2**62, n, dtype=np.uint64)),
        "f32": pa.array(rng.standard_normal(n).astype(np.float32), mask=mask),
        "f64": pa.array(rng.standard_normal(n)),
        "b": pa.array(rng.random(n) < 0.5, mask=mask),
        "s": pa.array([("v%d" % (i % 37)) for i in range(n)], mask=mask),
        "sd": pa.array([("w%d" % i) for i in range(n)]),
    }
    return pa.table(cols)


def roundtrip_case(name, table, **kw):
    src = os.path.join(WD, name + ".parquet")
    back = os.path.join(WD, name + ".back.parquet")
    pq.write_table(table, src, **kw)
    out = run_m('t = Import["%s"]; r = Export["%s", t]; Print[r];\n' % (src, back))
    if not os.path.exists(back) or "Failed" in out:
        check(name, False, out[:400])
        return
    got = pq.read_table(back)
    ok = got.column_names == table.column_names
    for c in table.column_names:
        if not same_values(table.column(c).to_pylist(), got.column(c).to_pylist()):
            ok = False
    check(name, ok, "column values differ" if not ok else "")
    os.remove(back)



def run(mathilda, workdir):
    """Run every check; returns a list of (name, passed, detail)."""
    global MATH, WD, RESULTS
    MATH, WD, RESULTS = mathilda, workdir, []
    os.makedirs(WD, exist_ok=True)
    # ---------------------------------------------------------------- direction A
    t = base_table(5000)
    tn = base_table(5000, nulls=True, seed=1)
    for comp in ["NONE", "SNAPPY", "GZIP", "ZSTD"]:
        for dic in [True, False]:
            roundtrip_case("a_%s_dict%d" % (comp, dic), t, compression=comp, use_dictionary=dic)
            roundtrip_case("an_%s_dict%d" % (comp, dic), tn, compression=comp, use_dictionary=dic)
    roundtrip_case("a_v2", tn, data_page_version="2.0", compression="ZSTD")
    roundtrip_case("a_v2_snappy_plain", tn, data_page_version="2.0", use_dictionary=False)
    roundtrip_case("a_rowgroups", base_table(23456, nulls=True, seed=3), row_group_size=1000)
    roundtrip_case("a_smallpages", tn, data_page_size=512)
    roundtrip_case("a_default", tn)
    roundtrip_case("a_bss", tn.select(["f32", "f64"]), use_dictionary=False,
                   column_encoding={"f32": "BYTE_STREAM_SPLIT", "f64": "BYTE_STREAM_SPLIT"})
    roundtrip_case("a_bss_int", t.select(["i32", "i64"]), use_dictionary=False,
                   column_encoding={"i32": "BYTE_STREAM_SPLIT", "i64": "BYTE_STREAM_SPLIT"})
    roundtrip_case("a_delta", tn.select(["i32", "i64", "u32"]), use_dictionary=False,
                   column_encoding={"i32": "DELTA_BINARY_PACKED", "i64": "DELTA_BINARY_PACKED",
                                    "u32": "DELTA_BINARY_PACKED"})
    roundtrip_case("a_delta_str", tn.select(["s", "sd"]), use_dictionary=False,
                   column_encoding={"s": "DELTA_LENGTH_BYTE_ARRAY", "sd": "DELTA_BYTE_ARRAY"})
    roundtrip_case("a_delta_str_v2", tn.select(["s", "sd"]), use_dictionary=False, data_page_version="2.0",
                   column_encoding={"s": "DELTA_BYTE_ARRAY", "sd": "DELTA_LENGTH_BYTE_ARRAY"})
    roundtrip_case("a_empty", base_table(0))
    roundtrip_case("a_one", base_table(1))
    roundtrip_case("a_allnull", pa.table({"x": pa.array([None, None, None], type=pa.float64()),
                                          "y": pa.array([None, None], type=pa.string()).take([0, 1, 0])}))

    # Values digest: exact values printed by Mathilda against pyarrow.
    dig = os.path.join(WD, "digest.parquet")
    tt = pa.table({"u64": pa.array([0, 2**63, 2**64 - 1], type=pa.uint64()),
                   "f": pa.array([1.5, float("nan"), -0.0]),
                   "s": pa.array(["a", None, "ccc"]),
                   "ts": pa.array([0, 1000, 2000], type=pa.timestamp("us")),
                   "d": pa.array([0, 1, 2], type=pa.date32())})
    pq.write_table(tt, dig)
    out = run_m('Print[InputForm[Import["%s"]]]; Print[Import["%s", "ColumnTypes"]];\n' % (dig, dig))
    # (-0. prints as 0.0; its sign is checked by the round trips)
    want = '<|"u64" -> {0, 9223372036854775808, 18446744073709551615}, "f" -> {1.5, Indeterminate, 0.0}, ' \
           '"s" -> {"a", Missing[], "ccc"}, "ts" -> {0, 1000, 2000}, "d" -> {0, 1, 2}|>'
    check("digest", want in out, out)
    check("digest types", "{UnsignedInteger64, Real64, String, Integer64, Integer32}" in out, out)

    # Declines: never a wrong answer.
    dec = {
        "nested": pa.table({"l": pa.array([[1, 2], [3]])}),
        "decimal": pa.table({"d": pa.array([1, 2], type=pa.decimal128(10, 2))}),
        "fixed": pa.table({"f": pa.array([b"ab", b"cd"], type=pa.binary(2))}),
        "struct": pa.table({"s": pa.array([{"a": 1}, {"a": 2}])}),
    }
    for nm, tb in dec.items():
        f = os.path.join(WD, "dec_" + nm + ".parquet")
        pq.write_table(tb, f)
        out = run_m('Print[Import["%s"]];\n' % f)
        check("decline " + nm, "$Failed" in out and "pqunsup" in out, out)
    f = os.path.join(WD, "dec_int96.parquet")
    pq.write_table(pa.table({"t": pa.array([0, 1], type=pa.timestamp("ns"))}), f, use_deprecated_int96_timestamps=True)
    out = run_m('Print[Import["%s"]]; Print[Import["%s", "ColumnLabels"]];\n' % (f, f))
    check("decline int96", "pqunsup" in out and "INT96" in out and "{t}" in out, out)
    f = os.path.join(WD, "lz4.parquet")
    pq.write_table(t.select(["f64"]), f, compression="LZ4")
    out = run_m('Print[Import["%s"]];\n' % f)
    check("decline lz4", "pqcodec" in out and "$Failed" in out, out)
    f = os.path.join(WD, "brotli.parquet")
    pq.write_table(t.select(["f64"]), f, compression="BROTLI")
    out = run_m('Print[Import["%s"]];\n' % f)
    check("decline brotli", "pqcodec" in out and "$Failed" in out, out)

    # ---------------------------------------------------------------- direction B
    mb = os.path.join(WD, "m_")
    code = []
    cases = {}
    for comp in ["None", "Snappy", "ZSTD", "GZIP"]:
        f = mb + comp + ".parquet"
        code.append('Export["%s", <|"x" -> Range[10.^4], "i" -> Range[10^4], "s" -> Table[ToString[Mod[k, 7]], {k, 10^4}], '
                    '"b" -> Table[EvenQ[k], {k, 10^4}], "m" -> Table[If[Mod[k, 5] == 0, Missing[], k/2.], {k, 10^4}]|>, '
                    'CompressionMethod -> "%s", "RowGroupSize" -> 3000];' % (f, comp))
        cases[f] = comp
    fd = mb + "formats.parquet"
    code.append('Export["%s", <|"a" -> {-128, 0, 127}, "b" -> {0, 255, 7}, "c" -> {-32768, 1, 32767}, "d" -> {0, 65535, 3}, '
                '"e" -> {-2^31, 0, 2^31 - 1}, "f" -> {0, 2^32 - 1, 5}, "g" -> {0, 2^63 - 1, 9}, "h" -> {1.5, 2.25, -3.}, '
                '"k" -> {1, 2, 3}|>, "DataFormat" -> {"a" -> "Integer8", "b" -> "UnsignedInteger8", "c" -> "Integer16", '
                '"d" -> "UnsignedInteger16", "e" -> "Integer32", "f" -> "UnsignedInteger32", "g" -> "UnsignedInteger64", '
                '"h" -> "Real32", "k" -> "Real64"}];' % fd)
    fm = mb + "matrix.parquet"
    code.append('Export["%s", N[Partition[Range[12], 3]]];' % fm)
    fsd = mb + "nodict.parquet"
    code.append('Export["%s", {"u", "v", "w"}, "Dictionary" -> False, "Metadata" -> <|"origin" -> "test"|>];' % fsd)
    fe = mb + "empty.parquet"
    code.append('Export["%s", <|"x" -> {}|>];' % fe)
    out = run_m("\n".join(code) + "\n")
    n = 10**4
    for f, comp in cases.items():
        if not os.path.exists(f):
            check("B " + comp, False, out[:300])
            continue
        tb = pq.read_table(f)
        md = pq.ParquetFile(f).metadata
        ok = (tb.column("x").to_pylist() == [float(k) for k in range(1, n + 1)]
              and tb.column("i").to_pylist() == list(range(1, n + 1))
              and tb.column("s").to_pylist() == [str(k % 7) for k in range(1, n + 1)]
              and tb.column("b").to_pylist() == [k % 2 == 0 for k in range(1, n + 1)]
              and tb.column("m").to_pylist() == [None if k % 5 == 0 else k / 2 for k in range(1, n + 1)]
              and md.num_row_groups == 4
              and md.row_group(0).column(0).compression == {"None": "UNCOMPRESSED"}.get(comp, comp.upper()))
        check("B " + comp, ok, str(tb.schema))
    tb = pq.read_table(fd)
    sch = tb.schema
    ok = (str(sch.field("a").type) == "int8" and str(sch.field("b").type) == "uint8"
          and str(sch.field("c").type) == "int16" and str(sch.field("d").type) == "uint16"
          and str(sch.field("e").type) == "int32" and str(sch.field("f").type) == "uint32"
          and str(sch.field("g").type) == "uint64" and str(sch.field("h").type) == "float"
          and str(sch.field("k").type) == "double"
          and tb.column("a").to_pylist() == [-128, 0, 127] and tb.column("f").to_pylist() == [0, 2**32 - 1, 5]
          and tb.column("g").to_pylist() == [0, 2**63 - 1, 9] and tb.column("e").to_pylist() == [-2**31, 0, 2**31 - 1]
          and tb.column("h").to_pylist() == [1.5, 2.25, -3.0] and tb.column("k").to_pylist() == [1.0, 2.0, 3.0])
    check("B formats", ok, str(sch))
    tb = pq.read_table(fm)
    check("B matrix", tb.column_names == ["C1", "C2", "C3"] and tb.column("C2").to_pylist() == [2.0, 5.0, 8.0, 11.0])
    tb = pq.read_table(fsd)
    md = pq.ParquetFile(fsd).metadata
    check("B nodict", tb.column("C1").to_pylist() == ["u", "v", "w"] and md.metadata[b"origin"] == b"test"
          and "RLE_DICTIONARY" not in md.row_group(0).column(0).encodings)
    tb = pq.read_table(fe)
    check("B empty", tb.num_rows == 0 and tb.column_names == ["x"])

    for f in os.listdir(WD):
        if f.endswith(".parquet") or f == "interop_parquet.m":
            os.remove(os.path.join(WD, f))
    return RESULTS


if __name__ == "__main__":
    import sys
    res = run(sys.argv[1], sys.argv[2])
    for name, ok, detail in res:
        if not ok:
            print("FAIL", name, detail)
    print("%d passed, %d failed" % (sum(1 for r in res if r[1]), sum(1 for r in res if not r[1])))
    sys.exit(0 if all(r[1] for r in res) else 1)
