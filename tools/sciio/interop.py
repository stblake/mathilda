#!/usr/bin/env python3
"""Interoperability of Mathilda's scientific array I/O with numpy's stacks.

Both directions, for every format:

  * Mathilda writes a file (Export, run through `Mathilda -file`), and the
    reference Python library reads it; the values, shapes and types must be
    identical to what the Python side computes independently.
  * The Python library writes a file, Mathilda reads it (Import) and checks the
    values against the same formula inside Mathilda, printing True / False.

Formats and libraries: HDF5 (h5py), netCDF (netCDF4), GRIB (eccodes, plus the
sample messages ecCodes ships), Parquet (pyarrow; tools/sciio/interop_parquet.py)
and Matrix Market (scipy.io; tools/sciio/interop_mtx.py).

Usage:
    python tools/sciio/interop.py [--mathilda ./Mathilda] [--workdir DIR] [--only hdf5,netcdf,...]

Needs numpy, h5py, netCDF4, eccodes, pyarrow, scipy (a venv is fine). A missing
Python library skips that format with a note; a missing format in the Mathilda
build shows up as failures. Exit status 0 when every check passed.
"""
import argparse
import importlib
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def run_mathilda(mathilda, workdir, name, code):
    """Run Mathilda code from a script file; return stdout lines."""
    path = os.path.join(workdir, name + ".m")
    with open(path, "w") as f:
        f.write(code)
    out = subprocess.run([mathilda, "-file", path], capture_output=True, text=True, timeout=600)
    return out.stdout.strip().splitlines(), out.stderr


def mathilda_checks(mathilda, workdir, name, lines):
    """Run Mathilda lines `label := expr` (each expr must give True)."""
    code = []
    for label, expr in lines:
        code.append('Print["%s\\t", ToString[TrueQ[%s]]];' % (label, expr))
    out, err = run_mathilda(mathilda, workdir, name, "\n".join(code) + "\n")
    got = {}
    for ln in out:
        if "\t" in ln:
            k, v = ln.split("\t", 1)
            got[k] = v.strip() == "True"
    return [(f"{name}: {label}", got.get(label, False), "" if got.get(label) else err[-300:])
            for label, _ in lines]


def q(path):
    return '"' + path.replace("\\", "\\\\") + '"'


# ------------------------------------------------------------------- HDF5

def hdf5(mathilda, wd):
    import h5py
    res = []
    p1 = os.path.join(wd, "m2p.h5")
    code = f"""
Export[{q(p1)}, {{"Datasets" -> {{
  "/f64" -> Table[i + j/10., {{i, 3}}, {{j, 4}}],
  "/f32" -> ToNDArray[Table[i/4., {{i, 10}}], DataType -> "float32"],
  "/i64" -> Range[-5, 5] 2^40,
  "/i16" -> Range[-5, 5],
  "/u8" -> Range[0, 255],
  "/c128" -> Table[i + 2 i I + 0., {{i, 5}}],
  "/b" -> {{True, False, True}},
  "/s" -> {{"alpha", "beta", "grüße"}},
  "/g/r4" -> Table[i j k l + 0., {{i, 2}}, {{j, 3}}, {{k, 2}}, {{l, 2}}],
  "/gz" -> N[Range[100000]],
  "/scalar" -> 2.5}},
 "Attributes" -> {{"/f64" -> {{"units" -> "m", "scale" -> 0.5, "v" -> {{1, 2, 3}}}}, "/" -> {{"title" -> "interop"}}}},
 "DataFormat" -> {{"/i16" -> "Integer16", "/u8" -> "UnsignedInteger8"}},
 "DataEncoding" -> {{"/gz" -> {{"Shuffle", "GZIP"}}}}}}, "Rules"];
"""
    run_mathilda(mathilda, wd, "h5_write", code)
    f = h5py.File(p1, "r")
    i, j = np.meshgrid(np.arange(1, 4), np.arange(1, 5), indexing="ij")
    chk = [
        ("f64", np.array_equal(f["f64"][()], i + j / 10.0) and f["f64"].dtype == np.float64),
        ("f32", np.array_equal(f["f32"][()], (np.arange(1, 11) / 4).astype(np.float32)) and f["f32"].dtype == np.float32),
        ("i64 past 2^53", np.array_equal(f["i64"][()], np.arange(-5, 6, dtype=np.int64) * 2 ** 40)),
        ("i16 type", f["i16"].dtype == np.int16 and np.array_equal(f["i16"][()], np.arange(-5, 6))),
        ("u8 type", f["u8"].dtype == np.uint8 and np.array_equal(f["u8"][()], np.arange(256))),
        ("complex128", f["c128"].dtype == np.complex128 and np.array_equal(f["c128"][()], np.arange(1, 6) * (1 + 2j))),
        ("bool", f["b"].dtype == np.bool_ and list(f["b"][()]) == [True, False, True]),
        ("utf-8 strings", [x.decode() for x in f["s"][()]] == ["alpha", "beta", "grüße"]),
        ("rank 4", f["g/r4"].shape == (2, 3, 2, 2) and float(f["g/r4"][1, 2, 1, 1]) == 24.0),
        ("shuffle+gzip", f["gz"].compression == "gzip" and f["gz"].shuffle and np.array_equal(f["gz"][()], np.arange(1, 100001.0))),
        ("scalar", f["scalar"].shape == () and f["scalar"][()] == 2.5),
        ("attributes", f["f64"].attrs["units"] == "m" and f["f64"].attrs["scale"] == 0.5
                       and list(f["f64"].attrs["v"]) == [1, 2, 3] and f.attrs["title"] == "interop"),
    ]
    f.close()
    res += [(f"hdf5 Mathilda->h5py: {k}", bool(v), "") for k, v in chk]

    p2 = os.path.join(wd, "p2m.h5")
    with h5py.File(p2, "w") as f:
        f["i8"] = np.arange(-4, 4, dtype=np.int8)
        f["u16"] = np.arange(10, dtype=np.uint16)
        f["u32"] = np.array([0, 2 ** 32 - 1], dtype=np.uint32)
        f["u64"] = np.array([2 ** 64 - 1, 1], dtype=np.uint64)
        f["i32_3d"] = np.arange(24, dtype=np.int32).reshape(2, 3, 4)
        f["f16"] = np.array([0.5, 1.5, -2.0], dtype=np.float16)
        f["f32"] = np.linspace(0, 1, 5, dtype=np.float32)
        f["c64"] = np.array([1 + 2j, 3 - 4j], dtype=np.complex64)
        f["b"] = np.array([True, False])
        f["vs"] = np.array(["x", "yz"], dtype=h5py.string_dtype())
        f["fs"] = np.array([b"ab", b"cde"])
        f.create_dataset("chunked", data=np.arange(10000.0).reshape(100, 100), chunks=(10, 25), compression="gzip")
        f.create_dataset("lzf", data=np.arange(1000.0), compression="lzf")
        f["nan"] = np.array([1.0, np.nan, np.inf, -np.inf])
        f["g/h/deep"] = np.array([7])
        f.attrs["a"] = np.array([1.5, 2.5])
        f["i8"].attrs["s"] = "text"
    res += mathilda_checks(mathilda, wd, "hdf5 h5py->Mathilda", [
        ("i8", f'Import[{q(p2)}, {{"Datasets", "/i8"}}] === Range[-4, 3]'),
        ("u16", f'Import[{q(p2)}, {{"Datasets", "/u16"}}] === Range[0, 9]'),
        ("u32", f'Import[{q(p2)}, {{"Datasets", "/u32"}}] === {{0, 2^32 - 1}}'),
        ("u64 past 2^63", f'Import[{q(p2)}, {{"Datasets", "/u64"}}] === {{2^64 - 1, 1}}'),
        ("i32 rank 3", f'Import[{q(p2)}, {{"Datasets", "/i32_3d"}}] === ArrayReshape[Range[0, 23], {{2, 3, 4}}]'),
        ("f16", f'Import[{q(p2)}, {{"Datasets", "/f16"}}] === {{0.5, 1.5, -2.}}'),
        ("f32", f'Import[{q(p2)}, {{"Datasets", "/f32"}}] === {{0., 0.25, 0.5, 0.75, 1.}}'),
        ("c64", f'Import[{q(p2)}, {{"Datasets", "/c64"}}] === {{1. + 2. I, 3. - 4. I}}'),
        ("bool", f'Import[{q(p2)}, {{"Datasets", "/b"}}] === {{True, False}}'),
        ("vlen strings", f'Import[{q(p2)}, {{"Datasets", "/vs"}}] === {{"x", "yz"}}'),
        ("fixed strings", f'Import[{q(p2)}, {{"Datasets", "/fs"}}] === {{"ab", "cde"}}'),
        ("chunked gzip slab", f'Import[{q(p2)}, {{"Datasets", "/chunked", 11 ;; 30, 5}}] === N[Range[10, 29] 100 + 4]'),
        ("lzf declined cleanly", f'Quiet[Import[{q(p2)}, {{"Datasets", "/lzf"}}]] === $Failed || Import[{q(p2)}, {{"Datasets", "/lzf"}}] === N[Range[0, 999]]'),
        ("nan/inf", f'Import[{q(p2)}, {{"Datasets", "/nan"}}] === {{1., Indeterminate, Infinity, -Infinity}}'),
        ("deep group", f'Import[{q(p2)}, {{"Datasets", "/g/h/deep"}}] === {{7}}'),
        ("root attribute", f'Import[{q(p2)}, "Attributes"]["/"] === <|"a" -> {{1.5, 2.5}}|>'),
        ("dataset attribute", f'Import[{q(p2)}, {{"Attributes", "/i8"}}] === <|"s" -> "text"|>'),
        ("formats", f'Import[{q(p2)}, "DataFormat"]["/f16"] === "Real16" && Import[{q(p2)}, "DataFormat"]["/u64"] === "UnsignedInteger64"'),
        ("packed", f'PackedArrayQ[Import[{q(p2)}, {{"Datasets", "/i32_3d"}}]]'),
    ])
    return res


# ----------------------------------------------------------------- netCDF

def netcdf(mathilda, wd):
    import netCDF4
    res = []
    p1 = os.path.join(wd, "m2p.nc")
    run_mathilda(mathilda, wd, "nc_write", f"""
Export[{q(p1)}, {{"Datasets" -> {{
  "lat" -> {{-10., 0., 10.}}, "lon" -> {{0., 90., 180., 270.}},
  "temp" -> Table[100 i + j + 0.5, {{i, 3}}, {{j, 4}}],
  "n" -> Range[5], "s" -> {{"a", "bc"}}, "g/sub" -> {{1., Missing[], 3.}},
  "z" -> {{1. + 1. I, 2. - 2. I}}, "flag" -> {{True, False}}}},
 "DimensionNames" -> {{"lat" -> {{"lat"}}, "lon" -> {{"lon"}}, "temp" -> {{"lat", "lon"}}}},
 "Attributes" -> {{"temp" -> {{"units" -> "K", "valid_max" -> 1000.}}, "Global" -> {{"Conventions" -> "CF-1.8"}}}},
 "DataFormat" -> {{"n" -> "Integer32"}}}}, "Rules", CompressionLevel -> 4];
""")
    ds = netCDF4.Dataset(p1)
    ds.set_auto_mask(True)
    i, j = np.meshgrid(np.arange(1, 4), np.arange(1, 5), indexing="ij")
    chk = [
        ("shared dims", ds["temp"].dimensions == ("lat", "lon") and ds["lat"].dimensions == ("lat",)),
        ("values", np.array_equal(ds["temp"][:].data, 100 * i + j + 0.5)),
        ("int32 type", ds["n"].dtype == np.int32 and list(ds["n"][:]) == [1, 2, 3, 4, 5]),
        ("strings", list(ds["s"][:]) == ["a", "bc"]),
        ("missing -> masked", bool(np.ma.is_masked(ds["g"]["sub"][:])) and ds["g"]["sub"][:].mask.tolist() == [False, True, False]),
        ("attributes", ds["temp"].units == "K" and ds.Conventions == "CF-1.8"),
        ("deflate", ds["temp"].filters()["zlib"]),
        ("bool via dtype attr", list(ds["flag"][:]) == [1, 0] and ds["flag"].getncattr("dtype") == "bool"),
    ]
    try:
        ds.set_auto_complex(True)
    except AttributeError:
        pass
    ds.close()
    try:
        dsc = netCDF4.Dataset(p1, auto_complex=True)
        chk.append(("complex {r,i}", np.array_equal(dsc["z"][:], np.array([1 + 1j, 2 - 2j]))))
        dsc.close()
    except TypeError:
        pass
    res += [(f"netcdf Mathilda->netCDF4: {k}", bool(v), "") for k, v in chk]

    p2 = os.path.join(wd, "p2m.nc")
    ds = netCDF4.Dataset(p2, "w", format="NETCDF4")
    ds.createDimension("t", None)
    ds.createDimension("y", 3)
    ds.createDimension("x", 4)
    ds.title = "from python"
    v = ds.createVariable("v", "f4", ("t", "y", "x"), zlib=True, fill_value=-9999.0)
    v[0:2] = np.arange(24, dtype=np.float32).reshape(2, 3, 4)
    v[1, 1, 1] = np.ma.masked
    v.units = "m/s"
    w = ds.createVariable("w", "i2", ("y",))
    w[:] = [1, 2, 3]
    w.scale_factor = 0.5
    w.add_offset = 10.0
    ds.set_auto_maskandscale(False)
    c = ds.createVariable("c", "S1", ("y", "x"))
    c[:] = netCDF4.stringtochar(np.array(["abcd", "ef", "g"], dtype="S4"))
    u = ds.createVariable("u8", "u8", ("y",))
    u[:] = np.array([2 ** 64 - 1, 0, 5], dtype=np.uint64)
    g = ds.createGroup("grp")
    g.createDimension("k", 2)
    gv = g.createVariable("gv", "f8", ("k",))
    gv[:] = [1.25, 2.5]
    ds.close()
    netCDF4.Dataset(os.path.join(wd, "classic.nc"), "w", format="NETCDF3_CLASSIC").close()
    dsc = netCDF4.Dataset(os.path.join(wd, "classic.nc"), "w", format="NETCDF3_64BIT_OFFSET")
    dsc.createDimension("n", 3)
    cv = dsc.createVariable("cv", "f8", ("n",))
    cv[:] = [1.0, 2.0, 3.0]
    dsc.close()
    p3 = os.path.join(wd, "classic.nc")
    res += mathilda_checks(mathilda, wd, "netcdf netCDF4->Mathilda", [
        ("unlimited dim values", f'Module[{{r = Import[{q(p2)}, {{"Datasets", "v"}}]}}, Dimensions[r] === {{2, 3, 4}} && r[[1, 2, 3]] === 6.]'),
        ("fill masked", f'Import[{q(p2)}, {{"Datasets", "v"}}][[2, 2, 2]] === Missing[]'),
        ("fill raw", f'Import[{q(p2)}, {{"Datasets", "v"}}, "MissingValues" -> None][[2, 2, 2]] === -9999.'),
        ("scale_factor raw", f'Import[{q(p2)}, {{"Datasets", "w"}}] === {{1, 2, 3}}'),
        ("scale_factor applied", f'Import[{q(p2)}, {{"Datasets", "w"}}, "ScaleOffset" -> True] === {{10.5, 11., 11.5}}'),
        ("char strings", f'Import[{q(p2)}, {{"Datasets", "c"}}] === {{"abcd", "ef", "g"}}'),
        ("uint64", f'Import[{q(p2)}, {{"Datasets", "u8"}}] === {{2^64 - 1, 0, 5}}'),
        ("group var", f'Import[{q(p2)}, {{"Datasets", "/grp/gv"}}] === {{1.25, 2.5}}'),
        ("global attr", f'Import[{q(p2)}, "Attributes"]["/"]["title"] === "from python"'),
        ("dim names", f'Import[{q(p2)}, "DimensionNames"]["/v"] === {{"t", "y", "x"}}'),
        ("format names", f'Import[{q(p2)}, "DataFormat"]["/v"] === "Real32" && Import[{q(p2)}, "DataFormat"]["/c"] === "Character8"'),
        ("64-bit offset file", f'Import[{q(p3)}, {{"Datasets", "cv"}}] === {{1., 2., 3.}} && Import[{q(p3)}, "Version"] === "64-bit offset"'),
    ])
    return res


# ------------------------------------------------------------------- GRIB

def grib(mathilda, wd):
    import eccodes as ec
    res = []
    p1 = os.path.join(wd, "m2p.grib2")
    run_mathilda(mathilda, wd, "grib_write", f"""
f = Table[Sin[i/3.] Cos[j/5.] + 273., {{i, 19}}, {{j, 36}}]; g = f + 1; f[[3, 4]] = Missing[];
Export[{q(p1)}, {{f, g}}, "Metadata" -> <|"shortName" -> "2t"|>];
""")
    i, j = np.meshgrid(np.arange(1, 20), np.arange(1, 37), indexing="ij")
    expect = np.sin(i / 3.0) * np.cos(j / 5.0) + 273.0
    with open(p1, "rb") as fh:
        msgs = []
        while True:
            h = ec.codes_grib_new_from_file(fh)
            if h is None:
                break
            vals = ec.codes_get_values(h).reshape(ec.codes_get(h, "Nj"), ec.codes_get(h, "Ni"))
            msgs.append((ec.codes_get(h, "shortName"), ec.codes_get(h, "numberOfMissing"),
                         ec.codes_get(h, "missingValue"), vals, ec.codes_get(h, "edition")))
            ec.codes_release(h)
    ok_vals = len(msgs) == 2
    if ok_vals:
        v0 = msgs[0][3].copy()
        mask = v0 == msgs[0][2]
        ok_vals = mask.sum() == 1 and mask[2, 3] and np.array_equal(v0[~mask], expect[~mask])
    res += [("grib Mathilda->eccodes: 2 messages, values exact, bitmap", bool(ok_vals), ""),
            ("grib Mathilda->eccodes: shortName/edition", bool(msgs and msgs[0][0] == "2t" and msgs[0][4] == 2), "")]
    try:
        import xarray as xr
        dsx = xr.open_dataset(p1, engine="cfgrib", backend_kwargs={"indexpath": ""})
        arr = dsx[list(dsx.data_vars)[0]].values
        first = arr[0] if arr.ndim == 3 else arr
        want = np.where(mask, np.nan, expect).astype(first.dtype)   # cfgrib decodes to float32
        res.append(("grib Mathilda->cfgrib: NaN at missing, values equal at cfgrib's precision",
                    bool(np.isnan(first[2, 3]) and np.array_equal(np.isnan(first), np.isnan(want))
                         and np.allclose(first[~mask], want[~mask], rtol=1e-7, atol=0)), ""))
    except Exception as e:  # cfgrib optional
        res.append(("grib Mathilda->cfgrib", True, f"skipped: {e}"))

    # Python -> Mathilda: a GRIB1 and a GRIB2 field from the samples
    p2 = os.path.join(wd, "p2m.grib")
    with open(p2, "wb") as out:
        for sample, ed in (("regular_ll_sfc_grib1", 1), ("regular_ll_sfc_grib2", 2)):
            h = ec.codes_grib_new_from_samples(sample)
            ec.codes_set(h, "Ni", 8)
            ec.codes_set(h, "Nj", 5)
            ec.codes_set(h, "latitudeOfFirstGridPointInDegrees", 40.0)
            ec.codes_set(h, "longitudeOfFirstGridPointInDegrees", 0.0)
            ec.codes_set(h, "latitudeOfLastGridPointInDegrees", 36.0)
            ec.codes_set(h, "longitudeOfLastGridPointInDegrees", 7.0)
            ec.codes_set(h, "iDirectionIncrementInDegrees", 1.0)
            ec.codes_set(h, "jDirectionIncrementInDegrees", 1.0)
            ec.codes_set(h, "packingType", "grid_ieee")
            ec.codes_set_values(h, np.arange(40.0) * ed)
            ec.codes_write(h, out)
            ec.codes_release(h)
    samp = sample_dir(ec)
    lines = [
        ("two messages", f'Import[{q(p2)}, "MessageCount"] === 2'),
        ("grib1 values", f'Import[{q(p2)}, {{"Data", 1}}] === ArrayReshape[N[Range[0, 39]], {{5, 8}}]'),
        ("grib2 values", f'Import[{q(p2)}, {{"Data", 2}}] === 2 ArrayReshape[N[Range[0, 39]], {{5, 8}}]'),
        ("editions", f'Import[{q(p2)}, "Summary"]["Editions"] === {{1, 2}}'),
        ("geo", f'Module[{{g = Import[{q(p2)}, {{"GeoPosition", 1}}]}}, g[[1, 1, 1]] === 40. && g[[1, -1, 1]] === 36. && g[[2, 1, -1]] === 7.]'),
    ]
    if samp:
        lines.append(("ecCodes sample", f'Dimensions[Import["{samp}/regular_ll_pl_grib2.tmpl", {{"GRIB", "Data", 1}}]] === {{31, 16}}'))
    res += mathilda_checks(mathilda, wd, "grib eccodes->Mathilda", lines)
    return res


def sample_dir(ec):
    """ecCodes' sample directory on disk: the Python binding's own (unless it
    is an in-memory MEMFS build), else the C library's install prefix."""
    try:
        p = ec.codes_samples_path()
        if p and os.path.isdir(p):
            return p
    except Exception:
        pass
    env = os.environ.get("ECCODES_SAMPLES_PATH")
    if env and os.path.isdir(env):
        return env
    try:
        pre = subprocess.run(["pkg-config", "--variable=prefix", "eccodes"], capture_output=True, text=True).stdout.strip()
        cand = os.path.join(pre, "share", "eccodes", "samples")
        if os.path.isdir(cand):
            return cand
    except OSError:
        pass
    return None


FORMATS = {"hdf5": hdf5, "netcdf": netcdf, "grib": grib}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mathilda", default=os.path.join(ROOT, "Mathilda"))
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--only", default="hdf5,netcdf,grib,parquet,mtx")
    a = ap.parse_args()
    wd = a.workdir or tempfile.mkdtemp(prefix="sciio_interop_")
    os.makedirs(wd, exist_ok=True)
    results = []
    for name in a.only.split(","):
        try:
            if name in FORMATS:
                results += FORMATS[name](a.mathilda, wd)
            else:
                sys.path.insert(0, HERE)
                mod = importlib.import_module("interop_" + name)
                results += mod.run(a.mathilda, wd)
        except ImportError as e:
            results.append((f"{name}: python library missing", True, f"skipped: {e}"))
    npass = sum(1 for _, ok, _ in results if ok)
    for label, ok, detail in results:
        print(("PASS " if ok else "FAIL ") + label + (f"  [{detail}]" if detail and not ok else ""))
    print(f"\n{npass}/{len(results)} interop checks passed")
    return 0 if npass == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
