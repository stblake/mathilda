#!/usr/bin/env python3
"""281-scientific-io / HDF5, netCDF, GRIB -- the numpy column.

Twin of ``h5nc_bench.m``: same labels, same sizes, same settings, warm medians.

  hdf5    h5py: ``f.create_dataset(data=..., compression="gzip", ...)`` and
          ``f["x"][()]``
  netcdf  netCDF4-python with its defaults (auto-masking on, as the Mathilda
          side applies the CF missing-value rules by default)
  grib    eccodes: one handle per message, ``codes_set_values`` / ``codes_write``
          and ``codes_get_values``; plus ``[cfgrib]`` read lines (xarray +
          cfgrib, ``.values`` of the variable) for reference

i32: numpy writes and reads an int32 array (Mathilda narrows int64 Integers on
write and widens to int64 on read, since it has no 32-bit integer dtype).

Usage:  python h5nc_bench.py [--max 10000000]
"""
import os
import statistics
import sys
import tempfile
import time

import numpy as np

MAX = 10 ** 8
if "--max" in sys.argv:
    MAX = int(sys.argv[sys.argv.index("--max") + 1])
DIR = os.path.join(tempfile.gettempdir(), "numpy_h5nc_bench")
os.makedirs(DIR, exist_ok=True)


def median(fn, reps):
    fn()
    ts = []
    for _ in range(reps):
        t = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t)
    return statistics.median(ts)


def emit(label, secs):
    print("BENCH\t%s\t%.3f" % (label, 1000.0 * secs), flush=True)


def reps(n):
    return 21 if n <= 10 ** 5 else 5 if n <= 10 ** 7 else 3


def shape(kind, n):
    if kind == "1d":
        return (n,)
    return {10 ** 5: (50, 40, 50), 10 ** 7: (200, 250, 200)}.get(n, (400, 500, 500))


def chunks_for(shp, itemsize):
    """About 1 MiB, whole trailing axes first (what the Mathilda side does)."""
    target = max(1, (1 << 20) // itemsize)
    c = [1] * len(shp)
    prod = 1
    for ax in range(len(shp) - 1, -1, -1):
        if prod * shp[ax] <= target:
            c[ax] = shp[ax]
            prod *= shp[ax]
        else:
            c[ax] = max(1, target // prod)
            break
    return tuple(c)


def tag(n):
    return "1e%d" % round(np.log10(n))


def hdf5_cases(x, dt, kind, n, codec):
    import h5py
    p = os.path.join(DIR, "b.h5")
    kw = {}
    if codec == "gzip4":
        kw = dict(compression="gzip", compression_opts=4, chunks=chunks_for(x.shape, x.dtype.itemsize))

    def w():
        with h5py.File(p, "w") as f:
            f.create_dataset("x", data=x, **kw)

    def r():
        with h5py.File(p, "r") as f:
            return f["x"][()]
    emit("hdf5 write %s %s %s %s" % (dt, kind, tag(n), codec), median(w, reps(n)))
    emit("hdf5 read %s %s %s %s" % (dt, kind, tag(n), codec), median(r, reps(n)))
    os.remove(p)


def netcdf_cases(x, dt, kind, n, codec):
    import netCDF4
    p = os.path.join(DIR, "b.nc")
    kw = {}
    if codec == "gzip4":
        kw = dict(zlib=True, complevel=4, chunksizes=chunks_for(x.shape, x.dtype.itemsize))

    def w():
        with netCDF4.Dataset(p, "w") as ds:
            dims = []
            for k, s in enumerate(x.shape):
                ds.createDimension("x_dim%d" % (k + 1), s)
                dims.append("x_dim%d" % (k + 1))
            v = ds.createVariable("x", x.dtype, dims, **kw)
            v[...] = x

    def r():
        with netCDF4.Dataset(p) as ds:
            return ds["x"][...]
    emit("netcdf write %s %s %s %s" % (dt, kind, tag(n), codec), median(w, reps(n)))
    emit("netcdf read %s %s %s %s" % (dt, kind, tag(n), codec), median(r, reps(n)))
    os.remove(p)


def int64_cases(x64, kind, n, codec):
    """The work Mathilda does for i32: write int64 data as int32, read int32
    into an int64 array."""
    import h5py
    import netCDF4
    p = os.path.join(DIR, "b64.h5")
    kw = {}
    if codec == "gzip4":
        kw = dict(compression="gzip", compression_opts=4, chunks=chunks_for(x64.shape, 4))

    def w():
        with h5py.File(p, "w") as f:
            f.create_dataset("x", data=x64.astype(np.int32), **kw)

    def r():
        with h5py.File(p, "r") as f:
            return f["x"][()].astype(np.int64)
    emit("hdf5 write i32 %s %s %s [int64]" % (kind, tag(n), codec), median(w, reps(n)))
    emit("hdf5 read i32 %s %s %s [int64]" % (kind, tag(n), codec), median(r, reps(n)))
    os.remove(p)
    p = os.path.join(DIR, "b64.nc")
    kw = dict(zlib=True, complevel=4, chunksizes=chunks_for(x64.shape, 4)) if codec == "gzip4" else {}

    def nw():
        with netCDF4.Dataset(p, "w") as ds:
            dims = []
            for k, s_ in enumerate(x64.shape):
                ds.createDimension("x_dim%d" % (k + 1), s_)
                dims.append("x_dim%d" % (k + 1))
            v = ds.createVariable("x", "i4", dims, **kw)
            v[...] = x64.astype(np.int32)

    def nr():
        with netCDF4.Dataset(p) as ds:
            return ds["x"][...].astype(np.int64)
    emit("netcdf write i32 %s %s %s [int64]" % (kind, tag(n), codec), median(nw, reps(n)))
    emit("netcdf read i32 %s %s %s [int64]" % (kind, tag(n), codec), median(nr, reps(n)))
    os.remove(p)


def grib_cases(n):
    import eccodes as ec
    idx = np.arange(1, n + 1, dtype=np.int64)
    fields = (250.0 + 60.0 * np.mod(idx * 0.6180339887498949, 1.0)).reshape(n // 10 ** 5, 250, 400)
    p = os.path.join(DIR, "b.grib2")
    for pk in ("ieee", "simple16"):
        def w():
            with open(p, "wb") as out:
                for fld in fields:
                    h = ec.codes_grib_new_from_samples("regular_ll_sfc_grib2")
                    ec.codes_set(h, "Ni", 400)
                    ec.codes_set(h, "Nj", 250)
                    ec.codes_set(h, "latitudeOfFirstGridPointInDegrees", 90.0)
                    ec.codes_set(h, "longitudeOfFirstGridPointInDegrees", 0.0)
                    ec.codes_set(h, "latitudeOfLastGridPointInDegrees", -90.0)
                    ec.codes_set(h, "longitudeOfLastGridPointInDegrees", 359.1)
                    ec.codes_set(h, "iDirectionIncrementInDegrees", 0.9)
                    ec.codes_set(h, "jDirectionIncrementInDegrees", 180.0 / 249)
                    if pk == "ieee":
                        ec.codes_set(h, "packingType", "grid_ieee")
                        ec.codes_set(h, "precision", 2)
                    else:
                        ec.codes_set(h, "packingType", "grid_simple")
                        ec.codes_set(h, "bitsPerValue", 16)
                    ec.codes_set_values(h, fld.ravel())
                    ec.codes_write(h, out)
                    ec.codes_release(h)

        def r():
            out = []
            with open(p, "rb") as fh:
                while True:
                    h = ec.codes_grib_new_from_file(fh)
                    if h is None:
                        break
                    out.append(ec.codes_get_values(h).reshape(250, 400))
                    ec.codes_release(h)
            return out
        emit("grib write %s %s" % (tag(n), pk), median(w, reps(n)))
        emit("grib read %s %s" % (tag(n), pk), median(r, reps(n)))
        try:
            import xarray as xr

            def rc():
                with xr.open_dataset(p, engine="cfgrib", backend_kwargs={"indexpath": ""}) as ds:
                    return ds[list(ds.data_vars)[0]].values
            emit("grib read %s %s [cfgrib]" % (tag(n), pk), median(rc, reps(n)))
        except Exception:
            pass
        os.remove(p)


def main():
    for n in [m for m in (10 ** 5, 10 ** 7, 10 ** 8) if m <= MAX]:
        for kind in ("1d", "3d"):
            shp = shape(kind, n)
            idx = np.arange(1, n + 1, dtype=np.int64)
            f64 = np.mod(idx * 0.6180339887498949, 1.0).reshape(shp)
            i64 = ((idx * 2654435761) % 2 ** 31 - 2 ** 30).reshape(shp)
            data = {"f64": f64, "f32": f64.astype(np.float32), "i32": i64.astype(np.int32)}
            del idx
            for dt in ("f64", "f32", "i32"):
                for codec in ("none", "gzip4"):
                    if n == 10 ** 8 and codec != "none":
                        continue
                    hdf5_cases(data[dt], dt, kind, n, codec)
                    netcdf_cases(data[dt], dt, kind, n, codec)
                    if dt == "i32":
                        int64_cases(i64, kind, n, codec)
            del data, i64
    for n in [m for m in (10 ** 5, 10 ** 7) if m <= MAX]:
        grib_cases(n)


if __name__ == "__main__":
    main()
