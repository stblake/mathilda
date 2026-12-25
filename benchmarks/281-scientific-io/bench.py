#!/usr/bin/env python3
"""Experiment 281 -- scientific array I/O, the numpy column.

Runs the three halves (h5nc_bench.py, parquet_bench.py, mtx_bench.py) in turn;
each prints ``BENCH<TAB>label<TAB>milliseconds`` lines whose labels match the
Mathilda halves. Needs numpy, h5py, netCDF4, eccodes (+ xarray/cfgrib for the
[cfgrib] reference lines), pyarrow, scipy (+ fast_matrix_market for [fmm]).
Results and the analysis are in README.md.
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
for name in ("h5nc_bench.py", "parquet_bench.py", "mtx_bench.py"):
    sys.argv = [name] + sys.argv[1:]
    runpy.run_path(os.path.join(HERE, name), run_name="__main__")
