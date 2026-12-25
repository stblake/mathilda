"""281-scientific-io / Parquet -- pyarrow.parquet side of parquet_bench.m.

Run:   python parquet_bench.py      (numpy, pyarrow)

Same cases and labels as parquet_bench.m: "parquet <op> <data> <n> <codec>",
op write|read, data f64|f32|i32|tab3, n 1e5|1e7, codec none|snappy|zstd.
Writes use use_dictionary=False (Mathilda never dictionary-encodes numbers);
reads are pq.read_table, which leaves the data in Arrow buffers -- the
strictest bar; converting to numpy (Mathilda's result is a contiguous packed
array) costs pyarrow more again for multi-chunk columns. Each case prints
BENCH<TAB>label<TAB>milliseconds (the benchmarks/ emit contract): the median
of 21 warm runs at 1e5 and 5 at 1e7 after one untimed warm-up. Files live in a temporary directory, removed at the end.
"""
import os
import shutil
import statistics
import tempfile
import time

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


def median_time(fn, reps):
    fn()
    ts = []
    for _ in range(reps):
        t0 = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t0)
    return statistics.median(ts)


def main():
    d = tempfile.mkdtemp(prefix="parquet_bench_")
    rng = np.random.default_rng(281)
    try:
        for n, nlabel, reps in [(10**5, "1e5", 21), (10**7, "1e7", 5)]:
            f64 = rng.uniform(-1, 1, n)
            f32 = rng.uniform(-1, 1, n).astype(np.float32)
            i32 = rng.integers(-2**31, 2**31, n).astype(np.int32)
            tables = [("f64", pa.table({"C1": f64})), ("f32", pa.table({"C1": f32})),
                      ("i32", pa.table({"C1": i32})),
                      ("tab3", pa.table({"x": f64, "y": f32, "k": i32}))]
            for name, tb in tables:
                for codec, label in [("NONE", "none"), ("SNAPPY", "snappy"), ("ZSTD", "zstd")]:
                    f = os.path.join(d, "py_%s_%s_%s.parquet" % (name, nlabel, label))
                    w = median_time(lambda: pq.write_table(tb, f, compression=codec, use_dictionary=False), reps)
                    r = median_time(lambda: pq.read_table(f), reps)
                    print("BENCH\tparquet write %s %s %s\t%.3f" % (name, nlabel, label, 1000 * w), flush=True)
                    print("BENCH\tparquet read %s %s %s\t%.3f" % (name, nlabel, label, 1000 * r), flush=True)
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    main()
