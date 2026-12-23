# xmathilda — a xeus-based Jupyter kernel for Mathilda

A native C++ Jupyter kernel that runs Mathilda in process. It embeds the
evaluator through Mathilda's C ABI (`src/ffi/mathilda_ffi.h`) and lets
[xeus](https://github.com/jupyter-xeus/xeus) handle the Jupyter wire protocol,
so there is **no Python dependency at run time** — only the Jupyter *front end*
(Lab, Notebook, `nbclient`, VS Code, …) is Python, and it is not this kernel's
concern.

This is an interop on-ramp to the standard Jupyter ecosystem; it complements,
rather than replaces, the Tauri desktop notebook in [`../frontend`](../frontend).

## What it supports

| Jupyter request | Mathilda behaviour |
|---|---|
| `execute_request` | A cell may hold several statements (split like a Mathematica input cell). `Print` → stdout stream; `Head::tag` warnings → stderr; a `;`- or `Null`-valued statement shows nothing; results carry `text/latex` (KaTeX) + `text/plain`. The last result is the `execute_result` (`Out[n]`), earlier ones are `display_data`. `%`, `%%`, `Out[n]` work across cells. |
| `Plot[…]` / `Graphics[…]` | `application/vnd.plotly.v1+json` (renders in JupyterLab/nbviewer with the Plotly renderer). |
| `complete_request` | Tab completion over defined symbol names (prefix match). |
| `inspect_request` | `Shift-Tab` / `?name` docstring. |
| `is_complete_request` | Console continuation (balanced brackets / strings / comments). |

Follow-ups: `image/png` for `Image[…]` (currently `application/json` of raw
RGBA), a self-contained HTML+plotly.js fallback for front ends without the
Plotly renderer, and true mid-computation interrupt (needs an abort flag in the
evaluator loop).

## Build

The kernel needs the xeus toolchain (xeus ≥ 5, xeus-zmq ≥ 3, `nlohmann_json`).
Both the xeus 5.x and 6.x `xinterpreter` APIs are supported — they differ in
`shutdown_request_impl`/`interrupt_request_impl` and in `create_info_reply`'s
argument list, which `src/mathilda_interpreter.hpp` selects between with the
`MATHILDA_XEUS_6` macro. That macro is the one place a future API break belongs.
xeus 4 is not supported (its `execute_request_impl` took an `xrequest_context`);
`cmake` says so at configure time rather than letting the compiler explain it.

The simplest source is conda-forge:

```bash
micromamba create -n mathilda-xeus -c conda-forge \
    xeus xeus-zmq cppzmq nlohmann_json xtl cmake jupyter_client
micromamba activate mathilda-xeus
```

Then, from the repository root:

```bash
cmake -S kernel -B kernel/build -DCMAKE_BUILD_TYPE=Release
cmake --build kernel/build -j
cmake --install kernel/build --prefix "$CONDA_PREFIX"   # installs the kernelspec
```

`libmathilda.a` is built automatically by the Mathilda makefile (with its own
GCC toolchain — it meets the C++ kernel only at the portable C ABI). For a
leaner, headless kernel, drop optional dependencies:

```bash
cmake -S kernel -B kernel/build \
    -DMATHILDA_MAKE_FLAGS="USE_GRAPHICS=0;USE_FFTW=0;USE_ECM=0"
```

Plotly output still works with `USE_GRAPHICS=0` (the `Graphics → Plotly JSON`
serializer is compiled regardless; only the on-screen/GL raster paths drop).

libmathilda.a's transitive link libraries (GMP, MPFR, FLINT, PCRE2, LAPACKE and
its BLAS provider, SuiteSparse, ARPACK, ...) are taken from the makefile at
configure time — `make print-libs` with the same `MATHILDA_MAKE_FLAGS` — so they
always match what the makefile actually detected and linked (issue #131). The
same line is recorded in an installed kernel's pkg-config file
(`pkg-config --static --libs mathilda`, issue #88). To pin an exact set instead,
pass `-DMATHILDA_EXTRA_LIBS="gmp;mpfr;..."`. A build directory configured
before this change caches the old guessed list: reconfigure with
`-DMATHILDA_EXTRA_LIBS=` (empty) or start from a fresh build directory.

The kernel build shares the source tree's objects with any other `make` you run
there. The makefile writes every object and the archive atomically (temporary
file, then rename), so running the two at once can no longer corrupt
`libmathilda.a`. The archive may still be out of date, though: the next build
updates it. After building, `make check-lib-archive` checks the archive. A
build from an older makefile could leave an empty member, which made the link
fail with `ld: archive member 'X.o' not a mach-o file`. If the check reports
one, wait until no other build is running, then run
`find src -name '*.o' -size 0 -delete; rm -f libmathilda.a && make libmathilda.a`.

## Use

```bash
jupyter kernelspec list            # shows "mathilda"
jupyter console --kernel xmathilda # or open a notebook and pick the Mathilda kernel
```

```
In[1]:= Integrate[x^2, x]          (* typeset result *)
In[2]:= Table[Prime[k], {k, 5}]
In[3]:= Plot[Sin[x], {x, 0, 2 Pi}] (* Plotly figure *)
```
