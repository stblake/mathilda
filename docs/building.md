# Building Mathilda

This document covers the Mathilda **kernel** — the `Mathilda` executable and the
embeddable `libmathilda` — on macOS, Linux and Windows: dependencies, build
flags, installation, and embedding. The optional **desktop app** (a Tauri front
end that runs the kernel as a sidecar) is covered in
[Desktop app](#desktop-app-tauri), and common problems in
[Troubleshooting](#troubleshooting).

---

## Kernel

### Dependencies

| Library | Package (Debian / Homebrew) | Status |
|---------|-----------------------------|--------|
| GCC | `build-essential` / `gcc` | **required** — the build rejects Apple/LLVM clang, which hides the glibc-portability warnings the Linux CI gates on |
| GMP | `libgmp-dev` / `gmp` | **required** — arbitrary-precision integers |
| MPFR | `libmpfr-dev` / `mpfr` | on by default — arbitrary-precision reals (`USE_MPFR=0` to omit) |
| GNU Readline | `libreadline-dev` / `readline` | auto-detected — REPL line editing, persistent history, Tab completion, multi-line input, Ctrl-C line clearing (see [`spec/repl.md`](spec/repl.md)) |
| FLINT ≥ 3.0 | `libflint-dev` / `flint` | optional — fast, rigorous polynomial arithmetic over ℚ and number fields, rigorous `acb` numerics |
| GMP-ECM | `libecm-dev` / `gmp-ecm` | optional — Elliptic Curve Method factorization |
| LAPACK / BLAS | `liblapacke-dev libopenblas-dev` / *(Accelerate, built in)* | optional — machine-precision linear algebra |
| SuiteSparse (UMFPACK, CHOLMOD) | `libsuitesparse-dev` / `suite-sparse` | optional — sparse direct LU / Cholesky for `SparseArray` (`LinearSolve`, `Det`, `Inverse`, `LinearSolveFunction`); without it a dense LU within the 2^27-element densify cap, then Krylov (`USE_SUITESPARSE=0` to omit) |
| ARPACK (arpack-ng ≥ 3.8) | `libarpack2-dev` / `arpack` | optional — implicitly restarted Lanczos / Arnoldi for `Eigenvalues[s, k]`, `Eigensystem[s, k]`, `SingularValueList[s, k]` on large `SparseArray`s; native Krylov–Schur otherwise (`USE_ARPACK=0` to omit) |
| FFTW ≥ 3 | `libfftw3-dev` / `fftw` | optional — fast `Fourier`/`FourierDCT`/`FourierDST` (naive O(n²) otherwise) |
| PCRE2 | `libpcre2-dev` / `pcre2` | optional — `RegularExpression` and the regex string functions |
| Raylib ≥ 4.0 | `libraylib-dev` / `raylib` | optional — interactive plot windows (text placeholder otherwise) |
| HDF5 | `libhdf5-dev` / `hdf5` | optional — `Import`/`Export` of HDF5 (`.h5`); `Import::nolib` otherwise (`USE_HDF5=0` to omit) |
| netCDF | `libnetcdf-dev` / `netcdf` | optional — `Import`/`Export` of netCDF (`.nc`); `Import::nolib` otherwise (`USE_NETCDF=0`) |
| ecCodes | `libeccodes-dev` / `eccodes` | optional — `Import`/`Export` of GRIB editions 1 and 2; `Import::nolib` otherwise (`USE_ECCODES=0`; `ECCODES_PREFIX=<dir>` for a source install) |
| snappy, zstd, zlib | `libsnappy-dev libzstd-dev zlib1g-dev` / `snappy zstd` *(zlib is in macOS)* | optional — the Snappy / ZSTD / GZIP codecs of Parquet; uncompressed Parquet and Matrix Market need no library (`USE_SNAPPY=0`, `USE_ZSTD=0`, `USE_ZLIB=0`) |
| curl (the program) | `curl` / *(in macOS)* | optional, at run time — `Import` of URLs; `Import::nocurl` otherwise. Windows 10 and later include it |
| miniz | vendored in `src/external/miniz` | nothing to install — opens the `.xlsx` archive for `Import` |
| CMake | `cmake` / `cmake` | only for the test suite |

Every optional backend is auto-detected and **degrades gracefully** when absent.
POSIX threads (used to parallelise packed-array kernels) need no extra package.

**macOS (Homebrew):**

```bash
brew install gcc gmp mpfr readline cmake
brew install flint gmp-ecm fftw pcre2 raylib      # optional
brew install suite-sparse arpack                   # optional: sparse linear algebra
brew install hdf5 netcdf eccodes snappy zstd       # optional: scientific file formats
```

**macOS (MacPorts):**

```bash
sudo port install gcc14 gmp mpfr readline cmake pkgconfig
sudo port install flint ecm fftw-3 pcre2 raylib    # optional
sudo port install SuiteSparse arpack               # optional: sparse linear algebra
sudo port install hdf5 netcdf eccodes snappy zstd  # optional: scientific file formats
```

The makefile finds the MacPorts prefix from the `port` command on `PATH`
(normally `/opt/local`), picks up the MacPorts compiler `gcc-mp-NN`, and adds the
prefix's `include`, `lib` and `lib/pkgconfig` directories to every probe. On a
Mac that has **both** Homebrew and MacPorts, the one that provides GMP owns the
build, so two GMPs never end up in one link. If Homebrew has `gmp`, MacPorts is
ignored. Otherwise MacPorts is added, and whatever else Homebrew has (fftw,
pcre2, …) is still used. To force MacPorts alone, use `make HOMEBREW=` (and
`-DHOMEBREW=` for the CMake test build). On an Intel Mac, Homebrew's
`/usr/local` is also `SYSTEM_PREFIX`, so pass `HOMEBREW= SYSTEM_PREFIX=` to
exclude it completely.

LAPACK/BLAS need not be installed on macOS — the build auto-detects Apple's
**Accelerate** framework.

**Debian / Ubuntu:**

```bash
sudo apt install build-essential libgmp-dev libmpfr-dev libreadline-dev cmake
sudo apt install libflint-dev libecm-dev liblapacke-dev libopenblas-dev \
                 libfftw3-dev libpcre2-dev libraylib-dev \
                 libsuitesparse-dev libarpack2-dev \
                 libhdf5-dev libnetcdf-dev libeccodes-dev \
                 libsnappy-dev libzstd-dev zlib1g-dev     # optional
```

**Fedora / RHEL:** `gmp-devel`, `mpfr-devel`, `readline-devel`, `flint-devel`
(≥ 3.0), `gmp-ecm-devel`, `lapack-devel` + `lapacke-devel` (BLAS via FlexiBLAS,
detected automatically), `fftw-devel`, `pcre2-devel`, `suitesparse-devel`,
`arpack-devel`, `hdf5-devel`, `netcdf-devel`, `eccodes-devel`, `snappy-devel`,
`libzstd-devel`, `zlib-devel`, plus `cmake`.

> **FLINT versions.** Mathilda requires **FLINT ≥ 3.0** (the release that merged
> ANTIC for number-field arithmetic). Distributions that only package FLINT 2.x —
> e.g. Ubuntu 22.04 or Debian Bullseye — are detected as too old and the build
> falls back to `USE_FLINT=0`. See [Troubleshooting](#troubleshooting) for
> `tools/install-flint.sh` and the conda-forge route.

**Windows (MSYS2):** Mathilda builds as a native Windows executable
(`Mathilda.exe`) with the MSYS2 GCC toolchain — no WSL or Cygwin needed.

1. Install [MSYS2](https://www.msys2.org/) (default location `C:\msys64`).
2. Open the **MSYS2 UCRT64** shell and install the toolchain and libraries:

   ```bash
   pacman -Syu                        # update MSYS2 first (may ask you to reopen the shell)
   pacman -S --needed git make \
     mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gmp \
     mingw-w64-ucrt-x86_64-mpfr mingw-w64-ucrt-x86_64-pkgconf
   pacman -S --needed mingw-w64-ucrt-x86_64-cmake      # optional: test suite
   ```

   This is the configuration the Windows CI job builds and smoke-tests on every
   push. The older **MINGW64** environment works too (use the
   `mingw-w64-x86_64-` package prefix). CLANG64/CLANGARM64 are unsupported.

MPFR is on by default and, unlike the auto-detected backends, does not degrade
gracefully: install it, or build with `USE_MPFR=0`. Some features are reduced
on Windows:

* **GNU Readline** isn't available under MinGW and is compiled out
  automatically; the REPL works without line editing, history or multi-line
  continuation.
* **Threads** are off (`USE_THREADS=0`), so packed-array kernels run on one core.
* **`TimeConstrained`** is cooperative only: the evaluator loop (and the
  deadline polls in heavy kernels) enforce the budget, but a single long-running
  C builtin that never returns to the loop cannot be interrupted. Timing,
  `Pause` and memory reporting all work (via `src/mtime.c` and `src/meminfo.c`).
* **`RunProcess`** is not available: it gives `RunProcess::nosup` and `$Failed`.
  `Run` works, through the host shell.
* **Optional backends** (FLINT, LAPACK, ECM, FFTW, PCRE2, Raylib) are switched
  off in the recommended build below, because CI doesn't test them on Windows.

### Building

The `makefile` auto-discovers `src/**/*.c` and links `./Mathilda`
(`-std=c99 -O3`):

```bash
make -j$(nproc)
./Mathilda                       # interactive REPL
./Mathilda -file script.m        # run a script, printing only what it Prints
./Mathilda --help                # all options
```

Disable optional backends for a leaner binary, e.g.
`make -j$(nproc) USE_LAPACK=0 USE_GRAPHICS=0`. On Windows, from the UCRT64 shell,
use the flags the CI job uses:

```bash
make -j4 USE_ECM=0 USE_READLINE=0 USE_GRAPHICS=0 \
         USE_LAPACK=0 USE_FLINT=0 USE_REGEX=0 USE_FFTW=0
./Mathilda.exe
```

### Build flags reference

| Flag | Default | Effect |
|------|---------|--------|
| `USE_MPFR` | `1` | Arbitrary-precision reals: `N[expr, prec]`, `Precision`/`Accuracy`, precision literals. `USE_MPFR=0` disables them (with a runtime warning). |
| `USE_FLINT` | `1` | FLINT (≥ 3.0) kernels: multivariate polynomial GCD/factoring over ℚ, univariate GCD/factoring over number fields ℚ(α) (via the `gr` layer + ANTIC), the finite-field workhorse behind parametric ℚ(t)(α) work, and rigorous `acb` numerics. Auto-detected via `pkg-config` with a ≥ 3.0 floor; falls back to the classical (slower but still rigorous) path. |
| `USE_LAPACK` | `1` | Machine-precision linear algebra. Auto-detected: Apple **Accelerate** on macOS, `lapacke`/`lapack` + a CBLAS on Linux. Falls back to the pure-C path. |
| `USE_ECM` | `1` | Elliptic Curve Method factorization via the system GMP-ECM library. Auto-detected via a compile-link probe; auto-disabled when not found. |
| `USE_FFTW` | `1` | FFTW-backed `Fourier`/`FourierDCT`/`FourierDST`. Auto-detected via `pkg-config fftw3`; falls back to a naive O(n²) transform. |
| `USE_REGEX` | `1` | PCRE2-backed `RegularExpression`, `StringMatchQ`, `StringCases`, `StringReplace`, `StringSplit`. Auto-detected via `pkg-config libpcre2-8`; those heads warn and stay unevaluated without it. |
| `USE_THREADS` | `1` | POSIX-thread parallelism for element-wise packed-array kernels on large arrays. Off on Windows. |
| `USE_GRAPHICS` | `1` | Interactive 2D/3D plot windows via Raylib, auto-detected via `pkg-config raylib`. Without it, `Plot`/`Show`/… print a text placeholder. |
| `USE_HDF5` | `1` | HDF5 `Import`/`Export` via libhdf5, auto-detected via `pkg-config hdf5` (or `hdf5-serial`), else a compile-link probe. Without it `.h5` files give `Import::nolib` / `Export::nolib` and `$Failed`. |
| `USE_NETCDF` | `1` | netCDF `Import`/`Export` via libnetcdf, auto-detected via `pkg-config netcdf`, else a probe; `::nolib` without it. |
| `USE_ECCODES` | `1` | GRIB `Import`/`Export` via ecCodes, auto-detected via `pkg-config eccodes`, else a probe. `ECCODES_PREFIX=<dir>` points at a source install (its `lib/pkgconfig` is searched and its `lib/` is put on the rpath). Unset, and with no ecCodes known to `pkg-config`, a source install in `~/.local/eccodes`, `~/.local` or `/opt/eccodes` is used; the test build (`tests/CMakeLists.txt`) looks in the same places. `::nolib` without one. A source install must be built with the prefix it lives at: ecCodes compiles in the paths of its definitions and samples, and a copied install cannot decode anything. |
| `USE_SNAPPY` / `USE_ZSTD` / `USE_ZLIB` | `1` | The Snappy / ZSTD / GZIP codecs of the native Parquet reader/writer (a probe for snappy and zlib, `pkg-config libzstd`). Without one, Parquet files using that codec give `Import::pqcodec`; uncompressed Parquet always works. |
| `USE_READLINE` | `1` | GNU Readline for the REPL. Auto-detected; off on Windows. On macOS the makefile prefers Homebrew's (or MacPorts') GNU Readline over Apple's libedit shim, which cannot edit multi-line input; on the shim, Ctrl-C at the prompt does not clear the line and prompts are uncoloured. |
| `HOMEBREW=<prefix>` | auto (`brew --prefix`) | Homebrew prefix whose `include`, `lib`, and `lib/pkgconfig` directories are added to the search paths for the optional dependencies above. Auto-detected with `brew --prefix`, so the Apple-Silicon `/opt/homebrew`, the Intel `/usr/local`, a Linuxbrew prefix, and any custom install all work without editing the makefile. Pass it explicitly to force a prefix, or **opt out of all Homebrew discovery** with `HOMEBREW=` (empty) or `HOMEBREW=/nonexisting`. Honoured identically by the makefile and the CMake test build. |
| `MACPORTS=<prefix>` | auto (`port` on `PATH`, else `/opt/local`; macOS only, and only when Homebrew does not provide GMP) | MacPorts prefix whose `include`, `lib`, and `lib/pkgconfig` directories are added to the search paths, the same way as `HOMEBREW`. MacPorts' GNU Readline is preferred over Apple's libedit shim. Pass it explicitly to force a prefix (or to add MacPorts behind Homebrew), or opt out with `MACPORTS=` (empty). Honoured identically by the makefile and the CMake test build (`-DMACPORTS=...`). |
| `SYSTEM_PREFIX=<prefix>` | `/usr/local` (empty on Windows) | Conventional site prefix whose `include` and `lib` directories (when they exist) are added to the compile/link lines and to the GMP-ECM and LAPACK probes. Empty by default on native Windows, where MSYS2's `/usr` is the Cygwin runtime tree. Opt out with `SYSTEM_PREFIX=` (empty). `/usr/include` itself is never added. |
| `EXTRA_LIBS="…"` | empty | Extra link libraries, e.g. a BLAS the probe does not know. |

`HOMEBREW`, `MACPORTS` and `SYSTEM_PREFIX` are read from the command line or the environment (`make HOMEBREW=/opt/homebrew`,
`export HOMEBREW=`); the CMake test build also accepts `-DHOMEBREW=...`. A packager building
against a private prefix can pass `HOMEBREW= MACPORTS= SYSTEM_PREFIX=` so that the makefile searches only
the paths it is given (`CFLAGS`, `pkg-config`). `make print-flags` prints the fully expanded
compile and link flags.

### Installing

**The `Mathilda` executable is not self-contained.** Its kernel is written partly
in C and partly in its own language: a tree of `.m` bootstrap modules under
`src/internal/` is loaded *at runtime* — some at startup, some lazily on first
use. Copy the binary alone and it will start, but `Simplify`/`FullSimplify`, the
CRC integral table behind `Integrate`, the Bessel and distribution rules, and the
`ParallelMixedTower` integration method will all be missing (you'll see a
`LoadModule::nofile` diagnostic on stderr). An install must therefore provide the
runtime module tree (the whole `src/internal/` directory) and the shared
libraries the binary was linked against. The [prebuilt binaries](#prebuilt-binaries)
are packaged this way and need no build at all.

#### `make install` (recommended)

```bash
make                                   # build (PREFIX optional here — see note)
sudo make install PREFIX=/usr/local    # install binary + module tree under PREFIX
```

| What | Where |
|------|-------|
| the `Mathilda` executable | `$(PREFIX)/bin/Mathilda` |
| the runtime `.m` module tree | `$(PREFIX)/share/mathilda/internal/` |
| the embedding C API header | `$(PREFIX)/include/mathilda_ffi.h` |
| the static kernel library | `$(PREFIX)/lib/libmathilda.a` |
| the shared kernel library | `$(PREFIX)/lib/libmathilda.so.0` + `libmathilda.so` (macOS: `libmathilda.0.dylib` + `libmathilda.dylib`; Windows: `bin/libmathilda.dll` + `lib/libmathilda.dll.a`) |
| the pkg-config file | `$(PREFIX)/lib/pkgconfig/mathilda.pc` |

The binary locates its modules **relative to its own path**
(`<bindir>/../share/mathilda/internal/`), so the install is **relocatable** and
needs no environment variable. `PREFIX` on the **build** line only bakes in a
compile-time absolute fallback (`-DMATHILDA_PREFIX`) for environments where the
executable can't determine its own location; `PREFIX` on the **install** line is
what chooses the destination. The standard GNU variables are honoured for
packaging:

```bash
make install DESTDIR=/tmp/stage PREFIX=/usr    # staged install (Debian, SageMath, …)
make install prefix=/opt/mathilda              # or override bindir=/… datadir=/… directly
make uninstall PREFIX=/usr/local               # remove everything `make install` put there
```

Because resolution is exe-relative, `DESTDIR` staging bakes in no absolute path.

#### How the binary finds its modules

`src/loadmodule.c` searches these locations in order (first hit wins):

1. **`$MATHILDA_HOME`** — point a binary at any module tree:
   `MATHILDA_HOME=/opt/app/share/mathilda/internal ./Mathilda`.
2. **`<exe>/src/internal/`** — running straight from a build tree (the repo root).
3. **`<exe>/../share/mathilda/internal/`** — the layout `make install` creates.
   The same path is also tried relative to the *shared library* holding the
   kernel, so an installed `libmathilda` loaded into any host finds its modules.
4. **compile-time `-DMATHILDA_PREFIX`** — `<prefix>/share/mathilda/internal/`,
   baked in when you build with `make PREFIX=…`.

#### Manual install

```bash
mkdir -p /opt/app/bin /opt/app/share/mathilda
cp Mathilda /opt/app/bin/
cp -R src/internal /opt/app/share/mathilda/internal
/opt/app/bin/Mathilda          # finds ../share/mathilda/internal automatically
```

Or skip the layout entirely and set `MATHILDA_HOME` to wherever you placed
`src/internal`.

#### Shared libraries

The binary is dynamically linked against every backend detected at build time, so
the **target machine needs those same libraries** (`ldd ./Mathilda` on Linux,
`otool -L ./Mathilda` on macOS):

* **Always:** GMP, MPFR, GNU Readline, plus the C runtime.
* **When detected at build:** FLINT, GMP-ECM, PCRE2, FFTW, Raylib, LAPACK/BLAS,
  HDF5, netCDF, ecCodes, snappy, zstd, zlib.
  Turn optional backends off for fewer dependencies
  (e.g. `make USE_GRAPHICS=0 USE_FFTW=0 USE_ECM=0`).
* **Linux / macOS:** install the *runtime* packages on the target — the
  `-dev`/`-devel` headers are only needed to build. Accelerate ships with macOS.
* **Windows:** put the DLLs `Mathilda.exe` depends on (GMP, MPFR, the GCC
  runtime, …) beside the executable or on `PATH` (`C:\msys64\ucrt64\bin`, or
  `C:\msys64\mingw64\bin` for a MinGW64 build); `ldd ./Mathilda.exe` in the
  MSYS2 shell lists them. The desktop app bundles the sidecar and its DLLs.

### Prebuilt binaries

`.github/workflows/release.yml` builds self-contained packages every Monday
(03:00 UTC, or on a manual dispatch) and publishes them as the release
`v<version>`, titled `Mathilda <YYYYWW> (v<version>)` (the ISO year and ISO week number,
e.g. `202650` for the week of 2026-12-07) and marked latest. A
release goes out only when every job passes: the unit tier of the test suite
(`ctest -LE nightly`, as in `tests.yml`), the book, and every platform's build,
package and smoke tests. A week in which the version has not changed publishes
nothing. Asset names carry no version, so
`https://github.com/stblake/mathilda/releases/latest/download/<asset>` always
names the newest release. The packaging scripts are in `tools/package/`:
`linux-deps.sh` installs the Linux libraries, `package.sh` stages and bundles,
`smoke.sh` tests an unpacked bundle, `linux-hwcaps-check.sh` tests the two
Linux FLINT builds, `windows-flint.sh` builds the Windows FLINT,
`check-isa.sh` and `sde-check.sh` hold the x86-64 bundles to the CPU baseline
(below), `macos-pkg.sh`, `appimage.sh` and `windows.iss` build the
installers, and `notebook.sh` builds the notebook app.

| Platform | Built on | Archive | Installer |
|---|---|---|---|
| Linux x86_64 | Ubuntu 22.04 (runs on glibc 2.35+) | `mathilda-linux-x86_64.tar.gz` | `mathilda-linux-x86_64.AppImage` |
| macOS arm64 | macOS 15 (runs on 15+) | `mathilda-macos-arm64.tar.gz` | `mathilda-macos-arm64.pkg` |
| Windows x86_64 | MSYS2 UCRT64 | `mathilda-windows-x86_64.zip` | `mathilda-windows-x86_64-setup.exe` |

Intel macOS was dropped from the release on 2026-12-15: Homebrew no longer
ships x86_64 macOS bottles, so the `macos-15-intel` leg built 17 formulae (gcc
among them) from source and timed out on every run. Intel Macs build from
source.

Every archive unpacks to one `mathilda/` directory with the same layout `make
install` creates, so the module lookup (see [How the binary finds its modules](#how-the-binary-finds-its-modules)) finds `share/` with no environment
variable:

```
mathilda/
  bin/Mathilda            (Windows: bin\Mathilda.exe and its DLLs)
  lib/                    bundled shared libraries (Linux, macOS)
  share/mathilda/internal/
  README.txt  LICENSE  TheMathildaBook.pdf
```

The directory is relocatable, but keep `bin/`, `lib/` and `share/` together: a
binary copied out on its own finds neither its modules nor its libraries. Each
package also carries **The Mathilda Book**, built from `book/` by the same
workflow (a failed book build fails the release); it is attached to the release
on its own as `TheMathildaBook.pdf` too.

What the packages bundle. Each platform's list is enforced: the release job
names the libraries its build must carry (`SMOKE_EXPECT`), `smoke.sh` reads
them back from `Mathilda -v`, and one missing fails the release, so a library
the makefile's probe could not find never ships as a silently weaker binary.

| Library | Linux | macOS (both) | Windows |
|---|---|---|---|
| GMP, MPFR | apt | Homebrew | MSYS2 |
| FLINT | 3.6.0, from source, generic x86-64 **plus** an x86-64-v3 copy (below) | 3.6 (Homebrew) | 3.6.0, from source, generic x86-64 (below) |
| GMP-ECM | apt | Homebrew | MSYS2 |
| LAPACK | LAPACKE + OpenBLAS (apt) | Accelerate | LAPACKE + reference LAPACK/OpenBLAS (MSYS2) |
| SuiteSparse (UMFPACK, CHOLMOD) | apt | Homebrew | MSYS2 |
| ARPACK | arpack-ng 3.9.1, from source (22.04 has 3.8, whose C binding is too old) | Homebrew | MSYS2 |
| FFTW, PCRE2 | apt | Homebrew | MSYS2 |
| Readline | apt | Homebrew | off: the makefile disables it on native Windows |
| raylib (graphics) | off | off | off |

`tools/package/linux-deps.sh` is the Linux recipe, shared by the package job and
the book job.

* **Linux:** the libraries above and their own dependencies in `lib/` (the
  binary's RUNPATH is `$ORIGIN/../lib`); glibc, the GCC runtime and X11/GL come
  from the system. FLINT is there twice, at the same version. `lib/libflint.so.N`
  is generic x86-64 and runs on any x86-64 CPU;
  `lib/glibc-hwcaps/x86-64-v3/libflint.so.N` is built for x86-64-v3 (AVX2,
  BMI2, FMA), which is what enables FLINT's `fft_small` multiplication (it
  exists only when AVX2 is enabled at compile time). glibc 2.33+ loads the v3
  copy in place of the generic one on a CPU that supports it, so a 2013-or-later
  CPU gets the fast path and an older one still runs. The release checks both:
  the v3 copy must define every FLINT symbol the bundle imports, each must load where
  it should (`tools/package/linux-hwcaps-check.sh`; for the generic case the
  kernel runs under glibc's loader with `--glibc-hwcaps-mask x86-64-v2`), and
  both must give the same answers.
  FLINT is built with `--host` naming the target: FLINT's configure otherwise
  tunes for the build machine's exact CPU model.
* **macOS:** the Homebrew libraries, plus the GCC runtime and what Homebrew's
  ARPACK depends on (OpenMPI), with load paths rewritten to
  `@executable_path/../lib` and every file ad-hoc signed. Homebrew's FLINT is
  its generic build on Intel; on Apple silicon `fft_small` uses NEON, which every
  arm64 Mac has. The binaries are **not signed with a Developer ID or
  notarized**, so Gatekeeper may refuse them the first time: right-click the
  `.pkg` and choose Open, or clear the quarantine flag with
  `xattr -dr com.apple.quarantine mathilda` (on the unpacked folder). The `.pkg`
  installs to `/usr/local/mathilda/` and links `/usr/local/bin/Mathilda`.
* **Windows:** the libraries above, plus the GCC runtime, as DLLs beside
  `Mathilda.exe`. The installer is per-user by default, installs to `Mathilda`
  under Program Files, adds Start-menu entries for Mathilda and the book, and
  can add `bin\` to the user `PATH`. FLINT is the one library not taken from
  MSYS2: its package is built with `-DENABLE_AVX2=ON`, which compiles all of
  FLINT (not only `fft_small`) for AVX2 + FMA, and FLINT never checks the CPU
  at run time, so that DLL crashed every pre-2013 CPU with an illegal
  instruction (`0xc000001d`) on the first polynomial operation
  ([#148](https://github.com/stblake/mathilda/issues/148): `Integrate[x^2, x]`
  on a Core i7 L 620). `tools/package/windows-flint.sh` builds the same
  version the way MSYS2 does (CMake, shared, into the UCRT64 prefix) with
  AVX2 and `-march` off. Windows has no counterpart of glibc-hwcaps, so the
  Windows bundle does without `fft_small`. Link-time optimisation is off too,
  as in MSYS2's recipe: FLINT's CMake turns IPO on whenever GCC supports it,
  and a GCC-LTO `libflint` gets an import library that lists every function as
  DATA, without call thunks. `Mathilda.exe` then reaches FLINT through 24,063
  *32-bit runtime pseudo-relocations* (MinGW auto-import), and dies before
  `main` with `32 bit pseudo relocation ... out of range` whenever ASLR loads
  the DLL more than 2 GB away, which on Windows 10/11 is every run.
  `tools/package/check-pseudo-relocs.py` reads each PE image's
  pseudo-relocation table and fails on any entry narrower than 64 bits. It runs
  in `windows-flint.sh` on the DLL, and in the release job on `Mathilda.exe`
  and on the whole bundle. `build.yml`'s `build-windows-flint` job builds
  against the same FLINT on every push (cached by the script's hash), runs the
  check on `Mathilda.exe`, and then runs the binary on inputs that call FLINT.

**CPU baseline: x86-64-v2.** Every x86-64 package runs on any CPU with SSE4.2
and POPCNT (Intel Nehalem, 2008, and later; AMD Bulldozer, 2011, and later).
Each GitHub runner has AVX2, so a library built for it would pass every other
test and still crash on an older CPU; two checks hold the line:

* `tools/package/check-isa.sh <bundle>` (Linux and Windows release jobs)
  disassembles the kernel and every bundled library and fails on any function
  that uses AVX/AVX2/AVX-512, FMA, F16C, BMI1/2, LZCNT, MOVBE or ADX. The
  exceptions are Mathilda's own `*_avx2` kernels (`__attribute__((target("avx2")))`
  clones chosen by `__builtin_cpu_supports`, in `src/ndinteger.c` and
  `src/poly/gb_*.c`) and the libraries that pick their kernels from CPUID at
  run time (OpenBLAS `DYNAMIC_ARCH`, fat GMP, FFTW, libgfortran, primesieve).
  The Linux `glibc-hwcaps/x86-64-v3/` copy is skipped by design.
* `tools/package/sde-check.sh <bundle> <sde>` (the `windows-old-cpu` job) runs
  a probe script touching FLINT, MPFR, LAPACK, FFTW, ECM and the AVX2-cloned
  kernels under [Intel SDE](https://www.intel.com/content/www/us/en/developer/articles/tool/software-development-emulator.html)
  emulating a Nehalem (`sde -nhm`), and requires the output to match the
  native run's. It catches what a static scan cannot: a runtime-dispatching
  library that dispatches wrongly.

Mathilda's own code is portable in every build: the makefile never passes
`-march`, and each AVX2 kernel is a runtime-selected clone with a baseline
twin. What a local build runs on is decided by the libraries it links.
* **AppImage:** the Linux bundle as `usr/bin`, `usr/lib`, `usr/share/mathilda`,
  with the book in `usr/share/doc/mathilda/`. Without FUSE, run it with
  `--appimage-extract-and-run`.

**The book matches the binary.** The book job builds its kernel on the same
runner image as the Linux package, from the same sources and the same
`linux-deps.sh`, with graphics on (its PNG figures need Raylib). The Linux job
fails unless the shipped binary's `Mathilda -v` equals the book's with Raylib
removed, so every example in the book was computed by the kernel in the
download, compiler and library versions included.

#### Mathilda Notebook

The release also carries the desktop notebook app (`frontend/`, Tauri 2),
built by `tools/package/notebook.sh` around each platform's kernel bundle. The
kernel is not rebuilt: the app's sidecar is the released binary with the same
bundled libraries and module tree, only its library path pointed into the app.

| Platform | Asset | Kernel inside |
|---|---|---|
| Linux x86_64 | `mathilda-notebook-linux-x86_64.AppImage`, `.deb` | `usr/bin/mathilda`, libraries in `usr/lib/Mathilda/kernel-lib` |
| macOS arm64, x86_64 | `mathilda-notebook-macos-<arch>.dmg` | `Mathilda.app/Contents/MacOS/mathilda`, libraries in `Contents/Resources/kernel-lib` |
| Windows x86_64 | `mathilda-notebook-windows-x86_64-setup.exe` | `mathilda.exe`, DLLs in `kernel-lib\`, which the app puts on the kernel's `PATH` |

The app sets `MATHILDA_HOME` to its `internal` resource (the kernel bundle's
`share/mathilda/internal`). The release opens each bundle and runs its kernel
that way, with the same library list and the notebook's pipe-protocol ping. The
macOS app is ad-hoc signed only, like the `.pkg`: right-click it and choose
Open the first time.

The embedding API (`mathilda_ffi.h`, `libmathilda`) is not included; build it
from source with `make install`.

### Embedding library (libmathilda)

The kernel can run **in-process** in another program (a Python/Cython extension,
a Jupyter kernel, a mobile app). The same objects, minus `repl.o`, build a
library behind the small C API in `src/ffi/mathilda_ffi.h`:
`mathilda_ffi_init`, `mathilda_ffi_eval` / `_eval_latex` / `_eval_json` /
`_eval_cell`, `mathilda_ffi_free`, and a few editor helpers.

```bash
make lib                     # libmathilda.a + the shared library, in the tree
make install prefix=/opt/m   # also installs include/mathilda_ffi.h, lib/libmathilda.*,
                             #   lib/pkgconfig/mathilda.pc
make check-install           # install to a scratch prefix and link C hosts against it
```

| Platform | Shared library | Notes |
|----------|----------------|-------|
| Linux    | `libmathilda.so.0` (soname) + `libmathilda.so` | linked `-Wl,--no-undefined` |
| macOS    | `libmathilda.0.dylib` + `libmathilda.dylib` | `@rpath` id in the tree; `make install` rewrites it to the absolute path and re-signs |
| Windows  | `libmathilda.dll` + import lib `libmathilda.dll.a` | DLL goes to `bin/` |

The trailing `0` is `SHLIB_ABI` in the makefile. It tracks the C ABI of
`mathilda_ffi.h`, not `$VersionNumber`, so bump it only for an incompatible change
to that header. Every object is compiled `-fPIC -fvisibility=hidden` (except on
Windows). That lets the static archive link into a Python extension module, and
it limits the shared library's exports to the `MATHILDA_FFI_API` functions. On
Windows the `__declspec(dllexport)` in the header does the same job.

A static consumer gets its link line from `pkg-config --static --libs mathilda`
(the dependencies detected at build time). It also has to call
`mathilda_ffi_set_home()` with `pkg-config --variable=internaldir mathilda`. The
shared library finds its module tree relative to its own location.

---

## Desktop app (Tauri)

The desktop app wraps the kernel as a sidecar process (it talks to it over the
NDJSON pipe protocol), so first install the kernel dependencies above, then the
Tauri toolchain below.

### Prerequisites (all platforms)

- **Rust toolchain** — install via [rustup.rs](https://rustup.rs/)
- **Node.js 18+** — for the Tauri frontend
- **Tauri CLI** — `cargo install tauri-cli`

---

### macOS

#### Dependencies

```bash
brew install gmp readline
# Optional: MPFR arbitrary-precision reals
brew install mpfr
# Optional: FLINT (>= 3.0) — fast, rigorous algebraic-extension arithmetic + acb numerics
brew install flint
# Optional: GMP-ECM — advanced integer factorization
brew install gmp-ecm
# Optional: hardware-accelerated linear algebra (already in Xcode CLT as Accelerate)
# Optional: 2D graphics rendering for Plot[]/Show[]
brew install raylib
```

#### Build

```bash
# 1. Build the Mathilda sidecar and install it into the Tauri bundle
cd frontend
./build-sidecar.sh

# 2. Package the Tauri app
cargo tauri build
```

The `.app` bundle is in `frontend/src-tauri/target/release/bundle/macos/`.

---

### Linux (Ubuntu 22.04+ / Debian Bookworm+)

#### Dependencies

```bash
sudo apt-get update
sudo apt-get install -y \
  build-essential \
  libgmp-dev libreadline-dev \
  libwebkit2gtk-4.1-dev \
  libgtk-3-dev \
  libayatana-appindicator3-dev \
  librsvg2-dev \
  pkg-config \
  curl wget file

# Optional: MPFR for arbitrary-precision numerics
sudo apt-get install -y libmpfr-dev

# Optional: FLINT (>= 3.0) for fast, rigorous algebraic-extension arithmetic
sudo apt-get install -y libflint-dev    # >= 3.0 only on Ubuntu 24.04+/Debian Bookworm+
# On Ubuntu 22.04 (apt ships FLINT 2.x, which the >= 3.0 gate rejects), install
# 3.x from source instead — see ./tools/install-flint.sh and the FLINT note in
# the Troubleshooting section below. Without it Mathilda still builds (USE_FLINT=0).

# Optional: GMP-ECM for advanced integer factorization
sudo apt-get install -y libecm-dev

# Optional: graphics rendering for Plot[]/Show[]
sudo apt-get install -y libraylib-dev   # or build raylib from source

# Rust
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
source ~/.cargo/env
cargo install tauri-cli
```

> Note: Ubuntu 20.04 ships `libwebkit2gtk-4.0`, which is incompatible with
> Tauri v2. Ubuntu 22.04 or newer is required.

#### Build

```bash
cd frontend
chmod +x build-sidecar.sh
./build-sidecar.sh
cargo tauri build
```

The `.deb` and `.AppImage` are in `frontend/src-tauri/target/release/bundle/`.

---

### Windows (MSYS2 + UCRT64)

Mathilda uses GNU make and GCC. The recommended Windows build environment is
**MSYS2** with the UCRT64 toolchain, which is what the CI and release jobs use.
The Tauri side uses the standard Windows Rust/MSVC toolchain.

#### Dependencies

1. Install [MSYS2](https://www.msys2.org/) (default path `C:\msys64`).

2. In the **MSYS2 UCRT64** shell, install the C toolchain, GMP and MPFR:
   ```bash
   pacman -S --noconfirm \
     make \
     mingw-w64-ucrt-x86_64-gcc \
     mingw-w64-ucrt-x86_64-gmp \
     mingw-w64-ucrt-x86_64-mpfr \
     mingw-w64-ucrt-x86_64-pkgconf
   ```
   MPFR is on by default (`USE_MPFR=1`) and, unlike the pkg-config-autodetected
   libraries, has no graceful-degrade — so it must be installed, or you must
   pass `USE_MPFR=0`, otherwise the link fails on `-lmpfr`. (On the older
   **MINGW64** environment, substitute the `mingw-w64-x86_64-` package prefix
   and `C:\msys64\mingw64` for `C:\msys64\ucrt64` below.)

   FLINT and the other optional libraries come from pacman too
   (`mingw-w64-ucrt-x86_64-flint`, ...; for the scientific file formats
   `mingw-w64-ucrt-x86_64-hdf5`, `-netcdf`, `-eccodes`, `-snappy`, `-zstd`,
   `-zlib`). Note that MSYS2's FLINT is built for
   AVX2, so a binary linked against it runs only on a CPU with AVX2 (Haswell,
   2013, or later); to build one for an older CPU, or to redistribute, build
   FLINT with `tools/package/windows-flint.sh` instead, as the release does.
   If you build FLINT yourself with CMake and GCC, pass
   `-DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF`: with LTO, `Mathilda.exe` links
   but aborts at startup with `32 bit pseudo relocation ... out of range`
   (check a binary with `python tools/package/check-pseudo-relocs.py Mathilda.exe`).

   **Supported environments: UCRT64 and MINGW64 (GCC).** The CLANG64 and CLANGARM64
   environments are deliberately unsupported: Mathilda is built with real GCC only,
   and the makefile stops with an error when `CC` is clang. The makefile never adds
   `/usr/include` or `/usr/local` on Windows, because under MSYS2 those paths hold the
   Cygwin (`msys2-runtime-devel`) headers, and a native build that read them would fail.

3. Install [Rust for Windows](https://rustup.rs/) using the
   `x86_64-pc-windows-msvc` host (the default Windows installer selects this).

4. Install [Node.js LTS](https://nodejs.org/) for Windows.

5. `cargo install tauri-cli`

6. Install [Visual Studio Build Tools](https://visualstudio.microsoft.com/visual-cpp-build-tools/)
   (the MSVC linker is required by the Rust/MSVC toolchain).

7. Add the MSYS2 UCRT64 binaries to your Windows `PATH`:
   ```
   C:\msys64\ucrt64\bin
   C:\msys64\usr\bin
   ```
   This lets `make`, `gcc`, and `pkg-config` work from PowerShell/CMD.

#### Build the C backend (PowerShell or CMD)

```powershell
# From the repo root — GNU make from MSYS2 must be on PATH
make USE_ECM=0 USE_READLINE=0 USE_GRAPHICS=0 USE_LAPACK=0 -j4
```

This produces `Mathilda.exe`. Readline is not available on Windows: the
`NO_READLINE` flag is set automatically when `BUILD_PLATFORM` is detected as
Windows, or explicitly by passing `USE_READLINE=0`. Pipe mode (used by the Tauri
frontend) does not require readline.

**Platform degradations on Windows.** Native MinGW has no POSIX signals, so
`TimeConstrained[expr, t]` runs *cooperative-only*: it enforces the budget
through the evaluator loop (and the deadline polls in heavy kernels), exactly
like the WSL-1 path, but cannot forcibly interrupt a single long-running C
builtin that never returns to the loop. POSIX threads are off (`USE_THREADS=0`),
so the parallel NDArray kernels run serially. These match the readline and
output-capture omissions — the kernel is otherwise fully functional. Timing
(`AbsoluteTiming`, `SessionTime`), `Pause`, and memory reporting (`MemoryInUse`,
`MaxMemoryUsed`) all work, via `QueryPerformanceCounter` / `Sleep` /
`GetProcessMemoryInfo` in `src/mtime.c` and `src/meminfo.c`.

#### Install the sidecar and package the app

```powershell
cd frontend
.\build-sidecar.bat
cargo tauri build
```

The `.msi` installer is in `frontend\src-tauri\target\release\bundle\msi\`.

---

### Dev Mode (all platforms)

```bash
cd frontend
./build-sidecar.sh       # macOS/Linux (use build-sidecar.bat on Windows)
npm install
cargo tauri dev
```

---

## Troubleshooting

**"sidecar not found" at Tauri startup**
Run `build-sidecar.sh` (or `build-sidecar.bat`) first and confirm that
`frontend/src-tauri/binaries/mathilda-<triple>` (or `.exe`) exists.

**GMP not found**
- macOS: `brew install gmp`
- Ubuntu/Debian: `sudo apt-get install libgmp-dev`
- Windows: install `mingw-w64-ucrt-x86_64-gmp` via pacman in the MSYS2 UCRT64 shell

**Readline link error on Windows**
Build with `make USE_READLINE=0`. GNU Readline is not available in MinGW.
The Tauri frontend communicates with Mathilda via the NDJSON pipe protocol
which does not use readline, so interactive readline is never needed in
sidecar mode.

**webkit2gtk not found on Linux**
The required version is `libwebkit2gtk-4.1`. Ubuntu 20.04 only ships `4.0`.
Upgrade to Ubuntu 22.04 (Jammy) or Debian Bookworm.

**MPFR link error**
If you pass `USE_MPFR=1` (the default), MPFR must be installed. The makefile
links `-lmpfr` automatically when `USE_MPFR=1`. Omit it by passing
`USE_MPFR=0` (disables arbitrary-precision numerics with a runtime warning).

**`undefined reference to symbol 'cblas_ddot'` / `DSO missing from command line`**
Mathilda calls CBLAS (`cblas_*`) directly, and which library exports it varies:
reference `libblas` (Debian/Ubuntu), `libopenblas`, a separate `libcblas`, or
FlexiBLAS (Fedora/RHEL, whose netlib `libblas.so` carries no CBLAS). The makefile
link-probes `-lflexiblas`, `-lopenblas`, `-lcblas`, `-lblas` in turn and uses the
first that links. If your BLAS lives somewhere else, name it explicitly:
`make EXTRA_LIBS="-lmyblas"`, or build without it: `make USE_LAPACK=0`.

**"GMP-ECM not detected" although it is installed**
Fixed for GNU Make ≥ 4.3 (issue #93; the probe source used to start with a
literal `\#include`). If it persists, check that `ecm.h` and `libecm` are on the
default compiler paths (`gcc -lecm -lgmp` on a one-line program that includes
`<stdio.h>` and `<ecm.h>`), or pass them via `CFLAGS`/`LDFLAGS`.

**FLINT not detected / builds without the accelerated paths**
Mathilda needs **FLINT ≥ 3.0** — the release that merged ANTIC, Arb, and Calcium
into FLINT and added the generic-ring `gr` layer. Everything Mathilda accelerates
through FLINT (multivariate GCD/factoring over ℚ, number-field arithmetic over
ℚ(α), `RootReduce` via `qqbar`, rigorous `acb` numerics) depends on subsystems
that **did not exist in FLINT 2.x**, so 2.x cannot be used as a partial backend.
If `pkg-config --exists 'flint >= 3.0'` fails, the makefile prints a warning and
continues with `USE_FLINT=0`, using the classical (slower but still rigorous)
code — **no feature is lost, only speed**. Install a recent FLINT:

- **macOS:** `brew install flint`
- **Ubuntu 24.04+ / Debian Bookworm+:** `sudo apt-get install libflint-dev`
- **Ubuntu 22.04 / Debian Bullseye and older** ship FLINT **2.x** through apt,
  which the `>= 3.0` gate correctly rejects. Two easy ways to get 3.x without
  waiting for a distro upgrade:

  1. **Build from source** (Ubuntu 22.04 already ships GMP 6.2.1 + MPFR 4.1.0,
     which meet FLINT 3's minimums, so this is quick and clean):

     ```bash
     ./tools/install-flint.sh            # into /usr/local (uses sudo)
     # or a user-local install with no sudo:
     PREFIX="$HOME/.local" ./tools/install-flint.sh
     ```

     The script downloads a FLINT 3.x release, `./configure && make && make
     install`s it, refreshes `ldconfig`, and verifies `pkg-config` can see it.
     Override the version with `FLINT_VERSION=3.1.3 ./tools/install-flint.sh`.
     If you installed to a non-system prefix, export the `PKG_CONFIG_PATH` the
     script prints before rebuilding Mathilda.

  2. **conda-forge** (no compilation, no sudo):

     ```bash
     conda install -c conda-forge libflint pkg-config
     ```

     With the conda env active, `pkg-config` finds the conda FLINT automatically.

Either way, rebuild Mathilda with `make` and the FLINT paths light up on their
own. Confirm the version pkg-config sees with `pkg-config --modversion flint`.

**make: command not found (Windows)**
Ensure `C:\msys64\usr\bin` is on your Windows `PATH` so the MSYS2 `make`
utility is found from PowerShell/CMD.
