#!/usr/bin/env python3
"""Guard against constructs that compile on macOS and break the Linux build.

`src/` is compiled with `-std=c99`. Under that flag glibc defines
`__STRICT_ANSI__` and hides everything outside ISO C99 -- `M_PI`, `jn`, `yn`,
`strdup`, `fileno`, `clock_gettime`, ... Darwin's headers expose those symbols
regardless of the standard, so an unguarded use compiles cleanly on macOS and
reaches users as a Linux build failure. That has now happened twice: issue #36
(`M_PI`) and issue #37 (`jn` / `yn`, an *error* rather than a warning under
GCC 14, which promoted implicit-function-declaration to an error).

There are two sanctioned ways to use such a symbol, and this script enforces
that one of them is present.

**Constants** get a per-file fallback right after `#include <math.h>` (see
`src/trig.c`, `src/numeric.c`)::

    #include <math.h>
    #ifndef M_PI
    #define M_PI 3.14159265358979323846
    #endif

**Functions** cannot be re-implemented by a macro, so they instead request the
namespace they live in with a feature-test macro, placed *before any include*
(see `src/core.c`, `src/repl.c`, `src/loadmodule.c`, `src/ndkernels.c`)::

    #ifndef _XOPEN_SOURCE
    #define _XOPEN_SOURCE 600
    #endif
    #include <math.h>

Ordering matters: a feature-test macro defined after the first `#include` has
no effect, because the header it was meant to unlock has already been parsed
with the wrong namespace. That case is reported separately.

The third check covers a different platform difference with the same shape.
`int64_t` is `long long` on Darwin and `long` under glibc -- the same width,
but not the same type. `src/checked_int.h` therefore ships two families of
overflow-checked helpers, and mixing them is invisible on macOS and a hard
error under GCC 14 on Linux, which is issue #40: `ci_powi` was handed an
`int64_t*` out-pointer. Only `src/compile/` may use the `long long` family --
its Slot register is a `long long`; everything else holds `int64_t` buffers and
must use the `_i64` spelling.

Note that a compile flag cannot catch this one on the development machine: on
Darwin the two types coincide, so there is nothing for the compiler to object
to. A source-level rule is the only thing that fails locally.

A fourth check covers native Windows (MinGW UCRT64), a separate axis with the
same shape: a POSIX symbol macOS/Linux have but MinGW lacks (`setitimer`,
`getrusage`, `lstat`, `setenv`, the `sigaction`/`sigsetjmp` timeout layer, ...),
used without an `_WIN32` guard, compiles for every developer and breaks only the
MSYS2 package build (passagemath PR #2966, Mathilda v0.387). `MINGW_MISSING_*`
lists those symbols; a use is accepted inside an `_WIN32` conditional or given a
Windows alias via `#define` there. The authoritative gate is the MSYS2 CI leg,
which compiles; this is the cheap local tripwire.

A fifth check covers the other Windows axis, the data model: native Windows is
LLP64, so `long` is 32 bits there and 64 on macOS/Linux. Code that uses `long`
as a 64-bit type (`1L << 40`, `(long)d << 32`, a 64-bit LCG constant written
`...UL`) overflows only on Windows, where GCC's -Wshift-count-overflow is the
sole symptom (issue #92). `LLP64_RE` flags those spellings; the fix is
`int64_t`/`uint64_t` with `INT64_C`/`UINT64_C`.

A sixth check covers `bool` / `true` / `false` without `<stdbool.h>`. They
are macros from that header in C99 (keywords only from C23), and macOS's
`<Accelerate/Accelerate.h>` pulls it in transitively while Linux's plain
`<cblas.h>` does not -- so `src/linalg/lapack.c` compiled clean on macOS and
failed on Fedora (issue #128). A file is accepted when it, or a project header
it reaches through `#include "..."` (resolved against its own directory and
every directory under `src/`, the build's -I path), includes `<stdbool.h>`;
a system header that happens to supply it on one platform does not count.

A feature-test macro only counts when it is defined unconditionally (its own
`#ifndef _GNU_SOURCE` self-guard aside). One defined inside a platform
conditional -- `#if defined(__linux__)` -- does nothing on any other POSIX
libc, and musl-based targets such as emscripten/WebAssembly (which defines
`__EMSCRIPTEN__`, not `__linux__`) hide the same symbols under `-std=c99`:
`realpath` in `src/loadmodule.c` broke the emscripten-forge build that way
(passagemath, emscripten-forge/recipes PR 8748). Those are reported as
platform-scoped.

A seventh check covers a C11 feature that C99 compilers accept with only a
warning: the same `typedef` declared twice in one translation unit (typically a
forward `typedef struct X X;` repeated in a header and a header it includes).
GCC is silent without -pedantic; clang warns (-Wtypedef-redefinition) under
-std=c99 and -std=gnu99, so emcc's build log filled with it (same PR). Each
`.c` file's reach through `#include "..."` is walked and a typedef name
declared at two places is reported.

Run via `make check-c99`; it exits nonzero and names every offending file.

Scope
-----
Constants are checked across `src/` and `tests/`. Functions and the
checked-integer families are checked in `src/` only: the test suite is built by
CMake at the compiler's default standard (gnu17), where the whole POSIX surface
is visible, so flagging it would be noise rather than signal.

Extending
---------
`FUNCTIONS` is a curated table, not the entire POSIX standard -- it covers the
symbols this project plausibly reaches for. Adding an entry is one line: map
the name to the feature-test macros (and minimum values) that expose it in
glibc. `_GNU_SOURCE` is accepted for every symbol and need not be listed.

`WIDE_INT_FAMILY` is the `long long` half of `src/checked_int.h`; a new helper
added there in both spellings gets one more name in that tuple.
"""

import os
import re
import subprocess
import sys

# ---------------------------------------------------------------------------
# Check 1: POSIX <math.h> constants
# ---------------------------------------------------------------------------

# The full set of POSIX <math.h> constants. All carry the same portability
# hazard, so all are checked -- not just the ones that have bitten us so far.
CONSTANTS = (
    "M_E", "M_LOG2E", "M_LOG10E", "M_LN2", "M_LN10",
    "M_PI", "M_PI_2", "M_PI_4", "M_1_PI", "M_2_PI",
    "M_2_SQRTPI", "M_SQRT2", "M_SQRT1_2",
)

# Reference values, so the error message can be pasted straight into the fix.
VALUES = {
    "M_E":        "2.71828182845904523536",
    "M_LOG2E":    "1.44269504088896340736",
    "M_LOG10E":   "0.434294481903251827651",
    "M_LN2":      "0.693147180559945309417",
    "M_LN10":     "2.30258509299404568402",
    "M_PI":       "3.14159265358979323846",
    "M_PI_2":     "1.57079632679489661923",
    "M_PI_4":     "0.785398163397448309616",
    "M_1_PI":     "0.318309886183790671538",
    "M_2_PI":     "0.636619772367581343076",
    "M_2_SQRTPI": "1.12837916709551257390",
    "M_SQRT2":    "1.41421356237309504880",
    "M_SQRT1_2":  "0.707106781186547524401",
}

USE_RE = re.compile(r"\b(" + "|".join(CONSTANTS) + r")\b")
GUARD_RE = re.compile(r"^\s*#\s*(?:ifndef|define)\s+(M_\w+)")

# ---------------------------------------------------------------------------
# Check 2: POSIX-only libc functions
# ---------------------------------------------------------------------------

# Each symbol maps to the feature-test macros that expose it in glibc, as
# (macro, minimum value) alternatives -- satisfying ANY one of them is enough.
# A minimum of 0 means "defined at all, value irrelevant". `_GNU_SOURCE` turns
# on everything and is accepted implicitly for every symbol.
_XSI = (("_XOPEN_SOURCE", 500), ("_DEFAULT_SOURCE", 0), ("_BSD_SOURCE", 0))
_P1 = (("_POSIX_C_SOURCE", 1), ("_XOPEN_SOURCE", 0), ("_DEFAULT_SOURCE", 0))
_P199309 = (("_POSIX_C_SOURCE", 199309), ("_XOPEN_SOURCE", 500))
_P199506 = (("_POSIX_C_SOURCE", 199506), ("_XOPEN_SOURCE", 500))
_P200112 = (("_POSIX_C_SOURCE", 200112), ("_XOPEN_SOURCE", 600))
_P200809 = (("_POSIX_C_SOURCE", 200809), ("_XOPEN_SOURCE", 700),
            ("_DEFAULT_SOURCE", 0))
_GNU_ONLY = ()

FUNCTIONS = {
    # <math.h> X/Open extensions -- the issue #37 family. `gamma` and `finite`
    # are legacy XSI names, easy to reach for by accident.
    "j0": _XSI, "j1": _XSI, "jn": _XSI,
    "y0": _XSI, "y1": _XSI, "yn": _XSI,
    "scalb": _XSI, "drem": _XSI, "significand": _XSI,
    "finite": _XSI, "gamma": _XSI, "lgamma_r": _XSI,
    # <math.h> GNU extensions.
    "sincos": _GNU_ONLY, "exp10": _GNU_ONLY, "pow10": _GNU_ONLY,
    # <string.h> / <strings.h>
    "strdup": _P200809, "strndup": _P200809,
    "strtok_r": _P199506,
    "strcasecmp": _P200809, "strncasecmp": _P200809,
    "strsep": _GNU_ONLY, "strcasestr": _GNU_ONLY, "memmem": _GNU_ONLY,
    # <stdio.h>
    "fileno": _P1, "fdopen": _P1, "popen": _P200112, "pclose": _P200112,
    "getline": _P200809, "getdelim": _P200809,
    "asprintf": _GNU_ONLY, "vasprintf": _GNU_ONLY,
    # <stdlib.h>
    "setenv": _P200112, "unsetenv": _P200112, "putenv": _XSI,
    "realpath": _XSI, "mkstemp": _P200112, "mkdtemp": _P200809,
    "random": _XSI, "srandom": _XSI, "drand48": _XSI, "lrand48": _XSI,
    # <unistd.h> -- glibc hides essentially all of it without _POSIX_C_SOURCE.
    "access": _P1, "isatty": _P1, "unlink": _P1, "rmdir": _P1,
    "chdir": _P1, "getcwd": _P1, "dup": _P1, "dup2": _P1, "pipe": _P1,
    "fork": _P1, "execvp": _P1, "getpid": _P1, "ftruncate": _P1,
    "sleep": _P1, "usleep": _XSI,
    # <time.h> / <sys/time.h> / <sys/stat.h> / <dirent.h>
    "clock_gettime": _P199309, "nanosleep": _P199309,
    "localtime_r": _P199506, "gmtime_r": _P199506,
    "gettimeofday": _P1, "mkdir": _P1,
    "opendir": _P1, "readdir": _P1, "closedir": _P1,
    # <dlfcn.h> -- dladdr/Dl_info are GNU extensions on glibc.
    "dladdr": _GNU_ONLY,
    # <signal.h> -- the sigset_t calls of the threaded regions (fi_par.c,
    # mathieu_arb.c) are POSIX, hidden by glibc under -std=c99.
    "sigfillset": _P1, "sigemptyset": _P1, "pthread_sigmask": _P199506,
}

# A call, but not `p->jn(...)` / `s.jn(...)` -- a struct member of that name is
# the project's own, not libc's.
CALL_RE = {
    sym: re.compile(r"(?<![\w.])(?<!->)\b" + sym + r"\s*\(")
    for sym in FUNCTIONS
}

# ---------------------------------------------------------------------------
# Check 2b: symbols absent on native Windows (MinGW UCRT64)
# ---------------------------------------------------------------------------
#
# A different portability axis with the same failure shape as the glibc one: a
# POSIX symbol that macOS/Linux have and native MinGW (no Cygwin layer) does
# NOT, used UNCONDITIONALLY, compiles fine for every developer and breaks only
# the Windows package build (passagemath PR #2966: v0.387 failed on MinGW for
# exactly this). The real gate is the MSYS2 CI leg, which actually compiles;
# this is the cheap local tripwire that fails in seconds instead.
#
# A use is accepted when it sits inside a preprocessor conditional that mentions
# `_WIN32` (either the `#ifndef _WIN32` non-Windows branch, or the Windows
# branch of an `#ifdef _WIN32 ... #else`), or when the symbol is given a Windows
# alias via `#define <sym> ...` inside such a conditional (e.g. files.c's
# `#define lstat stat`). Timing/sleep/clock calls go through src/mtime.c and are
# deliberately NOT listed here. `_WIN32` is a compiler builtin, defined before
# any include, so no feature-test ordering applies.
MINGW_MISSING_FUNCS = (
    # <signal.h>/<sys/time.h> async layer -- the TimeConstrained engine.
    "setitimer", "getitimer", "sigaction", "sigemptyset", "sigaddset",
    "sigsetjmp", "siglongjmp",
    # <sys/resource.h>
    "getrusage",
    # <sys/stat.h>: lstat has no Windows symlink notion (alias to stat).
    "lstat",
    # <stdlib.h>: MinGW has only _putenv.
    "setenv", "unsetenv",
    # <unistd.h>/<sys/wait.h> process control (none in-tree today; future-proof).
    "fork", "execvp", "waitpid",
    # <dlfcn.h>: MinGW has no dladdr (GetModuleHandleExA instead).
    "dladdr",
    # <stdio.h>: MinGW/UCRT ship neither POSIX memory stream. Their absence is
    # how an unguarded open_memstream in src/print.c broke only build-windows
    # (v0.419); route capture through `#ifndef _WIN32` with a tmpfile() fallback.
    "open_memstream", "fmemopen",
)

MINGW_MISSING_HEADERS = (
    "sys/resource.h", "sys/wait.h", "sys/ioctl.h", "termios.h",
    "dlfcn.h", "pwd.h",
)

# Deliberate unguarded uses, path -> set of symbols, each with a one-line reason.
# Empty today, so the MinGW check is assert-empty; a genuine exception is added
# here with its justification rather than weakening the scan.
MINGW_EXEMPT = {}

MINGW_CALL_RE = {
    sym: re.compile(r"(?<![\w.])(?<!->)\b" + sym + r"\s*\(")
    for sym in MINGW_MISSING_FUNCS
}
# LLP64: `long` is 32 bits on native Windows (and 64 on macOS/Linux), so code
# that treats it as a 64-bit type is silently wrong only there -- GCC's
# -Wshift-count-overflow fires on the MinGW leg alone (issue #92). Flag the
# three spellings that assumption takes: a `long` literal shifted by >= 32
# (`1L << 40`), a `(long)` cast shifted by >= 32 (`(long)deg << 32`), and an
# `unsigned long` literal too wide for 32 bits (a 64-bit LCG multiplier written
# `...UL`). Use int64_t/uint64_t (with INT64_C/UINT64_C) instead. `long long`
# (`LL`, `(long long)`) is at least 64 bits everywhere and is not flagged.
_SHIFT_GE32 = r"<<\s*(?:3[2-9]|[4-6]\d)\b"
LLP64_RE = (
    ("`long` literal shifted by >= 32",
     re.compile(r"\b\d+(?:[uU][lL]|[lL][uU]?)(?![lLuU\w])\s*" + _SHIFT_GE32)),
    ("`(long)` cast shifted by >= 32",
     re.compile(r"\(\s*(?:unsigned\s+)?long\s*\)[^;]*?" + _SHIFT_GE32)),
    ("`unsigned long` literal wider than 32 bits",
     re.compile(r"\b(?:0[xX][0-9a-fA-F]{9,}|\d{11,})(?:[uU][lL]|[lL][uU])(?![lL\w])")),
)
CPP_DIRECTIVE_RE = re.compile(r"^\s*#\s*(\w+)(.*)$")
CPP_DEFINE_RE = re.compile(r"^\s*#\s*define\s+([A-Za-z_]\w*)")

# ---------------------------------------------------------------------------
# Check 3: the `long long` checked-integer family outside src/compile/
# ---------------------------------------------------------------------------

# The `long long` half of src/checked_int.h. Each has an `_i64` twin with
# identical semantics on int64_t; see this module's docstring for why the two
# are not interchangeable off Darwin.
WIDE_INT_FAMILY = ("ci_add", "ci_sub", "ci_mul", "ci_neg", "ci_abs", "ci_powi")

# The compiler's Slot register genuinely is a `long long`, so src/compile/ is
# the one legitimate caller. checked_int.h itself defines them.
WIDE_INT_HOME = "src/compile/"
WIDE_INT_DEFN = "src/checked_int.h"

# `ci_add(` but not `ci_add_i64(` -- the `(` must follow the name directly.
WIDE_INT_RE = {
    sym: re.compile(r"(?<![\w.])(?<!->)\b" + sym + r"\s*\(")
    for sym in WIDE_INT_FAMILY
}

# `#define _POSIX_C_SOURCE 200809L` -- the trailing L is optional, and a bare
# `#define _GNU_SOURCE` carries no value at all.
FTM_RE = re.compile(r"^\s*#\s*define\s+(_[A-Z0-9_]+)(?:\s+(\d+)L?)?\s*$")
INCLUDE_RE = re.compile(r"^\s*#\s*include\b")
FTM_NAMES = ("_GNU_SOURCE", "_DEFAULT_SOURCE", "_BSD_SOURCE",
             "_POSIX_C_SOURCE", "_XOPEN_SOURCE")

# Assignment to one of the standard streams, e.g. `stdout = mem;`.  musl libc
# declares stdin/stdout/stderr as `FILE *const`, so this is a hard ERROR there;
# glibc and macOS make them assignable lvalues, so it compiles clean locally and
# breaks only the aarch64-musl (Alpine) build (and is invisible to the function
# and constant scans above).  The `(?<![\w.])(?<!->)` mirror of CALL_RE keeps
# `old_stdout = …` / `c->stdout = …` / `s.stderr = …` from matching, and the
# `=(?!=)` tail excludes `==` comparisons.
STREAM_ASSIGN_RE = re.compile(
    r"(?<![\w.])(?<!->)\b(stdin|stdout|stderr)\s*=(?!=)")


def strip_comments_and_strings(text):
    """Blank out comments and string/char literals.

    A symbol named only in prose ("M_PI is POSIX, not C99", "the candidate set
    is finite (bounded by deg h)") is not a usage, and a checker that cannot
    tell the difference gets ignored. Replacing with spaces rather than
    deleting keeps line numbers intact for reporting.
    """
    out = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        two = text[i:i + 2]
        if two == "/*":
            j = text.find("*/", i + 2)
            j = n if j < 0 else j + 2
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        elif two == "//":
            j = text.find("\n", i)
            j = n if j < 0 else j
            out.append(" " * (j - i))
            i = j
        elif c in "\"'":
            quote, j = c, i + 1
            while j < n and text[j] != quote:
                j += 2 if text[j] == "\\" else 1
            j = min(j + 1, n)
            out.append("".join(ch if ch == "\n" else " " for ch in text[i:j]))
            i = j
        else:
            out.append(c)
            i += 1
    return "".join(out)


def source_files(repo_root, dirs=("src", "tests")):
    """Git-tracked C sources under `dirs`, excluding vendored code."""
    try:
        tracked = subprocess.check_output(
            ["git", "-C", repo_root, "ls-files"] + list(dirs),
            text=True,
        ).split("\n")
    except (subprocess.CalledProcessError, OSError) as exc:
        sys.stderr.write("check_c99_portability: cannot list git files: %s\n"
                         % exc)
        sys.exit(2)

    ext = (".c", ".h", ".inc")
    return [
        f for f in tracked
        if f.endswith(ext) and not f.startswith("src/external/")
    ]


def read(repo_root, path):
    try:
        with open(os.path.join(repo_root, path), encoding="utf-8",
                  errors="replace") as fh:
            return fh.read()
    except OSError:
        return None


def scan_constants(text):
    """Return the sorted constants used in `text` that it does not guard."""
    used, guarded = set(), set()
    for line in text.splitlines():
        guard = GUARD_RE.match(line)
        if guard:
            # `#ifndef M_PI` / `#define M_PI ...` -- the guard itself, not a use.
            guarded.add(guard.group(1))
            continue
        used.update(USE_RE.findall(line))
    return sorted(used - guarded)


# A conditional arm that positively SELECTS a platform (`#if
# defined(__linux__)`, `#ifdef __GLIBC__`) excludes every POSIX system it does
# not name. A negated platform (`#ifndef _WIN32`, `#elif !defined(_WIN32)`)
# is the generic-POSIX arm and covers them all, so it does not count.
PLATFORM_NAME = r"(?:__[A-Za-z0-9_]+__|_WIN32|_WIN64)"
POSITIVE_PLATFORM_RE = re.compile(
    r"(?<!!)\bdefined\s*\(?\s*" + PLATFORM_NAME + r"\b")
PLATFORM_NAME_RE = re.compile(r"^\s*" + PLATFORM_NAME + r"\b")


def _selects_platform(directive, rest):
    if directive == "ifdef":
        return bool(PLATFORM_NAME_RE.match(rest))
    if directive == "ifndef":
        return False
    return bool(POSITIVE_PLATFORM_RE.search(re.sub(r"!\s+", "!", rest)))


def feature_test_macros(text):
    """Return (effective, late, platform) feature-test macros of this file.

    `effective` maps macro -> int value for those defined before the first
    `#include`; `late` is the set defined after it, which the preprocessor has
    already ignored by the time the system headers were read; `platform` is the
    set defined before it but only inside a platform conditional (`#if
    defined(__linux__)`), which leaves every other libc -- musl/emscripten,
    the BSDs -- without the namespace.
    """
    effective, late, platform = {}, set(), set()
    seen_include = False
    stack = []   # one bool per open conditional: does this arm select a
                 # platform?
    for line in text.splitlines():
        if INCLUDE_RE.match(line):
            seen_include = True
            continue
        d = CPP_DIRECTIVE_RE.match(line)
        if d and not seen_include:
            directive, rest = d.group(1), d.group(2)
            if directive in ("if", "ifdef", "ifndef"):
                stack.append(_selects_platform(directive, rest))
                continue
            if directive == "elif" and stack:
                stack[-1] = _selects_platform("if", rest)
                continue
            if directive == "else" and stack:
                stack[-1] = False
                continue
            if directive == "endif" and stack:
                stack.pop()
                continue
        m = FTM_RE.match(line)
        if not m or m.group(1) not in FTM_NAMES:
            continue
        name, value = m.group(1), int(m.group(2) or 0)
        if seen_include:
            late.add(name)
        elif any(stack):
            platform.add(name)
        else:
            effective[name] = max(effective.get(name, 0), value)
    return effective, late, platform


STATEMENT_KEYWORD_RE = re.compile(r"\b(?:return|else|case|do|goto|sizeof)\b")


def declares_locally(text, sym):
    """True if this file declares or defines its own `sym`.

    Guards against a project function that happens to share a POSIX name. The
    `=` test keeps a genuine call in an initialiser (`double v = jn(n, x);`)
    from reading as a declaration just because a type precedes it.
    """
    pat = re.compile(
        r"^[ \t]*(?:static[ \t]+|extern[ \t]+|inline[ \t]+)*"
        r"[A-Za-z_][A-Za-z0-9_]*(?:[ \t]+[A-Za-z_][A-Za-z0-9_]*)*"
        r"[ \t\*]+" + sym + r"[ \t]*\(", re.M)
    for m in pat.finditer(text):
        end = text.find("\n", m.start())
        line = text[m.start():len(text) if end < 0 else end]
        prefix = line.split(sym, 1)[0]
        # `return realpath(...)` is a call, not a declaration whose type is
        # `return` (issue #110 slipped through exactly this way).
        if "=" not in prefix and not STATEMENT_KEYWORD_RE.search(prefix):
            return True
    return False


def scan_functions(text):
    """Return (unguarded, late, scoped) POSIX functions used by `text`.

    `unguarded` is a list of (symbol, alternatives); `late` names symbols whose
    feature-test macro exists but sits after the first `#include`; `scoped`
    names symbols whose macro is defined only inside a platform conditional.
    """
    effective, late_macros, platform_macros = feature_test_macros(text)
    if "_GNU_SOURCE" in effective:
        return [], [], []      # turns on everything glibc has

    unguarded, late, scoped = [], [], []
    for sym in sorted(FUNCTIONS):
        alternatives = FUNCTIONS[sym]
        if not CALL_RE[sym].search(text) or declares_locally(text, sym):
            continue
        if any(effective.get(macro, -1) >= minimum
               for macro, minimum in alternatives):
            continue
        accepted = set(m for m, _ in alternatives) | {"_GNU_SOURCE"}
        if late_macros & accepted:
            late.append(sym)
        elif platform_macros & accepted:
            scoped.append(sym)
        else:
            unguarded.append((sym, alternatives))
    return unguarded, late, scoped


def win32_aware_lines(text):
    """Classify each line for the MinGW scan.

    Returns (aware, win32_defines): `aware` is the set of line indices that sit
    inside at least one preprocessor conditional whose `#if`/`#ifdef`/`#ifndef`
    (or any `#elif`) controller mentions `_WIN32`; `win32_defines` is the set of
    names given a `#define` on such a line (a Windows alias, e.g.
    `#define lstat stat`). A symbol used on an `aware` line, or present in
    `win32_defines`, has been made Windows-aware.
    """
    aware, win32_defines = set(), set()
    stack = []  # one bool per open conditional: does its controller name _WIN32?
    for idx, line in enumerate(text.splitlines()):
        m = CPP_DIRECTIVE_RE.match(line)
        directive, rest = (m.group(1), m.group(2)) if m else (None, "")
        if directive in ("if", "ifdef", "ifndef"):
            stack.append("_WIN32" in rest)
        elif directive == "elif" and stack:
            stack[-1] = stack[-1] or ("_WIN32" in rest)
        elif directive == "endif" and stack:
            stack.pop()
        if any(stack):
            aware.add(idx)
            dm = CPP_DEFINE_RE.match(line)
            if dm:
                win32_defines.add(dm.group(1))
    return aware, win32_defines


def scan_mingw(text):
    """Return the sorted MinGW-missing symbols used unguarded by `_WIN32`."""
    aware, win32_defines = win32_aware_lines(text)
    lines = text.splitlines()
    offenders = set()
    for idx, line in enumerate(lines):
        if idx in aware:
            continue
        for sym in MINGW_MISSING_FUNCS:
            if sym in win32_defines or sym in offenders:
                continue
            if MINGW_CALL_RE[sym].search(line) and not declares_locally(text, sym):
                offenders.add(sym)
        if INCLUDE_RE.match(line):
            for hdr in MINGW_MISSING_HEADERS:
                if hdr in line:
                    offenders.add(hdr)
    return sorted(offenders)


INT128_RE = re.compile(r"\b__u?int128(?:_t)?\b")
INT128_GUARDS = ("__SIZEOF_INT128__", "MTH_HAVE_INT128")
INT128_HOME = "src/mth_int128.h"


def scan_int128(text):
    """Return the sorted 1-based lines using a 128-bit integer type outside a
    conditional whose controller tests __SIZEOF_INT128__ or MTH_HAVE_INT128.

    `__int128` is a GCC/Clang extension present only on 64-bit targets, and a
    bare use warns under -pedantic; it must sit behind the guard with a
    portable path in the #else (src/mth_int128.h)."""
    hits = []
    stack = []
    for idx, line in enumerate(text.splitlines()):
        m = CPP_DIRECTIVE_RE.match(line)
        directive, rest = (m.group(1), m.group(2)) if m else (None, "")
        if directive in ("if", "ifdef", "ifndef"):
            stack.append(any(g in rest for g in INT128_GUARDS)
                         and directive != "ifndef" and "!" not in rest)
            continue
        if directive in ("elif", "else") and stack:
            stack[-1] = False          # the fallback branch of the guard
            continue
        if directive == "endif" and stack:
            stack.pop()
            continue
        if INT128_RE.search(line) and not any(stack):
            hits.append(idx + 1)
    return hits


def scan_llp64(text):
    """Return the sorted `(line, kind)` LLP64 `long`-is-64-bit uses in `text`."""
    hits = set()
    for idx, line in enumerate(text.splitlines()):
        for kind, rx in LLP64_RE:
            if rx.search(line):
                hits.add((idx + 1, kind))
    return sorted(hits)


def scan_wide_int_family(text):
    """Return the sorted `long long` checked-int helpers called in `text`."""
    return sorted(sym for sym in WIDE_INT_FAMILY if WIDE_INT_RE[sym].search(text))


def scan_stream_assigns(text):
    """Return the sorted standard streams assigned to in `text` (musl: const)."""
    return sorted(set(m.group(1) for m in STREAM_ASSIGN_RE.finditer(text)))


# ---------------------------------------------------------------------------
# A function named like a C23 <math.h> function.  The makefile compiles `src/`
# with -std=c99, but the CMake test build uses the compiler's default (gnu)
# standard, under which glibc's <math.h> declares the TS 18661 / C23 functions:
# the narrowing `fadd` `fsub` `fmul` `fdiv` `ffma` `fsqrt` (and `d*`, `*l`
# twins), `roundeven`, `exp10`, `sinpi`, ...  A file-scope helper of the same
# name is then "conflicting types" -- an error on Linux only, since Darwin's
# libm has none of them (v0.7004: `fmul`/`fsub`/`fadd` in src/experimental/ec
# broke every Linux unit-tier run for four days).  Prefix the helper instead.
# ---------------------------------------------------------------------------

C23_MATH_NAMES = tuple(
    [p + op + s for op in ("add", "sub", "mul", "div", "fma", "sqrt")
     for p in ("f", "d") for s in ("", "l")]
    + ["roundeven", "exp10", "exp2m1", "exp10m1", "log2p1", "log10p1",
       "logp1", "sinpi", "cospi", "tanpi", "asinpi", "acospi", "atanpi",
       "atan2pi", "rsqrt", "rootn", "pown", "powr", "compoundn",
       "fmaximum", "fminimum", "fmaximum_num", "fminimum_num",
       "fmaximum_mag", "fminimum_mag", "canonicalize", "totalorder",
       "totalordermag", "getpayload", "setpayload", "setpayloadsig",
       "fromfp", "ufromfp", "fromfpx", "ufromfpx"])
# `<specifiers/type> [*] name(` at the start of a line: a declaration or
# definition, never a call (`return fadd(` is excluded by the keyword check).
C23_MATH_DEF_RE = re.compile(
    r"^[ \t]*((?:[A-Za-z_]\w*[ \t\*]+)+)(" + "|".join(C23_MATH_NAMES)
    + r")[ \t]*\(", re.M)
C_NON_TYPE_WORDS = {"return", "else", "case", "do", "goto", "sizeof"}


def scan_c23_math_names(text):
    """Return the sorted `(line, name)` file-scope functions in `text` named
    like a C23 <math.h> function (a Linux-only "conflicting types" error)."""
    hits = set()
    for m in C23_MATH_DEF_RE.finditer(text):
        words = re.findall(r"[A-Za-z_]\w*", m.group(1))
        if not words or words[-1] in C_NON_TYPE_WORDS:
            continue
        hits.add((text.count("\n", 0, m.start(2)) + 1, m.group(2)))
    return sorted(hits)


# ---------------------------------------------------------------------------
# Check 6: bool / true / false without <stdbool.h> (issue #128)
# ---------------------------------------------------------------------------

BOOL_USE_RE = re.compile(r"\b(bool|true|false)\b")
LOCAL_INCLUDE_RE = re.compile(r'^\s*#\s*include\s*"([^"]+)"', re.M)
STDBOOL_RE = re.compile(r"^\s*#\s*include\s*<stdbool\.h>", re.M)


def header_index(repo_root):
    """Map a header's basename to its paths under `src/` (the -I search path)."""
    index = {}
    for root, dirs, files in os.walk(os.path.join(repo_root, "src")):
        dirs[:] = [d for d in dirs if d != "external"]
        for name in files:
            if name.endswith(".h"):
                index.setdefault(name, []).append(os.path.join(root, name))
    return index


def provides_stdbool(path, index, memo, seen=None):
    """True if `path`, or a project header it includes, includes <stdbool.h>."""
    if path in memo:
        return memo[path]
    seen = set() if seen is None else seen
    if path in seen:
        return False
    seen.add(path)
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            raw = fh.read()
    except OSError:
        return False
    text = strip_comments_and_strings_keep_includes(raw)
    found = bool(STDBOOL_RE.search(text))
    if not found:
        for name in LOCAL_INCLUDE_RE.findall(raw):
            here = os.path.normpath(os.path.join(os.path.dirname(path), name))
            candidates = [here] if os.path.exists(here) else \
                index.get(os.path.basename(name), [])
            if any(provides_stdbool(c, index, memo, seen) for c in candidates):
                found = True
                break
    memo[path] = found
    return found


def strip_comments_and_strings_keep_includes(raw):
    """Comment-strip `raw` but keep `<...>` include lines intact."""
    return re.sub(r"/\*.*?\*/", " ", raw, flags=re.S)


def scan_stdbool(repo_root, path, text, index, memo):
    """Return True if `path` uses bool/true/false with no <stdbool.h> in reach."""
    if not BOOL_USE_RE.search(text):
        return False
    return not provides_stdbool(os.path.join(repo_root, path), index, memo)


def suggest(alternatives):
    """The feature-test macro we recommend for a symbol, as source lines."""
    if not alternatives:
        return "#ifndef _GNU_SOURCE\n      #define _GNU_SOURCE\n      #endif"
    macro, minimum = alternatives[0]
    if macro == "_POSIX_C_SOURCE":
        value = "200809L" if minimum <= 200809 else "%dL" % minimum
    elif macro == "_XOPEN_SOURCE":
        value = "600" if minimum <= 600 else str(minimum)
    else:
        value = ""
    return ("#ifndef %s\n      #define %s%s\n      #endif"
            % (macro, macro, (" " + value) if value else ""))


# ---------------------------------------------------------------------------
# Check 7: realpath into a caller buffer (issue #129)
# ---------------------------------------------------------------------------
#
# realpath(path, buf) requires buf to hold PATH_MAX bytes. glibc's fortified
# realpath (_FORTIFY_SOURCE, on by default in distribution gcc at -O2) aborts
# with "*** buffer overflow detected ***" when the destination object is
# smaller -- at the call, whatever the path's length. PATH_MAX is 4096 on Linux
# and 1024 on macOS, so a 2048-byte buffer is fine here and fatal there: every
# Linux binary crashed at startup in v0.6375-v0.6417. Pass NULL and free the
# result instead (POSIX.1-2008).

REALPATH_BUF_RE = re.compile(
    r"\brealpath\s*\(\s*(?:[^,()]|\([^()]*\))+,(?!\s*NULL\s*\))")


def scan_realpath_buf(text):
    """Return the 1-based lines calling realpath with a non-NULL buffer."""
    return sorted(set(text.count("\n", 0, m.start()) + 1
                      for m in REALPATH_BUF_RE.finditer(text)))


# ---------------------------------------------------------------------------
# Check 8: one typedef declared twice in a translation unit (C11 only)
# ---------------------------------------------------------------------------
#
# C99 6.7p3 allows a typedef name one declaration per scope; C11 relaxed that
# to "same type". GCC accepts the repeat silently without -pedantic, clang
# warns -Wtypedef-redefinition even under -std=gnu99 -- so the emcc build of
# the emscripten-forge recipe (PR 8748) logged it for ndsolve_compile.h, which
# repeated ndsolve_common.h's `typedef struct NdCompiled NdCompiled;`.

TYPEDEF_RE = re.compile(
    r"^[ \t]*typedef\b[^;{}()]*?\b([A-Za-z_]\w*)\s*;", re.M)
TYPEDEF_BODY_RE = re.compile(
    r"^[ \t]*typedef\s+(?:struct|union|enum)\b[^;{]*\{", re.M)


def _brace_close(text, start):
    depth = 0
    for i in range(start, len(text)):
        c = text[i]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return i
    return len(text)


def file_typedefs(path, memo):
    """Map typedef name -> 1-based line for the typedefs `path` declares."""
    if path in memo:
        return memo[path]
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            raw = fh.read()
    except OSError:
        memo[path] = {}
        return {}
    text = strip_comments_and_strings(raw)
    names = {}
    # `typedef struct X { ... } Name;` -- the name follows the closing brace.
    spans = []
    for m in TYPEDEF_BODY_RE.finditer(text):
        close = _brace_close(text, m.end() - 1)
        tail = re.match(r"\s*([A-Za-z_]\w*)\s*[;,]", text[close + 1:])
        if tail:
            names.setdefault(tail.group(1),
                             text.count("\n", 0, m.start()) + 1)
        spans.append((m.start(), close))
    # `typedef <type> Name;` with no body (forward struct typedefs included);
    # function-pointer typedefs contain parentheses and are skipped.
    for m in TYPEDEF_RE.finditer(text):
        if any(a <= m.start() <= b for a, b in spans):
            continue
        names.setdefault(m.group(1), text.count("\n", 0, m.start()) + 1)
    memo[path] = names
    return names


def _local_includes(path, index, memo):
    if path in memo:
        return memo[path]
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            raw = fh.read()
    except OSError:
        raw = ""
    out = []
    for name in LOCAL_INCLUDE_RE.findall(
            strip_comments_and_strings_keep_includes(raw)):
        here = os.path.normpath(os.path.join(os.path.dirname(path), name))
        if os.path.exists(here):
            out.append(here)
        else:
            cands = index.get(os.path.basename(name), [])
            if len(cands) == 1:       # ambiguous basenames: don't guess
                out.append(cands[0])
    memo[path] = out
    return out


def scan_typedef_redefinition(repo_root, path, index, td_memo, inc_memo):
    """Return [(name, [loc, loc, ...])] for typedefs repeated in `path`'s TU."""
    start = os.path.join(repo_root, path)
    seen, order, todo = set(), [], [start]
    while todo:
        cur = todo.pop()
        if cur in seen:
            continue
        seen.add(cur)
        order.append(cur)
        todo.extend(_local_includes(cur, index, inc_memo))
    where = {}
    for f in order:
        for name, line in file_typedefs(f, td_memo).items():
            where.setdefault(name, []).append(
                "%s:%d" % (os.path.relpath(f, repo_root), line))
    return sorted((n, sorted(locs)) for n, locs in where.items()
                  if len(locs) > 1)


# --- Fortran hidden CHARACTER lengths (emscripten-forge/recipes PR 8748) ----
#
# gfortran and flang append one hidden size_t per CHARACTER argument after the
# last real argument. src/linalg/lapack.h spells those parameters out in its
# non-Accelerate block, and every call must pass them via MTH_FSTRLENk. A
# missing length links on macOS and Linux (nothing checks it) but is undefined
# behaviour -- it gave a wrong Schur form at v0.6208 -- and on wasm32 the
# linker rejects it ("function signature mismatch: dpotrf_").
LAPACK_HEADER = "src/linalg/lapack.h"
FORTRAN_PROTO_RE = re.compile(r"\b(\w+)\s+([a-z]\w*_)\s*\(([^;{]*?)\)\s*;", re.S)


def fortran_prototypes(repo_root):
    """name -> (n CHARACTER args, n size_t lengths, header line)."""
    raw = read(repo_root, LAPACK_HEADER)
    if raw is None:
        return {}
    text = re.sub(r"/\*.*?\*/", lambda m: "\n" * m.group(0).count("\n"),
                  raw, flags=re.S)
    begin = text.find("#if !defined(MATHILDA_USE_ACCELERATE)")
    if begin < 0:
        return {}
    protos = {}
    for m in FORTRAN_PROTO_RE.finditer(text, begin):
        params = [q.strip() for q in m.group(3).split(",")]
        nchar = sum(1 for q in params if re.match(r"const\s+char\s*\*", q))
        nlen = sum(1 for q in params if re.match(r"size_t\b", q))
        protos[m.group(2)] = (nchar, nlen,
                              text.count("\n", 0, m.start()) + 1)
    return protos


def scan_fortran_strlen(path, text, protos):
    """[(line, message)] for calls of a CHARACTER-taking LAPACK routine that
    do not end in the matching MTH_FSTRLENk."""
    names = [n for n, (nchar, _l, _ln) in protos.items() if nchar]
    if not names or "_(" not in text.replace(" ", ""):
        return []
    hits = []
    call_re = re.compile(r"\b(%s)\s*\(" % "|".join(map(re.escape, names)))
    for m in call_re.finditer(text):
        name, nchar = m.group(1), protos[m.group(1)][0]
        i, depth = m.end(), 1
        while i < len(text) and depth:
            depth += (text[i] == "(") - (text[i] == ")")
            i += 1
        want = "MTH_FSTRLEN%d" % nchar
        if not re.search(r"\b%s\s*$" % want, text[m.end():i - 1]):
            hits.append((text.count("\n", 0, m.start()) + 1,
                         "%s(...) must end in %s" % (name, want)))
    return hits


def main():
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    const_offenders, func_offenders, late_offenders = [], [], []
    wide_offenders = []
    stream_offenders = []
    mingw_offenders = []
    llp64_offenders = []
    int128_offenders = []
    bool_offenders = []
    realpath_offenders = []
    scoped_offenders = []
    typedef_offenders = {}
    td_memo, inc_memo = {}, {}
    hdr_index = header_index(repo_root)
    bool_memo = {}
    fortran_offenders = []
    c23_offenders = []
    protos = fortran_prototypes(repo_root)
    for name, (nchar, nlen, line) in sorted(protos.items()):
        if nchar != nlen:
            fortran_offenders.append(
                (LAPACK_HEADER, line,
                 "%s_ prototype: %d CHARACTER argument(s), %d size_t length(s)"
                 % (name[:-1], nchar, nlen)))

    for path in source_files(repo_root):
        raw = read(repo_root, path)
        if raw is None:
            continue
        text = strip_comments_and_strings(raw)

        missing = scan_constants(text)
        if missing:
            const_offenders.append((path, missing))

        # C23 <math.h> names: src/ and tests/ alike -- both are compiled by
        # the CMake test build under the compiler's default (gnu) standard.
        c23 = scan_c23_math_names(text)
        if c23:
            c23_offenders.append((path, c23))

        # Functions: `src/` only. The CMake test build uses the compiler's
        # default standard, where the POSIX surface is visible anyway.
        if path.startswith("src/"):
            unguarded, late, scoped = scan_functions(text)
            if unguarded:
                func_offenders.append((path, unguarded))
            if late:
                late_offenders.append((path, late))
            if scoped:
                scoped_offenders.append((path, scoped))

            if path.endswith(".c"):
                for name, locs in scan_typedef_redefinition(
                        repo_root, path, hdr_index, td_memo, inc_memo):
                    typedef_offenders.setdefault((name, tuple(locs)),
                                                 []).append(path)

            if not path.startswith(WIDE_INT_HOME) and path != WIDE_INT_DEFN:
                wide = scan_wide_int_family(text)
                if wide:
                    wide_offenders.append((path, wide))

            streams = scan_stream_assigns(text)
            if streams:
                stream_offenders.append((path, streams))

            mingw = [s for s in scan_mingw(text)
                     if s not in MINGW_EXEMPT.get(path, ())]
            if mingw:
                mingw_offenders.append((path, mingw))

            rp = scan_realpath_buf(text)
            if rp:
                realpath_offenders.append((path, rp))

            llp64 = scan_llp64(text)
            if llp64:
                llp64_offenders.append((path, llp64))

            if path != INT128_HOME:
                i128 = scan_int128(text)
                if i128:
                    int128_offenders.append((path, i128))

            if path.endswith(".c"):
                for line, msg in scan_fortran_strlen(path, text, protos):
                    fortran_offenders.append((path, line, msg))

            # `.inc` fragments are pasted into a .c and inherit its includes.
            if (not path.endswith(".inc")
                    and scan_stdbool(repo_root, path, text, hdr_index,
                                     bool_memo)):
                bool_offenders.append(path)

    if not (const_offenders or func_offenders or late_offenders
            or wide_offenders or stream_offenders or mingw_offenders
            or llp64_offenders or bool_offenders or realpath_offenders
            or scoped_offenders or typedef_offenders or fortran_offenders
            or c23_offenders or int128_offenders):
        return 0

    if const_offenders:
        sys.stderr.write(
            "error: POSIX <math.h> constants used without a C99 fallback.\n"
            "       glibc hides these under -std=c99; the build fails on Linux\n"
            "       even though macOS compiles it. Add, after #include <math.h>:\n\n"
        )
        for path, missing in const_offenders:
            sys.stderr.write("  %s\n" % path)
            for name in missing:
                sys.stderr.write(
                    "      #ifndef %s\n      #define %s %s\n      #endif\n"
                    % (name, name, VALUES[name]))
        sys.stderr.write("\n")

    if func_offenders:
        sys.stderr.write(
            "error: POSIX-only functions used without a feature-test macro.\n"
            "       glibc hides these under -std=c99, so GCC reports an implicit\n"
            "       declaration -- an ERROR since GCC 14 -- on Linux while macOS\n"
            "       compiles clean. Add, BEFORE the first #include:\n\n"
        )
        for path, syms in func_offenders:
            sys.stderr.write("  %s  (%s)\n"
                             % (path, ", ".join(s for s, _ in syms)))
            for text in sorted(set(suggest(a) for _, a in syms)):
                sys.stderr.write("      %s\n" % text)
        sys.stderr.write("\n")

    if scoped_offenders:
        sys.stderr.write(
            "error: feature-test macro defined only inside a platform\n"
            "       conditional (e.g. `#if defined(__linux__)`). Every other\n"
            "       libc -- musl-based emscripten/WebAssembly, the BSDs -- then\n"
            "       hides the symbol under -std=c99 (emscripten-forge/recipes\n"
            "       PR 8748: realpath). Define it unconditionally, BEFORE the\n"
            "       first #include:\n\n"
            "      #ifndef _GNU_SOURCE\n      #define _GNU_SOURCE\n      #endif\n\n"
        )
        for path, syms in scoped_offenders:
            sys.stderr.write("  %s  (%s)\n" % (path, ", ".join(syms)))
        sys.stderr.write("\n")

    if typedef_offenders:
        sys.stderr.write(
            "error: typedef declared twice in one translation unit. That is a\n"
            "       C11 feature; clang warns under -std=c99/gnu99\n"
            "       (-Wtypedef-redefinition). Keep the typedef in one header and\n"
            "       include it:\n\n"
        )
        for (name, locs), paths in sorted(typedef_offenders.items()):
            sys.stderr.write("  %s  at %s  (reached from %s%s)\n"
                             % (name, ", ".join(locs), paths[0],
                                "" if len(paths) == 1
                                else " and %d more" % (len(paths) - 1)))
        sys.stderr.write("\n")

    if late_offenders:
        sys.stderr.write(
            "error: feature-test macro defined AFTER the first #include, where\n"
            "       the preprocessor has already read the header it was meant\n"
            "       to unlock. Move the #define to the top of the file:\n\n"
        )
        for path, syms in late_offenders:
            sys.stderr.write("  %s  (%s)\n" % (path, ", ".join(syms)))
        sys.stderr.write("\n")

    if wide_offenders:
        sys.stderr.write(
            "error: the `long long` half of src/checked_int.h used outside\n"
            "       src/compile/. Only the compiler's Slot register is a\n"
            "       `long long`; every other caller holds int64_t buffers and\n"
            "       must use the _i64 spelling. Darwin typedefs int64_t to\n"
            "       `long long`, so a mix-up compiles clean here and is an\n"
            "       ERROR under GCC 14 on glibc, where it is `long`\n"
            "       (issue #40). Rename the call:\n\n"
        )
        for path, syms in wide_offenders:
            sys.stderr.write("  %s\n" % path)
            for sym in syms:
                sys.stderr.write("      %s(...)   ->   %s_i64(...)\n"
                                 % (sym, sym))
        sys.stderr.write("\n")

    if stream_offenders:
        sys.stderr.write(
            "error: assignment to a standard stream (stdin/stdout/stderr).\n"
            "       musl libc declares these `FILE *const`, so this is a hard\n"
            "       ERROR on Alpine/aarch64-musl; glibc and macOS make them\n"
            "       assignable, so it compiles clean locally and breaks only the\n"
            "       musl package build. To capture output, route printing through\n"
            "       a sink (print.c's mth_out()) or redirect the DESCRIPTOR with\n"
            "       dup/dup2 (repl.c's pipe_capture), not by reassigning the\n"
            "       stream:\n\n"
        )
        for path, syms in stream_offenders:
            sys.stderr.write("  %s  (%s)\n" % (path, ", ".join(syms)))
        sys.stderr.write("\n")

    if mingw_offenders:
        sys.stderr.write(
            "error: symbol absent on native Windows (MinGW UCRT64) used without\n"
            "       an `_WIN32` guard. It compiles on macOS/Linux and breaks the\n"
            "       MSYS2/MinGW package build (passagemath PR #2966). Put the use\n"
            "       behind `#ifndef _WIN32` (POSIX branch) with a Windows path or\n"
            "       alias in the matching `#ifdef _WIN32`; route clocks/sleep\n"
            "       through src/mtime.c:\n\n"
        )
        for path, syms in mingw_offenders:
            sys.stderr.write("  %s  (%s)\n" % (path, ", ".join(syms)))
        sys.stderr.write("\n")

    if llp64_offenders:
        sys.stderr.write(
            "error: `long` treated as a 64-bit type. It is 32 bits on native\n"
            "       Windows (LLP64), so the shift overflows / the constant is\n"
            "       truncated there while macOS and Linux compile it clean\n"
            "       (issue #92). Use int64_t / uint64_t, with INT64_C/UINT64_C\n"
            "       for literals:\n\n"
        )
        for path, hits in llp64_offenders:
            for line, kind in hits:
                sys.stderr.write("  %s:%d  %s\n" % (path, line, kind))
        sys.stderr.write("\n")

    if int128_offenders:
        sys.stderr.write(
            "error: 128-bit integer type used outside a __SIZEOF_INT128__ /\n"
            "       MTH_HAVE_INT128 guard. __int128 is a GCC/Clang extension that\n"
            "       exists only on 64-bit targets and warns under -pedantic.\n"
            "       Use checked_int.h's ci_*_i64 for overflow checks, or include\n"
            "       src/mth_int128.h and put mth_i128 code under\n"
            "       `#if MTH_HAVE_INT128` with a portable #else path:\n\n"
        )
        for path, lines in int128_offenders:
            sys.stderr.write("  %s:%s\n" % (path, ",".join(map(str, lines))))
        sys.stderr.write("\n")

    if bool_offenders:
        sys.stderr.write(
            "error: bool/true/false used without <stdbool.h>. In C99 they are\n"
            "       macros from that header; macOS's Accelerate headers supply it\n"
            "       transitively, Linux's <cblas.h> does not, so the build breaks\n"
            "       only there (issue #128). Add `#include <stdbool.h>` to:\n\n"
        )
        for path in bool_offenders:
            sys.stderr.write("  %s\n" % path)
        sys.stderr.write("\n")

    if realpath_offenders:
        sys.stderr.write(
            "error: realpath() into a caller-supplied buffer. glibc's fortified\n"
            "       realpath aborts (\"*** buffer overflow detected ***\") unless\n"
            "       the buffer holds PATH_MAX (4096 on Linux, 1024 on macOS), so\n"
            "       this crashes only on Linux (issue #129). Use\n"
            "       `char* p = realpath(path, NULL); ... free(p);` at:\n\n"
        )
        for path, lines in realpath_offenders:
            sys.stderr.write("  %s:%s\n" % (path, ",".join(map(str, lines))))
        sys.stderr.write("\n")

    if fortran_offenders:
        sys.stderr.write(
            "error: Fortran LAPACK call or prototype without its hidden\n"
            "       CHARACTER lengths. gfortran/flang append one size_t per\n"
            "       CHARACTER argument; a missing one is undefined behaviour on\n"
            "       native targets (a wrong Schur form, v0.6208) and a link error\n"
            "       on wasm32 (\"function signature mismatch\", emscripten-forge\n"
            "       recipes PR 8748). Declare one `size_t <arg>_len` per\n"
            "       `const char*` in src/linalg/lapack.h and end every call in\n"
            "       MTH_FSTRLENk (k = number of CHARACTER arguments):\n\n"
        )
        for path, line, msg in fortran_offenders:
            sys.stderr.write("  %s:%d  %s\n" % (path, line, msg))
        sys.stderr.write("\n")

    if c23_offenders:
        sys.stderr.write(
            "error: function named like a C23 <math.h> function. The CMake\n"
            "       test build compiles under the compiler's default (gnu)\n"
            "       standard, where glibc declares fadd/fsub/fmul/roundeven/...;\n"
            "       a helper of the same name is \"conflicting types\" on Linux\n"
            "       and compiles clean on macOS. Give it a module prefix:\n\n"
        )
        for path, hits in c23_offenders:
            sys.stderr.write("  %s  (%s)\n" % (path, ", ".join(
                "%s:%d" % (n, l) for l, n in hits)))
        sys.stderr.write("\n")

    total = len(set(bool_offenders) | set(p for p, *_ in fortran_offenders) | set(p for p, _ in
                    const_offenders + func_offenders + late_offenders
                    + wide_offenders + stream_offenders + mingw_offenders
                    + llp64_offenders + realpath_offenders + int128_offenders
                    + scoped_offenders + c23_offenders)
                    | set(p for ps in typedef_offenders.values() for p in ps))
    sys.stderr.write("%d file(s) affected.\n" % total)
    return 1


if __name__ == "__main__":
    sys.exit(main())
