#!/usr/bin/env python3
"""
check_tc_unwind_counters.py -- is every nesting counter restored when a
TimeConstrained timeout unwinds?

THE FAILURE MODE THIS EXISTS FOR. A TimeConstrained timeout leaves its body by
siglongjmp (src/core.c, tc_run_guarded_mode). The jump skips every C frame
between the deadline check and the TimeConstrained, and with them every
`depth--` / `active = 0` those frames would have run on the way out. A nesting
counter or re-entry guard left raised that way stays raised for the REST OF THE
SESSION: a top-level-only method never runs again, a "no self-recursion" guard
refuses every later call. Nothing fails; answers silently get worse. The
symptom is batch-order dependence -- an input that simplifies to 0 alone and
not after a particular predecessor timed out (SIMPLIFY_IMPROVEMENTS.md, lesson
5). Six such counters were found by hand in v0.6937, each by diffing a poisoned
process's data symbols against a clean one's.

THE FIX is one line at init: tc_register_unwind_counter(&counter). The
TimeConstrained frame saves every registered counter before its body and
restores it after an unwind.

WHAT THIS READS. Every C file under src/ (src/external/ excepted), comments and
strings blanked. A *nesting counter* is an integer variable that the file both
raises and lowers: `x++` / `++x` / `x += k` together with `x--` / `--x` /
`x -= k`. Each one must be

  * registered: its address reaches tc_register_unwind_counter, directly
    (`&x`, also through a one-line `#define alias x`) or through an accessor
    `int* f(void) { return &x; }` whose call is registered; or
  * restored by the TimeConstrained frame itself (TC_SELF, below); or
  * EXEMPT, with a one-line reason: a counter that cannot be live across a
    deadline check (a purely local walk, a loop index, a statistics tally).

Assert-empty: a new unregistered counter fails the gate; an EXEMPT entry that
no longer names a counter fails it too, so the list cannot rot.

Usage:  python3 tools/check_tc_unwind_counters.py      (exit 1 on a finding)
        make check-tc-unwind
"""

import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "src")

# Restored by tc_run_guarded_mode through a dedicated save/restore (not the
# registry): keyed `relpath:name`.
TC_SELF = {
    "src/message.c:g_msg_suppress_depth": "mth_msg_suppress_depth_save, restored by the TC frame",
    "src/message.c:g_ifun_suppress_depth": "mth_msg_ifun_suppress_depth_save, restored by the TC frame",
    "src/memacct.c:g_mc_depth": "cf_depth / cf_unwind_to, restored by the TC frame",
    "src/modular.c:block_depth": "mth_block_depth_save, drained by the TC frame",
    "src/memacct.c:g_mem_frames": "cf_unwind_to recounts it with g_mc_depth",
    "src/core.c:tc_async_deferred": "saved_defer, restored by the TC frame",
    "src/eval.c:eval_recursion_depth": "eval_reset_recursion_depth in the TC frame's unwind",
    "src/print.c:g_ncap": "mth_print_mark / mth_print_unwind (closes the open captures)",
    "src/print.c:g_format_depth": "mth_print_mark / mth_print_unwind",
    "src/print.c:g_fullform_depth": "mth_print_mark / mth_print_unwind",
    "src/print.c:g_inputform_depth": "mth_print_mark / mth_print_unwind",
    "src/print.c:g_held_pattern_depth": "mth_print_mark / mth_print_unwind",
}

# Counters that cannot be live across a deadline check, or that must NOT be
# restored. Keyed `relpath:name`; every entry needs its reason.
EXEMPT = {
    "src/eval.c:g_eval_ovf_poisoned":
        "container length (the poisoned-head list), not a nesting counter: restoring it would desynchronise it from its array",
    "src/options_builtin.c:g_opt_track_n":
        "container length (the SetOptions snapshot table), not a nesting counter: restoring it would desynchronise it from its array",
    "src/alg_curves/ac_cache.c:g_cache_n":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/poly/ratfun.c:g_rf_kernels":
        "registered through its accessor ratfun_kernels_counter() in src/rat.c (rat_init)",
    "src/poly/ratfun.c:g_rf_force_factored":
        "registered through its accessor ratfun_force_factored_counter() in src/rat.c (rat_init)",
    "src/calculus/dsolve_common.c:ds_stash_n":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/expr.c:g_expr_pool_size":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/files.c:g_dir_count":
        "the $DirectoryStack length; SetDirectory/ResetDirectory pairs are user-visible state",
    "src/linkedlist.c:g_ll_dying_n":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/match.c:g_env_pool_len":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/message.c:g_off_n":
        "the Off[] list length; user-visible state, not a nesting counter",
    "src/message.c:g_held_n":
        "container length (the held-message records), not a nesting counter: the hold depth g_hold_depth is the registered counter, and mth_msg_hold_begin at depth 0 drops records an unwound region left",
    "src/strings/regex/regex_common.c:g_rules_cache_n":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/symtab.c:symtab_nodes":
        "symbol-table population count, not a nesting counter",
    "src/symtab.c:symtab_format_value_count":
        "rule population count, not a nesting counter",
    "src/symtab.c:symtab_n_value_count":
        "rule population count, not a nesting counter",
    "src/symtab.c:symtab_up_value_count":
        "rule population count, not a nesting counter",
    "src/term/term_slash.c:g_n":
        "container length, not a nesting counter: restoring it would desynchronise it from its array",
    "src/term/term_status.c:g_nest":
        "the REPL status line's begin/end bracket, outside every TimeConstrained",
    "src/loadmodule.c:lm_depth_raw":
        "deliberately NOT restored: compared with the registered lm_depth to detect an interrupted module read",
    "src/times.c:checking":
        "MATHILDA_TIMES_FAST_CHECK debug self-check guard (function-local)",
}

INT_TYPES = (r"(?:unsigned\s+int|unsigned\s+long|unsigned|long\s+long|long|int|"
             r"size_t|int64_t|int32_t|uint32_t|uint64_t|sig_atomic_t|_Bool|bool)")
# Static storage only: a file-scope object (declared at column 0) or a
# function-local `static`. An automatic variable dies with its frame.
DECL_RE = re.compile(
    r"^(?:[ \t]+static\s+|(?:static\s+|extern\s+)?)(?:volatile\s+)?"
    + INT_TYPES + r"(?:\s+volatile)?\s+([A-Za-z_]\w*(?:\s*=\s*[^,;()\n]+)?"
    r"(?:\s*,\s*[A-Za-z_]\w*(?:\s*=\s*[^,;()\n]+)?)*)\s*;",
    re.M)


TOKEN_RE = re.compile(r'/\*.*?\*/|//[^\n]*|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\'', re.S)


UP_RE = re.compile(r"(?<![\w.>])([A-Za-z_]\w*)\s*\+\+|\+\+\s*([A-Za-z_]\w*)|(?<![\w.>])([A-Za-z_]\w*)\s*\+=")
DOWN_RE = re.compile(r"(?<![\w.>])([A-Za-z_]\w*)\s*--|--\s*([A-Za-z_]\w*)|(?<![\w.>])([A-Za-z_]\w*)\s*-=")


def blank_comments_and_strings(text):
    """Replace comments and string/char literals by spaces (newlines kept)."""
    return TOKEN_RE.sub(lambda m: re.sub(r"[^\n]", " ", m.group(0)), text)


def sources():
    for dp, dn, fn in os.walk(SRC):
        dn[:] = [d for d in dn if d != "external"]
        for f in fn:
            if f.endswith((".c", ".h")):
                p = os.path.join(dp, f)
                yield os.path.relpath(p, ROOT), blank_comments_and_strings(
                    open(p, encoding="utf-8", errors="replace").read())


def main():
    files = dict(sources())
    alias = {}                      # macro alias -> real name (one-line #define)
    for rel, txt in files.items():
        for m in re.finditer(r"^[ \t]*#\s*define\s+([A-Za-z_]\w*)\s+([A-Za-z_]\w*)\s*$", txt, re.M):
            alias[m.group(1)] = m.group(2)

    def real(name):
        seen = set()
        while name in alias and name not in seen:
            seen.add(name)
            name = alias[name]
        return name

    alltext = "\n".join(files.values())
    registered = set()
    accessors = {}                  # accessor function -> counter name
    for rel, txt in files.items():
        for m in re.finditer(r"\b([A-Za-z_]\w*)\s*\(\s*void\s*\)\s*\{\s*return\s*&\s*([A-Za-z_]\w*)\s*;\s*\}", txt):
            accessors[m.group(1)] = real(m.group(2))
    for m in re.finditer(r"tc_register_unwind_counter\s*\(\s*&\s*([A-Za-z_]\w*)\s*\)", alltext):
        registered.add(real(m.group(1)))
    for m in re.finditer(r"tc_register_unwind_counter\s*\(\s*([A-Za-z_]\w*)\s*\(\s*\)\s*\)", alltext):
        if m.group(1) in accessors:
            registered.add(accessors[m.group(1)])

    findings, seen_keys = [], set()
    for rel, txt in sorted(files.items()):
        if not rel.endswith(".c"):
            continue
        names = set()
        for m in DECL_RE.finditer(txt):
            for part in m.group(1).split(","):
                nm = part.split("=")[0].strip()
                if re.fullmatch(r"[A-Za-z_]\w*", nm):
                    names.add(nm)
        # names used through an alias defined in this file
        local_alias = {m.group(1): m.group(2) for m in re.finditer(
            r"^[ \t]*#\s*define\s+([A-Za-z_]\w*)\s+([A-Za-z_]\w*)\s*$", txt, re.M)}
        ups, downs = set(), set()
        for m in UP_RE.finditer(txt):
            ups.add(m.group(1) or m.group(2) or m.group(3))
        for m in DOWN_RE.finditer(txt):
            downs.add(m.group(1) or m.group(2) or m.group(3))
        for nm in sorted(names):
            spell = {nm} | {a for a, b in local_alias.items() if b == nm}
            if not (spell & ups and spell & downs):
                continue
            key = f"{rel}:{nm}"
            seen_keys.add(key)
            if real(nm) in registered or key in TC_SELF or key in EXEMPT:
                continue
            line = txt[:txt.find(nm)].count("\n") + 1
            findings.append(f"{rel}:{line}: nesting counter `{nm}` is not registered "
                            f"with tc_register_unwind_counter")

    stale = [k for k in list(EXEMPT) + list(TC_SELF) if k not in seen_keys]
    for k in stale:
        findings.append(f"stale entry (no longer a nesting counter): {k}")

    if findings:
        print("check-tc-unwind: %d finding(s)" % len(findings))
        for f in findings:
            print("  " + f)
        print("\nFix: call tc_register_unwind_counter(&counter) once at the module's init\n"
              "(a timeout siglongjmp skips the decrement and leaves it raised for the\n"
              "session), or add the counter to EXEMPT in tools/check_tc_unwind_counters.py\n"
              "with a one-line reason why it cannot be live across a deadline check.")
        return 1
    print("check-tc-unwind: OK (%d registered counters)" % len(registered))
    return 0


if __name__ == "__main__":
    sys.exit(main())
