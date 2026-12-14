#ifndef LOADMODULE_H
#define LOADMODULE_H

#include <stddef.h>   /* size_t */
#include "expr.h"

/*
 * loadmodule.{c,h} -- runtime loading of Mathilda (.m) source modules.
 *
 * The kernel keeps performance-sensitive primitives in C and higher-level
 * mathematical identities as Mathilda-language rewrite rules in .m files.
 * This module is the bridge: it reads a .m file, parses and evaluates every
 * expression in it, and -- crucially -- locates internal modules robustly no
 * matter what working directory the process was started from (the REPL runs
 * from the repo root; the CMake test binaries run from tests/build/).
 *
 * It generalises the ad-hoc three-path fallback previously hard-coded for the
 * CRC integral tables (see src/calculus/integrate.c) into a single reusable
 * mechanism that both the C side (core_init) and the Mathilda side
 * (LoadModule["..."]) can call.
 */

/*
 * Read, parse, and evaluate every expression in the file at `path`.
 *
 * On success returns the value of the last evaluated expression (caller owns
 * it; it is `Null` for an empty file) and sets *opened to 1.
 * If the file cannot be opened, returns NULL and sets *opened to 0.
 * `opened` may be NULL if the caller does not care to distinguish.
 */
Expr* mathilda_run_file(const char* path, int* opened);

/*
 * $InputFileName: the absolute path of the file currently being read (a -file
 * script, a Get[] or an internal module load), "" otherwise.  A reader brackets
 * its loop with these: enter sets $InputFileName to `path` made absolute and
 * returns the previous value (owned by the caller); leave restores it and frees
 * it.  The pair nests, so a Get inside a script sees the inner file and the
 * script sees its own path again afterwards.
 */
Expr* mth_input_file_enter(const char* path);
void  mth_input_file_leave(Expr* prev);

/*
 * As mth_input_file_enter, also swapping System`Private`$InputFileName (always:
 * both forms) and, when `given` is non-NULL, $Input -- the file name as the
 * caller of Get spelled it (the reference: Get["inner.m"] reads with
 * $Input = "inner.m").  The returned token is opaque; pass it to
 * mth_input_file_leave.  mth_input_file_vars_init sets all three to "".
 */
Expr* mth_input_file_enter_as(const char* path, const char* given);
void  mth_input_file_vars_init(void);

/* mathilda_run_file, with $Input set to `given` (NULL: left as it is). */
Expr* mathilda_run_file_as(const char* path, const char* given, int* opened);

/*
 * Resolve the internal module named by `relpath` (e.g. "simp/FullSimplify.m",
 * relative to the source tree's src/internal directory) to a readable file on
 * disk, writing the located path into `out` (a buffer of `outsz` bytes).
 * Returns 1 and fills `out` if found, 0 (leaving `out` untouched) otherwise.
 *
 * Resolution is independent of the current working directory so a relocated or
 * installed binary still finds its bundled modules. It tries, in order:
 *   1. $MATHILDA_HOME/<relpath>                     (env var -> src/internal)
 *      $MATHILDA_HOME/internal/<relpath>            (env var -> src, issue #96)
 *   2. <exe_dir>/src/internal/<relpath>             (binary carries the tree)
 *   3. <exe_dir>/../share/mathilda/internal/<...>   (installed layout)
 *   4. MATHILDA_PREFIX/share/mathilda/internal/<..> (compile-time, if defined)
 *   5. {., .., ../.., ../../..}/src/internal/<...>  (CWD ladder: repo root,
 *                                                    tests/, tests/build/, …)
 * The first candidate that opens wins; its base directory is cached so later
 * lookups skip the search.
 */
int mathilda_resolve_internal(const char* relpath, char* out, size_t outsz);

/*
 * Write the absolute top-level directory of the running Mathilda installation
 * (backs $InstallationDirectory) into `out`, with no trailing separator. It is
 * derived from the base directory that serves init.m: <root>/src/internal/ ->
 * <root> (source tree), <prefix>/share/mathilda/internal/ -> <prefix>
 * (installed), <dir>/internal/ -> <dir>; else the executable's directory.
 * Returns 1 on success, 0 if nothing resolves or `out` is too small.
 */
int mathilda_installation_directory(char* out, size_t outsz);

/*
 * Locate (via mathilda_resolve_internal) and load the internal module named by
 * `relpath` exactly once. Repeat calls with the same `relpath` are no-ops (the
 * module is loaded only once, preventing duplicate rule registration). Returns
 * 1 if the module is loaded (now or previously), 0 if it could not be located
 * (a LoadModule::nofile diagnostic is printed to stderr in that case).
 */
int mathilda_load_module(const char* relpath);

/*
 * The generation a lazy loader's attempt-once flag is keyed on: it moves on
 * with symtab_generation() AND whenever a module read was interrupted (an
 * abort or a timeout jump in the middle of the file), so a loader whose read
 * was cut short loads again instead of trusting a half-defined module.  A read
 * cut short is never marked loaded; mathilda_load_module returns 1 for it (the
 * file exists; the abort itself propagates).
 */
unsigned mathilda_module_generation(void);

/* The number of mathilda_load_module reads in progress (restored when a
 * TimeConstrained unwind abandons one): > 0 while the kernel is reading one
 * of its own modules, which is what makes a BeginPackage a kernel package
 * (context.c). */
int mathilda_module_depth(void);

/*
 * The attempt state of one lazy loader (a stage that reads its .m package on
 * first use).  Zero-initialised static storage is the "never tried" state.
 *
 *   if (mathilda_lazy_due(&st)) ok = mathilda_lazy_load_module(&st, "X.m");
 *
 * The rule: a read that ran to its end is not repeated while symtab_generation()
 * is unchanged -- even when ANOTHER module's read was interrupted in the
 * meantime, which moves mathilda_module_generation() on (re-reading a finished,
 * Protected table fails on every definition).  A read that found no file is
 * retried once mathilda_module_generation() moves.  A read cut short (abort or
 * timeout jump) is never recorded, so the next call reads the file again.
 * A loader that reads with mathilda_run_file itself calls mathilda_lazy_record
 * after a read that was not interrupted.
 */
typedef struct {
    int      attempted;   /* an attempt has been recorded                  */
    unsigned gen;         /* mathilda_module_generation() at that attempt  */
    int      complete;    /* that attempt read the whole file              */
    unsigned symgen;      /* symtab_generation() at that attempt           */
} MthLazyLoad;

/* Nonzero when the loader should (re)read its module now. */
int  mathilda_lazy_due(const MthLazyLoad* st);
/* Record an attempt that was not interrupted; complete = the file was read. */
void mathilda_lazy_record(MthLazyLoad* st, int complete);
/* mathilda_load_module(relpath), recording the attempt by the rule above.
 * Returns mathilda_load_module's value. */
int  mathilda_lazy_load_module(MthLazyLoad* st, const char* relpath);

/*
 * Lazily loaded package contexts.  A package that reads its .m files on first
 * use (Trager`, Bronstein`: src/calculus/integrate.c) registers its context and
 * loader here; Names (and so ?Ctx`*, which is Names underneath) calls
 * mathilda_lazy_context_touch with its pattern first, so listing such a context
 * in a fresh session loads the package and shows its functions, instead of the
 * few symbols registered in C at startup.  The loader runs at most once at a
 * time (a re-entrancy guard: the package's own Names calls while it loads).
 */
typedef void (*MthLazyCtxLoader)(void);
void mathilda_lazy_context_register(const char* ctx, MthLazyCtxLoader loader);
/* Run the loader of the registered context the string pattern names (its text
 * up to the first wildcard starts with that context), if any. */
void mathilda_lazy_context_touch(const char* pattern);

/* Builtin: LoadModule["relpath"] -> True (loaded) or False (not found). */
Expr* builtin_loadmodule(Expr* res);

/* Register the LoadModule builtin and its attributes. */
void loadmodule_init(void);

#endif /* LOADMODULE_H */
