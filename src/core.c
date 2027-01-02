/* On POSIX, TimeConstrained uses sigaction / sigsetjmp / siglongjmp / setitimer
 * (the async-preemption layer), none of which are in C99.  These feature-test
 * macros expose them under glibc's -std=c99; Darwin exposes them implicitly.
 * Must come before the first #include.  Native Windows (MinGW) has none of
 * those symbols -- the whole signal/itimer layer is #ifndef _WIN32 and
 * TimeConstrained there runs cooperative-only (see the section header below);
 * the macros are harmless on MinGW, so they stay unconditional. */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include "notation.h"
#include "settings.h"
#include "pvec_ops.h"
#include "core.h"
#include "nd_gate.h"
#include "linkedlist.h"
#include "default_helper.h"   /* builtin_default */
#include "linkedlist_seq.h"   /* LLSeq: ComposeList over a LinkedList */
#include "ds_ops.h"
#include "poly/solvepoly.h"   /* roots-of-unity counter for the TC unwind registry */
#include "assoc_struct.h" /* association atomicity: AtomQ/Depth/LeafCount/Level */
#include "symtab.h"
#include "eval.h"
#include "memacct.h"   /* MemoryConstrained: accounting, frames, the builtin */
#include "checked_alloc.h" /* mth_nomem_message: an exhausted GMP allocation */
#include <stdarg.h>    /* tc_flint_throw: the FLINT exception hook */
#include "message.h"    /* message_init(): Quiet / Check / Message */
#include "dialog.h"     /* dialog_init(): Dialog */
#include "frontend.h"   /* frontend_init(): SlashCommand, Monitor */
#include "permutations.h" /* permutations_init(): Cycles, PermutationGroup */
#include "tc_unwind_safe.h" /* may the SIGPROF handler unwind here? */
#include "stack_guard.h"
#include "parse.h"
#include "arithmetic.h"
#include "numbertheory.h"
#include "gamma.h"
#include "beta.h"
#include "erf.h"
#include "erfc.h"
#include "erfi.h"
#include "expintegralei.h"
#include "expintegrale.h"
#include "struveh.h"
#include "struvel.h"
#include "angerweber.h"
#include "kelvin.h"
#include "logintegral.h"
#include "sinintegral.h"
#include "cosintegral.h"
#include "sinhintegral.h"
#include "coshintegral.h"
#include "fresnel.h"
#include "elliptic.h"
#include "sinc.h"
#include "sf_extra.h"
#include "surd.h"
#include "hash_digest.h"   /* Hash[s, "SHA256", ...] digests */
#include "riemannr.h"
#include "kroneckerdelta.h"
#include "inverf.h"
#include "inverfc.h"
#include "invgammareg.h"
#include "gammaregularized.h"
#include "invbetareg.h"
#include "loggamma.h"
#include "polygamma.h"
#include "harmonicnumber.h"
#include "pochhammer.h"
#include "eulergamma.h"
#include "zeta.h"
#include "hurwitzzeta.h"
#include "stieltjesgamma.h"
#include "carlsonrf.h"
#include "jacobizeta.h"
#include "bernoullib.h"
#include "eulere.h"
#include "polylog.h"
#include "lerchphi.h"
#include "dirichlet_character.h"
#include "dirichlet_l.h"
#include "root_trans.h"
#include "productlog.h"
#include "legendre.h"
#include "chebyshev_t.h"
#include "chebyshev_u.h"
#include "laguerre_l.h"
#include "jacobi_p.h"
#include "riemann_siegel.h"
#include "hermite_h.h"
#include "whittaker.h"
#include "parabolic_cylinder.h"
#include "gegenbauer.h"
#include "jacobi_elliptic.h"
#include "hankel_spherical.h"
#include "elliptic_theta.h"
#include "weierstrass.h"
#include "betaregularized.h"
#include "appell.h"
#include "mathieu.h"
#include "hypergeometricu.h"
#include "airyai.h"
#include "airybi.h"
#include "bessel.h"
#include "comparisons.h"
#include "boolean.h"
#include "logic.h"
#include "funcutil.h"
#include "names.h"
#include "quit.h"
#include "list.h"
#include "assoc.h"
#include "ndarray.h"
#include "sparse/sparse.h"
#include "ndinteger.h"
#include "pack.h"
#include "ndstruct.h"
#include "replace.h"
#include "patterns.h"
#include "cond.h"
#include "iter.h"
#include "complex.h"
#include "complex_expand.h"
#include "trig.h"
#include "hyperbolic.h"
#include "logexp.h"
#include "piecewise.h"
#include "int.h"
#include "bitwise.h"
#include "real.h"
#include "interval.h"
#include "attr.h"
#include "purefunc.h"
#include "modular.h"
#include "sort.h"
#include "stats.h"
#include "partitions.h"
#include "fit.h"
#include "find_fit.h"
#include "info.h"
#include "meminfo.h"
#include "parallel.h"
#include "image.h"
#include "imageio.h"
#include "imagecompose.h"
#include "imagethin.h"
#include "imagecolor.h"
#include "expand.h"
#include "expand_power.h"
#include "poly.h"
#include "rat.h"
#include "facint.h"
#include "fibonacci.h"
#include "lucas.h"
#include "facpoly.h"
#include "flint_bridge.h"
#ifdef USE_FLINT
#include <flint/flint.h>   /* __flint_set_memory_functions — guarded allocators */
#endif
#include "solve.h"
#include "reduce.h"
#include "findroot.h"
#include "datetime.h"
#include "linalg.h"
#include "pca.h"        /* src/ml */
#include "readwrite.h"
#include "loadmodule.h"
#include "files.h"
#include "io/process.h"
#include "part.h"
#include "plus.h"
#include "times.h"
#include "infinity_rules.h"   /* infinity_pole_depth_counter */
#include "power.h"
#include "funcprog.h"
#include "sowreap.h"
#include "match.h"
#include "trig_canon.h"     /* trig_canon_suppress_counter */
#include "flint_num_bridge.h"   /* flint_cert_binding_clear (timeout unwind) */
#include "print.h"
#include "boxes.h"
#include "options.h"   /* options_is_option_arg, options_find */
#include "print_fortran.h"
#include "print_lean.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <signal.h>        /* sig_atomic_t (C89); sigaction/SIGPROF are guarded below */
#ifdef MATHILDA_THREADS
#include <pthread.h>       /* tc_on_main_thread: workers never take the timeout jump */
#endif
#include <setjmp.h>
#ifndef _WIN32
#include <sys/time.h>      /* setitimer / getitimer / ITIMER_PROF -- POSIX, absent on MinGW */
#endif
#include <time.h>
#include "mtime.h"         /* mth_mono_seconds: the portable monotonic clock */
#include <float.h>
#include <limits.h>   /* CHAR_BIT, for $SystemWordLength */
#include <inttypes.h>  /* PRIu64 / PRIx64 for Hash string formats */
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include "rat.h"
#include "parfrac.h"
#include "contfrac.h"
#include "geometry.h"
#include "wavelets.h"
#include "random.h"
#include "picostrings.h"
#include "series.h"
#include "deriv.h"
#include "limit.h"
#include "context.h"
#include "numeric.h"
#include "mth_machine_mod.h"   /* the one machine Mod (scalar/ND/VM) */
#include "precision.h"
#include "rationalize.h"
#include "numeric.h"
#include "flint_qqbar.h"
#include "linsolve.h"
#include "common.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "repl_hooks.h"
#include "vectors.h"
#include "vectoranal.h"
#include "version.h"

/*
 * register_system_constant:
 * Helper for system_constants_init below — bind `name` to `value` as an
 * OwnValue, mark the symbol Protected, and free both helper Exprs. The
 * value is now owned by the symbol table.
 */
static void register_system_constant(const char* name, Expr* value) {
    Expr* sym = expr_new_symbol(name);
    symtab_add_own_value(name, sym, value);
    expr_free(sym);
    expr_free(value);
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
}

/*
 * $System / $SystemID values.
 *
 * Both describe the platform Mathilda was COMPILED for, not the machine it
 * happens to run on: binary compatibility (the property $SystemID promises) is
 * a property of the build. Detection is purely preprocessor-based, so it is
 * free at runtime and portable C99. $System is a space-separated description;
 * $SystemID is a short identifier using only alphanumerics and dashes.
 */
#if defined(__APPLE__)
#  if defined(__aarch64__) || defined(__arm64__)
#    define MTH_SYSTEM_STRING "Mac OS X ARM (64-bit)"
#    define MTH_SYSTEM_ID     "MacOSX-ARM64"
#  elif defined(__x86_64__)
#    define MTH_SYSTEM_STRING "Mac OS X x86 (64-bit)"
#    define MTH_SYSTEM_ID     "MacOSX-x86-64"
#  else
#    define MTH_SYSTEM_STRING "Mac OS X"
#    define MTH_SYSTEM_ID     "MacOSX"
#  endif
#elif defined(_WIN32)
#  if defined(_WIN64) && (defined(_M_ARM64) || defined(__aarch64__))
#    define MTH_SYSTEM_STRING "Microsoft Windows ARM (64-bit)"
#    define MTH_SYSTEM_ID     "Windows-ARM64"
#  elif defined(_WIN64)
#    define MTH_SYSTEM_STRING "Microsoft Windows (64-bit)"
#    define MTH_SYSTEM_ID     "Windows-x86-64"
#  else
#    define MTH_SYSTEM_STRING "Microsoft Windows"
#    define MTH_SYSTEM_ID     "Windows"
#  endif
#elif defined(__linux__)
#  if defined(__x86_64__)
#    define MTH_SYSTEM_STRING "Linux x86 (64-bit)"
#    define MTH_SYSTEM_ID     "Linux-x86-64"
#  elif defined(__aarch64__)
#    define MTH_SYSTEM_STRING "Linux ARM (64-bit)"
#    define MTH_SYSTEM_ID     "Linux-ARM64"
#  elif defined(__arm__)
#    define MTH_SYSTEM_STRING "Linux ARM"
#    define MTH_SYSTEM_ID     "Linux-ARM"
#  else
#    define MTH_SYSTEM_STRING "Linux"
#    define MTH_SYSTEM_ID     "Linux"
#  endif
#else
#  define MTH_SYSTEM_STRING   "Unix"
#  define MTH_SYSTEM_ID       "Unix"
#endif

/*
 * system_constants_init:
 * Registers the read-only floating-point system constants:
 *   $MachinePrecision, $MachineEpsilon, $MinMachineNumber, $MaxMachineNumber,
 *   $MaxNumber, $MinNumber
 *
 * Values are derived from the platform's <float.h> macros (and MPFR's
 * current exponent range, when USE_MPFR is enabled) rather than hard-coded,
 * so they reflect the actual representation Mathilda was compiled against.
 */
static void system_constants_init(void) {
    /* Machine-precision quantities — exact IEEE 754 limits of the local
     * double type. */
    register_system_constant("$MachinePrecision", expr_new_real(NUMERIC_MACHINE_PRECISION_DIGITS));
    /* $MaxExtraPrecision bounds the auto-precision a numeric search (e.g.
     * FindIntegerNullVector) may add beyond $MachinePrecision.  Unlike the
     * other constants it is user-settable, so it is NOT marked Protected. */
    {
        Expr* sym = expr_new_symbol(SYM_DollarMaxExtraPrecision);
        Expr* val = expr_new_real(50.0);
        symtab_add_own_value("$MaxExtraPrecision", sym, val);
        expr_free(sym);
        expr_free(val);
    }
    symtab_set_docstring("$MaxExtraPrecision",
        "$MaxExtraPrecision\n"
        "\tgives the maximum number of extra digits of precision N[expr, p] may use\n"
        "\tbeyond p when the evaluation cancels (default 50). Infinity means no limit\n"
        "\tbeyond an internal cap of 100000 digits. N::meprec reports reaching it.");
    /* $MinPrecision / $MaxPrecision bound the precision of every arbitrary-
     * precision number (numeric.c: the MPFR constructors clamp to them), and
     * are user-settable (assignments validated in apply_assignment). */
    {
        Expr* sym = expr_new_symbol(SYM_DollarMinPrecision);
        Expr* val = expr_new_integer(0);
        symtab_add_own_value("$MinPrecision", sym, val);
        expr_free(sym); expr_free(val);
        sym = expr_new_symbol(SYM_DollarMaxPrecision);
        val = expr_new_symbol(SYM_Infinity);
        symtab_add_own_value("$MaxPrecision", sym, val);
        expr_free(sym); expr_free(val);
    }
    symtab_set_docstring("$MinPrecision",
        "$MinPrecision\n"
        "\tgives the minimum number of digits of precision allowed in an\n"
        "\tarbitrary-precision number (default 0, no minimum). Every arbitrary-\n"
        "\tprecision number -- a literal, the result of arithmetic, a function or N\n"
        "\t-- carries at least this precision; machine numbers are not affected.\n"
        "\tN[x, p] or SetPrecision[x, p] with p below it uses $MinPrecision (::precsm).\n"
        "\tMust be a real number >= 0 and <= $MaxPrecision. Block[{$MinPrecision =\n"
        "\t$MaxPrecision = p}, ...] makes every arbitrary-precision number p digits.");
    symtab_set_docstring("$MaxPrecision",
        "$MaxPrecision\n"
        "\tgives the maximum number of digits of precision allowed in an\n"
        "\tarbitrary-precision number (default Infinity, no maximum). Every\n"
        "\tarbitrary-precision number -- a literal, the result of arithmetic, a\n"
        "\tfunction or N, including N's internal extra precision -- carries at most\n"
        "\tthis precision; machine numbers are not affected. N[x, p] or\n"
        "\tSetPrecision[x, p] with p above it uses $MaxPrecision (::preclg).\n"
        "\tMust be a positive real number or Infinity, and >= $MinPrecision.");
    symtab_set_docstring("Overflow",
        "Overflow[]\n"
        "\trepresents a number too large to represent: past the exponent range of\n"
        "\tarbitrary-precision numbers (a machine result that only overflows a double\n"
        "\tis kept at machine precision with a wider exponent instead). Emitted with\n"
        "\tGeneral::ovfl. It has no sign: -Overflow[] is Overflow[], a numeric factor or\n"
        "\tterm is absorbed, and Sign[Overflow[]] stays unevaluated.");
    symtab_set_docstring("Underflow",
        "Underflow[]\n"
        "\trepresents a nonzero number too small to represent: below the exponent\n"
        "\trange of arbitrary-precision numbers (Exp[-10.^10]; a machine result that\n"
        "\tonly underflows a double is kept at machine precision with a wider\n"
        "\texponent instead). Emitted with General::unfl; -Underflow[] for a\n"
        "\tnegative one. It is not 0: arithmetic on it stays symbolic.");
    register_system_constant("$MachineEpsilon",   expr_new_real(DBL_EPSILON));
    register_system_constant("$MinMachineNumber", expr_new_real(DBL_MIN));
    register_system_constant("$MaxMachineNumber", expr_new_real(DBL_MAX));

    /* $MaxNumber / $MinNumber describe the arbitrary-precision range. With
     * MPFR available we walk one step in from the current emax/emin bounds
     * at machine precision (~53 bits). Without MPFR there is no arb-prec
     * representation, so the values collapse onto the machine extrema. */
#ifdef USE_MPFR
    {
        mpfr_prec_t bits = (mpfr_prec_t)DBL_MANT_DIG;
        mpfr_t maxv, minv;
        mpfr_init2(maxv, bits);
        mpfr_set_inf(maxv, +1);
        mpfr_nextbelow(maxv);  /* largest finite value at this precision */
        register_system_constant("$MaxNumber", expr_new_mpfr_move(maxv));

        mpfr_init2(minv, bits);
        mpfr_set_zero(minv, +1);
        mpfr_nextabove(minv);  /* smallest positive finite value */
        register_system_constant("$MinNumber", expr_new_mpfr_move(minv));
    }
#else
    register_system_constant("$MaxNumber", expr_new_real(DBL_MAX));
    register_system_constant("$MinNumber", expr_new_real(DBL_MIN));
#endif

    /* Release identity. $VersionNumber is the single source of truth (a Real);
     * $Version is the descriptive string assembled at compile time in
     * version.c, listing Mathilda's version and every library it links. Both
     * are read-only (Protected via register_system_constant). */
    register_system_constant("$Version", expr_new_string(mathilda_version()));
    register_system_constant("$VersionNumber", expr_new_real(MATHILDA_VERSION_NUMBER));
    /* Platform identity (compile-time; see MTH_SYSTEM_STRING above). */
    register_system_constant("$System",   expr_new_string(MTH_SYSTEM_STRING));
    register_system_constant("$SystemID", expr_new_string(MTH_SYSTEM_ID));
    /* Bits in a memory reference pointer: 64 on every current target, 32 on
     * a 32-bit build.  CHAR_BIT * sizeof(void*) is exact and portable. */
    register_system_constant("$SystemWordLength",
                             expr_new_integer((int64_t)(CHAR_BIT * sizeof(void*))));
    symtab_set_docstring("$SystemWordLength",
        "$SystemWordLength\n\tgives the effective number of bits in raw machine words on the computer "
        "system where Mathilda is running -- the length of a memory reference pointer, 32 or 64 on "
        "current systems.");
    symtab_set_docstring("$System",
        "$System\n\tis a string describing the type of computer system on which Mathilda is being run, "
        "as words separated by spaces, e.g. \"Mac OS X ARM (64-bit)\", \"Linux x86 (64-bit)\" or "
        "\"Microsoft Windows (64-bit)\". $SystemID gives a more succinct version of the same information.");
    symtab_set_docstring("$SystemID",
        "$SystemID\n\tis a short string, of alphanumerics and dashes only, that identifies the type of "
        "computer system on which Mathilda is being run, e.g. \"MacOSX-ARM64\", \"Linux-x86-64\" or "
        "\"Windows-x86-64\". Systems with the same $SystemID are binary compatible, so the same external "
        "programs and .mx files can be used; it names directories generated by DumpSave.");

    /* $TimeUnit -- the minimum time interval the system records, in seconds.
     * Tied to the resolution of the clock()-based timers (Timing/TimeUsed),
     * which is CLOCKS_PER_SEC ticks per second. Also the granularity Pause
     * documents itself against. */
    register_system_constant("$TimeUnit", expr_new_real(1.0 / (double)CLOCKS_PER_SEC));
    /* Session environment.  Mathilda is a single kernel with no notebook front
     * end, no cloud, and no parallel subkernels, so these hold the values a
     * standalone kernel reports.  Packages test them to choose code paths
     * (e.g. serial versus parallel evaluation when $KernelCount is 0). */
    register_system_constant("$Notebooks", expr_new_symbol(SYM_False));
    register_system_constant("$FrontEnd", expr_new_symbol(SYM_Null));
    register_system_constant("$CloudEvaluation", expr_new_symbol(SYM_False));
    register_system_constant("$KernelID", expr_new_integer(0));
    register_system_constant("$KernelCount", expr_new_integer(0));
    symtab_set_docstring("$Notebooks",
        "$Notebooks\n\tis True if a notebook front end is in use; always False in Mathilda.");
    symtab_set_docstring("$FrontEnd",
        "$FrontEnd\n\tis the front end currently in use; Null when there is none, as in Mathilda.");
    symtab_set_docstring("$CloudEvaluation",
        "$CloudEvaluation\n\tis True if the evaluation is happening in a cloud kernel; always False in Mathilda.");
    symtab_set_docstring("$KernelID",
        "$KernelID\n\tgives the ID of the current kernel among parallel subkernels; 0 for the main kernel.");
    symtab_set_docstring("$KernelCount",
        "$KernelCount\n\tgives the number of running parallel subkernels; always 0 in Mathilda, "
        "so parallel functions evaluate serially.");
    symtab_set_docstring("$Version",
        "$Version\n\tgives a string describing the version of Mathilda, "
        "including the versions of the libraries it was built against.");
    symtab_set_docstring("$VersionNumber",
        "$VersionNumber\n\tgives the Mathilda version number as a real number.");
}

static Expr* builtin_timeconstrained_remaining(Expr* res);   /* defined with the TimeConstrained deadline state */
#ifndef _WIN32
static void tc_install_stack_backstop(void);   /* with the fault frames below */
#endif

void core_init(void) {
    /* Route GMP/MPFR allocation through the guarded wrappers before anything
     * else can allocate a bignum, so TimeConstrained's async abort can never
     * unwind out of a held libmalloc lock (see tc_install_alloc_guard). */
    tc_install_alloc_guard();
    tc_unwind_safe_init();
    mth_stack_guard_init();
#ifndef _WIN32
    tc_install_stack_backstop();
#endif
    /* The arithmetic-warning probe mute (arith_warnings_mute_push/pop) is a
     * nesting counter like any other: a timeout unwinding out of a muted probe
     * (Limit, Integrate's stages) would skip the pop and silence Power::infy /
     * Infinity::indet -- and hide them from Check[] -- for the whole session. */
    tc_register_unwind_counter(&g_arith_warnings_muted);
    /* Cache canonical pointers for well-known symbol names. Doing this
     * before any other init step guarantees every later expr_new_symbol
     * with one of these names returns the same pointer the SYM_*
     * constants hold, so eval-time pointer comparisons are valid. */
    sym_names_init();
    /* Context system must come first: the parser calls context_resolve_name
     * on every identifier, including those produced while loading init.m. */
    context_init();
    /* Seed user-visible system variables ($RecursionLimit, ...) early so
     * any subsequent init step that triggers evaluation can already see
     * them. */
    eval_init();
    message_init();          /* Quiet / Check / Message */
    system_constants_init();
    repl_hooks_init();
    dialog_init();           /* Dialog, DialogSymbols, DialogProlog, $IgnoreEOF */
    frontend_init();         /* SlashCommand, Monitor */
    parfrac_init();
    contfrac_init();
    modular_init();
    geometry_init();
    wavelets_init();
    symtab_add_builtin("AtomQ", builtin_atomq);
    symtab_add_builtin("Identity", builtin_identity);
    symtab_get_def("Identity")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("InverseFunction", builtin_inverse_function);
    symtab_get_def("InverseFunction")->attributes |= ATTR_NHOLDALL | ATTR_PROTECTED;
    /* C[i]: the default head for generated constants and parameters
     * (DSolve, Solve, Reduce; GeneratedParameters -> C).  NHoldAll keeps
     * N[...] from turning the index into a Real -- N[C[1]] is C[1], not
     * C[1.0], so a later /. C[1] -> v still finds it (issue #177). */
    symtab_get_def(SYM_C)->attributes |= ATTR_NHOLDALL | ATTR_PROTECTED;
    symtab_set_docstring(SYM_C,
        "C[i]\n"
        "  the default form for the i-th constant or parameter generated in a\n"
        "  result by DSolve, Solve, Reduce and related functions\n"
        "  (GeneratedParameters -> C).");
    symtab_add_builtin("Composition", builtin_composition);
    symtab_get_def("Composition")->attributes |= ATTR_FLAT | ATTR_ONEIDENTITY | ATTR_PROTECTED;
    symtab_add_builtin("RightComposition", builtin_right_composition);
    symtab_get_def("RightComposition")->attributes |= ATTR_FLAT | ATTR_ONEIDENTITY | ATTR_PROTECTED;
    symtab_add_builtin("ComposeList", builtin_compose_list);
    symtab_get_def("ComposeList")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Length", builtin_length);
    symtab_add_builtin("Dimensions", builtin_dimensions);
    symtab_add_builtin("Clear", builtin_clear);
    symtab_add_builtin("Unset", builtin_unset);
    symtab_add_builtin("ClearAll", builtin_clear_all);
    symtab_add_builtin("Default", builtin_default);   /* Default[Plus] = 0, ... */
    symtab_add_builtin("Remove", builtin_remove);
    symtab_add_builtin("Protect", builtin_protect);
    symtab_add_builtin("Unprotect", builtin_unprotect);
    symtab_add_builtin("Part", builtin_part);
    symtab_add_builtin("Extract", builtin_extract);
    symtab_add_builtin("Head", builtin_head);
    symtab_add_builtin("First", builtin_first);
    symtab_add_builtin("Last", builtin_last);
    symtab_add_builtin("Most", builtin_most);
    symtab_add_builtin("Rest", builtin_rest);

    symtab_get_def("Clear")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("Unset")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("ClearAll")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("Remove")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("Protect")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("Unprotect")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("Part")->attributes |= ATTR_NHOLDREST | ATTR_PROTECTED;
    symtab_get_def("Extract")->attributes |= ATTR_NHOLDREST | ATTR_PROTECTED;
    symtab_add_builtin("Insert", builtin_insert);
    symtab_add_builtin("Delete", builtin_delete);
    symtab_add_builtin("Append", builtin_append);
    symtab_add_builtin("Prepend", builtin_prepend);
    symtab_add_builtin("AppendTo", builtin_append_to);
    symtab_add_builtin("PrependTo", builtin_prepend_to);
    symtab_add_builtin("Increment", builtin_increment);
    symtab_add_builtin("Decrement", builtin_decrement);
    symtab_add_builtin("PreIncrement", builtin_preincrement);
    symtab_add_builtin("PreDecrement", builtin_predecrement);
    symtab_add_builtin("AddTo", builtin_addto);
    symtab_add_builtin("SubtractFrom", builtin_subtractfrom);
    symtab_add_builtin("TimesBy", builtin_timesby);
    symtab_add_builtin("DivideBy", builtin_divideby);
    symtab_get_def("Increment")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("Decrement")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("PreIncrement")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("PreDecrement")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("AddTo")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("SubtractFrom")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("TimesBy")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_get_def("DivideBy")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    memacct_init();   /* MemoryConstrained */
    symtab_add_builtin("TimeConstrained", builtin_time_constrained);
    symtab_get_def("TimeConstrained")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_add_builtin(SYM_CPUTimeConstrained, builtin_cpu_time_constrained);
    symtab_get_def(SYM_CPUTimeConstrained)->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring(SYM_CPUTimeConstrained,
        "Internal`CPUTimeConstrained[expr, t] evaluates expr, aborting it once it has "
        "used t seconds of process CPU time.\n"
        "Internal`CPUTimeConstrained[expr, t, failexpr] returns failexpr on abort.\n"
        "TimeConstrained on a CPU-time clock, for internal algorithm budgets: the "
        "work a budget allows does not depend on machine load, so neither does the "
        "answer.  Nests with TimeConstrained; the first budget to run out aborts.");
    symtab_add_builtin("Internal`TimeConstrainedRemaining", builtin_timeconstrained_remaining);
    symtab_get_def("Internal`TimeConstrainedRemaining")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`TimeConstrainedRemaining",
        "Internal`TimeConstrainedRemaining[] gives the seconds left before the first "
        "active TimeConstrained or Internal`CPUTimeConstrained deadline (0. once it "
        "has passed), or Infinity outside any.");
    symtab_add_builtin("Chop", builtin_chop);
    symtab_get_def("Chop")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Clip", builtin_clip);
    symtab_get_def("Clip")->attributes |= ATTR_NUMERICFUNCTION | ATTR_PROTECTED;
    symtab_add_builtin("Attributes", builtin_attributes);
    symtab_add_builtin("SetAttributes", builtin_set_attributes);
    symtab_add_builtin("OwnValues", builtin_own_values);
    symtab_add_builtin("DownValues", builtin_down_values);
    symtab_add_builtin("SubValues", builtin_sub_values);
    symtab_get_def("SubValues")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("SubValues",
        "SubValues[f]\n\tgives the list of transformation rules for f[x][y]-style\n"
        "\tcalls -- definitions whose left-hand side has a compound head with innermost\n"
        "\tsymbol f, such as f[x_][y_] := ... or f[a][b] = v.");
#if UP_VALUES
    symtab_add_builtin("UpValues", builtin_up_values);
#endif
    symtab_add_builtin("FormatValues", builtin_format_values);
    symtab_add_builtin("NValues", builtin_n_values);
    symtab_add_builtin("DefaultValues", builtin_default_values);
    symtab_add_builtin("Out", builtin_out);
    symtab_add_builtin("Plus", builtin_plus);
    symtab_add_builtin("Times", builtin_times);
    symtab_add_builtin("Divide", builtin_divide);
    symtab_add_builtin("Subtract", builtin_subtract);
    symtab_add_builtin("Complex", builtin_complex);
    symtab_add_builtin("Rational", builtin_rational);
    symtab_add_builtin("Power", builtin_power);
    symtab_add_builtin("Sqrt", builtin_sqrt);
    symtab_add_builtin("Apply", builtin_apply);
    symtab_add_builtin("Map", builtin_map);
    symtab_add_builtin("MapIndexed", builtin_mapindexed);
    symtab_get_def("MapIndexed")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("MapIndexed",
        "MapIndexed[f, expr]\n"
        "\tApplies f to the elements of expr, giving the part specification\n"
        "\tof each element as a second argument to f: {f[e1, {1}],\n"
        "\tf[e2, {2}], ...}.\n"
        "MapIndexed[f, expr, levelspec]\n"
        "\tApplies f to all parts of expr on the levels specified by\n"
        "\tlevelspec:\n"
        "\t  n            levels 1 through n\n"
        "\t  Infinity     levels 1 through Infinity\n"
        "\t  {n}          level n only\n"
        "\t  {n1, n2}     levels n1 through n2\n"
        "\tThe default is {1}. A positive level n consists of all parts\n"
        "\tspecified by n indices; a negative level -n consists of all parts\n"
        "\twith depth n, so level -1 is the atoms. Level 0 is the whole\n"
        "\texpression, whose position is {}.\n"
        "\tThe position handed to f is the one Part and Extract take, so\n"
        "\tExtract[expr, #2] is #1. Over an association the position of a\n"
        "\tvalue is {Key[k]}, and keys are preserved.\n"
        "\tWith Heads -> True the function is applied to heads as well, a\n"
        "\thead having index 0 in its position.\n"
        "\tMapIndexed always effectively constructs a complete new expression\n"
        "\tand then evaluates it.");
    symtab_add_builtin("MapThread", builtin_mapthread);
    symtab_get_def("MapThread")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("MapAll", builtin_map_all);
    symtab_add_builtin("MapAt", builtin_map_at);
    symtab_get_def("MapAt")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("MapAt",
        "MapAt[f, expr, n]\n"
        "\tapplies f to the element at position n in expr. Negative n counts from the end.\n"
        "MapAt[f, expr, {i, j, ...}]\n"
        "\tapplies f to the part of expr at position {i, j, ...}.\n"
        "MapAt[f, expr, {{i1, j1, ...}, {i2, j2, ...}, ...}]\n"
        "\tapplies f to the parts of expr at each of the listed positions.\n"
        "MapAt[f, pos]\n"
        "\tis the operator form: MapAt[f, pos][expr] == MapAt[f, expr, pos].\n"
        "\n"
        "Positions take the form Position returns, and may contain All or Span\n"
        "specifications; 0 targets the head. On an association a position is a\n"
        "key, Key[k], or a positional index over the entries, and f is applied\n"
        "to the value. Repeated positions apply f repeatedly. MapAt[f, expr, {}]\n"
        "is an empty list of positions and maps nothing, while {{}} is the\n"
        "position of expr itself. A position that does not exist leaves MapAt\n"
        "unevaluated.");
    symtab_add_builtin("Nest", builtin_nest);
    symtab_get_def("Nest")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Nest",
        "Nest[f, expr, n]\n"
        "\tgives an expression with f applied n times to expr.\n"
        "\n"
        "n must be a non-negative integer. Nest[f, expr, 0] returns expr. The\n"
        "function f may be a symbol or a pure function. Each iteration evaluates\n"
        "f applied to the current value before proceeding.");
    symtab_add_builtin("NestList", builtin_nestlist);
    symtab_get_def("NestList")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NestList",
        "NestList[f, expr, n]\n"
        "\tgives a list of the results of applying f to expr 0 through n times.\n"
        "\n"
        "The result is a list of length n+1 whose first element is expr and\n"
        "whose (k+1)-th element is f applied k times to expr. n must be a\n"
        "non-negative integer. f may be a symbol or a pure function; each\n"
        "intermediate application is evaluated before the next one.");
    symtab_add_builtin("NestWhile", builtin_nestwhile);
    symtab_get_def("NestWhile")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NestWhile",
        "NestWhile[f, expr, test]\n"
        "\tstarts with expr and repeatedly applies f while test still yields True.\n"
        "NestWhile[f, expr, test, m]\n"
        "\tsupplies the most recent m results as arguments to test.\n"
        "NestWhile[f, expr, test, All]\n"
        "\tsupplies all results so far as arguments to test.\n"
        "NestWhile[f, expr, test, {mmin, mmax}]\n"
        "\tdelays testing until at least mmin results exist, then passes up to mmax.\n"
        "NestWhile[f, expr, test, m, max]\n"
        "\tapplies f at most max times.\n"
        "NestWhile[f, expr, test, m, max, n]\n"
        "\tapplies f an additional n times after the loop terminates.\n"
        "NestWhile[f, expr, test, m, max, -n]\n"
        "\treturns the result found when f had been applied n fewer times.\n"
        "\n"
        "If test[expr] does not yield True initially, NestWhile returns expr.\n"
        "NestWhile[f, expr, UnsameQ, 2] is equivalent to FixedPoint[f, expr].");
    symtab_add_builtin("NestWhileList", builtin_nestwhilelist);
    symtab_get_def("NestWhileList")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NestWhileList",
        "NestWhileList[f, expr, test]\n"
        "\tgenerates the list {expr, f[expr], f[f[expr]], ...} continuing while\n"
        "\ttest applied to the most recent result yields True.\n"
        "NestWhileList[f, expr, test, m]\n"
        "\tsupplies the most recent m results as arguments to test.\n"
        "NestWhileList[f, expr, test, All]\n"
        "\tsupplies all results so far as arguments to test.\n"
        "NestWhileList[f, expr, test, {mmin, mmax}]\n"
        "\tdelays testing until at least mmin results exist, then passes up to mmax.\n"
        "NestWhileList[f, expr, test, m, max]\n"
        "\tapplies f at most max times.\n"
        "NestWhileList[f, expr, test, m, max, n]\n"
        "\tappends n additional applications of f to the list.\n"
        "NestWhileList[f, expr, test, m, max, -n]\n"
        "\tdrops the last n elements from the list.\n"
        "\n"
        "NestWhileList[f, expr, UnsameQ, 2] is equivalent to FixedPointList[f, expr].\n"
        "NestWhileList[f, expr, test, All] is equivalent to\n"
        "NestWhileList[f, expr, test, {1, Infinity}].");
    symtab_add_builtin("FixedPointList", builtin_fixedpointlist);
    symtab_get_def("FixedPointList")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("FixedPointList",
        "FixedPointList[f, expr]\n"
        "\tgenerates the list {expr, f[expr], f[f[expr]], ...} of successive\n"
        "\tapplications of f, stopping when two consecutive results are SameQ.\n"
        "\tThe last two elements of the result are always the same.\n"
        "FixedPointList[f, expr, n]\n"
        "\tstops after at most n applications of f. If n is reached before\n"
        "\tconvergence, the last two elements may not be equal.\n"
        "FixedPointList[f, expr, SameTest -> s]\n"
        "FixedPointList[f, expr, n, SameTest -> s]\n"
        "\tuses the binary predicate s instead of SameQ to test successive pairs.\n"
        "\n"
        "FixedPointList[f, expr] is equivalent to\n"
        "NestWhileList[f, expr, UnsameQ, 2].");
    symtab_add_builtin("FixedPoint", builtin_fixedpoint);
    symtab_get_def("FixedPoint")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("FixedPoint",
        "FixedPoint[f, expr]\n"
        "\tstarts with expr and applies f repeatedly until the result no longer\n"
        "\tchanges, returning the final value.\n"
        "FixedPoint[f, expr, n]\n"
        "\tstops after at most n applications of f, returning the last value\n"
        "\tobtained even if a fixed point has not been reached.\n"
        "FixedPoint[f, expr, SameTest -> s]\n"
        "FixedPoint[f, expr, n, SameTest -> s]\n"
        "\tuses the binary predicate s instead of SameQ to test successive pairs.\n"
        "\n"
        "FixedPoint[f, expr] gives the last element of FixedPointList[f, expr].\n"
        "Throw can be used inside f to exit early.");
    symtab_add_builtin("Fold", builtin_fold);
    symtab_get_def("Fold")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Fold",
        "Fold[f, x, list]\n"
        "\tgives the last element of FoldList[f, x, list]:\n"
        "\tf[...f[f[f[x, list[[1]]], list[[2]]], list[[3]]]..., list[[n]]].\n"
        "Fold[f, list]\n"
        "\tis equivalent to Fold[f, First[list], Rest[list]].\n"
        "\n"
        "The head of list need not be List. Fold[f, x, {}] returns x, and\n"
        "Fold[f, {a}] returns a. Fold[f, {}] remains unevaluated. f may be a\n"
        "symbol or a pure function; each intermediate application is evaluated\n"
        "before the next one.");
    symtab_add_builtin("FoldList", builtin_foldlist);
    symtab_get_def("FoldList")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("FoldList",
        "FoldList[f, x, list]\n"
        "\tgives {x, f[x, list[[1]]], f[f[x, list[[1]]], list[[2]]], ...}.\n"
        "FoldList[f, list]\n"
        "\tgives {list[[1]], f[list[[1]], list[[2]]], ...}.\n"
        "\n"
        "For a length-n list, FoldList generates a list of length n+1. The\n"
        "head of list is preserved in the output:\n"
        "\tFoldList[f, x, p[a, b]] -> p[x, f[x, a], f[f[x, a], b]].\n"
        "FoldList[f, {}] returns an empty list {}. f may be a symbol or a\n"
        "pure function; each intermediate application is evaluated before the\n"
        "next one.");
    symtab_add_builtin("Through", builtin_through);
    symtab_add_builtin("Thread", builtin_thread);
    symtab_get_def("Thread")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Distribute", builtin_distribute);
    symtab_get_def("Distribute")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Inner", builtin_inner);
    symtab_get_def("Inner")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Outer", builtin_outer);
    symtab_get_def("Outer")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Tuples", builtin_tuples);
    symtab_get_def("Tuples")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Permutations", builtin_permutations);
    symtab_get_def("Permutations")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Permute", builtin_permute);
    permutations_init();   /* Cycles, PermutationGroup, GroupElements, ... */
    symtab_get_def("Permute")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Signature", builtin_signature);
    symtab_get_def("Signature")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Select", builtin_select);
    symtab_add_builtin("TakeWhile", builtin_takewhile);
    symtab_get_def("TakeWhile")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("TakeWhile",
        "TakeWhile[list, crit]\n\tGives the longest leading run of elements e for\n"
        "\twhich crit[e] is True. Over an association, tests the values and keeps\n"
        "\tthe matching leading entries (keys preserved).");
    symtab_add_builtin("LengthWhile", builtin_lengthwhile);
    symtab_get_def("LengthWhile")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("LengthWhile",
        "LengthWhile[list, crit]\n\tGives the length of the longest leading run of\n"
        "\telements e for which crit[e] is True. Over an association, tests values.");
    symtab_add_builtin("Scan", builtin_scan);
    symtab_get_def("Scan")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Scan",
        "Scan[f, expr]\n\tApplies f to each element of expr for its side effects\n"
        "\tand returns Null, discarding the results.\n"
        "Scan[f, expr, levelspec]\n\tApplies f to the parts of expr selected by\n"
        "\tlevelspec (default {1}), depth-first with leaves before roots.\n"
        "\tOption Heads->True also visits heads. Throw exits to an enclosing\n"
        "\tCatch; Return[ret] makes the final value ret. Over an association,\n"
        "\tapplies f to each value.");
    symtab_add_builtin("Throw", builtin_throw);
    symtab_get_def("Throw")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Throw",
        "Throw[value]\n\tStops evaluation and returns value to the nearest enclosing\n"
        "\tCatch. Throw[value, tag] is caught only by Catch[expr, form] whose form\n"
        "\tmatches tag. Throw[value, tag, f] returns f[value, tag] if uncaught.");
    symtab_add_builtin("Abort", builtin_abort);
    symtab_get_def("Abort")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Abort",
        "Abort[]\n\tAborts the current evaluation.  The abort unwinds every enclosing\n"
        "\tcomputation (Catch does not stop it) up to the nearest CheckAbort, or to the top\n"
        "\tlevel, where the result is $Aborted and a -file script stops.  Inside AbortProtect\n"
        "\tit takes effect when the protected evaluation finishes.");
    symtab_add_builtin("CheckAbort", builtin_checkabort);
    symtab_get_def("CheckAbort")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("CheckAbort",
        "CheckAbort[expr, failexpr]\n\tevaluates expr, returning failexpr if an abort occurs.\n"
        "\tThrows pass through.  Scoping constructs inside expr are unwound before failexpr runs.");
    symtab_add_builtin("AbortProtect", builtin_abortprotect);
    symtab_get_def("AbortProtect")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("AbortProtect",
        "AbortProtect[expr]\n\tevaluates expr, saving any abort requested inside it until the\n"
        "\tevaluation is complete; the abort then takes effect.");
    symtab_get_def("$Aborted")->attributes |= ATTR_PROTECTED;
    abort_init();
    symtab_add_builtin("Catch", builtin_catch);
    symtab_get_def("Catch")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_set_docstring("Catch",
        "Catch[expr]\n\tReturns the argument of the first Throw generated while\n"
        "\tevaluating expr, or expr if none. Catch[expr, form] catches only a\n"
        "\tThrow[value, tag] whose tag matches form (tag is re-evaluated per\n"
        "\tcomparison); Catch[expr, form, f] returns f[value, tag].");
    symtab_add_builtin("Sow", builtin_sow);
    symtab_get_def("Sow")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sow",
        "Sow[e]\n\tCollects e into the nearest enclosing Reap and returns e.\n"
        "\tSow[e, tag] collects e for the Reap whose pattern matches tag;\n"
        "\tSow[e, {tag1, tag2, ...}] collects e once for each tag_i.");
    symtab_add_builtin("Reap", builtin_reap);
    symtab_get_def("Reap")->attributes |= ATTR_HOLDFIRST | ATTR_PROTECTED;
    symtab_set_docstring("Reap",
        "Reap[expr]\n\tEvaluates expr and returns {value, {sown...}}, collecting\n"
        "\tevery expression sown by Sow during the evaluation. Reap[expr, patt]\n"
        "\treaps only tags matching patt; Reap[expr, {p1, ...}] makes one sublist\n"
        "\tper pattern; Reap[expr, patt, f] returns f[tag, {e...}] per tag.");
    symtab_add_builtin("Goto", builtin_goto);
    symtab_get_def("Goto")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Goto",
        "Goto[tag]\n\tScans the CompoundExpression it appears in directly for\n"
        "\tLabel[tag], then enclosing ones, and transfers control to that point.");
    void trace_init(void); trace_init();  /* Trace[expr] — src/trace.c */
    symtab_add_builtin("Label", builtin_label);
    symtab_get_def("Label")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Label",
        "Label[tag]\n\tMarks a point in a CompoundExpression to which control can\n"
        "\tbe transferred with Goto[tag]. As a statement it evaluates to Null.");
    symtab_add_builtin("SelectFirst", builtin_select_first);
    symtab_get_def("SelectFirst")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("SelectFirst",
        "SelectFirst[list, pred]\n\tGives the first element e of list for which\n"
        "\tpred[e] is True, or Missing[\"NotFound\"]. SelectFirst[list, pred, default]\n"
        "\tuses default. Over an association, tests values and returns the first match.");
    symtab_add_builtin("AllTrue", builtin_all_true);
    symtab_get_def("AllTrue")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AllTrue",
        "AllTrue[list, test]\n\tGives True if test[e] is True for every element e\n"
        "\t(True for an empty list). Over an association, tests the values.");
    symtab_add_builtin("AnyTrue", builtin_any_true);
    symtab_get_def("AnyTrue")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("AnyTrue",
        "AnyTrue[list, test]\n\tGives True if test[e] is True for some element e\n"
        "\t(False for an empty list). Over an association, tests the values.");
    symtab_add_builtin("NoneTrue", builtin_none_true);
    symtab_get_def("NoneTrue")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("NoneTrue",
        "NoneTrue[list, test]\n\tGives True if test[e] is True for no element e\n"
        "\t(True for an empty list). Over an association, tests the values.");
    symtab_add_builtin("FreeQ", builtin_freeq);
    symtab_add_builtin("Sort", builtin_sort);
    symtab_add_builtin("SortBy", builtin_sort_by);
    symtab_get_def("SortBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("SortBy",
        "SortBy[list, f]\n\tSorts the elements of list by the canonical order of\n"
        "\tf applied to each element.\n"
        "SortBy[assoc, f]\n\tSorts an association by f applied to each value.\n"
        "SortBy[list, f, p]\n\tCompares the f values with the ordering function p.\n"
        "SortBy[f]\n\tOperator form: SortBy[f][expr] is SortBy[expr, f].");
    symtab_add_builtin("MaximalBy", builtin_maximal_by);
    symtab_get_def("MaximalBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("MaximalBy",
        "MaximalBy[list, f]\n\tGives the element(s) of list for which f is maximal\n"
        "\t(all ties, in order). Over an association, gives the entries whose\n"
        "\tvalue maximises f. MaximalBy[f] is the operator form.");
    symtab_add_builtin("MinimalBy", builtin_minimal_by);
    symtab_get_def("MinimalBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("MinimalBy",
        "MinimalBy[list, f]\n\tGives the element(s) of list for which f is minimal\n"
        "\t(all ties, in order). Over an association, gives the entries whose\n"
        "\tvalue minimises f. MinimalBy[f] is the operator form.");
    symtab_add_builtin("TakeLargest", builtin_take_largest);
    symtab_get_def("TakeLargest")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("TakeLargest",
        "TakeLargest[list, n]\n\tGives the n largest elements of list, in\n"
        "\tdescending order. Over an association, gives the n entries with the\n"
        "\tlargest values (as an association).");
    symtab_add_builtin("TakeSmallest", builtin_take_smallest);
    symtab_get_def("TakeSmallest")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("TakeSmallest",
        "TakeSmallest[list, n]\n\tGives the n smallest elements of list, in\n"
        "\tascending order. Over an association, gives the n entries with the\n"
        "\tsmallest values (as an association).");
    symtab_add_builtin("TakeLargestBy", builtin_take_largest_by);
    symtab_get_def("TakeLargestBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("TakeLargestBy",
        "TakeLargestBy[list, f, n]\n\tGives the n elements of list for which f is\n"
        "\tlargest, in descending order of f. Over an association, ranks by f of\n"
        "\teach value.");
    symtab_add_builtin("TakeSmallestBy", builtin_take_smallest_by);
    symtab_get_def("TakeSmallestBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("TakeSmallestBy",
        "TakeSmallestBy[list, f, n]\n\tGives the n elements of list for which f is\n"
        "\tsmallest, in ascending order of f. Over an association, ranks by f of\n"
        "\teach value.");
    symtab_add_builtin("ReverseSort", builtin_reverse_sort);
    symtab_get_def("ReverseSort")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ReverseSort",
        "ReverseSort[list]\n\tSorts into descending order (Reverse of Sort).\n"
        "\tOver an association, sorts the entries by value, descending.");
    symtab_add_builtin("ReverseSortBy", builtin_reverse_sort_by);
    symtab_get_def("ReverseSortBy")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ReverseSortBy",
        "ReverseSortBy[list, f]\n\tSorts by f in descending order. Over an\n"
        "\tassociation, sorts by f of each value, descending.\n"
        "ReverseSortBy[list, f, p]\n\tSorts by f using the reversed ordering function p.");
    symtab_add_builtin("OrderedQ", builtin_orderedq);
    symtab_get_def("OrderedQ")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Order", builtin_order);
    symtab_get_def("Order")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Ordering", builtin_ordering);
    symtab_get_def("Ordering")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("RankedMin", builtin_ranked_min);
    symtab_get_def("RankedMin")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("RankedMax", builtin_ranked_max);
    symtab_get_def("RankedMax")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("PolynomialQ", builtin_polynomialq);
    symtab_add_builtin("Variables", builtin_variables);
    symtab_add_builtin("Level", builtin_level);
    symtab_add_builtin("Depth", builtin_depth);
    symtab_add_builtin("LeafCount", builtin_leafcount);
    symtab_get_def("LeafCount")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("ByteCount", builtin_bytecount);
    symtab_get_def("ByteCount")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Hash", builtin_hash);
    symtab_get_def("Hash")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("MatchQ", builtin_matchq);
    symtab_add_builtin("CompoundExpression", builtin_compoundexpression);
    symtab_add_builtin("NumberQ", builtin_numberq);
    symtab_add_builtin("NumericQ", builtin_numericq);
    symtab_add_builtin("StringQ", builtin_stringq);
    symtab_add_builtin("Positive", builtin_positive);
    symtab_add_builtin("Negative", builtin_negative);
    symtab_add_builtin("NonNegative", builtin_nonnegative);
    symtab_add_builtin("NonPositive", builtin_nonpositive);
    symtab_add_builtin("IntegerQ", builtin_integerq);
    symtab_add_builtin("MachineIntegerQ", builtin_machineintegerq);
    symtab_add_builtin("RationalQ", builtin_rationalq);
    symtab_add_builtin("ComplexQ", builtin_complexq);
    symtab_add_builtin("ExactNumberQ", builtin_exactnumberq);
    symtab_add_builtin("InexactNumberQ", builtin_inexactnumberq);
    symtab_add_builtin("ValueQ", builtin_valueq);
    symtab_add_builtin("BooleanQ", builtin_booleanq);
    symtab_get_def("BooleanQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("BooleanQ",
        "BooleanQ[expr] gives True if expr is either True or False, and False "
        "otherwise. Unlike TrueQ it tests the symbol, so BooleanQ[False] is True.");
    symtab_add_builtin("SymbolName", builtin_symbolname);
    symtab_get_def("SymbolName")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("SymbolName",
        "SymbolName[symbol] gives the name of symbol as a string, with any "
        "context prefix removed.");
    symtab_add_builtin("EvenQ", builtin_evenq);
    symtab_add_builtin("OddQ", builtin_oddq);
    symtab_add_builtin("Mod", builtin_mod);
    symtab_add_builtin("Quotient", builtin_quotient);
    symtab_add_builtin("QuotientRemainder", builtin_quotientremainder);
    /* Number-theory builtins (GCD, LCM, ExtendedGCD, PowerMod, Factorial,
       Factorial2, FactorialPower, Binomial, PrimitiveRoot, PrimitiveRootList,
       MultiplicativeOrder) are registered by numbertheory_init() below. */
    symtab_add_builtin("Print", builtin_print);
    symtab_add_builtin("Echo", builtin_echo);
    /* No front end, so a temporary print is an ordinary one (returns Null). */
    symtab_add_builtin("PrintTemporary", builtin_print);
    symtab_get_def("PrintTemporary")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("PrintTemporary",
        "PrintTemporary[expr1, expr2, ...]\n"
        "\tprints the expri like Print.  Without a notebook front end the output is not removed\n"
        "\tafterwards.  Returns Null.");
    symtab_add_builtin("FullForm", builtin_fullform);
    symtab_add_builtin("InputForm", builtin_inputform);
    symtab_add_builtin("TeXForm", builtin_texform);
    notation_init();
    symtab_add_builtin("MakeBoxes", builtin_makeboxes);
    symtab_add_builtin("ToBoxes", builtin_toboxes);
    symtab_add_builtin("MakeExpression", builtin_makeexpression);
    symtab_add_builtin("FortranForm", builtin_texform);   /* inert wrapper; rendered by print_fortran.c */
    symtab_add_builtin("CForm", builtin_texform);         /* inert wrapper; rendered by print_fortran.c */
    symtab_add_builtin("LeanForm", builtin_texform);      /* inert wrapper; rendered by print_lean.c */
    symtab_add_builtin("TraditionalForm", builtin_display_form);
    symtab_add_builtin("StandardForm", builtin_display_form);
    symtab_add_builtin("Information", builtin_information);
    symtab_add_builtin("Evaluate", builtin_evaluate);
    symtab_get_def("Evaluate")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("ReleaseHold", builtin_releasehold);
    symtab_get_def("ReleaseHold")->attributes |= ATTR_PROTECTED;
    /* Inactive[h] is an inert wrapper for a head: Inactive[h][args] evaluates its
     * args but does NOT fire h's rules, so it stays symbolic (an unevaluated
     * fixed point of a compound head, like Derivative[n][f][x]).  It needs no
     * evaluation rule -- inertness is automatic -- only registration so it is
     * official and Protected.  D applies FTC to Inactive[Integrate] (see deriv.c);
     * Activate re-activates it. */
    symtab_get_def("Inactive")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Inactive",
        "Inactive[f] represents f with evaluation of its own rules suppressed, so "
        "Inactive[f][args] stays unevaluated (its arguments still evaluate).  Used "
        "to hold an integral inert, e.g. Inactive[Integrate][g, x]; Activate reverses it.");
    symtab_add_builtin("Activate", builtin_activate);
    symtab_get_def("Activate")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Activate",
        "Activate[expr] reactivates every Inactive[h] in expr (replacing Inactive[h] "
        "by h) and re-evaluates, so an inactive integral Inactive[Integrate][g,x] "
        "becomes Integrate[g,x] and evaluates.");
    symtab_add_builtin("ToString", builtin_tostring);
    symtab_get_def("ToString")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("ToExpression", builtin_toexpression);
    symtab_add_builtin("SyntaxQ", builtin_syntaxq);
    symtab_get_def("SyntaxQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("ToExpression")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_add_builtin("Symbol", builtin_symbol);
    symtab_get_def("Symbol")->attributes |= ATTR_PROTECTED;

    symtab_get_def("AtomQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("NumberQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("NumericQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("StringQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("Positive")->attributes |= (ATTR_LISTABLE | ATTR_PROTECTED);
    symtab_get_def("Negative")->attributes |= (ATTR_LISTABLE | ATTR_PROTECTED);
    symtab_get_def("NonNegative")->attributes |= (ATTR_LISTABLE | ATTR_PROTECTED);
    symtab_get_def("NonPositive")->attributes |= (ATTR_LISTABLE | ATTR_PROTECTED);
    symtab_get_def("IntegerQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("MachineIntegerQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("RationalQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("ComplexQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("ExactNumberQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("InexactNumberQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("ValueQ")->attributes |= (ATTR_HOLDALL | ATTR_PROTECTED);
    symtab_get_def("EvenQ")->attributes |= ATTR_PROTECTED;
    symtab_get_def("OddQ")->attributes |= ATTR_PROTECTED;
    /* HoldAll (matching real Mathematica): ?x/Information[x] must inspect
     * the symbol x itself, not its evaluated value -- otherwise a symbol
     * with an eager OwnValue (e.g. the named color constants in
     * src/graphics/graphics_init.c) would have its value, not its name,
     * reach builtin_information, which only recognizes a bare symbol. */
    symtab_get_def("Information")->attributes |= (ATTR_HOLDALL | ATTR_PROTECTED);

    symtab_get_def("Mod")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("Quotient")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    symtab_get_def("QuotientRemainder")->attributes |= (ATTR_PROTECTED | ATTR_NUMERICFUNCTION | ATTR_LISTABLE);
    /* Number-theory builtin attributes + docstrings live in numbertheory_init(). */
    symtab_get_def("Print")->attributes |= ATTR_PROTECTED;
    symtab_get_def("FullForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("InputForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TeXForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("FortranForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("CForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("LeanForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TraditionalForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("StandardForm")->attributes |= ATTR_PROTECTED;
    symtab_get_def("HoldForm")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;

    facint_init();
    numbertheory_init();
    gamma_init();
    beta_init();
    erf_init();
    erfc_init();
    erfi_init();
    expintegralei_init();
    expintegrale_init();
    struveh_init();
    struvel_init();
    angerweber_init();
    kelvin_init();
    logintegral_init();
    sinintegral_init();
    cosintegral_init();
    sinhintegral_init();
    coshintegral_init();
    fresnel_init();
    elliptic_init();
    carlsonrf_init();      /* CarlsonRF[x, y, z] */
    jacobizeta_init();     /* JacobiZeta[phi, m] */
    sinc_init();
    sf_extra_init();   /* Haversine, DawsonF, EllipticNomeQ, ... */
    surd_init();
    riemannr_init();
    kroneckerdelta_init();
    inverf_init();
    inverfc_init();
    invgammareg_init();
    gammaregularized_init();
    invbetareg_init();
    loggamma_init();
    polygamma_init();
    harmonicnumber_init();
    pochhammer_init();
    eulergamma_init();
    zeta_init();
    hurwitzzeta_init();
    stieltjesgamma_init();
    bernoullib_init();
    eulere_init();
    polylog_init();
    lerchphi_init();
    dirichletcharacter_init();
    dirichletl_init();
    productlog_init();
    legendre_init();
    chebyshev_t_init();
    chebyshev_u_init();
    laguerre_l_init();
    jacobi_p_init();
    riemann_siegel_init();
    hermite_h_init();
    whittaker_init();
    parabolic_cylinder_init();
    gegenbauer_init();
    jacobi_elliptic_init();
    hankel_spherical_init();
    elliptic_theta_init();
    weierstrass_init();
    betaregularized_init();
    appell_init();
    mathieu_init();
    hypergeometricu_init();
    airyai_init();
    airybi_init();
    bessel_init();
    void besseljzero_init(void);    besseljzero_init();
    void zetazero_init(void);       zetazero_init();
    void airyzero_init(void);       airyzero_init();
    void mathieu_char_init(void);   mathieu_char_init();
    void mathieu_exponent_init(void); mathieu_exponent_init();
    void countroots_init(void);     countroots_init();
    fibonacci_init();
    lucas_init();
    void hyperfactorial_init(void); hyperfactorial_init();
    void barnesg_init(void);        barnesg_init();
    void qpochhammer_init(void);    qpochhammer_init();

    Expr* zero = expr_new_integer(0);
    Expr* one = expr_new_integer(1);
    Expr* sym_I = expr_new_symbol(SYM_I);
    Expr* val_I = make_complex(zero, one);
    symtab_add_own_value("I", sym_I, val_I);
    expr_free(sym_I);
    expr_free(val_I);
    
    comparisons_init();
    interval_init();
    boolean_init();
    logic_init();
    funcutil_init();
    names_init();
    quit_init();
    list_init();
    vectors_init();
    assoc_init();
    ndarray_init();
    sparse_init();      /* SparseArray, ArrayRules, ArrayQ, ArrayDepth */
    ndkernels_init();   /* elementary-function NDArray element-wise kernels */
    ndinteger_init();   /* exact-integer NDArray kernels (GCD, EulerPhi, ...) */
    pack_init();        /* ToNDArray / FromNDArray over the same storage */
    replace_init();
    patterns_init();
    cond_init();
    iter_init();
    complex_init();
    complex_expand_init();
    trig_init();
    hyperbolic_init();
    void trigsimp_init(void);
    trigsimp_init();
    void simp_init(void);
    simp_init();
    logexp_init();
    piecewise_init();
    void interp_init(void);
    interp_init();
    int_init();
    bitwise_init();
    real_init();
    attr_init();
    purefunc_init();
    void minus_init(void);  minus_init();   /* Minus[x] -> Times[-1, x] */
    linkedlist_init();                      /* LinkedList[] (linkedlist.c) */
    pvec_init();                            /* PVector[] (pvec_ops.c) */
    stats_init();
    partitions_init();
    poly_init();
    facpoly_init();
    void factorlist_init(void);
    factorlist_init();
    flint_bridge_init();
    void flint_mat_bridge_init(void);
    flint_mat_bridge_init();
    void flint_polymat_init(void);
    flint_polymat_init();
    void flint_num_bridge_init(void);
    flint_num_bridge_init();
    void blas_bridge_init(void);
    blas_bridge_init();
    void lapack_bridge_init(void);
    lapack_bridge_init();
    void squarefreeq_init(void);
    squarefreeq_init();
    void exponent_init(void);
    exponent_init();
    void irrpolyq_init(void);
    irrpolyq_init();
    void minpoly_init(void);
    minpoly_init();
    rat_init();
    void ratcanon_init(void);
    ratcanon_init();
    void rootreduce_init(void);
    rootreduce_init();
    void rootapproximant_init(void);
    rootapproximant_init();
    void refine_init(void);
    refine_init();
    void algebraicnumber_init(void);
    algebraicnumber_init();
    void tonumberfield_init(void);
    tonumberfield_init();
    void algebraicnumberpolynomial_init(void);
    algebraicnumberpolynomial_init();
    void algebraicintegerq_init(void);
    algebraicintegerq_init();
    void algebraicnumberdenominator_init(void);
    algebraicnumberdenominator_init();
    void algebraicnumbernorm_init(void);
    algebraicnumbernorm_init();
    void algebraicnumbertrace_init(void);
    algebraicnumbertrace_init();
    void numberfieldintegralbasis_init(void);
    numberfieldintegralbasis_init();
    expand_init();
    expand_power_init();
    solve_init();
    reduce_init();
    void solveint_init(void);
    solveint_init();
    void solvethue_init(void);
    solvethue_init();
    findroot_init();
    void findmin_init(void);
    findmin_init();
    void nresidue_init(void);
    nresidue_init();
    void gaussquad_init(void);
    gaussquad_init();
    void funcinterp_init(void);
    funcinterp_init();
    void nd_init(void);
    nd_init();
    void nseries_init(void);
    nseries_init();
    void nlimit_init(void);
    nlimit_init();
    void nsum_init(void);
    nsum_init();
    void nprod_init(void);
    nprod_init();
    void nintegrate_init(void);
    nintegrate_init();
    void ndsolve_init(void);
    ndsolve_init();
    void fem_init(void);
    fem_init();
    void nroots_init(void);
    nroots_init();
    void nsolve_init(void);
    nsolve_init();
    info_init();
    info_symbols_init();
    meminfo_init();
    parallel_init();
    image_init();
    imagefilter_init();
    imagegeom_init();
    imageio_init();
    imagecompose_init();
    imagethin_init();
    imagecolor_init();
    datetime_init();
    datestring_init();
    linalg_init();
    ml_init();      /* src/ml -- PrincipalComponents, Standardize */
    void matsol_init(void);
    matsol_init();
    void matinv_init(void);
    matinv_init();
    void matlstsq_init(void);
    matlstsq_init();
    void mateigen_init(void);
    mateigen_init();
    void matnull_init(void);
    matnull_init();
    void matrank_init(void);
    matrank_init();
    void qrdecomp_init(void);
    qrdecomp_init();
    void ludecomp_init(void);
    ludecomp_init();
    void lubacksub_init(void);
    lubacksub_init();
    void svdecomp_init(void);
    svdecomp_init();
    void jordandecomp_init(void);
    jordandecomp_init();
    void schurdecomp_init(void);
    schurdecomp_init();
    void cholesky_init(void);
    cholesky_init();
    void singularvaluelist_init(void);
    singularvaluelist_init();
    void minors_init(void);
    minors_init();
    void orthogonalize_init(void);
    orthogonalize_init();
    void hessenberg_init(void);
    hessenberg_init();
    void matfunc_init(void);
    matfunc_init();
    fit_init();
    find_fit_init();
    readwrite_init();
    void readlist_init(void);
    readlist_init();
    void streams_init(void);
    streams_init();
    void read_init(void);
    read_init();
    loadmodule_init();
    files_init();
    settings_init();
    process_init();
    void indexed_init(void);
    indexed_init();
    void internal_utils_init(void);
    internal_utils_init();
    random_init();
    strings_init();
    regex_init();
    series_init();
    deriv_init();
    void minimize_init(void);
    minimize_init();
    void transforms_extra_init(void);   /* src/calculus/transforms_extra.c */
    transforms_extra_init();
    void rsolve_init(void);             /* src/calculus/rsolve.c */
    rsolve_init();
    vectoranal_init();
    limit_init();
    void residue_init(void);
    residue_init();
    numeric_init();
    void numberform_init(void);
    numberform_init();
    precision_init();
    rationalize_init();
    void root_init(void);
    root_init();
    void radicals_init(void);
    radicals_init();
    void groebner_init(void);
    groebner_init();
    void eliminate_init(void);
    eliminate_init();
    void solvealways_init(void);
    solvealways_init();
    void integrate_init(void);
    integrate_init();
    /* Elliptic definite-integration stage: Integrate`Elliptic (Carlson
     * reduction to EllipticF/E/Pi).  Registered beside integrate_init. */
    void integrate_elliptic_init(void);
    integrate_elliptic_init();
    void laplace_init(void);
    laplace_init();
    void dsolve_init(void);
    dsolve_init();
    void sum_init(void);
    sum_init();
    void product_init(void);
    product_init();
    void hypergeopfq_init(void);
    hypergeopfq_init();
    void meijer_g_init(void);
    meijer_g_init();
    void functionexpand_init(void);
    functionexpand_init();
    void hrep_init(void);
    hrep_init();
    void zero_test_init(void);
    zero_test_init();
    void graphics_init(void);
    graphics_init();
    void graph_init(void);
    graph_init();
    void alg_curves_init(void);
    alg_curves_init();   /* src/alg_curves/: AlgebraicCurve and the curve heads */

    void fourier_init(void);
    fourier_init();

    void convolutions_init(void);   /* registers ListConvolve + ListCorrelate */
    convolutions_init();

    void signal_init(void);   /* src/signal/: filtering, windows, spectra, LTI models */
    signal_init();

    void compiled_function_init(void);   /* registers Compile[] / CompiledFunction */
    compiled_function_init();

    /* Lean 4 integration, C side: Lean`Internal`ToLean (strict LeanForm translator) and
     * the process runner Lean`Internal`RunProcess / Lean`Internal`VerifySource (src/lean_run.c).
     * The Certify / ProofObject layer is the Lean.m package loaded below. */
    void lean_init(void);
    lean_init();

    /* Options/SetOptions/OptionValue + the default-options registry. Runs last
     * so every option-name symbol used by the registry is already interned. */
    void options_builtin_init(void);
    options_builtin_init();

    /* Second-tier Association heads and the extended forms of existing heads
     * (src/assoc_ops.c). Runs after every subsystem has registered its
     * builtins because it wraps some of them (Keys, Normal, Transpose,
     * DeleteMissing, ...), delegating every form it does not handle. */
    void assoc_ops_init(void);
    assoc_ops_init();

    /* Sub-machine precision for the special functions whose kernels floor
     * at 53 bits (src/special_functions/sf_lowprec.c). Wraps registered
     * builtins, so it runs after every subsystem. */
    void sf_lowprec_init(void);
    sf_lowprec_init();

    /* Experimental`FeynCalc`: native kernels for FeynCalc workloads
     * (src/experimental/feyncalc/; DiracTr). */
    void experimental_feyncalc_init(void);
    experimental_feyncalc_init();

    /* Experimental`EllipticCurve`: native point arithmetic on short-Weierstrass
     * curves over F_p (src/experimental/ec/). */
    void experimental_ec_init(void);
    experimental_ec_init();

    /* Operator (curried) forms h[o...][x]. After every builtin and docstring
     * is registered (including assoc_ops_init's heads), since each row appends
     * its form to the head's docstring. */
    void opform_init(void);
    opform_init();

    /* Declared argument counts (src/arity_table.c), checked by the evaluator
     * before a builtin runs. After every builtin and its Options[] are
     * registered. */
    void arity_table_init(void);
    arity_table_init();

    /* Locked on the reference's Locked System heads (List, True, I, $Version,
     * ...), once all of them exist; see attr_seed_locked. */
    attr_seed_locked();

    /* Flag every symbol interned so far as a System symbol. At this point in
     * startup the interner holds exactly the kernel's built-in names (cached
     * SYM_* pointers, registered builtins, option names with docstrings, ...).
     * The context resolver consults this flag so that a bare System name --
     * including pure structural heads and constants (List, Rule, Integer,
     * Automatic, Infinity, None, Heads, ...) that have no SymbolDef until used
     * -- resolves to System` rather than being qualified into the current
     * context. Without it, a package referencing such a name in its prologue
     * (e.g. a `_List` pattern head or an Automatic option default) would bind a
     * stray private symbol. This only sets a flag; it creates no SymbolDefs and
     * changes no evaluation behaviour. Must run before the first package load. */
    intern_mark_all_system();
    sym_mark_mathilda_context();

    /* Eager-load the FullSimplify package (driver + manifest only; the heavy
     * per-function identity libraries load lazily on demand). Done last so
     * every builtin it relies on -- Simplify above all -- is already
     * registered. Resolved working-directory-independently so the REPL and the
     * CMake test binaries both pick it up.
     *
     * FullSimplify.m is a proper package: BeginPackage["FullSimplify`"]
     * exports FullSimplify and RegisterTransforms (with their usage messages,
     * which become the symbols' docstrings), implements everything in the
     * FullSimplify`Private` context, and runs Protect[FullSimplify] itself.
     * So no C-side docstring or attribute wiring is needed here -- the package
     * is self-documenting and self-protecting, and EndPackage[] leaves
     * FullSimplify` on $ContextPath so bare FullSimplify[...] resolves. */
    mathilda_load_module("simp/FullSimplify.m");

    /* SeparablePolynomialDecomposition[p, S, T] (a package, like the above:
     * self-documenting via ::usage, self-protecting). Eager so the function is
     * callable from the REPL; it loads in ~0.2 ms. FullSimplify's Separable
     * transformation (simp/FullSimplify.m) calls it by its full name. */
    mathilda_load_module("simp/SeparablePolynomialDecomposition.m");

    /* The Lean 4 certification package (Certify, ProofObject, LeanVerify,
     * $LeanExecutable, ...): BeginPackage["Lean`"], self-documenting via
     * ::usage and self-protecting, like the two above. It defines rules only
     * (no Lean process is started at load), so the cost is parse-only. */
    mathilda_load_module("lean/Lean.m");

    /* Builtins that only evaluate the code they are given do not count in the
     * builtin nesting depth (eval_builtin_depth): Together[...] inside
     * Module/If/Table/Map is a user-level call, inside Integrate it is not. */
    static const char* const transparent[] = {
        "CompoundExpression", "Module", "Block", "With", "If", "Which", "Switch",
        "Do", "For", "While", "Table", "Map", "MapIndexed", "MapThread", "MapAt",
        "Apply", "Scan", "Nest", "NestList", "NestWhile", "NestWhileList",
        "FixedPoint", "FixedPointList", "Fold", "FoldList", "Select", "Array",
        "Thread", "Outer", "Through", "Evaluate", "ReleaseHold", "Function",
        "Print", "Echo", "EchoTiming", "Timing", "AbsoluteTiming", "RepeatedTiming",
        "TimeConstrained", "MemoryConstrained", "Check", "Quiet", "Catch", "Reap",
        "Sow", "Trace", "Hold", "HoldForm", "ParallelTable", "ParallelMap",
        "ParallelEvaluate", "Set", "SetDelayed", "ReplaceAll", "ReplaceRepeated",
        "Replace", "Last", "First", "Part", "List",
        /* higher-order and pattern heads: their only evaluation is the user's
         * predicate, key function, rule right-hand side or pattern condition.
         * Left out, a Together in that code answered in the internal form
         * (SelectFirst[{1}, (Print[Together[-2 - 2 b^2]]; True) &] printed
         * -2 - 2 b^2, Select printed -2 (1 + b^2)). Checked by
         * test_user_level_inside_higher_order (tests/test_ratfun.c). */
        "SelectFirst", "AnyTrue", "AllTrue", "NoneTrue", "FirstCase",
        "FirstPosition", "LengthWhile", "TakeWhile", "Cases", "DeleteCases",
        "Count", "Position", "MemberQ", "FreeQ", "MatchQ", "ReplaceList",
        "ReplacePart", "Pick", "Sort", "SortBy", "Ordering", "GroupBy",
        "GatherBy", "Gather", "SplitBy", "Split", "MaximalBy", "MinimalBy",
        "TakeLargestBy", "TakeSmallestBy", "KeySelect", "KeyMap", "CountsBy",
        "DeleteDuplicates", "DeleteDuplicatesBy", "Union", "ComposeList",
        "Inner", "SequenceCases", "SequencePosition",
        /* code runners: a script read by Get / -file, a string evaluated by
         * ToExpression, and the abort guards are the user's level too */
        "Get", "ToExpression", "CheckAbort", "AbortProtect", "WithCleanup", NULL };
    for (const char* const* n = transparent; *n; n++) {
        SymbolDef* d = symtab_lookup(*n);
        if (d) d->eval_transparent = 1;
    }

    /* Builtins whose result is a function of their arguments alone -- they read
     * no symbol value, option or other global state except through evaluate()
     * (eval_pure; see "dependency-recorded fixed points" in eval.c).  A rule
     * condition calling only these lets its head's failed dispatch be certified
     * as a fixed point.  This list is the correctness crux: a builtin that reads
     * a global from C (N and $MaxExtraPrecision, Simplify and $Assumptions,
     * OptionValue, ToString's FormatValues, DownValues, the numeric comparisons)
     * must NOT be here, or a stale fixed point could outlive that global. */
    static const char* const pure[] = {
        "List", "Length", "Head", "AtomQ", "NumberQ", "IntegerQ", "StringQ",
        "ListQ", "TrueQ", "OptionQ", "FreeQ", "MemberQ", "MatchQ", "SameQ",
        "UnsameQ", "Not", "And", "Or", "If", "Which", "Switch",
        "CompoundExpression", "Plus", "Times", "Power", "Part", "First", "Last",
        "Rest", "Most", "Take", "Drop", "Append", "Prepend", "Join", "Flatten",
        "Union", "Intersection", "Complement", "Reverse", "Select", "Cases",
        "DeleteCases", "Position", "Count", "Map", "Apply", "Thread", "Function",
        "Hold", "HoldForm", "Evaluate", "Sequence", "Rule", "RuleDelayed",
        "ReplaceAll", "Replace", "Alternatives", "EvenQ", "OddQ", "Depth",
        "LeafCount", "Range", "Sort", "Total", "NumericQ", "Positive", "Negative",
        "NonNegative", "NonPositive", "Abs", "Sign", "Mod", "Quotient", "Floor",
        "Ceiling", "Round", "Max", "Min", "OrderedQ", "Rational", "Complex",
        /* numeric comparisons read $MaxExtraPrecision only through
         * symtab_get_own_values, which records it */
        "Equal", "Unequal", "Less", "Greater", "LessEqual", "GreaterEqual",
        "Identity", "ReleaseHold", "ReplaceRepeated", "FixedPoint", "Nest",
        "NestList", "Fold", "FoldList", "MapThread", "MapIndexed", "Expand",
        "Through", "Composition", "Xor", "Implies", "Signature", "Tally",
        "DeleteDuplicates", "Partition", "Transpose", "Subsets", "Permutations",
        "Exponent", "Coefficient", "Numerator", "Denominator", "Variables",
        "Dot",
        /* read a head's options only through symtab_get_options, which records
         * the head as a dependency (symtab_set_options invalidates) */
        "OptionValue", "Options",
        /* Dispatch[rules] and With substitute and nothing else.  Block saves
         * the values it scopes and restores them on exit, so the body's result
         * depends only on what the body itself reads -- recorded through
         * evaluate() as for any other expression.  (FeynCalc's FCI, in the
         * DiracChain rule's condition, uses both: every failed dispatch was
         * tainted, and an already-evaluated chain re-ran the condition on each
         * wrap -- 18x as many FCI calls as the reference in Chisholm.) */
        "Dispatch", "With", "Block", NULL };
    for (const char* const* n = pure; *n; n++) {
        SymbolDef* d = symtab_lookup(*n);
        if (d) d->eval_pure = 1;
    }
    tc_register_unwind_counter(eval_builtin_depth_counter());
    tc_register_unwind_counter(nd_gate_depth_counter());
    tc_register_unwind_counter(eval_c_deny_counter());
    tc_register_unwind_counter(eval_loop_depth_counter());
#ifdef USE_MPFR
    tc_register_unwind_counter(eval_nfmemo_depth_counter());
#endif
    tc_register_unwind_counter(solvepoly_roots_of_unity_off_counter());
    tc_register_unwind_counter(sowreap_depth_counter());
    /* Nesting counters a timeout jump must not leave raised: the Times trig
     * canonicaliser's suppress region, the matcher's recursion depth, Trace's
     * suppression. */
    tc_register_unwind_counter(trig_canon_suppress_counter());
    tc_register_unwind_counter(match_recursion_depth_counter());
    tc_register_unwind_counter(eval_trace_suppress_counter());
    tc_register_unwind_counter(times_radical_fusion_probe_counter());
    tc_register_unwind_counter(times_fast_off_counter());
    tc_register_unwind_counter(infinity_pole_depth_counter());
    tc_register_unwind_counter(intern_system_scope_counter());
}

Expr* builtin_compoundexpression(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count == 0) return expr_new_symbol(SYM_Null);

    Expr* last_val = NULL;
    size_t n = res->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        if (last_val) expr_free(last_val);
        last_val = evaluate(res->data.function.args[i]);
        if (last_val->type == EXPR_FUNCTION && last_val->data.function.head->type == EXPR_SYMBOL) {
            const char* hname = last_val->data.function.head->data.symbol.name;
            /* Goto[tag]: scan this CompoundExpression's statements for the
             * matching Label[tag] and resume there (a backward or forward
             * jump). Label tags are held (CompoundExpression is HoldAll), so we
             * match the raw Label argument against the Goto's evaluated tag.
             * If no Label matches here, return the sentinel so an enclosing
             * CompoundExpression can consume it -- WL scans the compound
             * expression the Goto appears in directly, then enclosing ones. */
            if (hname == SYM_Goto && last_val->data.function.arg_count == 1) {
                Expr* tag = last_val->data.function.args[0];
                size_t target = 0;
                int found = 0;
                for (size_t j = 0; j < n; j++) {
                    Expr* stmt = res->data.function.args[j];
                    if (stmt->type == EXPR_FUNCTION &&
                        stmt->data.function.head->type == EXPR_SYMBOL &&
                        stmt->data.function.head->data.symbol.name == SYM_Label &&
                        stmt->data.function.arg_count == 1 &&
                        expr_eq(stmt->data.function.args[0], tag)) {
                        target = j;
                        found = 1;
                        break;
                    }
                }
                if (found) {
                    expr_free(last_val);
                    last_val = NULL;
                    i = target;   /* loop i++ resumes at the statement after Label */
                    continue;
                }
                break;            /* propagate Goto to an enclosing CompoundExpression */
            }
            /* A rejected Quit["a"] (Quit::intm) is inert, not a sentinel. */
            if (hname == SYM_Return || hname == SYM_Break ||
                hname == SYM_Continue || hname == SYM_Throw ||
                hname == SYM_Abort || (hname == SYM_Quit && mth_quit_requested())) {
                break;
            }
        }
    }
    /* last_val can be NULL only if the jump target Label was the final
     * statement; yield Null so we never return NULL ("cannot evaluate"). */
    return last_val ? last_val : expr_new_symbol(SYM_Null);
}
static void core_apply_one_spec(Expr* spec, void (*action)(const char*), const char* head);

/* head::ssym ("e is not a symbol or a string.") for a Clear / ClearAll /
 * Remove / Protect / Unprotect argument that names no symbol (audit Clear#2,
 * ClearAll#5, Remove#3, Protect#2, Unprotect#3).  The argument is skipped. */
static void core_ssym_message(const char* head, const Expr* e) {
    char* es = expr_to_string_outputform((Expr*)e);
    mth_message(head, "ssym", "%s is not a symbol or a string.", es ? es : "");
    free(es);
}

/* Clear's action for a pattern-matched name: drop values unless Protected. */
static void core_clear_values_one(const char* name) {
    if (!name || (get_attributes(name) & ATTR_PROTECTED)) return;
    symtab_clear_symbol(name);
}

Expr* builtin_clear(Expr* res) {
    if (res->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < res->data.function.arg_count; i++) {
            Expr* arg = res->data.function.args[i];
            if (arg->type == EXPR_SYMBOL) {
                /* A Protected symbol keeps its values (audit Clear#1: Clear
                 * wiped them).  A string pattern skips such symbols silently. */
                if (get_attributes(arg->data.symbol.name) & ATTR_PROTECTED) {
                    mth_message("Clear", "wrsym", "Symbol %s is Protected.",
                                arg->data.symbol.name);
                    continue;
                }
                symtab_clear_symbol(arg->data.symbol.name);
            } else if (arg->type == EXPR_STRING) {
                /* Clear["x*"]: every matching symbol that is not Protected. */
                core_apply_one_spec(arg, core_clear_values_one, NULL);
            } else {
                core_ssym_message("Clear", arg);
            }
        }
        return expr_new_symbol(SYM_Null);
    }
    return NULL;
}

/* Unset[lhs] / `lhs =.`: remove the single rule whose left-hand side is
 * `lhs` (up to renaming of bound pattern variables). A bare symbol clears
 * its OwnValue; a function form clears the matching DownValue on the head
 * symbol. Unset carries HoldFirst, so `lhs` arrives unevaluated; its
 * arguments are evaluated here exactly as Set evaluates them, so `f[i] =.`
 * with i = 2 removes the f[2] rule that `f[i] = v` installed. */
static Expr* unset_lhs(Expr* lhs);

Expr* builtin_unset(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }
    bool freed = false;
    Expr* target = eval_assignment_target(res->data.function.args[0], &freed);
    Expr* ret = unset_lhs(target);
    if (freed) expr_free(target);
    return ret;
}

static Expr* unset_lhs(Expr* lhs) {

    const char* symbol_name = NULL;
    bool own_value = false;

    /* {a, b, ...} =. unsets each element, giving {Null, ...} (audit Unset#1:
     * the List head was taken for an ordinary, Protected, function head). */
    if (head_is(lhs, SYM_List)) {
        size_t n = lhs->data.function.arg_count;
        Expr* out = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
        for (size_t i = 0; i < n; i++) {
            Expr* r = unset_lhs(lhs->data.function.args[i]);
            out->data.function.args[i] = r ? r : expr_new_symbol(SYM_DollarFailed);
        }
        return out;
    }

    /* InitializationValue[$x] =. removes a saved setting (settings.c). */
    if (head_is(lhs, SYM_InitializationValue)) return settings_unset(lhs);

#if UP_VALUES
    /* Format[lhs] =. / Format[lhs, form] =. removes the display rules that
     * Format[lhs] = rhs installed on lhs's tag (audit Format#2,
     * FormatValues#1: it reported Format itself as Protected). */
    if (head_is(lhs, SYM_Format) &&
        (lhs->data.function.arg_count == 1 || lhs->data.function.arg_count == 2)) {
        Expr* target = lhs->data.function.args[0];
        const Expr* t = target;
        while (t && t->type == EXPR_FUNCTION) t = t->data.function.head;
        const char* tag = (t && t->type == EXPR_SYMBOL) ? t->data.symbol.name : NULL;
        if (tag) {
            if (get_attributes(tag) & ATTR_PROTECTED) {
                mth_message("Unset", "wrsym", "Symbol %s is Protected.", tag);
                return expr_new_symbol(SYM_DollarFailed);
            }
            Expr* form = lhs->data.function.arg_count == 2 ? lhs->data.function.args[1] : NULL;
            bool removed = false;
            if (form && form->type == EXPR_SYMBOL && form->data.symbol.name == SYM_OutputForm) {
                removed = symtab_remove_format_value(tag, target);
            } else {
                Expr* form_pat = form ? expr_copy(form)
                    : expr_new_function(expr_new_symbol(SYM_Pattern),
                          (Expr*[]){ expr_new_symbol(SYM_FormatType),
                                     expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
                Expr* mb = expr_new_function(expr_new_symbol(SYM_MakeBoxes),
                                             (Expr*[]){ expr_copy(target), form_pat }, 2);
                removed = symtab_remove_format_value(tag, mb);
                expr_free(mb);
                if (!form) removed = symtab_remove_format_value(tag, target) || removed;
            }
            if (removed) { eval_clock_bump(); return expr_new_symbol(SYM_Null); }
            char* shown = expr_to_string_outputform(lhs);
            mth_message("Unset", "norep", "Assignment on %s for %s not found.", tag, shown ? shown : "");
            free(shown);
            return expr_new_symbol(SYM_DollarFailed);
        }
    }
#endif

    /* s[key] =. on a symbol holding an Association removes that key, the
     * inverse of the s[key] = v sugar in eval.c's Set (a key spelled Key[k]
     * names k).  The key was evaluated by eval_assignment_target. */
    if (lhs->type == EXPR_FUNCTION && lhs->data.function.arg_count == 1 &&
        lhs->data.function.head->type == EXPR_SYMBOL) {
        Rule* ov = symtab_get_own_values(lhs->data.function.head->data.symbol.name);
        if (ov && ov->replacement && is_association(ov->replacement)) {
            Expr* key = lhs->data.function.args[0];
            if (head_is(key, SYM_Key) && key->data.function.arg_count == 1)
                key = key->data.function.args[0];
            Expr* klist = expr_new_function(expr_new_symbol(SYM_List),
                                            (Expr*[]){ expr_copy(key) }, 1);
            Expr* updated = assoc_drop_keys_from_symbol("Unset", lhs->data.function.head, klist);
            expr_free(klist);
            if (updated) { expr_free(updated); return expr_new_symbol(SYM_Null); }
            return expr_new_symbol(SYM_DollarFailed);
        }
    }

    if (lhs->type == EXPR_SYMBOL) {
        symbol_name = lhs->data.symbol.name;
        own_value = true;
    } else if (symtab_innermost_head(lhs) ||
               (lhs->type == EXPR_FUNCTION && lhs->data.function.head->type == EXPR_SYMBOL &&
                lhs->data.function.head->data.symbol.name == SYM_Condition &&
                lhs->data.function.arg_count == 2 &&
                symtab_innermost_head(lhs->data.function.args[0]))) {
        /* f[a][b] =. / f[x_][y_] /; c =. : a SubValue of the innermost head. */
        Expr* inner = (lhs->data.function.head->type == EXPR_SYMBOL) ? lhs->data.function.args[0] : lhs;
        const char* sub_sym = symtab_innermost_head(inner);
        if (get_attributes(sub_sym) & ATTR_PROTECTED) {
            mth_message("Unset", "wrsym", "Symbol %s is Protected.", sub_sym);
            return expr_new_symbol(SYM_DollarFailed);
        }
        if (!symtab_remove_matching_sub_value(sub_sym, lhs)) {
            char* shown = expr_to_string_outputform(lhs);
            mth_message("Unset", "norep", "Assignment on %s for %s not found.", sub_sym, shown ? shown : "");
            free(shown);
            return expr_new_symbol(SYM_DollarFailed);
        }
        return expr_new_symbol(SYM_Null);
    } else if (lhs->type == EXPR_FUNCTION &&
               lhs->data.function.head &&
               lhs->data.function.head->type == EXPR_SYMBOL) {
        const char* head = lhs->data.function.head->data.symbol.name;
        /* `f[x_] /; cond =.` parses to Unset[Condition[f[x_], cond]]; the
         * stored rule is keyed by the inner head, so resolve through it. */
        if (head == SYM_Condition && lhs->data.function.arg_count == 2) {
            Expr* inner = lhs->data.function.args[0];
            if (inner->type == EXPR_SYMBOL) {
                symbol_name = inner->data.symbol.name;
                own_value = true;
            } else if (inner->type == EXPR_FUNCTION &&
                       inner->data.function.head &&
                       inner->data.function.head->type == EXPR_SYMBOL) {
                symbol_name = inner->data.function.head->data.symbol.name;
            } else {
                return NULL;
            }
        } else {
            symbol_name = head;
        }
    } else {
        /* e.g. Unset[5] -- not an assignable left-hand side: ::setraw and
         * $Failed, as the reference does (audit Unset#3). */
        char* shown = expr_to_string_outputform(lhs);
        mth_message("Unset", "setraw", "Cannot unset object %s.", shown ? shown : "");
        free(shown);
        return expr_new_symbol(SYM_DollarFailed);
    }

#if UP_VALUES
    /* FormatValues[f] =. clears the display rules of f (FeynCalc's Write2
     * restores FortranForm this way). */
    if (symbol_name == SYM_FormatValues && lhs->data.function.arg_count == 1 &&
        lhs->data.function.args[0]->type == EXPR_SYMBOL) {
        symtab_set_format_values(lhs->data.function.args[0]->data.symbol.name, NULL);
        return expr_new_symbol(SYM_Null);
    }
#endif

    /* N[x] =. / N[x, p] =. removes the NValue that N[x] = v installed on the
     * tag x (audit Unset#2: it reported N itself as Protected).  N[x] is
     * stored as N[x, {MachinePrecision, MachinePrecision}] (install_n_value). */
    if (symbol_name == SYM_N && (lhs->data.function.arg_count == 1 ||
                                 lhs->data.function.arg_count == 2)) {
        const Expr* x = lhs->data.function.args[0];
        const char* tag = (x->type == EXPR_SYMBOL) ? x->data.symbol.name
                        : (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL)
                          ? x->data.function.head->data.symbol.name : NULL;
        if (tag) {
            if (get_attributes(tag) & ATTR_PROTECTED) {
                mth_message("Unset", "wrsym", "Symbol %s is Protected.", tag);
                return expr_new_symbol(SYM_DollarFailed);
            }
            Expr* pat;
            if (lhs->data.function.arg_count == 1) {
                Expr* mp = expr_new_function(expr_new_symbol(SYM_List),
                               (Expr*[]){ expr_new_symbol(SYM_MachinePrecision),
                                          expr_new_symbol(SYM_MachinePrecision) }, 2);
                pat = expr_new_function(expr_new_symbol(SYM_N),
                               (Expr*[]){ expr_copy((Expr*)x), mp }, 2);
            } else {
                pat = expr_copy(lhs);
            }
            bool ok = symtab_remove_n_value(tag, pat);
            expr_free(pat);
            if (ok) return expr_new_symbol(SYM_Null);
            char* shown = expr_to_string_outputform(lhs);
            mth_message("Unset", "norep", "Assignment on %s for %s not found.", tag, shown ? shown : "");
            free(shown);
            return expr_new_symbol(SYM_DollarFailed);
        }
    }

    /* f::tag =. removes the message: the rule is stored on MessageName
     * (Protected), but it is f's definition, so f's protection is the one that
     * counts -- as for Set (assignment_target_symbol).  It reported
     * MessageName as Protected.  An unset usage of a symbol that is not a
     * built-in also drops the docstring f::usage = "..." registered. */
    if (symbol_name == SYM_MessageName && lhs->type == EXPR_FUNCTION &&
        lhs->data.function.arg_count >= 2 &&
        lhs->data.function.args[0]->type == EXPR_SYMBOL) {
        const char* tag = lhs->data.function.args[0]->data.symbol.name;
        if (get_attributes(tag) & ATTR_PROTECTED) {
            mth_message("Unset", "wrsym", "Symbol %s is Protected.", tag);
            return expr_new_symbol(SYM_DollarFailed);
        }
        if (symtab_remove_matching_rule(SYM_MessageName, lhs, false)) {
            const Expr* t = lhs->data.function.args[1];
            if (lhs->data.function.arg_count == 2 && t->type == EXPR_STRING &&
                strcmp(t->data.string, "usage") == 0) {
                SymbolDef* d = symtab_lookup(tag);
                if (d && !d->builtin_func && !d->is_system) symtab_set_docstring(tag, NULL);
            }
            return expr_new_symbol(SYM_Null);
        }
        char* shown = expr_to_string_outputform(lhs);
        mth_message("Unset", "norep", "Assignment on %s for %s not found.", tag, shown ? shown : "");
        free(shown);
        return expr_new_symbol(SYM_DollarFailed);
    }

    /* Default[f, ...] =. removes a Default value of f: the rule is stored on
     * Default (Protected), but it is f's definition, so f's protection is the
     * one that counts -- as for Set. */
    if (symbol_name == SYM_Default && lhs->type == EXPR_FUNCTION &&
        lhs->data.function.arg_count >= 1 &&
        lhs->data.function.args[0]->type == EXPR_SYMBOL) {
        const char* tag = lhs->data.function.args[0]->data.symbol.name;
        if (get_attributes(tag) & ATTR_PROTECTED) {
            mth_message("Unset", "wrsym", "Symbol %s is Protected.", tag);
            return expr_new_symbol(SYM_DollarFailed);
        }
        if (symtab_remove_matching_rule(SYM_Default, lhs, false))
            return expr_new_symbol(SYM_Null);
        char* shown = expr_to_string_outputform(lhs);
        mth_message("Unset", "norep", "Assignment on %s for %s not found.", tag, shown ? shown : "");
        free(shown);
        return expr_new_symbol(SYM_DollarFailed);
    }

    /* Protected symbols (every builtin among them) cannot be Unset,
     * mirroring Set's wrsym guard. */
    uint32_t attrs = get_attributes(symbol_name);
    if (attrs & ATTR_PROTECTED) {
        /* $Failed, as for a missing rule (audit Unset#4). */
        mth_message("Unset", "wrsym", "Symbol %s is Protected.", symbol_name);
        return expr_new_symbol(SYM_DollarFailed);
    }

    if (own_value && lhs->type == EXPR_SYMBOL) {
        /* x =. removes every OwnValue of x, the conditional ones (x := v /; c,
         * stored as x /; c :> v) included, as the reference does. */
        SymbolDef* d = symtab_get_def(symbol_name);
        size_t n = 0;
        for (Rule* r = d->own_values; r; r = r->next) n++;
        if (n > 1 || (n == 1 && d->own_values->pattern->type != EXPR_SYMBOL)) {
            Expr** pats = malloc(n * sizeof(Expr*));
            size_t k = 0;
            for (Rule* r = d->own_values; r; r = r->next) pats[k++] = expr_copy(r->pattern);
            for (k = 0; k < n; k++) {
                symtab_remove_matching_rule(symbol_name, pats[k], true);
                expr_free(pats[k]);
            }
            free(pats);
            return expr_new_symbol(SYM_Null);
        }
    }
    /* A symbol with no value unsets silently (x =. is Null), but a rule that
     * is not there is ::norep and $Failed, as in the reference: h[2] =. with
     * no h[2] rule, and so the h[2] of {h[1], h[2]} =. (issue #155 review). */
    if (!symtab_remove_matching_rule(symbol_name, lhs, own_value) && !own_value) {
        char* shown = expr_to_string_outputform(lhs);
        mth_message("Unset", "norep", "Assignment on %s for %s not found.",
                    symbol_name, shown ? shown : "");
        free(shown);
        return expr_new_symbol(SYM_DollarFailed);
    }
    return expr_new_symbol(SYM_Null);
}

/* ============================================================
 * ClearAll / Remove / Protect / Unprotect
 *
 * The four symbol-management builtins share an argument shape: each
 * argument is a symbol, a string naming a symbol, or a List of such
 * specs (e.g. ClearAll[{a, b}]). All four carry HoldAll so the symbols
 * arrive at the builtin unevaluated.
 * ============================================================ */

/* Extract a symbol name from a spec element, or NULL if it is neither a
 * bare symbol nor a string. */
static const char* core_symbol_name_of(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name;
    if (e->type == EXPR_STRING) return e->data.string;
    return NULL;
}

/* ClearAll[s]: drop all OwnValues/DownValues, attributes and the usage
 * message (docstring) for s -- unless s is Protected, which ClearAll never
 * touches. The builtin C function pointer (if any) is left intact; the
 * Protected guard already shields every builtin.  A Locked s (not Protected)
 * is refused whole with ClearAll::locked, its values kept, as the reference
 * does -- also when a string pattern names it (issue #170). */
static void core_clear_all_one(const char* name) {
    if (!name) return;
    uint32_t attrs = get_attributes(name);
    if (attrs & ATTR_PROTECTED) return;
    if (attrs & ATTR_LOCKED) {
        mth_message("ClearAll", "locked", "Symbol %s is locked.", context_display_name(name));
        return;
    }

    symtab_clear_symbol(name);          /* values */
    SymbolDef* def = symtab_get_def(name);
    if (def->attributes != 0 || def->numeric_q) {   /* attributes, NumericQ[s] = True */
        attr_note_change(def->attributes, 0);
        def->attributes = 0;
        def->numeric_q = 0;
        eval_rule_epoch_bump();
    }
    if (def->docstring) {               /* usage / messages */
        free(def->docstring);
        def->docstring = NULL;
    }
    symtab_clear_messages(name);        /* every s::tag, not only usage */
    if (symtab_get_options(name))       /* Options[s] (audit ClearAll#1) */
        symtab_set_options(name, NULL);
    symtab_remove_default_values(name); /* Default[s, ...] (audit ClearAll#3) */
}

/* Remove[s]: delete the symbol's definition entirely. The Protected guard
 * is what keeps Remove from ever deleting a builtin. */
static void core_remove_one(const char* name) {
    if (!name) return;
    uint32_t attrs = get_attributes(name);
    if (attrs & ATTR_LOCKED) {       /* before Protected, as the reference */
        mth_message("Remove", "rmlck", "Symbol %s is Locked and cannot be removed.",
                    context_display_name(name));
        return;
    }
    if (attrs & ATTR_PROTECTED) {
        mth_message("Remove", "rmptc", "Symbol %s is Protected and cannot be removed.",
                    context_display_name(name));
        return;
    }
    symtab_clear_messages(name);
    symtab_remove_default_values(name); /* Default[s, ...] (audit Remove#2) */
    symtab_remove_symbol(name);
}

/* Protect::locked: a Locked symbol's Protected state cannot change.  The
 * reference reports it under Protect for Unprotect too (issue #170). */
static bool core_protect_refuse_locked(const char* name, const SymbolDef* def) {
    if (!(def->attributes & ATTR_LOCKED)) return false;
    mth_message("Protect", "locked", "Symbol %s is locked.", context_display_name(name));
    return true;
}

/* Protect[s]: set the Protected attribute. Returns true iff the bit was
 * newly set (so the caller can report the changed name, as WL does). */
static bool core_protect_one(const char* name) {
    if (!name) return false;
    SymbolDef* def = symtab_get_def(name);
    if (core_protect_refuse_locked(name, def)) return false;
    if (def->attributes & ATTR_PROTECTED) return false;
    def->attributes |= ATTR_PROTECTED;
    eval_rule_epoch_bump();
    return true;
}

/* Unprotect[s]: clear the Protected attribute. Returns true iff the bit
 * was actually cleared. */
static bool core_unprotect_one(const char* name) {
    if (!name) return false;
    SymbolDef* def = symtab_get_def(name);
    if (core_protect_refuse_locked(name, def)) return false;
    if (!(def->attributes & ATTR_PROTECTED)) return false;
    def->attributes &= ~ATTR_PROTECTED;
    eval_rule_epoch_bump();
    return true;
}

/* Apply `action` to every symbol spec in `res`'s argument list, where a
 * spec is a symbol/string or a flat List of them. Used by ClearAll and
 * Remove, which both return Null. */
/* Apply `action` to the symbol(s) one spec names.  A symbol names itself.
 * A string is a Names-style pattern ("x*", "ctx`*", or a plain name, with or
 * without its context) and names every symbol Names[spec] would list; when it
 * names none, `head` (if non-NULL) emits head::rmnsm. */
static void core_apply_one_spec(Expr* spec, void (*action)(const char*), const char* head) {
    if (spec->type == EXPR_SYMBOL) { action(spec->data.symbol.name); return; }
    if (spec->type != EXPR_STRING) {
        if (head) core_ssym_message(head, spec);
        return;
    }
    size_t n = 0;
    char** keys = names_match_keys(spec, &n);
    /* Only Remove reports a string pattern that matches nothing. */
    if (n == 0 && head && strcmp(head, "Remove") == 0)
        mth_message(head, "rmnsm", "There are no symbols matching \"%s\".", spec->data.string);
    for (size_t k = 0; k < n; k++) action(keys[k]);
    names_free_keys(keys, n);
}

static Expr* core_apply_symbol_action(Expr* res, void (*action)(const char*), const char* nomatch_head) {
    if (res->type != EXPR_FUNCTION) return NULL;
    for (size_t i = 0; i < res->data.function.arg_count; i++) {
        Expr* arg = res->data.function.args[i];
        if (head_is(arg, SYM_List)) {
            for (size_t j = 0; j < arg->data.function.arg_count; j++)
                core_apply_one_spec(arg->data.function.args[j], action, nomatch_head);
        } else {
            core_apply_one_spec(arg, action, nomatch_head);
        }
    }
    return expr_new_symbol(SYM_Null);
}

Expr* builtin_clear_all(Expr* res) {
    /* An explicitly named Protected symbol is reported (audit ClearAll#4);
     * core_clear_all_one then leaves it untouched, as it does silently for a
     * Protected symbol matched by a string pattern. */
    if (res->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < res->data.function.arg_count; i++) {
            const Expr* arg = res->data.function.args[i];
            size_t n = head_is((Expr*)arg, SYM_List) ? arg->data.function.arg_count : 1;
            for (size_t j = 0; j < n; j++) {
                const Expr* e = head_is((Expr*)arg, SYM_List) ? arg->data.function.args[j] : arg;
                if (e->type == EXPR_SYMBOL &&
                    (get_attributes(e->data.symbol.name) & ATTR_PROTECTED))
                    mth_message("ClearAll", "wrsym", "Symbol %s is Protected.",
                                e->data.symbol.name);
            }
        }
    }
    return core_apply_symbol_action(res, core_clear_all_one, "ClearAll");
}

Expr* builtin_remove(Expr* res) {
    return core_apply_symbol_action(res, core_remove_one, "Remove");
}

/* Shared driver for Protect / Unprotect. Walks the spec arguments,
 * applies the change, and returns a List of the names (as strings) whose
 * Protected state actually changed -- matching WL's return value. */
static Expr* core_protect_unprotect(Expr* res, bool protecting) {
    if (res->type != EXPR_FUNCTION) return NULL;

    Expr** changed = NULL;
    size_t count = 0, cap = 0;

    for (size_t i = 0; i < res->data.function.arg_count; i++) {
        Expr* arg = res->data.function.args[i];
        size_t n = head_is(arg, SYM_List) ? arg->data.function.arg_count : 1;
        for (size_t j = 0; j < n; j++) {
            Expr* spec = head_is(arg, SYM_List) ? arg->data.function.args[j] : arg;
            /* A string is a Names-style pattern ("xa*", "ctx`*", or a plain
             * name), naming every symbol Names[spec] lists -- never a new
             * symbol called "xa*" (audit Protect#1, Unprotect#1). */
            char** keys = NULL;
            size_t nk = 0;
            const char* one = NULL;
            if (spec->type == EXPR_STRING) keys = names_match_keys(spec, &nk);
            else { one = core_symbol_name_of(spec); nk = one ? 1 : 0; }
            /* A string that names no symbol is a valid pattern matching
             * nothing (Protect["nomatch*"] is {}), not a malformed spec;
             * names_match_keys answers NULL for it, so test the type. */
            if (spec->type != EXPR_STRING && !one)
                core_ssym_message(protecting ? "Protect" : "Unprotect", spec);
            for (size_t k = 0; k < nk; k++) {
                const char* name = keys ? keys[k] : one;
                bool did = protecting ? core_protect_one(name)
                                      : core_unprotect_one(name);
                if (did) {
                    if (count == cap) {
                        cap = cap ? cap * 2 : 4;
                        changed = realloc(changed, cap * sizeof(Expr*));
                    }
                    changed[count++] = expr_new_string(keys ? context_display_name(name) : name);
                }
            }
            if (keys) names_free_keys(keys, nk);
        }
    }

    Expr* list = expr_new_function(expr_new_symbol(SYM_List), changed, count);
    free(changed);
    return list;
}

Expr* builtin_protect(Expr* res) {
    return core_protect_unprotect(res, true);
}

Expr* builtin_unprotect(Expr* res) {
    return core_protect_unprotect(res, false);
}

Expr* builtin_length(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1) {
        Expr* arg = res->data.function.args[0];
        int64_t len = 0;
        if (expr_is_number_atom(arg)) {
            len = 0;                 /* Rational/Complex: an atom, no parts */
        } else if (arg->type == EXPR_FUNCTION) {
            len = (int64_t)arg->data.function.arg_count;
        } else {
            /* A payload kind registered in ds_ops: NDArray (numpy len(): the
             * leading-axis length), SparseArray, LinkedList (O(1)). */
            const DsOps* ops = ds_ops(arg->type);
            if (ops && ops->length) len = ops->length(arg);
        }
        return expr_new_integer(len);
    }
    return NULL;
}

#define DIMENSIONS_MAX_DEPTH 64

/* A non-plain level inside a nest: core_nest_dims leaves those to the
 * callers' own walkers. */
static bool nest_special(const Expr* x) {
    return x->type == EXPR_LINKEDLIST || x->type == EXPR_NDARRAY || x->type == EXPR_SPARSE;
}

/* core_nest_dims (core.h).  The candidate shape is read down the first-element
 * spine, then every node is checked against it with an explicit stack (no
 * recursion, so a nest 10^5 deep is fine): a node at level L < d that is not
 * an h-expression of length dims[L] cuts the depth to L.  Dimensions used to
 * stop at 64 levels and ArrayQ at 32 (audit Dimensions#2, ArrayQ#1). */
int64_t core_nest_dims(const Expr* e, const char* h, int64_t max_depth,
                       int64_t** dims_out, bool* full) {
    *dims_out = NULL;
    *full = false;
    const char* hs = intern_symbol(h);
    size_t cap = 16, d = 0;
    int64_t* dims = malloc(cap * sizeof(int64_t));
    if (!dims) return -1;
    const Expr* node = e;
    while ((int64_t)d < max_depth && head_is((Expr*)node, hs)) {
        if (d == cap) {
            int64_t* nd = realloc(dims, 2 * cap * sizeof(int64_t));
            if (!nd) { free(dims); return -1; }
            dims = nd; cap *= 2;
        }
        size_t n = node->data.function.arg_count;
        dims[d++] = (int64_t)n;
        if (n == 0) break;
        node = node->data.function.args[0];
        if (hs == SYM_List && nest_special(node)) { free(dims); return -1; }
    }
    if (d == 0) { free(dims); return 0; }

    typedef struct { const Expr* x; size_t level; } NestItem;
    size_t scap = 64, sn = 0;
    NestItem* st = malloc(scap * sizeof(NestItem));
    if (!st) { free(dims); return -1; }
    bool is_full = true;
    st[sn].x = e; st[sn].level = 0; sn++;
    while (sn > 0) {
        NestItem it = st[--sn];
        if (it.level > d) continue;                    /* cut off since pushed */
        if (it.level == d) {
            if (head_is((Expr*)it.x, hs) || (hs == SYM_List && nest_special(it.x)))
                is_full = false;
            continue;
        }
        if (hs == SYM_List && nest_special(it.x)) { free(st); free(dims); return -1; }
        if (!head_is((Expr*)it.x, hs) ||
            (int64_t)it.x->data.function.arg_count != dims[it.level]) {
            d = it.level;
            is_full = false;
            continue;
        }
        size_t n = it.x->data.function.arg_count;
        if (it.level + 1 > d) continue;
        for (size_t i = n; i > 0; i--) {
            if (sn == scap) {
                NestItem* ns = realloc(st, 2 * scap * sizeof(NestItem));
                if (!ns) { free(st); free(dims); return -1; }
                st = ns; scap *= 2;
            }
            st[sn].x = it.x->data.function.args[i - 1];
            st[sn].level = it.level + 1;
            sn++;
        }
    }
    free(st);
    if (d == 0) { free(dims); return 0; }
    *dims_out = dims;
    *full = is_full;
    return (int64_t)d;
}

/*
 * get_dimensions:
 * Recursively determines the dimensions of a rectangular nested structure
 * whose every level shares the head named by head_name. Stops as soon as
 * the structure becomes ragged (sub-arrays differ in shape) or once
 * max_depth levels have been recorded. Returns the number of dimensions
 * written into dims (which must hold at least max_depth slots).
 */
/* A LinkedList level of a nest of Lists or LinkedLists (each stands for the
 * List of its elements): its length, then -- when every element has one
 * common shape -- the elements' dimensions, read in place. */
static int get_dimensions_ll(Expr* e, int64_t* dims, int max_depth);

static int seq_dimensions(Expr* e, int64_t* dims, int max_depth) {
    if (e->type == EXPR_LINKEDLIST) return get_dimensions_ll(e, dims, max_depth);
    if (max_depth <= 0 || !head_is(e, SYM_List)) return 0;
    dims[0] = (int64_t)e->data.function.arg_count;
    if (dims[0] == 0 || max_depth == 1) return 1;
    int64_t sub[DIMENSIONS_MAX_DEPTH];
    int sd = seq_dimensions(e->data.function.args[0], sub, max_depth - 1);
    if (sd == 0) return 1;
    for (size_t i = 1; i < e->data.function.arg_count; i++) {
        int64_t cur[DIMENSIONS_MAX_DEPTH];
        int cd = seq_dimensions(e->data.function.args[i], cur, max_depth - 1);
        if (cd != sd) return 1;
        for (int j = 0; j < sd; j++) if (cur[j] != sub[j]) return 1;
    }
    for (int i = 0; i < sd; i++) dims[i + 1] = sub[i];
    return sd + 1;
}

static int get_dimensions_ll(Expr* e, int64_t* dims, int max_depth) {
    if (max_depth <= 0) return 0;
    const LinkedList* ll = e->data.llist;
    int64_t n = ll_length(ll);
    dims[0] = n;
    if (n == 0 || max_depth == 1 || ll_kind(ll) != LL_BOXED) return 1;
    int64_t sub[DIMENSIONS_MAX_DEPTH];
    int sd = seq_dimensions((Expr*)ll_peek_boxed(ll, 0), sub, max_depth - 1);
    if (sd == 0) return 1;
    for (int64_t i = 1; i < n; i++) {
        int64_t cur[DIMENSIONS_MAX_DEPTH];
        int cd = seq_dimensions((Expr*)ll_peek_boxed(ll, i), cur, max_depth - 1);
        if (cd != sd) return 1;
        for (int j = 0; j < sd; j++) if (cur[j] != sub[j]) return 1;
    }
    for (int i = 0; i < sd; i++) dims[i + 1] = sub[i];
    return sd + 1;
}

static int get_dimensions(Expr* e, int64_t* dims, int max_depth, const char* head_name) {
    if (max_depth <= 0) return 0;
    if (!head_is(e, intern_symbol(head_name))) {
        return 0;
    }
    /* a List level whose elements include LinkedLists: they count as Lists */
    if (intern_symbol(head_name) == SYM_List) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (e->data.function.args[i]->type == EXPR_LINKEDLIST)
                return seq_dimensions(e, dims, max_depth);
    }

    dims[0] = (int64_t)e->data.function.arg_count;
    if (dims[0] == 0 || max_depth == 1) return 1;

    int64_t sub_dims[DIMENSIONS_MAX_DEPTH];
    int sub_depth = get_dimensions(e->data.function.args[0], sub_dims, max_depth - 1, head_name);

    if (sub_depth == 0) return 1;

    for (size_t i = 1; i < e->data.function.arg_count; i++) {
        int64_t cur_dims[DIMENSIONS_MAX_DEPTH];
        int cur_depth = get_dimensions(e->data.function.args[i], cur_dims, max_depth - 1, head_name);

        if (cur_depth != sub_depth) return 1;
        for (int j = 0; j < sub_depth; j++) {
            if (cur_dims[j] != sub_dims[j]) return 1;
        }
    }

    for (int i = 0; i < sub_depth; i++) {
        dims[i + 1] = sub_dims[i];
    }
    return sub_depth + 1;
}

Expr* builtin_dimensions(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;

    /* Determine the level cap from the optional second argument. */
    int max_depth = DIMENSIONS_MAX_DEPTH;
    int64_t want_depth = INT64_MAX;     /* the uncapped walker's cap */
    if (argc == 2) {
        Expr* n = res->data.function.args[1];
        int64_t nv;
        if (n->type == EXPR_INTEGER) {
            nv = n->data.integer;
        } else if ((n->type == EXPR_SYMBOL && n->data.symbol.name == SYM_Infinity) ||
                   (head_is(n, SYM_DirectedInfinity) &&
                   n->data.function.arg_count == 1 &&
                   n->data.function.args[0]->type == EXPR_INTEGER &&
                   n->data.function.args[0]->data.integer == 1)) {
            /* Dimensions[expr, Infinity] -> use the full depth cap. */
            nv = DIMENSIONS_MAX_DEPTH;
        } else {
            return NULL;
        }
        if (nv < 0) return NULL;
        want_depth = n->type == EXPR_INTEGER ? nv : INT64_MAX;
        if (nv > DIMENSIONS_MAX_DEPTH) nv = DIMENSIONS_MAX_DEPTH;
        max_depth = (int)nv;
    }

    Expr* arg = res->data.function.args[0];
    /* A plain nest: the uncapped walker (core_nest_dims). */
    if (arg->type == EXPR_FUNCTION && !expr_is_number_atom(arg) &&
        arg->data.function.head->type == EXPR_SYMBOL && !ds_ops(arg->type)) {
        int64_t* nd = NULL;
        bool full;
        int64_t k = core_nest_dims(arg, arg->data.function.head->data.symbol.name,
                                   want_depth, &nd, &full);
        if (k >= 0) {
            Expr** da = malloc(sizeof(Expr*) * (size_t)(k > 0 ? k : 1));
            for (int64_t i = 0; i < k; i++) da[i] = expr_new_integer(nd[i]);
            Expr* r = expr_new_function(expr_new_symbol(SYM_List), da, (size_t)k);
            free(da); free(nd);
            return r;
        }
    }
    int depth = 0;
    int64_t dims[DIMENSIONS_MAX_DEPTH];
    const DsOps* dops = ds_ops(arg->type);
    if (dops && dops->dims) {
        /* O(1): rank/dims are stored directly on a packed or sparse array. */
        depth = dops->dims(arg, dims, max_depth);
    } else if (arg->type == EXPR_LINKEDLIST) {
        depth = get_dimensions_ll(arg, dims, max_depth);
    } else if (max_depth > 0 && arg->type == EXPR_FUNCTION && !expr_is_number_atom(arg) &&
        arg->data.function.head->type == EXPR_SYMBOL) {
        /* a Rational/Complex number is an atom: Dimensions[3/4] is {} */
        depth = get_dimensions(arg, dims, max_depth, arg->data.function.head->data.symbol.name);
    }

    Expr** dim_args = (depth > 0) ? malloc(sizeof(Expr*) * (size_t)depth) : NULL;
    for (int i = 0; i < depth; i++) {
        dim_args[i] = expr_new_integer(dims[i]);
    }

    Expr* ret = expr_new_function(expr_new_symbol(SYM_List), dim_args, (size_t)depth);
    free(dim_args);
    return ret;
}

/*
 * is_hold_head:
 * Returns true if the symbol name is one of the standard hold wrappers
 * that ReleaseHold should strip.
 */
static bool is_hold_head(const char* name) {
    return name == SYM_Hold || name == SYM_HoldForm ||
           name == SYM_HoldPattern || name == SYM_HoldComplete;
}

/*
 * release_hold_recursive:
 * Traverses the expression tree and replaces any Hold/HoldForm/HoldPattern/
 * HoldComplete wrapper with its contents. Does NOT recurse into the
 * replacement contents (only removes one layer).
 * Returns a new expression (caller owns it).
 */
static Expr* release_hold_recursive(Expr* e) {
    if (!e) return NULL;

    /* Check if e itself is a hold wrapper */
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        is_hold_head(e->data.function.head->data.symbol.name)) {
        /* Strip the wrapper: for single arg, return the arg as-is (copy).
         * For multiple args, wrap in Sequence. */
        if (e->data.function.arg_count == 1) {
            return expr_copy(e->data.function.args[0]);
        } else {
            /* Multiple args: wrap in Sequence */
            Expr** args = malloc(sizeof(Expr*) * e->data.function.arg_count);
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                args[i] = expr_copy(e->data.function.args[i]);
            }
            Expr* seq = expr_new_function(expr_new_symbol(SYM_Sequence), args, e->data.function.arg_count);
            free(args);
            return seq;
        }
    }

    /* Not a hold wrapper: recurse into the head and the arguments -- one layer
     * at every position, as the reference strips it: ReleaseHold[Hold[f][x]]
     * is f[x] and ReleaseHold[Hold[Hold[f]][x]] is Hold[f][x] (FeynCalc builds
     * Hold[Coefficient][...] and releases it this way). */
    if (e->type == EXPR_FUNCTION) {
        Expr* new_head = release_hold_recursive(e->data.function.head);
        bool changed = !expr_eq(new_head, e->data.function.head);
        Expr** new_args = malloc(sizeof(Expr*) * e->data.function.arg_count);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            new_args[i] = release_hold_recursive(e->data.function.args[i]);
            if (!expr_eq(new_args[i], e->data.function.args[i])) {
                changed = true;
            }
        }
        if (changed) {
            Expr* result = expr_new_function(new_head, new_args, e->data.function.arg_count);
            free(new_args);
            return result;
        }
        expr_free(new_head);
        /* No changes: free copies and return original copy */
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            expr_free(new_args[i]);
        }
        free(new_args);
        return expr_copy(e);
    }

    /* Atomic expression: return copy */
    return expr_copy(e);
}

/*
 * Chop: replace approximate-real numbers smaller in magnitude than delta
 * by the exact integer 0.
 *
 * Only EXPR_REAL (and EXPR_MPFR when USE_MPFR is enabled) values are
 * candidates for chopping; integers, bigints, rationals, and symbolic
 * subexpressions pass through untouched.
 *
 * "Machine complex" Complex[re, im] -- where both components are
 * machine reals -- gets the Mathematica special case: chopping the
 * real part yields the machine zero 0.0 (preserving the machine-complex
 * shape) rather than the exact integer 0, but chopping the imaginary
 * part drops the whole Complex wrapper so the result is just the
 * machine real `re`. Non-machine Complex[re, im] (e.g. Complex[1, 1.e-12])
 * is recursed into so the outer evaluator's Complex[r, 0]->r simplification
 * still fires.
 */
static bool chop_is_machine_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return false;
}

static double chop_to_double(const Expr* e) {
    if (e->type == EXPR_REAL) return e->data.real;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_get_d(e->data.mpfr, MPFR_RNDN);
#endif
    return 0.0;
}

static Expr* chop_recursive(Expr* e, double delta);
/* ll_walk adapter: Chop of one LinkedList element. */
static Expr* chop_ll_elem(const Expr* el, void* ctx) {
    return chop_recursive((Expr*)el, *(const double*)ctx);
}

static Expr* chop_recursive(Expr* e, double delta) {
    if (!e) return NULL;
    MTH_STACK_CHECK();   /* allocates before it descends: the shared depth guard */
    /* A LinkedList is the List of its elements: chopped element by element
     * into a new LinkedList (the list itself when nothing chops). */
    if (e->type == EXPR_LINKEDLIST) return ll_walk(e, chop_ll_elem, &delta);

    /* Underflow[] is a magnitude below every representable number, so below
     * any positive tolerance; -Underflow[] chops through its Times. */
    if (delta > 0.0 && numeric_is_underflow_expr(e)) return expr_new_integer(0);

    if (chop_is_machine_real(e)) {
        if (fabs(chop_to_double(e)) < delta) {
            return expr_new_integer(0);
        }
        return expr_copy(e);
    }

    Expr *re = NULL, *im = NULL;
    if (is_complex(e, &re, &im)) {
        if (chop_is_machine_real(re) && chop_is_machine_real(im)) {
            double rv = chop_to_double(re);
            double iv = chop_to_double(im);
            bool re_small = fabs(rv) < delta;
            bool im_small = fabs(iv) < delta;

            if (re_small && im_small) {
                return expr_new_integer(0);
            }
            if (im_small) {
                /* Drop the small imaginary part: machine real survives. */
                return expr_copy(re);
            }
            if (re_small) {
                /* Preserve the machine-complex shape with a machine 0.0
                 * for the real part. Constructing Complex[0., im]
                 * directly avoids any re-evaluation that would collapse
                 * the wrapper. */
                Expr* zero = expr_new_real(0.0);
                Expr* im_copy = expr_copy(im);
                return make_complex(zero, im_copy);
            }
            /* Neither component chops: return the Complex unchanged. */
            return expr_copy(e);
        }
        /* Non-machine Complex: recurse into each part and let
         * builtin_complex auto-simplify Complex[r, 0] -> r on the next
         * evaluator pass. */
        Expr* new_re = chop_recursive(re, delta);
        Expr* new_im = chop_recursive(im, delta);
        return make_complex(new_re, new_im);
    }

    if (e->type == EXPR_FUNCTION) {
        size_t n = e->data.function.arg_count;
        Expr** new_args = (n > 0) ? malloc(sizeof(Expr*) * n) : NULL;
        for (size_t i = 0; i < n; i++) {
            new_args[i] = chop_recursive(e->data.function.args[i], delta);
        }
        Expr* result = expr_new_function(expr_copy(e->data.function.head), new_args, n);
        if (new_args) free(new_args);
        return result;
    }

    /* Dense ndarray: chop each element of the (always machine-precision) buffer
     * in place on a private copy. For complex dtypes the real and imaginary
     * components are chopped independently, matching Chop on a Complex atom. */
    if (e->type == EXPR_NDARRAY) {
        Expr* out = expr_copy(e);           /* deep-copies dims + data buffer */
        NDType dt = out->data.ndarray.dtype;
        size_t n = 1;
        for (int i = 0; i < out->data.ndarray.rank; i++)
            n *= (size_t)out->data.ndarray.dims[i];
        for (size_t k = 0; k < n; k++) {
            double kre, kim;
            ndt_get(out->data.ndarray.data, k, dt, &kre, &kim);
            if (fabs(kre) < delta) kre = 0.0;
            if (fabs(kim) < delta) kim = 0.0;
            ndt_set(out->data.ndarray.data, k, dt, kre, kim);
        }
        return out;
    }

    /* Atom (Integer, BigInt, Symbol, String, Rational components): no change. */
    return expr_copy(e);
}

static bool clip_to_double_value(Expr* e, double* out);

/* Convert a delta argument to a positive double tolerance. Accepts
 * Integer, BigInt, Real, MPFR (when enabled), Rational[n, d], and any other
 * real numeric quantity (Pi/10^6, Sqrt[2]/10^6, ...) via numericalize -- the
 * same tolerance Compile[] lowers, so a compiled Chop and the interpreter agree
 * on every tolerance either accepts.  Returns -1.0 if the argument cannot be
 * coerced (a symbol, a complex number). */
static double chop_extract_delta(Expr* d) {
    if (!d) return -1.0;
    if (d->type == EXPR_REAL) return fabs(d->data.real);
    if (d->type == EXPR_INTEGER) return fabs((double)d->data.integer);
    if (d->type == EXPR_BIGINT) return fabs(mpz_get_d(d->data.bigint));
#ifdef USE_MPFR
    if (d->type == EXPR_MPFR) return fabs(mpfr_get_d(d->data.mpfr, MPFR_RNDN));
#endif
    int64_t n, den;
    if (is_rational(d, &n, &den) && den != 0) {
        return fabs((double)n / (double)den);
    }
    double v;
    if (clip_to_double_value(d, &v)) return fabs(v);
    return -1.0;
}

/* Chop over a machine buffer.  A near-zero real chops to the exact Integer 0
 * (chop_recursive), which no uniform Real buffer holds -- so the buffer path is
 * safe only when NOTHING chops, where the answer is the input unchanged.  A
 * chopping array degrades to the exact List path, exactly as ndstruct_clip's
 * exact-bound scan does; the delisted List is mixed (or plain), never re-packs,
 * so no recursion forms.  Complex and int64/bool buffers go straight to the List
 * path (a complex chop can drop to a real or an Integer 0, another non-uniform
 * result; an exact-integer buffer has no machine real to chop). */
static Expr* chop_ndarray(Expr* res, double delta) {
    Expr* a = res->data.function.args[0];
    NDType dt = a->data.ndarray.dtype;
    if (ndt_is_complex(dt) || dt == NDT_INT64 || dt == NDT_BOOL)
        return ndarray_delist_and_reeval(res);
    size_t sz = ndarray_size(a);

    /* Cheap alloc-free scan first: the overwhelmingly common cleanup call chops
     * NOTHING, and then the answer is the input buffer untouched. */
    bool any = false;
    for (size_t k = 0; k < sz; k++) {
        double r, im;
        ndt_get(a->data.ndarray.data, k, dt, &r, &im);
        if (fabs(r) < delta) { any = true; break; }
    }
    if (!any) {
        void* same = malloc(ndt_elem_size(dt) * (sz ? sz : 1));
        if (!same) return ndarray_delist_and_reeval(res);
        memcpy(same, a->data.ndarray.data, ndt_elem_size(dt) * sz);
        return expr_new_ndarray_like(a, a->data.ndarray.rank, a->data.ndarray.dims, same, dt);
    }

    /* Something chops: the result mixes Real with the exact Integer 0, which no
     * uniform buffer holds. For a rank-1 buffer build that mixed List in ONE pass
     * straight off the elements (an all-zero result re-packs to int64 downstream)
     * -- half the work of ndarray_delist_and_reeval's materialise-then-re-Chop,
     * and value-identical to chop_recursive. Higher ranks (rarely Chopped) take
     * the general delist, which nests correctly. */
    if (a->data.ndarray.rank != 1) return ndarray_delist_and_reeval(res);
    Expr** items = malloc(sizeof(Expr*) * (sz ? sz : 1));
    if (!items) return ndarray_delist_and_reeval(res);
    for (size_t k = 0; k < sz; k++) {
        double r, im;
        ndt_get(a->data.ndarray.data, k, dt, &r, &im);
        items[k] = (fabs(r) < delta) ? expr_new_integer(0) : expr_new_real(r);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), items, sz);
    free(items);
    return out;
}

/*
 * builtin_chop:
 * Chop[expr]        replaces approximate real numbers in expr that are
 *                   close to zero by the exact integer 0 (default
 *                   tolerance 10^-10).
 * Chop[expr, delta] uses |delta| as the threshold.
 */
Expr* builtin_chop(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 2) return NULL;

    double delta = 1.0e-10;
    if (argc == 2) {
        double d = chop_extract_delta(res->data.function.args[1]);
        if (d < 0.0) return NULL;
        delta = d;
    }

    /* Chop[ndarray, ...]: scan the flat buffer, keep it if nothing chops. */
    if (is_ndarray(res->data.function.args[0])) return chop_ndarray(res, delta);

    return chop_recursive(res->data.function.args[0], delta);
}

/*
 * Clip: clamp a numeric value to an interval, optionally substituting
 * named replacement values when the input falls outside.
 *
 * Forms supported:
 *   Clip[x]                              -- clamp to [-1, 1]
 *   Clip[x, {min, max}]                  -- clamp to [min, max]
 *   Clip[x, {min, max}, {v_min, v_max}]  -- return v_min when x < min,
 *                                            v_max when x > max,
 *                                            x otherwise
 *
 * The interval endpoints and replacements may be symbolic; Clip only
 * needs to decide which side of `min` / `max` `x` is on, not the
 * algebraic identity of the bounds themselves. The decision is made by
 * numericalizing `x`, `min`, and `max` to machine doubles via the
 * existing `numericalize` machinery. Symbolic constants such as `Pi`
 * are therefore handled (Pi -> ~3.14 -> Clip[Pi] = 1), and the
 * original symbolic `x` is returned when it lies inside the interval
 * (rather than the numeric approximation).
 *
 * Special cases:
 *   - Infinity / -Infinity are handled before numericalization.
 *   - A complex (non-real) input emits Clip::ncompl and the call stays
 *     unevaluated, matching Mathematica.
 *   - When `x`, `min`, or `max` cannot be reduced to a number, the
 *     call stays unevaluated so user-supplied DownValues / pattern
 *     rules can still take over.
 */
static bool clip_to_double_value(Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL)    { *out = e->data.real;            return true; }
    if (e->type == EXPR_BIGINT)  { *out = numeric_mpz_to_double(e->data.bigint); return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN);
        return true;
    }
#endif
    int64_t n, d;
    if (is_rational(e, &n, &d) && d != 0) {
        *out = (double)n / (double)d;
        return true;
    }
    /* Symbolic forms (Pi, E, Sqrt[2], ...) -- ask numericalize. */
    Expr* approx = numericalize(e, numeric_machine_spec());
    if (!approx) return false;
    bool ok = false;
    if (approx->type == EXPR_INTEGER) {
        *out = (double)approx->data.integer; ok = true;
    } else if (approx->type == EXPR_REAL) {
        *out = approx->data.real; ok = !isnan(*out) && !isinf(*out);
    } else if (approx->type == EXPR_BIGINT) {
        *out = numeric_mpz_to_double(approx->data.bigint); ok = true;
#ifdef USE_MPFR
    } else if (approx->type == EXPR_MPFR) {
        *out = mpfr_get_d(approx->data.mpfr, MPFR_RNDN);
        ok = !isnan(*out) && !isinf(*out);
#endif
    } else if (is_rational(approx, &n, &d) && d != 0) {
        *out = (double)n / (double)d; ok = true;
    }
    expr_free(approx);
    return ok;
}

/* True if `e` is a Complex[re, im] with an imaginary part that is
 * provably non-zero. Returns false for plain real numbers and for the
 * (rare) Complex shape whose imaginary part is structurally zero. */
static bool clip_has_imaginary_part(Expr* e) {
    Expr *re = NULL, *im = NULL;
    if (!is_complex(e, &re, &im)) return false;
    if (im->type == EXPR_INTEGER && im->data.integer == 0) return false;
    if (im->type == EXPR_REAL && im->data.real == 0.0) return false;
    return true;
}

/* +1 for Infinity, -1 for -Infinity, 0 otherwise. Recognises the
 * bare symbol `Infinity` as well as the standard Times[c, Infinity]
 * negative-infinity form. */
static int clip_classify_infinity(Expr* e) {
    if (is_infinity_sym(e)) return 1;
    if (is_neg_infinity_form(e)) return -1;
    return 0;
}

/* True when two doubles are within a few ulps (relative 2^-40), the zone
 * in which a double comparison of two exact quantities cannot be trusted. */
static bool clip_close(double a, double b) {
    double m = fabs(a) > fabs(b) ? fabs(a) : fabs(b);
    return fabs(a - b) <= m * 0x1p-40;
}

/* Both operands exact (no machine or MPFR number anywhere). */
static bool clip_exact_operands(Expr* a, Expr* b) {
    return numeric_min_inexact_bits(a) == 0 && numeric_min_inexact_bits(b) == 0;
}

/* Exact comparison of two exact real quantities through the comparison
 * builtins: -1, 0, +1, or 2 when undecided. */
static int clip_exact_cmp(Expr* a, Expr* b) {
    const char* heads[3] = { SYM_Less, SYM_Equal, SYM_Greater };
    for (int i = 0; i < 3; i++) {
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(heads[i]),
                      (Expr*[]){ expr_copy(a), expr_copy(b) }, 2));
        bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
        expr_free(r);
        if (t) return i - 1;
    }
    return 2;
}

Expr* builtin_clip(Expr* res) {
    static uint64_t clip_last_warn = 0;

    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;

    Expr* x = res->data.function.args[0];

    /* Clip[ndarray, ...]: elementwise clamp on the flat buffer (see ndstruct.c). */
    if (is_ndarray(x)) return ndstruct_clip(res);

    /* Clip[ll, ...] threads over the first argument as over a List: a
     * machine-real list against two finite bounds is clamped straight off its
     * slots (the List fast path below: a clamped element is a copy of the
     * bound), anything else one Clip per element. */
    if (x->type == EXPR_LINKEDLIST) {
        const LinkedList* ll = x->data.llist;
        Expr* iv = argc == 2 ? res->data.function.args[1] : NULL;
        double lo, hi;
        if (iv && ll_kind(ll) == LL_REAL && head_is(iv, SYM_List) && iv->data.function.arg_count == 2
            && clip_classify_infinity(iv->data.function.args[0]) == 0
            && clip_classify_infinity(iv->data.function.args[1]) == 0
            && clip_to_double_value(iv->data.function.args[0], &lo)
            && clip_to_double_value(iv->data.function.args[1], &hi)
            && lo <= hi) {
            Expr* lo_e = iv->data.function.args[0];
            Expr* hi_e = iv->data.function.args[1];
            int64_t n = ll_length(ll);
            LinkedList* out = ll_new();
            LLCursor c;
            const void* p;
            int dir;
            int64_t base, k;
            ll_cursor(&c, ll, 0, n);
            while ((k = ll_cursor_next(&c, &p, &dir, &base)) > 0)
                for (int64_t t = 0; t < k; t++) {
                    double v = LL_SLOT(double, p, dir, t);
                    if (v < lo) ll_push_back(out, expr_copy(lo_e));
                    else if (v > hi) ll_push_back(out, expr_copy(hi_e));
                    else ll_push_back_real(out, v);
                }
            return expr_new_linkedlist(out);
        }
        return ll_map_arg(res, 0);
    }

    /* Manual first-argument threading: Clip[{x1, x2, ...}, ...]
     *   -> {Clip[x1, ...], Clip[x2, ...], ...}.
     * This is the Listable-style behaviour the spec promises for the
     * first argument, implemented in-builtin so the {min, max} and
     * {vmin, vmax} configuration lists are NOT threaded over. */
    if (x->type == EXPR_FUNCTION
        && x->data.function.head->type == EXPR_SYMBOL
        && x->data.function.head->data.symbol.name == SYM_List) {
        size_t n = x->data.function.arg_count;
        Expr** out = (n > 0) ? malloc(sizeof(Expr*) * n) : NULL;

        /* Fast path for the overwhelmingly common shape: Clip[reals, {lo, hi}]
         * with finite real bounds. The general loop below builds a whole
         * Clip[x_i, {lo,hi}] call per element -- deep-copying the bounds List
         * for every one -- and runs the evaluator on it. Over 4x10^6 elements
         * that is the difference between 0.12 s and machine-speed, and the
         * benchmark's own row uses EXACT bounds {1/4, 3/4}, which is precisely
         * the case that cannot reach the packed ndstruct_clip path above.
         *
         * Semantics are preserved exactly, including the part that makes the
         * buffer path unavailable: a clamped element becomes a COPY OF THE
         * BOUND, so Clip[{0.1,0.5,0.9},{1/4,3/4}] still returns
         * {1/4, 0.5, 3/4} with the Rationals intact, not {0.25, 0.5, 0.75}.
         *
         * Deliberately narrow. Only argc == 2 (no vmin/vmax replacements), only
         * EXPR_REAL elements (an exact element could compare differently
         * against a rational bound once both are doubles), and only bounds that
         * are finite reals -- Infinity, complex and symbolic bounds all fall
         * through to the general path, which handles them. */
        if (argc == 2 && n > 0) {
            Expr* iv = res->data.function.args[1];
            double lo, hi;
            if (iv->type == EXPR_FUNCTION
                && iv->data.function.head->type == EXPR_SYMBOL
                && iv->data.function.head->data.symbol.name == SYM_List
                && iv->data.function.arg_count == 2
                && clip_classify_infinity(iv->data.function.args[0]) == 0
                && clip_classify_infinity(iv->data.function.args[1]) == 0
                && clip_to_double_value(iv->data.function.args[0], &lo)
                && clip_to_double_value(iv->data.function.args[1], &hi)
                && lo <= hi) {
                Expr* lo_e = iv->data.function.args[0];
                Expr* hi_e = iv->data.function.args[1];
                size_t i = 0;
                for (; i < n; i++) {
                    Expr* el = x->data.function.args[i];
                    if (el->type != EXPR_REAL) break;      /* exact: general path */
                    double v = el->data.real;
                    out[i] = (v < lo) ? expr_copy(lo_e)
                           : (v > hi) ? expr_copy(hi_e)
                                      : expr_copy(el);
                }
                if (i == n) {
                    Expr* fast = expr_new_function(expr_new_symbol(SYM_List), out, n);
                    free(out);
                    return fast;
                }
                /* Bailed part-way: discard and let the general loop redo it. */
                for (size_t k = 0; k < i; k++) expr_free(out[k]);
            }
        }

        for (size_t i = 0; i < n; i++) {
            Expr** call_args = malloc(sizeof(Expr*) * argc);
            call_args[0] = expr_copy(x->data.function.args[i]);
            for (size_t k = 1; k < argc; k++) {
                call_args[k] = expr_copy(res->data.function.args[k]);
            }
            Expr* call = expr_new_function(expr_new_symbol(SYM_Clip), call_args, argc);
            free(call_args);
            out[i] = eval_and_free(call);
        }
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), out, n);
        if (out) free(out);
        return list;
    }

    /* Default interval [-1, 1] and identity replacements. */
    Expr* min_expr = NULL;
    Expr* max_expr = NULL;
    Expr* vmin_expr = NULL;
    Expr* vmax_expr = NULL;
    bool min_owned = false, max_owned = false;

    if (argc >= 2) {
        Expr* iv = res->data.function.args[1];
        if (iv->type != EXPR_FUNCTION
            || iv->data.function.head->type != EXPR_SYMBOL
            || iv->data.function.head->data.symbol.name != SYM_List
            || iv->data.function.arg_count != 2) {
            return NULL;
        }
        min_expr = iv->data.function.args[0];
        max_expr = iv->data.function.args[1];
    } else {
        min_expr = expr_new_integer(-1); min_owned = true;
        max_expr = expr_new_integer(1);  max_owned = true;
    }

    if (argc == 3) {
        Expr* rv = res->data.function.args[2];
        if (rv->type != EXPR_FUNCTION
            || rv->data.function.head->type != EXPR_SYMBOL
            || rv->data.function.head->data.symbol.name != SYM_List
            || rv->data.function.arg_count != 2) {
            if (min_owned) expr_free(min_expr);
            if (max_owned) expr_free(max_expr);
            return NULL;
        }
        vmin_expr = rv->data.function.args[0];
        vmax_expr = rv->data.function.args[1];
    } else {
        vmin_expr = min_expr;
        vmax_expr = max_expr;
    }

    Expr* result = NULL;

    /* Reject complex-valued x. Matches Mathematica's Clip::ncompl. */
    if (clip_has_imaginary_part(x)) {
        matsol_warn_once(&clip_last_warn, res,
                         "Clip::ncompl: Symbolic or noncomplex numerical "
                         "arguments are expected.\n");
        goto cleanup;
    }

    /* Infinity is handled before numericalize because Infinity itself
     * is not a machine real. */
    int inf = clip_classify_infinity(x);
    if (inf > 0) {
        result = expr_copy(vmax_expr);
        goto cleanup;
    }
    if (inf < 0) {
        result = expr_copy(vmin_expr);
        goto cleanup;
    }

    /* Disallow degenerate complex bounds the same way. */
    if (clip_has_imaginary_part(min_expr) || clip_has_imaginary_part(max_expr)) {
        goto cleanup;
    }

    /* An infinite BOUND means "no limit on that side". clip_to_double_value
     * cannot produce one -- it rejects a non-finite numericalization on purpose,
     * because an infinite VALUE of x is a different question and is answered
     * above -- so the two are classified separately here. Without this,
     * Clip[x, {0., Infinity}] returned unevaluated, which is how the positive
     * part is spelled and so was the only working ReLU in the language. */
    double dx, dmin, dmax;
    int min_inf = clip_classify_infinity(min_expr);
    int max_inf = clip_classify_infinity(max_expr);
    bool ok_min, ok_max;
    if (min_inf != 0) { dmin = (min_inf > 0) ? HUGE_VAL : -HUGE_VAL; ok_min = true; }
    else              { ok_min = clip_to_double_value(min_expr, &dmin); }
    if (max_inf != 0) { dmax = (max_inf > 0) ? HUGE_VAL : -HUGE_VAL; ok_max = true; }
    else              { ok_max = clip_to_double_value(max_expr, &dmax); }
    if (!clip_to_double_value(x, &dx) || !ok_min || !ok_max) {
        /* Can't decide -- leave unevaluated. */
        goto cleanup;
    }

    /* Doubles decide unless x and a bound are both exact and too close for
     * double resolution: then the exact comparison decides, so
     * Clip[10^20 + 1, {0, 10^20}] is 10^20 and Clip[Pi, {0, 314159265358979323846/10^20}]
     * is the bound (Clip#1/#2 of the 2026-11 audit). */
    int cmin = (dx < dmin) ? -1 : (dx > dmin) ? 1 : 0;
    int cmax = (dx < dmax) ? -1 : (dx > dmax) ? 1 : 0;
    if (min_inf == 0 && clip_close(dx, dmin) && clip_exact_operands(x, min_expr)) {
        int c = clip_exact_cmp(x, min_expr);
        if (c == 2) goto cleanup;
        cmin = c;
    }
    if (max_inf == 0 && clip_close(dx, dmax) && clip_exact_operands(x, max_expr)) {
        int c = clip_exact_cmp(x, max_expr);
        if (c == 2) goto cleanup;
        cmax = c;
    }
    if (cmin < 0) {
        result = expr_copy(vmin_expr);
    } else if (cmax > 0) {
        result = expr_copy(vmax_expr);
    } else {
        result = expr_copy(x);
    }

cleanup:
    if (min_owned) expr_free(min_expr);
    if (max_owned) expr_free(max_expr);
    return result;
}

/*
 * builtin_releasehold:
 * ReleaseHold[expr] removes Hold, HoldForm, HoldPattern, and HoldComplete
 * wrappers from expr. Only removes one layer; does not strip nested holds.
 */
Expr* builtin_releasehold(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    return release_hold_recursive(arg);
}

/* Reactivate: replace the head Inactive[h] -> h throughout, so an inert
 * Inactive[Integrate][g, x] becomes Integrate[g, x].  The result is re-evaluated
 * by the caller's fixed-point loop (the reactivated Integrate etc. then run). */
static Expr* activate_recursive(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Inactive
        && e->data.function.arg_count == 1)
        return activate_recursive(e->data.function.args[0]);   /* Inactive[h] -> h */
    Expr* h = activate_recursive(e->data.function.head);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = activate_recursive(e->data.function.args[i]);
    Expr* out = expr_new_function(h, args, n);   /* consumes h, args */
    free(args);
    return out;
}
Expr* builtin_activate(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return activate_recursive(res->data.function.args[0]);
}

/*
 * builtin_evaluate:
 * Evaluate[expr] causes expr to be evaluated even if it appears as the
 * argument of a function whose attributes specify that it should be held
 * unevaluated. When Evaluate appears outside a held context, it acts as
 * identity since args are already evaluated by the standard pipeline.
 */
Expr* builtin_evaluate(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    /* Arity 1: identity (arguments are already evaluated by the standard
     * pipeline in an unheld position). Any other arity splices via Sequence,
     * so Evaluate[] -> Sequence[] and Evaluate[a, b] -> Sequence[a, b]. */
    if (n == 1) return expr_copy(res->data.function.args[0]);
    Expr** seq = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) seq[i] = expr_copy(res->data.function.args[i]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_Sequence), seq, n);
    free(seq);
    return out;
}

/*
 * Append/Prepend (and the To forms) on an association, as in Mathematica 15:
 * elem is a rule, a list of rules or an association; its entries go at the end
 * (Append) or the front (Prepend) in their own order, and an existing entry
 * with the same key is REMOVED from where it was -- so Prepend[<|a -> 1,
 * b -> 2|>, b -> 9] is <|b -> 9, a -> 1|> and Append[<|a -> 1, b -> 2|>,
 * a -> 9] is <|b -> 2, a -> 9|>. NULL (unevaluated) for any other elem.
 * Key membership goes through an indexed association of the new rules, so
 * this is O(n + m).
 */
static Expr* assoc_add_rules(const Expr* assoc, Expr* elem, bool prepend) {
    Expr** nr; size_t nn;
    if (is_rule2(elem)) { nr = &elem; nn = 1; }
    else if (elem->type == EXPR_FUNCTION && elem->data.function.head->type == EXPR_SYMBOL &&
             (elem->data.function.head->data.symbol.name == SYM_List || is_association(elem))) {
        nr = elem->data.function.args; nn = elem->data.function.arg_count;
        for (size_t i = 0; i < nn; i++) if (!is_rule2(nr[i])) return NULL;
    } else {
        return NULL;
    }
    size_t n = assoc->data.function.arg_count;
    for (size_t i = 0; i < n; i++) if (!is_rule2(assoc->data.function.args[i])) return NULL;

    Expr* result = NULL;
    if (nn == 1) {
        /* One new entry -- the accumulator loop a = Append[a, k -> v].  The
         * association is canonical (it is an evaluated argument), so the
         * result is its entries, minus the one whose key equals k, plus the
         * new entry: one pass of key comparisons and refcount copies, with no
         * key index built for the new set or for the result. */
        const Expr* key = nr[0]->data.function.args[0];
        Expr** o = malloc(sizeof(Expr*) * (n + 1));
        size_t k = 0;
        if (prepend) o[k++] = expr_copy(nr[0]);
        for (size_t i = 0; i < n; i++) {
            Expr* r = assoc->data.function.args[i];
            if (expr_eq(r->data.function.args[0], (Expr*)key)) continue;
            o[k++] = expr_copy(r);
        }
        if (!prepend) o[k++] = expr_copy(nr[0]);
        result = expr_new_function(expr_new_symbol(SYM_Association), o, k);
        free(o);
    } else {
        Expr* newset = assoc_from_rules(nr, nn);
        Expr** out = malloc(sizeof(Expr*) * (n + nn + 1));
        size_t k = 0;
        if (prepend) for (size_t j = 0; j < nn; j++) out[k++] = nr[j];
        for (size_t i = 0; i < n; i++) {
            Expr* r = assoc->data.function.args[i];
            if (!assoc_lookup_value(newset, r->data.function.args[0])) out[k++] = r;
        }
        if (!prepend) for (size_t j = 0; j < nn; j++) out[k++] = nr[j];
        result = assoc_from_rules(out, k);     /* copies; collapses repeated new keys */
        free(out);
        expr_free(newset);
    }
    /* The result is canonical by construction, so when every
     * entry is itself a settled fixed point it is one too: stamp it, and the
     * evaluator does not re-walk all n entries and re-run Association's
     * canonicaliser on them only to find nothing changed -- per step of an
     * a = Append[a, k -> v] loop, that was most of the cost. */
    if (result) {
        bool settled = true;
        for (size_t i = 0; settled && i < result->data.function.arg_count; i++)
            settled = eval_node_reusable(result->data.function.args[i]);
        if (settled) eval_mark_fixed_point(result);
    }
    return result;
}

/* Offer a List that Append / Prepend just grew by `elem` to the packer, as the
 * List producers do.  An accumulator loop over machine numbers -- `l =
 * Append[l, i]` or `AppendTo[l, i]` -- then packs once it crosses the
 * threshold, and every later call takes ndstruct_append's two memcpys instead
 * of copying n Expr pointers, bumping n refcounts, re-walking the new list and
 * freeing the old n-node one (~15-85 ns/element; l = Append[l, i] for 2*10^4
 * steps took 34 s).  Still O(n) per call -- the value is immutable -- but
 * bandwidth-bound, not miss-bound.  Gated on the appended element being
 * something a buffer can hold, so a symbolic accumulator never pays the
 * packer's probe walk.  Consumes and returns `list`. */
static Expr* append_offer_pack(Expr* list, const Expr* elem) {
    if (list->type == EXPR_FUNCTION && list->data.function.head->type == EXPR_SYMBOL
        && list->data.function.head->data.symbol.name == SYM_List
        && (elem->type == EXPR_INTEGER || elem->type == EXPR_REAL
            || expr_is_number_atom(elem) || elem->type == EXPR_FUNCTION || is_ndarray(elem)))
        return pack_offer(list);
    return list;
}

Expr* builtin_append(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* expr = res->data.function.args[0];
    Expr* elem = res->data.function.args[1];
    if (is_association(expr)) return assoc_add_rules(expr, elem, false);
    { bool dh; Expr* dr = ds_native(expr, SYM_Append, res, &dh); if (dh) return dr; }
    /* One allocation and two memcpys on the buffer. Until this existed Append
     * was "correct by omission" in pack.c -- the gate materialised 10^6 Exprs
     * so the generic walk below could add one element to the end. */
    if (is_ndarray(expr)) {
        Expr* nd = ndstruct_append(res, false);
        /* ndarray_delist_and_reeval, NOT ndstruct_delist_repack. The repack
         * variant re-packs a VISIBLE array's result at the source dtype, and
         * the whole reason this declined is that the appended element does not
         * belong to that dtype -- so repacking would coerce it and answer
         * Append[NDArray[{1., 2.}], 0] with a trailing 0. where the List gives
         * the exact 0. Mixed exact/inexact is the correct answer and no buffer
         * holds it. */
        return nd ? nd : ndarray_delist_and_reeval(res);
    }
    /* a Rational/Complex number is an atom: Append[3/4, 1] is not Rational[3, 4, 1] */
    /* an atom -- a number, Rational/Complex included, a symbol, a string --
     * has no elements: Append[x, y] is ::normal */
    if (expr_is_plain_atom(expr)) return builtin_normal_error("Append", res, 1);
    if (expr->type != EXPR_FUNCTION) return NULL;
    
    size_t new_count = expr->data.function.arg_count + 1;
    Expr** new_args = malloc(sizeof(Expr*) * new_count);
    for (size_t i = 0; i < expr->data.function.arg_count; i++) {
        new_args[i] = expr_copy(expr->data.function.args[i]);
    }
    new_args[new_count - 1] = expr_copy(elem);
    Expr* final_res = expr_new_function(expr_copy(expr->data.function.head), new_args, new_count);
    free(new_args);
    return append_offer_pack(final_res, elem);
}

Expr* builtin_prepend(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* expr = res->data.function.args[0];
    Expr* elem = res->data.function.args[1];
    if (is_association(expr)) return assoc_add_rules(expr, elem, true);
    { bool dh; Expr* dr = ds_native(expr, SYM_Prepend, res, &dh); if (dh) return dr; }
    if (is_ndarray(expr)) {                       /* see builtin_append above */
        Expr* nd = ndstruct_append(res, true);
        return nd ? nd : ndarray_delist_and_reeval(res);
    }
    /* an atom -- a number, Rational/Complex included, a symbol, a string --
     * has no elements: Prepend[x, y] is ::normal */
    if (expr_is_plain_atom(expr)) return builtin_normal_error("Prepend", res, 1);
    if (expr->type != EXPR_FUNCTION) return NULL;
    
    size_t new_count = expr->data.function.arg_count + 1;
    Expr** new_args = malloc(sizeof(Expr*) * new_count);
    new_args[0] = expr_copy(elem);
    for (size_t i = 0; i < expr->data.function.arg_count; i++) {
        new_args[i + 1] = expr_copy(expr->data.function.args[i]);
    }
    Expr* final_res = expr_new_function(expr_copy(expr->data.function.head), new_args, new_count);
    free(new_args);
    return append_offer_pack(final_res, elem);
}

/* Assign new_val back to the target `sym`. For a plain symbol this is a direct
 * OwnValue update; for any other assignable form (e.g. Options[f], a Part) it
 * routes through Set so the appropriate handler in apply_assignment runs. In
 * the symbol case it adopts new_val and returns it; otherwise it consumes
 * new_val (handed to Set) and returns the assigned value. */
static Expr* inplace_assign_back(Expr* sym, Expr* new_val) {
    if (sym->type == EXPR_SYMBOL) {
        symtab_add_own_value(sym->data.symbol.name, sym, new_val);
        return new_val;
    }
    Expr** set_args = malloc(sizeof(Expr*) * 2);
    set_args[0] = expr_copy(sym);
    set_args[1] = new_val;                 /* adopt */
    Expr* set_expr = expr_new_function(expr_new_symbol(SYM_Set), set_args, 2);
    free(set_args);
    Expr* assigned = evaluate(set_expr);
    expr_free(set_expr);
    return assigned;
}

/* AppendTo[x, e] / PrependTo[x, e]: x = Append[x, e], evaluated in place.
 *
 * The new value is computed by builtin_append / builtin_prepend themselves,
 * not by a copy of their List loop, so AppendTo inherits every representation
 * Append handles -- in particular a packed array, whose value arrives here as
 * an EXPR_NDARRAY rather than an EXPR_FUNCTION. Before this routed through
 * Append, that case returned NULL: AppendTo on any packed variable was left
 * unevaluated and the variable silently unchanged. The buffer path
 * (ndstruct_append) also keeps a packed variable packed. */
/* AppendTo / PrependTo on a LinkedList: O(1) at either end, in place.
 * Consumes `llx` (the list's own atom) and returns it; NULL after
 * Head::llcyc when `elem` would make the list contain itself. */
/* The LinkedList row's append_to slot (ds_ops.c). */
Expr* ll_append_to(const char* head, Expr* llx, Expr* elem, bool prepend) {
    LinkedList* ll = llx->data.llist;
    if (ll_would_cycle(ll, elem)) {
        ll_cycle_message(head, elem);
        expr_free(llx);
        return NULL;
    }
    if (prepend) ll_push_front(ll, expr_copy(elem));
    else ll_push_back(ll, expr_copy(elem));
    return llx;
}

static Expr* lvalue_freeze_parts(Expr* lhs, Expr** unwind);

static Expr* append_to_impl(Expr* res, bool prepend) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* sym = res->data.function.args[0];
    Expr* elem = res->data.function.args[1];
    const char* name = prepend ? "PrependTo" : "AppendTo";
    /* The LinkedList object itself (a function parameter substituted into
     * the body): grow it in place, as through a variable. */
    if (ds_has_append_to(sym->type)) return ds_append_to(name, expr_copy(sym), elem, prepend);
    /* PrependTo[1, 2]: a number or string is no variable -- ::rvalue, as for
     * a literal list (audit PrependTo#3). */
    if (expr_is_plain_atom(sym) && sym->type != EXPR_SYMBOL) {
        char* s = expr_to_string(sym);
        mth_message(name, "rvalue", "%s is not a variable with a value, so its value cannot be changed.",
                    s ? s : "");
        free(s);
        return NULL;
    }
    if (sym->type != EXPR_SYMBOL && sym->type != EXPR_FUNCTION) return NULL;

    /* The update is an assignment, so a Protected variable refuses it before
     * anything is mutated -- the in-place paths below would otherwise grow it
     * (audit PrependTo#1; AppendTo had the same hole).  The variable is the
     * symbol itself or, for AppendTo[s[[i]], e], the symbol under the Part. */
    {
        const Expr* var = sym;
        while (var->type == EXPR_FUNCTION && head_is((Expr*)var, SYM_Part) &&
               var->data.function.arg_count >= 1)
            var = var->data.function.args[0];
        if (var->type == EXPR_SYMBOL &&
            (get_attributes(var->data.symbol.name) & ATTR_PROTECTED)) {
            mth_message("Set", "wrsym", "Symbol %s is Protected.", var->data.symbol.name);
            return NULL;
        }
    }

    if (sym->type == EXPR_SYMBOL && !symtab_get_own_values(sym->data.symbol.name)) {
        mth_message(name, "rvalue",
                    "%s is not a variable with a value, so its value cannot be changed.",
                    sym->data.symbol.name);
        return NULL;
    }

    Expr* current_val = evaluate(sym);
    if (!current_val) return NULL;
    /* Reading the variable ended in an in-flight Abort[] / Throw (a constraint
     * tripped): that is no value to grow -- no update, and the sentinel goes
     * on as this call's result (see expr_part_assign). */
    if (eval_is_inflight_unwind(current_val)) return current_val;
    /* An indexed target h[1] with no value evaluates to itself: like an
     * unset symbol it is ::rvalue, not an expression to grow and assign as a
     * new definition (audit PrependTo#2). */
    if (sym->type == EXPR_FUNCTION && !head_is(sym, SYM_Part) && expr_eq(current_val, sym)) {
        char* s = expr_to_string(sym);
        mth_message(name, "rvalue",
                    "%s is not a variable with a value, so its value cannot be changed.",
                    s ? s : "");
        free(s);
        expr_free(current_val);
        return NULL;
    }
    /* A LinkedList grows in place in O(1); the variable keeps pointing at it. */
    if (ds_has_append_to(current_val->type)) return ds_append_to(name, current_val, elem, prepend);
    /* A SparseArray appends through Append's native sparse kernel (a dense
     * answer for an element that is not a row of the array). */
    if (current_val->type == EXPR_SPARSE || current_val->type == EXPR_PVEC) {
        Expr* aa[2] = { current_val, expr_copy(elem) };          /* adopts current_val */
        Expr* call = expr_new_function(expr_new_symbol(prepend ? "Prepend" : "Append"), aa, 2);
        Expr* new_val = evaluate(call);
        expr_free(call);
        return inplace_assign_back(sym, new_val);
    }
    if (current_val->type != EXPR_FUNCTION && !is_ndarray(current_val)) {
        char* s = expr_to_string(res);
        mth_message(name, "normal",
                    "Nonatomic expression expected at position 1 in %s.", s);
        free(s);
        expr_free(current_val);
        return NULL;
    }

    /* In-place AppendTo on a value this variable owns exclusively (refcount 2:
     * the OwnValue plus us).  A packed rank-1 array grows with capacity
     * doubling; a plain List of strings reallocs its args.
     * Either way a loop of n appends is O(n), not O(n^2).  Numeric elements on
     * a plain List keep the copying path below, which offers the result to the
     * packer.  Any other holder of the value makes the proof fail -> copy. */
    if (!prepend && symtab_value_exclusively_owned(sym, current_val)) {
        bool done = false;
        uint64_t old_stamp = 0;
        if (is_ndarray(current_val)) {
            done = ndstruct_append_inplace(current_val, elem);
        } else if (current_val->type == EXPR_FUNCTION &&
                   current_val->data.function.head->type == EXPR_SYMBOL &&
                   current_val->data.function.head->data.symbol.name == SYM_List &&
                   elem->type == EXPR_STRING) {
            old_stamp = current_val->last_evaluated_at;
            size_t n = current_val->data.function.arg_count;
            Expr** na = realloc(current_val->data.function.args, sizeof(Expr*) * (n + 1));
            if (na) {
                na[n] = expr_copy(elem);
                current_val->data.function.args = na;
                current_val->data.function.arg_count = n + 1;
                expr_invalidate_hash(current_val);
                /* still a fixed point (entries evaluated, elem is an evaluated
                 * argument): re-stamp after the binding bump below */
                done = true;
            }
        }
        if (done) {
            eval_clock_bump_binding(symtab_get_def(sym->data.symbol.name));
            /* A string appended to a ground list keeps it ground (GROUND bit 63 /
             * INERT bit 62 survive iterator churn, so the next evaluate(sym) does
             * not re-walk every element).  A list of SYMBOLS is not handled here:
             * its fixed point depends on those symbols having no value, and the
             * copying path below re-validates it as before. */
            if (current_val->type == EXPR_FUNCTION)
                current_val->last_evaluated_at = eval_clock_get() |
                    (old_stamp & ((UINT64_C(1) << 63) | (UINT64_C(1) << 62)));
            return current_val;
        }
    }

    /* An association appends by key (see assoc_add_rules); a non-rule elem
     * leaves AppendTo unevaluated, as in Mathematica. */
    if (is_association(current_val)) {
        /* Append of a single NEW key onto an exclusively owned association is
         * done in place (see assoc_try_inplace_update); otherwise copy. */
        if (!prepend && assoc_try_inplace_update(sym, current_val, elem, true))
            return current_val;
        Expr* nv = assoc_add_rules(current_val, elem, prepend);
        if (!nv) {
            /* x = Append[x, elem] with Append left unevaluated -- exactly what
             * Mathematica assigns for a non-rule elem. */
            Expr* aa[2] = { current_val, expr_copy(elem) };      /* adopts current_val */
            return inplace_assign_back(sym, expr_new_function(
                expr_new_symbol(prepend ? "Prepend" : "Append"), aa, 2));
        }
        expr_free(current_val);
        return inplace_assign_back(sym, nv);
    }

    /* Borrowed call: the builtin only reads its arguments, and on its NULL
     * path leaves them alone, so the temporary is freed here either way. */
    Expr* ca[2] = { current_val, expr_copy(elem) };              /* adopts current_val */
    Expr* call = expr_new_function(expr_new_symbol(prepend ? "Prepend" : "Append"), ca, 2);
    Expr* new_val = prepend ? builtin_prepend(call) : builtin_append(call);
    expr_free(call);
    if (!new_val) return NULL;
    /* builtin_append / builtin_prepend have already offered the grown List to
     * the packer (append_offer_pack). */
    return inplace_assign_back(sym, new_val);
}

/* AppendTo[l[[i]], e]: the Part indices are evaluated once, so the element
 * read and the element written back are the same one (the read-modify-write
 * class of audit Decrement#1 / TimesBy#1; see lvalue_freeze_parts). */
static Expr* append_to_entry(Expr* res, bool prepend) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 2 &&
        head_is(res->data.function.args[0], SYM_Part)) {
        Expr* unwind = NULL;
        Expr* frozen = lvalue_freeze_parts(res->data.function.args[0], &unwind);
        if (!frozen) return unwind;
        Expr* ca[2] = { frozen, expr_copy(res->data.function.args[1]) };
        Expr* call = expr_new_function(expr_copy(res->data.function.head), ca, 2);
        Expr* r = append_to_impl(call, prepend);
        expr_free(call);
        return r;
    }
    return append_to_impl(res, prepend);
}

Expr* builtin_append_to(Expr* res)  { return append_to_entry(res, false); }
Expr* builtin_prepend_to(Expr* res) { return append_to_entry(res, true); }

static Expr* rules_to_list(Rule* r) {
    size_t count = 0;
    Rule* curr = r;
    while (curr) {
        count++;
        curr = curr->next;
    }
    
    Expr** rule_exprs = malloc(sizeof(Expr*) * count);
    curr = r;
    for (size_t i = 0; i < count; i++) {
        Expr** rule_args = malloc(sizeof(Expr*) * 2);
        /* Wrap the LHS in HoldPattern and join with RuleDelayed so the returned
         * list is inert. Without HoldPattern the pattern (e.g. f[x_]) re-matches
         * its own DownValue and fires when the result list is evaluated; a plain
         * Rule would additionally re-evaluate the RHS. HoldPattern is HoldAll and
         * RuleDelayed is HoldRest, so both sides stay held. This also matches
         * Mathematica, which shows values as {HoldPattern[lhs] :> rhs}. */
        /* A guard written on the right (lhs := v /; c) is stored hoisted onto
         * the pattern; it lists back on the right, as written. */
        Expr *lhs, *rhs;
        symtab_rule_display_parts(curr, &lhs, &rhs);
        rule_args[0] = expr_new_function(expr_new_symbol(SYM_HoldPattern),
                                         (Expr*[]){lhs}, 1);
        rule_args[1] = rhs;
        rule_exprs[i] = expr_new_function(expr_new_symbol(SYM_RuleDelayed), rule_args, 2);
        free(rule_args);
        curr = curr->next;
    }
    
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), rule_exprs, count);
    if (count > 0) free(rule_exprs); else { free(rule_exprs); } 
    /* IMPORTANT: Rules in DownValues/OwnValues should be returned unevaluated */
    return list;
}

/* head::sym ("Argument e at position 1 is expected to be a symbol.") for a
 * *Values call whose argument names no symbol; NULL leaves it unevaluated
 * (audit DownValues#1, UpValues#1). */
static Expr* values_sym_error(const char* head, const Expr* arg) {
    char* es = expr_to_string_outputform((Expr*)arg);
    mth_message(head, "sym", "Argument %s at position 1 is expected to be a symbol.",
                es ? es : "");
    free(es);
    return NULL;
}

/* DefaultValues[f] -> {HoldPattern[Default[f, ...]] :> v, ...}: the Default
 * values of f (audit Default#4).  They are stored as DownValues of Default,
 * keyed by the first argument, where the matcher reads them. */
Expr* builtin_default_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    const char* name = arg->type == EXPR_SYMBOL ? arg->data.symbol.name
                     : arg->type == EXPR_STRING ? arg->data.string : NULL;
    if (!name) return values_sym_error("DefaultValues", arg);
    Rule* head = NULL;
    Rule** tail = &head;
    for (Rule* r = symtab_get_down_values(SYM_Default); r; r = r->next) {
        if (!symtab_default_value_rule(r, name)) continue;
        /* A shallow view of the matching rules for rules_to_list, which only
         * reads pattern / replacement / rhs_conds through
         * symtab_rule_display_parts. */
        Rule* v = malloc(sizeof(Rule));
        *v = *r;
        v->next = NULL;
        *tail = v;
        tail = &v->next;
    }
    Expr* out = rules_to_list(head);
    while (head) { Rule* n = head->next; free(head); head = n; }
    return out;
}

Expr* builtin_own_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type != EXPR_SYMBOL) return NULL;
    
    Rule* r = symtab_get_own_values(arg->data.symbol.name);
    return rules_to_list(r);
}

Expr* builtin_down_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type != EXPR_SYMBOL) {
        if (arg->type == EXPR_STRING) {
            SymbolDef* d = symtab_lookup(arg->data.string);
            return d ? rules_to_list(d->down_values) : values_sym_error("DownValues", arg);
        }
        return values_sym_error("DownValues", arg);
    }

    Rule* r = symtab_get_down_values(arg->data.symbol.name);
    return rules_to_list(r);
}

/* SubValues[f] -> {HoldPattern[f[..][..]] :> rhs, ...}: the rules whose
 * left-hand side has a compound head with innermost symbol f.  HoldAll. */
Expr* builtin_sub_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type == EXPR_SYMBOL) return rules_to_list(symtab_get_sub_values(arg->data.symbol.name));
    if (arg->type == EXPR_STRING) {
        SymbolDef* d = symtab_lookup(arg->data.string);
        return rules_to_list(d ? d->sub_values : NULL);
    }
    return NULL;
}

#if UP_VALUES
/* UpValues[sym] -> {HoldPattern[lhs] :> rhs, ...}. Accepts a symbol or a string
 * (so UpValues /@ Names["x*"] works). A string naming a non-existent symbol
 * issues UpValues::sym and is left unevaluated; a symbol (or an existing named
 * symbol) with no upvalues yields {}. */
Expr* builtin_up_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type == EXPR_SYMBOL) {
        return rules_to_list(symtab_get_up_values(arg->data.symbol.name));
    }
    if (arg->type == EXPR_STRING) {
        SymbolDef* d = symtab_lookup(arg->data.string);
        if (!d) {
            mth_message("UpValues", "sym",
                        "Argument %s at position 1 is expected to be a symbol.",
                        arg->data.string);
            return NULL;
        }
        return rules_to_list(d->up_values);
    }
    return values_sym_error("UpValues", arg);
}
#endif

/* FormatValues[sym] -> {HoldPattern[lhs] :> rhs, ...}: the display rules of sym
 * (Format / tag /: MakeBoxes definitions). Accepts a symbol or a string naming
 * an existing symbol; {} when there are none. */
Expr* builtin_format_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type == EXPR_SYMBOL)
        return rules_to_list(symtab_get_format_values(arg->data.symbol.name));
    if (arg->type == EXPR_STRING) {
        SymbolDef* d = symtab_lookup(arg->data.string);
        return d ? rules_to_list(d->format_values) : NULL;
    }
    return NULL;
}

/* NValues[sym] -> {HoldPattern[N[lhs, prec]] :> v, ...}: the values N gives
 * sym (N[x] = v, x /: N[x] = v, N[f[...], p_] := ...); {} when none. */
Expr* builtin_n_values(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type == EXPR_SYMBOL)
        return rules_to_list(symtab_get_n_values(arg->data.symbol.name));
    if (arg->type == EXPR_STRING) {
        SymbolDef* d = symtab_lookup(arg->data.string);
        return d ? rules_to_list(d->n_values) : NULL;
    }
    return NULL;
}

Expr* builtin_out(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count > 1) return NULL;
    /* Out[] is Out[-1], i.e. % (audit Out#1). */
    int64_t n = -1;
    if (res->data.function.arg_count == 1) {
        Expr* arg = res->data.function.args[0];
        if (arg->type != EXPR_INTEGER) return NULL;
        n = arg->data.integer;
    }
    if (n < 0) {
        Expr* line_sym = expr_new_symbol(SYM_DollarLine);
        Expr* line_expr = evaluate(line_sym);
        expr_free(line_sym);
        if (line_expr->type == EXPR_INTEGER) {
            int64_t current_line = line_expr->data.integer;
            n = current_line + n; 
        }
        expr_free(line_expr);
    }
    
    if (n <= 0) return NULL;
    
    Expr* out_head = expr_new_symbol(SYM_Out);
    Expr* out_arg = expr_new_integer(n);
    Expr* out_call = expr_new_function(out_head, &out_arg, 1);
    
    Expr* val = apply_down_values(out_call);
    expr_free(out_call);
    
    return val;
}

Expr* builtin_identity(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }
    return expr_copy(res->data.function.args[0]);
}

/* The principal inverses of the named one-argument functions, as a data table
 * of pairs: each row gives the inverse of `f` as the text of an expression (a
 * symbol, or a pure function where the inverse has no name).  A symbol-valued
 * row is read in both directions (Sin <-> ArcSin), so the table lists each
 * pair once; a pure-function row is one-way (Sqrt -> #1^2 &).  Every inverse
 * is the principal one: f^-1(f(x)) = x on the principal branch of f^-1,
 * which is what InverseFunction means for a many-to-one f. */
static const struct { const char* f; const char* inv; bool pair; } INVFN_TABLE[] = {
    { "Exp",     "Log",     true },
    { "Sin",     "ArcSin",  true }, { "Cos",     "ArcCos",  true },
    { "Tan",     "ArcTan",  true }, { "Cot",     "ArcCot",  true },
    { "Sec",     "ArcSec",  true }, { "Csc",     "ArcCsc",  true },
    { "Sinh",    "ArcSinh", true }, { "Cosh",    "ArcCosh", true },
    { "Tanh",    "ArcTanh", true }, { "Coth",    "ArcCoth", true },
    { "Sech",    "ArcSech", true }, { "Csch",    "ArcCsch", true },
    { "Erf",     "InverseErf",  true },
    { "Erfc",    "InverseErfc", true },
    { "Sqrt",      "#1^2 &",        false },
    { "CubeRoot",  "#1^3 &",        false },
    { "Log10",     "10^#1 &",       false },
    { "ProductLog", "#1 E^#1 &",    false },
};
#define INVFN_TABLE_N (sizeof(INVFN_TABLE) / sizeof(INVFN_TABLE[0]))

/* The table's inverse of the symbol f (a new expression), or NULL. */
static Expr* invfn_named(const Expr* f) {
    static const char* fn[INVFN_TABLE_N];
    static const char* iv[INVFN_TABLE_N];
    if (!fn[0])
        for (size_t i = 0; i < INVFN_TABLE_N; i++) {
            fn[i] = intern_symbol(INVFN_TABLE[i].f);
            iv[i] = INVFN_TABLE[i].pair ? intern_symbol(INVFN_TABLE[i].inv) : NULL;
        }
    const char* name = f->data.symbol.name;
    for (size_t i = 0; i < INVFN_TABLE_N; i++) {
        if (fn[i] == name)
            return INVFN_TABLE[i].pair ? expr_new_symbol(iv[i])
                                       : eval_and_free(parse_expression(INVFN_TABLE[i].inv));
        if (iv[i] && iv[i] == name) return expr_new_symbol(fn[i]);
    }
    return NULL;
}

/* The inverse of a one-variable pure function (body &, or Function[x, body]
 * / Function[{x}, body]) by solving f[x] == y for x: a new pure function of
 * #1 when Solve finds exactly one solution, free of x, of conditions, of
 * arbitrary constants and of an unevaluated InverseFunction (which would just
 * restate the question); NULL otherwise (#1^2 & has two inverses on C). */
static Expr* invfn_pure(const Expr* f) {
    if (f->data.function.arg_count == 2) {
        const Expr* v = f->data.function.args[0];
        if (head_is(v, SYM_List)) {
            if (v->data.function.arg_count != 1) return NULL;
            v = v->data.function.args[0];
        }
        if (v->type != EXPR_SYMBOL) return NULL;
    } else if (f->data.function.arg_count != 1) return NULL;
    /* A named Function, so the Slot[1] of the answer is not its own slot.
     * One solution, as a ConditionalExpression whose condition restricts only
     * y (the range of f, where the inverse lives) and the integer C[k] of a
     * periodic family: the principal member, C[k] -> 0. */
    Expr* tmpl = parse_expression(
        "Function[{InverseFunction`f}, Module[{x, y, s, r},"
        "  s = Quiet[Solve[InverseFunction`f[x] == y, x]];"
        "  If[MatchQ[s, {{x -> _}}],"
        "    r = s[[1, 1, 2]];"
        "    If[Head[r] === ConditionalExpression && FreeQ[r[[2]], x], r = r[[1]] /. C[_] -> 0];"
        "    If[FreeQ[r, x | _ConditionalExpression | _C | _InverseFunction | _Root | _Solve],"
        "      Function @@ {r /. y -> Slot[1]}, $Failed],"
        "    $Failed]]]");
    if (!tmpl) return NULL;
    Expr* arg = expr_copy((Expr*)f);
    Expr* r = eval_and_free(expr_new_function(tmpl, &arg, 1));
    if (r && !head_is(r, SYM_Function)) { expr_free(r); r = NULL; }
    return r;
}

/* The pure function a symbol's definition makes it: Function[x, body] when f's
 * whole definition is the single unconditional rule f[x_] := body (or
 * f[x_] = body) -- one argument, a plain pattern variable with no head, test or
 * default, so the rule rewrites every f[a] to body /. x -> a, which is exactly
 * what Function[x, body] does.  NULL for anything else: several rules (a
 * piecewise or special-cased f), a condition (on either side, or a scoped
 * `Module[..., v /; c]`), a restricted argument (f[x_Real], f[x_?NumericQ]: f is
 * then only partly defined), more than one argument, a definition that calls f
 * itself (no closed body to invert), or a library rule (a kernel definition is
 * not a user's function to invert).  A new expression; the rule is read from
 * the symbol table, borrowed, and copied.  f may be a compound head, g[1] or
 * Subscript[f, 1]: then `env` holds the match of the rule's head with f. */
static Expr* invfn_rule_function(const Rule* r, const Expr* f, const char* self, MatchEnv* env) {
    if (r->library || r->scoped_cond) return NULL;
    const Expr* lhs = r->pattern;
    while (head_is(lhs, SYM_HoldPattern) && lhs->data.function.arg_count == 1)
        lhs = lhs->data.function.args[0];
    if (lhs->type != EXPR_FUNCTION || lhs->data.function.arg_count != 1) return NULL;
    const Expr* p = lhs->data.function.args[0];
    if (!head_is(p, SYM_Pattern) || p->data.function.arg_count != 2) return NULL;
    const Expr* x = p->data.function.args[0];
    const Expr* b = p->data.function.args[1];
    if (x->type != EXPR_SYMBOL || !head_is(b, SYM_Blank) || b->data.function.arg_count != 0)
        return NULL;
    const Expr* body = r->replacement;
    if (head_is(body, SYM_Condition)) return NULL;
    if (expr_mentions_any(body, &self, 1)) return NULL;
    /* k[a_][x_]: the parameters of the head are f's own.  x must be neither
     * one of them nor a name inside f, which Function would capture. */
    const char* xn = x->data.symbol.name;
    if (env && (env_get(env, xn) || expr_mentions_any(f, &xn, 1))) return NULL;
    Expr* fa[2] = { expr_copy((Expr*)x),
                    env ? replace_bindings((Expr*)body, env) : expr_copy((Expr*)body) };
    return expr_new_function(expr_new_symbol(SYM_Function), fa, 2);
}

static Expr* invfn_definition(const Expr* f) {
    const Expr* s = f;
    while (s->type == EXPR_FUNCTION) s = s->data.function.head;
    if (s->type != EXPR_SYMBOL) return NULL;
    SymbolDef* def = s->data.symbol.def;
    if (!def) def = symtab_lookup(s->data.symbol.name);
    if (!def) return NULL;
    const char* self = s->data.symbol.name;
    if (f->type == EXPR_SYMBOL) {
        if (!def->down_values || def->down_values->next || def->sub_values) return NULL;
        if (def->attributes & (ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALL |
                               ATTR_HOLDALLCOMPLETE))
            return NULL;
        return invfn_rule_function(def->down_values, f, self, NULL);
    }
    /* A compound head g[1]: of the SubValues of g, exactly one may have a left
     * side whose head matches f (g[2][x_] := ... is another function's). */
    Expr* out = NULL;
    for (const Rule* r = def->sub_values; r; r = r->next) {
        const Expr* lhs = r->pattern;
        while (head_is(lhs, SYM_HoldPattern) && lhs->data.function.arg_count == 1)
            lhs = lhs->data.function.args[0];
        if (lhs->type != EXPR_FUNCTION || head_is(lhs, SYM_Condition)) {
            if (out) expr_free(out);
            return NULL;
        }
        MatchEnv* env = env_new();
        bool hit = match((Expr*)f, lhs->data.function.head, env);
        Expr* fn = (hit && !out) ? invfn_rule_function(r, f, self, env) : NULL;
        env_free(env);
        if (!hit) continue;
        if (!fn) {
            if (out) expr_free(out);
            return NULL;
        }
        out = fn;
    }
    return out;
}

/* The digits of an inexact real part of InverseFunction's argument: 0 for an
 * exact number, INVFN_MACHINE for a machine real, the MPFR precision in
 * decimal digits otherwise. */
#define INVFN_MACHINE (-1.0)
static double invfn_num_digits(const Expr* e) {
    if (e->type == EXPR_REAL) return INVFN_MACHINE;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return (double)mpfr_get_prec(e->data.mpfr) * 0.30102999566398120;
#endif
    return 0;
}

/* A real number (integer, machine or MPFR real) as a double. */
static bool invfn_to_double(const Expr* e, double* out) {
    if (e->type == EXPR_REAL)    { *out = e->data.real; return true; }
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR)    { *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true; }
#endif
    return false;
}

/* InverseFunction[f][y] for an inexact number y, where f has no closed-form
 * inverse: the root of f[x] == y that FindRoot reaches, at the precision of y.
 * Starts are tried in turn (y itself, then 0, then 1) and a root is accepted
 * only when FindRoot returns a number v and Abs[f[v] - y] is within
 * sqrt(eps) (1 + Abs[y]) at y's precision -- otherwise NULL (left unevaluated,
 * quietly: FindRoot's messages are Quiet'ed).  Called by the evaluator for a
 * call whose head is InverseFunction[f]; borrows `res`. */
Expr* invfn_apply_numeric(const Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    const Expr* ih = res->data.function.head;
    if (!head_is(ih, SYM_InverseFunction) || ih->data.function.arg_count != 1) return NULL;
    const Expr* y = res->data.function.args[0];
    double digits;
    if (head_is(y, SYM_Complex) && y->data.function.arg_count == 2) {
        double a = invfn_num_digits(y->data.function.args[0]);
        double b = invfn_num_digits(y->data.function.args[1]);
        digits = (a == INVFN_MACHINE || b == INVFN_MACHINE) ? INVFN_MACHINE
               : (a == 0 ? b : (b == 0 ? a : (a < b ? a : b)));
    } else digits = invfn_num_digits(y);
    if (digits == 0) return NULL;                       /* exact: no numeric root */
    const Expr* f = ih->data.function.args[0];
    Expr* x = expr_new_symbol(intern_symbol("InverseFunction`x"));
    Expr* starts[3] = { expr_copy((Expr*)y), expr_new_integer(0), expr_new_integer(1) };
    double tol = digits == INVFN_MACHINE ? 1.5e-8 : pow(10.0, -0.5 * digits);
    Expr* out = NULL;
    for (int s = 0; s < 3 && !out; s++) {
        /* Quiet[FindRoot[f[x] == y, {x, x0} (, WorkingPrecision -> d)]] */
        Expr* xa = expr_copy(x);
        Expr* fx = expr_new_function(expr_copy((Expr*)f), &xa, 1);
        Expr* eqa[2] = { fx, expr_copy((Expr*)y) };
        Expr* spa[2] = { expr_copy(x), expr_copy(starts[s]) };
        Expr* fra[3] = { expr_new_function(expr_new_symbol(SYM_Equal), eqa, 2),
                         expr_new_function(expr_new_symbol(SYM_List), spa, 2), NULL };
        size_t nfr = 2;
        if (digits != INVFN_MACHINE) {
            Expr* wpa[2] = { expr_new_symbol(SYM_WorkingPrecision), expr_new_real(digits) };
            fra[nfr++] = expr_new_function(expr_new_symbol(SYM_Rule), wpa, 2);
        }
        Expr* fr = expr_new_function(expr_new_symbol(SYM_FindRoot), fra, nfr);
        Expr* sol = eval_and_free(expr_new_function(expr_new_symbol(SYM_Quiet), &fr, 1));
        Expr* v = NULL;                                 /* borrowed from sol */
        if (sol && head_is(sol, SYM_List) && sol->data.function.arg_count == 1) {
            Expr* rule = sol->data.function.args[0];
            if (head_is(rule, SYM_Rule) && rule->data.function.arg_count == 2 &&
                expr_eq(rule->data.function.args[0], x))
                v = rule->data.function.args[1];
        }
        if (v && (v->type == EXPR_REAL ||
#ifdef USE_MPFR
                  v->type == EXPR_MPFR ||
#endif
                  (head_is(v, SYM_Complex) && v->data.function.arg_count == 2))) {
            /* Abs[f[v] - y] and Abs[y], evaluated. */
            Expr* va = expr_copy(v);
            Expr* nya[2] = { expr_new_integer(-1), expr_copy((Expr*)y) };
            Expr* da[2] = { expr_new_function(expr_copy((Expr*)f), &va, 1),
                            expr_new_function(expr_new_symbol(SYM_Times), nya, 2) };
            Expr* d = expr_new_function(expr_new_symbol(SYM_Plus), da, 2);
            Expr* ad = eval_and_free(expr_new_function(expr_new_symbol(SYM_Abs), &d, 1));
            Expr* ya = expr_copy((Expr*)y);
            Expr* ay = eval_and_free(expr_new_function(expr_new_symbol(SYM_Abs), &ya, 1));
            double dd, dy;
            if (ad && ay && invfn_to_double(ad, &dd) && invfn_to_double(ay, &dy) &&
                dd <= tol * (1.0 + dy))
                out = expr_copy(v);
            expr_free(ad);
            expr_free(ay);
        }
        expr_free(sol);
    }
    for (int s = 0; s < 3; s++) expr_free(starts[s]);
    expr_free(x);
    return out;
}

/* InverseFunction[f]: the inverse of f.  A named function with a principal
 * inverse evaluates to it (InverseFunction[Exp] is Log, InverseFunction[Sin]
 * is ArcSin; the table above), a one-variable pure function to the pure
 * function Solve inverts it to (InverseFunction[2 # + 1 &] is (-1 + #1)/2 &),
 * and a symbol defined by the single rule f[x_] := body as that pure function
 * (invfn_definition; issue #346); anything else stays symbolic (InverseFunction[f][y] stays as written; Solve
 * builds on the inert form, and D differentiates it by the inverse-function
 * rule).  The structural identities: InverseFunction[Identity] is Identity
 * (audit Identity#2), InverseFunction[InverseFunction[f]] is f, and the
 * inverse of a composition is the composition of the inverses in reverse order
 * (audit Composition#1). */
Expr* builtin_inverse_function(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* f = res->data.function.args[0];
    if (f->type == EXPR_SYMBOL && f->data.symbol.name == SYM_Identity)
        return expr_new_symbol(SYM_Identity);
    if (f->type == EXPR_SYMBOL) {
        Expr* g = invfn_named(f);
        if (g) return g;
    }
    if (head_is(f, SYM_Function)) {
        Expr* g = invfn_pure(f);
        if (g) return g;
    }
    if (f->type == EXPR_SYMBOL ||
        (f->type == EXPR_FUNCTION && !head_is(f, SYM_Function))) {
        /* f[x_] := body, or g[1][x_] := body: invert the body as a pure function.  An inverse the
         * user gave (f /: InverseFunction[f] = g) is an UpValue and has
         * already fired before this builtin runs. */
        Expr* pf = invfn_definition(f);
        if (pf) {
            Expr* g = invfn_pure(pf);
            expr_free(pf);
            if (g) return g;
        }
    }
    if (head_is(f, SYM_InverseFunction) && f->data.function.arg_count == 1)
        return expr_copy(f->data.function.args[0]);
    if ((head_is(f, SYM_Composition) || head_is(f, SYM_RightComposition)) &&
        f->data.function.arg_count >= 2) {
        const char* hs = f->data.function.head->data.symbol.name;
        size_t n = f->data.function.arg_count;
        Expr** inv = malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            Expr* a = expr_copy(f->data.function.args[n - 1 - i]);
            inv[i] = expr_new_function(expr_new_symbol(SYM_InverseFunction), &a, 1);
        }
        Expr* out = expr_new_function(expr_new_symbol(hs), inv, n);
        free(inv);
        return out;
    }
    return NULL;
}

/* Composition[f1, f2, ...] represents the symbolic composition f1 . f2 . ...
 * Composition has the attributes Flat and OneIdentity. The evaluator handles
 * the application Composition[f1, ..., fn][args...] -> f1[f2[...[fn[args...]]]]
 * directly (see eval.c). This builtin only performs the algebraic
 * simplifications: Composition[]  -> Identity, Composition[f] -> f, drop
 * Identity arguments, and cancel adjacent f / InverseFunction[f] pairs. */
static Expr* composition_simplify(Expr* res, const char* head_sym);

Expr* builtin_composition(Expr* res) {
    return composition_simplify(res, SYM_Composition);
}

/* RightComposition[f1, f2, ...] is the composition applied left to right:
 * RightComposition[f, g, h][x] is h[g[f[x]]] (the evaluator unrolls the
 * application, see eval.c 7c).  It shares Composition's algebra exactly --
 * RightComposition[] is Identity, a single argument is itself, Identity
 * arguments drop, and adjacent f / InverseFunction[f] pairs cancel, since
 * cancellation of a neighbouring pair is independent of direction. */
Expr* builtin_right_composition(Expr* res) {
    return composition_simplify(res, SYM_RightComposition);
}

static Expr* composition_simplify(Expr* res, const char* head_sym) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;

    if (n == 0) return expr_new_symbol(SYM_Identity);
    if (n == 1) return expr_copy(res->data.function.args[0]);

    Expr** args = res->data.function.args;
    Expr** out = malloc(sizeof(Expr*) * n);
    if (!out) return NULL;
    size_t out_count = 0;
    bool changed = false;

    for (size_t i = 0; i < n; i++) {
        Expr* a = args[i];
        if (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_Identity) {
            changed = true;
            continue;
        }
        out[out_count++] = a; /* shallow ref into res; copied below */
    }

    /* Cancel adjacent f / InverseFunction[f] pairs (in either order). */
    bool pair_changed;
    do {
        pair_changed = false;
        for (size_t i = 0; i + 1 < out_count; i++) {
            Expr* a = out[i];
            Expr* b = out[i + 1];
            bool cancel = false;
            if (a->type == EXPR_FUNCTION &&
                a->data.function.head->type == EXPR_SYMBOL &&
                a->data.function.head->data.symbol.name == SYM_InverseFunction &&
                a->data.function.arg_count == 1 &&
                expr_eq(a->data.function.args[0], b)) {
                cancel = true;
            }
            if (!cancel &&
                b->type == EXPR_FUNCTION &&
                b->data.function.head->type == EXPR_SYMBOL &&
                b->data.function.head->data.symbol.name == SYM_InverseFunction &&
                b->data.function.arg_count == 1 &&
                expr_eq(b->data.function.args[0], a)) {
                cancel = true;
            }
            if (cancel) {
                for (size_t j = i; j + 2 < out_count; j++) out[j] = out[j + 2];
                out_count -= 2;
                pair_changed = true;
                changed = true;
                break;
            }
        }
    } while (pair_changed);

    if (!changed) {
        free(out);
        return NULL;
    }

    if (out_count == 0) {
        free(out);
        return expr_new_symbol(SYM_Identity);
    }
    if (out_count == 1) {
        Expr* result = expr_copy(out[0]);
        free(out);
        return result;
    }

    Expr** copies = malloc(sizeof(Expr*) * out_count);
    if (!copies) {
        free(out);
        return NULL;
    }
    for (size_t i = 0; i < out_count; i++) copies[i] = expr_copy(out[i]);
    Expr* result = expr_new_function(expr_new_symbol(head_sym), copies, out_count);
    free(copies);
    free(out);
    return result;
}

/* ComposeList[{f1, f2, ..., fn}, x] generates a list of length n+1 of the
 * form {x, f1[x], f2[f1[x]], ..., fn[...f2[f1[x]]...]}. The list of
 * functions can be any expression with head List; each application is
 * evaluated in turn and fed to the next. */
Expr* builtin_compose_list(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) {
        return NULL;
    }
    Expr* fns = res->data.function.args[0];
    Expr* x = res->data.function.args[1];

    if ((fns->type != EXPR_FUNCTION ||
         fns->data.function.head->type != EXPR_SYMBOL ||
         fns->data.function.head->data.symbol.name != SYM_List) &&
        fns->type != EXPR_LINKEDLIST) {
        return NULL;
    }

    /* A LinkedList of functions is read from its slots; the compositions
     * form a LinkedList. */
    LLSeq fv;
    llq_open(fns, &fv);
    size_t n = fv.n;
    size_t out_count = n + 1;
    Expr** out = malloc(sizeof(Expr*) * out_count);
    if (!out) { llq_close(&fv); return NULL; }

    /* Each step is evaluated as it is built, so f(k+1) receives fk's VALUE:
     * leaving the nested calls for the outer evaluator re-ran every earlier
     * function once per later element (quadratic work, side effects
     * repeated) and recursed n deep (audit ComposeList#1/#2). */
    out[0] = expr_copy(x);
    for (size_t i = 0; i < n; i++) {
        Expr* fi = llq_peek(&fv, i);
        Expr* arg = expr_copy(out[i]);
        Expr* call = expr_new_function(expr_copy(fi), &arg, 1);
        out[i + 1] = evaluate(call);
        expr_free(call);
        if (eval_is_inflight_unwind(out[i + 1])) {      /* Throw / Abort */
            Expr* u = out[i + 1];
            for (size_t j = 0; j <= i; j++) expr_free(out[j]);
            free(out);
            llq_close(&fv);
            return u;
        }
    }

    Expr* result = ll_seq_of(llq_linked(&fv), out, out_count);
    free(out);
    llq_close(&fv);
    return result;
}

/* An explicit real number: a machine or big integer, a machine or MPFR real,
 * or Rational[p, q] of integers. */
static bool core_is_real_number_value(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational)
        return expr_is_integer_like(e->data.function.args[0]) &&
               expr_is_integer_like(e->data.function.args[1]);
    return false;
}

/* Is a Rational[...] / Complex[...] node a genuine number -- Rational of two
 * integers, Complex of two explicit real numbers?  Only then is it an atom and
 * a number; a symbolic Rational[a, b] or Complex[x, 1] is an ordinary
 * expression (audit AtomQ#1, NumberQ#1, NumericQ#2, ExactNumberQ#1,
 * InexactNumberQ#1). */
static bool core_is_number_node(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 2 ||
        e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return core_is_real_number_value(e);
    if (h == SYM_Complex)
        return core_is_real_number_value(e->data.function.args[0]) &&
               core_is_real_number_value(e->data.function.args[1]);
    return false;
}

Expr* builtin_atomq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    /* A packed list is a List, and a List is not an atom -- even though it is
     * physically a single EXPR_NDARRAY node. A visible NDArray[...] stays
     * atomic. */
    if (is_packed_list(arg)) return expr_new_symbol(SYM_False);

    /* A well-formed association is an atom (Mathematica: AtomQ[<|a -> 1|>] is
     * True); a malformed Association[1, 2] is not. See assoc_struct.h. */
    if (assoc_is_wellformed(arg)) return expr_new_symbol(SYM_True);

    if (arg->type == EXPR_FUNCTION) {
        if (arg->data.function.head->type == EXPR_SYMBOL) {
            const char* head_name = arg->data.function.head->data.symbol.name;
            if ((head_name == SYM_Complex || head_name == SYM_Rational) &&
                core_is_number_node(arg)) {
                return expr_new_symbol(SYM_True);
            }
        }
        return expr_new_symbol(SYM_False);
    }

    return expr_new_symbol(SYM_True);
}

Expr* builtin_numberq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    if (arg->type == EXPR_INTEGER || arg->type == EXPR_REAL || arg->type == EXPR_BIGINT) {
        return expr_new_symbol(SYM_True);
    }
#ifdef USE_MPFR
    if (arg->type == EXPR_MPFR) {
        return expr_new_symbol(SYM_True);
    }
#endif

    if (arg->type == EXPR_FUNCTION) {
        if (arg->data.function.head->type == EXPR_SYMBOL) {
            const char* head_name = arg->data.function.head->data.symbol.name;
            if ((head_name == SYM_Complex || head_name == SYM_Rational) &&
                core_is_number_node(arg)) {
                return expr_new_symbol(SYM_True);
            }
        }
        /* Overflow[] / Underflow[] are numbers (inexact ones) past the range */
        if (numeric_is_range_surrogate(arg)) return expr_new_symbol(SYM_True);
    }

    return expr_new_symbol(SYM_False);
}

Expr* builtin_stringq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        /* Wrong arity is a malformed call shape: emit the Wolfram-style
         * StringQ::argx diagnostic and leave the expression unevaluated. */
        size_t argc = (res->type == EXPR_FUNCTION) ? res->data.function.arg_count : 0;
        return builtin_arg_error("StringQ", argc, 1, 1);
    }

    Expr* arg = res->data.function.args[0];
    return expr_new_symbol(arg->type == EXPR_STRING ? SYM_True : SYM_False);
}

static bool is_numeric_quantity(Expr* e);
static bool root_algebraic_is_numeric(const Expr* e);

/* An argument of a NumericFunction head that keeps the call numeric: a numeric
 * quantity, or a List (nested to any depth) of them -- the parameter lists of
 * HypergeometricPFQ / MeijerG, as in Mathematica, where
 * NumericQ[HypergeometricPFQ[{1, 2}, {3}, 1/2]] is True although NumericQ[{1, 2}]
 * is not. */
static bool is_numeric_argument(Expr* e) {
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!is_numeric_argument(e->data.function.args[i])) return false;
        return true;
    }
    return is_numeric_quantity(e);
}

static bool is_numeric_quantity(Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_SYMBOL) {
        const char* name = e->data.symbol.name;
        if (name == SYM_Pi || name == SYM_E || name == SYM_I ||
            name == SYM_Infinity || name == SYM_ComplexInfinity ||
            name == SYM_EulerGamma || name == SYM_GoldenRatio ||
            name == SYM_Catalan || name == SYM_Degree ||
            name == SYM_GoldenAngle || name == SYM_Glaisher ||
            name == SYM_Khinchin || name == SYM_MachinePrecision) {
            return true;
        }
        /* NumericQ[s] = True declared the symbol numeric. */
        SymbolDef* sd = e->data.symbol.def;
        if (!sd) sd = symtab_lookup(name);
        return sd && sd->numeric_q;
    }
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head->type == EXPR_SYMBOL) {
            const char* head_name = e->data.function.head->data.symbol.name;
            /* Complex[a, b] / Rational[a, b] with numeric parts: Complex[Pi, 1]
             * stays numeric (a numeric quantity), Complex[x, 1] does not. */
            if (head_name == SYM_Complex || head_name == SYM_Rational) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    if (!is_numeric_quantity(e->data.function.args[i])) return false;
                return true;
            }
            /* Overflow[] / Underflow[]: numbers past the exponent range. */
            if (numeric_is_range_surrogate(e)) return true;

            /* AlgebraicNumber[gen, {rationals}] is a numeric quantity, but its
             * coefficient List is not itself a NumericFunction argument, so the
             * generic recursion below would (wrongly) reject it.  Decide with the
             * qqbar constant-algebraic test, which validates both the generator
             * and that every coefficient is rational. */
            if (head_name == SYM_AlgebraicNumber)
                return flint_qqbar_is_constant_algebraic(e);

            /* Transcendental Root[{f, x0}] is a numeric constant (N certifies
             * and refines it); its held Function body is not an argument. */
            if (head_name == SYM_Root)
                return root_trans_is_object(e) || root_algebraic_is_numeric(e);

            /* StieltjesGamma[n] / StieltjesGamma[n, a] is a numeric constant for
             * numeric arguments (N evaluates it) although the head carries
             * NHoldFirst rather than NumericFunction -- the coefficients of
             * Zeta's Laurent series at 1, so a limit answer built from them
             * must count as a number. */
            if (head_name == SYM_StieltjesGamma &&
                (e->data.function.arg_count == 1 || e->data.function.arg_count == 2)) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    if (!is_numeric_quantity(e->data.function.args[i])) return false;
                return true;
            }

            SymbolDef* def = symtab_get_def(head_name);
            if (def && (def->attributes & ATTR_NUMERICFUNCTION)) {
                for (size_t i = 0; i < e->data.function.arg_count; i++) {
                    if (!is_numeric_argument(e->data.function.args[i])) return false;
                }
                return true;
            }
        }
        return false;
    }
    return false;
}

/* Polynomial body of an algebraic Root: built from the variable (#1, or the
 * Function's declared parameter) and numeric quantities with Plus, Times and
 * Power. */
static bool root_body_numeric(const Expr* e, const Expr* var) {
    if (var ? expr_eq((Expr*)e, (Expr*)var)
            : (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
               && e->data.function.head->data.symbol.name == SYM_Slot
               && e->data.function.arg_count == 1
               && e->data.function.args[0]->type == EXPR_INTEGER
               && e->data.function.args[0]->data.integer == 1))
        return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Plus || h == SYM_Times || h == SYM_Power) {
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (!root_body_numeric(e->data.function.args[i], var)) return false;
            return true;
        }
    }
    return is_numeric_quantity((Expr*)e);
}

/* Algebraic Root[f, k] (k a positive integer, f a pure function whose body is
 * a polynomial with numeric coefficients) is a numeric constant, as in the
 * reference: NumericQ[Root[-1 + 6 #1 + 22 #1^2 + 16 #1^3 &, 2]] is True.  It
 * used to be False, so Equal, which numericalises only numeric quantities,
 * could not compare a Root against a number (Minimize's Lagrange candidates). */
static bool root_algebraic_is_numeric(const Expr* e) {
    if (e->data.function.arg_count < 2) return false;
    const Expr* f = e->data.function.args[0];
    const Expr* k = e->data.function.args[1];
    if (k->type != EXPR_INTEGER || k->data.integer < 1) return false;
    if (f->type != EXPR_FUNCTION || f->data.function.head->type != EXPR_SYMBOL
        || f->data.function.head->data.symbol.name != SYM_Function) return false;
    if (f->data.function.arg_count == 1)
        return root_body_numeric(f->data.function.args[0], NULL);
    if (f->data.function.arg_count == 2) {
        const Expr* v = f->data.function.args[0];
        if (v->type == EXPR_FUNCTION && v->data.function.arg_count == 1
            && v->data.function.head->type == EXPR_SYMBOL
            && v->data.function.head->data.symbol.name == SYM_List)
            v = v->data.function.args[0];
        if (v->type != EXPR_SYMBOL) return false;
        return root_body_numeric(f->data.function.args[1], v);
    }
    return false;
}

/* Public wrapper (declared in numeric.h) so comparison heads and other modules
 * can reuse the NumericQ predicate without duplicating it.  The const is
 * dropped internally: is_numeric_quantity only reads its argument. */
bool expr_is_numeric_quantity(const Expr* e) {
    return e && is_numeric_quantity((Expr*)e);
}

/* Does `e` contain Infinity, ComplexInfinity or DirectedInfinity[...]?  The
 * internal numeric-quantity test admits them (comparisons and limits reason
 * about infinite quantities through it), but NumericQ does not: an infinity is
 * not a number (audit NumericQ#1). */
static bool core_mentions_infinity(const Expr* e) {
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Infinity || e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_DirectedInfinity) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (core_mentions_infinity(e->data.function.args[i])) return true;
    return false;
}

Expr* builtin_numericq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }

    Expr* arg = res->data.function.args[0];
    if (is_numeric_quantity(arg) && !core_mentions_infinity(arg)) {
        return expr_new_symbol(SYM_True);
    }
    return expr_new_symbol(SYM_False);
}

/* Classify a numeric-quantity expression by reality and sign. Returns:
 *   1  -> arg is real; *sign set to -1, 0, or +1
 *   0  -> arg numericalizes to a genuinely complex (non-real) value
 *  -1  -> arg could not be numericalized to a concrete number, or (for an
 *         EXACT quantity) its sign could not be certified
 * Exact integer/rational/real (and MPFR) inputs are read directly.  An EXACT
 * closed form (Pi - 3, Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]], Zeta[3] - 1)
 * never takes its sign from a rounded approximation: that is rounding noise
 * for a quantity that is exactly zero (Positive[Sin[Pi/7]^2 + Cos[Pi/7]^2 - 1]
 * was True; Positive#1 of the 2026-11 audit).  Its sign comes from a rigorous
 * ball evaluation (flint_cert_parts_sign), else from the comparison heads'
 * certified sign (comparisons_real_constant_sign: an MPFR-resolved order, or
 * the exact zero test -- which is how an exact zero is recognised), and is
 * left undecided otherwise.  Only a quantity holding an approximate number is
 * numericalized at machine precision and read directly, mirroring
 * is_numeric_real() in complex.c.  The caller is expected to have already
 * established that arg is a numeric quantity via is_numeric_quantity(). */
static int numeric_real_sign(Expr* arg, int* sign) {
    int64_t n, d;
    /* +-Underflow[] carry a sign; Overflow[] has none (it cannot be read). */
    if (numeric_is_range_surrogate(arg)) {
        if (!numeric_is_underflow_expr(arg)) return -1;
        *sign = 1;
        return 1;
    }
    if (arg->type == EXPR_FUNCTION && arg->data.function.arg_count == 2
        && arg->data.function.head->type == EXPR_SYMBOL
        && arg->data.function.head->data.symbol.name == SYM_Times
        && arg->data.function.args[0]->type == EXPR_INTEGER
        && arg->data.function.args[0]->data.integer == -1
        && numeric_is_underflow_expr(arg->data.function.args[1])) {
        *sign = -1;
        return 1;
    }
    if (arg->type == EXPR_INTEGER || arg->type == EXPR_REAL ||
        arg->type == EXPR_BIGINT || is_rational(arg, &n, &d)) {
        *sign = expr_numeric_sign(arg);
        return 1;
    }
#ifdef USE_MPFR
    if (arg->type == EXPR_MPFR) {
        *sign = mpfr_zero_p(arg->data.mpfr) ? 0 : mpfr_sgn(arg->data.mpfr);
        return 1;
    }
#endif
    bool exact = !internal_contains_inexact(arg);
    if (exact) {
        int rs, is;
        if (flint_cert_parts_sign(arg, &rs, &is)) {
            if (is == 0 && rs != 2) { *sign = rs; return 1; }
            if (is == 1 || is == -1) return 0;     /* certified non-real */
        }
        if (comparisons_real_constant_sign(arg, sign)) return 1;
    }
    Expr* approx = numericalize(arg, numeric_machine_spec());
    if (!approx) return -1;
    int kind;
    if (approx->type == EXPR_INTEGER || approx->type == EXPR_REAL ||
        approx->type == EXPR_BIGINT || is_rational(approx, &n, &d)) {
        *sign = expr_numeric_sign(approx);
        kind = 1;
    }
#ifdef USE_MPFR
    else if (approx->type == EXPR_MPFR) {
        *sign = mpfr_zero_p(approx->data.mpfr) ? 0 : mpfr_sgn(approx->data.mpfr);
        kind = 1;
    }
#endif
    else {
        kind = 0;  /* Complex (or otherwise non-real) numeric value. */
    }
    expr_free(approx);
    /* An exact real whose sign no certificate settled: the machine value's
     * sign may be noise, so leave it undecided. */
    if (exact && kind == 1) return -1;
    return kind;
}

/* Public face of numeric_real_sign (declared in core.h) so UnitStep and the
 * other sign-deciding heads share one certified sign.  Returns -1 for a
 * non-numeric argument. */
int numeric_certified_real_sign(Expr* arg, int* sign) {
    if (!arg || !is_numeric_quantity(arg)) return -1;
    return numeric_real_sign(arg, sign);
}

/* Sign of an infinite quantity, for the four sign predicates.  Infinity is the
 * bare symbol, a scaled one is Times[c, Infinity] (so -Infinity is
 * Times[-1, Infinity]) and DirectedInfinity[d] may also appear.  The predicate
 * is decided by the direction c / d, with numeric_real_sign's convention:
 *   1  -> real direction, *sign set to -1 or +1
 *   0  -> non-real direction (I Infinity): every predicate is False
 *  -1  -> ComplexInfinity / DirectedInfinity[] or an undecidable direction:
 *         leave the predicate unevaluated
 *  -2  -> arg is not an infinite quantity at all (use the finite path). */
static int infinite_real_sign(Expr* arg, int* sign) {
    if (arg->type == EXPR_SYMBOL) {
        if (arg->data.symbol.name == SYM_Infinity) { *sign = 1; return 1; }
        if (arg->data.symbol.name == SYM_ComplexInfinity) return -1;
        return -2;
    }
    if (arg->type != EXPR_FUNCTION || arg->data.function.head->type != EXPR_SYMBOL)
        return -2;
    const char* h = arg->data.function.head->data.symbol.name;
    Expr* dir = NULL;
    if (h == SYM_DirectedInfinity) {
        if (arg->data.function.arg_count == 0) return -1;
        if (arg->data.function.arg_count != 1) return -2;
        dir = arg->data.function.args[0];
    } else if (h == SYM_Times && arg->data.function.arg_count == 2) {
        Expr* a0 = arg->data.function.args[0];
        Expr* a1 = arg->data.function.args[1];
        if (a1->type == EXPR_SYMBOL && a1->data.symbol.name == SYM_Infinity) dir = a0;
        else if (a0->type == EXPR_SYMBOL && a0->data.symbol.name == SYM_Infinity) dir = a1;
        else return -2;
    } else {
        return -2;
    }
    if (!is_numeric_quantity(dir)) return -1;
    int kind = numeric_real_sign(dir, sign);
    if (kind == 1 && *sign == 0) return -1;   /* 0 Infinity: not a direction */
    return kind;
}

/* Positive[x] gives True when x is a real positive number, False when x is a
 * manifestly non-positive numeric quantity (negative, zero, or a non-real
 * complex value). Non-numeric arguments are left unevaluated so symbolic
 * expressions flow through the evaluator unchanged. Mirrors Wolfram's
 * Positive. */
Expr* builtin_positive(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        size_t n = (res->type == EXPR_FUNCTION) ? res->data.function.arg_count : 0;
        mth_message("Positive", "argx", "Positive called with %zu argument%s; 1 argument is expected.", n, n == 1 ? "" : "s");
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    /* A machine buffer answers in one pass: read the elements straight out of
     * it and emit the List of True/False, with no Expr built for any input and
     * no evaluator round-trip per element. Declines every shape it does not
     * cover (complex, rank > 1, an Indeterminate element), and the ordinary
     * path below then answers exactly as before. */
    if (is_ndarray(arg)) {
        Expr* nd = ndint_sign_predicate(res, NDSP_POSITIVE);
        if (nd) return nd;
        return ndarray_delist_and_reeval(res);
    }

    /* Infinite quantities are decided by their direction; otherwise only
     * decide for numeric quantities -- symbolic arguments stay unevaluated. */
    int sign;
    int kind = infinite_real_sign(arg, &sign);
    if (kind == -2) {
        if (!is_numeric_quantity(arg)) return NULL;
        kind = numeric_real_sign(arg, &sign);
    }
    if (kind < 0) return NULL;                       /* numeric but un-numericalizable */
    if (kind == 0) return expr_new_symbol(SYM_False);  /* non-real complex */
    return expr_new_symbol(sign > 0 ? "True" : "False");
}

Expr* builtin_negative(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        size_t n = (res->type == EXPR_FUNCTION) ? res->data.function.arg_count : 0;
        mth_message("Negative", "argx", "Negative called with %zu argument%s; 1 argument is expected.", n, n == 1 ? "" : "s");
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    /* A machine buffer answers in one pass: read the elements straight out of
     * it and emit the List of True/False, with no Expr built for any input and
     * no evaluator round-trip per element. Declines every shape it does not
     * cover (complex, rank > 1, an Indeterminate element), and the ordinary
     * path below then answers exactly as before. */
    if (is_ndarray(arg)) {
        Expr* nd = ndint_sign_predicate(res, NDSP_NEGATIVE);
        if (nd) return nd;
        return ndarray_delist_and_reeval(res);
    }

    /* Infinite quantities are decided by their direction; otherwise only
     * decide for numeric quantities -- symbolic arguments stay unevaluated. */
    int sign;
    int kind = infinite_real_sign(arg, &sign);
    if (kind == -2) {
        if (!is_numeric_quantity(arg)) return NULL;
        kind = numeric_real_sign(arg, &sign);
    }
    if (kind < 0) return NULL;                       /* numeric but un-numericalizable */
    if (kind == 0) return expr_new_symbol(SYM_False);  /* non-real complex */
    return expr_new_symbol(sign < 0 ? "True" : "False");
}

/* NonNegative[x] gives True when x is a real number that is positive or zero,
 * False when x is a manifestly negative real or a non-real complex value.
 * Non-numeric arguments are left unevaluated. Mirrors Wolfram's NonNegative. */
Expr* builtin_nonnegative(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        size_t n = (res->type == EXPR_FUNCTION) ? res->data.function.arg_count : 0;
        mth_message("NonNegative", "argx", "NonNegative called with %zu argument%s; 1 argument is expected.", n, n == 1 ? "" : "s");
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    /* A machine buffer answers in one pass: read the elements straight out of
     * it and emit the List of True/False, with no Expr built for any input and
     * no evaluator round-trip per element. Declines every shape it does not
     * cover (complex, rank > 1, an Indeterminate element), and the ordinary
     * path below then answers exactly as before. */
    if (is_ndarray(arg)) {
        Expr* nd = ndint_sign_predicate(res, NDSP_NONNEGATIVE);
        if (nd) return nd;
        return ndarray_delist_and_reeval(res);
    }

    /* Infinite quantities are decided by their direction; otherwise only
     * decide for numeric quantities -- symbolic arguments stay unevaluated. */
    int sign;
    int kind = infinite_real_sign(arg, &sign);
    if (kind == -2) {
        if (!is_numeric_quantity(arg)) return NULL;
        kind = numeric_real_sign(arg, &sign);
    }
    if (kind < 0) return NULL;                       /* numeric but un-numericalizable */
    if (kind == 0) return expr_new_symbol(SYM_False);  /* non-real complex */
    return expr_new_symbol(sign >= 0 ? "True" : "False");
}

/* NonPositive[x] gives True when x is a real number that is negative or zero,
 * False when x is a manifestly positive real or a non-real complex value.
 * Non-numeric arguments are left unevaluated. Mirrors Wolfram's NonPositive. */
Expr* builtin_nonpositive(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        size_t n = (res->type == EXPR_FUNCTION) ? res->data.function.arg_count : 0;
        mth_message("NonPositive", "argx", "NonPositive called with %zu argument%s; 1 argument is expected.", n, n == 1 ? "" : "s");
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    /* A machine buffer answers in one pass: read the elements straight out of
     * it and emit the List of True/False, with no Expr built for any input and
     * no evaluator round-trip per element. Declines every shape it does not
     * cover (complex, rank > 1, an Indeterminate element), and the ordinary
     * path below then answers exactly as before. */
    if (is_ndarray(arg)) {
        Expr* nd = ndint_sign_predicate(res, NDSP_NONPOSITIVE);
        if (nd) return nd;
        return ndarray_delist_and_reeval(res);
    }

    /* Infinite quantities are decided by their direction; otherwise only
     * decide for numeric quantities -- symbolic arguments stay unevaluated. */
    int sign;
    int kind = infinite_real_sign(arg, &sign);
    if (kind == -2) {
        if (!is_numeric_quantity(arg)) return NULL;
        kind = numeric_real_sign(arg, &sign);
    }
    if (kind < 0) return NULL;                       /* numeric but un-numericalizable */
    if (kind == 0) return expr_new_symbol(SYM_False);  /* non-real complex */
    return expr_new_symbol(sign <= 0 ? "True" : "False");
}

Expr* builtin_integerq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    if (expr_is_integer_like(arg)) {
        return expr_new_symbol(SYM_True);
    }

    return expr_new_symbol(SYM_False);
}

/* --- Further number-type predicates -------------------------------------- *
 * MachineIntegerQ / RationalQ / ComplexQ / ExactNumberQ / InexactNumberQ.
 * Each is a *Q predicate: arity 1, returns True/False, Protected. Docstrings
 * live in info.c. See also IntegerQ (above) and NumberQ/NumericQ.            */

/* True iff e is a two-argument function node whose head is the interned sym. */
static bool core_head_is(const Expr* e, const char* sym) {
    return e->type == EXPR_FUNCTION
        && e->data.function.arg_count == 2
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* An exact number: machine/big integer, rational, or a Complex of exact parts. */
static bool core_is_exact_number(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (core_head_is(e, SYM_Rational)) return core_is_number_node(e);
    if (core_head_is(e, SYM_Complex))
        return core_is_exact_number(e->data.function.args[0])
            && core_is_exact_number(e->data.function.args[1]);
    return false;
}

/* An inexact number: a machine real, an MPFR real, or a Complex with an
 * inexact part. */
static bool core_is_inexact_number(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (core_head_is(e, SYM_Complex))
        return core_is_number_node(e) &&
               (core_is_inexact_number(e->data.function.args[0])
                || core_is_inexact_number(e->data.function.args[1]));
    return false;
}

Expr* builtin_machineintegerq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    /* True only for a machine-word integer; a BigInt is not machine-sized. */
    return expr_new_symbol(
        res->data.function.args[0]->type == EXPR_INTEGER ? SYM_True : SYM_False);
}

Expr* builtin_rationalq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    /* An exact rational: any integer (which is rational) or a Rational[p, q]. */
    return expr_new_symbol(
        (expr_is_integer_like(arg) ||
         /* a Rational NUMBER: an unevaluated Rational[x, y] or Rational[1.5, 2]
          * is not one (audit RationalQ#1) */
         (core_head_is(arg, SYM_Rational) && arg->data.function.arg_count == 2 &&
          expr_is_integer_like(arg->data.function.args[0]) &&
          expr_is_integer_like(arg->data.function.args[1])))
            ? SYM_True : SYM_False);
}

Expr* builtin_complexq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return expr_new_symbol(
        core_head_is(res->data.function.args[0], SYM_Complex) ? SYM_True : SYM_False);
}

Expr* builtin_exactnumberq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return expr_new_symbol(
        core_is_exact_number(res->data.function.args[0]) ? SYM_True : SYM_False);
}

Expr* builtin_inexactnumberq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return expr_new_symbol(
        core_is_inexact_number(res->data.function.args[0])
            || numeric_is_range_surrogate(res->data.function.args[0]) ? SYM_True : SYM_False);
}

/* ValueQ[expr] — True if a value has been defined for expr, False otherwise.
 * HoldAll: the argument is inspected unevaluated so we probe the symbol itself
 * rather than the value it would evaluate to. A bare symbol carries a value
 * iff it has OwnValues; an expression f[...] is considered valued iff its head
 * f has any DownValues (regardless of whether the argument actually matches a
 * rule — this mirrors Wolfram's ValueQ). symtab_lookup (not symtab_get_def) is
 * used so that querying an undefined symbol never materializes it. */
/* BooleanQ[e] -- True exactly for the symbols True and False, which is what
 * distinguishes a {answer, verified} pair from a status list whose second
 * element happens to be something else. Note this is a *syntactic* test, not
 * TrueQ: BooleanQ[False] is True where TrueQ[False] is False. */
Expr* builtin_booleanq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return builtin_arg_error("BooleanQ",
            res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0, 1, 1);
    }
    Expr* a = res->data.function.args[0];
    bool b = a->type == EXPR_SYMBOL &&
             (a->data.symbol.name == SYM_True || a->data.symbol.name == SYM_False);
    return expr_new_symbol(b ? SYM_True : SYM_False);
}

/* SymbolName[sym] -- the symbol's name as a string with any context prefix
 * stripped, so SymbolName[Global`x] and SymbolName[P`Private`x] are both "x".
 * Anything but a symbol is left unevaluated (Wolfram emits SymbolName::sym and
 * returns the call; declining is the same observable for a caller that tests
 * the head). */
Expr* builtin_symbolname(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return builtin_arg_error("SymbolName",
            res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0, 1, 1);
    }
    Expr* a = res->data.function.args[0];
    if (a->type != EXPR_SYMBOL) return values_sym_error("SymbolName", a);
    const char* n = a->data.symbol.name;
    const char* last = strrchr(n, '`');
    return expr_new_string(last ? last + 1 : n);
}

Expr* builtin_valueq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) {
        return builtin_arg_error("ValueQ",
            res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0, 1, 1);
    }
    /* ValueQ[expr, Method -> m]: every method answers the same question here
     * (audit ValueQ#4); anything else beyond the expression is ::argx. */
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        Expr* o = res->data.function.args[i];
        if (!(head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed)) || o->data.function.arg_count != 2
            || o->data.function.args[0]->type != EXPR_SYMBOL
            || o->data.function.args[0]->data.symbol.name != SYM_Method)
            return builtin_arg_error("ValueQ", res->data.function.arg_count, 1, 1);
    }

    Expr* arg = res->data.function.args[0];
    /* ValueQ[Unevaluated[x]] asks about x (audit ValueQ#3). */
    while (head_is(arg, SYM_Unevaluated) && arg->data.function.arg_count == 1)
        arg = arg->data.function.args[0];
    if (arg->type == EXPR_SYMBOL) {
        SymbolDef* d = symtab_lookup(arg->data.symbol.name);
        if (d && d->own_values) return expr_new_symbol(SYM_True);
    } else if (arg->type == EXPR_FUNCTION &&
               arg->data.function.head->type == EXPR_SYMBOL) {
        SymbolDef* d = symtab_lookup(arg->data.function.head->data.symbol.name);
        if (d && d->down_values) return expr_new_symbol(SYM_True);
    }
    if (arg->type == EXPR_FUNCTION) {
        /* h[1][2] = 3 is a SubValue of h (audit ValueQ#1). */
        const char* inner = symtab_innermost_head(arg);
        if (inner && arg->data.function.head->type == EXPR_FUNCTION) {
            SymbolDef* d = symtab_lookup(inner);
            if (d && d->sub_values) return expr_new_symbol(SYM_True);
        }
#if UP_VALUES
        /* u /: v[u] = 7 is an UpValue of u (audit ValueQ#2). */
        for (size_t i = 0; i < arg->data.function.arg_count; i++) {
            const Expr* a = arg->data.function.args[i];
            while (a->type == EXPR_FUNCTION) a = a->data.function.head;
            if (a->type != EXPR_SYMBOL) continue;
            SymbolDef* d = symtab_lookup(a->data.symbol.name);
            if (d && d->up_values) return expr_new_symbol(SYM_True);
        }
#endif
    }

    return expr_new_symbol(SYM_False);
}

#if UP_VALUES
/* Render a symbol's attributes, own/up/down/sub values and options as the
 * lines Definition[name] prints -- the same printer, so ?name and Definition
 * can never disagree on a form (= vs :=, ^= vs tag /: ...).  `omit_own`
 * leaves out the OwnValues: a system constant's (I -> Complex[0, 1]) is how
 * the kernel holds it, not a definition (audit Information#5).  Returns a
 * malloc'd string the caller frees, or NULL when there is nothing to show. */
static char* render_definitions(const char* name, bool omit_own) {
    if ((omit_own || !symtab_get_own_values(name)) && !symtab_get_down_values(name) &&
        !symtab_get_up_values(name) && !symtab_get_sub_values(name) &&
        get_attributes(name) == ATTR_NONE && !symtab_get_options(name))
        return NULL;
    return definition_to_string(name, omit_own);
}
#endif

/* "No information available for symbol "name"." -- sized to the name, which
 * a fixed buffer truncated past ~220 characters (audit Information#4).  The
 * name is the one looked up, in full: shortened to its visible context it
 * named a different symbol -- once GeneralisedGoursat.m had been read (its
 * context is visible from then on), ?GeneralisedGoursat`Foo answered "No
 * information available for symbol "Foo"", while ?Trager`Foo, its package
 * not yet read, kept the context.  System` and Global` symbols are stored
 * under their bare names, so they still read bare. */
static Expr* info_no_information(const char* sym_name) {
    const char* shown = sym_name;
    const char* fmt = "No information available for symbol \"%s\".";
    size_t n = strlen(fmt) + strlen(shown) + 1;
    char* buf = malloc(n);
    snprintf(buf, n, fmt, shown);
    Expr* r = expr_new_string(buf);
    free(buf);
    return r;
}

/* Information[s] / ??s (LongForm -> True, the default) gives the usage
 * message, then the attributes, every definition and the options; ?s
 * (LongForm -> False) gives the usage message alone -- or, for a symbol with
 * no usage, its definitions, so no symbol loses sight of them (issue #142). */
Expr* builtin_information(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    /* Information[s, LongForm -> b] (audit Information#2).  Any other
     * trailing argument leaves the call. */
    bool long_form = true;
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        Expr* o = res->data.function.args[i];
        if (!(head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed)) || o->data.function.arg_count != 2
            || o->data.function.args[0]->type != EXPR_SYMBOL
            || o->data.function.args[0]->data.symbol.name != SYM_LongForm)
            return NULL;
        Expr* v = o->data.function.args[1];
        long_form = !(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False);
    }
    Expr* arg = res->data.function.args[0];
    const char* sym_name = NULL;
    if (arg->type == EXPR_SYMBOL) sym_name = arg->data.symbol.name;
    else if (arg->type == EXPR_STRING) sym_name = arg->data.string;
    
    if (!sym_name) return NULL;
    /* a name in a lazily loaded package context (?Trager`Hnf in a fresh
     * session): load the package first, so its usage is there to show */
    mathilda_lazy_context_touch(sym_name);

    /* `?Pat*` is a search, not a lookup: list the symbols whose names match,
     * one per line, the way Mathematica's ?Find* does. The matching itself is
     * Names[], so the pattern vocabulary is exactly Names' -- no second
     * implementation to drift. A pattern that matches nothing says so rather
     * than returning an empty result the caller cannot interpret. */
    bool wild = false;
    for (const char* w = sym_name; *w; w++)
        if (*w == '*' || *w == '@') { wild = true; break; }

    if (wild) {
        /* Return the LIST of matching names, not a rendered string, so the
         * result composes: Length[?Find*], Select[?Find*, ...] and Map all
         * work on it. Rendering is the front end's job -- the notebook lays
         * it out as a grid, the terminal prints the list. The matching is
         * Names[] itself, so the pattern vocabulary is exactly Names' and
         * there is no second implementation to drift. */
        Expr* na[1] = { expr_new_string(sym_name) };
        Expr* names = eval_and_free(
            expr_new_function(expr_new_symbol(SYM_Names), na, 1));
        if (!names || !head_is(names, SYM_List)) { expr_free(names); return NULL; }
        if (names->data.function.arg_count == 0)       /* audit Information#3 */
            mth_message("Information", "nomatch", "No symbol matching %s found.", sym_name);
        return names;
    }

    const char* doc = symtab_get_docstring(sym_name);
#if UP_VALUES
    /* The long form always follows the usage with the attribute, rule and
     * option lines (audit Information#1); the short form shows them only when
     * there is no usage to show instead. */
    SymbolDef* sd = symtab_lookup(sym_name);
    /* A user's own System`name (is_system 3, issue #201) is not a kernel
     * constant: its value is a definition and is shown. */
    bool internal_own = sd && sd->is_system && sd->is_system != 3;
    char* defs = (doc && !long_form) ? NULL : render_definitions(sym_name, internal_own);
    if (doc || defs) {
        size_t n = (doc ? strlen(doc) : 0) + (defs ? strlen(defs) : 0) + 2;
        char* combined = malloc(n);
        combined[0] = '\0';
        if (doc) strcat(combined, doc);
        if (doc && defs) strcat(combined, "\n");
        if (defs) strcat(combined, defs);
        if (defs) free(defs);
        Expr* r = expr_new_string(combined);
        free(combined);
        return r;
    }
    return info_no_information(sym_name);
#else
    (void)long_form;
    if (!doc) return info_no_information(sym_name);
    return expr_new_string(doc);
#endif
}

Expr* builtin_evenq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    if (arg->type == EXPR_INTEGER) {
        if (arg->data.integer % 2 == 0) {
            return expr_new_symbol(SYM_True);
        }
    }

    if (arg->type == EXPR_BIGINT) {
        return mpz_even_p(arg->data.bigint) ? expr_new_symbol(SYM_True) : expr_new_symbol(SYM_False);
    }

    return expr_new_symbol(SYM_False);
}

Expr* builtin_oddq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) {
        return NULL;
    }

    Expr* arg = res->data.function.args[0];

    if (arg->type == EXPR_INTEGER) {
        if (arg->data.integer % 2 != 0) {
            return expr_new_symbol(SYM_True);
        }
    }

    if (arg->type == EXPR_BIGINT) {
        return mpz_odd_p(arg->data.bigint) ? expr_new_symbol(SYM_True) : expr_new_symbol(SYM_False);
    }

    return expr_new_symbol(SYM_False);
}

/* Lift Integer, BigInt, or Rational[Integer|BigInt, Integer|BigInt] into an
 * initialized + canonicalized mpq_t. Returns false (and leaves out cleared)
 * for any other shape, or if the rational has a zero denominator. Used by
 * the BigInt-aware Mod and Quotient paths so Rational[10^50, 3] no longer
 * falls through to a lossy double. */
static bool mod_quot_expr_to_mpq(const Expr* e, mpq_t out) {
    mpq_init(out);
    if (e->type == EXPR_INTEGER) {
        mth_mpq_set_i64(out, e->data.integer, 1UL);
        return true;
    }
    if (e->type == EXPR_BIGINT) {
        mpq_set_z(out, e->data.bigint);
        return true;
    }
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2 &&
        expr_is_integer_like(e->data.function.args[0]) &&
        expr_is_integer_like(e->data.function.args[1])) {
        mpz_t num, den;
        mpz_init(num);
        mpz_init(den);
        expr_to_mpz(e->data.function.args[0], num);
        expr_to_mpz(e->data.function.args[1], den);
        if (mpz_sgn(den) == 0) {
            mpz_clears(num, den, NULL);
            mpq_clear(out);
            return false;
        }
        mpq_set_num(out, num);
        mpq_set_den(out, den);
        mpq_canonicalize(out);
        mpz_clears(num, den, NULL);
        return true;
    }
    mpq_clear(out);
    return false;
}

/* Build an Expr from a canonical mpq_t: returns a normalized Integer (or
 * BigInt) when the denominator is 1, else Rational[num, den] with both
 * components normalized. */
static Expr* mod_quot_mpq_to_expr(const mpq_t q) {
    if (mpz_cmp_ui(mpq_denref(q), 1) == 0) {
        return expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_numref(q)));
    }
    Expr* num = expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_numref(q)));
    Expr* den = expr_bigint_normalize(expr_new_bigint_from_mpz(mpq_denref(q)));
    Expr* args[2] = { num, den };
    return expr_new_function(expr_new_symbol(SYM_Rational), args, 2);
}

/* Coerce a real-numeric leaf (Integer/BigInt/Real/MPFR/Rational) to a double
 * for Mod's machine path.  Returns false for symbolic / complex operands so the
 * path declines rather than silently reading a Rational sibling as 0 -- the bug
 * that turned Mod[7/3, 0.5] into 0.0 and Mod[2.5, 1/3] into unevaluated. */
static bool mod_operand_to_double(const Expr* e, double* out) {
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;   return true;
        case EXPR_REAL:    *out = e->data.real;              return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    if (is_rational(e, &n, &d)) { *out = (double)n / (double)d; return true; }
    return false;
}

#ifdef USE_MPFR
/* Set an already-init2'd mpfr from a real-numeric leaf, Rational included.
 * Returns false for symbolic / complex operands. */
static bool mod_set_mpfr(mpfr_t out, const Expr* e) {
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, MPFR_RNDN); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,        MPFR_RNDN); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,          MPFR_RNDN); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,          MPFR_RNDN); return true;
        default: break;
    }
    if (is_rational(e, &n, &d)) {
        mth_mpfr_set_i64(out, n, MPFR_RNDN);
        mth_mpfr_div_i64(out, out, d, MPFR_RNDN);
        return true;
    }
    return false;
}
#endif

static Expr* mod_fast(Expr* res);

/* An infinite quantity: Infinity, -Infinity, ComplexInfinity, DirectedInfinity[_]. */
static bool mod_is_infinite(const Expr* e) {
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Infinity || e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_DirectedInfinity) return true;
        if (h == SYM_Times && e->data.function.arg_count == 2)   /* -Infinity */
            return mod_is_infinite(e->data.function.args[0]) ||
                   mod_is_infinite(e->data.function.args[1]);
    }
    return false;
}

static bool mod_is_exact_or_real_zero(const Expr* e) {
    return (e->type == EXPR_INTEGER && e->data.integer == 0) ||
           (e->type == EXPR_REAL && e->data.real == 0.0)
#ifdef USE_MPFR
        || (e->type == EXPR_MPFR && mpfr_zero_p(e->data.mpfr))
#endif
        ;
}

static bool mod_is_gaussian_int(Expr* e) {
    Expr *re, *im;
    return is_complex(e, &re, &im) && expr_is_integer_like(re) && expr_is_integer_like(im);
}

static Expr* mod_indeterminate(const char* head, const char* tag, const char* what) {
    mth_message(head, tag, "Indeterminate expression %s encountered.", what);
    return expr_new_symbol(SYM_Indeterminate);
}

/* Mod beyond the machine/rational fast paths:
 *   - a zero modulus with a numeric dividend is Indeterminate (Mod::indet);
 *   - an infinite dividend is Indeterminate (Infinity::indet), a real
 *     infinite modulus returns m unchanged, ComplexInfinity is Indeterminate;
 *   - complex (Gaussian, or inexact complex) operands use the nearest
 *     quotient, m - n Round[(m - d)/n] -- Mod[3 + 4 I, 2] is -1;
 *   - other exact numeric quantities use the floored one,
 *     m - n Floor[(m - d)/n] -- Mod[Pi, 1] is Pi - 3.
 * Symbolic operands, and anything whose quotient will not round, stay
 * unevaluated. */
static Expr* mod_general(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr** a = res->data.function.args;
    Expr* m = a[0];
    Expr* n = a[1];
    Expr* d = (argc == 3) ? a[2] : NULL;

    for (size_t i = 0; i < argc; i++)
        if (a[i]->type == EXPR_SYMBOL && a[i]->data.symbol.name == SYM_Indeterminate)
            return expr_new_symbol(SYM_Indeterminate);

    if (mod_is_infinite(m)) {
        if (!is_numeric_quantity(n) && !mod_is_infinite(n)) return NULL;
        char* s = expr_to_string(m);
        char buf[256];
        snprintf(buf, sizeof buf, "%s - %s", s ? s : "Infinity", s ? s : "Infinity");
        free(s);
        return mod_indeterminate("Infinity", "indet", buf);
    }
    if (!is_numeric_quantity(m) || (d && !is_numeric_quantity(d))) return NULL;
    if (mod_is_infinite(n)) {
        if (n->type == EXPR_SYMBOL && n->data.symbol.name == SYM_ComplexInfinity)
            return mod_indeterminate("Infinity", "indet", "0 ComplexInfinity");
        return expr_copy(m);
    }
    if (!is_numeric_quantity(n)) return NULL;
    if (mod_is_exact_or_real_zero(n)) {
        char* call = expr_to_string(res);
        Expr* out = mod_indeterminate("Mod", "indet", call ? call : "Mod[_, 0]");
        free(call);
        return out;
    }

    /* Gaussian integers: the direct Z[i] reduction (machine, else GMP). */
    {
        Expr *re, *im;
        bool any_complex = false;
        for (size_t i = 0; i < argc; i++)
            if (is_complex(a[i], &re, &im)) any_complex = true;
        if (any_complex) {
            Expr* g = nt_gaussian_mod(m, n, d);
            if (g) return g;
        }
    }

    /* Nearest (Round) for anything complex-valued, floored (Floor) otherwise. */
    bool complex = false;
    for (size_t i = 0; i < argc && !complex; i++) {
        int sign;
        Expr *re, *im;
        if (is_complex(a[i], &re, &im)) complex = true;
        else if (numeric_real_sign(a[i], &sign) == 0) complex = true;
    }
    /* m - n * R[(m - d) / n] */
    Expr* num = d ? expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(m),
                                   expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ expr_new_integer(-1), expr_copy(d) }, 2) }, 2)
                  : expr_copy(m);
    Expr* quot = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ num, expr_new_function(expr_new_symbol(SYM_Power),
                                   (Expr*[]){ expr_copy(n), expr_new_integer(-1) }, 2) }, 2);
    Expr* q = eval_and_free(expr_new_function(
                  expr_new_symbol(complex ? SYM_Round : SYM_Floor), &quot, 1));
    /* A quotient that would not round stays symbolic: leave Mod alone. */
    if (!(expr_is_integer_like(q) || mod_is_gaussian_int(q))) {
        expr_free(q);
        return NULL;
    }
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ expr_new_integer(-1), expr_copy(n), q }, 3);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                             (Expr*[]){ expr_copy(m), prod }, 2));
}

Expr* builtin_mod(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 2 && argc != 3) {
        /* The expected tag: argtu for one argument, argt otherwise. */
        if (argc == 1)
            mth_message("Mod", "argtu", "Mod called with 1 argument; 2 or 3 arguments are expected.");
        else
            mth_message("Mod", "argt", "Mod called with %zu arguments; 2 or 3 arguments are expected.", argc);
        return NULL;
    }
    Expr* fast = mod_fast(res);
    return fast ? fast : mod_general(res);
}

/* The machine / bignum / rational / MPFR paths. NULL when none applies. */
static Expr* mod_fast(Expr* res) {
    if (res->type != EXPR_FUNCTION || (res->data.function.arg_count != 2 && res->data.function.arg_count != 3)) {
        return NULL;
    }

    Expr* m_expr = res->data.function.args[0];
    Expr* n_expr = res->data.function.args[1];

    if (res->data.function.arg_count == 2) {
#ifdef USE_MPFR
        bool m_is_mpfr = (m_expr->type == EXPR_MPFR);
        bool n_is_mpfr = (n_expr->type == EXPR_MPFR);
#else
        bool m_is_mpfr = false;
        bool n_is_mpfr = false;
#endif
        bool m_is_num = (m_expr->type == EXPR_INTEGER || m_expr->type == EXPR_REAL || m_expr->type == EXPR_BIGINT || m_is_mpfr || is_rational_like(m_expr));
        bool n_is_num = (n_expr->type == EXPR_INTEGER || n_expr->type == EXPR_REAL || n_expr->type == EXPR_BIGINT || n_is_mpfr || is_rational_like(n_expr));
        if (!m_is_num || !n_is_num) return NULL;

#ifdef USE_MPFR
        /* Arbitrary-precision Mod. mpfr_fmod is correctly rounded however large
         * m/n is (m - n floor(m/n) at the operands' width loses log2|m/n|
         * bits), and its remainder has the sign of m; Mod's has that of n. An
         * integer operand is read exactly, a Rational 64 bits wider than the
         * widest operand. The result has the narrowest inexact width. */
        if (m_is_mpfr || n_is_mpfr) {
            long wide = numeric_combined_bits(m_expr, n_expr, 0) + 64;
            const Expr* ops[2] = { m_expr, n_expr };
            for (int i = 0; i < 2; i++)
                if (ops[i]->type == EXPR_BIGINT) {
                    long zb = (long)mpz_sizeinbase(ops[i]->data.bigint, 2);
                    if (zb > wide) wide = zb;
                }
            mpfr_prec_t prec = (mpfr_prec_t)numeric_contagion_bits(m_expr, n_expr);
            mpfr_t m, n, r;
            mpfr_init2(m, (mpfr_prec_t)wide);
            mpfr_init2(n, (mpfr_prec_t)wide);
            /* A Complex operand makes mod_set_mpfr fail: stay symbolic. */
            if (!mod_set_mpfr(m, m_expr) || !mod_set_mpfr(n, n_expr) ||
                mpfr_zero_p(n) || !mpfr_number_p(m) || !mpfr_number_p(n)) {
                mpfr_clears(m, n, (mpfr_ptr)0);
                return NULL;
            }
            mpfr_init2(r, (mpfr_prec_t)wide);
            mpfr_fmod(r, m, n, MPFR_RNDN);
            Expr* out = expr_new_mpfr_bits(prec);
            if (mpfr_zero_p(r)) mpfr_set_zero(out->data.mpfr, +1);
            else if ((mpfr_sgn(r) < 0) != (mpfr_sgn(n) < 0))
                mpfr_add(out->data.mpfr, r, n, MPFR_RNDN);
            else mpfr_set(out->data.mpfr, r, MPFR_RNDN);
            mpfr_clears(m, n, r, (mpfr_ptr)0);
            return out;
        }
#endif

        if ((m_expr->type == EXPR_INTEGER || m_expr->type == EXPR_BIGINT) &&
            (n_expr->type == EXPR_INTEGER || n_expr->type == EXPR_BIGINT)) {

            mpz_t m, n, r;
            expr_to_mpz(m_expr, m);
            expr_to_mpz(n_expr, n);
            if (mpz_cmp_ui(n, 0) == 0) {
                mpz_clears(m, n, NULL);
                return NULL;
            }

            mpz_init(r);
            mpz_fdiv_r(r, m, n);

            Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
            mpz_clears(m, n, r, NULL);
            return out;
        } else if (is_rational_like(m_expr) && is_rational_like(n_expr)) {
            /* Rational-aware Mod: at least one of m, n is a Rational (with
             * BigInt-capable components). Computes m - n * Floor[m/n] in
             * mpq. Catches Mod[Rational[10^50, 3], 7] and Mod[100/3, 7],
             * which the integer-only path skipped and the double fallback
             * either rejected or answered with garbage. */
            mpq_t m, n;
            if (!mod_quot_expr_to_mpq(m_expr, m)) return NULL;
            if (!mod_quot_expr_to_mpq(n_expr, n)) { mpq_clear(m); return NULL; }
            if (mpq_sgn(n) == 0) { mpq_clear(m); mpq_clear(n); return NULL; }

            mpq_t qmpq, prod, rmpq;
            mpz_t qint;
            mpq_inits(qmpq, prod, rmpq, NULL);
            mpz_init(qint);
            mpq_div(qmpq, m, n);
            mpz_fdiv_q(qint, mpq_numref(qmpq), mpq_denref(qmpq));
            mpq_set_z(prod, qint);
            mpq_mul(prod, prod, n);
            mpq_sub(rmpq, m, prod);
            mpq_canonicalize(rmpq);
            Expr* out = mod_quot_mpq_to_expr(rmpq);
            mpz_clear(qint);
            mpq_clears(m, n, qmpq, prod, rmpq, NULL);
            return out;
        } else if (m_expr->type == EXPR_BIGINT || n_expr->type == EXPR_BIGINT || m_expr->type == EXPR_INTEGER || n_expr->type == EXPR_INTEGER || m_expr->type == EXPR_REAL || n_expr->type == EXPR_REAL) {
            double m_val, n_val;
            if (!mod_operand_to_double(m_expr, &m_val) || !mod_operand_to_double(n_expr, &n_val))
                return NULL;
            if (n_val == 0.0) return NULL;
            /* the one machine Mod, shared with the buffer kernel and Compile
             * (numeric-tower review G3: m - n floor(m/n) collapsed to 0.) */
            double result;
            if (!mth_mod_machine(m_val, n_val, &result)) return NULL;
            return expr_new_real(result);
        }
    } else {
        Expr* d_expr = res->data.function.args[2];
        bool m_is_num = (m_expr->type == EXPR_INTEGER || m_expr->type == EXPR_REAL || m_expr->type == EXPR_BIGINT || is_rational_like(m_expr));
        bool n_is_num = (n_expr->type == EXPR_INTEGER || n_expr->type == EXPR_REAL || n_expr->type == EXPR_BIGINT || is_rational_like(n_expr));
        bool d_is_num = (d_expr->type == EXPR_INTEGER || d_expr->type == EXPR_REAL || d_expr->type == EXPR_BIGINT || is_rational_like(d_expr));
        if (!m_is_num || !n_is_num || !d_is_num) return NULL;

        if ((m_expr->type == EXPR_INTEGER || m_expr->type == EXPR_BIGINT) && 
            (n_expr->type == EXPR_INTEGER || n_expr->type == EXPR_BIGINT) && 
            (d_expr->type == EXPR_INTEGER || d_expr->type == EXPR_BIGINT)) {
            
            mpz_t m, n, d, m_minus_d, r;
            expr_to_mpz(m_expr, m);
            expr_to_mpz(n_expr, n);
            expr_to_mpz(d_expr, d);
            
            if (mpz_cmp_ui(n, 0) == 0) {
                mpz_clears(m, n, d, NULL);
                return NULL;
            }
            
            mpz_inits(m_minus_d, r, NULL);
            mpz_sub(m_minus_d, m, d);
            mpz_fdiv_r(r, m_minus_d, n);
            mpz_add(r, r, d);

            Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
            mpz_clears(m, n, d, m_minus_d, r, NULL);
            return out;
        } else if (is_rational_like(m_expr) && is_rational_like(n_expr) && is_rational_like(d_expr)) {
            /* Rational-aware 3-arg Mod: result = d + ((m-d) mod n). */
            mpq_t m, n, d;
            if (!mod_quot_expr_to_mpq(m_expr, m)) return NULL;
            if (!mod_quot_expr_to_mpq(n_expr, n)) { mpq_clear(m); return NULL; }
            if (!mod_quot_expr_to_mpq(d_expr, d)) { mpq_clear(m); mpq_clear(n); return NULL; }
            if (mpq_sgn(n) == 0) { mpq_clears(m, n, d, NULL); return NULL; }

            mpq_t diff, qmpq, prod, rmpq;
            mpz_t qint;
            mpq_inits(diff, qmpq, prod, rmpq, NULL);
            mpz_init(qint);
            mpq_sub(diff, m, d);
            mpq_div(qmpq, diff, n);
            mpz_fdiv_q(qint, mpq_numref(qmpq), mpq_denref(qmpq));
            mpq_set_z(prod, qint);
            mpq_mul(prod, prod, n);
            mpq_sub(rmpq, diff, prod);
            mpq_add(rmpq, rmpq, d);
            mpq_canonicalize(rmpq);
            Expr* out = mod_quot_mpq_to_expr(rmpq);
            mpz_clear(qint);
            mpq_clears(m, n, d, diff, qmpq, prod, rmpq, NULL);
            return out;
        } else if (m_expr->type == EXPR_BIGINT || n_expr->type == EXPR_BIGINT || d_expr->type == EXPR_BIGINT || m_expr->type == EXPR_INTEGER || n_expr->type == EXPR_INTEGER || d_expr->type == EXPR_INTEGER || m_expr->type == EXPR_REAL || n_expr->type == EXPR_REAL || d_expr->type == EXPR_REAL) {
            double m_val, n_val, d_val;
            if (!mod_operand_to_double(m_expr, &m_val) || !mod_operand_to_double(n_expr, &n_val) ||
                !mod_operand_to_double(d_expr, &d_val))
                return NULL;
            if (n_val == 0.0) return NULL;
            /* d + Mod[m - d, n] through the one machine Mod the 2-argument
             * path uses: the textbook m - n floor(m/n) collapses to 0 once
             * |m/n| passes 2^53 (numeric-tower review G3). */
            double mod_val;
            if (!mth_mod_machine(m_val - d_val, n_val, &mod_val)) return NULL;
            return expr_new_real(d_val + mod_val);
        }
    }
    return NULL;
}

typedef struct { double re; double im; } Cplx;

static bool get_numeric_as_complex(Expr* e, Cplx* out) {
    if (e->type == EXPR_INTEGER) {
        *out = (Cplx){ .re = (double)e->data.integer, .im = 0.0 };
        return true;
    }
    if (e->type == EXPR_BIGINT) {
        *out = (Cplx){ .re = numeric_mpz_to_double(e->data.bigint), .im = 0.0 };
        return true;
    }
    if (e->type == EXPR_REAL) {
        *out = (Cplx){ .re = e->data.real, .im = 0.0 };
        return true;
    }
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) {
        *out = (Cplx){ .re = mpfr_get_d(e->data.mpfr, MPFR_RNDN), .im = 0.0 };
        return true;
    }
#endif
    int64_t n, d;
    if (is_rational(e, &n, &d)) {
        *out = (Cplx){ .re = (double)n / d, .im = 0.0 };
        return true;
    }
    Expr *re_expr, *im_expr;
    if (is_complex(e, &re_expr, &im_expr)) {
        Cplx re_c, im_c;
        if (!get_numeric_as_complex(re_expr, &re_c) || !get_numeric_as_complex(im_expr, &im_c)) {
            return false; 
        }
        *out = (Cplx){ .re = re_c.re, .im = im_c.re };
        return true;
    }
    return false;
}

/* An exact real or Gaussian rational (Integer, BigInt, Rational, or Complex of
 * those) as re + im I in mpq (both initialised on true; nothing on false). */
static bool quot_exact_parts(const Expr* e, mpq_t re, mpq_t im) {
    Expr *r, *i;
    if (is_complex((Expr*)e, &r, &i)) {
        if (!is_rational_like(r) || !is_rational_like(i)) return false;
        if (!mod_quot_expr_to_mpq(r, re)) { mpq_clear(re); return false; }
        if (!mod_quot_expr_to_mpq(i, im)) { mpq_clears(re, im, NULL); return false; }
        return true;
    }
    if (!is_rational_like(e)) return false;
    if (!mod_quot_expr_to_mpq(e, re)) { mpq_clear(re); return false; }
    mpq_init(im);
    return true;
}

/* The nearest integer to x, ties to even (Round[]'s rule). */
static void quot_round_half_even_mpq(mpz_t out, const mpq_t x) {
    mpq_t t;
    mpq_init(t);
    mpq_set_ui(t, 1, 2);
    mpq_add(t, t, x);                                   /* x + 1/2 */
    mpz_fdiv_q(out, mpq_numref(t), mpq_denref(t));      /* floor */
    if (mpz_cmp_ui(mpq_denref(t), 1) == 0 && mpz_odd_p(out))
        mpz_sub_ui(out, out, 1);                        /* a tie: the even one */
    mpq_clear(t);
}

/* Quotient[m, n, d] for exact Gaussian operands: the Gaussian integer nearest
 * (m - d)/n, each part rounded half to even as the machine path does.  NULL
 * when an operand is inexact or n is 0. */
static Expr* quot_gaussian_exact(const Expr* m_e, const Expr* n_e, const Expr* d_e) {
    mpq_t mr, mi, nr, ni, dr, di, t, u, den;
    if (!quot_exact_parts(m_e, mr, mi)) return NULL;
    if (!quot_exact_parts(n_e, nr, ni)) { mpq_clears(mr, mi, NULL); return NULL; }
    if (d_e) {
        if (!quot_exact_parts(d_e, dr, di)) { mpq_clears(mr, mi, nr, ni, NULL); return NULL; }
    } else {
        mpq_inits(dr, di, NULL);
    }
    Expr* out = NULL;
    mpq_inits(t, u, den, NULL);
    mpq_mul(den, nr, nr); mpq_mul(t, ni, ni); mpq_add(den, den, t);   /* |n|^2 */
    if (mpq_sgn(den) != 0) {
        mpq_sub(mr, mr, dr); mpq_sub(mi, mi, di);                     /* w = m - d */
        mpz_t qr, qi;
        mpz_inits(qr, qi, NULL);
        /* w conj(n) / |n|^2 = (wr nr + wi ni + I (wi nr - wr ni)) / |n|^2 */
        mpq_mul(t, mr, nr); mpq_mul(u, mi, ni); mpq_add(t, t, u); mpq_div(t, t, den);
        quot_round_half_even_mpq(qr, t);
        mpq_mul(t, mi, nr); mpq_mul(u, mr, ni); mpq_sub(t, t, u); mpq_div(t, t, den);
        quot_round_half_even_mpq(qi, t);
        Expr* re = expr_bigint_normalize(expr_new_bigint_from_mpz(qr));
        if (mpz_sgn(qi) == 0) out = re;
        else out = make_complex(re, expr_bigint_normalize(expr_new_bigint_from_mpz(qi)));
        mpz_clears(qr, qi, NULL);
    }
    mpq_clears(mr, mi, nr, ni, dr, di, t, u, den, NULL);
    return out;
}

/* An integer-valued double (a floored or rounded quotient) as an exact
 * Integer, or a BigInt past the int64 range: a plain (int64_t) cast of a value
 * outside [-2^63, 2^63) is undefined behaviour.  The double is an integer, so
 * mpz_set_d is exact.  NULL for a non-finite value (a tiny divisor). */
static Expr* quot_integral_double(double q) {
    if (!isfinite(q)) return NULL;
    if (q >= -9223372036854775808.0 && q < 9223372036854775808.0)
        return expr_new_integer((int64_t)q);
    mpz_t qz;
    mpz_init(qz);
    mpz_set_d(qz, q);
    Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(qz));
    mpz_clear(qz);
    return out;
}

/* Banker's rounding (round half to even), matching Round[] exactly. Duplicated
 * from piecewise.c's static round_half_even (as ndkernels.c also does) rather
 * than exported, to keep the change local. Needed by the complex Quotient path:
 * Mathematica rounds the Gaussian quotient to the NEAREST integer with ties to
 * even, so Quotient[5 + 3 I, 2] is 2 + 2 I (ratio 2.5 + 1.5 I -> both halves to
 * the even 2), which plain C round() (ties away from zero) would get wrong. */
static double quot_round_half_even(double x) {
    double f = floor(x);
    double r = x - f;
    if (r < 0.5) return f;
    if (r > 0.5) return f + 1.0;
    if (fmod(fabs(f), 2.0) == 0.0) return f;   /* exactly .5: pick the even one */
    return f + 1.0;
}

Expr* builtin_quotient(Expr* res) {
    if (res->type != EXPR_FUNCTION || (res->data.function.arg_count != 2 && res->data.function.arg_count != 3)) {
        return NULL;
    }

    Expr* m_expr = res->data.function.args[0];
    Expr* n_expr = res->data.function.args[1];
    Expr* d_expr = (res->data.function.arg_count == 3) ? res->data.function.args[2] : NULL;

    bool is_m_complex = is_complex(m_expr, NULL, NULL);
    bool is_n_complex = is_complex(n_expr, NULL, NULL);
    bool is_d_complex = d_expr ? is_complex(d_expr, NULL, NULL) : false;

    if (is_m_complex || is_n_complex || is_d_complex) {
        /* Exact Gaussian operands: the quotient exactly (a double path lost
         * the low bits: Quotient[2^63 - 1 + I, 1 + I] was 2^62 - 2^62 I). */
        Expr* exact = quot_gaussian_exact(m_expr, n_expr, d_expr);
        if (exact) return exact;
        Cplx m, n, d = {0.0, 0.0};
        if (!get_numeric_as_complex(m_expr, &m) || !get_numeric_as_complex(n_expr, &n)) return NULL;
        if (d_expr && !get_numeric_as_complex(d_expr, &d)) return NULL;

        Cplx m_minus_d = { m.re - d.re, m.im - d.im };
        double n_norm_sq = n.re * n.re + n.im * n.im;
        if (n_norm_sq == 0.0) return NULL;

        Cplx z = {
            .re = (m_minus_d.re * n.re + m_minus_d.im * n.im) / n_norm_sq,
            .im = (m_minus_d.im * n.re - m_minus_d.re * n.im) / n_norm_sq
        };

        /* ROUND to the nearest Gaussian integer, NOT floor. Floor[(m-d)/n] is
         * the definition only for REAL arguments; for complex m or n, Quotient
         * is Gaussian-integer division — the quotient that minimises the norm of
         * the remainder — which rounds each part of the ratio to the nearest
         * integer (ties to even, like Round[]). This is what Mathematica does
         * and what the real path deliberately does not:
         *   Quotient[17.5 + 6 I, 1 + 2 I] == 6 - 6 I   (ratio 5.9 - 5.8 I)
         *   Quotient[10.4 + 8 I, 4. + 5 I] == 2        (ratio ~1.99 - 0.49 I)
         *   Quotient[5 + 3 I, 2]           == 2 + 2 I  (ratio 2.5 + 1.5 I)
         * A prior change floored this to "agree with the real branch", but the
         * two branches are supposed to differ: the presence of an imaginary part
         * changes which integer is nearest. floor gave 5 - 6 I, 1 - I and
         * 2 + I respectively — all wrong. (The compiler declines complex
         * Mod/Quotient in compile_infer.c, so there is no compiled twin to keep
         * in step; the real path it compiles still floors.) */
        Cplx result_cplx = { quot_round_half_even(z.re), quot_round_half_even(z.im) };

        /* Each part is an integer-valued double that may lie far outside int64
         * (Quotient[1.*^300 + I, 1 + I]): converted exactly, never cast. */
        Expr* re_part = quot_integral_double(result_cplx.re);
        if (!re_part) return NULL;
        if (result_cplx.im == 0.0) return re_part;
        Expr* im_part = quot_integral_double(result_cplx.im);
        if (!im_part) { expr_free(re_part); return NULL; }
        return make_complex(re_part, im_part);
    }

    /* Exact-integer fast path. Covers Integer and BigInt without ever
     * collapsing through a lossy double, which previously silently
     * corrupted Quotient[10^50, 7] to INT64_MIN (and any large-int64
     * input where the double quotient overflowed int64). */
    bool m_int = (m_expr->type == EXPR_INTEGER || m_expr->type == EXPR_BIGINT);
    bool n_int = (n_expr->type == EXPR_INTEGER || n_expr->type == EXPR_BIGINT);
    bool d_int = d_expr ? (d_expr->type == EXPR_INTEGER || d_expr->type == EXPR_BIGINT) : true;
    if (m_int && n_int && d_int) {
        mpz_t m, n, d, q;
        expr_to_mpz(m_expr, m);
        expr_to_mpz(n_expr, n);
        mpz_init(d);
        if (d_expr) expr_to_mpz(d_expr, d);
        if (mpz_sgn(n) == 0) {
            mpz_clears(m, n, d, NULL);
            return NULL;
        }
        mpz_init(q);
        mpz_sub(q, m, d);     /* q = m - d */
        mpz_fdiv_q(q, q, n);  /* q = floor((m-d)/n) */
        Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(q));
        mpz_clears(m, n, d, q, NULL);
        return out;
    }

    /* Rational-aware quotient: any of m, n, d is a Rational with BigInt-
     * capable components. Computes Floor[(m-d)/n] in mpq; result is an
     * integer (denominator drops via floor). Catches
     * Quotient[Rational[10^50, 3], 7] which the integer-only path
     * skipped and the double fallback corrupted via mpz_get_d. */
    if (is_rational_like(m_expr) && is_rational_like(n_expr) &&
        (!d_expr || is_rational_like(d_expr))) {
        mpq_t m, n, d;
        if (!mod_quot_expr_to_mpq(m_expr, m)) return NULL;
        if (!mod_quot_expr_to_mpq(n_expr, n)) { mpq_clear(m); return NULL; }
        if (d_expr) {
            if (!mod_quot_expr_to_mpq(d_expr, d)) { mpq_clear(m); mpq_clear(n); return NULL; }
        } else {
            mpq_init(d);  /* d defaults to 0 */
        }
        if (mpq_sgn(n) == 0) { mpq_clears(m, n, d, NULL); return NULL; }

        mpq_t diff, qmpq;
        mpq_inits(diff, qmpq, NULL);
        mpq_sub(diff, m, d);
        mpq_div(qmpq, diff, n);
        mpz_t qint;
        mpz_init(qint);
        mpz_fdiv_q(qint, mpq_numref(qmpq), mpq_denref(qmpq));
        Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(qint));
        mpz_clear(qint);
        mpq_clears(m, n, d, diff, qmpq, NULL);
        return out;
    }

    /* Exact real constants (Quotient[Pi, 1], Quotient[10, Pi]): Floor of
     * the exact quotient, the definition, which Floor decides exactly (as
     * Mod[10, Pi] already did) -- the double fallback below cannot read
     * them, and a rounded double would be wrong near an integer anyway. */
    bool exact_consts = false;
    {
        int sm, sn, sd = 0;
        exact_consts = comparisons_real_constant_sign(m_expr, &sm) &&
                       comparisons_real_constant_sign(n_expr, &sn) && sn != 0 &&
                       (!d_expr || comparisons_real_constant_sign(d_expr, &sd));
    }
    (void)exact_consts;
#ifdef USE_MPFR
    /* An arbitrary-precision operand: the double fallback below read it
     * through mpfr_get_d, so Quotient[N[10^30, 40] + 1/2, 1] was off by
     * 2*10^13. Floor of an MPFR value is exact, so hand the evaluator
     * Floor[(m - d)/n], the definition, at the operands' own precision. */
    if (exact_consts ||
        ((numeric_expr_is_mpfr(m_expr) || numeric_expr_is_mpfr(n_expr)
         || (d_expr && numeric_expr_is_mpfr(d_expr)))
        && expr_numeric_sign(n_expr) != 0)) {     /* a zero divisor declines below */
        Expr* num = d_expr
            ? expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(m_expr),
                  expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ expr_new_integer(-1), expr_copy(d_expr) }, 2) }, 2)
            : expr_copy(m_expr);
        Expr* quo = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ num,
                expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_copy(n_expr), expr_new_integer(-1) }, 2) }, 2);
        return expr_new_function(expr_new_symbol(SYM_Floor), (Expr*[]){ quo }, 1);
    }
#endif

    /* Fallback for any input that contains a Real / Rational / etc. The
     * previous double-only path is retained here. */
    double m_val, n_val, d_val = 0.0;
    Cplx temp;
    if (!get_numeric_as_complex(m_expr, &temp)) return NULL;
    m_val = temp.re;
    if (!get_numeric_as_complex(n_expr, &temp)) return NULL;
    n_val = temp.re;
    if (d_expr) {
        if (!get_numeric_as_complex(d_expr, &temp)) return NULL;
        d_val = temp.re;
    }

    if (n_val == 0.0) return NULL;

    /* floor() of a double is an integer-valued double; outside the int64
     * range the old (int64_t) cast was undefined behaviour (Quotient[1.*^300, 1]
     * gave -2^63). Convert exactly through GMP instead -- the double is an
     * integer, so mpz_set_d is exact. A non-finite quotient (tiny divisor)
     * stays unevaluated. */
    /* Two arguments: the exact floor of the exact quotient, the helper the
     * buffer kernel and Compile[] share (mth_quotient_machine). Three: the
     * offset is applied first, as before. */
    double q;
    if (!d_expr) {
        if (!mth_quotient_machine(m_val, n_val, &q)) return NULL;
    } else {
        q = floor((m_val - d_val) / n_val);
    }
    return quot_integral_double(q);
}

/* Depth of e. An atomic association counts only its values and is never
 * shallower than a one-level container: Depth[<||>] and Depth[<|a -> 1|>] are
 * 2, Depth[<|a -> <|b -> 1|>|>] is 3 (assoc_struct.h).
 *
 * `empty_is_two` selects the Depth[] builtin's rule that an empty compound has
 * depth 2 (Mathematica: Depth[{}] and Depth[f[]] are 2). Level's negative
 * level specs keep the other convention, which is also Mathematica's there:
 * Level[{{}}, {-2}] is {{{}}}, so {} sits at level -1. */
static int64_t get_expr_depth_ex(Expr* e, bool heads, bool empty_is_two);
struct DepthEx { int64_t max_d; bool heads, empty_is_two; };
static bool depth_ex_fn(Expr* el, void* ud) {
    struct DepthEx* dc = (struct DepthEx*)ud;
    int64_t d = get_expr_depth_ex(el, dc->heads, dc->empty_is_two);
    if (d > dc->max_d) dc->max_d = d;
    return true;
}

/* The depth of e when it needs no descent through FUNCTION arguments (an
 * atom, Rational/Complex, an NDArray, a payload sequence): stores it in *out
 * and returns true. A compound FUNCTION node returns false. */
static bool depth_leaf(Expr* e, bool heads, bool empty_is_two, int64_t* out) {
    /* An NDArray is the flat-storage equivalent of a rank-deep nested List,
     * so its Depth matches: a rank-r array has depth r + 1 (the atom level). */
    if (e->type == EXPR_NDARRAY) { *out = (int64_t)e->data.ndarray.rank + 1; return true; }
    /* A payload sequence (LinkedList, PVector, ...) nests like the List it
     * stands for, through its ds_ops row: typed storage holds atoms (depth 2
     * without visiting them), a boxed one is one more than its deepest element. */
    if (ds_has_each(e->type)) {
        const DsOps* o = ds_ops(e->type);
        if (o->length(e) > 0 && ds_atoms_only(e)) { *out = 2; return true; }
        struct DepthEx dc = { empty_is_two ? 1 : 0, heads, empty_is_two };
        ds_each(e, depth_ex_fn, &dc);
        *out = dc.max_d + 1;
        return true;
    }
    if (e->type != EXPR_FUNCTION) { *out = 1; return true; }
    // Rational and Complex are considered atomic in terms of Depth/Length in Mathematica
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Rational || h == SYM_Complex) { *out = 1; return true; }
    }
    return false;
}

/* One FUNCTION node on the explicit Depth stack: the next child to visit
 * (the arguments, then the head when Heads -> True) and the deepest child
 * seen so far. */
typedef struct { Expr* e; size_t next; int64_t max_d; bool assoc; } DepthFrame;

/* Iterative over an explicit heap stack, so an expression nested to any depth
 * it can exist at (Nest[List, 1, 200000]) is measured without exhausting the
 * C stack (audit Depth#2). O(size of e). */
static int64_t get_expr_depth_ex(Expr* e, bool heads, bool empty_is_two) {
    int64_t d;
    if (depth_leaf(e, heads, empty_is_two, &d)) return d;
    size_t n = 0, cap = 64;
    DepthFrame* st = malloc(cap * sizeof(DepthFrame));
    if (!st) return 0;
    bool assoc = assoc_is_wellformed(e);
    st[n++] = (DepthFrame){ e, 0, (assoc || empty_is_two) ? 1 : 0, assoc };
    for (;;) {
        DepthFrame* f = &st[n - 1];
        size_t argc = f->e->data.function.arg_count;
        if (f->next == argc + (heads ? 1u : 0u)) {
            d = f->max_d + 1;
            if (--n == 0) break;
            if (d > st[n - 1].max_d) st[n - 1].max_d = d;
            continue;
        }
        Expr* c = f->next < argc ? struct_part(f->e, f->next, f->assoc)
                                 : f->e->data.function.head;
        f->next++;
        if (depth_leaf(c, heads, empty_is_two, &d)) {
            if (d > f->max_d) f->max_d = d;
            continue;
        }
        if (n == cap) {
            DepthFrame* g = realloc(st, 2 * cap * sizeof(DepthFrame));
            if (!g) { free(st); return 0; }
            st = g; cap *= 2;
        }
        assoc = assoc_is_wellformed(c);
        st[n++] = (DepthFrame){ c, 0, (assoc || empty_is_two) ? 1 : 0, assoc };
    }
    free(st);
    return d;
}

static int64_t get_expr_depth(Expr* e, bool heads) {
    return get_expr_depth_ex(e, heads, false);
}

Expr* builtin_depth(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    Expr* e = res->data.function.args[0];
    bool heads = false;
    /* Every argument after the first must be an option rule (audit Depth#1:
     * Rule[] and Rule[Heads] were read as two-argument rules and crashed). */
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        Expr* opt = res->data.function.args[i];
        bool rule = opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
                    opt->data.function.head->type == EXPR_SYMBOL &&
                    (opt->data.function.head->data.symbol.name == SYM_Rule ||
                     opt->data.function.head->data.symbol.name == SYM_RuleDelayed);
        if (!rule) {
            char* bad = expr_to_string(opt);
            char* call = expr_to_string(res);
            mth_message("Depth", "nonopt",
                        "Options expected (instead of %s) beyond position 1 in %s. "
                        "An option must be a rule or a list of rules.",
                        bad ? bad : "?", call ? call : "?");
            free(bad); free(call);
            return NULL;
        }
        Expr* key = opt->data.function.args[0];
        Expr* val = opt->data.function.args[1];
        if (key->type == EXPR_SYMBOL && key->data.symbol.name == SYM_Heads)
            heads = val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_True;
    }
    return expr_new_integer(get_expr_depth_ex(e, heads, true));
}

/* Growable stack of borrowed Expr pointers for the additive walkers below
 * (LeafCount, ByteCount): their totals are sums over nodes, so a plain
 * pending-node stack replaces the recursion and the walk survives any nesting
 * depth (audit ByteCount#1; LeafCount crashed the same way). Returns false on
 * allocation failure. */
typedef struct { Expr** v; size_t n, cap; } NodeStack;
static bool node_push(NodeStack* s, Expr* e) {
    if (s->n == s->cap) {
        size_t nc = s->cap ? 2 * s->cap : 64;
        Expr** g = realloc(s->v, nc * sizeof(Expr*));
        if (!g) return false;
        s->v = g; s->cap = nc;
    }
    s->v[s->n++] = e;
    return true;
}

/* LeafCount of one LinkedList: as the List it stands for, a head leaf and the
 * elements' leaves. */
static int64_t leaf_count_llist(Expr* e, bool heads) {
    const LinkedList* ll = e->data.llist;
    int64_t n = ll_length(ll), count = heads ? 1 : 0;
    if (ll_kind(ll) != LL_BOXED && ll_kind(ll) != LL_CPLX) return count + n;
    for (int64_t i = 0; i < n; i++) {
        bool own;
        Expr* el = ll_elem_view(ll, i, &own);
        count += leaf_count_internal(el, heads);
        ll_elem_done(el, own);
    }
    return count;
}

int64_t leaf_count_internal(Expr* e, bool heads) {
    if (!e) return 0;
    NodeStack st = { NULL, 0, 0 };
    int64_t count = 0;
    for (;;) {
        if (e->type == EXPR_LINKEDLIST) {
            count += leaf_count_llist(e, heads);
        } else if (e->type != EXPR_FUNCTION) {
            count += 1;
        } else {
            /* An atomic association contributes its head and its values only:
             * LeafCount[<|a -> 1|>] is 2 (assoc_struct.h). */
            bool assoc = assoc_is_wellformed(e);
            if (heads && !node_push(&st, e->data.function.head)) goto oom;
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (!node_push(&st, struct_part(e, i, assoc))) goto oom;
        }
        if (st.n == 0) break;
        e = st.v[--st.n];
    }
oom:  /* a partial count only if the walk stack itself could not grow */
    free(st.v);
    return count;
}

Expr* builtin_leafcount(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 || res->data.function.arg_count > 2) return NULL;
    
    Expr* expr = res->data.function.args[0];
    bool heads = true;
    
    if (res->data.function.arg_count == 2) {
        Expr* opt = res->data.function.args[1];
        if (opt->type == EXPR_FUNCTION && opt->data.function.head->type == EXPR_SYMBOL && opt->data.function.head->data.symbol.name == SYM_Rule && opt->data.function.arg_count == 2) {
            if (opt->data.function.args[0]->type == EXPR_SYMBOL && opt->data.function.args[0]->data.symbol.name == SYM_Heads) {
                if (opt->data.function.args[1]->type == EXPR_SYMBOL && opt->data.function.args[1]->data.symbol.name == SYM_False) {
                    heads = false;
                }
            }
        }
    }
    
    int64_t count = leaf_count_internal(expr, heads);
    return expr_new_integer(count);
}

/* Bytes of one node, excluding its FUNCTION head and argument nodes (the walk
 * in byte_count_internal counts those). */
static int64_t byte_count_internal(Expr* e);
static int64_t byte_count_node(Expr* e) {
    int64_t total = sizeof(Expr);
    switch (e->type) {
        case EXPR_SYMBOL:
            if (e->data.symbol.name) total += strlen(e->data.symbol.name) + 1;
            break;
        case EXPR_STRING:
            if (e->data.string) total += strlen(e->data.string) + 1;
            break;
        case EXPR_FUNCTION:
            if (e->data.function.arg_count > 0 && e->data.function.args)
                total += sizeof(Expr*) * e->data.function.arg_count;
            break;
        case EXPR_BIGINT:
            /* GMP significand: mpz_size limbs of mp_limb_t each. */
            total += (int64_t)(mpz_size(e->data.bigint) * sizeof(mp_limb_t));
            break;
        case EXPR_NDARRAY:
            /* Two owned allocations beyond the Expr node: the dims[] array
             * (rank int64_t entries) and the flat row-major data buffer
             * (element count * bytes-per-element for the dtype). The buffer
             * is the dominant cost and the whole point of the object. */
            total += (int64_t)((size_t)e->data.ndarray.rank * sizeof(int64_t));
            total += (int64_t)(ndarray_size(e) * ndt_elem_size(e->data.ndarray.dtype));
            break;
        case EXPR_LINKEDLIST:
            /* Header and chunk buffers plus every element's bytes, walking
             * nested lists without recursion. (A list never contains itself:
             * mutators reject cycles.) */
            total += ll_byte_count(e->data.llist, byte_count_internal);
            break;
        case EXPR_SPARSE: {
            /* The payload: dims, the index pattern (row pointers and the
             * coordinates of each stored entry), the value buffer and the
             * background. It grows with the stored entries, as the array's
             * memory does; it was a flat 56 for every SparseArray. */
            const SparseArray* sa = e->data.sparse;
            if (!sa) break;
            total += (int64_t)sizeof(SparseArray);
            total += (int64_t)((size_t)sa->rank * sizeof(int64_t));
            total += byte_count_internal(sa->bg);
            const SparsePattern* p = sa->pat;
            int64_t nnz = p ? p->nnz : 0;
            if (p) {
                total += (int64_t)sizeof(SparsePattern);
                total += (p->nrows + 1) * (int64_t)sizeof(int64_t);
                total += nnz * p->width * (int64_t)(p->idx32 ? sizeof(int32_t) : sizeof(int64_t));
            }
            switch (sa->kind) {
                case SPV_INT64: total += nnz * (int64_t)sizeof(int64_t); break;
                case SPV_F64:   total += nnz * (int64_t)sizeof(double); break;
                case SPV_C128:  total += nnz * (int64_t)(2 * sizeof(double)); break;
                case SPV_EXPR: {
                    Expr* const* v = (Expr* const*)sa->vals;
                    total += nnz * (int64_t)sizeof(Expr*);
                    for (int64_t i = 0; v && i < nnz; i++) total += byte_count_internal(v[i]);
                    break;
                }
            }
            break;
        }
#ifdef USE_MPFR
        case EXPR_MPFR:
            /* Significand storage scales with the value's precision in bits. */
            total += (int64_t)mpfr_custom_get_size(mpfr_get_prec(e->data.mpfr));
            break;
#endif
        default:
            break;
    }
    return total;
}

/* Sum over every node of the tree, on an explicit stack so an expression of
 * any nesting depth is measured (audit ByteCount#1). */
static int64_t byte_count_internal(Expr* e) {
    if (!e) return 0;
    NodeStack st = { NULL, 0, 0 };
    int64_t total = 0;
    for (;;) {
        total += byte_count_node(e);
        if (e->type == EXPR_FUNCTION) {
            if (e->data.function.head && !node_push(&st, e->data.function.head)) goto oom;
            if (e->data.function.args)
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    if (e->data.function.args[i] && !node_push(&st, e->data.function.args[i]))
                        goto oom;
        }
        if (st.n == 0) break;
        e = st.v[--st.n];
    }
oom:  /* a partial count only if the walk stack itself could not grow */
    free(st.v);
    return total;
}

Expr* builtin_bytecount(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    return expr_new_integer(byte_count_internal(res->data.function.args[0]));
}

/* ----------------------------------------------------------------------- *
 * Hash[expr] / Hash[expr, type] / Hash[expr, type, format]
 *
 * This first cut implements the default "Expression" hash type only: the
 * 64-bit FNV-1a structural hash computed by expr_hash() over the internal
 * tree of the (already evaluated) argument.  As in Mathematica the value is
 * implementation-defined -- it may differ between systems and versions -- so
 * callers must treat it as a stable key within a build, not a portable digest.
 * Unsupported hash types (SHA*, MD*, CRC*, ...) and formats that need a
 * ByteArray type are deliberately left unevaluated for now.
 * ----------------------------------------------------------------------- */

/* Surface a uint64 hash as a Mathilda integer: a plain EXPR_INTEGER when it
 * fits the signed int64 range, otherwise an exact bigint (the hash is an
 * unsigned 64-bit value, so its high bit being set overflows int64). */
static Expr* hash_make_integer(uint64_t h) {
    if (h <= (uint64_t)INT64_MAX) return expr_new_integer((int64_t)h);
    mpz_t t;
    mpz_init(t);
    /* Import the native 64-bit word directly -- portable regardless of the
     * platform's `unsigned long` width or byte order. */
    mpz_import(t, 1, 1, sizeof(uint64_t), 0, 0, &h);
    Expr* e = expr_bigint_normalize(expr_new_bigint_from_mpz(t));
    mpz_clear(t);
    return e;
}

/* Render a uint64 hash in a string format.  Returns a freshly malloc'd,
 * NUL-terminated string the caller must free(), or NULL for an unsupported
 * format (the builtin then stays unevaluated). */
static char* hash_format(uint64_t h, const char* fmt) {
    char* out = NULL;
    if (strcmp(fmt, "DecimalString") == 0) {
        out = (char*)malloc(21);                 /* up to 20 digits + NUL */
        if (out) snprintf(out, 21, "%" PRIu64, h);
    } else if (strcmp(fmt, "HexString") == 0) {
        out = (char*)malloc(17);                 /* 16 hex digits + NUL */
        if (out) snprintf(out, 17, "%016" PRIx64, h);   /* big-endian numeric */
    } else if (strcmp(fmt, "HexStringLittleEndian") == 0) {
        out = (char*)malloc(17);
        if (out) {
            /* The eight bytes of h in little-endian order (least-significant
             * byte first), each as two lowercase hex digits. */
            for (int i = 0; i < 8; i++) {
                unsigned byte = (unsigned)((h >> (8 * i)) & 0xFFu);
                snprintf(out + 2 * i, 3, "%02x", byte);
            }
        }
    } else if (strcmp(fmt, "Base36String") == 0) {
        /* Minimal lowercase base-36 (digits 0-9a-z), as IntegerString[h, 36]. */
        static const char digits[] = "0123456789abcdefghijklmnopqrstuvwxyz";
        char tmp[14];                            /* ceil(64/log2(36)) = 13 + NUL */
        int pos = 14;
        tmp[--pos] = '\0';
        if (h == 0) {
            tmp[--pos] = '0';
        } else {
            while (h > 0) { tmp[--pos] = digits[h % 36]; h /= 36; }
        }
        size_t len = (size_t)(14 - pos);
        out = (char*)malloc(len);
        if (out) memcpy(out, tmp + pos, len);
    }
    return out;  /* NULL for "Integer", "ByteArray", "Base64Encoding", unknown */
}

/* The bytes a digest type hashes: a String's own UTF-8 bytes, a
 * ByteArray[{b1, ...}]'s bytes (each an Integer 0..255), and for any other
 * expression the UTF-8 text of its InputForm. The first two are the
 * reference's values exactly; the reference hashes other expressions through
 * an undocumented internal serialisation, which this does not reproduce.
 * Returns a malloc'd buffer (caller frees) or NULL on a malformed ByteArray. */
static uint8_t* hash_input_bytes(Expr* e, size_t* n) {
    if (e->type == EXPR_STRING) {
        size_t len = strlen(e->data.string);
        uint8_t* b = malloc(len ? len : 1);
        if (b && len) memcpy(b, e->data.string, len);
        *n = len;
        return b;
    }
    if (e->type == EXPR_FUNCTION && head_is(e, SYM_ByteArray) && e->data.function.arg_count == 1) {
        Expr* l = e->data.function.args[0];
        if (!head_is(l, SYM_List)) return NULL;
        size_t len = l->data.function.arg_count;
        uint8_t* b = malloc(len ? len : 1);
        if (!b) return NULL;
        for (size_t i = 0; i < len; i++) {
            Expr* v = l->data.function.args[i];
            if (v->type != EXPR_INTEGER || v->data.integer < 0 || v->data.integer > 255) { free(b); return NULL; }
            b[i] = (uint8_t)v->data.integer;
        }
        *n = len;
        return b;
    }
    char* text = expr_to_string_inputform_display(e);
    if (!text) return NULL;
    *n = strlen(text);
    return (uint8_t*)text;
}

/* A digest of `len` bytes in the requested format; NULL (after Hash::uform)
 * for an unknown one. The integer reading is big-endian, which is what every
 * format is defined against: "HexString" is its hex digits, "DecimalString"
 * its decimal digits zero-padded to the width of the largest digest of that
 * size (78 for 256 bits), "HexStringLittleEndian" the bytes reversed. */
static Expr* hash_digest_result(const uint8_t* d, int len, const char* fmt) {
    static const char hex[] = "0123456789abcdef";
    if (strcmp(fmt, "Integer") == 0 || strcmp(fmt, "DecimalString") == 0 ||
        strcmp(fmt, "Base36String") == 0) {
        mpz_t t;
        mpz_init(t);
        mpz_import(t, (size_t)len, 1, 1, 1, 0, d);
        Expr* out;
        if (fmt[0] == 'I') {
            out = expr_bigint_normalize(expr_new_bigint_from_mpz(t));
        } else {
            int base = fmt[0] == 'D' ? 10 : 36;
            char* digits = mpz_get_str(NULL, base, t);
            size_t nd = strlen(digits);
            size_t width = nd;
            if (base == 10) {                    /* ceil(8 len log10 2) */
                width = ((size_t)len * 8u * 30103u + 99999u) / 100000u;
                if (width < nd) width = nd;
            }
            char* buf = malloc(width + 1);
            memset(buf, '0', width - nd);
            memcpy(buf + (width - nd), digits, nd + 1);
            out = expr_new_string(buf);
            free(buf);
            void (*freefn)(void*, size_t);
            mp_get_memory_functions(NULL, NULL, &freefn);
            freefn(digits, nd + 1);
        }
        mpz_clear(t);
        return out;
    }
    if (strcmp(fmt, "HexString") == 0 || strcmp(fmt, "HexStringLittleEndian") == 0) {
        bool le = fmt[9] == 'L';
        char buf[2 * HASH_DIGEST_MAX + 1];
        for (int i = 0; i < len; i++) {
            uint8_t v = d[le ? len - 1 - i : i];
            buf[2 * i] = hex[v >> 4];
            buf[2 * i + 1] = hex[v & 15];
        }
        buf[2 * len] = '\0';
        return expr_new_string(buf);
    }
    if (strcmp(fmt, "Base64Encoding") == 0) {
        static const char b64[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
        char buf[4 * ((HASH_DIGEST_MAX + 2) / 3) + 1];
        int o = 0;
        for (int i = 0; i < len; i += 3) {
            uint32_t v = (uint32_t)d[i] << 16;
            if (i + 1 < len) v |= (uint32_t)d[i + 1] << 8;
            if (i + 2 < len) v |= d[i + 2];
            buf[o++] = b64[(v >> 18) & 63];
            buf[o++] = b64[(v >> 12) & 63];
            buf[o++] = i + 1 < len ? b64[(v >> 6) & 63] : '=';
            buf[o++] = i + 2 < len ? b64[v & 63] : '=';
        }
        buf[o] = '\0';
        return expr_new_string(buf);
    }
    if (strcmp(fmt, "ByteArray") == 0) {
        Expr** el = malloc(sizeof(Expr*) * (size_t)len);
        for (int i = 0; i < len; i++) el[i] = expr_new_integer(d[i]);
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), el, (size_t)len);
        free(el);
        return expr_new_function(expr_new_symbol(SYM_ByteArray), &list, 1);
    }
    mth_message("Hash", "uform", "Invalid hash format %s.", fmt);
    return NULL;
}

/* Hash[expr], Hash[expr, "type"], Hash[expr, "type", "format"].
 *   "Expression" (the default): Mathilda's own 64-bit expression hash.
 *   A digest type (hash_digest.h: MD5, SHA, SHA224/256/384/512, SHA256SHA256,
 *   SHA3-*, Keccak*, CRC32, Adler32) over hash_input_bytes.
 * Formats: "Integer" (default), "HexString", "HexStringLittleEndian",
 * "DecimalString", "Base36String", "Base64Encoding", "ByteArray". An unknown
 * type is Hash::invhash, an unknown format Hash::uform; both stay unevaluated,
 * as does a type the reference has and this build lacks (MD2, MD4, RIPEMD160). */
Expr* builtin_hash(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;       /* stay symbolic, no message */

    Expr* type = argc >= 2 ? res->data.function.args[1] : NULL;
    Expr* fmt = argc == 3 ? res->data.function.args[2] : NULL;
    if (type && type->type != EXPR_STRING) {
        char* s = expr_to_string(type);
        mth_message("Hash", "invhash", "%s is not a valid Hash specification.", s ? s : "?");
        free(s);
        return NULL;
    }
    if (fmt && fmt->type != EXPR_STRING) {
        char* s = expr_to_string(fmt);
        mth_message("Hash", "uform", "Invalid hash format %s.", s ? s : "?");
        free(s);
        return NULL;
    }
    const char* fs = fmt ? fmt->data.string : "Integer";

    if (!type || strcmp(type->data.string, "Expression") == 0) {
        uint64_t h = expr_hash(res->data.function.args[0]);  /* borrows the arg */
        if (strcmp(fs, "Integer") == 0) return hash_make_integer(h);
        uint8_t be[8];
        for (int i = 0; i < 8; i++) be[i] = (uint8_t)(h >> (56 - 8 * i));
        if (strcmp(fs, "Base64Encoding") == 0 || strcmp(fs, "ByteArray") == 0)
            return hash_digest_result(be, 8, fs);
        char* str = hash_format(h, fs);
        if (!str) { mth_message("Hash", "uform", "Invalid hash format %s.", fs); return NULL; }
        Expr* out = expr_new_string(str);             /* copies str */
        free(str);
        return out;
    }

    /* Classify the type on the empty string (one block) before reading the
     * argument, so an unknown or unbuilt type never pays for the bytes. */
    uint8_t digest[HASH_DIGEST_MAX];
    int len = hash_digest(type->data.string, (const uint8_t*)"", 0, digest);
    if (len == 0) {
        mth_message("Hash", "invhash", "%s is not a valid Hash specification.", type->data.string);
        return NULL;
    }
    if (len < 0) return NULL;                     /* known type, not built here */
    size_t n = 0;
    uint8_t* bytes = hash_input_bytes(res->data.function.args[0], &n);
    if (!bytes) return NULL;
    len = hash_digest(type->data.string, bytes, n, digest);
    free(bytes);
    return hash_digest_result(digest, len, fs);
}

static void level_rec(Expr* e, int64_t current_level, int64_t min_l, int64_t max_l, bool heads, Expr*** results, size_t* count, size_t* cap) {
    if (max_l >= 0 && current_level > max_l) return;

    int64_t d = get_expr_depth(e, heads);

    /* Rational[n,d] and Complex[re,im] are atomic per Mathematica's AtomQ
     * semantics: Level must not descend into their parts and must not visit
     * their head, regardless of the Heads option. */
    bool atomic = false;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Rational || h == SYM_Complex) atomic = true;
    }

    if (e->type == EXPR_LINKEDLIST && !(max_l >= 0 && current_level >= max_l)) {
        LinkedList* snap = ll_copy(e->data.llist);
        int64_t n = ll_length(snap);
        for (int64_t i = 0; i < n; i++) {
            bool own;
            Expr* el = ll_elem_view(snap, i, &own);
            level_rec(el, current_level + 1, min_l, max_l, heads, results, count, cap);
            ll_elem_done(el, own);
        }
        ll_release(snap);
    }

    if (e->type == EXPR_FUNCTION && !atomic) {
        /* An association's parts are its values (assoc_struct.h). */
        bool assoc = assoc_is_wellformed(e);
        if (heads) level_rec(e->data.function.head, current_level + 1, min_l, max_l, heads, results, count, cap);
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            level_rec(struct_part(e, i, assoc), current_level + 1, min_l, max_l, heads, results, count, cap);
        }
    }

    bool match = true;
    if (min_l >= 0) {
        if (current_level < min_l) match = false;
    } else {
        if (d > -min_l) match = false;
    }

    if (max_l >= 0) {
        if (current_level > max_l) match = false;
    } else {
        if (d < -max_l) match = false;
    }

    if (match) {
        if (*count == *cap) {
            *cap *= 2;
            *results = realloc(*results, sizeof(Expr*) * (*cap));
        }
        (*results)[(*count)++] = expr_copy(e);
    }
}

Expr* builtin_level(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    /* Without this Level[nd, {2}] walked an atom and answered {}. A visible NDArray is an atom here; see ndarray_visible_delist_retry. */
    { Expr* nd_ = ndarray_visible_delist_retry(res, 0, false); if (nd_) return nd_; }
    Expr* e = res->data.function.args[0];
    Expr* ls = res->data.function.args[1];

    int64_t min_l = 1, max_l = 1;
    if (!mth_level_spec_parse(ls, &min_l, &max_l)) {   /* the shared parser */
        mth_level_spec_message(SYM_Level, ls);
        return NULL;
    }

    /* Level[expr, levelspec, f, opts]: a third argument that is not an option
     * rule is the head applied to the parts (Level[a + b, {1}, g] is
     * g[a, b]); it was skipped as an unrecognised option, giving a List. */
    /* An option argument -- a rule, or a possibly empty list of rules, so
     * Level[e, {1}, {}] is Level[e, {1}] (issue #146) -- is never f. */
    bool heads = false;
    Expr* f = NULL;
    size_t argc_l = res->data.function.arg_count;
    for (size_t i = 2; i < argc_l; i++) {
        Expr* opt = res->data.function.args[i];
        bool is_opt = (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
                       (head_is(opt, SYM_Rule) || head_is(opt, SYM_RuleDelayed)))
                      || options_is_option_arg(opt);
        if (!is_opt) {
            if (i != 2) return NULL;                 /* only slot 3 holds f */
            f = opt;
        }
    }
    if (argc_l > 2) {
        const Expr* hv = options_find(res->data.function.args + 2, argc_l - 2, SYM_Heads);
        if (hv) heads = hv->type == EXPR_SYMBOL && hv->data.symbol.name == SYM_True;
    }

    size_t count = 0, cap = 16;
    Expr** results = malloc(sizeof(Expr*) * cap);
    level_rec(e, 0, min_l, max_l, heads, &results, &count, &cap);

    Expr* list = expr_new_function(f ? expr_copy(f) : expr_new_symbol(SYM_List), results, count);
    free(results);
    return list;
}

/*
 * Increment / Decrement / PreIncrement / PreDecrement / AddTo / SubtractFrom
 *
 * All six operators follow the same pattern:
 *   1. Resolve the ultimate symbol that holds the mutable value. For a plain
 *      symbol argument this is the symbol itself; for a Part[sym, ...]
 *      argument it is the underlying sym.
 *   2. If that symbol has no OwnValue, emit an X::rvalue message and leave
 *      the expression unevaluated (returning NULL from the builtin).
 *   3. Evaluate the l-value to obtain the current value.
 *   4. Combine it with the delta (Plus for Increment/AddTo, Plus[v, Times[-1,dx]]
 *      for Decrement/SubtractFrom) and re-evaluate so list threading, symbolic
 *      simplification etc. all happen naturally.
 *   5. Write the new value back via Set, which already knows how to update a
 *      plain symbol or an indexed Part target.
 *   6. Return the old value (Increment/Decrement) or the new value
 *      (PreIncrement/PreDecrement, AddTo, SubtractFrom).
 */

/* Return the name of the symbol ultimately holding the mutable value for an
 * l-value used with Increment-family operators. Supports plain symbols and
 * Part[sym, ...] lvalues. Returns NULL for anything else. */
static const char* lvalue_symbol_name(Expr* lhs) {
    if (!lhs) return NULL;
    if (lhs->type == EXPR_SYMBOL) return lhs->data.symbol.name;
    if (lhs->type == EXPR_FUNCTION &&
        lhs->data.function.head->type == EXPR_SYMBOL &&
        lhs->data.function.arg_count >= 1 &&
        lhs->data.function.head->data.symbol.name == SYM_Part) {
        return lvalue_symbol_name(lhs->data.function.args[0]);
    }
    return NULL;
}

/* The l-value `lhs` with the indices of every Part layer evaluated, once.
 * A read-modify-write operator reads the target and then assigns it through
 * Set; handing both the HELD Part made each evaluate the indices, so
 * l[[i++]]-- read l[[1]], wrote l[[2]] and advanced i twice (audit
 * Decrement#1, DivideBy#1, TimesBy#1).  A plain symbol comes back as itself
 * (a refcount bump).  A Throw / Abort out of an index is returned in
 * *unwind (caller owns) and the result is NULL. */
static Expr* lvalue_freeze_parts(Expr* lhs, Expr** unwind) {
    *unwind = NULL;
    if (!(lhs->type == EXPR_FUNCTION && head_is(lhs, SYM_Part) &&
          lhs->data.function.arg_count >= 1))
        return expr_copy(lhs);
    size_t n = lhs->data.function.arg_count;
    Expr* base = lvalue_freeze_parts(lhs->data.function.args[0], unwind);
    if (!base) return NULL;
    Expr* out = expr_new_function(expr_copy(lhs->data.function.head), NULL, n);
    out->data.function.args[0] = base;
    for (size_t i = 1; i < n; i++) {
        Expr* ix = evaluate(lhs->data.function.args[i]);
        if (eval_is_inflight_unwind(ix)) {
            *unwind = ix;
            for (size_t j = i; j < n; j++) out->data.function.args[j] = expr_new_integer(0);
            expr_free(out);
            return NULL;
        }
        out->data.function.args[i] = ix;
    }
    return out;
}

/* How the current value and dx are combined.  Kept as a mode rather than a
 * `negate` flag because TimesBy/DivideBy differ from AddTo/SubtractFrom in the
 * HEAD, not the sign, and every other step of the six operators is identical. */
enum { IC_ADD = 0, IC_SUB, IC_MUL, IC_DIV };

/* Shared worker. dx is the amount to combine in (caller owns; we make our own
 * copies) and `mode` says how. If pre is true, the new value is returned;
 * otherwise the old value is returned. op_name is used only to compose the
 * X::rvalue diagnostic. */
static Expr* increment_core(Expr* lhs, Expr* dx, int mode, bool pre, const char* op_name) {
    const char* sym = lvalue_symbol_name(lhs);
    /* An indexed l-value f[i, ...] (a DownValue such as f[1] = 5, or a key of
     * an association held in a variable, asc["a"]): its arguments are
     * evaluated once, and it must have a value -- the call must evaluate to
     * something other than itself (audit AddTo#2, SubtractFrom#2, TimesBy#2,
     * DivideBy#2). */
    /* A List l-value {a, h[1], m[[2]]} += d is {..} = {..} + d, as in the
     * reference: every target is built once (its arguments and Part indices
     * evaluated), the list of their values is combined with d, and the result
     * is assigned back through Set's list-of-targets path.  No ::rvalue: an
     * element with no value takes part symbolically, as it would written out. */
    bool is_list = head_is(lhs, SYM_List);
    bool indexed = !sym && !is_list && lhs->type == EXPR_FUNCTION &&
                   lhs->data.function.head->type == EXPR_SYMBOL;
    Expr* frozen = NULL;
    Expr* old_val = NULL;
    if (is_list) {
        bool tfreed = false;
        Expr* t = eval_assignment_target(lhs, &tfreed);
        frozen = tfreed ? t : expr_copy(t);
        old_val = evaluate(frozen);
        if (eval_is_inflight_unwind(old_val)) { expr_free(frozen); return old_val; }
        lhs = frozen;
    } else if (indexed) {
        size_t n = lhs->data.function.arg_count;
        frozen = expr_new_function(expr_copy(lhs->data.function.head), NULL, n);
        for (size_t i = 0; i < n; i++) frozen->data.function.args[i] = NULL;
        for (size_t i = 0; i < n; i++) {
            Expr* ix = evaluate(lhs->data.function.args[i]);
            if (eval_is_inflight_unwind(ix)) {
                for (size_t j = i; j < n; j++) frozen->data.function.args[j] = expr_new_integer(0);
                expr_free(frozen);
                return ix;
            }
            frozen->data.function.args[i] = ix;
        }
        old_val = evaluate(frozen);
        if (eval_is_inflight_unwind(old_val)) { expr_free(frozen); return old_val; }
        if (expr_eq(old_val, frozen)) {
            char* ls = expr_to_string_outputform(frozen);
            mth_message(op_name, "rvalue",
                        "%s is not a variable with a value, so its value cannot be changed.",
                        ls ? ls : "argument");
            free(ls);
            expr_free(old_val);
            expr_free(frozen);
            return NULL;
        }
        lhs = frozen;
    } else if (!sym || symtab_get_own_values(sym) == NULL) {
        /* Name the offending expression itself: TimesBy[3, 2] said
         * "argument is not a variable" (audit TimesBy#3, DivideBy#3). */
        char* ls = sym ? NULL : expr_to_string_outputform(lhs);
        mth_message(op_name, "rvalue",
                "%s is not a variable with a value, so its value cannot be changed.",
                sym ? sym : (ls ? ls : ""));
        free(ls);
        return NULL;
    }

    if (!indexed && !is_list) {
        /* Evaluate a Part target's indices once: the read and the write below
         * must address the same element. */
        Expr* unwind = NULL;
        frozen = lvalue_freeze_parts(lhs, &unwind);
        if (!frozen) return unwind;
        lhs = frozen;
        old_val = evaluate(lhs);
        /* the read ended in an abort / Throw: no update (see expr_part_assign) */
        if (eval_is_inflight_unwind(old_val)) { expr_free(frozen); return old_val; }
    }

    /* Build Plus[old, +-dx] or Times[old, dx^+-1] and evaluate, so list
     * threading and symbolic simplification happen exactly as they would for
     * the same expression written out. */
    Expr* delta_term;
    if (mode == IC_SUB || mode == IC_DIV) {
        Expr** neg_args = malloc(sizeof(Expr*) * 2);
        neg_args[0] = expr_copy(dx);
        neg_args[1] = expr_new_integer(-1);
        /* -dx for SubtractFrom, 1/dx for DivideBy */
        delta_term = (mode == IC_SUB)
            ? expr_new_function(expr_new_symbol(SYM_Times),
                                (Expr*[]){ expr_new_integer(-1), expr_copy(dx) }, 2)
            : expr_new_function(expr_new_symbol(SYM_Power), neg_args, 2);
        if (mode == IC_SUB) { expr_free(neg_args[0]); expr_free(neg_args[1]); }
        free(neg_args);
    } else {
        delta_term = expr_copy(dx);
    }
    bool mult = (mode == IC_MUL || mode == IC_DIV);
    Expr** plus_args = malloc(sizeof(Expr*) * 2);
    plus_args[0] = expr_copy(old_val);
    plus_args[1] = delta_term;
    Expr* plus_expr = expr_new_function(
        expr_new_symbol(mult ? SYM_Times : SYM_Plus), plus_args, 2);
    free(plus_args);
    Expr* new_val = evaluate(plus_expr);
    expr_free(plus_expr);

    /* Write the new value back via Set. Set has HoldFirst so the lhs shape
     * (e.g. Part[list, 2]) is preserved for apply_assignment to handle. */
    Expr** set_args = malloc(sizeof(Expr*) * 2);
    set_args[0] = expr_copy(lhs);
    set_args[1] = expr_copy(new_val);
    Expr* set_call = expr_new_function(expr_new_symbol(SYM_Set), set_args, 2);
    free(set_args);
    Expr* set_result = evaluate(set_call);
    expr_free(set_call);
    if (set_result) expr_free(set_result);
    expr_free(frozen);

    if (pre) {
        expr_free(old_val);
        return new_val;
    } else {
        expr_free(new_val);
        return old_val;
    }
}

Expr* builtin_increment(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* one = expr_new_integer(1);
    Expr* out = increment_core(res->data.function.args[0], one, IC_ADD, false, "Increment");
    expr_free(one);
    return out;
}

Expr* builtin_decrement(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* one = expr_new_integer(1);
    Expr* out = increment_core(res->data.function.args[0], one, IC_SUB, false, "Decrement");
    expr_free(one);
    return out;
}

Expr* builtin_preincrement(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* one = expr_new_integer(1);
    Expr* out = increment_core(res->data.function.args[0], one, IC_ADD, true, "PreIncrement");
    expr_free(one);
    return out;
}

Expr* builtin_predecrement(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* one = expr_new_integer(1);
    Expr* out = increment_core(res->data.function.args[0], one, IC_SUB, true, "PreDecrement");
    expr_free(one);
    return out;
}

Expr* builtin_addto(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return increment_core(res->data.function.args[0], res->data.function.args[1], IC_ADD, true, "AddTo");
}

Expr* builtin_subtractfrom(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return increment_core(res->data.function.args[0], res->data.function.args[1], IC_SUB, true, "SubtractFrom");
}

Expr* builtin_timesby(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return increment_core(res->data.function.args[0], res->data.function.args[1], IC_MUL, true, "TimesBy");
}

Expr* builtin_divideby(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return increment_core(res->data.function.args[0], res->data.function.args[1], IC_DIV, true, "DivideBy");
}

Expr* builtin_quotientremainder(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) {
        return NULL;
    }

    /* A zero divisor is the call's own error, QuotientRemainder::divz -- not
     * the Mod::indet of the Mod it delegates to. */
    {
        Expr* dv = res->data.function.args[1];
        if ((dv->type == EXPR_INTEGER && dv->data.integer == 0) ||
            (dv->type == EXPR_REAL && dv->data.real == 0.0)) {
            char* cs = expr_to_string(res);
            char* ds = expr_to_string(dv);
            mth_message("QuotientRemainder", "divz", "The argument %s in %s should be nonzero.",
                        ds ? ds : "0", cs ? cs : "?");
            free(cs);
            free(ds);
            return NULL;
        }
    }

    Expr* quot_expr = expr_new_function(expr_new_symbol(SYM_Quotient), res->data.function.args, 2);
    Expr* mod_expr = expr_new_function(expr_new_symbol(SYM_Mod), res->data.function.args, 2);

    Expr* quotient = builtin_quotient(quot_expr);
    Expr* remainder = builtin_mod(mod_expr);

    quot_expr->data.function.arg_count = 0;
    mod_expr->data.function.arg_count = 0;
    expr_free(quot_expr);
    expr_free(mod_expr);

    if (!quotient || !remainder) {
        if (quotient) expr_free(quotient);
        if (remainder) expr_free(remainder);
        return NULL;
    }

    Expr** results = malloc(sizeof(Expr*) * 2);
    results[0] = quotient;
    results[1] = remainder;

    Expr* final_res = expr_new_function(expr_new_symbol(SYM_List), results, 2);
    free(results);
    return final_res;
}

/* ToString[expr] and ToString[expr, form].
 *
 * Returns a String containing the printed representation of expr.  The
 * optional second argument selects a form: InputForm (the default),
 * FullForm, or TeXForm.  StandardForm and OutputForm are accepted as
 * aliases for InputForm because Mathilda does not distinguish them when
 * rendering to a flat string.
 *
 * Returns NULL (leaving the call unevaluated) when the form is not one
 * we recognise, so the user sees ToString[..., UnknownForm] in the
 * output rather than a misleading silent fallback.
 */
Expr* builtin_tostring(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;

    Expr* expr = res->data.function.args[0];
    const char* form_name = SYM_OutputForm;     /* the default form */
    int page_width = 0;                         /* unbounded */

    /* ToString[expr, form, opts...] / ToString[expr, opts...]: the options
     * FormatType -> form and PageWidth -> n (Infinity: unbounded). */
    for (size_t i = 1; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (a->type == EXPR_SYMBOL && i == 1) { form_name = a->data.symbol.name; continue; }
        if (a->type == EXPR_FUNCTION && a->data.function.arg_count == 2 &&
            a->data.function.head->type == EXPR_SYMBOL &&
            (a->data.function.head->data.symbol.name == SYM_Rule ||
             a->data.function.head->data.symbol.name == SYM_RuleDelayed) &&
            a->data.function.args[0]->type == EXPR_SYMBOL) {
            const char* key = a->data.function.args[0]->data.symbol.name;
            Expr* v = a->data.function.args[1];
            if (key == SYM_FormatType && v->type == EXPR_SYMBOL) { form_name = v->data.symbol.name; continue; }
            if (key == SYM_PageWidth) {
                if (v->type == EXPR_INTEGER && v->data.integer > 0) page_width = (int)(v->data.integer > 100000 ? 100000 : v->data.integer);
                else page_width = 0;
                continue;
            }
            continue;   /* other options (CharacterEncoding, ...) do not change the text */
        }
        return NULL;
    }

    char* str = NULL;
    if (form_name == SYM_FortranForm || form_name == SYM_CForm) {
        str = fortran_form_string(expr, form_name == SYM_CForm ? FORM_LANG_C : FORM_LANG_FORTRAN,
                                  page_width);
    } else if (form_name == SYM_LeanForm) {
        str = lean_form_string(expr);
    } else if (form_name == SYM_FullForm) {
        str = expr_to_string_fullform_display(expr);
    } else if (form_name == SYM_TeXForm) {
        Expr* inner[1];
        inner[0] = expr_copy(expr);
        Expr* wrapper = expr_new_function(expr_new_symbol(SYM_TeXForm), inner, 1);
        str = expr_to_string(wrapper);
        expr_free(wrapper);
    } else if (form_name == SYM_OutputForm) {
        /* A string is its own OutputForm: no render, no quotes. */
        if (expr->type == EXPR_STRING) return expr_copy(expr);
        str = expr_to_string_outputform(expr);
    } else if (form_name == SYM_InputForm) {
        /* Print under the InputForm wrapper so the text re-parses: literal
         * heads (SeriesData), quoted strings, round-trip machine reals.
         * Format[..., InputForm] display rules apply. */
        str = expr_to_string_inputform_display(expr);
    } else if (form_name == SYM_StandardForm) {
        str = expr_to_string(expr);
    } else {
        return NULL;
    }

    if (!str) return NULL;
    Expr* out = expr_new_string(str);
    free(str);
    return out;
}

/* ToExpression[input], ToExpression[input, form], ToExpression[input, form, h].
 *
 * Parses input (a string) and returns the resulting expression for the
 * evaluator to further reduce.  The optional `form` argument may be
 * InputForm, FullForm, or StandardForm.  The string is a sequence of
 * statements (parse_statement_sequence): in InputForm/FullForm a line break
 * ends a complete statement and a blank line is a Null statement; in
 * StandardForm line breaks are whitespace.  When the three-argument form is
 * used, the head h is wrapped around ALL the statements before they are handed
 * back (Hold[a = 2, b = 3]); common use cases include Hold (to delay
 * evaluation) and HoldComplete.
 *
 * On a parse failure we emit ToExpression::sntx and return $Failed.
 * A non-string input (or unrecognised form) leaves the call unevaluated
 * by returning NULL so the user sees the call shape they wrote.
 */
/*
 * SyntaxQ["string"] -- True when the string reads as a sequence of complete,
 * syntactically valid statements (the way ToExpression reads it), else False.
 * Nothing is evaluated.  The empty string is False; whitespace or a comment
 * alone is True.
 */
Expr* builtin_syntaxq(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 1) return builtin_arg_error("SyntaxQ", argc, 1, 1);
    Expr* a0 = res->data.function.args[0];
    if (a0->type != EXPR_STRING) {
        char* txt = expr_to_string_outputform(res);
        mth_message("SyntaxQ", "string", "String expected at position 1 in %s.", txt ? txt : "");
        free(txt);
        return NULL;
    }
    if (a0->data.string[0] == '\0') return expr_new_symbol(SYM_False);
    /* The lexer lets a comment run to the end of the input, so an unclosed
     * (* ... (nested ones counted) would parse as nothing at all -- not as
     * valid syntax (audit SyntaxQ#1).  Strings are skipped: "(*" inside one
     * is text. */
    {
        const char* p = a0->data.string;
        while (*p) {
            if (*p == '"') {
                p++;
                while (*p && *p != '"') p += (*p == '\\' && p[1]) ? 2 : 1;
                if (*p) p++;
            } else if (p[0] == '(' && p[1] == '*') {
                int depth = 1;
                p += 2;
                while (*p && depth > 0) {
                    if (p[0] == '(' && p[1] == '*') { depth++; p += 2; }
                    else if (p[0] == '*' && p[1] == ')') { depth--; p += 2; }
                    else p++;
                }
                if (depth > 0) return expr_new_symbol(SYM_False);
            } else {
                p++;
            }
        }
    }
    int prev_quiet = parse_set_quiet(1);     /* a question, not an error */
    int reading = notation_set_reading(1);   /* read as ToExpression reads */
    Expr* stmts = parse_statement_sequence(a0->data.string, 1, NULL);
    notation_set_reading(reading);
    parse_set_quiet(prev_quiet);
    if (!stmts) return expr_new_symbol(SYM_False);
    expr_free(stmts);
    return expr_new_symbol(SYM_True);
}

/* ToExpression's evaluate-as-you-go callback: each statement is evaluated as
 * soon as it is read; the last value is kept, and an in-flight Throw / Abort
 * stops the read (it becomes the result). */
typedef struct { Expr* last; } ToExprEval;

static int toexpr_eval_one(Expr* stmt, void* ctx) {
    ToExprEval* t = (ToExprEval*)ctx;
    parse_materialize_user_symbols(stmt);
    Expr* v = evaluate(stmt);
    expr_free(stmt);
    expr_free(t->last);
    t->last = v ? v : expr_new_symbol(SYM_Null);
    return !eval_is_inflight_unwind(t->last);
}

Expr* builtin_toexpression(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 3) return NULL;

    Expr* input = res->data.function.args[0];
    /* Boxes: read with the box reader. Leave ordinary strings with the
     * statement parser below; a standalone named character can have special
     * box semantics. Without a form, a box is read as StandardForm. */
    const char* box_form = NULL;
    if (argc >= 2 && res->data.function.args[1]->type == EXPR_SYMBOL) {
        const char* form = res->data.function.args[1]->data.symbol.name;
        if ((form == SYM_StandardForm || form == SYM_TraditionalForm) &&
            (input->type == EXPR_FUNCTION || lb_box_symbol(input)))
            box_form = form;
    } else if (argc == 1 && lb_is_box(input)) box_form = SYM_StandardForm;
    if (box_form) {
        int reading = notation_set_reading(1);
        Expr* e = lb_read_boxes(input, box_form, true);
        notation_set_reading(reading);
        if (e) return argc == 3
            ? expr_new_function(expr_copy(res->data.function.args[2]), &e, 1) : e;
        if (lb_is_box(input)) {
            char* shown = expr_to_string_outputform(input);
            mth_message("ToExpression", "esntx", "Could not parse %s as input.", shown ? shown : "");
            free(shown);
            return expr_new_symbol(SYM_DollarFailed);
        }
    }
    if (input->type != EXPR_STRING) {
        /* A non-string, as the reference treats it: alone, an atom is its own
         * value (ToExpression[4] is 4, ToExpression[x] is x) and anything else
         * is ToExpression::notstrbox and $Failed; with a format type it is
         * ToExpression::notstr and stays unevaluated. (A List has already been
         * threaded over by Listable.) */
        if (argc >= 2) {
            Expr* form_arg = res->data.function.args[1];
            char* ft = expr_to_string_outputform(form_arg);
            mth_message("ToExpression", "notstr",
                        "The format type %s is valid only for string input.", ft ? ft : "");
            free(ft);
            return NULL;
        }
        if (input->type != EXPR_FUNCTION) return expr_copy(input);
        if (expr_is_numeric_like(input)) return expr_copy(input);     /* 1/2, 1 + I */
        char* shown = expr_to_string_outputform(input);
        mth_message("ToExpression", "notstrbox",
                    "%s is not a string or a box. ToExpression can only interpret strings "
                    "or boxes as Wolfram Language input.", shown ? shown : "");
        free(shown);
        return expr_new_symbol(SYM_DollarFailed);
    }

    if (argc >= 2) {
        Expr* form_arg = res->data.function.args[1];
        if (form_arg->type != EXPR_SYMBOL) return NULL;
        const char* form_name = form_arg->data.symbol.name;
        if (form_name != SYM_InputForm
            && form_name != SYM_FullForm
            && form_name != SYM_StandardForm
            && form_name != SYM_TraditionalForm) {
            return NULL;
        }
    }

    /* InputForm/FullForm read line-oriented statements; StandardForm and
     * TraditionalForm treat line breaks as whitespace (issue #108). */
    const char* text_form = argc < 2 ? NULL : res->data.function.args[1]->data.symbol.name;
    int line_statements = text_form != SYM_StandardForm && text_form != SYM_TraditionalForm;
    const char* err_pos = NULL;

    /* Without a wrapper head, statements are parsed and EVALUATED one at a
     * time, so Begin["ctx`"] / BeginPackage on one line governs the symbols of
     * the lines after it; a syntax error further on still gives $Failed, after
     * the statements before it have run.  An abort or throw stops the read. */
    if (argc < 3) {
        ToExprEval st = { expr_new_symbol(SYM_Null) };
        int prev_q = parse_set_quiet(1);
        /* ToExpression is a user-facing reader: it honours Notation while
         * reading (parse_statement_each switches it off around each
         * statement's evaluation). */
        int reading = notation_set_reading(1);
        int rc = parse_statement_each(input->data.string, line_statements, &err_pos,
                                      toexpr_eval_one, &st);
        notation_set_reading(reading);
        parse_set_quiet(prev_q);
        if (rc == 0) {
            expr_free(st.last);
            mth_message("ToExpression", "sntx",
                        "Invalid syntax in or before \"%s\".",
                        err_pos && *err_pos ? err_pos : input->data.string);
            return expr_new_symbol(SYM_DollarFailed);
        }
        return st.last;
    }

    int prev_quiet = parse_set_quiet(1);     /* ToExpression::sntx reports it */
    int reading = notation_set_reading(1);
    Expr* stmts = parse_statement_sequence(input->data.string, line_statements,
                                           &err_pos);
    notation_set_reading(reading);
    parse_set_quiet(prev_quiet);
    if (stmts) parse_materialize_user_symbols(stmts);
    if (!stmts) {
        mth_message("ToExpression", "sntx",
                    "Invalid syntax in or before \"%s\".",
                    err_pos && *err_pos ? err_pos : input->data.string);
        return expr_new_symbol(SYM_DollarFailed);
    }

    /* ToExpression[s, form, h] wraps h around ALL the statements:
     * Hold[a = 2, b = 3]. Without h, each statement is evaluated in turn and
     * the last result returned -- exactly CompoundExpression's semantics. */
    Expr* head = argc == 3 ? expr_copy(res->data.function.args[2])
               : stmts->data.function.arg_count == 1 ? NULL
               : expr_new_symbol(SYM_CompoundExpression);
    if (!head) {
        Expr* only = stmts->data.function.args[0];
        stmts->data.function.args[0] = NULL;
        expr_free(stmts);
        return only;
    }
    size_t n = stmts->data.function.arg_count;
    Expr* out = expr_new_function(head, stmts->data.function.args, n);
    for (size_t i = 0; i < n; i++) stmts->data.function.args[i] = NULL;
    expr_free(stmts);
    return out;
}

/* A single Mathematica symbol-name segment (the part between two backticks,
 * or the only part of an unqualified name) must start with a letter or '$'
 * and continue with letters, digits, or '$'. Empty segments are invalid. */
static bool symbol_segment_is_valid(const char* start, size_t len) {
    if (len == 0) return false;
    /* A non-ASCII (UTF-8) byte is a letter, as the parser reads it:
     * Symbol["αβ"] is the symbol αβ (audit Symbol#2). */
    unsigned char c0 = (unsigned char)start[0];
    if (!(isalpha(c0) || c0 == '$' || c0 >= 0x80)) return false;
    for (size_t i = 1; i < len; i++) {
        unsigned char c = (unsigned char)start[i];
        if (!(isalnum(c) || c == '$' || c >= 0x80)) return false;
    }
    return true;
}

/* Validate a string for use as a Symbol[] name argument. Accepts:
 *   - a bare segment  e.g. "x", "Foo$1"
 *   - an absolutely-qualified name  e.g. "a`x", "MyPkg`Private`x"
 *   - a relatively-qualified name with a leading backtick  e.g. "`x"
 * Rejects empty input and any name with an empty or syntactically invalid
 * segment (must start with letter or '$', then letters / digits / '$'). */
bool symbol_name_is_valid(const char* name) {
    if (!name || !*name) return false;
    /* A name ending in a backtick is a context name, not a symbol name: "`"
     * made a symbol with an empty name and "a`" one named a` (audit Symbol#1). */
    if (name[strlen(name) - 1] == '`') return false;
    const char* p = name;
    if (*p == '`') p++;            /* leading backtick: relative-context form */
    while (*p) {
        const char* seg = p;
        while (*p && *p != '`') p++;
        if (!symbol_segment_is_valid(seg, (size_t)(p - seg))) return false;
        if (*p == '`') p++;
    }
    return true;
}

Expr* builtin_symbol(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];
    if (arg->type != EXPR_STRING) return NULL;

    const char* name = arg->data.string;
    if (!symbol_name_is_valid(name)) {
        mth_message("Symbol", "symname", "The string \"%s\" cannot be used for a symbol name. A symbol name must start with a letter followed by letters and numbers.", name);
        return NULL;
    }

    char* resolved = context_resolve_name(name);
    Expr* out = expr_new_symbol(resolved ? resolved : name);
    free(resolved);
    return out;
}

/* --------------------------- TimeConstrained ----------------------------
 *
 * TimeConstrained[expr, t]            evaluates expr, aborting after t s
 * TimeConstrained[expr, t, failexpr]  ... and returns failexpr on abort
 * TimeConstrained[expr, Infinity]     imposes no time constraint
 *
 * Without failexpr, an aborted call returns the symbol `$Aborted`.
 *
 * Mechanism (two cooperating layers):
 *
 * The budget is ELAPSED (wall-clock) time, as in Mathematica: the deadline
 * is the monotonic instant tc_deadline_sec = mth_mono_seconds() + budget,
 * and both layers below enforce that one instant.
 *
 *   1. SIGPROF + ITIMER_PROF (POSIX only, #ifndef _WIN32): install a
 *      SIGPROF handler and an ITIMER_PROF timer for the time remaining to
 *      the deadline; run evaluate() inside TC_SETJMP.  The timer is only
 *      the WAKE-UP for the async preemption -- the handler compares the
 *      monotonic clock with the deadline and, if it has not yet passed,
 *      re-arms for the remainder and returns.  At the deadline it only
 *      records the timeout and grants TC_ASYNC_GRACE_US for layer 2 to
 *      take the jump at a safe point; it unwinds asynchronously itself
 *      only when that grace runs out (a long C loop), and then only once
 *      no frame of the interrupted stack is inside the C library
 *      (tc_unwind_safe.c).  ITIMER_PROF counts the CPU
 *      time of the whole process, summed over threads: a single busy
 *      thread accrues CPU no faster than wall time, so the timer fires at
 *      (or just after) the deadline, while N busy threads (the parallel
 *      QS / ECM in src/numbertheory/factorinteger/) make it fire ~N times
 *      early -- which the deadline check absorbs.  (Until v0.463 the CPU
 *      timer WAS the budget, so a threaded FactorInteger aborted 10-16x
 *      early in elapsed time.)  SIGPROF is used rather than SIGALRM /
 *      ITIMER_REAL so other SIGALRM users -- notably the test-harness
 *      alarm(60) -- keep working, and so an idle process is never woken.
 *
 *   2. Cooperative check of the same deadline: the evaluator calls
 *      tc_check_deadline() once per rewrite step in its fixed-point loop,
 *      heavy C kernels poll tc_deadline_passed() at their loop heads, and
 *      Pause sleeps no further than the deadline.  If the deadline has
 *      passed, the check TC_LONGJMP's exactly as the signal handler would.
 *      This is what catches a budget spent idle (no CPU, so no SIGPROF).
 *
 * Why both: on real Linux and macOS, ITIMER_PROF is precise and the
 * cooperative check is a cheap backstop.  On hosts that mishandle
 * ITIMER_PROF -- notably WSL 1, whose syscall-translation layer
 * under-counts CPU time and delivers SIGPROF ~15x late -- the
 * cooperative wall-clock deadline catches the timeout at the next
 * rewrite step.
 *
 * NATIVE WINDOWS (MinGW UCRT64): layer 1 does not exist (no
 * setitimer/sigaction/SIGPROF), so TimeConstrained runs COOPERATIVE-ONLY
 * -- exactly the WSL-1 path, always.  It enforces the budget through the
 * evaluator loop and the tc_deadline_passed() polls; the one case it
 * cannot interrupt is a single long-running C builtin that never returns
 * to the loop or polls the deadline (e.g. FactorInteger on a huge
 * composite), which runs to completion before the deadline is noticed.
 * This matches Mathilda's other documented Windows degradations (no
 * readline, no threads, no output capture); see docs/building.md.  On
 * POSIX that same builtin is the only case that escapes both layers and
 * must wait for the late SIGPROF on broken hosts.
 *
 * Old handler / timer state is saved and restored so calls compose
 * under nesting and don't clobber other timer users in the address
 * space.
 *
 * Nesting CLAMPS, it does not refund.  An inner budget can only ever
 * shorten the enclosing one: `TimeConstrained[expr, inner]` inside a
 * `TimeConstrained[..., outer]` runs for at most the outer's REMAINING
 * time, and the time it consumes is charged to the outer.  Both layers
 * had to be fixed for this to hold, and each was independently
 * sufficient to break it:
 *
 *   - the ITIMER_PROF layer armed the inner budget outright and, on
 *     exit, reinstalled the outer timer at the value it had when the
 *     inner call STARTED -- a full refund of everything the inner call
 *     spent.  Both layers now share the one absolute deadline, so the
 *     timer is armed for (inner deadline - now) and, on exit, re-armed
 *     for (outer deadline - now).
 *   - the cooperative wall-clock layer set an inner absolute deadline
 *     that could be LATER than the outer's, so the outer deadline went
 *     unenforced for the duration.  The inner deadline is now min'd with
 *     the outer's.  (mth_mono_seconds never fails, so the former
 *     "clock unavailable, drop the outer deadline" hazard is gone.)
 *
 * Why it matters beyond tidiness: every subsystem that bounds its own
 * sub-steps this way -- Integrate (three call sites), DSolve's per-method
 * kit, Simplify, NIntegrate -- used to lift the caller's deadline by
 * simply entering such a scope, so a user's `TimeConstrained[expr, 3]`
 * could and did run for minutes.  Measured directly:
 * `TimeConstrained[TimeConstrained[<loop>, 30], 3]` ran the loop to
 * completion in 24.5 s, and `TimeConstrained[Integrate[<Wronskian
 * quotient>, x], 3]` took 46 s to abort.  A budget that is not an upper
 * bound is not a budget.
 *
 * Memory: the longjmp unwind cannot run destructors, so any Expr nodes
 * the in-flight evaluator allocated leak.  This is the documented
 * Mathematica behaviour ("may give different results on different
 * occasions"); the leak is bounded by the size of the abandoned
 * computation and the next session-level GC is `Quit[]`.
 * ------------------------------------------------------------------- */

/* Portable non-local jump for the timeout unwind.  POSIX uses the signal-mask-
 * saving sigsetjmp/siglongjmp (the async SIGPROF handler jumps through it);
 * native Windows (MinGW) has no sigsetjmp -- and no async signal either -- so
 * plain setjmp/longjmp is both sufficient and all that exists there.  The
 * cooperative deadline (tc_check_deadline) unwinds through this on BOTH. */
#ifdef _WIN32
typedef jmp_buf    tc_jmp_t;
#define TC_SETJMP(env)   setjmp(env)
#define TC_LONGJMP(env)  longjmp((env), 1)
#define TC_SETJMP_NOMASK(env) setjmp(env)
#else
typedef sigjmp_buf tc_jmp_t;
#define TC_SETJMP(env)   sigsetjmp((env), 1)
#define TC_LONGJMP(env)  siglongjmp((env), 1)
/* No signal-mask save: a recovery point for SYNCHRONOUS faults only (a FLINT
 * exception).  Saving the mask costs a sigprocmask system call -- ~1.3 us on
 * every top-level evaluation.  A timeout that lands in such a frame is forwarded
 * at once to its TimeConstrained's own (mask-saving) frame, which restores it. */
#define TC_SETJMP_NOMASK(env) sigsetjmp((env), 0)
#endif
static tc_jmp_t    tc_jmp_env;
/* tc_timed_out: the deadline of an active TimeConstrained has passed (set by
 * the SIGPROF handler or the evaluator's check).  It does NOT unwind anything:
 * the evaluator's poll turns the timeout into the ordinary Abort[] sentinel
 * (memacct.h's TIME frame), which every frame leaves through its own cleanup.
 * tc_force_unwind: the backstop -- the computation reached no evaluator step
 * for TC_ASYNC_GRACE_US of CPU after the deadline (a pure C loop), so it is
 * unwound by siglongjmp, at a safe point or asynchronously.  Only that path can
 * leak the C frames it skips.
 * tc_grace_granted: the handler has started that grace period.  It is NOT
 * tc_timed_out: the evaluator's poll usually records the timeout first (it
 * reads the CPU clock itself, and the handler is armed for the same deadline),
 * and a handler that took tc_timed_out for "my grace has run out" force-unwound
 * on its very first firing, ~1 ms after the deadline -- while the Abort[] was
 * still on its way out through Module frames that would have reclaimed their
 * locals.  Every timeout of a heavy method was a jump that way: the skipped
 * frames' expressions and their Module temporaries were never freed
 * (FunctionExpand of a 2F1, whose representation search runs the parallel
 * integrator under a 0.3 s budget, kept 20-240 name$NNN per call). */
static volatile sig_atomic_t tc_timed_out = 0;
static volatile sig_atomic_t tc_force_unwind = 0;
static volatile sig_atomic_t tc_grace_granted = 0;
/* AbortProtect depth at entry of the outermost unspent TIME frame, read by the
 * handler: code protected inside a TimeConstrained body is never force-unwound
 * (the reference lets it run to completion). */
static volatile int tc_force_base = 0;

/* Async-signal-safety guard for the timeout siglongjmp.
 *
 * TimeConstrained aborts an over-budget computation with a siglongjmp taken
 * from the asynchronous SIGPROF handler.  SIGPROF can land on ANY instruction,
 * including deep inside malloc/realloc/free while libmalloc holds an internal
 * zone lock.  Unwinding past that point with siglongjmp never releases the
 * lock, so the next allocation deadlocks -- on macOS libmalloc actively detects
 * the still-owned lock and traps with _os_unfair_lock_recursive_abort (SIGILL).
 * This was reproducible (~1 in 8 runs) on integrands whose algebraic-extension
 * Together/Cancel churns giant GMP integers: the SIGPROF budget expires while a
 * multi-megabyte __gmpz_mul is inside large_malloc.
 *
 * The large allocations that leak the lock originate exclusively from GMP (and
 * MPFR, which shares GMP's allocators), so route GMP through a guarded
 * allocator: while a real malloc/realloc/free is in flight tc_gmp_alloc_busy is
 * set, and the handler DEFERS the jump instead of taking it mid-lock.  The
 * allocator then takes the deferred jump from tc_alloc_safepoint(), once the
 * real call has returned and released libmalloc's lock -- a safe point.  Code
 * outside a GMP allocation keeps the immediate async jump. */
static volatile sig_atomic_t tc_gmp_alloc_busy = 0;

/* Broader async-jump defer for a heavy, malloc-bound method (ParallelMixedTower)
 * that runs inside a TimeConstrained body.  Unlike tc_gmp_alloc_busy -- set only
 * around a single GMP malloc -- this stays raised for the WHOLE method call, so
 * the SIGPROF handler never siglongjmps mid-execution (it could land inside a
 * regular, unguarded malloc: an Expr node, a FLINT structure).  The deadline is
 * still enforced, but only at safe points: tc_check_deadline (every rewrite
 * step) and tc_alloc_safepoint (after each GMP alloc).  A pure-C loop with no
 * GMP alloc inside the method may overrun its budget, but it cannot crash.  The
 * count is saved / restored across the timeout unwind by tc_run_guarded. */
static volatile sig_atomic_t tc_async_deferred = 0;

/* Cooperative-backstop state.  tc_deadline_active is read on every
 * rewrite step by tc_check_deadline; when zero, the check returns
 * immediately without even reading the clock.  Both fields are updated
 * tc_deadline_sec is a monotonic reading (mth_mono_seconds) past which
 * the budget is spent.  Both fields are updated only on the main thread
 * between TC_SETJMP installs, so no sig_atomic_t / memory-barrier dance
 * is required. */
static volatile double tc_deadline_sec = 0.0;  /* read by the SIGPROF handler */
/* The CPU-time twin: the earliest deadline of the open Internal`CPUTimeConstrained
 * frames, an mth_cpu_seconds instant, or HUGE_VAL when none is open (then the
 * CPU clock is never read).  An internal budget's deadline lives on the clock
 * of the work it bounds, so a busy machine does not move it -- see mtime.h.
 * Both deadlines are enforced at once; whichever passes first trips its frame.
 * tc_deadline_sec is HUGE_VAL when only CPU frames are open. */
static volatile double tc_cpu_deadline_sec = HUGE_VAL;

/* The process-CPU reading, or -HUGE_VAL (never past a deadline) when no CPU
 * frame is open: the elapsed-time-only case pays no extra system call. */
static double tc_cpu_now(void) {
    return tc_cpu_deadline_sec < HUGE_VAL ? mth_cpu_seconds() : -HUGE_VAL;
}

/* Seconds of budget left before the first of the two deadlines (may be <= 0).
 * Async-signal-safe: both clocks are clock_gettime reads. */
static double tc_left(void) {
    double left = tc_deadline_sec - mth_mono_seconds();
    if (tc_cpu_deadline_sec < HUGE_VAL) {
        double cl = tc_cpu_deadline_sec - mth_cpu_seconds();
        if (cl < left) left = cl;
    }
    return left;
}

/* Load both effective deadlines from the open TIME frames; false when none. */
static bool tc_load_deadlines(void) {
    double d = HUGE_VAL, c = HUGE_VAL;
    bool any = cf_time_deadline(&d, &c);
    tc_deadline_sec = d;
    tc_cpu_deadline_sec = c;
    return any;
}
/* A deadline less than this far away counts as reached (both layers). */
#define TC_DEADLINE_SLACK_ALL 1e-4
static int    tc_deadline_active = 0;

/* Nonzero exactly while a TimeConstrained body is inside evaluate() under
 * its own sigsetjmp (set and cleared by tc_run_guarded).  The SIGPROF
 * handler only jumps while it is set: a timer expiring in the few
 * instructions between the body returning and the teardown disarming the
 * timer would otherwise siglongjmp into tc_run_guarded's dead frame. */
static volatile sig_atomic_t tc_body_live = 0;

/* tc_check_deadline's poll count, and the count the SIGPROF handler last saw (see tc_sigprof_handler). */
static volatile sig_atomic_t tc_poll_seq = 0;

#ifdef MATHILDA_THREADS
/* The deferred jump targets the main thread's tc_jmp_env, so it may only be
 * taken there.  Worker threads (the parallel quadratic sieve and ECM in
 * src/numbertheory/factorinteger/) allocate through these same guarded GMP
 * hooks while a TimeConstrained timeout may already be pending; they must not
 * jump.  Their regions are bracketed by tc_async_defer_push/pop with the main
 * thread parked in pthread_join, so the timeout is taken on the main thread's
 * next safe point after the workers have finished. */
static pthread_t tc_main_thread;
static int       tc_main_thread_set = 0;
int tc_on_main_thread(void) {
    return !tc_main_thread_set || pthread_equal(pthread_self(), tc_main_thread);
}
#else
int tc_on_main_thread(void) { return 1; }
#endif

#ifndef _WIN32
/* Arm ITIMER_PROF one-shot for `us` microseconds of process CPU time (never
 * (0,0), which would disarm).  setitimer is a plain system call, safe to make
 * from the handler on Linux and macOS. */
static void tc_arm_prof_us(long long us) {
    struct itimerval it;
    if (us < 1) us = 1;
    memset(&it, 0, sizeof(it));
    it.it_value.tv_sec  = (time_t)(us / 1000000LL);
    it.it_value.tv_usec = (suseconds_t)(us % 1000000LL);
    setitimer(ITIMER_PROF, &it, NULL);
}

/* Re-arm granularity once the timer has woken us early: never below 1 ms of
 * CPU, so N busy threads cost at most ~(budget / 1 ms) wake-ups, and a
 * deadline less than 0.1 ms away counts as reached. */
#define TC_REARM_MIN_US   1000LL
#define TC_DEADLINE_SLACK 1e-4
/* CPU time a timed-out computation gets to reach a safe point before the
 * handler unwinds it asynchronously (see tc_sigprof_handler). */
#define TC_ASYNC_GRACE_US 50000LL

static volatile sig_atomic_t tc_poll_seen = -1;
static void tc_sigprof_handler(int sig, siginfo_t* info, void* uctx) {
    (void)sig; (void)info;
    if (!tc_body_live) return;          /* body finished; teardown disarms */
    /* SIGPROF is process-directed: Linux hands it to ANY thread that does not
     * block it -- an OpenBLAS or FLINT pool thread created at library load
     * with every signal open, spinning on a core.  Recording the timeout or
     * jumping from there is wrong (tc_jmp_env is the main thread's stack), so
     * a foreign thread only asks again a millisecond of CPU later; the main
     * thread, whose body is what is running out of time, takes it then. */
    if (!tc_on_main_thread()) {
        tc_arm_prof_us(TC_REARM_MIN_US);
        return;
    }
    /* The CPU timer is only the wake-up; the budget is elapsed time.  Woken
     * before the deadline (threads accrue CPU faster than wall time), re-arm
     * for what is left and carry on.  clock_gettime is async-signal-safe. */
    double left = tc_left();
    if (left > TC_DEADLINE_SLACK) {
        long long us = (long long)(left * 1e6);
        tc_arm_prof_us(us < TC_REARM_MIN_US ? TC_REARM_MIN_US : us);
        return;
    }
    /* First expiry: record the timeout and do NOT unwind from here.  The
     * signal can land on any instruction, including inside a plain malloc /
     * realloc / free (an Expr node, a growing argument array) that holds
     * libmalloc's zone lock; a jump from there leaves the lock owned and the
     * next allocation traps (SIGILL, _os_unfair_lock_recursive_abort).  The
     * evaluator's per-step poll (tc_check_deadline) and the guarded GMP
     * allocators (tc_alloc_safepoint) take the jump at a safe point, which a
     * computation that is still rewriting reaches within microseconds.  Only
     * a computation that reaches no safe point for TC_ASYNC_GRACE_US of CPU
     * -- a pure C loop -- is unwound asynchronously, on the next firing.
     * Keyed on tc_grace_granted, not tc_timed_out: a timeout the evaluator's
     * poll recorded first still gets its grace (see tc_grace_granted). */
    if (!tc_grace_granted) {
        tc_timed_out = 1;
        tc_grace_granted = 1;
        tc_arm_prof_us(TC_ASYNC_GRACE_US);
        return;
    }
    /* Still running a grace period later.  Inside an AbortProtect opened in
     * the body the abort is deferred, not overdue: keep waiting. */
    if (abort_protect_depth() > tc_force_base) {
        tc_arm_prof_us(TC_ASYNC_GRACE_US);
        return;
    }
    tc_force_unwind = 1;
    /* If the signal landed inside a GMP allocation, do NOT unwind here: that
     * would abandon libmalloc's held zone lock.  Let tc_alloc_safepoint()
     * take the jump the instant the allocator returns. */
    if (tc_gmp_alloc_busy || tc_async_deferred) {
        /* A safe point takes it (tc_alloc_safepoint, tc_check_deadline); keep
         * waking in case the computation reaches neither. */
        tc_arm_prof_us(TC_REARM_MIN_US);
        return;
    }
    /* Any other allocation, a stdio call, a pthread mutex: when a frame of
     * the interrupted stack is inside the C library, a jump would abandon
     * its lock just the same.  Try again in a millisecond. */
    if (tc_interrupted_in_libc(uctx)) {
        tc_arm_prof_us(TC_REARM_MIN_US);
        return;
    }
    /* Still reaching the evaluator's poll: not a pure C loop, but C code that
     * keeps calling evaluate() and discards the Abort[] it gets back (the
     * zero-test sampler, numericalize).  tc_check_deadline takes the forced
     * jump at its next poll -- between evaluator steps, with no structure
     * half-updated -- so do not jump from here.  Jumping from an arbitrary
     * instruction of that code left the evaluator's shared state torn: a
     * 3000-timeout PossibleZeroQ loop segfaulted in ~6% of runs under load
     * (expr_alloc_node, expr_hash, eval_valueless_symbol), 0% with this
     * jump disabled.  Only a computation that makes NO poll for a whole
     * grace period is unwound asynchronously, which is what the backstop
     * exists for. */
    if (tc_poll_seq != tc_poll_seen) {
        tc_poll_seen = tc_poll_seq;
        tc_arm_prof_us(TC_ASYNC_GRACE_US);
        return;
    }
    siglongjmp(tc_jmp_env, 1);
}

/* Was `sa` someone else's SIGPROF handler (an external profiler), to be put
 * back when TimeConstrained returns?  The default and SIG_IGN are not: once
 * installed, our handler stays, a no-op outside a body (tc_body_live).  Putting
 * SIG_DFL back opened a window in which a timer re-armed by the handler on
 * another thread -- after the teardown's disarm, before it noticed the body had
 * ended -- expired under the default action and killed the process with SIGPROF
 * (Linux CI, groebner_methods_tests, v0.7029). */
static bool tc_sa_is_external(const struct sigaction* sa) {
    if (sa->sa_flags & SA_SIGINFO) return sa->sa_sigaction != tc_sigprof_handler;
    return sa->sa_handler != SIG_DFL && sa->sa_handler != SIG_IGN;
}
#endif /* !_WIN32 */

/* Take the deferred timeout jump from a safe point (no allocator lock held).
 * Called by the guarded GMP allocators right after the real malloc/realloc/free
 * returns.  tc_timed_out is 1 only inside an active, timed-out TimeConstrained
 * body -- it is reset on entry and saved/restored around nesting -- so outside
 * that window this is a single-branch no-op that never touches tc_jmp_env. */

static void tc_alloc_safepoint(void) {
    if (tc_force_unwind && tc_on_main_thread()) TC_LONGJMP(tc_jmp_env);
}

/* tc_alloc_safepoint_after_malloc_only: the deferred jump is taken after a
 * fresh allocation, never after a realloc or a free. A jump out of an
 * allocation hook returns to nobody, so the caller never stores what the hook
 * did: after malloc the new block is merely leaked, but after realloc the
 * object being resized still points at the block realloc just released, and
 * after free the object being released still points at freed memory. For a
 * temporary of the abandoned computation that is harmless; for an object that
 * outlives it -- MPFR's per-thread constant caches, which mpfr_set_prec
 * grows by realloc before recomputing in place -- it is a dangling pointer
 * that the next use or release of the object dereferences (the free in
 * tc_mpfr_state_reset trapped in libmalloc on exactly that). A computation
 * that only reallocates is still stopped: by the evaluator's poll, the next
 * malloc, or the asynchronous unwind after TC_ASYNC_GRACE_US.
 *
 * GMP memory functions: the system allocator wrapped in the busy guard so an
 * interrupting SIGPROF is deferred past libmalloc's critical section (see the
 * tc_gmp_alloc_busy comment above).  Match __gmp_default_allocate's contract:
 * GMP never passes a NULL pointer to realloc/free and requires allocate to
 * abort rather than return NULL on exhaustion. */
/* A fault that unwinds to the innermost recovery point (a TimeConstrained
 * body or the top-level tc_evaluate_fault_guarded region): a FLINT exception
 * (tc_flint_throw) or an exhausted big-number allocation (tc_alloc_exhausted).
 * Reported by tc_fault_report after the unwind. */
enum { TC_FAULT_FLINT = 0, TC_FAULT_NOMEM = 1 };
static volatile sig_atomic_t tc_fault_pending = 0;
static volatile sig_atomic_t tc_fault_kind = TC_FAULT_FLINT;
static volatile sig_atomic_t tc_fault_muted = 0;   /* Quiet in force AT THE THROW */
static char tc_fault_msg[512];

/* GMP, MPFR and FLINT require their allocator never to return NULL, and the
 * default one prints "GMP memory exhausted" and calls abort() -- killing the
 * kernel for one over-large request (N[Pi, 10^14], a power of a few GB more
 * than the machine has).  Instead, on the main thread inside a recovery
 * region, unwind there exactly as a FLINT exception does: General::nomem is
 * issued, the frame turns the fault into the reference's system exception
 * (tc_fault_sentinel), and the kernel lives.  The jump is
 * synchronous (the allocator itself called us; malloc has returned, so no
 * allocator lock is held).  A failed realloc leaves the old block owned by the
 * object being resized, so that object stays consistent; what the abandoned
 * computation held is leaked, which is bounded.  Elsewhere (a worker thread,
 * no live region) there is nowhere to go and the old abort stays. */
static void tc_alloc_exhausted(const char* lib) {
    if (tc_body_live && tc_on_main_thread()) {
        tc_fault_muted = mth_msg_suppressed() ? 1 : 0;
        tc_fault_kind = TC_FAULT_NOMEM;
        tc_fault_pending = 1;
        TC_LONGJMP(tc_jmp_env);
    }
    fprintf(stderr, "Mathilda: %s memory exhausted\n", lib);
    abort();
}

static void* tc_gmp_allocate(size_t size) {
    tc_gmp_alloc_busy = 1;
    void* p = malloc(size);
    tc_gmp_alloc_busy = 0;
    if (!p) tc_alloc_exhausted("GMP");
    if (g_mth_mem_active && tc_on_main_thread()) MTH_MEM_CHARGE_BLOCK(size);   /* MemoryConstrained */
    tc_alloc_safepoint();   /* deferred timeout jump, if any (leaks p -- bounded) */
    return p;
}

static void* tc_gmp_reallocate(void* ptr, size_t old_size, size_t new_size) {
    tc_gmp_alloc_busy = 1;
    void* p = realloc(ptr, new_size);
    tc_gmp_alloc_busy = 0;
    if (!p && new_size) tc_alloc_exhausted("GMP");
    if (g_mth_mem_active && tc_on_main_thread())
        MTH_MEM_CHARGE_BLOCK((int64_t)new_size - (int64_t)old_size);
    /* no safe point: see tc_alloc_safepoint_after_malloc_only */
    return p;
}

static void tc_gmp_deallocate(void* ptr, size_t size) {
    if (g_mth_mem_active && tc_on_main_thread()) MTH_MEM_RELEASE(size);
    tc_gmp_alloc_busy = 1;
    free(ptr);
    tc_gmp_alloc_busy = 0;
}

#ifdef USE_FLINT
/* FLINT memory functions, guarded exactly like the GMP ones above.  Without
 * this, the entire FLINT surface (polynomial factorisation, qqbar/antic
 * arithmetic, the ParallelMixedTower split-specials ansatz) allocated through
 * FLINT's own malloc, which had NO tc_alloc_safepoint -- so inside
 * TimeConstrained's async-defer region (SIGPROF muted) a long FLINT call had no
 * cooperative preemption point and could only be stopped by the OS backstop
 * (issue: the 300s->420s Charlwood timeouts).  It also closes a latent crash:
 * a SIGPROF landing mid-FLINT-malloc OUTSIDE the defer region would siglongjmp
 * with libmalloc's zone lock held.  FLINT's realloc/free take one argument fewer
 * than GMP's; a NULL ptr to realloc/free is valid C. */
static void* tc_flint_allocate(size_t size) {
    tc_gmp_alloc_busy = 1;
    void* p = malloc(size);
    tc_gmp_alloc_busy = 0;
    if (!p && size) tc_alloc_exhausted("FLINT");
    tc_alloc_safepoint();
    return p;
}

static void* tc_flint_calloc(size_t num, size_t size) {
    tc_gmp_alloc_busy = 1;
    void* p = calloc(num, size);
    tc_gmp_alloc_busy = 0;
    if (!p && num && size) tc_alloc_exhausted("FLINT");
    tc_alloc_safepoint();
    return p;
}

static void* tc_flint_reallocate(void* ptr, size_t size) {
    tc_gmp_alloc_busy = 1;
    void* p = realloc(ptr, size);
    tc_gmp_alloc_busy = 0;
    if (!p && size) tc_alloc_exhausted("FLINT");
    /* no safe point: see tc_alloc_safepoint_after_malloc_only */
    return p;
}

static void tc_flint_deallocate(void* ptr) {
    tc_gmp_alloc_busy = 1;
    free(ptr);
    tc_gmp_alloc_busy = 0;
}
#endif

/* Install the guarded GMP (and FLINT) allocators.  Called once from core_init
 * before any GMP/MPFR/FLINT use.  The wrappers delegate to the same
 * malloc/realloc/free the defaults used, so memory allocated before this call is
 * still freed correctly. */
/* flint_set_throw arrived in FLINT 3.3; older releases (Ubuntu 24.04 ships 3.0.1)
 * keep the default print-and-abort behaviour. */
#if defined(USE_FLINT) && defined(__FLINT_RELEASE) && __FLINT_RELEASE >= 30300
#define MATHILDA_FLINT_SET_THROW 1
static void tc_flint_throw(flint_err_t exc, const char* fmt, va_list ap);   /* below */
#endif
void tc_install_alloc_guard(void) {
#ifdef MATHILDA_THREADS
    tc_main_thread = pthread_self();
    tc_main_thread_set = 1;
#endif
    mp_set_memory_functions(tc_gmp_allocate, tc_gmp_reallocate, tc_gmp_deallocate);
#ifdef USE_FLINT
    __flint_set_memory_functions(tc_flint_allocate, tc_flint_calloc,
                                 tc_flint_reallocate, tc_flint_deallocate);
#ifdef MATHILDA_FLINT_SET_THROW
    flint_set_throw(tc_flint_throw);
#endif
#endif
}

/* Enter / leave an async-jump-deferred region (see tc_async_deferred): a heavy,
 * malloc-bound method brackets its work with these so a timeout is taken only at
 * a safe point rather than mid-malloc.  Nesting is counted; the count is
 * save/restored across a timeout unwind by tc_run_guarded, so a skipped pop
 * cannot leave it stuck.  tc_async_region_active reports whether one is open --
 * a heavy method uses it as a re-entry guard (do not start a second one). */
void tc_async_defer_push(void)   { tc_async_deferred++; }
void tc_async_defer_pop(void)    { if (tc_async_deferred > 0) tc_async_deferred--; }
int  tc_async_region_active(void) { return tc_async_deferred > 0; }

/* tc_check_deadline without the backstop jump: record the timeout (trip the
 * TIME frame, so the evaluator raises Abort[] at its next poll) and return.
 * For C code deep inside a builtin that has noticed the deadline through
 * tc_deadline_passed and is returning: a jump from here would skip its
 * callers' frees (GroebnerBasis leaked its variable sets and inputs on every
 * abort that reached a tc_check_deadline after the grace period). */
void tc_note_deadline(void) {
    if (!tc_deadline_active) return;
    tc_poll_seq++;
    double now = mth_mono_seconds();
    double cpu = tc_cpu_now();
    if (!tc_timed_out && now < tc_deadline_sec && cpu < tc_cpu_deadline_sec) return;
    tc_timed_out = 1;
    cf_time_note(now + TC_DEADLINE_SLACK_ALL, cpu + TC_DEADLINE_SLACK_ALL);
}

void tc_check_deadline(void) {
    if (!tc_deadline_active) return;
    tc_poll_seq++;   /* heartbeat for the SIGPROF handler: still stepping the evaluator */
    /* mth_mono_seconds never fails (it falls back to CPU clock() if the OS
     * monotonic clock is unavailable), so no spurious-abort guard is needed.
     * On Windows this is the ONLY thing that enforces a TimeConstrained budget
     * -- there is no async SIGPROF layer -- so it is reached here from the
     * evaluator's per-step poll (throttled, see eval.c).  It only RECORDS the
     * timeout (trips the TIME frame); the evaluator's poll then raises the
     * Abort[] sentinel, so nothing is unwound from here. */
    /* The backstop, at the safest point there is: a timeout the computation
     * has ignored for a grace period (C code that keeps calling evaluate and
     * discards the Abort[] it gets back) is unwound from an evaluator step. */
    if (tc_force_unwind && tc_on_main_thread()) TC_LONGJMP(tc_jmp_env);
    double now = mth_mono_seconds();
    double cpu = tc_cpu_now();
    if (!tc_timed_out && now < tc_deadline_sec && cpu < tc_cpu_deadline_sec) return;
    tc_timed_out = 1;
    cf_time_note(now + TC_DEADLINE_SLACK_ALL, cpu + TC_DEADLINE_SLACK_ALL);
}

/* Re-derive the effective deadline from the open TIME frames and re-arm the
 * wake-up timer for it (or leave it disarmed when none is left). */
static void tc_rearm_from_frames(void) {
    tc_deadline_active = tc_load_deadlines() ? 1 : 0;
    tc_force_base = cf_time_protect_base();
#ifndef _WIN32
    if (tc_deadline_active) {
        double left = tc_left();
        tc_arm_prof_us(left > 0.0 ? (long long)(left * 1e6) : 1);
    } else {
        struct itimerval disarm;
        memset(&disarm, 0, sizeof(disarm));
        setitimer(ITIMER_PROF, &disarm, NULL);
    }
#endif
}

void tc_frame_spent(int frame) {
    cf_time_spend(frame);
    tc_timed_out = 0;
    tc_force_unwind = 0;
    tc_grace_granted = 0;
    tc_rearm_from_frames();
}

#include "term/term_interrupt.h"   /* mth_interrupt_should_stop (kept beside its one use) */

/* Non-jumping sibling of tc_check_deadline: report whether an active
 * TimeConstrained deadline has already passed, or an interactive interrupt
 * (Ctrl-C, src/term/term_interrupt.h) is pending outside AbortProtect, WITHOUT
 * setting tc_timed_out or siglongjmp'ing.  A heavy C routine (e.g. the CAD) polls this at its loop heads
 * and clean-returns NULL through its own decline path -- freeing every local --
 * instead of being unwound mid-frame by the signal/jump (which would leak those
 * frames).  Returns false whenever no TimeConstrained is active and no
 * interrupt is pending, so a routine that polls it runs completely unbounded
 * outside a TimeConstrained scope until the user interrupts it. */
bool tc_deadline_passed(void) {
    /* A declining kernel's value is discarded: the enclosing evaluate loop
     * polls the same flag and turns it into Abort[] before the value is used. */
    if (mth_interrupt_should_stop()) return true;
    /* MemoryConstrained: only the main thread may note a trip; a worker
     * thread (FactorInteger's parallel driver) just reads it. */
    if (MTH_CF_POLL_DUE() && (tc_on_main_thread() ? cf_poll() : cf_abort_actionable()))
        return true;
    if (!tc_deadline_active) return false;
    return mth_mono_seconds() >= tc_deadline_sec || tc_cpu_now() >= tc_cpu_deadline_sec;
}

/* Seconds left before the innermost active TimeConstrained deadline (0 once
 * it has passed), or a negative value when no TimeConstrained is active.  A
 * blocking builtin (Pause) waits no longer than this. */
double tc_deadline_remaining(void) {
    if (!tc_deadline_active) return -1.0;
    double left = tc_left();
    return left > 0.0 ? left : 0.0;
}

/* Internal`TimeConstrainedRemaining[]: the seconds left before the innermost
 * active TimeConstrained deadline (0 once it has passed), or Infinity when none
 * is active.  For package code that has a verified answer in hand and an
 * OPTIONAL step to spend time on (Bronstein's real-form presentation): a nested
 * TimeConstrained is clamped to the outer budget and, when that expires, the
 * OUTER call aborts -- the answer already found is lost with it.  Reading the
 * remaining time lets the optional step take only part of it. */
static Expr* builtin_timeconstrained_remaining(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    double left = tc_deadline_remaining();
    if (left < 0.0) return expr_new_symbol(SYM_Infinity);
    return expr_new_real(left);
}

/* Portable "do not inline" hint.  GCC/Clang both define __GNUC__. */
#if defined(__GNUC__)
#  define TC_NOINLINE __attribute__((noinline))
#else
#  define TC_NOINLINE
#endif

/* Evaluate `body` under the already-armed SIGPROF timer / cooperative
 * deadline.  The sigsetjmp lives HERE, isolated from builtin_time_constrained,
 * for two reasons:
 *   1. Correctness — `result` is the only automatic whose value must survive
 *      a siglongjmp, and it is qualified `volatile` so its post-jump value is
 *      well-defined (C99 §7.13.2.1p3).
 *   2. Keeping the setjmp out of the caller stops GCC's conservative
 *      -Wclobbered from flagging every non-volatile local (and inlined helper
 *      temporary) in builtin_time_constrained.
 * Ownership: `body` is BORROWED.  evaluate() borrows its argument (returns a
 * fresh tree, never frees the input), so on the success path `body` is still a
 * live, independent reference that the CALLER frees once the timer is disarmed
 * (see builtin_time_constrained).  On the timeout path evaluate() never returns
 * — control unwinds via siglongjmp back to the sigsetjmp below — so the caller
 * cannot know whether `body` is intact and leaves it abandoned; that bounded,
 * rare leak is the unavoidable consequence of siglongjmp unwinding.  Marked
 * TC_NOINLINE so the isolation cannot be undone by the optimiser. */
/* Registered nesting counters, restored across a timeout unwind (see core.h). */
#define TC_MAX_UNWIND_COUNTERS 256   /* 64 in use at v0.6914, ~105 at v0.6965 (make check-tc-unwind) */
static int* tc_unwind_counters[TC_MAX_UNWIND_COUNTERS];
static int  tc_n_unwind_counters = 0;
void tc_register_unwind_counter(int* counter) {
    for (int i = 0; i < tc_n_unwind_counters; i++)
        if (tc_unwind_counters[i] == counter) return;
    /* A counter dropped here would silently stay raised after a timeout: an
     * init-time programming error, so fail at startup rather than at random. */
    if (tc_n_unwind_counters >= TC_MAX_UNWIND_COUNTERS) {
        fputs("Mathilda: too many TimeConstrained unwind counters; raise TC_MAX_UNWIND_COUNTERS\n", stderr);
        abort();
    }
    tc_unwind_counters[tc_n_unwind_counters++] = counter;
}

/* MPFR state a jump out of the middle of an MPFR call leaves behind.
 *
 * (1) The constant caches. mpfr_const_pi / _log2 / _euler / _catalan keep one
 *     cached value per thread; a request above the cached precision first
 *     raises the cache's precision (mpfr_set_prec, which makes the value NaN)
 *     and then recomputes it in place. A timeout that unwinds during that
 *     recomputation -- at a GMP allocation safe point, or asynchronously --
 *     leaves a cache that claims the higher precision and holds NaN, so every
 *     later mpfr_const_pi at or below it returns NaN for the rest of the
 *     session: a NaN Levin node after a timed-out NSum reached BesselJ as a
 *     NaN argument, whose power-series guard (long)(2 rd / log 2) was then
 *     LONG_MIN, and mpfr_init2 aborted the kernel on the negative precision.
 *     Freeing the caches makes the next request recompute from scratch.
 * (2) The exponent range. Most MPFR functions widen it on entry
 *     (MPFR_SAVE_EXPO_MARK) and restore it on exit; an unwound call never
 *     restores it, so the range is put back to the one in force before the
 *     body ran. */
#ifdef USE_MPFR
static void tc_mpfr_state_reset(mpfr_exp_t emin, mpfr_exp_t emax) {
    mpfr_free_cache();
    mpfr_set_emin(emin);
    mpfr_set_emax(emax);
}
#define TC_MPFR_STATE_SAVE() \
    volatile mpfr_exp_t saved_emin = mpfr_get_emin(); \
    volatile mpfr_exp_t saved_emax = mpfr_get_emax()
#define TC_MPFR_STATE_RESET() tc_mpfr_state_reset(saved_emin, saved_emax)
#else
#define TC_MPFR_STATE_SAVE() do { } while (0)
#define TC_MPFR_STATE_RESET() do { } while (0)
#endif

static TC_NOINLINE Expr* tc_run_guarded_mode(Expr* body, int savemask) {
    Expr* volatile result = NULL;
    TC_MPFR_STATE_SAVE();
    /* Transient per-body state a timeout siglongjmp would otherwise abandon --
     * the async-jump-defer count (tc_async_deferred) and the message-suppression
     * depth -- captured before the body and restored after the jump, so a body's
     * skipped teardown (e.g. a ParallelMixedTower probe unwound mid-run) cannot
     * leak into the rest of the session.  volatile so their post-jump values are
     * well-defined and -Wclobbered stays quiet. */
    volatile sig_atomic_t saved_defer  = tc_async_deferred;
    volatile int          saved_msgdep = mth_msg_suppress_depth_save();
    /* The Solve::ifun advisory depth (builtin_reduce brackets its whole run with
     * a push/pop) is a separate counter; a timeout unwinding out of Reduce's CAD
     * would skip the pop and silence Solve::ifun session-wide without this. */
    volatile int          saved_ifundep = mth_msg_ifun_suppress_depth_save();
    /* Block's dynamic-scope frames. Unlike the two counters above these cannot
     * simply be re-assigned: each frame owns the saved rule lists of its
     * locals, so the jump must DRAIN them, putting every symbol back. A Block
     * that installs a temporary rewrite hook and is unwound mid-body would
     * otherwise leave that hook installed permanently. */
    volatile int          saved_blkdep = mth_block_depth_save();
    /* The Begin / BeginPackage stack.  A timeout landing while a package is
     * being read -- Integrate's lazily loaded Roach engine, say -- skips its
     * End[] / EndPackage[]: the session stayed in Roach`Private` with
     * $ContextPath {System`}, and every later bare symbol resolved to a new
     * Private` symbol (a corpus driver's own globals read back unevaluated).
     * Restored on the unwound path only: a body may legitimately leave a
     * Begin open. */
    volatile size_t       saved_ctxdep = context_stack_depth();
    /* MemoryConstrained frames opened inside the body (their builtin never
     * returned to pop them, and their limits would stay in force). */
    volatile int          saved_cfdep = cf_depth();
    Expr* saved_ctx0; Expr* saved_path0;                /* + the values themselves */
    context_capture(&saved_ctx0, &saved_path0);
    /* ...less the packages the body loads TO COMPLETION: they keep their
     * $ContextPath entry after the restore (context_reapply_endpackages) --
     * marked loaded, they are never read again, and a ParallelMixed` dropped
     * here left ParallelMixedSpecial.m resolving BuildTower to a fresh symbol
     * for the rest of the session. */
    volatile size_t       saved_pkgmark = context_endpackage_mark();
    Expr* volatile        saved_ctx = saved_ctx0;
    Expr* volatile        saved_path = saved_path0;
    /* Registered nesting counters (tc_register_unwind_counter), volatile like the
     * saved state above: -O3 does not keep a plain local intact across the jump. */
    /* The rule head a `/;` guard resolves OptionValue against (a name: after a
     * jump it would outlive the definition, possibly a reclaimed Module
     * local's, that set it). */
    const char* volatile saved_rule_head = match_get_rule_head();
    /* The printer's sink, open string captures and formatting flags: a jump
     * out of an expr_to_string in flight skipped its mth_out_pop and left an
     * open_memstream installed as the sink, writing through pointers into the
     * dead frame (print.c, StrCapture).  Written only before the setjmp, so
     * its value after the jump is well defined (C99 7.13.2.1p3). */
    MthPrintMark print_mark;
    mth_print_mark(&print_mark);
    volatile int saved_ctr[TC_MAX_UNWIND_COUNTERS];
    volatile int n_ctr = tc_n_unwind_counters;
    for (int i = 0; i < n_ctr; i++) saved_ctr[i] = *tc_unwind_counters[i];
#define TC_GUARDED_RUN() do { \
        tc_body_live = 1; \
        result = evaluate(body); \
        tc_body_live = 0; } while (0)
#define TC_GUARDED_UNWOUND() do { \
        tc_body_live = 0; \
        for (int i = 0; i < n_ctr; i++) *tc_unwind_counters[i] = saved_ctr[i]; \
        match_set_rule_head(saved_rule_head); \
        mth_print_unwind(&print_mark); \
        context_unwind_to(saved_ctxdep); \
        cf_unwind_to(saved_cfdep); \
        context_restore(saved_ctx, saved_path); saved_ctx = NULL; saved_path = NULL; \
        context_reapply_endpackages(saved_pkgmark); \
        flint_cert_binding_clear(); \
        TC_MPFR_STATE_RESET(); } while (0)
    /* setjmp may only be a whole controlling expression (C99 7.13.1.1), so the
     * two modes are two branches rather than one conditional call */
    if (savemask) {
        if (TC_SETJMP(tc_jmp_env) == 0) TC_GUARDED_RUN(); else TC_GUARDED_UNWOUND();
    } else {
        if (TC_SETJMP_NOMASK(tc_jmp_env) == 0) TC_GUARDED_RUN(); else TC_GUARDED_UNWOUND();
    }
#undef TC_GUARDED_RUN
#undef TC_GUARDED_UNWOUND
    if (eval_is_inflight_abort(result)) {
        /* The body was aborted without a jump -- since v0.6623 the usual
         * shape of a timeout (the constraint frame trips, the evaluator
         * returns the Abort[] sentinel).  An abort unwinds the body as surely
         * as the jump does, so a Begin / BeginPackage it left open is closed
         * the same way; only a body that COMPLETES keeps its context. */
        context_unwind_to(saved_ctxdep);
        context_restore(saved_ctx, saved_path);
        context_reapply_endpackages(saved_pkgmark);
    } else {
        context_release(saved_ctx, saved_path);   /* normal completion: nothing to undo */
    }
    mth_block_depth_unwind(saved_blkdep);
    tc_async_deferred = saved_defer;
    mth_msg_suppress_depth_load(saved_msgdep);
    mth_msg_ifun_suppress_depth_load(saved_ifundep);
    return result;
}

static Expr* tc_run_guarded(Expr* body) { return tc_run_guarded_mode(body, 1); }

/* ---- FLINT exceptions -------------------------------------------------------
 * FLINT reports an internal error (qqbar_pow_fmpq: division by zero, a
 * non-invertible modulus, ...) through flint_throw, whose default prints and
 * calls abort() -- killing the whole kernel for what is, to the user, one
 * failed builtin.  tc_flint_throw instead takes the innermost recovery point:
 * every TimeConstrained body and every tc_evaluate_fault_guarded region
 * (the top-level evaluate, the Integrate method probes) is a tc_run_guarded
 * frame, so the jump lands exactly where a timeout would, with the same state
 * restoration.  The jump is synchronous (FLINT itself called us, no signal and
 * no allocator lock in between), so the async-safety concerns of the SIGPROF
 * path do not arise.  Off the main thread, or with no live region, there is
 * nowhere to go and FLINT's default behaviour is kept. */
/* (tc_fault_pending / tc_fault_kind / tc_fault_muted / tc_fault_msg are
 * defined above the allocators, which raise the TC_FAULT_NOMEM kind.) */
static const char* tc_fault_head = "FLINT";        /* the message a TC_FAULT_FLINT unwind issues */
static const char* tc_fault_tag = "exc";

/* Reported after the unwind, where an enclosing Quiet may already have been
 * popped -- so the mute is the one captured when the fault was raised.  (Also
 * where the stack is deep again: a fault raised because the stack ran low
 * must not print its message at the fault point.) */
static void tc_fault_report(void) {
    /* re-establish the Quiet of the throw site (exactly as a message emitted
     * there would have been: silent, yet still visible to Check) */
    int requiet = tc_fault_muted && !mth_msg_suppressed();
    if (requiet) mth_msg_suppress_push();
    if (tc_fault_kind == TC_FAULT_NOMEM)
        mth_nomem_message();
    else
        mth_message(tc_fault_head, tc_fault_tag, "%s", tc_fault_msg);
    if (requiet) mth_msg_suppress_pop();
}

/* Take the innermost recovery frame for a synchronous fault: record the
 * message it will issue and jump.  Returns only when there is no live frame on
 * this thread, leaving the caller to cope. */
static void tc_raise_fault(const char* head, const char* tag, const char* msg) {
    if (!(tc_body_live && tc_on_main_thread())) return;
    snprintf(tc_fault_msg, sizeof tc_fault_msg, "%s", msg);
    tc_fault_head = head;
    tc_fault_tag = tag;
    tc_fault_kind = TC_FAULT_FLINT;
    tc_fault_muted = mth_msg_suppressed() ? 1 : 0;
    tc_fault_pending = 1;
    TC_LONGJMP(tc_jmp_env);
}

/* See stack_guard.h.  The jump is synchronous (our own code asked, at a point
 * where no allocator or stdio lock is held), exactly like the FLINT one. */
static const char k_stack_msg[] =
    "The expression is nested too deeply for the available stack; "
    "the computation was abandoned.";

void mth_stack_exhausted(void) {
    tc_raise_fault("General", "stack", k_stack_msg);
}

#ifndef _WIN32
/* ---- The stack-overflow backstop ---------------------------------------
 * The probes (MTH_STACK_CHECK at the substrate every builder, matcher and
 * comparison passes through) leave one class uncovered: a walker that only
 * READS an expression -- a free-of test, a precision scan, Chop's descent --
 * recurses without building, matching or evaluating, and there are hundreds
 * of them.  For those the overflow itself is caught: SIGSEGV/SIGBUS is taken
 * on an alternate signal stack, and a fault whose address lies in the guard
 * region just below the main thread's stack (and nowhere else) is turned into
 * the same unwind the probes take -- General::stack at the innermost recovery
 * frame -- when that is safe: a frame is live on this thread, and the
 * interrupted stack is not inside the C library (whose locks a jump would
 * abandon; tc_overflow_in_libc, the SIGPROF handler's own test).  Every
 * other fault -- a wild pointer, an overflow inside malloc, one with no frame
 * to resume -- is passed to the disposition that was there before, and so
 * crashes exactly as it did.
 *
 * The handler does not jump itself: it points the interrupted context at
 * tc_stack_fault_resume, on a stack top inside the dead part of the main stack
 * (everything below the recovery frame is about to be discarded anyway), and
 * returns.  The kernel's sigreturn then takes the thread off the alternate
 * stack -- which a longjmp out of the handler does not do on macOS, where the
 * next fault was then delivered on the exhausted stack and killed the process
 * with SIGILL. */
static struct sigaction tc_segv_old, tc_bus_old;
static void (*tc_fatal_hook)(int) = NULL;
static volatile sig_atomic_t tc_backstop_on = 0;

/* Runs on the main stack, out of the handler: the unwind proper. */
static void tc_stack_fault_resume(void) {
    TC_LONGJMP(tc_jmp_env);
}

static void tc_stack_fault_handler(int sig, siginfo_t* si, void* uctx) {
    uintptr_t a = (uintptr_t)si->si_addr;
    uintptr_t lo = g_mth_stack_lo;
    bool user = si->si_code <= 0 || si->si_code == SI_USER || si->si_code == SI_QUEUE;
    bool overflow = !user && g_mth_stack_margin != 0
                    && a < lo + ((uintptr_t)64 << 10) && a + ((uintptr_t)1 << 20) >= lo;
    if (overflow && tc_body_live && tc_on_main_thread() && !tc_overflow_in_libc(uctx)
        && tc_redirect_context(uctx, tc_stack_fault_resume, lo + g_mth_stack_margin / 2)) {
        /* async-signal-safe: plain stores and a memcpy */
        memcpy(tc_fault_msg, k_stack_msg, sizeof k_stack_msg);
        tc_fault_head = "General";
        tc_fault_tag = "stack";
        tc_fault_kind = TC_FAULT_FLINT;
        tc_fault_muted = mth_msg_suppressed() ? 1 : 0;
        tc_fault_pending = 1;
        return;                       /* resumes in tc_stack_fault_resume */
    }
    /* Not ours to recover: put the previous disposition back and let the
     * fault recur under it once this returns (a raise() is re-raised). */
    sigaction(sig, sig == SIGSEGV ? &tc_segv_old : &tc_bus_old, NULL);
    if (tc_fatal_hook) tc_fatal_hook(sig);
    if (user) raise(sig);
}

static void tc_install_stack_backstop(void) {
    /* Only where the libc test works: without it a jump could leave the
     * allocator's lock held. */
    if (tc_backstop_on || !g_mth_stack_margin || !tc_unwind_safe_ready()) return;
    static char altstack[(size_t)128 << 10];
    stack_t ss;
    memset(&ss, 0, sizeof ss);
    ss.ss_sp = altstack;
    ss.ss_size = sizeof altstack;
    if (sigaltstack(&ss, NULL) != 0) return;
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_sigaction = tc_stack_fault_handler;
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = SA_SIGINFO | SA_ONSTACK;
    if (sigaction(SIGSEGV, &sa, &tc_segv_old) != 0) return;
    if (sigaction(SIGBUS, &sa, &tc_bus_old) != 0) {
        sigaction(SIGSEGV, &tc_segv_old, NULL);
        return;
    }
    tc_backstop_on = 1;
}

/* See core.h. */
bool tc_stack_backstop_chain(int sig, void (*fatal)(int)) {
    if (!tc_backstop_on || (sig != SIGSEGV && sig != SIGBUS)) return false;
    tc_fatal_hook = fatal;
    return true;
}
#else
bool tc_stack_backstop_chain(int sig, void (*fatal)(int)) { (void)sig; (void)fatal; return false; }
#endif /* !_WIN32 */

#ifdef MATHILDA_FLINT_SET_THROW
static void tc_flint_throw(flint_err_t exc, const char* fmt, va_list ap) {
    (void)exc;
    if (tc_body_live && tc_on_main_thread()) {
        char m[400];
        vsnprintf(m, sizeof m, fmt, ap);
        size_t n = strlen(m);
        while (n > 0 && (m[n - 1] == '\n' || m[n - 1] == ' '))
            m[--n] = '\0';
        char full[512];
        snprintf(full, sizeof full,
                 "FLINT raised an exception: %s; the computation was abandoned.", m);
        tc_raise_fault("FLINT", "exc", full);
    }
    fputs("FLINT exception: ", stderr);
    vfprintf(stderr, fmt, ap);
    fflush(stderr);
    abort();
}
#endif

/* Evaluate `body` (borrowed) with a recovery point but no timer.  Returns the
 * result, or NULL with *faulted set when a FLINT exception was raised inside
 * (reported as FLINT::exc).  A timeout of an ENCLOSING TimeConstrained that
 * lands in this frame is passed on to that TimeConstrained's own frame, so the
 * region is transparent to timeouts. */
Expr* tc_evaluate_fault_guarded(Expr* body, bool* faulted) {
    *faulted = false;
    tc_jmp_t saved_jmp_env;
    memcpy(&saved_jmp_env, &tc_jmp_env, sizeof(saved_jmp_env));
    volatile sig_atomic_t saved_body_live = tc_body_live;
    int saved_depth = eval_get_recursion_depth();
    Expr* result = tc_run_guarded_mode(body, 0);
    memcpy(&tc_jmp_env, &saved_jmp_env, sizeof(saved_jmp_env));
    tc_body_live = saved_body_live;
    if (result) return result;
    if (tc_fault_pending) {
        tc_fault_pending = 0;
        eval_reset_recursion_depth(saved_depth);
        tc_fault_report();
        *faulted = true;
        return NULL;
    }
    if (tc_force_unwind && saved_body_live && tc_on_main_thread()) {
        eval_reset_recursion_depth(saved_depth);
        TC_LONGJMP(tc_jmp_env);           /* continue the enclosing timeout's unwind */
    }
    return NULL;
}

/* The in-flight value a fault becomes once its frame has landed and
 * tc_fault_report has issued its message: an exhausted allocation is the
 * reference's system exception (General::nomem is not an abort: CheckAbort
 * lets it pass, Catch[expr, _SystemException] catches it); a stack overflow or
 * a FLINT exception is an abort, which CheckAbort catches. */
static Expr* tc_fault_sentinel(void) {
    if (tc_fault_kind == TC_FAULT_NOMEM) return mth_nomem_exception();
    return expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
}

/* See core.h. */
Expr* tc_evaluate_unwinding_faults(Expr* body) {
    bool faulted = false;
    Expr* r = tc_evaluate_fault_guarded(body, &faulted);
    if (r) return r;
    if (faulted) return tc_fault_sentinel();
    return expr_new_symbol(SYM_DollarAborted);
}

/* Returns:
 *   +1  success, *out_seconds is a finite, possibly zero, possibly
 *       negative numeric time budget.
 *    0  the argument is the symbol Infinity (or DirectedInfinity[1]):
 *       caller should impose no timeout.
 *   -1  the argument is not a recognisable time -- caller should leave
 *       the call unevaluated. */
static int tc_parse_time(Expr* arg, double* out_seconds) {
    if (!arg) return -1;
    if (arg->type == EXPR_INTEGER) {
        *out_seconds = (double)arg->data.integer;
        return 1;
    }
    if (arg->type == EXPR_REAL) {
        *out_seconds = arg->data.real;
        return 1;
    }
    if (arg->type == EXPR_BIGINT) {
        *out_seconds = mpz_get_d(arg->data.bigint);
        return 1;
    }
    if (arg->type == EXPR_SYMBOL && arg->data.symbol.name == SYM_Infinity) {
        return 0;
    }
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL) {
        const char* h = arg->data.function.head->data.symbol.name;
        /* DirectedInfinity[1] is the canonical representation of +Infinity. */
        if (h == SYM_DirectedInfinity && arg->data.function.arg_count == 1) {
            Expr* sign = arg->data.function.args[0];
            if (sign->type == EXPR_INTEGER && sign->data.integer > 0) return 0;
        }
        /* Rational[p, q] with integer numerator/denominator. */
        if (h == SYM_Rational && arg->data.function.arg_count == 2) {
            Expr* n = arg->data.function.args[0];
            Expr* d = arg->data.function.args[1];
            double dn = 0.0, dd = 0.0;
            int ok = 1;
            if      (n->type == EXPR_INTEGER) dn = (double)n->data.integer;
            else if (n->type == EXPR_BIGINT)  dn = mpz_get_d(n->data.bigint);
            else ok = 0;
            if      (d->type == EXPR_INTEGER) dd = (double)d->data.integer;
            else if (d->type == EXPR_BIGINT)  dd = mpz_get_d(d->data.bigint);
            else ok = 0;
            if (ok && dd != 0.0) {
                *out_seconds = dn / dd;
                return 1;
            }
        }
    }
    return -1;
}

/* MATHILDA_TC_SCALE=k: the factor every time budget is multiplied by (read
 * once; 1 when unset).  A diagnostic for runs under valgrind, which is ~30x
 * slower: the methods' internal budgets then fire where they never do natively,
 * and a timeout abandons the aborted computation's nodes by design, so the leak
 * totals measured the slowdown rather than the code.  Shared by
 * TimeConstrained / CPUTimeConstrained and Integrate's cascade deadline. */
double mth_tc_scale(void) {
    static double tc_scale = -1.0;
    if (tc_scale < 0.0) {
        const char* sv = getenv("MATHILDA_TC_SCALE");
        double v = sv ? atof(sv) : 1.0;
        tc_scale = v > 0.0 ? v : 1.0;
    }
    return tc_scale;
}

/* TimeConstrained (cpu false) and Internal`CPUTimeConstrained (cpu true): one
 * implementation, differing only in the clock the new frame's deadline is read
 * on.  `head` names the caller in the ::timc message. */
static Expr* tc_constrained(Expr* res, const char* head, bool cpu) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;

    Expr* expr_arg = res->data.function.args[0];
    Expr* time_arg = res->data.function.args[1];
    Expr* fail_arg = (argc == 3) ? res->data.function.args[2] : NULL;

    /* HoldAll: every argument was kept literal.  Evaluate only the time
     * budget here so the caller can write e.g. TimeConstrained[..., 2*x]
     * with a globally-set x.  The body and failexpr stay unevaluated
     * until they are actually needed -- failexpr in particular MUST NOT
     * be evaluated unless the timeout fires (Mathematica semantic). */
    Expr* time_eval = eval_and_free(expr_copy(time_arg));
    double seconds = 0.0;
    int kind = tc_parse_time(time_eval, &seconds);

    if (kind < 0) {
        /* Unparseable time budget (x, -Infinity, 1 + I): TimeConstrained::timc,
         * and the whole call is left unevaluated. */
        char* ts = expr_to_string(time_eval);
        mth_message(head, "timc",
                    "Number of seconds %s is not a positive machine-sized number or Infinity.",
                    ts ? ts : "?");
        free(ts);
        expr_free(time_eval);
        return NULL;
    }
    expr_free(time_eval);

    /* Infinity -> evaluate the body with no constraint.  The caller in
     * evaluate_step frees `res` once we return non-NULL; the builtin
     * convention is "don't double-free." */
    if (kind == 0) {
        return eval_and_free(expr_copy(expr_arg));
    }

    /* Non-positive (zero, negative, NaN) budgets abort immediately. */
    if (!(seconds > 0.0)) {
        if (fail_arg) {
            return eval_and_free(expr_copy(fail_arg));
        }
        return expr_new_symbol(SYM_DollarAborted);
    }

    /* MATHILDA_TC_SCALE=k multiplies every time budget by k (read once; a
     * diagnostic for runs under valgrind, which is ~30x slower: the internal
     * CPU budgets of the methods then fire where they never do natively, and
     * a timeout abandons the aborted computation's nodes by design, so the
     * leak totals measured the slowdown rather than the code). */
    seconds *= mth_tc_scale();
    /* Clamp a runaway budget below ~68 years so the arithmetic below stays
     * inside time_t / suseconds_t / double range on every platform. */
    if (seconds > 2147483.0) seconds = 2147483.0;

    /* A TIME frame on the constraint stack (memacct.h): it owns the timeout
     * and decides whose it is when frames nest. */
    double now = cpu ? mth_cpu_seconds() : mth_mono_seconds();
    int me = cf_time_push(now + seconds, cpu);
    if (me < 0) return eval_and_free(expr_copy(expr_arg));   /* stack full */

    tc_jmp_t saved_jmp_env;
    memcpy(&saved_jmp_env, &tc_jmp_env, sizeof(saved_jmp_env));
    int saved_depth = eval_get_recursion_depth();
    volatile sig_atomic_t saved_timed_out = tc_timed_out;
    volatile sig_atomic_t saved_force     = tc_force_unwind;
    volatile sig_atomic_t saved_grace     = tc_grace_granted;
    volatile sig_atomic_t saved_body_live = tc_body_live;
    tc_timed_out = 0;
    tc_force_unwind = 0;
    tc_grace_granted = 0;

    /* The deadlines: the earliest of the open TIME frames' on each clock (never
     * later than an enclosing budget's), shared by both enforcement layers.
     * Frames on the other clock stay in force alongside: an inner CPU budget
     * cannot outlast an enclosing elapsed-time one, nor the reverse. */
    (void)tc_load_deadlines();
    tc_deadline_active = 1;
    tc_force_base      = cf_time_protect_base();

#ifndef _WIN32
    /* ---- POSIX wake-up: SIGPROF + ITIMER_PROF ----
     * The backstop for a long-running C builtin that never returns to the
     * evaluator (see tc_sigprof_handler).  Absent on native Windows (MinGW has
     * no setitimer/sigaction/SIGPROF): there the cooperative deadline is the
     * sole enforcement -- see the function header and docs/building.md.
     *
     * Save the previous SIGPROF handler and ITIMER_PROF state so nested
     * TimeConstrained calls compose and any external profiler is left as we
     * found it; the deadline is set above BEFORE the handler can run. */
    struct sigaction sa, old_sa;
    struct itimerval old_it;
    memset(&sa, 0, sizeof(sa));
    sa.sa_sigaction = tc_sigprof_handler;
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = SA_SIGINFO;
    memset(&old_it, 0, sizeof(old_it));
    getitimer(ITIMER_PROF, &old_it);
    sigaction(SIGPROF, &sa, &old_sa);
    {
        double left = tc_left();
        tc_arm_prof_us(left > 0.0 ? (long long)(left * 1e6) : 1);
    }
#endif /* !_WIN32 */

    Expr* body = expr_copy(expr_arg);
    /* The Begin / BeginPackage state is restored inside tc_run_guarded, on
     * the jump AND on a cooperative (Abort[] sentinel) timeout, keeping the
     * packages the body loaded to completion (context_reapply_endpackages). */
    Expr* result = tc_run_guarded(body);

#ifndef _WIN32
    /* Disarm OUR timer before anything else, so no SIGPROF can arrive while
     * the jmp_buf and deadline are swapped back.  (tc_run_guarded has already
     * cleared tc_body_live, so one arriving before this is ignored.) */
    {
        struct itimerval disarm;
        memset(&disarm, 0, sizeof(disarm));
        setitimer(ITIMER_PROF, &disarm, NULL);
    }
#endif /* !_WIN32 */

    memcpy(&tc_jmp_env, &saved_jmp_env, sizeof(saved_jmp_env));
    tc_body_live = saved_body_live;

    /* result == NULL: the body was unwound by the jump (the backstop, or a
     * FLINT exception).  A timeout the evaluator did not get to record is
     * recorded now; then whose it is decides the answer. */
    bool jumped = (result == NULL);
    bool faulted = false;
    if (tc_fault_pending && jumped) {   /* a FLINT exception, not a timeout */
        tc_fault_pending = 0;
        tc_fault_report();
        faulted = true;
    }
    if (tc_timed_out || jumped)
        cf_time_note(mth_mono_seconds() + TC_DEADLINE_SLACK_ALL,
                     tc_cpu_now() + TC_DEADLINE_SLACK_ALL);
    int tripped = g_cf_tripped;
    cf_unwind_to(me);

    tc_timed_out    = saved_timed_out;
    tc_force_unwind = saved_force;
    tc_grace_granted = saved_grace;
#ifndef _WIN32
    /* Reinstall the prior handler, then the prior timer.  An enclosing
     * TimeConstrained is re-armed for ITS deadline measured from now -- the
     * time we consumed is charged to it, never refunded; one already past
     * comes back at 1 us, so it records its timeout at once.  A non-TC timer
     * (an external profiler) is put back as it was. */
    if (tc_sa_is_external(&old_sa)) sigaction(SIGPROF, &old_sa, NULL);
    {
        if (tc_load_deadlines()) {
            tc_deadline_active = 1;
            double left = tc_left();
            tc_arm_prof_us(left > 0.0 ? (long long)(left * 1e6) : 1);
        } else {
            tc_deadline_active = 0;
            setitimer(ITIMER_PROF, &old_it, NULL);
        }
    }
#else
    tc_deadline_active = tc_load_deadlines() ? 1 : 0;
#endif /* !_WIN32 */
    tc_force_base = cf_time_protect_base();

    /* If we longjmp'd out of evaluate(), the matching depth decrements
     * never ran -- restore the counter so the rest of the session is
     * not falsely "$RecursionLimit exceeded". */
    if (jumped) eval_reset_recursion_depth(saved_depth);

    /* An exhausted allocation is not TimeConstrained's to answer: the
     * system exception goes on to an enclosing Catch (or the top level), as
     * in the reference. */
    if (faulted && tc_fault_kind == TC_FAULT_NOMEM && tripped != me) return tc_fault_sentinel();
    if (tripped == me || faulted || (jumped && tripped < 0)) {
        /* Our timeout (or a fault inside the body): consume the abort and
         * answer failexpr, evaluated after the frame is gone -- under the
         * enclosing budget, if any.  "TimeConstrained evaluates failexpr only
         * if the evaluation is aborted." */
        if (!jumped) {
            if (eval_is_inflight_abort(result)) eval_unwind_consumed();
            expr_free(result);
            expr_free(body);
        }
        if (fail_arg) return eval_and_free(expr_copy(fail_arg));
        return expr_new_symbol(SYM_DollarAborted);
    }
    if (jumped) {
        /* An enclosing constraint's abort unwound us: pass it outwards.  The
         * jump abandoned `body` mid-rewrite (indeterminate state): that bounded
         * leak is the backstop's documented cost, see tc_run_guarded. */
        return expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    }
    expr_free(body);
    if (tripped >= 0 && tripped < me && !eval_is_inflight_abort(result)) {
        expr_free(result);   /* an enclosing frame's trip: hand the abort out */
        return expr_new_function(expr_new_symbol(SYM_Abort), NULL, 0);
    }
    return result;   /* a plain Abort[] / interrupt / Throw passes through */
}

Expr* builtin_time_constrained(Expr* res) {
    return tc_constrained(res, "TimeConstrained", false);
}

/* Internal`CPUTimeConstrained[expr, t, failexpr]: TimeConstrained with the
 * budget measured in process CPU seconds (mth_cpu_seconds) instead of elapsed
 * time.  For the kernel's own internal budgets -- a bound an algorithm puts on
 * one of its sub-steps, whose expiry decides which answer the caller returns.
 * Measured in elapsed time such a budget made the answer depend on machine
 * load: Integrate[1/Sqrt[x^3 + 1], x] gave its Hypergeometric2F1 on a quiet
 * machine and a different, EllipticF, form with a dozen other processes
 * running.  Everything else -- nesting that clamps, AbortProtect, CheckAbort,
 * the cooperative trip and the SIGPROF backstop -- is TimeConstrained's.  A
 * sleep consumes no CPU, so a Pause inside it is bounded only by an enclosing
 * elapsed-time frame. */
Expr* builtin_cpu_time_constrained(Expr* res) {
    return tc_constrained(res, SYM_CPUTimeConstrained, true);
}

