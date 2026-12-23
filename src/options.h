/* options.h — shared option-extraction helpers for builtins.
 *
 * Mathematica-style option arguments are written as
 *   Foo[a, b, OptionName -> value, OtherOption -> other]
 * with options appearing as trailing Rule[]/RuleDelayed[] arguments.
 * The functions in this header walk a function call's argument list and
 * extract specific options without mutating the caller's Expr.
 *
 * Currently exposes:
 *   extract_extension_option — used by PolynomialGCD, PolynomialLCM,
 *     Together, Cancel, Apart, and the BronsteinRational pipeline.
 */
#ifndef MATHILDA_OPTIONS_H
#define MATHILDA_OPTIONS_H

#include "expr.h"
#include <stddef.h>
#include <stdbool.h>

/* Extract a trailing `Rule[Extension, alpha]` (or `RuleDelayed[...]`)
 * argument from `res` if present.
 *
 * Returns the alpha expression (a borrowed pointer into `res`; the
 * caller must NOT free it) when an `Extension` option with a non-trivial
 * value is found.
 *
 * Returns NULL when:
 *   - `res` is NULL or not a function call;
 *   - no trailing `Extension -> _` option is present; or
 *   - the option's value is the symbol `None` or `Automatic` (these are
 *     treated as "no extension"; the `Automatic` case is currently
 *     identical to `None` — true auto-detection of algebraic numbers
 *     in the input is deferred).
 *
 * On entry, `*new_argc` is overwritten with the number of arguments
 * remaining after stripping consumed option arguments — i.e. only
 * `res->data.function.args[0..*new_argc - 1]` should be treated as
 * non-option (polynomial / variable) arguments.
 *
 * Multiple trailing `Extension -> _` rules are all consumed; the
 * effective alpha is the LAST one (rightmost), matching Mathematica's
 * "last setting wins" option semantics.
 */
const Expr* extract_extension_option(const Expr* res, size_t* new_argc);
/* ---- generic named options -------------------------------------------------
 *
 * The Extension helper above reads ONE option for one family. This reads any set of them, so a
 * builtin can accept `Foo[a, b, Name -> v, Other -> w]` without growing a positional tail. It exists
 * because ImageCorners had reached five positional arguments, four of them settings.
 *
 * Options must be TRAILING, as in Mathematica: the first Rule/RuleDelayed argument ends the
 * positional list. `*new_argc` receives how many leading arguments are positional, so the caller
 * parses only those.
 *
 * Values are BORROWED pointers into `res` -- do not free them. An entry whose option does not appear
 * is filled from the symbol's registered defaults (`Options[head]`, via symtab_set_options), so those
 * defaults are the single source of truth and SetOptions works with no further code. An entry still
 * unset is left as the caller initialised it.
 *
 * Returns false on an unknown option name, a non-Rule trailing argument after options have started,
 * or a rule whose left side is not a symbol. Mathematica warns and continues in that case; declining
 * is the more conservative reading and matches this tree's rule of refusing rather than guessing.
 * Last setting wins among duplicates, matching Mathematica.
 */
typedef struct {
    /** Option name, e.g. "MaxFeatures". */
    const char* name;
    /** Set to a borrowed pointer to the option's value, or left alone if absent everywhere. */
    const Expr** out;
    /** Optional. Set to true only when THE CALL supplied this option, false when the value came from
     *  the registered defaults.
     *
     *  This distinction is load-bearing for any head that also accepts the setting positionally. The
     *  first version of this reader omitted it, and the consequence was immediate and silent:
     *  `CornerFilter[img, 2, "Harris"]` computed the MinimumEigenvalue response, because the default
     *  Method filled `out` and the caller could not tell that apart from an explicit option, so the
     *  default overrode the positional argument. Caught by asserting the option form and the
     *  positional form agree -- which is exactly the kind of equivalence worth asserting. */
    bool* given;
} OptEntry;

bool options_extract(const Expr* res, const char* head_name,
                     const OptEntry* entries, size_t n_entries, size_t* new_argc);


/* Variant of `extract_extension_option` that distinguishes
 * `Extension -> Automatic` (explicit auto-detect request) from
 * `Extension -> None` and the absence of any `Extension` option.
 *
 * On return:
 *   - the function's return value is the explicit α (borrowed) when
 *     `Extension -> α` was given with α neither `None` nor `Automatic`,
 *     and NULL otherwise.
 *   - `*automatic_out` (if non-NULL) is set to `true` iff
 *     `Extension -> Automatic` appeared in the trailing options.
 *   - `*new_argc` is overwritten exactly as in `extract_extension_option`.
 *
 * Callers wishing to support `Extension -> Automatic` should call this
 * variant and, when `*automatic_out == true && returned alpha == NULL`,
 * run their own auto-detection (typically `extension_autodetect`).
 *
 * `Extension -> None` overrides any earlier `Extension -> Automatic`
 * (rightmost-wins) so `Foo[poly, Extension -> Automatic, Extension -> None]`
 * leaves `*automatic_out == false`.
 */
const Expr* extract_extension_option_full(const Expr* res, size_t* new_argc,
                                          bool* automatic_out);

/* ----------------------------------------------------------------------
 * Options / SetOptions / OptionValue builtins (src/options_builtin.c)
 * -------------------------------------------------------------------- */

/* Options[sym] / Options[expr] / Options[obj, name] / Options[obj, {names}].
 * For a symbol, returns a copy of its registered default options (or {}); for
 * a compound expression, returns the option rules explicitly present in its
 * arguments. The two-argument forms select named settings. */
Expr* builtin_options(Expr* res);

/* SetOptions[s, name->val, ...] updates s's default options in place (bypassing
 * Protected) and returns the new Options[s]. Unknown option names emit
 * SetOptions::optnf and leave the call unevaluated. */
Expr* builtin_setoptions(Expr* res);

/* OptionValue[name] / [f,name] / [f,opts,name] / [f,opts,name,Hold] — resolve
 * an option value from an explicit rule list and/or the defaults derived from
 * f. The bare and two-argument forms only resolve inside a rule whose LHS used
 * OptionsPattern (see optionvalue_inject_context). */
Expr* builtin_optionvalue(Expr* res);
Expr* builtin_optionq(Expr* res);
Expr* builtin_filterrules(Expr* res);

/* Register the three builtins, their attributes, and the comprehensive table
 * of default options for option-accepting builtins. Call after every module
 * _init so all option-name symbols are interned. */
void options_builtin_init(void);

/* ---- SetOptions on a builtin (src/options_builtin.c; eval.c step 5) ----
 * A builtin parses only the options in its call, so the evaluator appends the
 * head's SetOptions-modified options to a call that does not name them. */
struct SymbolDef;
/* Before a user change of sym's stored options (SetOptions, Options[s] =):
 * a builtin head keeps a snapshot of its defaults and is marked
 * SYMTAB_OPT_TRACKED. */
void options_track_before_set(const char* sym);
/* After any store on a TRACKED head (symtab_set_options): recompute the rules
 * that differ from the snapshot and the SYMTAB_OPT_MODIFIED flag. */
void options_tracked_refresh(struct SymbolDef* d);
/* The head's definition is being reset: drop its snapshot. */
void options_tracked_forget(struct SymbolDef* d);
/* For a MODIFIED head: a new copy of `call` with each modified option it does
 * not name appended (*ninj of them), or NULL when there is nothing to add. */
Expr* options_inject_call(struct SymbolDef* d, const Expr* call, size_t* ninj);
/* After the builtin answered the injected copy with `ret` (owned, or NULL):
 * an answer that is the injected copy itself is a decline, and a decline that
 * printed no message since msg_before is retried on `call` as written.
 * Returns the answer (owned) or NULL. */
Expr* options_inject_finish(struct SymbolDef* d, Expr* call, size_t ninj, Expr* ret,
                            unsigned long msg_before);
/* options_effective (declared in symtab.h, defined in options_builtin.c): what a
 * builtin reading Options[head] itself should read. */
/* Diagnostics for the tests: calls given stored options, and silent declines
 * retried without them. */
unsigned long options_inject_count(void);
unsigned long options_inject_retry_count(void);

/* Functional rewrite used by apply_down_values when a fired DownValue's LHS
 * carried an OptionsPattern. Returns a NEW tree (caller frees the old one) in
 * which each context-dependent OptionValue node is rewritten into the explicit
 * OptionValue[head_sym, opts, name] form so builtin_optionvalue can resolve it.
 * `opts` is the List of options matched by the OptionsPattern. The input tree
 * is never mutated (it may share refcounted nodes with the stored rule). */
Expr* optionvalue_inject_context(const Expr* e, const char* head_sym,
                                 const Expr* opts);

/* ---- validated Boolean options ---------------------------------------------
 *
 * For a head whose options are all True/False switches (Zeta's
 * IncludeSingularTerm, LerchPhi's DoublyInfinite and IncludeSingularTerm).
 * The trailing Rule/RuleDelayed arguments are the options; *npos receives the
 * count of positional arguments before them. Each name in `names` (interned
 * SYM_* pointers) seeds vals[j] from the registered defaults (Options[head]),
 * then the call's own settings apply, the FIRST occurrence of a name winning.
 * A key may be the symbol or its string name.
 *
 * Returns false, after emitting the message and leaving the call to stay
 * unevaluated, on:
 *   more than max_pos positional arguments  head::nonopt (naming the last one)
 *   an unknown option name                  head::optx
 *   a value other than True / False         head::opttf
 * The first faulty option in argument order is the one reported. Fewer than
 * the minimum positional arguments is the caller's argument-count message. */
bool options_parse_bools(Expr* res, const char* head, size_t max_pos,
                         const char* const* names, bool* vals, size_t n_names,
                         size_t* npos);

/* ---- option arguments ------------------------------------------------------
 *
 * OptionQ's test, shared: a Rule/RuleDelayed whose left side is a symbol or a
 * string, or a List of option arguments nested to any depth -- the EMPTY list
 * included ({} and {{}} are option arguments that set nothing).  Builtins that
 * take a positional slot OR trailing options (Cases[e, p, levelspec, n, opts],
 * Level[e, spec, f, opts], ...) use it to tell the two apart, so
 * Cases[{p}, p, {}] is Cases[{p}, p] (issue #146). */
bool options_is_option_arg(const Expr* e);

/* The value of option `name` (an interned symbol name, e.g. SYM_Heads) in the
 * option arguments args[0..n) -- each a rule or a (nested) list of rules;
 * arguments that are not option arguments are skipped.  The FIRST setting
 * wins, as in the reference.  Borrowed pointer into the arguments; NULL when
 * the option is not given. */
const Expr* options_find(Expr* const* args, size_t n, const char* name);

/* ---- registered defaults and delayed options ---------------------------------
 *
 * Options[f] promises that each value in it is what f reads as "no option", so
 * f[a, Name -> default] must be f[a].  It matters more than it looks: SetOptions
 * on a builtin appends the stored options to every user-level call (eval.c,
 * options_inject_call), so a parser that rejects a registered default breaks the
 * function for everyone who stores it.  Several parsers here were written for the
 * NON-default settings (Modulus -> p, Extension -> a) and either declined the
 * default spelled out or read only Rule, not RuleDelayed (Modulus :> 0 reached
 * PolynomialGCD as a third polynomial).  options_normalize_call is the shared
 * front for such a parser: it returns a NEW call in which
 *
 *   - every trailing option of the head whose value is its listed default is
 *     dropped, and
 *   - every remaining trailing option of the head written `name :> v` is
 *     rewritten `name -> v`, v evaluated (the reference reads an option's
 *     RuleDelayed value by evaluating it);
 *
 * or NULL when there is nothing to change -- the common case, which looks at the
 * trailing arguments and allocates nothing.  Only the trailing run of rules whose
 * name is in `opts` (a symbol or a string) is touched, never the first argument,
 * so a positional rule (Limit's x -> 0, Replace's rules, Together[a -> b]) is
 * never read as an option.
 *
 * opts[i].value is the default as text: a symbol name ("None", "Automatic") or a
 * decimal integer ("0"); NULL names an option whose :> form is normalised but
 * whose value is never dropped.  `tools/check_option_defaults.py` (make
 * check-option-defaults) is the audit that finds a parser needing this. */
typedef struct {
    const char* name;
    const char* value;
} OptDefault;

Expr* options_normalize_call(const Expr* res, const OptDefault* opts, size_t n);

/* options_normalize_call, then the normalised call handed to `self` (the builtin
 * itself, which then parses no default and no :> option).  When there is nothing
 * to normalise, returns NULL with *handled = false and the caller parses `res` as
 * usual.  Otherwise *handled = true and the result is self's answer for the
 * normalised call -- NULL leaves the call unevaluated AS WRITTEN (res is not
 * touched). */
Expr* options_call_normalized(Expr* res, Expr* (*self)(Expr*),
                              const OptDefault* opts, size_t n, bool* handled);

#endif /* MATHILDA_OPTIONS_H */
