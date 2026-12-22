/*
 * sym_intern.h
 *
 * Global string interner for symbol names. Returns a stable, canonical
 * pointer for each unique name string -- two symbol expressions with
 * the same name share the same `const char*`, so identity tests reduce
 * to pointer equality.
 *
 * Lifetime: an interned pointer is valid until intern_clear() is called
 * (typically at program shutdown). The interner owns the string
 * memory; callers must NOT free returned pointers.
 *
 * The interner lazily initializes on the first call to intern_symbol(),
 * so it is safe to call before any explicit init step.
 */

#ifndef SYM_INTERN_H
#define SYM_INTERN_H

#ifdef __cplusplus
extern "C" {
#endif

/* Return a canonical, table-owned pointer for `name`. Equal name strings
 * always return the same pointer. NULL input returns NULL. */
const char* intern_symbol(const char* name);

/* Flag every name interned so far as a System symbol. Called once, after all
 * System symbols have been interned (end of the kernel's C-side init) and
 * before any user/package source is parsed. Names interned afterwards (a
 * package's private symbols, user identifiers) are NOT flagged. */
void intern_mark_all_system(void);

/* Create `name` as a System symbol, as an explicit System`name spelling
 * does: a name written with a context is created in that context, so
 * System`MyTint is a System` symbol, visible from every package (issue #201).
 * Only a name not yet interned is flagged: an existing one (a kernel name, or
 * a Global` symbol the user has already written) shares the bare key and is
 * left as it is.  Unlike the kernel-init flag, this one is trusted whatever
 * the spelling (System`myTint is System` too): see intern_is_explicit_system. */
void intern_mark_system(const char* name);
/* True for a name flagged by intern_mark_system (and not by kernel init). */
int intern_is_explicit_system(const char* name);

/* Kernel-module scope.  While at least one push is outstanding, a symbol that
 * gains its first definition (DownValue, OwnValue, attribute, ...) is flagged
 * System when it is spelled like a System name (a leading capital or `$`).
 * mathilda_load_module brackets every internal .m load with it, so a head the
 * bootstrap defines (DiracDelta in distributions.m) is System`, while a
 * module's lowercase pattern variables, and symbols the user defines between
 * loads, are not. */
void intern_system_scope_push(void);
void intern_system_scope_pop(void);
/* Non-zero while a kernel module is loading (intern_system_scope_push). */
int  intern_system_scope_depth(void);
/* The counter itself, for tc_register_unwind_counter (core.c). */
int* intern_system_scope_counter(void);

/* True if `name` was flagged by intern_mark_all_system() or
 * intern_mark_system() -- i.e. it is a System symbol. The context resolver uses this to resolve such a
 * bare name to System` instead of qualifying it into the current context,
 * even when the symbol has no SymbolDef yet (pure structural heads and
 * constants like List, Rule, Automatic, Infinity are created lazily). */
int intern_is_system(const char* name);
/* Mathilda-only kernel names (no counterpart among the reference System names)
 * live in the Mathilda` context: flagged by intern_mark_mathilda, they resolve
 * bare only while Mathilda` is current or on $ContextPath -- so a package,
 * whose BeginPackage path is {ctx`, System`}, gets its own symbol of that name. */
int intern_is_mathilda(const char* name);
void intern_mark_mathilda(const char* name);

/* Free every interned string and clear the table. Any previously-returned
 * pointer becomes invalid. Intended for end-of-program cleanup. */
void intern_clear(void);

#ifdef __cplusplus
}
#endif

#endif /* SYM_INTERN_H */
