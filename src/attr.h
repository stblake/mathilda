#ifndef ATTR_H
#define ATTR_H

#include "expr.h"
#include <stdint.h>

// Attribute bitmasks
#define ATTR_NONE           0
#define ATTR_HOLDFIRST      (1 << 0)
#define ATTR_HOLDREST       (1 << 1)
#define ATTR_HOLDALL        (ATTR_HOLDFIRST | ATTR_HOLDREST)
#define ATTR_HOLDALLCOMPLETE (1 << 2)
#define ATTR_FLAT           (1 << 3)
#define ATTR_ORDERLESS      (1 << 4)
#define ATTR_LISTABLE       (1 << 5)
#define ATTR_NUMERICFUNCTION (1 << 6)
#define ATTR_PROTECTED      (1 << 7)
#define ATTR_ONEIDENTITY    (1 << 8)
#define ATTR_NHOLDREST      (1 << 9)
#define ATTR_NHOLDFIRST     (1 << 15)
#define ATTR_NHOLDALL       (ATTR_NHOLDFIRST | ATTR_NHOLDREST)
/* Locked: the symbol's attributes can no longer be changed -- SetAttributes,
 * ClearAttributes, Attributes[s] = ..., Protect, Unprotect, ClearAll, Remove
 * and Block all refuse it (issue #170).  Its values stay assignable when it
 * is not Protected.  Builtins carry it only where the reference does (List,
 * True, False, I, Symbol, Remove, $Version, ...). */
#define ATTR_LOCKED          (1 << 10)
/* ReadProtected: Definition, Information, ?s and ??s show only the symbol's
 * attributes, defaults and options, never its values; evaluation and
 * DownValues[s] etc. are unaffected (issue #170).  Mathilda's own builtins
 * never carry it: their definitions stay readable. */
#define ATTR_READPROTECTED   (1 << 11)
#define ATTR_TEMPORARY       (1 << 12)
#define ATTR_SEQUENCEHOLD    (1 << 13)
#define ATTR_CONSTANT        (1 << 14)

/* Opt in on an argument tag, never on the Listable function itself. */
#define ATTR_UP_BEFORE_THREAD (1u << 16)

#define ATTR_BOOK_RANGES      (1u << 17)
#define ATTR_UP_FOR_DERIVATIVE (1u << 18)

// Get attributes for a given symbol
uint32_t get_attributes(const char* symbol_name);

// Phase 3a: def-threaded fast path -- effective attributes straight from an
// already-resolved SymbolDef, with no symbol-table lookup. Returns ATTR_NONE
// for a NULL def.
struct SymbolDef;
uint32_t get_attributes_def(struct SymbolDef* def);

// Current attributes of `call`'s symbol head (ATTR_NONE for a non-symbol
// head), read through the def cached on the head node.
uint32_t call_head_attributes(Expr* call);

// Set attributes for a given symbol
void set_attributes(const char* symbol_name, uint32_t attrs);

// Attributes[s] = spec: set exactly the attributes named by spec (a name or a
// List of names). False (nothing changed) when a name is not an attribute.
bool attr_assign(const char* symbol_name, Expr* spec);

// The attributes of a symbol as a List of their names, and one attribute by
// name (ATTR_NONE when there is no such attribute).
Expr* attr_list_of(const char* symbol_name);
uint32_t attr_from_name(const char* name);

// Built-in functions
Expr* builtin_attributes(Expr* res);
Expr* builtin_set_attributes(Expr* res);
Expr* builtin_clear_attributes(Expr* res);

// Initialize attributes
void attr_init(void);

// Give the reference's Locked System symbols (List, True, $Version, ...)
// ATTR_LOCKED; called by core_init after every builtin is registered.
void attr_seed_locked(void);

/* Record an attribute change of one symbol from `before` to `after`.  The
 * matcher's pattern-property table (expr.h) caches answers that depend on the
 * Orderless and Flat bits of heads inside a pattern; a change of either bit
 * advances its epoch, which invalidates every entry.  Every writer of a
 * SymbolDef's attributes after startup calls this (the C-side registrations
 * in the *_init functions run before any pattern is matched). */
static inline void attr_note_change(uint32_t before, uint32_t after) {
    if ((before ^ after) & (ATTR_ORDERLESS | ATTR_FLAT)) g_pp_attr_epoch++;
}

#endif // ATTR_H
