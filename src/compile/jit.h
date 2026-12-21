/* jit.h -- compile user definitions on use (see jit.c). */
#ifndef MATHILDA_JIT_H
#define MATHILDA_JIT_H

#include "../expr.h"
#include "../symtab.h"

/* `call` is f[a1, ..., an] about to be rewritten by `rule`, f[x1_, ..., xn_]
 * := body (distinct names, plain blanks).  When the arguments are machine
 * numbers or machine arrays and the body compiles, the compiled body's value;
 * NULL otherwise, and the caller applies the rule as usual.  The answer never
 * differs from the rule's: anything the compiled program cannot reproduce
 * exactly (an overflow, a failed Part, a type it did not expect) declines. */
Expr* jit_try_rule(SymbolDef* def, Rule* rule, Expr* call);

/* Can jit_try_rule compile this rule's shape at all: f[...] with every
 * argument x_ or a flat list {x1_, ..., xk_}, all names distinct, and no
 * guard? */
bool jit_rule_shape(const Rule* rule, const SymbolDef* def);

/* Free what the JIT keeps for this rule (Rule.jit): every path that frees a
 * Rule calls it first.  A NULL Rule.jit, or one owned by another rule, is a
 * no-op. */
void jit_rule_release(Rule* r);

/* Counters for tests: calls run compiled, compiles that succeeded, compiles
 * that bailed. */
void jit_stats(long* runs, long* compiled, long* bailed);

/* Registers Internal`JitStats. */
void jit_init(void);

#endif
