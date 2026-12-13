/* funcutil.h -- FoldPair(List), FoldWhile(List), BlockMap, SequenceCases,
 * SequencePosition, SequenceReplace and Assert (src/funcutil.c). */
#ifndef FUNCUTIL_H
#define FUNCUTIL_H

#include "expr.h"

Expr* builtin_foldpairlist(Expr* res);
Expr* builtin_foldpair(Expr* res);
Expr* builtin_foldwhile(Expr* res);
Expr* builtin_foldwhilelist(Expr* res);
Expr* builtin_blockmap(Expr* res);
Expr* builtin_sequencecases(Expr* res);
Expr* builtin_sequenceposition(Expr* res);
Expr* builtin_sequencereplace(Expr* res);
Expr* builtin_assert(Expr* res);

/* Registration, attributes and docstrings; called from core_init(). */
void funcutil_init(void);

#endif /* FUNCUTIL_H */
