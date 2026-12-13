/* stringtemplate.h -- StringTemplate / TemplateApply / TextString /
 * PrintableASCIIQ (src/strings/stringtemplate.c). */
#ifndef STRINGTEMPLATE_H
#define STRINGTEMPLATE_H

#include "expr.h"
#include <stddef.h>

Expr* builtin_stringtemplate(Expr* res);
Expr* builtin_templateapply(Expr* res);
Expr* builtin_textstring(Expr* res);
Expr* builtin_printableasciiq(Expr* res);

/* StringTemplate[s][args...] -- the evaluator calls this for a composite head
 * StringTemplate[s]; NULL leaves the application unevaluated. */
Expr* stringtemplate_apply(const Expr* head, Expr** args, size_t nargs);

void stringtemplate_init(void);

#endif /* STRINGTEMPLATE_H */
