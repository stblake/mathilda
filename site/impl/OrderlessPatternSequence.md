---
source: src/match.c
---
**What it is.** `OrderlessPatternSequence[p1, ..., pm]` is a pattern object without a C handler. It matches a run of arguments that, in some order, match p1 to pm.

**What reads it.** When `match_args_internal` in `match.c` meets it, it determines how many arguments the patterns can take together and tries runs of these lengths, starting at the current argument. For each run `ops_assign` looks for an assignment of arguments to patterns: it takes the patterns in turn, gives each one an argument, or several for a sequence pattern, that has not been used, and goes back when a later pattern finds none. When all arguments of the run are used, the match continues with the patterns behind the object. If that fails, the next assignment is tried. A name given to the whole object is bound to the arguments in their original order.

**Limits.** For m patterns there can be m! assignments, so the cost grows very fast when the patterns are general, as with several blanks. Literal patterns fail early and are cheap. Attributes: `Protected`.
