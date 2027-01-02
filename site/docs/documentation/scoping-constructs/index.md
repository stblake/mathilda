# Scoping Constructs

12 built-in function(s) in this category.

- [`$Context`]($Context.md) — $Context is a string giving the current context. New symbols are created  _(Stable)_
- [`$ContextPath`]($ContextPath.md) — $ContextPath is a list of contexts used (in order) to resolve bare  _(Stable)_
- [`Begin`](Begin.md) — Begin["ctx`"] sets the current context ($Context) to "ctx`", saving  _(Stable)_
- [`BeginPackage`](BeginPackage.md) — BeginPackage["ctx`"] sets the current context to "ctx`" and restricts  _(Stable)_
- [`Block`](Block.md) — Block[{x, y, ...}, expr] evaluates expr with local values for x, y, .... Block[{x = x0, ...}, expr] gives x the value x0 for the duration; Block[{x := x0, ...}, expr] the delayed value x0.  _(Stable)_
- [`Context`](Context.md) — Context[] gives the current context ($Context).  _(Stable)_
- [`End`](End.md) — End[] restores the context that was active before the matching Begin[]  _(Stable)_
- [`EndPackage`](EndPackage.md) — EndPackage[] restores the state saved by BeginPackage and prepends the  _(Stable)_
- [`Module`](Module.md) — Module[{x, y, ...}, expr] specifies that x, y, ... are local variables. Module[{x = x0, ...}, expr] gives x the initial value x0; Module[{x := x0, ...}, expr] the delayed value x0, evaluated at each use (referring to the symbols outside the Module).  _(Stable)_
- [`Temporary`](Temporary.md) — Temporary  _(Stable)_
- [`Unique`](Unique.md) — Unique[x] generates a new symbol x$nnn (numbered by $ModuleNumber); Unique["x"] generates xnnn; Unique[] generates $nnn; Unique[{x, ...}] gives a list of fresh symbols. Each is Temporary and never previously used.  _(Stable)_
- [`With`](With.md) — With[{x = x0, ...}, expr] specifies that x should be replaced by x0 throughout expr.  _(Stable)_
