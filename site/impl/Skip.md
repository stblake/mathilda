---
source:
  - src/io/read.c
---
**Algorithm.** `builtin_skip` builds a `Read[src, type, opts...]` call from its arguments (any trailing options pass through) and calls `builtin_read` on it up to `n` times (default 1), discarding each result. It stops early and returns `EndOfFile` or `$Failed` when `Read` does; otherwise it returns `Null`. A bignum count reads until the end; a negative count, or a call `Read` rejects, leaves `Skip` unevaluated.

**Data structures.** No state of its own: it advances the same `Stream` read position that `Read` uses.

**Complexity / limits.** n reads, each the cost of one `Read` of that type. Because it delegates to `Read`, it accepts every type `Read` does (`Number`, `Word`, `Record`, `Character`, `String`, `Expression`, ...) and the same separator options.
