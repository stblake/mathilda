---
source: src/core.c
---
**Algorithm.** `builtin_machineintegerq` returns `True` if its argument has the node type
`EXPR_INTEGER`, a signed 64-bit integer, and `False` for every other type. The value is not
examined. This is enough because integers have one representation each: arithmetic that
overflows produces an `EXPR_BIGINT` held by GMP, and `expr_bigint_normalize` turns a GMP
result that fits in 64 bits back into an `EXPR_INTEGER`.

**Complexity / limits.** Constant time. The limit is 64 bits on every platform, since the
payload is an `int64_t` and not a `long`. A call without exactly one argument stays
unevaluated. Attribute: `Protected`.
