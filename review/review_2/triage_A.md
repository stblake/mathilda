# Triage, agent A: crashes from deep or wide input, and the recursion-depth guard

Report: `review/review_2/Mathilda_Bug_Report.md` (written against v0.7081). Each item was
re-run on the main binary at v0.7138, one process per probe, under a 120 s / 4 GB-RSS
watchdog.

| id | status | evidence / reason | commit |
|---|---|---|---|
| C1 | FIXED | v0.7138: 10^4-deep `{…}`, `f[…]`, `!`, and `- ` survived with `$RecursionLimit::reclim`, but 10^6 unary `-` gave SIGSEGV in the parser. Now the parser has a stack probe, and the input is a syntax error: `Expression nested too deeply to parse`. | 099ec7446 |
| C2 | FIXED | v0.7138: `x[[1,…,1]]` with 70 indices hung or gave a bus error, and 200 indices gave a bus error. Root cause: `Expr* args[64]` in the `OP_PART` arm, filled with no bound. It now uses the growing `parse_sequence` (so `x[[1,]]` is `Part[x, 1, Null]`). The same class (a fixed `int64_t[64]` written once per level) was also in `get_tensor_dims` (linalg) and Transpose's dimension probes: Det, Inverse, Eigenvalues and Transpose of `Nest[List, x, 10^5]` smashed the stack. Those are now capped at 64 levels. | 099ec7446 |
| C11 | FIXED | v0.7138: all 9 probes gave SIGSEGV (Hash, Union, Flatten, ToString, `/.`, Simplify, N, Position, Count). Now Hash, Union, Flatten and Reverse give the right answer. ToString, `/.`, Simplify, N, Position and Count either give the right answer or stop cleanly with `General::stack` and answer `$Aborted` (or the failexpr of `TimeConstrained`). Which one depends on the stack the walker needs on the build; none of them crashes. Not fixed: Simplify of the 10^5-deep Sin chain no longer crashes, but it is slow (about 380 s on the loaded machine). That is a speed issue, not a crash. Position no longer needs O(depth²) memory: it asked for about 80 GB. | 099ec7446 |
| §5 item 10 | FIXED | `expr_hash` recursed on every child. It is now iterative, with an explicit heap stack. | 099ec7446 |
| H3 | FIXED | v0.7138: `1*^999999999` computed `10^999999999` inside the parser, before evaluation, so `TimeConstrained` could not reach it. Exact exponents with \|e\| > 10^6 are now left to the evaluator as the same exact value, `Times[1, Power[10, 999999999]]`. Remaining: that `Power` is one long GMP call that `TimeConstrained` can only interrupt at an allocation point. It returns `"tc"`, but after about 60 s on a loaded machine. That cost belongs to Power's size policy (H6, agent B), not to the parser. | 2c90beae1 |
| §5 item 8 | FIXED | Same root cause as H3. Also: reals outside MPFR's exponent range (`1.*^999999999`, `` 1`20*^999999999 ``, `1.5e999999999`) came back as a raw `inf`, and underflows as a flush to zero. They now evaluate as `10.^e` does: `Overflow[]` with `General::ovfl`. | 2c90beae1 |
| §5 item 9 | FIXED | v0.7138: a 401-digit mantissa in `` 1000…0.``10 `` aborted the kernel with "GMP memory exhausted". Cause: `log10(mpfr_get_d(...))` was `inf`, so the digit count was `inf`, and its cast to a bit count was undefined. The logarithm is now taken in MPFR, and `Precision` gives 411. | 2c90beae1 |
| §5 item 15 | FIXED-ALREADY | v0.7138: `StringLength["a\:0000b"]`, `"a\.00b"` and `"a\000b"` are all 3, and `ToCharacterCode["a\:0000b"]` is `{97, 0, 98}`. U+0000 is stored as the overlong pair C0 80 (`src/files.c`, `src/strings/charcode.c`), so the string is not truncated. | — |
| §5 item 2 | INVALID | `guards[256]` cannot overflow. `r->rhs_conds` is a `uint8_t`, clamped to 255 by `symtab_mark_next_rule_rhs_conditions` (`src/symtab.c`). Probe: `ff[x_] := x /; True /; …` with 300 guards, then `Definition[ff]`, printed correctly. | — |

## The design: one depth discipline

`src/stack_guard.{c,h}` bounds the C stack itself. Each walker used to have its own
depth counter, or none.

- **The probe.** `mth_stack_low()` costs two instructions and is true within 1 MB of the
  main thread's lowest stack address. It is inert on other threads.
- **Walkers that can fail.** They fail in their own way: the parser with a syntax error,
  the evaluator with `$RecursionLimit::reclim` and Hold, the printers with `<<...>>` when
  no recovery frame is live.
- **Everything else** uses `MTH_STACK_CHECK()`. This unwinds to the innermost recovery
  frame (top level, `TimeConstrained`, an Integrate probe) with `General::stack`. It
  restores the same state a timeout or a FLINT exception restores.
- **Where the probes sit.** In shared code: `expr_new_function`, the matcher,
  `expr_compare` and the printers. Also in walkers that allocate before they descend.
- **The backstop.** Read-only walkers need no probe. A SIGSEGV or SIGBUS whose fault
  address is in the stack's guard region is taken on an alternate signal stack, and the
  handler turns it into the same unwind. It does this only when the interrupted code is
  not in libc, and only when a frame is live. It resumes through a trampoline and does
  not use a `longjmp`, which keeps macOS's alt-stack state correct.

**Cost.** None measurable. Seven workloads were run against v0.7138: fib, Expand, Sort,
Hash, ToString, Count and ReplaceAll. All were within noise.

**Fuzz.** Every System symbol was applied to `Nest[ff, xx, 10^5]`, `Nest[Sin, yy, 10^5]`,
`Nest[List, zz, 10^5]` and `Nest[#^2 &, ww, 3 10^4]`. Before the change, 55 heads crashed.
After it, the full serial sweep (about 1100 heads in 120 chunks) had no crash.

## Left open

- **An overflow inside libc is not recovered, by design.** A jump out of `malloc` would
  abandon its lock. So a walker that calls `malloc` once per level before it recurses
  still needs an explicit `MTH_STACK_CHECK`. The fuzz found and fixed 9 of these. Others
  may exist outside the probed call shapes, which were one deep argument per head.
- **The probe is main-thread only.** An embedding host that evaluates on another thread
  gets the old, unguarded behaviour.
- **Platform coverage.** The backstop is installed only where `tc_unwind_safe` can read
  the interrupted context (macOS and Linux, on x86-64 and arm64; not arm64e). Windows has
  the probes but no backstop.
