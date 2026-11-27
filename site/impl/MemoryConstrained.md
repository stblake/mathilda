---
source:
  - src/memacct.c
  - src/memacct.h
  - src/compile/compile_emit_ctrl.c
---
**Algorithm.** `builtin_memory_constrained` (`HoldAll`) evaluates only the budget. `mc_parse_budget` accepts a positive machine integer or `Infinity`, and anything else is `MemoryConstrained::ipnfm`, leaving the call unevaluated. `Infinity` simply evaluates `expr`. Otherwise `mc_frame_push` opens a memory frame whose absolute limit is the live byte count at entry plus the budget, and activates accounting (`g_mth_mem_active`). While the frame is open, allocations are charged and frees refunded (`MTH_MEM_CHARGE`/`MTH_MEM_RELEASE`), and large producers call `mth_mem_request` before allocating, so an over-budget buffer is refused before it exists. An overrun trips the outermost frame it breaks (`mc_trip_with`). The evaluator's poll (`cf_poll`) then turns the trip into the ordinary `Abort[]` sentinel, unless an AbortProtect opened inside the frame is still running. When the body returns, the builtin pops the frame (`cf_unwind_to`). If its own frame tripped, it consumes the abort and evaluates `failexpr` (or returns `$Aborted`). If an enclosing frame tripped, the abort is passed outwards.

**Data structures.** One stack of up to 256 `McFrame`s shared with `TimeConstrained` (limit, saved effective limit, deadline, AbortProtect depth at entry, time/spent flags), a global net live-byte counter, and the index of the tripped frame. `Compile[]` lowers the construct natively as `OP_MC_ENTER`/`OP_MC_LEAVE` around the body.

**Complexity / limits.** Accounting is a counter update per allocation, and only while a frame is open. The count is net, so memory freed inside `expr` is not charged. It covers expression nodes, strings, packed and `NDArray` buffers and GMP/MPFR limbs, but not FLINT's internal allocations, worker threads, or allocator overhead. `Abort[]`, Ctrl-C and `Throw` from the body pass through uncaught.
