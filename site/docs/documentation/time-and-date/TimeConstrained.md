# TimeConstrained

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TimeConstrained[expr, t]`**

evaluates expr, stopping after t seconds.

**`TimeConstrained[expr, t, failexpr]`**

returns failexpr if the time constraint is not met.

**`TimeConstrained[expr, Infinity]`**

imposes no time constraint.

<details>
<summary>Notes</summary>

TimeConstrained generates an interrupt to abort the evaluation of expr if the evaluation is not completed within the specified time. TimeConstrained evaluates failexpr only if the evaluation is aborted. TimeConstrained returns $Aborted if the evaluation is aborted and no failexpr is specified. TimeConstrained may give different results on different occasions within a single session, for example as a result of different conditions of internal system caches. TimeConstrained takes account only of CPU time spent inside the main Mathilda kernel process; it does not include additional threads or processes.

</details>

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= TimeConstrained[2 + 2, 1, Print["never printed"]; -1]
Out[1]= 4

In[2]:= TimeConstrained[While[True], 0.2, "timed out"]
Out[2]= "timed out"

In[3]:= TimeConstrained[Print["not run"], 0]
Out[3]= $Aborted

In[4]:= TimeConstrained[{TimeConstrained[While[True], 0.1, "inner"], 7}, 5]
Out[4]= {"inner", 7}

In[5]:= AbsoluteTiming[TimeConstrained[Pause[3], 0.3]]
Out[5]= {0.301529, $Aborted}
```

### Applications (10)

A body that finishes inside its budget returns its value unchanged

```mathematica
In[6]:= TimeConstrained[Integrate[x^2 Exp[x], x], 10]
Out[6]= E^x (2 - 2 x + x^2)
```

An over-budget body is aborted, even inside an auto-compiled loop

```mathematica
In[7]:= TimeConstrained[Do[Sin[1.0], {10^9}], 0.5]
Out[7]= $Aborted
```

The three-argument form returns failexpr on timeout

```mathematica
In[8]:= TimeConstrained[While[True], 0.2, "timed out"]
Out[8]= "timed out"
```

Failexpr is held and evaluated only if the body is aborted

```mathematica
In[9]:= TimeConstrained[2 + 2, 1, Print["never printed"]; -1]
Out[9]= 4
```

Only the budget is evaluated up front, so it can be any expression

```mathematica
In[10]:= t = 0.1; TimeConstrained[While[True], 2 t, {"budget", 2 t}]
Out[10]= {"budget", 0.2}
```

An Infinity budget imposes no limit

```mathematica
In[11]:= TimeConstrained[FactorInteger[2^64 + 1], Infinity]
Out[11]= {{274177, 1}, {67280421310721, 1}}
```

A non-positive budget aborts at once, without evaluating the body

```mathematica
In[12]:= TimeConstrained[Print["not run"], 0]
Out[12]= $Aborted
```

Nesting clamps: the 30 s inner budget is cut to the outer 0.3 s

```mathematica
In[13]:= {t1, r} = AbsoluteTiming[TimeConstrained[TimeConstrained[While[True], 30, "inner"], 0.3, "outer"]]; {r, t1 < 1}
Out[13]= {"outer", True}
```

An inner timeout is local; the outer computation carries on

```mathematica
In[14]:= TimeConstrained[{TimeConstrained[While[True], 0.1, "inner"], 7}, 5]
Out[14]= {"inner", 7}
```

A budget that is not a number is left unevaluated

```mathematica
In[15]:= TimeConstrained[x^2, a]
Out[15]= TimeConstrained[x^2, a]
```

## Implementation notes

**Algorithm.** `builtin_time_constrained` implements `TimeConstrained[expr, t]`
and `TimeConstrained[expr, t, failexpr]` under `HoldAll`. Only `t` is evaluated
up front. `tc_parse_time` accepts Integer, Real, BigInt, `Rational`, and
`Infinity`/`DirectedInfinity[1]`; anything else leaves the call unevaluated.
`Infinity` evaluates the body unconstrained. A non-positive or NaN budget aborts
immediately, returning `failexpr` or `$Aborted`, and a runaway budget is clamped
to 2147483 s.

For a finite budget two layers are armed:

1. **Async layer (POSIX only).** A `SIGPROF` handler (`tc_sigprof_handler`) and
   an `ITIMER_PROF` timer. The timer is read with `getitimer` first, and the
   armed value is `min(t, outer remaining)`, so nesting **clamps** rather than
   refunds.
2. **Cooperative wall-clock layer.** A deadline `tc_deadline_sec`, computed from
   `mth_mono_seconds` and min'd with any enclosing deadline. The evaluator checks
   it each rewrite step through `tc_check_deadline`, and heavy C kernels such as
   CAD poll the non-jumping `tc_deadline_passed` and decline cleanly. This layer
   is the backstop on WSL 1 and the only layer on native Windows.

The body runs in `tc_run_guarded`, which holds the `sigsetjmp` landing pad
(`TC_SETJMP`, plain `setjmp` on MinGW). The jump is not always immediate. While
a GMP or FLINT allocation is in flight (`tc_gmp_alloc_busy`), or inside a heavy
method's `tc_async_defer_push` region, the handler only flags the timeout. The
jump is then taken at the next safe point (`tc_alloc_safepoint`, or the
per-step check), and only on the main thread, never from a worker. On unwind,
`tc_run_guarded` resets the Orderless sort memo, drains `Block` frames, and
restores the async-defer count, the `Quiet` and `Solve::ifun` suppression depths,
and every counter registered with `tc_register_unwind_counter`. The caller
restores the recursion depth, disarms its timer, and reinstalls the outer timer
**charged** for the CPU time consumed (at least 1 µs, so an exhausted outer
budget aborts at its next step). It also restores the previous handler, the
`jmp_buf` and the deadline state. Finally it returns `failexpr`, evaluated
afterward with a fresh budget, or `$Aborted`.

**Data structures.** The state is a process-global `tc_jmp_env` plus
`sig_atomic_t` flags (`tc_timed_out`, `tc_gmp_alloc_busy`, `tc_async_deferred`)
and the cooperative deadline pair. Each call saves these on the C stack, so
nested calls compose. The unwind-counter registry is a fixed array of at most 32
`int*`. GMP and FLINT memory functions are replaced at startup by
`tc_install_alloc_guard` so that allocator calls are bracketed.

**Complexity / limits.** The overhead is a few system calls per call plus one
monotonic-clock read per rewrite step while a budget is active. On POSIX the
budget measures CPU time (`ITIMER_PROF`), not wall-clock time. On Windows it is
cooperative only: a single long C builtin that never returns to the evaluator or
polls the deadline runs to completion. On the timeout path the abandoned
partial tree is leaked, an inherent consequence of `siglongjmp`. Bounded
allocations made during a deferred jump leak the same way.

- `HoldAll`, `Protected`.
- Returns the value of `expr` if it completes within `t` seconds of elapsed (wall-clock) time, as in the reference.
- **The wake-up signal and threads** (v0.7030). The POSIX backstop is a `SIGPROF` from `ITIMER_PROF`, which is process-directed: Linux delivers it to any thread that does not block it, including OpenBLAS or FLINT pool threads created at library load. Only the thread that owns the evaluation records the timeout or takes the jump. On any other thread the handler only asks for another wake-up a millisecond of CPU later. Once installed, the handler stays installed: an external profiler's handler is put back when the call returns, but `SIG_DFL` never is. Restoring the default left a window in which a timer re-armed on another thread expired under the default action and killed the process (`groebner_methods_tests` on Linux CI). The `NDArray` element-wise workers now start with every signal blocked and defer the asynchronous unwind while they run, like every other worker pool.
- Returns `$Aborted` if the budget is exhausted and no `failexpr` is provided.
- Returns the (then-evaluated) value of `failexpr` if the budget is exhausted and the three-argument form is used. `failexpr` is **not** evaluated when the body completes in time.
- `TimeConstrained[expr, Infinity]` imposes no time constraint.
- **The timeout is the ordinary `Abort[]`** (v0.6623). It does not jump. When the deadline passes, the
  TimeConstrained's frame on the constraint stack (`src/memacct.h`, shared with `MemoryConstrained`) is
  *tripped*. The evaluator's poll then turns the trip into the `Abort[]` sentinel, every frame between it and
  the TimeConstrained leaves through its own cleanup, and the TimeConstrained consumes the abort and returns
  `failexpr`. This matches the reference:
  - nested budgets: the outermost expired one answers;
  - an `AbortProtect` *inside* the body runs to completion first, while one enclosing the TimeConstrained
    does not stop it;
  - `CheckAbort` runs its `failexpr`, then (under the default `PropagateAborts -> Automatic`) the timeout
    goes on. With `PropagateAborts -> False` it is absorbed, and that frame never fires again;
  - `Catch` and `Check` do not stop it;
  - a timeout during a lazily loaded package's `Get` puts `$Context` / `$ContextPath` back.
- **What changed.** Before, the cooperative check `siglongjmp`'d out of the evaluation, skipping every C
  frame in between. That leaked whatever those frames held, and it bypassed `CheckAbort` and `AbortProtect`.
  Now:
  - `TimeConstrained[While[True], 0.3]` leaks nothing under valgrind.
  - The jump is only the backstop. It is taken when a computation that reaches no evaluator step (a pure C
    loop), or that ignores the `Abort[]` it gets back, still runs `TC_ASYNC_GRACE_US` (50 ms CPU) after the
    deadline, and never while an `AbortProtect` inside the body runs. That path alone can still leak.
  - A kernel that declines on the deadline must not fall back to a slower path: the MPFR `Det` /
    `LUDecomposition` / `LinearSolve` callers now stop there.
  - Messages from a computation that is being aborted are dropped by the funnel, as they already were for
    Ctrl-C, so a C loop that took the `Abort[]` as data cannot make an enclosing `Check` fire.
- **A FLINT exception aborts like a timeout** (v0.6090).
  - **What happens.** FLINT reports an internal error (for example `qqbar_pow_fmpq: division by zero`) through
    `flint_throw`, whose default is `abort()`. Mathilda installs a handler (`tc_flint_throw`, `src/core.c`) that
    unwinds to the innermost recovery point instead and reports `FLINT::exc`, honouring the `Quiet` in force where
    FLINT threw. `Check` sees the message.
  - **Inside `TimeConstrained`:** the body is abandoned and the call returns `failexpr` or `$Aborted`.
  - **Outside it:** every top-level evaluation runs under a fault-only recovery point (`tc_evaluate_fault_guarded`;
    no signal-mask save, no measurable cost), so the input evaluates to `$Aborted` and the kernel carries on.
  - **In heavy methods:** `Integrate`'s Trager and ParallelMixedTower method stages evaluate under their own recovery
    point, so a fault there is a decline and the cascade continues.
  - **Where it cannot apply:** off the main thread there is no recovery point, and FLINT's default applies.
- Zero, negative, or non-numeric (NaN) time budgets abort immediately without evaluating `expr`; the abort path still produces `$Aborted` (or `failexpr` for the 3-argument form).
- **The budget is elapsed time** (v0.463): the deadline is one `CLOCK_MONOTONIC` instant, `now + t`. Two layers enforce it. (1) A cooperative check once per evaluator rewrite step, at heavy-kernel loop heads (`tc_deadline_passed`), and in `Pause`, which sleeps no further than the deadline. (2) On POSIX, an `ITIMER_PROF`/`SIGPROF` timer that preempts a long C builtin which never returns to the evaluator. That timer counts process CPU time summed over threads, so it serves only as a *wake-up*: its handler compares the monotonic clock with the deadline and, when woken early (N busy threads accrue CPU N times faster than wall time), re-arms for the remainder. Threaded `FactorInteger` regions (QS, ECM, p±1, BlakeRationalBaseDescent) poll the deadline from their workers — GMP-ECM through its `stop_asap` hook — and the main thread takes the timeout as the region ends.
- Before v0.463 the CPU timer *was* the budget. Threaded ECM/QS runs therefore aborted 10–16× early in elapsed time: `TimeConstrained[FactorInteger`ECM[NextPrime[3 10^29] NextPrime[7 10^29]], 3]` gave `$Aborted` after 0.3 s. Time spent idle was not charged either: `TimeConstrained[Pause[5], 1]` slept the full 5 s and returned `Null`. Both now stop at the budget.
- **The timeout is taken at a safe point** (v0.592). At the deadline the `SIGPROF` handler only records the timeout and gives the computation 50 ms of CPU to reach the evaluator's next rewrite-step check or a guarded GMP allocation, and the jump happens there. When that grace runs out (a long C loop), the handler reads the interrupted PC and frame-pointer chain and unwinds only once no frame lies in the allocator, the C library or pthread, retrying every millisecond until then (`src/tc_unwind_safe.c`; macOS and Linux on x86-64 and arm64). An asynchronous jump out of `malloc` leaves the allocator's lock held, and the next allocation then traps the process.
- On hosts whose `ITIMER_PROF` is unreliable (notably WSL 1, which under-counts CPU time and delivers `SIGPROF` late), and always on native Windows, which has no `SIGPROF`, the cooperative layer alone enforces the deadline between rewrite steps. A single long-running C builtin that neither returns nor polls is the one case it cannot interrupt.
- **Internal budgets use CPU time** (`Internal`CPUTimeConstrained[expr, t, failexpr]`). The kernel's
  own bounds on its sub-steps -- every budget of the `Integrate` cascade (`TimeConstraint`, the per-stage
  `$TragerCascadeBudget` / `$BronsteinCascadeBudget` / `$GeneralisedGoursatCascadeBudget` /
  `Integrate`$RischEarlyBudget` / `Integrate`$ExpRewriteBudget`, DerivativeDivides' per-candidate and
  per-stage budgets, the ParallelMixed / ParallelMixedSpecial / Roach / Trager / Bronstein / GeneralisedGoursat /
  GRTable package budgets), FunctionExpand's naming probes, and `Simplify`'s `TimeConstraint` -- decide
  which answer comes back, so they are measured in process CPU seconds (`mth_cpu_seconds`, `src/mtime.c`):
  `clock_gettime(CLOCK_PROCESS_CPUTIME_ID)` on POSIX, `GetProcessTimes` on Windows. Measured in elapsed time
  they made answers depend on machine load: `Integrate[1/Sqrt[x^3 + 1], x]` gave
  `x Hypergeometric2F1[1/2, 1/3, 4/3, -x^3]` or a 120-leaf `EllipticF` form depending on how many other
  processes were running. Process CPU, not thread CPU: the parallel kernels are fork-join, so the work of
  the workers is the budgeted computation's work. `Internal`CPUTimeConstrained` is `TimeConstrained` in
  every other respect -- one constraint-frame stack, nesting that clamps (an inner CPU budget cannot outlast
  an enclosing elapsed one, nor the reverse; the first budget to run out answers), `AbortProtect`,
  `CheckAbort`, the `SIGPROF` backstop (`ITIMER_PROF` counts exactly process CPU). A sleep costs no CPU,
  so `Internal`CPUTimeConstrained[Pause[5], 1]` completes. User-facing `TimeConstrained` stays elapsed time.
- May give different results on different occasions within a single session, for example as a result of different conditions of internal system caches.
- Nested `TimeConstrained` calls compose: each call saves and restores the previous `SIGPROF` handler, the timer, and the deadline state, so an inner abort does not disturb an outer time budget.
- A timeout restores the **context state**: the `Begin`/`BeginPackage` stack and the values of `$Context` and `$ContextPath` go back to what they were when the body started (v0.6501).
  - Before this, a timeout that landed while a package was being read (Integrate's lazily loaded Roach engine, for example) left the session in `Roach`Private`` with `$ContextPath = {"System`"}`. Every later bare symbol then resolved to a new private symbol, so a script's own variables read back unevaluated.
  - A body that *completes* keeps its context changes, so `TimeConstrained[Begin["X`"], 1]` leaves `X`` current.
- A timeout also restores every C nesting counter a subsystem has registered with `tc_register_unwind_counter` (v0.451) — the unwind skips their decrements, and a counter left raised changes behaviour for the rest of the session (one aborted nested `DSolve` used to leave `DSolve`'s recursion depth at 2, disabling its top-level-only methods and its failure memo).
  - v0.6937 registered six more, each found leaking by benchmark 267's batched `Simplify` runs: the Times trig canonicaliser's suppress counter (left raised, `Cos[x] Sec[x]` stayed unevaluated for the rest of the session), `Simplify`'s Log-fusion and sign-bridge guards, the matcher's recursion depth (each backstop unwind out of a match added its skipped frames, until matching failed everywhere at `$RecursionLimit`), `Trace`'s suppression, and `Factor`'s heuristic and split depths.
- **Nesting CLAMPS, it does not refund** (v0.253). An inner budget can only ever *shorten* the enclosing one: the inner deadline is `min(now + inner, outer deadline)`, and since the outer's deadline is an absolute instant, the time the inner call spent is charged to it automatically (the outer timer is re-armed for `outer deadline − now` on exit). So `TimeConstrained[expr, t]` is an upper bound on the whole call, however many nested budgets `expr` enters. A shorter inner budget still wins, and a computation that fits inside its budget is unaffected. Before this, both layers lifted the caller's deadline merely by entering an inner scope — the `ITIMER_PROF` layer reinstalled the outer timer at the value it held when the inner call *started*, and the cooperative layer set an inner absolute deadline that could be later than the outer's — so `TimeConstrained[TimeConstrained[<long loop>, 30], 3]` ran the loop to completion in 24.5 s. Since `Integrate`, `Simplify`, `NIntegrate` and `DSolve` all bound their own sub-steps this way, no budget was an upper bound in practice.
- **Loops that never reach an evaluator step** (2027-01-02). A loop that runs one compiled program per
  element (`Table`, `Array`, `Map` over a packed list, the compiled `Sum` / `Product`), `NIntegrate`'s
  compiled sampler, a compiled loop in the VM, the MPFR Bessel series, and the arb precision ladders used to
  ignore the deadline until the backstop unwound them, leaking their result buffers (80 MB per timeout for
  `Table[BesselJ[0.3 + 0.1 k, 1.5 + k], {k, 10^7}]`). They now poll and stop through their cleanup:
  - the per-element loops ask `AUTOCOMPILE_STOP_DUE()` (`src/compile/autocompile.h`), a countdown whose
    stride adapts to the element cost so a poll falls about every millisecond; the VM's back-edge poll
    adapts the same way (a fixed stride of 1024 left a loop of 2 ms iterations unpolled for 2 s);
  - the MPFR Bessel evaluators (`src/special_functions/bessel.c`) and the machine-precision arb ladders
    (`src/flint_num_bridge.c`) run abort-protected and poll between steps, so a `Table` or compiled loop
    calling them is never unwound with its buffers. Since 2027-01-02 that covers every ladder of the bridge,
    not only `nb_eval_ex` and the Bessel / PolyLog / Gamma / Hardy-Z ones: the zeta jet (`Derivative[n][Zeta]`),
    `StieltjesGamma`, the Dirichlet L-functions, the incomplete elliptic integrals, the Weierstrass lattice
    and invariants, `Hypergeometric2F1` and the perturbed `MeijerG` ladder
    (`Table[Derivative[2][Zeta][0.5 + (1.*^6 + k) I], {k, 10^6}]` lost 0.43 MB over three timeouts). The
    price is the 3f134d577 trade: one machine-precision arb call is not interrupted, so a long one holds a
    timeout for its length (`Derivative[2][Zeta][0.5 + 1.*^7 I]` is one 2.6 s call);
  - the MPFR zeta (Euler–Maclaurin) and PolyLog kernels likewise run abort-protected and poll per term
    (2027-01-02): `Table[Zeta[0.5 + (10.^5 + k) I, 0.3], {k, 10^7}]` leaked 240 MB over three 0.2 s
    timeouts and `Table[PolyLog[-200.3, 0.999 - k*1.*^-9], {k, 10^7}]` 160 MB; both now nothing;
  - a buffer map -- the ND element-wise kernel of a special function over a packed list or `NDArray`, and
    the parallel loop of a compiled function over an array -- polls between blocks of each thread's range
    (2027-01-02; `nd_parallel_for_stop` in `src/ndarray.c`, the block size adapted so a poll falls about
    every 0.5 ms of a thread's work). `TimeConstrained[BesselJ[0.3, v], 0.2]` over `3*10^7` reals returned
    after the whole map, 1.4 s (a `CompiledFunction` over `v` 1.7 s); now after ~0.2 s, with every buffer
    freed and the answer `$Aborted` -- a stopped map never degrades to the per-element path. No cost to
    the normal path (measured: `Sin`, `Exp`, `ArcTan` over 10⁷ and `BesselJ` over 9*10⁴, threaded and
    single-threaded, within noise);
  - an arbitrary-precision arb call is left unprotected on purpose: one call can run for tens of seconds
    (`N[GegenbauerC[10^5 + 1/3, 1/7, 3/10], 300]` is one 25 s call), and protected, a 0.2 s budget would
    wait for it. A timeout inside such a call still leaks its temporaries (~2 MB for
    `N[BesselJ[1/3 + I, 100 + I], 20000]`).
- A timeout is normally a cooperative `Abort[]`: the evaluator's poll raises it and every frame unwinds through its own cleanup, so nothing is leaked. The `siglongjmp` backstop is taken only when the computation reaches no poll for 50 ms of CPU past the deadline; it skips every C frame in between, and the values those frames held (FLINT temporaries, kernel buffers, in-flight expressions; ~0.2–1 MB for a timed-out `Integrate`) are not reclaimed. C kernels that loop over library calls therefore poll `tc_deadline_passed()` between calls and decline through their cleanup instead: the number-field builder behind `PolynomialRemainder`/`Together` over algebraic constants (`flint_qqbar_alg_field_new`, and its precision escalation) and the multi-modular solver of the `ffield` library (`ff_mm_solve`) do -- a sweep of `Internal`CPUTimeConstrained[Integrate[(1 + x^2)^(1/3)/(x^2 - 1), x], t]` over t = 3 … 11 s leaked 0.4–1 MB at every t before and nothing after. A single library call that runs for seconds (a large `fmpz_poly_factor`, an LLL reduction) cannot poll, and is still unwound by the backstop.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [$Aborted](../../control-flow/$Aborted/), [MemoryConstrained](../../control-flow/MemoryConstrained/), [AbortProtect](../../control-flow/AbortProtect/), [CheckAbort](../../control-flow/CheckAbort/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/time-and-date.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/time-and-date.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)

## Notes & additional examples

### Notes

- `TimeConstrained[expr, t]` returns the value of `expr` if it finishes within `t` seconds, and `$Aborted` otherwise. `TimeConstrained[expr, t, failexpr]` returns `failexpr` instead, evaluated after the timeout with a fresh budget.
- Attributes `HoldAll`, `Protected`. Only `t` is evaluated up front. It may be an Integer, a Real, a big integer, a Rational or `Infinity`. Zero, negative and NaN budgets abort immediately. Budgets are capped near 2147483 s.
- On POSIX the budget is CPU time, measured with `ITIMER_PROF`/`SIGPROF`. This interrupts even a long-running C builtin or compiled loop. A cooperative wall-clock deadline is also polled at every evaluator step and by heavy kernels such as CAD, as a backstop on hosts with unreliable profiling timers (WSL 1). Native Windows has only the cooperative layer, so a single long C builtin there runs to completion before the deadline is noticed.
- Nesting clamps and never refunds (v0.253). An inner budget is `min(inner, outer remaining)`, and its CPU time is charged to the outer budget, so `TimeConstrained[expr, t]` bounds the whole call however many budgets `Integrate`, `Simplify`, `DSolve` or `NIntegrate` open inside it. When the clamped inner budget is what fires, the inner `failexpr` is the value you see.
- After a timeout the kernel restores the evaluator recursion depth, `Block` frames, message-suppression depth and every C counter registered with `tc_register_unwind_counter` (v0.451). An aborted call therefore cannot disable later behaviour in the session.
- The abort unwinds with `siglongjmp`, so expression nodes built by the abandoned computation are leaked by design. Results may differ between runs because the cut-off point depends on load and on cache state.
- See also: `AbsoluteTiming`, `Timing`, `Check`, `Quiet`.
