# Compile[] and auto-compilation: efficiency review (2026-12)

Scope: the bytecode compiler and VM (`src/compile/`, ~22k lines), the
auto-compilation adapter (`src/compile/autocompile.c`), the DownValue JIT
(`src/compile/jit.c`) and the double-stack loop fast path (`src/numloop.c`), at
v0.7621. Native code generation was ruled out for this round (user decision); the
question is how far the bytecode design can be pushed.

Method: four read-only reviews (VM, front end + optimiser, arrays, auto-compilation),
a disassembly of `compile_vm.o` (gcc-16 `-O3`, x86-64), and a measured benchmark,
`docs/design/compile_review/bench.m` (run with `./Mathilda -file`), with native C
references in `bench_ref.c`. Every correctness claim from the reviews was
reproduced against the binary before being acted on; two did not reproduce and are
listed as such.

## Headline

**The VM is not the problem.** It dispatches at ~1.5–2.5 ns per instruction
(computed goto, inline-immediate forms, no per-op polling, stack frames for normal
programs) and sits 2.6–4.7× behind native C on scalar loops. **The losses that
matter are cliffs** — code that silently leaves the compiled path, or pays a boxing
tax at the boundary — and they cost 30–300×. The phases below are ordered by that.

## Baseline (v0.7621, ns per iteration or element, median of 5 warm runs)

| case | ns | reference |
|---|---|---|
| `Do[s = s + Sin[i 0.001], {i,10^6}]` (numloop) | 19.2 | |
| `Do[s += Sin[i 0.001], {i,10^6}]` | **1250** | same body, `+=` spelling |
| compiled `Table[i 0.5, {i,n}]` returned, 10⁶ | **98.8** /el | `ConstantArray` 0.3 |
| compiled Part-assignment build returned | **109** /el | |
| compiled `Table` returned, 2·10⁶ | **438** /el | over a 10⁶ cap → interpreter |
| Collatz with an uninitialised `Module` local | **166 µs** /k | body never compiles |
| `Table[Sin[i 1.*^-6]^2, {i,10^6}]` (integer iterator) | **924** | real-iterator form 20.6 |
| `CompiledFunction` called inside `Compile` | **1305** | callee not lowered → whole body bails |
| top-level read-only Part loop | **1201** | compiled 22.7 |
| `Compile[…, Total[w^2 + Sin[w]]]` (fused) | 6.3 | interpreter 4.8 |
| compiled `s += i 1.0001 - s 0.5` | 13.4 | C 2.85 |
| compiled `s += Sin[i .001] Cos[i .002]` | 32.8 | C 12.5 |
| `cf[1.5]` from the evaluator | 148 /call | |

## Findings

### Phase 1 — cliffs and the boundary

1. **`+=` in a top-level loop is never fast** (`src/numloop.c`). numloop's statement
   builder recognises `Set` only, so the idiomatic spelling is 65× slower.
2. **Array results are boxed and re-packed** (`compiled_function.c`, result path):
   `ndarray_to_nested_list` allocates one `Expr` per element, then the packer
   sniffs it back. ~75% of a compiled array-producing call. Plus a 10⁶ size cap
   on compiled `Table`.
3. **Uninitialised `Module` locals** (`compile_locals.c`, `note_type`): a type
   conflict marks the scan bad instead of joining, and only `Set` is scanned.
   `CompileDiagnostics` then blames a neighbouring head.
4. **Integer-iterator `Table` with an inexact body** (`table.c`): auto-compilation
   is gated on a machine-real iterator, so the commonest numeric `Table` spelling
   is never compiled.
5. **A `CompiledFunction` held in a global symbol is not inlined** inside
   `Compile`, although callee inlining exists.
6. **A read-only Part loop at top level** falls to the interpreter (numloop handles
   Part write-back only).
7. **Fused tile opcodes call scalar libm** where the interpreter's ND kernel runs a
   vector loop — the fused compiled body loses to the interpreter.
8. Correctness leads:
   - (a) JIT may evaluate non-lowerable `Module` initialisers more than once
     (`jit.c` `hoist_initialisers` / `build_entry`).
   - (b) LICM / Expr-CSE treat fallible ops (`MOD_I`, `QUOT_I`, `POW_II`, checked
     integer ops) as pure and can hoist them out of an `If` branch: the call then
     fails and re-runs in the interpreter (correct answer, repeated side effects,
     interpreter speed).
   - (c) the interactive interrupt flag is not polled by the VM.
   - (d) `MATHILDA_NO_AUTOCOMPILE` does not cover numloop, FindMinimum, NMinimize,
     FindFit, or NDSolve's direct `compile_expr`, so A/B runs are not honest.
   - Did **not** reproduce: integer-element `u[[i]] += k` emitting real opcodes
     (it is correct); `TimeConstrained` unable to stop a compiled loop (it can).

### Phase 2 — code generation

- **Register reuse defeats the optimiser.** Lowering writes final bytecode with
  stack-discipline temporaries; a result overwrites an operand, so per-block value
  numbering loses its entry at once and LICM (`ndef[dst]==1`) rejects most
  candidates. Visible in the listings: `I2R R4` computed twice in the Sin·Cos loop,
  `v[[i]]` indexed and loaded twice in `v[[i]] v[[i]]`, a loop-invariant
  `CONST R6, 0` left inside the loop. Fix: a fresh virtual register per temporary
  and a linear-scan compaction after optimisation.
- No constant reassociation (`-s*0.5` emits `MUL_RK -1` then `MUL_RK 0.5`); no
  move coalescing (`op tmp; MOVE v, tmp` survives across the back-edge); `If`
  joins always `MOVE`.
- No compare-and-branch: Sum/Product/Table/Map/While/For loops pay `LT_I`, `JZ`,
  checked `INC_I`, `JMP` — only unit-step `Do` gets `OP_LOOP`.
- `infer_type` is unmemoised and called at every node by `exact_ints_ok` (JIT) and
  `cse_scan`: compilation is O(n²) in the worst case. Compile cost measured 3–15 µs
  for small/medium bodies.
- Header of `optimize.c` claims algebraic identities that do not exist.

### Phase 3 — VM dispatch

- `pc`, `R` and `code` are spilled: every handler reloads them from the stack
  (697 `0x8(%rsp)` references in `vm_run`); `ADD_R` is ~11 loads and 2 stores. Fix:
  an `ip` cursor, cold handlers outlined `noinline`.
- `mth_machine_equal_rel()` (an OwnValue read + `ldexp`) runs on every `vm_run`,
  including nested `OP_CALL`.
- Superinstruction candidates: `MULADD_R` (two roundings, bit-identical), a Horner
  step, a 2-D indexed load with the shape check hoisted to a loop guard.
- `OP_CALL` costs an 8 KB stack array, an emutls depth counter and a full prologue.
- Later: 16-byte instructions with a constant pool, 8-byte register banks.

### Phase 4 — arrays

- Whole-array rebinding (`u = u + dt f[u]`) does not compile, so time-stepping
  loops bail entirely (`compile_emit_ctrl.c`, handle/non-scalar checks).
- Fusion is gated on a declared array *argument* (`compile.c`, `array_args`):
  arrays built inside the body never fuse.
- `A_AXIS`/`A_LOAD` are impure to the optimiser: no hoisting of row offsets or
  bounds checks in stencils (52–72 instructions per point).
- No buffer reuse across calls/iterations; `calloc` for buffers that are fully
  overwritten.
- Only an outer `Total` fuses with a map; `Max`/`Min`/`Mean` materialise.
- Integer arrays never strip-mine; row slices `m[[i]]` copy on every access.

### Phase 5 — auto-compilation infrastructure

- numloop declines (any `If`, comparison, `Min`/`Max`, special function) go to the
  interpreter, not to the Compile engine, which lowers all of them. Array, MapThread,
  MapIndexed never auto-compile.
- No caching across builtin calls; nested `Table` recompiles the inner body per row.
- JIT: `calls % 4` eviction thrashes with 5 signatures; "did not compile" records
  are evicted; a callee gaining UpValues/attributes does not invalidate inlining.
- No minimum size: a 3-point `Table` pays the full compile.

### Phase 6 — maintainability

- `infer_type` (~940 lines) hand-mirrors the emitter head by head; drift usually
  bails. One table per head (interned symbol, infer fn, emit fn) would replace
  both dispatchers and ~130 `strcmp` calls per node.

## Status

**Phase 1 landed (v0.7622–v0.7634, 2026-12-31).** Phases 2–6 are the roadmap.

| case | before (v0.7621) | after (v0.7634) | item / version |
|---|---|---|---|
| `Do[s += Sin[i 0.001], {i,10^6}]` | 1250 | **20.9** | P1.1, v0.7622 |
| compiled `Table` returned, 10⁶ | 98.8 /el | **16.2** | P1.2, v0.7623 |
| compiled Part-assignment build returned | 109 /el | **27.5** | P1.2 |
| compiled `Table` returned, 2·10⁶ | 438 /el | **16.5** | P1.2 (cap) |
| Collatz, uninitialised local (`Quotient` step) | not compiled | **3.5 µs /k** | P1.3, v0.7625 |
| `Table[Sin[i 1.*^-6]^2, {i,10^6}]` | 924 | **34.1** | P1.4, v0.7626 |
| `CompiledFunction` called inside `Compile` | 1305 | **11.6** | P1.5, v0.7627 |
| top-level read-only Part loop | 1201 | **17.8** | P1.6, v0.7628 |
| `Compile[…, Total[w^2 + Sin[w]]]` | 6.3 (wrong last bits) | **1.9** (bit-exact) | P1.7, v0.7629 |
| scalar loops, call overhead | 13.4 / 32.8 / 148 | 13.7 / 32.8 / 154 | Phase 2–3 targets |

Correctness fixes found on the way, each with its regression test:

- **v0.7624** a packed List assigned in a numloop Part loop or array block
  came back as a visible `NDArray[...]` (`b === {...}` was `False`);
- **v0.7629** compiled `Total` summed sequentially where `Total[]` sums
  pairwise: `Compile[{{w,_Real,1}}, Total[w]][v] =!= Total[v]`;
- **v0.7630** the DownValue JIT evaluated a hoisted `Module` initialiser one
  time too many (side effects fired twice on the building call);
- **v0.7631** expression CSE hoisted faulting code (`Quotient`) off a branch,
  sending every such call to the interpreter;
- **v0.7633** compiled and numloop loops never polled Ctrl-C (nor, on
  Windows, a TimeConstrained deadline);
- **v0.7634** the automatic-compilation switch did not cover FindMinimum,
  NMinimize, FindFit, NDSolve, FEM or numloop.

Also: a user `Compile[]` now inlines a global `CompiledFunction` and checks on
every call that the symbol still holds that object (v0.7627), so inlining
never hides a redefinition; an uninitialised `Module` local returns an
Integer where every assignment is one (v0.7625).

An apparent interpreter finding, that Part assignment in a `Do` loop drops the
packing of a Module local, was a misreading of the v0.7624 numloop bug (that
loop runs on numloop's Part fast path, which handed back a visible NDArray).
Re-checked on 2026-12-31 with and without `MATHILDA_NO_AUTOCOMPILE`: the
interpreter keeps the packed List at every size, and
`test_cf_built_array_presentation` now compares the whole result.

### Adversarial passes and Phase 2 (v0.7635–v0.7639, 2026-12-31)

Two correctness agents (Compile/auto-compilation; then the JIT, numeric
routines and messages) and one efficiency agent were run against the binary.
Every finding was reproduced before fixing; each fix has regression tests.

| version | fix |
|---|---|
| v0.7635 | a non-finite intermediate absorbed into a finite answer (`Im[Log[x]]`, `Exp[-1/x]` at 0., literal `x^0` at 0.) now sends the run to the interpreter: IEEE divide-by-zero/invalid join the flag set, numloop checks them, `nd_parallel_for` workers hand flags back; all-machine `Product` multiplies in index order; `NDArray^0` delists |
| v0.7636 | Phase 2 B1/B3/B4: register renaming + linear-scan compaction, **bytecode CSE had never fired** (fixed), MOVE retargeting, exact sign folding, LICM never hoists a fallible op |
| v0.7637 | JIT: a global the body assigns is never captured (For on a global looped forever), globals are not frozen when a call finishes in the interpreter; VM entry declines a run that raised divide-by-zero/invalid (NIntegrate/NSum/FindRoot/NDSolve samples, Integer/Boolean results); NDSolve RHS falls back per point; tile pad = last real lane |
| v0.7638 | exact Integer elements survive Table (real iterator) / Outer / JIT (`If[x<.5, 0, x]`, mixed `Max`/`Min`, `Chop`, `Clip`, `Im`, Part-assigned 0); real ranges near the ulp of their bounds (count slack capped; Do/Sum/Product by count — they looped forever) |
| v0.7639 | Phase 2 B2a: Sum/Product unit step and the LT_I loops of Table/Map/Nest close with `OP_LOOP` |

Phase 2 instruction counts per iteration: arithmetic loop 7 → 6, Sin·Cos 9 → 8,
Table 7 → 6, Sum 6 → 4; optimiser A/B 96 bodies, 21% removed (was 14%).
Time per iteration moved little (9.9 → 9.2, 30.9 → 30.3 ns): dispatch, not
instruction count, dominates the scalar VM, which is Phase 3.  The VM-entry
flag check costs ~5 ns per compiled call on x86.

Not done in Phase 2: `While` rotation (B2b, needs instruction duplication in
`pass_rebuild`), `infer_type` memoisation (B5; done in vNEXT, compile time now linear in the body).  Not fixed: the JIT ignores
user rules attached to built-ins (`Unprotect[Plus]; Plus[5, 1] = ...`).

**Efficiency findings (the Phase 5 backlog, measured ns/element; auto vs an
explicit `Compile[]` of the same body):**

1. Table/Sum bodies reading a packed array (`pv[[i]]`): 2300–3000 vs 43 —
   arrays are not captured as arguments (`autocompile.c`).
2. User functions in Table/Sum/Map bodies (`f[x_] := ...`): 1100–1950 vs 60–90
   — not inlined; `?NumericQ`-guarded integrands get no gain at all.
3. Integer iterator with an exact intermediate (`Sin[1. i/n]`): 5300–7200 vs
   ~80 — `COMPILE_EXACT_INTS` refuses `i/n` though the result is Real.
4. `Do` bodies with `If`, `Mod`, `Min`, special functions, `Break`: 2900–6750
   vs 47–77 — numloop's own lowering, no fallback to the Compile engine.
5. `While` with a symbol bound, nested `Do`, 2-D Part, `v[[i]] += ...`:
   3000–8800 vs 46–112 — numloop shapes.
6. Entry points that never compile: Array, MapThread, MapIndexed, Map at a
   level, NestWhile, vector Nest, Count/Cases with a test, Scan, `@@@`.
7. `Block` in a body; `Do` with real or list iterators (Compile too).

**Efficiency findings fixed (v0.7640–v0.7643):** global arrays as hidden
arguments (1: 2500 → 45), user-function and pure-function inlining (2: 1690 →
49; ?NumericQ integrands 80×), exact quotients rounded at once (3: 6000 → 50),
whole loops with global write-back (4/5: 2900–8800 → 6–60), the entry points via
their Table/Do definitions or the Compile engine (6: 1400–7800 → 22–310, `@@@`
820), Block and real/list `Do` in Compile (7: 5980 → 77; 5000 → 35–57).
`@@@` reads a packed matrix in place since v0.7644 (820 → 92). Remaining:
vector-state Nest assigns a list per step (~200 ns); an interrupted write-back
loop leaves its globals unchanged where the interpreter leaves them part-way.

### Next

Phase 5 items 1–4 above were the largest measured losses (20–100× each) and
come before Phase 3, which is worth 1.5–2× on scalar loops.

### Next (Phase 2 first, as written before the passes above)

The scalar VM is now the dominant remaining cost (13.7 ns against 2.85 ns of
C on the arithmetic loop; 32.8 against 12.5 on Sin·Cos).  Phase 2 (fresh
virtual registers so CSE/LICM fire in loop bodies — they would have removed the
duplicate `I2R` and the double index of `v[[i]] v[[i]]` — plus compare-and-
branch and move coalescing) and Phase 3 (keep `pc`/`R` in registers) are the
two that move those numbers.  Phase 2's LICM must adopt P1.8b's fallible-op
rule before it starts hoisting.

## Adversarial round 3 (v0.7673-, 2026-12-31 / 2027-01-01)

Four agents against v0.7672 (a frozen copy of the binary): **adv-new** (the
v0.7640-44 code: hidden global arrays, inlining, loop write-back, entry-point
rewrites), **adv-semantics** (everything else), **cov-sweep** (295 corpus
bodies harvested from benchmarks, experiments, the book and the tests, each run
with and without auto-compilation and against a hand `Compile[]`), and
**eff-vm** (VM, call path, compile cost, arrays; measured).  Every claim was
reproduced before acting.

**Wrong answers fixed (v0.7674, v0.7676):** compound Part assignment on an
Integer array ran the real opcodes on int64 bits; a loop assigning its own
iterator never ended; an uninitialised Module local was 0. in automatic
compiles; exact `0^0` was 1 in numloop's int64 path; `x/3` divided where the
interpreter multiplies by `N[1/3]` (1 ulp, `Round` off by one); user rules on
built-ins were ignored by every automatic path and the JIT; an exact constant
branch / Max-Min operand came back Real; `Break[]` in Scan stopped it; compiled
Map / `@@@` packedness; an exact value Part-written into a real array was
stored Real; a numloop loop stopped by TimeConstrained lost its writes;
`CompiledFunction::cfsa` and `Compile::optx` were silent; the interpreter's
`Product` of a machine body past 10^4 factors was a malformed Times (the
fallback every declined compiled Product reaches).

**Did not reproduce a wrong answer:** MemoryConstrained of a packed Table (the
packed result is below the limit; only the boxed one exceeds it).  Not fixed,
outside the compiler: `Complex[0., 0.]` and `0.5 + 0. I` evaluate to Reals
(the reference keeps them complex); `N[Product[1 + 1/i^2, {i, 20000}], 40]` is
1.5e-17 off with a spurious zero imaginary part.

**Coverage (cov-sweep: 75% of corpus bodies compiled, Table 54%):**

| change | version | measured |
|---|---|---|
| With / Module / Block inside a top-level loop | v0.7674 | 0.129 -> 0.002 s |
| `Break[]` / `Continue[]` lower in Do / While / For | v0.7677 | 0.094 -> 0.00098 s; nested 0.25 -> 0.0018 s |
| Integer-valued Table bodies compiled into int64 ahead of the exact kernel | v0.7678 | `Mod[i^3, 7]` 59 -> 3.9 ms |
| machine Complex loop state in the write-back path | v0.7678 | Mandelbrot While 1.47 -> 0.0029 s |
| rectangular multi-iterator Table compiled whole | v0.7679 | 46^3: 0.066 -> 0.0076 s |

Refused on purpose (they would change answers): exact Rational / Pi
intermediates under an integer iterator (the interpreter rounds the exact value
once; compiled code would differ in the last bits); If / Which with Integer and
Real branches, `FoldList[Max, 0, v]`, Clip / Chop (mixed element heads).  Open:
list-valued Table bodies (`Table[{x, Sin[x]}, ...]`, also absent from
`Compile[]`), RandomReal in a body (needs the interpreter's stream), a real-step
Table iterator inside `Compile[]`, short top-level loops recompiled on every run
(~100-200 us; a positive cache must key the folded globals' values), DIAG lines
for silent gate declines.

**Efficiency:** Phase 3 instruction cursor (v0.7675): compiled loops 13-20%
faster (arithmetic loop 9.0 -> 7.5 ns, Sin*Cos 28.2 -> 23.8).  Literal zero
Table without a store loop (v0.7680): zero-filled build 21.9 -> 12.4 ms.  The
eff-vm ranked list was the backlog for the rest of the round.

Later in the round: compile time linear in the body (v0.7688: infer_type
memo, bottom-up CSE planning, hashed value numbering; bytecode byte-identical
over ~39 700 traced compiles; 6401-leaf body 288 -> 3.5 ms), While/For rotation
with `OP_JNZ` (v0.7689), whole-array rebinding `u = F(u)` (v0.7690: time-stepping
loops compile, 6.9 -> 3.8 ns per element-step), and two exactness bugs the full
unit tier found in v0.7679's whole-array Table (v0.7691 by a concurrent session,
v0.7692).  Remaining eff-vm backlog: built-array fusion (Range/Table producers),
index LICM + fused 1-D/2-D loads, superinstructions, integer strip-mining,
reduction fusion, call path (~20%).

bench.m, v0.7672 vs v0.7692, median of 3 alternated runs at load ~2.5 (ns):

| case | v0.7672 | v0.7692 | ratio |
|---|---|---|---|
| cf-arith-loop /iter | 8.5 | 7.1 | 0.84 |
| cf-sincos-loop /iter | 27.0 | 22.8 | 0.84 |
| cf-table-return /el | 9.1 | 7.2 | 0.79 |
| cf-partset-return /el | 15.4 | 8.9 | 0.58 |
| cf-part-read /el | 15.8 | 12.7 | 0.80 |
| cf-in-cf /iter | 8.9 | 7.2 | 0.81 |
| table-real-iter /el | 24.0 | 20.4 | 0.85 |
| table-int-iter /el | 39.0 | 34.5 | 0.88 |
| collatz-uninit /k | 2484 | 2250 | 0.91 |
| cf-call-overhead /call | 165 | 151 | 0.92 |
| numloop / interpreter rows | -- | -- | 1.00 |

Full unit tier (`ctest -LE nightly -j8`) at v0.7690: 22 failures; 13 passed on a
rerun after the v0.7692 fix (iter_tests and mp_linalg_tests were the exactness
bugs); of the other 9, the Integrate-family timeouts each pass alone (identically
with auto-compilation off), goursat_presentation fails identically with
auto-compilation off, and the Maxima round-trip harness is external.

