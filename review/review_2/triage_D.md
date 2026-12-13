# Triage D: evaluator semantics and evaluation-loop performance

Report: `review/review_2/Mathilda_Bug_Report.md` (2026-12-11, v0.7081). Re-run on main at
v0.7138 (worktree commit 672db8ccf). Timings are CPU seconds (`Timing`); the machine ran at
load average 200-300 throughout, so wall-clock figures in the report are not comparable.

| id | status | evidence / reason | commit |
|---|---|---|---|
| W9 `zz=5; Block[{zz}, zz]` | INVALID | Block returns the symbol `zz`; the result is then evaluated again once the value is restored, so it is 5. That is the reference's documented Block semantics (Block localises values, not names); `Block[{y,z},{y,z}]` with `y=7` is `{7, z}` the same way. `Block[{zz}, Hold[zz]]` is `Hold[zz]`, showing the value is cleared inside. src/modular.c `blk_restore_frame` documents this. | - |
| W10 `i=3; Sum[1/i^2,{i,1,Infinity}]` | FIXED-ALREADY | Now `Pi^2/6`; `Product[i,{i,1,n}]` is `n!`, `Sum[i,{i,1,n}]` is `n(n+1)/2`; NSum, NProduct, Table, Do, NIntegrate, FindRoot all localise. `Integrate[i^2, i]`, `D`, `Limit`, `Series` with `i = 3` see `3`: those heads are not HoldAll in the reference either (D/Limit/Series say `::ivar`; Integrate stays `Integrate[9, 3]` without its `::ilim` message -- a calculus-side cosmetic, left to agent C). | (v0.7083) |
| W11 `Table[Function[y,y+i],{i,2}]`, `Table[Hold[i],{i,2}]` | INVALID | Table assigns the iterator (Block-style dynamic scoping), it does not substitute into held bodies; the reference gives `{Hold[i], Hold[i]}` and two unevaluated `Function[y, y + i]`, which is exactly what Mathilda gives. | - |
| W12 `FullForm[Hold[a<b<c]]` | FIXED | `Hold[Less[a, b, c]]`; `a==b==c` is `Equal[a, b, c]`; mixed chains stay `Inequality`. The FindMinimum/NMinimize constraint reader (the only consumer, of ~70 probed, written against `Inequality` alone) reads chains via `comparison_chain_as_inequality`; Solve/Reduce/Resolve/NSolve/FindInstance/Minimize/Maximize rewrite chains on entry (found by the unit tier: Solve over Integers with `0 <= x <= 10`), as do Assumptions options and `Assuming`; NIntegrate's region-boundary collector splits a chain (it had sent `Boole[1/4 <= r <= 1]` to Monte-Carlo, 61 s). | dad620e47, 52ca915e4, fe0c02fa2, ef42d2ff4 (+ test updates e7de7fcf9, a91400931) |
| W13 / item 7 ReplaceRepeated vs in-flight Throw | FIXED | Was REAL: `Catch[ReplaceRepeated[1, x_Integer :> Throw[x+1]]]` gave 65537 after `rrlim` (the next scan rewrote the sentinel). Now 2. | efcf159ff |
| H8 / S2 memoised recursion past `$RecursionLimit` | FIXED | Root cause: an argument held at the limit (`g[Hold[19-1]]`) is a fresh memo key with no base case; each sibling on the unwind recursed back to the limit (~2^depth). While the overflow flag is set no user rule fires (builtins still do). `g[540]`: >150 s / 1.2 GB -> ~1 s. A Check that catches the overflow ends the unwinding mode (its fallback and callers run normally). | c305002a2, f767b8682 |
| S5 `a=Append[a,i->i]` | FIXED | Entries were rebuilt unstamped each step and re-evaluated. 2000/4000/8000 steps: 2.6/15.5/84 s (wall) -> 0.14/0.55/2.2 s CPU. Still O(n) per step (immutable value), ~35 ns/entry. | 100ddf584 |
| S6 `l=Append[l,i]` | FIXED | Append now packs a grown numeric List (only AppendTo did). 5000/10000/20000: 1.8/7.7/34 s -> 0.012/0.041/0.134 s. | 100ddf584 |
| S7 `s=s+a[i]`, `s=s*a[i]` | FIXED-ALREADY | 2000/4000/8000 Plus steps 0.004/0.006/0.013 s; Times 1000/2000/4000 0.003/0.007/0.015 s (the Plus/Times fixed-point certification work). | - |
| S8 `Range[n] /. Table[i->i+1,{i,n}]` | FIXED | Plain rule lists of >= 16 rules use the exact Dispatch index. 5000/10000/20000 rules: 1.3/5.1/25 s -> 0.011/0.021/0.045 s. | 9b13f370a, 6861d6405 |
| S9 MemberQ 1e4 x 1e4 | FIXED (partly) | Exact forms are compared, not matched: symbolic `x[k]` 12.0 -> 1.5 s, strings 2.0 -> 0.9 s. An integer in a packed `Range` stays ~3 s: the gate materialises the buffer on every call, and MemberQ is deliberately off `AWARE` (tools/check_packed_aware.py); a buffer path is packed-array work. | 3b748f87c |
| S9 `Sum[1/i^2,{i,1,10^6}]` | NOT FIXED | Out of this brief's scope (the brief names MemberQ for S9); ~12 s CPU under load, an exact rational sum in the Sum module. | - |
| item 12 `Protect["nomatch*"]` | FIXED | Was `Protect::ssym ... not a symbol or a string`; now `{}` silently. | 4be4a16e5 |
| item 14 iteration-limit message | FIXED | Was a raw `fprintf("$IterationLimit exceeded")`; now `$IterationLimit::itlim` via `mth_message` (Quiet/Check work) and the unfinished expression is returned in `Hold` (it used to be re-run by the enclosing loop, outside the Quiet). | 7c6574f8c |
| W22 `ToString[Hold[-(-a)]]` | FIXED | Was `Hold[--a]` (reads back as Decrement); now `Hold[-(-a)]`, round-trips through ToExpression in OutputForm and InputForm. | 992fd0ddd |
| section 8 `Thread::tdlen` printed twice | FIXED-ALREADY | Not reproducible: ten variants (`{1,2}+{1,2,3}`, Thread, Rule, Power, Times, Sin-list plus, n-ary Plus, Equal, MapThread, Inner) each print it at most once. | - |
| section 8 `Attributes[List]` = `{Locked, Protected}` | INVALID | Deliberate: `ATTR_LOCKED` was removed (src/attr.h) -- Mathilda never seals a symbol; every builtin is `Protected` and can be unprotected. | - |
| section 8 `-- Message text not found --` | INVALID | That is the reference's own text for a message with no defined text (`Message[foo::bar]` prints `foo::bar: -- Message text not found --`, arguments appended). Mathilda matches. | - |

## Verification

- `make check-c99 check-messages check-tc-unwind`: pass.
- Full unit tier (`ctest -LE nightly -j2`, 878 suites, load average 100-300): 872 passed. The 6
  failures were all from the W12 parse change and are fixed: `expand_tests`, `facpoly_tests`,
  `factor_baseline_tests`, `deriv_tests`, `audit_comparisons_tests` pinned the old `Inequality`
  parse (expectations updated; mixed-operator cases added), and `nint_tests` timed out on the
  Monte-Carlo regression (fixed in ef42d2ff4; passes alone in 58 s). Earlier partial runs also
  caught `reduce_tests`, `numeric_tower_review_tests`, `powerexpand_tests`,
  `integrate_residue_tests`, `integrate_principalvalue_tests` (chain consumers, fixed in
  52ca915e4 / fe0c02fa2) and `parallelmixedtower_tests` (Check containment, f767b8682); all pass.
- On a final targeted rerun under `ctest -j2`, `parallelmixedtower_tests`, `nminimize_tests` and
  `nint_tests` hit their 120 s wall-clock alarm with 53-60 s of CPU used and no failure printed;
  the first two passed in the full run (44.7 s, 47.6 s) and `nint_tests` passed alone: load
  flakes.
