/* Builtin-audit regressions: scoping constructs (review/issues/<Head>.md;
 * tests/test_audit.h). */
#include "test_audit.h"

/* Block#1 (critical): "Duplicate local variable in Block overwrites the
 * global value on exit".  x = 5; Block[{x = 1, x = 2}, x] left x = 1: the
 * frame saved x twice and restored the stale second slot last.  A duplicate
 * local is rejected with ::dup and the construct stays unevaluated, for
 * Module and With as for Block; the global is untouched. */
static void test_block_duplicate_local(void) {
    audit_run("ClearAll[bdx]; bdx = 5");
    audit_chk("Block#1", "Check[Block[{bdx = 1, bdx = 2}, bdx], fired, Block::dup]", "fired");
    audit_chk("Block#1", "bdx", "5");
    audit_chk("Block#1", "Quiet[Block[{bdx = 1, bdx = 2}, bdx]]", "Block[{bdx = 1, bdx = 2}, bdx]");
    audit_chk("Block#1", "bdx", "5");
    audit_chk("Block#1", "Check[Block[{bdx, bdx = 2}, bdx], fired, Block::dup]", "fired");
    audit_chk("Block#1", "bdx", "5");
    audit_chk("Block#1", "Check[Module[{bdy, bdy}, 1], fired, Module::dup]", "fired");
    audit_chk("Block#1", "Quiet[Module[{bdy, bdy = 2}, 1]]", "Module[{bdy, bdy = 2}, 1]");
    audit_chk("Block#1", "Check[With[{bdz = 1, bdz = 2}, bdz], fired, With::dup]", "fired");
    audit_chk("Block#1", "Check[With[{bdz = 1, bdz := 2}, bdz], fired, With::dup]", "fired");
    /* sanity: distinct locals still work and restore */
    audit_chk("Block#1", "Block[{bdx = 1, bdw = 2}, bdx + bdw]", "3");
    audit_chk("Block#1", "bdx", "5");
    audit_chk("Block#1", "Module[{p = 1, q = 2}, p + q]", "3");
    audit_chk("Block#1", "With[{p = 1, q = 2}, p + q]", "3");
}

/* With#2 (medium): "With substitutes into pattern names, producing invalid
 * patterns like Pattern[5, _]".  A rule or definition scopes its own pattern
 * variables: one named like the With variable is renamed to x$, not given
 * the value. */
static void test_with_pattern_names(void) {
    audit_run("ClearAll[wpx, wpf, wpg]");
    audit_chk("With#2", "With[{wpx = 5}, wpx_ -> wpx]", "wpx$_ -> wpx$");
    audit_chk("With#2", "With[{wpx = 2}, wpx_Integer :> wpx]", "wpx$_Integer :> wpx$");
    audit_run("With[{wpx = 5}, wpf[wpx_] := wpx]");
    audit_chk("With#2", "wpf[2]", "2");
    audit_chk("With#2", "3 /. With[{wpx = 5}, wpx_ -> wpx]", "3");
    audit_chk("With#2", "Module[{wpx}, wpx_ -> wpx]", "wpx$_ -> wpx$");
    /* sanity: a variable used, not bound, by the rule is still substituted */
    audit_chk("With#2", "With[{wpx = 5}, y_ -> y + wpx]", "y_ -> 5 + y");
    audit_run("With[{wpx = 5}, wpg[y_] := y + wpx]");
    audit_chk("With#2", "wpg[1]", "6");
}

/* With#1 (high): "With captures free variables in nested Function/Module/
 * With (no renaming)". */
static void test_with_capture(void) {
    audit_run("ClearAll[x, y]");
    audit_true("With#1", "With[{y = x}, Function[x, x + y][10]] === 10 + x");
    audit_true("With#1", "With[{y = x}, Module[{x = 2}, x + y]] === 2 + x");
    audit_true("With#1", "With[{y = x}, With[{x = 2}, x + y]] === 2 + x");
    audit_true("With#1", "(With[{y = x}, Function[x, x + y]] /. x -> 1)[10] === 11");
    /* sanity: no clash, no rename; init values still see the outer value */
    audit_chk("With#1", "With[{y = 3}, Function[x, x + y][10]]", "13");
    audit_chk("With#1", "With[{q = 12}, With[{k = q}, k]]", "12");
    audit_chk("With#1", "With[{y = 1}, Module[{z = y}, z + 1]]", "2");
}

/* Wave 4 G4: malformed local specs (Block/Module::lvsym, With::lvset), long
 * Module names, nested With lists, Unique's name check and attributes. */
static void test_wave4_g4_scoping(void) {
    audit_chk("Block#2", "Check[Block[{1}, 2], fired, Block::lvsym]", "fired");
    audit_chk("Block#2", "Quiet[Block[{1}, 2]]", "Block[{1}, 2]");
    audit_chk("Block#2", "Check[Module[{f[1]}, 2], fired, Module::lvsym]", "fired");
    audit_chk("Block#2", "Block[{bx = 1, by}, {bx, by}]", "{1, by}");
    audit_run("r1g4 = Module[{vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv = 1}, Hold[vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv]]; r2g4 = Module[{vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv = 2}, Hold[vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv]]");
    audit_chk("Module#1", "{ReleaseHold[r1g4], ReleaseHold[r2g4]}", "{1, 2}");
    audit_chk("With#3", "Check[With[{x}, x], fired, With::lvws]", "fired");
    audit_chk("With#3", "Check[With[{f[1] = 2}, 3], fired, With::lvset]", "fired");
    audit_chk("With#3", "Quiet[{With[{x}, x], With[{1 = 2}, 3], With[{f[1] = 2}, 3]}]", "{With[{x}, x], With[{1 = 2}, 3], With[{f[1] = 2}, 3]}");
    audit_chk("With#4", "With[{x = 1}, {y = x + 1}, y]", "2");
    audit_chk("With#4", "With[{x = 1}, {y = x + 1}, {z = y + x}, {x, y, z}]", "{1, 2, 3}");
    audit_chk("Unique#1", "Check[Unique[\"1abc\"], fired, Unique::usym]", "fired");
    audit_chk("Unique#1", "Quiet[{Unique[\"a b\"], Unique[\"\"]}]", "{Unique[\"a b\"], Unique[\"\"]}");
    audit_chk("Unique#2", "Attributes[Evaluate[Unique[yg4, {Flat, Orderless}]]]", "{Flat, Orderless, Temporary}");
    audit_chk("Unique#2", "Attributes[Evaluate[Unique[yg4, Temporary]]]", "{Temporary}");
}

/* Issue #232: x := v is a local spec of Module and Block, as of With: held,
 * re-evaluated at each use; in Module it refers to the symbols outside, in
 * Block it sees the Block's own locals.  Reference values throughout. */
static void test_issue232_delayed_locals(void) {
    audit_chk("#232", "Module[{c := {1, 2}}, c]", "{1, 2}");
    audit_chk("#232", "Block[{c := {1, 2}}, c]", "{1, 2}");
    audit_chk("#232", "With[{c := {1, 2}}, c]", "{1, 2}");
    audit_chk("#232", "n232 = 0; Module[{c := (n232 = n232 + 1)}, c; c; c]; n232", "3");
    audit_chk("#232", "n232 = 0; Block[{c := (n232 = n232 + 1)}, c; c; c]; n232", "3");
    audit_chk("#232", "Module[{a232 = 1, b := a232}, {a232, b}]", "{1, a232}");
    audit_chk("#232", "Block[{a232 = 1, b := a232}, b]", "1");
    audit_chk("#232", "q232 = 5; Module[{c := q232^2}, q232 = 3; c]", "9");
    audit_chk("#232", "Module[{c := 1}, c = 5; c]", "5");
    audit_chk("#232", "Block[{c232 := 7}, OwnValues[c232]]", "{HoldPattern[c232] :> 7}");
    audit_chk("#232", "MatchQ[Module[{c := x232}, OwnValues[c]], {Verbatim[HoldPattern][_Symbol] :> x232}]",
              "True");
    audit_chk("#232", "c232", "c232");                /* the Block restored it */
    audit_chk("#232", "Check[Module[{c := 1, c = 2}, c], fired, Module::dup]", "fired");
    audit_chk("#232", "Check[Module[{f[x_] := x^2}, 1], fired, Module::lvset]", "fired");
    audit_chk("#232", "Check[Block[{f[x] := 2}, 1], fired, Block::lvset]", "fired");
    audit_chk("#232", "Quiet[Module[{f[x_] := x^2}, 1]]", "Module[{f[x_] := x^2}, 1]");
}

/* Wave 5 G4: argument counts, ::lvlist for a non-List spec, ::dup. */
static void test_wave5_g4_scoping(void) {
    audit_chk("Block#3", "Check[Block[{w5x}], fired, Block::argr]", "fired");
    audit_chk("Block#3", "Check[Block[w5x, 1], fired, Block::lvlist]", "fired");
    audit_chk("Block#3", "Quiet[Block[w5x, 1]]", "Block[w5x, 1]");
    audit_chk("Module#3", "Check[Module[{w5y, w5y}, w5y], fired, Module::dup]", "fired");
    audit_chk("Module#3", "Quiet[Module[{w5y, w5y}, w5y]]", "Module[{w5y, w5y}, w5y]");
    audit_chk("Module#4", "Check[Module[{w5x}], fired, Module::argr]", "fired");
    audit_chk("Module#4", "Check[Module[{w5x}, 1, 2], fired, Module::argrx]", "fired");
    audit_chk("Module#4", "Check[Module[w5y, w5y], fired, Module::lvlist]", "fired");
    audit_chk("Module#4", "Quiet[Module[w5y, w5y]]", "Module[w5y, w5y]");
    audit_chk("With#6", "Check[With[w5x = 1, w5x], fired, With::lvlist]", "fired");
    audit_chk("With#6", "Quiet[With[w5x = 1, w5x]]", "With[w5x = 1, w5x]");
}

/* Wave 6 G1: the $ModuleNumber counter is not bounded by int64. */
static void test_wave6_g1_scoping(void) {
    audit_chk("Unique#3", "$ModuleNumber = 9223372036854775807; {Unique[w6w], Unique[w6v]}",
              "{w6w$9223372036854775807, w6v$9223372036854775808}");
    audit_chk("Unique#3", "$ModuleNumber", "9223372036854775809");
    audit_chk("Unique#3", "Module[{w6q}, w6q]", "w6q$9223372036854775809");
    audit_chk("Unique#3", "$ModuleNumber = 10^30; Unique[w6u]", "w6u$1000000000000000000000000000000");
    audit_run("$ModuleNumber = 100000");
}

int main(void) {
    audit_init();
    TEST(test_block_duplicate_local);
    TEST(test_with_pattern_names);
    TEST(test_with_capture);
    TEST(test_wave4_g4_scoping);
    TEST(test_issue232_delayed_locals);
    TEST(test_wave5_g4_scoping);
    TEST(test_wave6_g1_scoping);
    return audit_finish("audit_scoping_constructs");
}
