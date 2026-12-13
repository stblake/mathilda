/* End-to-end tests for the Association (<| ... |>) data structure.
 *
 * Each assert_eval_eq drives the full pipeline: parse -> evaluate -> print,
 * so these exercise the parser (<| |> syntax), the evaluator/builtins, and
 * the printer together. */

#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include <stdio.h>

/* ---------- Literal syntax, construction, canonicalisation ---------- */

void test_assoc_literal_basic() {
    assert_eval_eq("<|\"a\" -> 1, \"b\" -> 2|>",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_assoc_empty() {
    assert_eval_eq("<||>", "<||>", 0);
    assert_eval_eq("Association[]", "<||>", 0);
}

void test_assoc_head_form_equals_literal() {
    assert_eval_eq("Association[\"a\" -> 1, \"b\" -> 2]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_assoc_dedup_last_wins() {
    /* Duplicate keys collapse to the last value, first-occurrence order. */
    assert_eval_eq("<|\"a\" -> 1, \"b\" -> 2, \"a\" -> 99|>",
                   "<|\"a\" -> 99, \"b\" -> 2|>", 0);
}

void test_assoc_dedup_order_preserved() {
    assert_eval_eq("<|1 -> 10, 2 -> 20, 1 -> 30, 3 -> 40|>",
                   "<|1 -> 30, 2 -> 20, 3 -> 40|>", 0);
}

void test_assoc_splice_list_of_rules() {
    assert_eval_eq("Association[{\"a\" -> 1, \"b\" -> 2}]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_assoc_splice_nested_association() {
    assert_eval_eq("Association[<|\"a\" -> 1|>, <|\"b\" -> 2|>]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_assoc_symbol_keys() {
    assert_eval_eq("<|a -> 1, b -> 2|>", "<|a -> 1, b -> 2|>", 0);
}

void test_key_operator_form() {
    /* Key[k][assoc] extracts the value at k (the curried complement of
     * assoc[Key[k]]); missing keys give Missing["KeyAbsent", k]. */
    assert_eval_eq("Key[\"name\"][<|\"name\" -> \"Ada\", \"age\" -> 36|>]", "\"Ada\"", 0);
    assert_eval_eq("Key[2][<|1 -> 10, 2 -> 20|>]", "20", 0);
    assert_eval_eq("Key[\"z\"][<|\"a\" -> 1|>]", "Missing[\"KeyAbsent\", \"z\"]", 0);
    /* Enables record pipelines: group / sort a list of records by a field. */
    assert_eval_eq("GroupBy[{<|\"g\" -> 1, \"v\" -> 10|>, <|\"g\" -> 1, \"v\" -> 20|>, "
                   "<|\"g\" -> 2, \"v\" -> 5|>}, Key[\"g\"]]",
                   "<|1 -> {<|\"g\" -> 1, \"v\" -> 10|>, <|\"g\" -> 1, \"v\" -> 20|>}, "
                   "2 -> {<|\"g\" -> 2, \"v\" -> 5|>}|>", 0);
    assert_eval_eq("SortBy[{<|\"age\" -> 41|>, <|\"age\" -> 36|>}, Key[\"age\"]]",
                   "{<|\"age\" -> 36|>, <|\"age\" -> 41|>}", 0);
    assert_eval_eq("Map[Key[\"v\"], {<|\"v\" -> 1|>, <|\"v\" -> 2|>}]", "{1, 2}", 0);
    /* The accessor takes a LITERAL key: assoc[Key[k]] looks up Key[k]
     * itself, as in Mathematica 15 (Part and Lookup unwrap Key). */
    assert_eval_eq("<|\"a\" -> 1|>[Key[\"a\"]]", "Missing[\"KeyAbsent\", Key[\"a\"]]", 0);
}

void test_apply_over_association_values() {
    /* Apply (@@) uses the association's values as arguments: f @@ assoc is
     * f[v1, v2, ...] (matching Wolfram; Total = Plus @@ assoc). */
    assert_eval_eq("Plus @@ <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>", "6", 0);
    assert_eval_eq("Times @@ <|\"a\" -> 2, \"b\" -> 3, \"c\" -> 4|>", "24", 0);
    assert_eval_eq("f @@ <|\"a\" -> 1, \"b\" -> 2|>", "f[1, 2]", 0);
    assert_eval_eq("Apply[List, <|\"a\" -> 1, \"b\" -> 2|>]", "{1, 2}", 0);
    assert_eval_eq("Max @@ <|\"a\" -> 3, \"b\" -> 9, \"c\" -> 1|>", "9", 0);
    assert_eval_eq("Plus @@ <||>", "0", 0);   /* Plus[] -> 0 */
}

void test_unicode_arrow_rule() {
    /* The Unicode arrow "\xe2\x86\x92" (U+2192, Wolfram \[Rule]) is a synonym for
     * `->`, so pasted Wolfram-Language rules and associations parse directly. */
    assert_eval_eq("a \xe2\x86\x92 b", "a -> b", 0);
    assert_eval_eq("<|\"gold\" \xe2\x86\x92 5, \"silver\" \xe2\x86\x92 12|>",
                   "<|\"gold\" -> 5, \"silver\" -> 12|>", 0);
    assert_eval_eq("Association[1 \xe2\x86\x92 10, 2 \xe2\x86\x92 20][2]", "20", 0);
    assert_eval_eq("{1, 2, 3} /. 2 \xe2\x86\x92 99", "{1, 99, 3}", 0);
}

void test_assoc_implicit_multiplication() {
    /* An association literal is a valid right operand of implicit Times. */
    /* Held, to test the parse; evaluated, Times threads over the values. */
    assert_eval_eq("Hold[2 <|\"a\" -> 1|>]", "Hold[Times[2, Association[Rule[\"a\", 1]]]]", 1);
    assert_eval_eq("2 <|\"a\" -> 1|>", "Association[Rule[\"a\", 2]]", 1);
    assert_eval_eq("3 <|\"x\" -> 4|>[\"x\"]", "12", 0);
}

void test_assoc_invalid_unevaluated() {
    /* A non-rule argument leaves Association unevaluated. */
    assert_eval_eq("Association[x]", "Association[x]", 0);
}

/* ---------- Keys / Values / Normal ---------- */

void test_keys_basic() {
    assert_eval_eq("Keys[<|\"a\" -> 1, \"b\" -> 2|>]", "{\"a\", \"b\"}", 0);
}

void test_values_basic() {
    assert_eval_eq("Values[<|\"a\" -> 1, \"b\" -> 2|>]", "{1, 2}", 0);
}

void test_keys_empty() {
    assert_eval_eq("Keys[<||>]", "{}", 0);
    assert_eval_eq("Values[<||>]", "{}", 0);
}

void test_normal_roundtrip() {
    assert_eval_eq("Normal[<|\"a\" -> 1, \"b\" -> 2|>]",
                   "{\"a\" -> 1, \"b\" -> 2}", 0);
    assert_eval_eq("Association[Normal[<|a -> 1, b -> 2|>]]",
                   "<|a -> 1, b -> 2|>", 0);
}

/* ---------- Lookup ---------- */

void test_lookup_present() {
    assert_eval_eq("Lookup[<|\"a\" -> 1, \"b\" -> 2|>, \"b\"]", "2", 0);
}

void test_lookup_missing() {
    assert_eval_eq("Lookup[<|\"a\" -> 1|>, \"z\"]",
                   "Missing[\"KeyAbsent\", \"z\"]", 0);
}

void test_lookup_default() {
    assert_eval_eq("Lookup[<|\"a\" -> 1|>, \"z\", 0]", "0", 0);
}

void test_lookup_list_of_keys() {
    assert_eval_eq("Lookup[<|\"a\" -> 1, \"b\" -> 2|>, {\"a\", \"b\", \"c\"}, -1]",
                   "{1, 2, -1}", 0);
}

void test_lookup_over_list_of_associations() {
    /* Lookup threads over a list of associations (extract a column). */
    assert_eval_eq("Lookup[{<|\"a\" -> 1, \"b\" -> 2|>, <|\"a\" -> 3|>}, \"a\"]",
                   "{1, 3}", 0);
    /* Default threads to each element. */
    assert_eval_eq("Lookup[{<|\"a\" -> 1|>, <|\"b\" -> 2|>}, \"a\", 0]", "{1, 0}", 0);
    /* A key-list threads per association. */
    assert_eval_eq("Lookup[{<|\"a\" -> 1, \"b\" -> 2|>, <|\"a\" -> 3, \"b\" -> 4|>}, {\"a\", \"b\"}]",
                   "{{1, 2}, {3, 4}}", 0);
    /* A bare rule-list is still treated as one association (not threaded). */
    assert_eval_eq("Lookup[{\"a\" -> 1, \"b\" -> 2}, \"a\"]", "1", 0);
}

/* ---------- KeyExistsQ / AssociationQ ---------- */

void test_keyexistsq() {
    assert_eval_eq("KeyExistsQ[<|\"a\" -> 1|>, \"a\"]", "True", 0);
    assert_eval_eq("KeyExistsQ[<|\"a\" -> 1|>, \"b\"]", "False", 0);
}

void test_keymemberq() {
    assert_eval_eq("KeyMemberQ[<|\"a\" -> 1|>, \"a\"]", "True", 0);
    assert_eval_eq("KeyMemberQ[<|\"a\" -> 1|>, \"z\"]", "False", 0);
}

void test_keyfreeq() {
    assert_eval_eq("KeyFreeQ[<|\"a\" -> 1|>, \"a\"]", "False", 0);
    assert_eval_eq("KeyFreeQ[<|\"a\" -> 1|>, \"z\"]", "True", 0);
}

void test_key_predicates_rule_list() {
    /* KeyExistsQ/KeyMemberQ/KeyFreeQ accept a bare list of rules, like Lookup. */
    assert_eval_eq("KeyExistsQ[{p -> 1, q -> 2}, q]", "True", 0);
    assert_eval_eq("KeyMemberQ[{p -> 1}, p]", "True", 0);
    assert_eval_eq("KeyFreeQ[{p -> 1, q -> 2}, r]", "True", 0);
}

void test_reverse_association() {
    assert_eval_eq("Reverse[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]",
                   "<|\"c\" -> 3, \"b\" -> 2, \"a\" -> 1|>", 0);
}

void test_associationq() {
    assert_eval_eq("AssociationQ[<|\"a\" -> 1|>]", "True", 0);
    assert_eval_eq("AssociationQ[<||>]", "True", 0);
    assert_eval_eq("AssociationQ[{1, 2, 3}]", "False", 0);
    assert_eval_eq("AssociationQ[42]", "False", 0);
}

/* ---------- Part-style access ---------- */

void test_part_string_key() {
    assert_eval_eq("<|\"a\" -> 10, \"b\" -> 20|>[[\"a\"]]", "10", 0);
}

void test_part_key_wrapper() {
    assert_eval_eq("<|a -> 10, b -> 20|>[[Key[b]]]", "20", 0);
}

void test_part_positional() {
    assert_eval_eq("<|\"a\" -> 10, \"b\" -> 20|>[[2]]", "20", 0);
    assert_eval_eq("<|\"a\" -> 10, \"b\" -> 20|>[[-1]]", "20", 0);
}

void test_part_missing_key() {
    assert_eval_eq("<|\"a\" -> 10|>[[\"z\"]]",
                   "Missing[\"KeyAbsent\", \"z\"]", 0);
}

void test_part_key_list() {
    assert_eval_eq("<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>[[{\"a\", \"c\"}]]", "<|\"a\" -> 1, \"c\" -> 3|>", 0);
}

void test_part_key_list_missing() {
    assert_eval_eq("<|\"a\" -> 1, \"b\" -> 2|>[[{\"a\", \"z\"}]]",
                   "<|\"a\" -> 1, \"z\" -> Missing[\"KeyAbsent\", \"z\"]|>", 0);
}

void test_part_key_list_nested() {
    assert_eval_eq("<|\"a\" -> {10, 20}, \"b\" -> {30, 40}|>[[{\"a\", \"b\"}, 2]]",
                   "<|\"a\" -> 20, \"b\" -> 40|>", 0);
}

void test_part_zero_gives_head() {
    /* assoc[[0]] is the head (as for any expression); an integer key needs Key[]. */
    assert_eval_eq("<|7 -> 5|>[[0]]", "Association", 0);
    assert_eval_eq("<|7 -> 5|>[[Key[7]]]", "5", 0);
}

/* ---------- KeyDrop / KeyTake ---------- */

void test_keydrop_single() {
    assert_eval_eq("KeyDrop[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, \"b\"]",
                   "<|\"a\" -> 1, \"c\" -> 3|>", 0);
}

void test_keydrop_list() {
    assert_eval_eq("KeyDrop[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, {\"a\", \"c\"}]",
                   "<|\"b\" -> 2|>", 0);
}

void test_keytake_list() {
    assert_eval_eq("KeyTake[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, {\"c\", \"a\"}]",
                   "<|\"c\" -> 3, \"a\" -> 1|>", 0);  /* requested order (Mathematica 15) */
}

void test_keydrop_keytake_over_records() {
    /* KeyDrop / KeyTake thread over a list of associations (a column of records). */
    assert_eval_eq("KeyDrop[{<|\"a\" -> 1, \"b\" -> 2|>, <|\"a\" -> 3, \"b\" -> 4|>}, \"b\"]",
                   "{<|\"a\" -> 1|>, <|\"a\" -> 3|>}", 0);
    assert_eval_eq("KeyTake[{<|\"a\" -> 1, \"b\" -> 2|>, <|\"a\" -> 3, \"b\" -> 4|>}, {\"a\"}]",
                   "{<|\"a\" -> 1|>, <|\"a\" -> 3|>}", 0);
    /* A key-list threads per record. */
    assert_eval_eq("KeyDrop[{<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>}, {\"a\", \"c\"}]",
                   "{<|\"b\" -> 2|>}", 0);
    /* Single-association forms are unchanged. */
    assert_eval_eq("KeyDrop[<|\"a\" -> 1, \"b\" -> 2|>, \"b\"]", "<|\"a\" -> 1|>", 0);
    assert_eval_eq("KeyTake[<|\"a\" -> 1, \"b\" -> 2|>, {\"a\"}]", "<|\"a\" -> 1|>", 0);
}

void test_keyunion() {
    /* Pad both associations to the union of keys (first-appearance order),
     * filling absent values with Missing["KeyAbsent", key]. */
    assert_eval_eq("KeyUnion[{<|\"a\" -> 1, \"b\" -> 2|>, <|\"b\" -> 3, \"c\" -> 4|>}]",
                   "{<|\"a\" -> 1, \"b\" -> 2, \"c\" -> Missing[\"KeyAbsent\", \"c\"]|>, "
                   "<|\"a\" -> Missing[\"KeyAbsent\", \"a\"], \"b\" -> 3, \"c\" -> 4|>}", 0);
    /* Shared key set: nothing to pad. */
    assert_eval_eq("KeyUnion[{<|\"a\" -> 1|>, <|\"a\" -> 2|>}]",
                   "{<|\"a\" -> 1|>, <|\"a\" -> 2|>}", 0);
    /* An empty association is padded to the others' keys. */
    assert_eval_eq("KeyUnion[{<||>, <|\"x\" -> 9|>}]",
                   "{<|\"x\" -> Missing[\"KeyAbsent\", \"x\"]|>, <|\"x\" -> 9|>}", 0);
    /* A single association is returned unchanged. */
    assert_eval_eq("KeyUnion[{<|\"a\" -> 1, \"b\" -> 2|>}]",
                   "{<|\"a\" -> 1, \"b\" -> 2|>}", 0);
}

/* ---------- KeyValueMap ---------- */

void test_keyvaluemap() {
    assert_eval_eq("KeyValueMap[f, <|a -> 1, b -> 2|>]",
                   "{f[a, 1], f[b, 2]}", 0);
}

void test_keyvaluemap_plus() {
    assert_eval_eq("KeyValueMap[Plus, <|1 -> 10, 2 -> 20|>]",
                   "{11, 22}", 0);
}

/* ---------- AssociationThread ---------- */

void test_associationthread_two_lists() {
    assert_eval_eq("AssociationThread[{\"a\", \"b\"}, {1, 2}]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_associationthread_rule() {
    assert_eval_eq("AssociationThread[{\"a\", \"b\"} -> {1, 2}]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

/* ---------- Counts ---------- */

void test_counts_basic() {
    assert_eval_eq("Counts[{1, 2, 2, 3, 3, 3}]",
                   "<|1 -> 1, 2 -> 2, 3 -> 3|>", 0);
}

void test_counts_strings() {
    assert_eval_eq("Counts[{\"a\", \"b\", \"a\"}]",
                   "<|\"a\" -> 2, \"b\" -> 1|>", 0);
}

void test_counts_empty() {
    assert_eval_eq("Counts[{}]", "<||>", 0);
}

void test_counts_over_association_values() {
    assert_eval_eq("Counts[<|\"a\" -> 1, \"b\" -> 1, \"c\" -> 2|>]", "<|1 -> 2, 2 -> 1|>", 0);
}

void test_countsby_over_association_values() {
    assert_eval_eq("CountsBy[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3, \"d\" -> 4|>, EvenQ]",
                   "<|False -> 2, True -> 2|>", 0);
}

/* ---------- GroupBy ---------- */

void test_groupby_parity() {
    assert_eval_eq("GroupBy[{1, 2, 3, 4, 5, 6}, EvenQ]",
                   "<|False -> {1, 3, 5}, True -> {2, 4, 6}|>", 0);
}

/* ---------- Merge ---------- */

void test_merge_total() {
    assert_eval_eq("Merge[{<|\"a\" -> 1|>, <|\"a\" -> 2, \"b\" -> 3|>}, Total]",
                   "<|\"a\" -> 3, \"b\" -> 3|>", 0);
}

void test_merge_list() {
    assert_eval_eq("Merge[{<|\"a\" -> 1|>, <|\"a\" -> 2|>}, Identity]",
                   "<|\"a\" -> {1, 2}|>", 0);
}

void test_merge_association_of_associations() {
    assert_eval_eq("Merge[<|\"g1\" -> <|\"a\" -> 1|>, \"g2\" -> <|\"a\" -> 2, \"b\" -> 3|>|>, Total]",
                   "<|\"a\" -> 3, \"b\" -> 3|>", 0);
}

/* ---------- AssociateTo (in-place) ---------- */

void test_associate_to_add() {
    assert_eval_eq("(asc = <|\"a\" -> 1|>; AssociateTo[asc, \"b\" -> 2]; asc)",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_associate_to_update() {
    assert_eval_eq("(asc2 = <|\"a\" -> 1, \"b\" -> 2|>; AssociateTo[asc2, \"a\" -> 99]; asc2)",
                   "<|\"a\" -> 99, \"b\" -> 2|>", 0);
}

/* ---------- Interaction with generic tools ---------- */

void test_length_of_association() {
    assert_eval_eq("Length[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]", "3", 0);
}

void test_association_equality() {
    assert_eval_eq("<|\"a\" -> 1, \"b\" -> 2|> === <|\"a\" -> 1, \"b\" -> 2|>",
                   "True", 0);
}

void test_nested_association() {
    assert_eval_eq("<|\"outer\" -> <|\"inner\" -> 5|>|>[[\"outer\"]][[\"inner\"]]",
                   "5", 0);
}

/* ---------- Map / Select thread over values (Wolfram semantics) ---------- */

void test_map_over_values() {
    assert_eval_eq("Map[f, <|\"a\" -> 1, \"b\" -> 2|>]",
                   "<|\"a\" -> f[1], \"b\" -> f[2]|>", 0);
}

void test_map_square_values() {
    assert_eval_eq("Map[#^2 &, <|\"x\" -> 3, \"y\" -> 4|>]",
                   "<|\"x\" -> 9, \"y\" -> 16|>", 0);
}

void test_select_by_value() {
    assert_eval_eq("Select[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, # > 1 &]",
                   "<|\"b\" -> 2, \"c\" -> 3|>", 0);
}

/* ---------- KeySort / KeySortBy ---------- */

void test_keysort() {
    assert_eval_eq("KeySort[<|\"c\" -> 3, \"a\" -> 1, \"b\" -> 2|>]",
                   "<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>", 0);
}

void test_keysortby_length() {
    assert_eval_eq("KeySortBy[<|\"bbb\" -> 1, \"a\" -> 2, \"cc\" -> 3|>, StringLength]",
                   "<|\"a\" -> 2, \"cc\" -> 3, \"bbb\" -> 1|>", 0);
}

/* ---------- KeyMap / KeySelect ---------- */

void test_keymap() {
    assert_eval_eq("KeyMap[f, <|1 -> 10, 2 -> 20|>]",
                   "<|f[1] -> 10, f[2] -> 20|>", 0);
}

void test_keyselect() {
    assert_eval_eq("KeySelect[<|1 -> 10, 2 -> 20, 3 -> 30|>, EvenQ]",
                   "<|2 -> 20|>", 0);
}

/* ---------- CountsBy / PositionIndex / AssociationMap ---------- */

void test_countsby() {
    assert_eval_eq("CountsBy[Range[10], EvenQ]",
                   "<|False -> 5, True -> 5|>", 0);
}

void test_positionindex() {
    assert_eval_eq("PositionIndex[{a, b, a, c, a, b}]",
                   "<|a -> {1, 3, 5}, b -> {2, 6}, c -> {4}|>", 0);
}

void test_associationmap() {
    assert_eval_eq("AssociationMap[#^2 &, {1, 2, 3, 4}]",
                   "<|1 -> 1, 2 -> 4, 3 -> 9, 4 -> 16|>", 0);
}

/* ---------- Sort / Total / Min / Max thread over values ---------- */

void test_sort_by_value() {
    assert_eval_eq("Sort[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 2|>]",
                   "<|\"b\" -> 1, \"c\" -> 2, \"a\" -> 3|>", 0);
}

void test_total_of_values() {
    assert_eval_eq("Total[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 2|>]", "6", 0);
}

void test_total_exact_rationals() {
    assert_eval_eq("Total[<|\"a\" -> 1/2, \"b\" -> 1/3|>]", "5/6", 0);
}

void test_min_max_of_values() {
    assert_eval_eq("Min[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 2|>]", "1", 0);
    assert_eval_eq("Max[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 2|>]", "3", 0);
}

void test_join_merges_associations() {
    assert_eval_eq("Join[<|\"a\" -> 1, \"b\" -> 2|>, <|\"b\" -> 3, \"c\" -> 4|>]",
                   "<|\"a\" -> 1, \"b\" -> 3, \"c\" -> 4|>", 0);
}

/* ---------- Part assignment: assoc[[key]] = val ---------- */

void test_part_assign_update() {
    assert_eval_eq("(pa = <|\"x\" -> 1, \"y\" -> 2|>; pa[[\"x\"]] = 99; pa)",
                   "<|\"x\" -> 99, \"y\" -> 2|>", 0);
}

void test_part_assign_add_key() {
    assert_eval_eq("(pb = <|\"x\" -> 1|>; pb[[\"z\"]] = 5; pb)",
                   "<|\"x\" -> 1, \"z\" -> 5|>", 0);
}

void test_part_assign_key_wrapper() {
    assert_eval_eq("(pc = <|1 -> 10, 2 -> 20|>; pc[[Key[2]]] = 200; pc)",
                   "<|1 -> 10, 2 -> 200|>", 0);
}

void test_part_assign_positional() {
    assert_eval_eq("(pd = <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>; pd[[2]] = 20; pd)",
                   "<|\"a\" -> 1, \"b\" -> 20, \"c\" -> 3|>", 0);
}

void test_part_assign_read_modify_write() {
    assert_eval_eq("(pe = <|\"x\" -> 1|>; pe[[\"x\"]] = pe[[\"x\"]] + 1; pe)",
                   "<|\"x\" -> 2|>", 0);
}

void test_part_assign_nested_multi_index() {
    assert_eval_eq("(pf = <|\"p\" -> <|\"q\" -> 1|>|>; pf[[\"p\", \"q\"]] = 42; pf)",
                   "<|\"p\" -> <|\"q\" -> 42|>|>", 0);
}

void test_part_assign_into_list_value() {
    assert_eval_eq("(pg = <|\"a\" -> {1, 2, 3}|>; pg[[\"a\", 2]] = 20; pg)",
                   "<|\"a\" -> {1, 20, 3}|>", 0);
}

/* ---------- Mean over values ---------- */

void test_mean_of_values() {
    assert_eval_eq("Mean[<|\"a\" -> 2, \"b\" -> 4, \"c\" -> 6|>]", "4", 0);
}

/* ---------- Cases / Count / DeleteCases over values ---------- */

void test_cases_over_values() {
    assert_eval_eq("Cases[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, x_ /; x > 1]",
                   "{2, 3}", 0);
}

void test_cases_pattern_head() {
    assert_eval_eq("Cases[<|\"a\" -> 1, \"b\" -> 2|>, _Integer]", "{1, 2}", 0);
}

void test_count_over_values() {
    assert_eval_eq("Count[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, x_ /; x > 1]", "2", 0);
}

void test_deletecases_over_values() {
    assert_eval_eq("DeleteCases[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, x_ /; x > 1]",
                   "<|\"a\" -> 1|>", 0);
}

void test_mapindexed() {
    /* Lists: the second argument is the position {i}. */
    assert_eval_eq("MapIndexed[f, {10, 20, 30}]",
                   "{f[10, {1}], f[20, {2}], f[30, {3}]}", 0);
    assert_eval_eq("MapIndexed[f, {}]", "{}", 0);
    /* Associations: f[value, {Key[k]}], keys preserved. */
    assert_eval_eq("MapIndexed[f, <|\"a\" -> 10, \"b\" -> 20|>]",
                   "<|\"a\" -> f[10, {Key[\"a\"]}], \"b\" -> f[20, {Key[\"b\"]}]|>", 0);
    /* #1 is the value, #2 the {Key[...]} position. */
    assert_eval_eq("MapIndexed[#1 &, <|\"a\" -> 10, \"b\" -> 20|>]",
                   "<|\"a\" -> 10, \"b\" -> 20|>", 0);
    assert_eval_eq("MapIndexed[#2 &, <|\"a\" -> 10, \"b\" -> 20|>]",
                   "<|\"a\" -> {Key[\"a\"]}, \"b\" -> {Key[\"b\"]}|>", 0);
    assert_eval_eq("MapIndexed[f, <||>]", "<||>", 0);
}

void test_catenate() {
    /* Lists concatenate one level (elements must share a head). */
    assert_eval_eq("Catenate[{{1, 2}, {3, 4}, {5}}]", "{1, 2, 3, 4, 5}", 0);
    assert_eval_eq("Catenate[{}]", "{}", 0);
    assert_eval_eq("Catenate[{f[1, 2], f[3]}]", "f[1, 2, 3]", 0);
    /* Associations contribute their values (Mathematica 15). */
    assert_eval_eq("Catenate[{<|\"a\" -> 1, \"b\" -> 2|>, <|\"b\" -> 3, \"c\" -> 4|>}]",
                   "{1, 2, 3, 4}", 0);
    assert_eval_eq("Catenate[{<||>, <|\"a\" -> 1|>}]", "{1}", 0);
    /* Composes with GroupBy: flatten the grouped buckets back to one list. */
    assert_eval_eq("Catenate[Values[GroupBy[Range[6], EvenQ]]]", "{1, 3, 5, 2, 4, 6}", 0);
}

void test_minmax() {
    /* Lists: {min, max} in one shot. */
    assert_eval_eq("MinMax[{3, 1, 4, 1, 5, 9, 2}]", "{1, 9}", 0);
    assert_eval_eq("MinMax[{2.5, -1, 7}]", "{-1, 7}", 0);
    assert_eval_eq("MinMax[{{1, 2}, {3, 4}}]", "{1, 4}", 0);  /* flattens like Min/Max */
    assert_eval_eq("MinMax[{5}]", "{5, 5}", 0);
    /* Association: over the values. */
    assert_eval_eq("MinMax[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 9|>]", "{1, 9}", 0);
    /* Min/Max of a single element now reduce (Min[5] -> 5, Max[x] -> x). */
    assert_eval_eq("Min[5]", "5", 0);
    assert_eval_eq("Min[{5}]", "5", 0);
    assert_eval_eq("Max[x]", "x", 0);
}

void test_takewhile_lengthwhile() {
    /* Lists: the longest leading run for which crit is True. */
    assert_eval_eq("TakeWhile[{1, 2, 3, 5, 1}, # < 3 &]", "{1, 2}", 0);
    assert_eval_eq("LengthWhile[{1, 2, 3, 5, 1}, # < 3 &]", "2", 0);
    assert_eval_eq("TakeWhile[{2, 4, 6}, EvenQ]", "{2, 4, 6}", 0);
    assert_eval_eq("LengthWhile[{}, EvenQ]", "0", 0);
    /* Associations: the criterion tests values; TakeWhile keeps the leading
     * entries (keys preserved), LengthWhile counts them. */
    assert_eval_eq("TakeWhile[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 5, \"d\" -> 1|>, # < 3 &]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
    assert_eval_eq("LengthWhile[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 5|>, # < 3 &]", "2", 0);
    assert_eval_eq("TakeWhile[<|\"a\" -> 5, \"b\" -> 1|>, # < 3 &]", "<||>", 0);
    assert_eval_eq("TakeWhile[<||>, # < 3 &]", "<||>", 0);
}

void test_foldlist_over_association_values() {
    /* FoldList keeps the keys, pairing each with its running result (n -> n);
     * Fold still collapses to a scalar. */
    assert_eval_eq("FoldList[Plus, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]",
                   "<|\"a\" -> 1, \"b\" -> 3, \"c\" -> 6|>", 0);
    assert_eval_eq("FoldList[Times, <|\"a\" -> 2, \"b\" -> 3, \"c\" -> 4|>]",
                   "<|\"a\" -> 2, \"b\" -> 6, \"c\" -> 24|>", 0);
    assert_eval_eq("FoldList[Plus, <|\"x\" -> 5|>]", "<|\"x\" -> 5|>", 0);
    assert_eval_eq("Fold[Plus, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]", "6", 0);
}

void test_accumulate_over_association_values() {
    /* Running totals of the values; every key kept, aligned with its sum. */
    assert_eval_eq("Accumulate[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]",
                   "<|\"a\" -> 1, \"b\" -> 3, \"c\" -> 6|>", 0);
    assert_eval_eq("Accumulate[<|\"x\" -> 5|>]", "<|\"x\" -> 5|>", 0);
    assert_eval_eq("Accumulate[<||>]", "<||>", 0);
}

void test_differences_over_association_values() {
    /* Successive differences of the values; the leading key drops (n -> n-1). */
    assert_eval_eq("Differences[<|\"a\" -> 1, \"b\" -> 4, \"c\" -> 9|>]",
                   "<|\"b\" -> 3, \"c\" -> 5|>", 0);
    assert_eval_eq("Differences[<|\"x\" -> 5|>]", "<||>", 0);
}

void test_ratios_over_association_values() {
    /* Successive ratios of the values; the leading key drops (n -> n-1). */
    assert_eval_eq("Ratios[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 6|>]",
                   "<|\"b\" -> 2, \"c\" -> 3|>", 0);
    assert_eval_eq("Ratios[<|\"a\" -> 2, \"b\" -> 6, \"c\" -> 3|>]",
                   "<|\"b\" -> 3, \"c\" -> 1/2|>", 0);
    assert_eval_eq("Ratios[<|\"x\" -> 5|>]", "<||>", 0);
}

void test_stats_over_association_values() {
    /* The statistics family reduces over an association's values. */
    assert_eval_eq("Variance[<|\"a\" -> 2, \"b\" -> 4, \"c\" -> 6|>]", "4", 0);
    assert_eval_eq("StandardDeviation[<|\"a\" -> 2, \"b\" -> 4, \"c\" -> 6|>]", "2", 0);
    assert_eval_eq("Median[<|\"a\" -> 1, \"b\" -> 3, \"c\" -> 5|>]", "3", 0);
    assert_eval_eq("Median[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3, \"d\" -> 4|>]", "5/2", 0);
}

void test_tally_commonest_over_association_values() {
    assert_eval_eq("Tally[<|\"a\" -> 1, \"b\" -> 1, \"c\" -> 2|>]", "{{1, 2}, {2, 1}}", 0);
    assert_eval_eq("Commonest[<|\"a\" -> 1, \"b\" -> 1, \"c\" -> 2|>]", "{1}", 0);
}

void test_deleteduplicatesby() {
    /* Keep the first element for each distinct f[element]. */
    assert_eval_eq("DeleteDuplicatesBy[{1, 12, 3, 14, 5}, EvenQ]", "{1, 12}", 0);
    assert_eval_eq("DeleteDuplicatesBy[{\"aa\", \"b\", \"cc\", \"d\"}, StringLength]",
                   "{\"aa\", \"b\"}", 0);
    /* Over an association f tests the values; surviving entries keep their keys. */
    assert_eval_eq("DeleteDuplicatesBy[<|\"a\" -> 1, \"b\" -> 12, \"c\" -> 3|>, EvenQ]",
                   "<|\"a\" -> 1, \"b\" -> 12|>", 0);
    assert_eval_eq("DeleteDuplicatesBy[<||>, EvenQ]", "<||>", 0);
    assert_eval_eq("DeleteDuplicatesBy[{5}, EvenQ]", "{5}", 0);
}

void test_deleteduplicates_over_values() {
    /* Keeps the first entry for each distinct value; returns an association. */
    assert_eval_eq("DeleteDuplicates[<|\"a\" -> 1, \"b\" -> 1, \"c\" -> 2, \"d\" -> 2, \"e\" -> 3|>]",
                   "<|\"a\" -> 1, \"c\" -> 2, \"e\" -> 3|>", 0);
    assert_eval_eq("DeleteDuplicates[<||>]", "<||>", 0);
    assert_eval_eq("DeleteDuplicates[<|\"x\" -> 5|>]", "<|\"x\" -> 5|>", 0);
    /* All-distinct values leave the association unchanged. */
    assert_eval_eq("DeleteDuplicates[<|1 -> 10, 2 -> 20, 3 -> 30|>]",
                   "<|1 -> 10, 2 -> 20, 3 -> 30|>", 0);
    /* Lists are unaffected by the association path. */
    assert_eval_eq("DeleteDuplicates[{1, 1, 2, 2, 3}]", "{1, 2, 3}", 0);
}

/* ---------- AllTrue / AnyTrue / NoneTrue (lists and association values) ---------- */

void test_alltrue_list() {
    assert_eval_eq("AllTrue[{2, 4, 6}, EvenQ]", "True", 0);
    assert_eval_eq("AllTrue[{2, 3, 6}, EvenQ]", "False", 0);
    assert_eval_eq("AllTrue[{}, EvenQ]", "True", 0);
}

void test_anytrue_list() {
    assert_eval_eq("AnyTrue[{1, 3, 4}, EvenQ]", "True", 0);
    assert_eval_eq("AnyTrue[{1, 3, 5}, EvenQ]", "False", 0);
}

void test_nonetrue_list() {
    assert_eval_eq("NoneTrue[{1, 3, 5}, EvenQ]", "True", 0);
    assert_eval_eq("NoneTrue[{1, 2, 5}, EvenQ]", "False", 0);
}

void test_alltrue_over_values() {
    assert_eval_eq("AllTrue[<|\"a\" -> 2, \"b\" -> 4|>, EvenQ]", "True", 0);
    assert_eval_eq("AnyTrue[<|\"a\" -> 2, \"b\" -> 3|>, OddQ]", "True", 0);
    assert_eval_eq("NoneTrue[<|\"a\" -> 1, \"b\" -> 3|>, EvenQ]", "True", 0);
}

void test_alltrue_indeterminate_unevaluated() {
    assert_eval_eq("AllTrue[{2, x, 6}, # > 0 &]", "AllTrue[{2, x, 6}, #1 > 0 &]", 0);
}

void test_memberq_over_values() {
    assert_eval_eq("MemberQ[<|\"a\" -> 1, \"b\" -> 2|>, 2]", "True", 0);
    assert_eval_eq("MemberQ[<|\"a\" -> 1, \"b\" -> 2|>, 5]", "False", 0);
}

/* ---------- SortBy (lists and associations) ---------- */

void test_sortby_list_identity() {
    assert_eval_eq("SortBy[{5, 1, 3, 2}, Identity]", "{1, 2, 3, 5}", 0);
}

void test_sortby_list_abs() {
    assert_eval_eq("SortBy[{-3, 1, -2, 4}, Abs]", "{1, -2, -3, 4}", 0);
}

void test_sortby_list_stringlength() {
    assert_eval_eq("SortBy[{\"ccc\", \"a\", \"bb\"}, StringLength]",
                   "{\"a\", \"bb\", \"ccc\"}", 0);
}

void test_sortby_association() {
    assert_eval_eq("SortBy[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 2|>, Identity]",
                   "<|\"b\" -> 1, \"c\" -> 2, \"a\" -> 3|>", 0);
}

void test_sortby_association_by_first() {
    assert_eval_eq("SortBy[<|\"a\" -> {9}, \"b\" -> {1}|>, First]",
                   "<|\"b\" -> {1}, \"a\" -> {9}|>", 0);
}

void test_sortby_operator_form() {
    assert_eval_eq("SortBy[Abs][{-3, 1, -2}]", "{1, -2, -3}", 0);
}

void test_sortby_multi_criteria() {
    /* sort by First, break ties by Last */
    assert_eval_eq("SortBy[{{1, 3}, {1, 1}, {2, 0}, {1, 2}}, {First, Last}]",
                   "{{1, 1}, {1, 2}, {1, 3}, {2, 0}}", 0);
}

void test_sortby_multi_criteria_strings() {
    /* by length, then alphabetically */
    assert_eval_eq("SortBy[{\"bb\", \"a\", \"cc\", \"d\"}, {StringLength, Identity}]",
                   "{\"a\", \"d\", \"bb\", \"cc\"}", 0);
}

/* ---------- MaximalBy / MinimalBy (lists and associations) ---------- */

void test_maximalby_list_ties() {
    assert_eval_eq("MaximalBy[{1, -5, 3, -5, 2}, Abs]", "{-5, -5}", 0);
}

void test_minimalby_list_ties() {
    assert_eval_eq("MinimalBy[{3, 1, 4, 1, 5}, Identity]", "{1, 1}", 0);
}

void test_maximalby_association() {
    assert_eval_eq("MaximalBy[<|\"a\" -> 1, \"b\" -> 3, \"c\" -> 3|>, Identity]",
                   "<|\"b\" -> 3, \"c\" -> 3|>", 0);
}

void test_minimalby_association() {
    assert_eval_eq("MinimalBy[<|\"a\" -> 1, \"b\" -> 3, \"c\" -> 2|>, Identity]",
                   "<|\"a\" -> 1|>", 0);
}

void test_maximalby_operator_form() {
    assert_eval_eq("MaximalBy[Abs][{1, -5, 3}]", "{-5}", 0);
}

/* ---------- TakeLargest / TakeSmallest (+By), lists and associations ---------- */

void test_takelargest_list() {
    assert_eval_eq("TakeLargest[{3, 1, 4, 1, 5, 9, 2, 6}, 3]", "{9, 6, 5}", 0);
}

void test_takesmallest_list() {
    assert_eval_eq("TakeSmallest[{3, 1, 4, 1, 5, 9, 2, 6}, 3]", "{1, 1, 2}", 0);
}

void test_takelargest_association() {
    assert_eval_eq("TakeLargest[<|\"a\" -> 3, \"b\" -> 9, \"c\" -> 1, \"d\" -> 6|>, 2]",
                   "<|\"b\" -> 9, \"d\" -> 6|>", 0);
}

void test_takesmallest_association() {
    assert_eval_eq("TakeSmallest[<|\"a\" -> 3, \"b\" -> 9, \"c\" -> 1|>, 1]",
                   "<|\"c\" -> 1|>", 0);
}

void test_takelargestby_list() {
    assert_eval_eq("TakeLargestBy[{-9, 2, -3, 5}, Abs, 2]", "{-9, 5}", 0);
}

void test_takelargestby_association() {
    assert_eval_eq("TakeLargestBy[<|\"a\" -> {1}, \"b\" -> {9}, \"c\" -> {4}|>, First, 2]",
                   "<|\"b\" -> {9}, \"c\" -> {4}|>", 0);
}

void test_takelargest_more_than_length() {
    assert_eval_eq("TakeLargest[{1, 2}, 5]", "{2, 1}", 0);
}

/* Ties are stable: the earlier element wins a tie and is listed first. Before,
 * equal keys fell through to a payload comparison (a -> 3 < c -> 3) and the
 * largest walk took the LATER key -- and the tie-break read an uninitialised
 * position field. The selected sets match the reference system. */
void test_take_extreme_stable_ties() {
    assert_eval_eq("TakeLargest[<|a -> 1, b -> 3, c -> 3, d -> 2, e -> 3|>, 2]",
                   "<|b -> 3, c -> 3|>", 0);
    assert_eval_eq("TakeLargest[<|a -> 1, b -> 3, c -> 3, d -> 2, e -> 3|>, 3]",
                   "<|b -> 3, c -> 3, e -> 3|>", 0);
    assert_eval_eq("TakeSmallest[<|a -> 1, b -> 3, c -> 1, d -> 2, e -> 1|>, 2]",
                   "<|a -> 1, c -> 1|>", 0);
    assert_eval_eq("TakeLargestBy[{{a, 3}, {b, 3}, {c, 1}, {d, 3}}, Last, 2]",
                   "{{a, 3}, {b, 3}}", 0);
    assert_eval_eq("TakeSmallestBy[{{a, 3}, {b, 1}, {c, 1}, {d, 1}}, Last, 2]",
                   "{{b, 1}, {c, 1}}", 0);
    assert_eval_eq("TakeLargestBy[<|a -> {3}, b -> {3}, c -> {1}, d -> {3}|>, First, 2]",
                   "<|a -> {3}, b -> {3}|>", 0);
    /* Numbers tie by value: 3 and 3. are equal keys, settled by position. */
    assert_eval_eq("TakeLargest[{1, 3, 3., 2, 3}, 2]", "{3, 3.0}", 0);
    assert_eval_eq("TakeSmallest[{2, 1, 1., 3}, 2]", "{1, 1.0}", 0);
}

/* ---------- GroupBy reducer form + GatherBy ---------- */

void test_groupby_reducer_total() {
    assert_eval_eq("GroupBy[Range[10], EvenQ, Total]",
                   "<|False -> 25, True -> 30|>", 0);
}

void test_groupby_reducer_length() {
    assert_eval_eq("GroupBy[{1, 2, 3, 4, 5, 6}, Mod[#, 3] &, Length]",
                   "<|1 -> 2, 2 -> 2, 0 -> 2|>", 0);
}

void test_groupby_reducer_mean() {
    assert_eval_eq("GroupBy[{1, 2, 3, 4}, EvenQ, Mean]",
                   "<|False -> 2, True -> 3|>", 0);
}

void test_groupby_key_value_transform() {
    assert_eval_eq("GroupBy[{{\"x\", 1}, {\"y\", 2}, {\"x\", 3}}, First -> Last]",
                   "<|\"x\" -> {1, 3}, \"y\" -> {2}|>", 0);
}

void test_groupby_key_value_reduce() {
    assert_eval_eq("GroupBy[{{\"x\", 1}, {\"y\", 2}, {\"x\", 3}}, First -> Last, Total]",
                   "<|\"x\" -> 4, \"y\" -> 2|>", 0);
}

void test_groupby_key_value_mean() {
    assert_eval_eq("GroupBy[{{\"a\", 5}, {\"a\", 7}, {\"b\", 2}}, First -> Last, Mean]",
                   "<|\"a\" -> 6, \"b\" -> 2|>", 0);
}

void test_groupby_over_association() {
    /* GroupBy[assoc, f] groups the entries by f[value] into sub-associations
     * (keys preserved). */
    assert_eval_eq("GroupBy[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3, \"d\" -> 4|>, EvenQ]",
                   "<|False -> <|\"a\" -> 1, \"c\" -> 3|>, True -> <|\"b\" -> 2, \"d\" -> 4|>|>", 0);
    /* The reducer runs on each sub-association (composing with value-threading). */
    assert_eval_eq("GroupBy[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3, \"d\" -> 4|>, EvenQ, Total]",
                   "<|False -> 4, True -> 6|>", 0);
    assert_eval_eq("GroupBy[<|\"x\" -> 10, \"y\" -> 20, \"z\" -> 10|>, Identity]",
                   "<|10 -> <|\"x\" -> 10, \"z\" -> 10|>, 20 -> <|\"y\" -> 20|>|>", 0);
    assert_eval_eq("GroupBy[<||>, EvenQ]", "<||>", 0);
}

void test_gatherby_parity() {
    assert_eval_eq("GatherBy[{1, 2, 3, 4, 5, 6}, EvenQ]",
                   "{{1, 3, 5}, {2, 4, 6}}", 0);
}

void test_gatherby_stringlength() {
    assert_eval_eq("GatherBy[{\"aa\", \"b\", \"cc\", \"d\"}, StringLength]",
                   "{{\"aa\", \"cc\"}, {\"b\", \"d\"}}", 0);
}

void test_gatherby_over_association() {
    /* GatherBy[assoc, f] gathers entries by f[value] into sub-associations
     * (keys preserved), as a list in first-appearance order. */
    assert_eval_eq("GatherBy[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3, \"d\" -> 4|>, EvenQ]",
                   "{<|\"a\" -> 1, \"c\" -> 3|>, <|\"b\" -> 2, \"d\" -> 4|>}", 0);
    assert_eval_eq("GatherBy[<|\"x\" -> 10, \"y\" -> 20, \"z\" -> 10|>, Identity]",
                   "{<|\"x\" -> 10, \"z\" -> 10|>, <|\"y\" -> 20|>}", 0);
    assert_eval_eq("GatherBy[<||>, EvenQ]", "{}", 0);
    assert_eval_eq("GatherBy[<|\"a\" -> 1|>, EvenQ]", "{<|\"a\" -> 1|>}", 0);
}

/* ---------- ReverseSort / ReverseSortBy ---------- */

void test_reversesort_list() {
    assert_eval_eq("ReverseSort[{3, 1, 4, 1, 5, 9, 2}]", "{9, 5, 4, 3, 2, 1, 1}", 0);
}

void test_reversesort_association() {
    assert_eval_eq("ReverseSort[<|\"a\" -> 3, \"b\" -> 1, \"c\" -> 2|>]",
                   "<|\"a\" -> 3, \"c\" -> 2, \"b\" -> 1|>", 0);
}

void test_reversesortby_list() {
    assert_eval_eq("ReverseSortBy[{-9, 2, -3, 5}, Abs]", "{-9, 5, -3, 2}", 0);
}

void test_reversesortby_association() {
    assert_eval_eq("ReverseSortBy[<|\"a\" -> 1, \"b\" -> 9, \"c\" -> 4|>, Identity]",
                   "<|\"b\" -> 9, \"c\" -> 4, \"a\" -> 1|>", 0);
}

/* ---------- SelectFirst / FirstCase (lists and association values) ---------- */

void test_selectfirst_found() {
    assert_eval_eq("SelectFirst[{1, 3, 4, 5, 6}, EvenQ]", "4", 0);
}

void test_selectfirst_missing() {
    assert_eval_eq("SelectFirst[{1, 3, 5}, EvenQ]", "Missing[\"NotFound\"]", 0);
}

void test_selectfirst_default() {
    assert_eval_eq("SelectFirst[{1, 3, 5}, EvenQ, none]", "none", 0);
}

void test_selectfirst_association() {
    assert_eval_eq("SelectFirst[<|\"a\" -> 1, \"b\" -> 4, \"c\" -> 6|>, EvenQ]", "4", 0);
}

void test_firstcase_found() {
    assert_eval_eq("FirstCase[{1, 2, 3, 4}, _?EvenQ]", "2", 0);
}

void test_firstcase_default() {
    assert_eval_eq("FirstCase[{1, 3, 5}, _?EvenQ, none]", "none", 0);
}

void test_firstcase_association() {
    assert_eval_eq("FirstCase[<|\"a\" -> 1, \"b\" -> 2|>, _?EvenQ]", "2", 0);
}

void test_firstcase_missing() {
    assert_eval_eq("FirstCase[{a, b, c}, _Integer]", "Missing[\"NotFound\"]", 0);
}

/* ---------- DeleteMissing ---------- */

void test_deletemissing_list() {
    assert_eval_eq("DeleteMissing[{1, Missing[\"KeyAbsent\", \"x\"], 3, Missing[]}]",
                   "{1, 3}", 0);
}

void test_deletemissing_lookup_result() {
    assert_eval_eq("DeleteMissing[Lookup[<|\"a\" -> 1, \"b\" -> 2|>, {\"a\", \"z\", \"b\"}]]",
                   "{1, 2}", 0);
}

void test_deletemissing_association() {
    assert_eval_eq("DeleteMissing[<|\"a\" -> 1, \"b\" -> Missing[], \"c\" -> 3|>]",
                   "<|\"a\" -> 1, \"c\" -> 3|>", 0);
}

void test_deletemissing_noop() {
    assert_eval_eq("DeleteMissing[{1, 2, 3}]", "{1, 2, 3}", 0);
}

/* ---------- Integration: multi-builtin pipelines ---------- */

void test_pipeline_counts_takelargest() {
    /* word frequency -> top 2 */
    assert_eval_eq("TakeLargest[Counts[{a, b, a, c, a, b}], 2]",
                   "<|a -> 3, b -> 2|>", 0);
}

void test_pipeline_select_keys() {
    assert_eval_eq("Keys[Select[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, # > 1 &]]",
                   "{\"b\", \"c\"}", 0);
}

void test_pipeline_map_total() {
    assert_eval_eq("Total[Map[#^2 &, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]]", "14", 0);
}

void test_pipeline_merge_counts() {
    assert_eval_eq("Merge[{Counts[{a, b}], Counts[{b, c}]}, Total]",
                   "<|a -> 1, b -> 2, c -> 1|>", 0);
}

void test_pipeline_groupby_reduce_rank() {
    /* group transactions by key, sum amounts, rank descending */
    assert_eval_eq("ReverseSort[GroupBy[{{\"x\", 1}, {\"y\", 2}, {\"x\", 3}}, First, Total[#[[All, 2]]] &]]",
                   "<|\"x\" -> 4, \"y\" -> 2|>", 0);
}

void test_pipeline_lookup_deletemissing_total() {
    assert_eval_eq("Total[DeleteMissing[Lookup[<|\"a\" -> 10, \"b\" -> 20|>, {\"a\", \"z\", \"b\"}]]]",
                   "30", 0);
}

/* ---------- Edge cases: empty-collection reductions match list behaviour ---------- */

void test_edge_empty_map_sort_keysort() {
    assert_eval_eq("Map[f, <||>]", "<||>", 0);
    assert_eval_eq("KeySort[<||>]", "<||>", 0);
    assert_eval_eq("GroupBy[{}, EvenQ]", "<||>", 0);
    assert_eval_eq("Merge[{}, Total]", "<||>", 0);
}

/* ---------- Append / Prepend on associations ---------- */

void test_append_association() {
    assert_eval_eq("Append[<|\"a\" -> 1, \"b\" -> 2|>, \"c\" -> 3]",
                   "<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>", 0);
}

void test_append_association_updates() {
    assert_eval_eq("Append[<|\"a\" -> 1|>, \"a\" -> 99]", "<|\"a\" -> 99|>", 0);
}

void test_prepend_association() {
    assert_eval_eq("Prepend[<|\"a\" -> 1|>, \"b\" -> 2]", "<|\"b\" -> 2, \"a\" -> 1|>", 0);
}

/* ---------- KeyValuePattern: destructuring associations in patterns ---------- */

void test_kvp_key_present() {
    assert_eval_eq("MatchQ[<|\"a\" -> 1, \"b\" -> 2|>, KeyValuePattern[{\"a\" -> _}]]", "True", 0);
}

void test_kvp_multiple_keys() {
    assert_eval_eq("MatchQ[<|\"a\" -> 1, \"b\" -> 2|>, KeyValuePattern[{\"a\" -> _, \"b\" -> _}]]", "True", 0);
}

void test_kvp_absent_key() {
    assert_eval_eq("MatchQ[<|\"a\" -> 1|>, KeyValuePattern[{\"z\" -> _}]]", "False", 0);
}

void test_kvp_value_constraint() {
    assert_eval_eq("MatchQ[<|\"a\" -> 1, \"b\" -> 2|>, KeyValuePattern[{\"b\" -> 2}]]", "True", 0);
    assert_eval_eq("MatchQ[<|\"a\" -> 1, \"b\" -> 2|>, KeyValuePattern[{\"b\" -> 3}]]", "False", 0);
}

void test_kvp_single_rule_form() {
    assert_eval_eq("MatchQ[<|\"a\" -> 1|>, KeyValuePattern[\"a\" -> _Integer]]", "True", 0);
}

void test_kvp_binding_extraction() {
    assert_eval_eq("Replace[<|\"a\" -> 5, \"b\" -> 2|>, KeyValuePattern[{\"a\" -> v_}] :> v]", "5", 0);
}

void test_kvp_on_list_of_rules() {
    assert_eval_eq("MatchQ[{\"a\" -> 1, \"b\" -> 2}, KeyValuePattern[{\"a\" -> _}]]", "True", 0);
}

void test_kvp_cases_record_filter() {
    assert_eval_eq("Cases[{<|\"t\" -> 1|>, <|\"t\" -> 2|>, <|\"x\" -> 3|>}, KeyValuePattern[{\"t\" -> _}]]",
                   "{<|\"t\" -> 1|>, <|\"t\" -> 2|>}", 0);
}

void test_kvp_backtracking() {
    /* Shared bound variable across requirements needs backtracking to solve. */
    assert_eval_eq("MatchQ[<|x -> y, y -> 1|>, KeyValuePattern[{k_ -> _, _ -> k_}]]", "True", 0);
}

void test_kvp_with_condition() {
    /* KeyValuePattern composes with a /; condition over its bindings. */
    assert_eval_eq("MatchQ[<|x -> 1, y -> 2|>, KeyValuePattern[{a_ -> 1, b_ -> 2}] /; (a =!= b)]",
                   "True", 0);
    assert_eval_eq("MatchQ[<|x -> 1, y -> 2|>, KeyValuePattern[{a_ -> 1, b_ -> 2}] /; (a === b)]",
                   "False", 0);
}

void test_kvp_cases_condition() {
    assert_eval_eq("Cases[{<|\"p\" -> 3|>, <|\"p\" -> 9|>, <|\"q\" -> 1|>}, KeyValuePattern[{\"p\" -> v_}] /; v > 5 :> v]",
                   "{9}", 0);
}

/* ---------- Association as accessor: assoc[key] ---------- */

void test_accessor_present() {
    assert_eval_eq("<|\"a\" -> 1, \"b\" -> 2|>[\"a\"]", "1", 0);
}

void test_accessor_missing() {
    assert_eval_eq("<|\"a\" -> 1|>[\"z\"]", "Missing[\"KeyAbsent\", \"z\"]", 0);
}

void test_accessor_key_wrapper() {
    assert_eval_eq("<|1 -> 10, 2 -> 20|>[Key[2]]", "Missing[\"KeyAbsent\", Key[2]]", 0);
    assert_eval_eq("<|1 -> 10, 2 -> 20|>[[Key[2]]]", "20", 0);
}

void test_accessor_bound_symbol() {
    assert_eval_eq("(acc = <|\"x\" -> 42|>; acc[\"x\"])", "42", 0);
}

void test_accessor_in_map() {
    assert_eval_eq("Map[#[\"a\"] &, {<|\"a\" -> 1|>, <|\"a\" -> 2|>, <|\"a\" -> 3|>}]",
                   "{1, 2, 3}", 0);
}

void test_accessor_nested_multikey() {
    assert_eval_eq("<|\"a\" -> <|\"b\" -> 5|>|>[\"a\", \"b\"]", "5", 0);
}

void test_accessor_nested_first_key_only() {
    assert_eval_eq("<|\"a\" -> <|\"b\" -> 5|>|>[\"a\"]", "<|\"b\" -> 5|>", 0);
}

void test_accessor_nested_missing_first() {
    assert_eval_eq("<|\"a\" -> <|\"b\" -> 5|>|>[\"z\", \"b\"]",
                   "Missing[\"KeyAbsent\", \"z\"]", 0);
}

void test_accessor_tabular() {
    assert_eval_eq("(tab = <|\"r1\" -> <|\"x\" -> 1, \"y\" -> 2|>, \"r2\" -> <|\"x\" -> 3, \"y\" -> 4|>|>; tab[\"r2\", \"y\"])",
                   "4", 0);
}

/* ---------- KeyValuePattern in function definitions (DownValues) ---------- */

void test_kvp_downvalue_binding() {
    assert_eval_eq("(pdv[KeyValuePattern[{\"x\" -> x_}]] := got[x]; pdv[<|\"x\" -> 9, \"y\" -> 1|>])",
                   "got[9]", 0);
}

void test_kvp_downvalue_multikey() {
    assert_eval_eq("(area[KeyValuePattern[{\"w\" -> w_, \"h\" -> h_}]] := w h; area[<|\"w\" -> 3, \"h\" -> 4|>])",
                   "12", 0);
}

void test_kvp_downvalue_no_match() {
    assert_eval_eq("(pdv2[KeyValuePattern[{\"x\" -> _}]] := yes; pdv2[<|\"y\" -> 1|>])",
                   "pdv2[<|\"y\" -> 1|>]", 0);
}

void test_except_downvalue() {
    /* The same dispatch-filter fix also repairs Except in a DownValue LHS. */
    assert_eval_eq("(qdv[Except[0]] := nonzero; {qdv[5], qdv[0]})",
                   "{nonzero, qdv[0]}", 0);
}

/* ---------- Fold / FoldList / Scan over association values ---------- */

void test_fold_over_values() {
    assert_eval_eq("Fold[Plus, 0, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]", "6", 0);
}

void test_fold_seed_from_values() {
    assert_eval_eq("Fold[Plus, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]", "6", 0);
}

void test_foldlist_over_values() {
    assert_eval_eq("FoldList[Plus, 0, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]",
                   "{0, 1, 3, 6}", 0);
}

void test_scan_over_values() {
    assert_eval_eq("(sc = 0; Scan[(sc = sc + #) &, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>]; sc)",
                   "6", 0);
}

void test_scan_returns_null() {
    assert_eval_eq("Scan[Identity, <|\"a\" -> 1|>]", "Null", 0);
}

/* ---------- Structural extractors on associations ---------- */

void test_first_value() {
    assert_eval_eq("First[<|\"a\" -> 10, \"b\" -> 20|>]", "10", 0);
}

void test_last_value() {
    assert_eval_eq("Last[<|\"a\" -> 10, \"b\" -> 20|>]", "20", 0);
}

void test_first_last_default() {
    /* First[expr, def] / Last[expr, def] return def when expr has no elements. */
    assert_eval_eq("First[<|\"a\" -> 1, \"b\" -> 2|>, 0]", "1", 0);
    assert_eval_eq("First[<||>, 0]", "0", 0);
    assert_eval_eq("Last[<||>, \"none\"]", "\"none\"", 0);
    assert_eval_eq("First[{5, 6}, 0]", "5", 0);
    assert_eval_eq("First[{}, 0]", "0", 0);
    assert_eval_eq("Last[{7, 8, 9}, -1]", "9", 0);
    assert_eval_eq("First[5, 99]", "99", 0);   /* atomic -> default */
}

void test_rest_entries() {
    assert_eval_eq("Rest[<|\"a\" -> 10, \"b\" -> 20, \"c\" -> 30|>]",
                   "<|\"b\" -> 20, \"c\" -> 30|>", 0);
}

void test_most_entries() {
    assert_eval_eq("Most[<|\"a\" -> 10, \"b\" -> 20, \"c\" -> 30|>]",
                   "<|\"a\" -> 10, \"b\" -> 20|>", 0);
}

void test_take_entries() {
    assert_eval_eq("Take[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, 2]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

void test_drop_entries() {
    assert_eval_eq("Drop[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, 1]",
                   "<|\"b\" -> 2, \"c\" -> 3|>", 0);
}

/* ---------- Position on associations returns {Key[k]} ---------- */

void test_position_association() {
    assert_eval_eq("Position[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 1|>, 1]",
                   "{{Key[\"a\"]}, {Key[\"c\"]}}", 0);
}

void test_position_association_pattern() {
    assert_eval_eq("Position[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, _?(# > 1 &)]",
                   "{{Key[\"b\"]}, {Key[\"c\"]}}", 0);
}

void test_position_association_none() {
    assert_eval_eq("Position[<|\"a\" -> 1|>, 99]", "{}", 0);
}

void test_position_association_nested() {
    assert_eval_eq("Position[<|\"a\" -> {1, 2}, \"b\" -> 3, \"c\" -> 1|>, 1]",
                   "{{Key[\"a\"], 1}, {Key[\"c\"]}}", 0);
}

void test_position_association_nested_repeated() {
    assert_eval_eq("Position[<|\"a\" -> {1, 2, 1}|>, 1]",
                   "{{Key[\"a\"], 1}, {Key[\"a\"], 3}}", 0);
}

void test_position_extract_roundtrip() {
    assert_eval_eq("Extract[<|\"a\" -> {10, 20}|>, {Key[\"a\"], 2}]", "20", 0);
}

/* ---------- Capstone: a full pipeline chaining many categories ---------- */

void test_capstone_pipeline() {
    /* Build spend-by-category from transactions, rank descending, and read the
     * top category's total back with the accessor -- construct, group+reduce,
     * order, and access all in one expression. */
    assert_eval_eq(
        "First[Values[ReverseSort[GroupBy[{{\"a\", 5}, {\"b\", 2}, {\"a\", 3}, {\"c\", 9}}, First -> Last, Total]]]]",
        "9", 0);
}

void test_capstone_counts_top() {
    /* Most frequent element via Counts + TakeLargest + accessor. */
    assert_eval_eq(
        "First[Keys[TakeLargest[Counts[{x, y, x, z, x, y}], 1]]]",
        "x", 0);
}

/* ---------- Regression tests from code review ---------- */

void test_review_part_assign_all() {
    /* a[[All]] = v sets every value (was appending a bogus All -> v key). */
    assert_eval_eq("(ra = <|\"x\" -> 1, \"y\" -> 2|>; ra[[All]] = 9; ra)",
                   "<|\"x\" -> 9, \"y\" -> 9|>", 0);
}

void test_review_part_assign_span() {
    assert_eval_eq("(rb = <|\"x\" -> 1, \"y\" -> 2, \"z\" -> 3|>; rb[[1 ;; 2]] = 0; rb)",
                   "<|\"x\" -> 0, \"y\" -> 0, \"z\" -> 3|>", 0);
}

void test_review_part_assign_key_list() {
    assert_eval_eq("(rc = <|\"x\" -> 1, \"y\" -> 2, \"z\" -> 3|>; rc[[{\"x\", \"z\"}]] = 5; rc)",
                   "<|\"x\" -> 5, \"y\" -> 2, \"z\" -> 5|>", 0);
}

void test_review_select_three_arg() {
    /* Select[assoc, pred, n] filters values, first n (was operating on rules). */
    assert_eval_eq("Select[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3, \"d\" -> 4|>, EvenQ, 1]",
                   "<|\"b\" -> 2|>", 0);
}

void test_review_sort_stable() {
    /* Sort[assoc] preserves input order for equal values. */
    assert_eval_eq("Sort[<|\"b\" -> 1, \"a\" -> 1, \"c\" -> 0|>]",
                   "<|\"c\" -> 0, \"b\" -> 1, \"a\" -> 1|>", 0);
}

void test_review_lookup_rule_list() {
    assert_eval_eq("Lookup[{p -> 1, q -> 2}, q]", "2", 0);
}

/* ---------- Iterating an association (Table/Do/Sum) walks its values ---------- */

void test_table_over_association() {
    assert_eval_eq("Table[v^2, {v, <|\"a\" -> 2, \"b\" -> 3|>}]", "{4, 9}", 0);
}

void test_do_over_association() {
    assert_eval_eq("(sd = 0; Do[sd = sd + v, {v, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>}]; sd)",
                   "6", 0);
}

void test_sum_over_association() {
    assert_eval_eq("Sum[v, {v, <|\"a\" -> 10, \"b\" -> 20|>}]", "30", 0);
}

/* ---------- MapAt on associations (composes with Position) ---------- */

void test_mapat_key() {
    assert_eval_eq("MapAt[f, <|\"a\" -> 1, \"b\" -> 2|>, {Key[\"a\"]}]",
                   "<|\"a\" -> f[1], \"b\" -> 2|>", 0);
}

void test_mapat_string_key() {
    assert_eval_eq("MapAt[#^2 &, <|\"a\" -> 3, \"b\" -> 4|>, \"b\"]",
                   "<|\"a\" -> 3, \"b\" -> 16|>", 0);
}

void test_mapat_positional() {
    assert_eval_eq("MapAt[f, <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, 2]",
                   "<|\"a\" -> 1, \"b\" -> f[2], \"c\" -> 3|>", 0);
}

void test_mapat_nested() {
    assert_eval_eq("MapAt[g, <|\"a\" -> <|\"x\" -> 5|>|>, {Key[\"a\"], Key[\"x\"]}]",
                   "<|\"a\" -> <|\"x\" -> g[5]|>|>", 0);
}

void test_mapat_position_composition() {
    assert_eval_eq("(mp = <|\"a\" -> 1, \"b\" -> 9|>; MapAt[neg, mp, First[Position[mp, 9]]])",
                   "<|\"a\" -> 1, \"b\" -> neg[9]|>", 0);
}

/* ---------- Association rewrites must not mutate their input ----------
 *
 * expr_copy is a refcount bump, so an association entry reached from the input
 * is the very node every other holder sees. Rewriting a value in place used to
 * corrupt aliases: `u2 = u1; u2[["x"]] = 99` changed u1, and ReplacePart on an
 * association changed its argument. Every value rewrite now goes through
 * assoc_entry_with_value, which builds a fresh entry.
 */

void test_assoc_part_assign_does_not_alias() {
    assert_eval_eq("(pu1 = <|\"x\" -> 1|>; pu2 = pu1; pu2[[\"x\"]] = 99; {pu1, pu2})",
                   "{<|\"x\" -> 1|>, <|\"x\" -> 99|>}", 0);
}

void test_assoc_part_assign_nested_does_not_alias() {
    assert_eval_eq("(pv1 = <|\"k\" -> {1, 2}|>; pv2 = pv1; pv2[[\"k\", 1]] = 99; {pv1, pv2})",
                   "{<|\"k\" -> {1, 2}|>, <|\"k\" -> {99, 2}|>}", 0);
}

void test_assoc_part_assign_all_does_not_alias() {
    assert_eval_eq("(pp1 = <|\"a\" -> 1, \"b\" -> 2|>; pp2 = pp1; pp2[[All]] = 0; {pp1, pp2})",
                   "{<|\"a\" -> 1, \"b\" -> 2|>, <|\"a\" -> 0, \"b\" -> 0|>}", 0);
}

void test_assoc_part_assign_span_does_not_alias() {
    assert_eval_eq("(pq1 = <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>; pq2 = pq1; pq2[[1 ;; 2]] = 0; {pq1, pq2})",
                   "{<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, <|\"a\" -> 0, \"b\" -> 0, \"c\" -> 3|>}", 0);
}

void test_assoc_part_assign_keylist_does_not_alias() {
    assert_eval_eq("(pr1 = <|\"a\" -> 1, \"b\" -> 2|>; pr2 = pr1; pr2[[{\"a\", \"b\"}]] = 7; {pr1, pr2})",
                   "{<|\"a\" -> 1, \"b\" -> 2|>, <|\"a\" -> 7, \"b\" -> 7|>}", 0);
}

void test_assoc_part_assign_absent_key_still_appends() {
    assert_eval_eq("(ps1 = <|\"a\" -> 1|>; ps1[[\"zz\"]] = 5; ps1)",
                   "<|\"a\" -> 1, \"zz\" -> 5|>", 0);
}

void test_replacepart_does_not_mutate_input() {
    assert_eval_eq("(pw1 = <|\"x\" -> 1|>; ReplacePart[pw1, \"x\" -> 9]; pw1)",
                   "<|\"x\" -> 1|>", 0);
}

void test_assoc_rewrite_preserves_ruledelayed() {
    /* Rebuilding an entry must copy its head, or <|k :> v|> silently becomes
     * an immediate rule. */
    assert_eval_eq("MapAt[f, Association[RuleDelayed[\"k\", 1]], \"k\"]",
                   "<|\"k\" :> f[1]|>", 0);
}

/* ---------- ReplacePart by Key position on associations ---------- */

void test_replacepart_key() {
    assert_eval_eq("ReplacePart[<|\"a\" -> 1, \"b\" -> 2|>, {Key[\"a\"]} -> 99]",
                   "<|\"a\" -> 99, \"b\" -> 2|>", 0);
}

void test_replacepart_bare_key() {
    assert_eval_eq("ReplacePart[<|\"a\" -> 1, \"b\" -> 2|>, Key[\"b\"] -> 99]",
                   "<|\"a\" -> 1, \"b\" -> 99|>", 0);
}

void test_replacepart_multiple() {
    assert_eval_eq("ReplacePart[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, {{Key[\"a\"]} -> 10, {Key[\"c\"]} -> 30}]",
                   "<|\"a\" -> 10, \"b\" -> 2, \"c\" -> 30|>", 0);
}

void test_replacepart_positional() {
    assert_eval_eq("ReplacePart[<|\"a\" -> 1, \"b\" -> 2|>, 2 -> 99]",
                   "<|\"a\" -> 1, \"b\" -> 99|>", 0);
}

void test_replacepart_absent_key_noop() {
    assert_eval_eq("ReplacePart[<|\"a\" -> 1|>, {Key[\"z\"]} -> 5]", "<|\"a\" -> 1|>", 0);
}

/* ---------- Delete by Key position on associations ---------- */

void test_delete_key() {
    assert_eval_eq("Delete[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, {Key[\"b\"]}]",
                   "<|\"a\" -> 1, \"c\" -> 3|>", 0);
}

void test_delete_keys_multiple() {
    assert_eval_eq("Delete[<|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>, {{Key[\"a\"]}, {Key[\"c\"]}}]",
                   "<|\"b\" -> 2|>", 0);
}

void test_delete_key_nested() {
    assert_eval_eq("Delete[<|\"a\" -> <|\"x\" -> 5, \"y\" -> 6|>|>, {Key[\"a\"], Key[\"x\"]}]",
                   "<|\"a\" -> <|\"y\" -> 6|>|>", 0);
}

void test_delete_key_absent() {
    assert_eval_eq("Delete[<|\"a\" -> 1, \"b\" -> 2|>, {Key[\"z\"]}]",
                   "<|\"a\" -> 1, \"b\" -> 2|>", 0);
}

/* review_2 W20: s[key] =. and KeyDropFrom[s, keys] remove keys from the
 * association s holds, in place; s[Key[k]] = v names the key k (not the
 * literal Key[k]), as the lookup s[Key[k]] does. */
void test_unset_and_keydropfrom() {
    assert_eval_eq("as = <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>; as[\"a\"] =.; as",
                   "<|\"b\" -> 2, \"c\" -> 3|>", 0);
    assert_eval_eq("as = <|\"a\" -> 1, \"b\" -> 2|>; as[Key[\"b\"]] =.; as",
                   "<|\"a\" -> 1|>", 0);
    assert_eval_eq("as = <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>; KeyDropFrom[as, \"b\"]",
                   "<|\"a\" -> 1, \"c\" -> 3|>", 0);
    assert_eval_eq("as = <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>; KeyDropFrom[as, \"b\"]; as",
                   "<|\"a\" -> 1, \"c\" -> 3|>", 0);
    assert_eval_eq("as = <|\"a\" -> 1, \"b\" -> 2, \"c\" -> 3|>; KeyDropFrom[as, {\"a\", \"c\"}]; as",
                   "<|\"b\" -> 2|>", 0);
    /* an absent key leaves the association as it was */
    assert_eval_eq("as = <|\"a\" -> 1|>; KeyDropFrom[as, \"z\"]", "<|\"a\" -> 1|>", 0);
    assert_eval_eq("as2 = <||>; as2[Key[\"q\"]] = 1; as2", "<|\"q\" -> 1|>", 0);
    assert_eval_eq("as2 = <||>; as2[Key[\"q\"]] = 1; as2[\"q\"]", "1", 0);
    assert_eval_eq("MemberQ[Attributes[KeyDropFrom], HoldFirst]", "True", 0);
    /* an ordinary DownValue is untouched by the association path */
    assert_eval_eq("ClearAll[ff]; ff[1] = 2; ff[1] =.; ff[1]", "ff[1]", 0);
}

/* A5: Lookup[assoc, Key[k], default] must unwrap Key[k] and find a present key
 * -- even when k is itself a list (Key[list] is one literal key, not the
 * list-of-keys form). */
void test_lookup_key_wrapper() {
    assert_eval_eq("a = <||>; a[{1, 0}] = 2; Lookup[a, Key[{1, 0}], None]", "2", 0);
    assert_eval_eq("a = <||>; a[{1, 0}] = 2; Lookup[a, Key[{9, 9}], None]", "None", 0);
    assert_eval_eq("Lookup[<|x -> 5|>, Key[x], 0]", "5", 0);
    /* Absent Key without a default -> Missing["KeyAbsent", k] (inner key). */
    assert_eval_eq("Lookup[<|x -> 1|>, Key[y]]", "Missing[\"KeyAbsent\", y]", 0);
    /* Key threads over a list of associations. */
    assert_eval_eq("Lookup[{<|x -> 1|>, <|x -> 2|>}, Key[x], 0]", "{1, 2}", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_assoc_literal_basic);
    TEST(test_assoc_empty);
    TEST(test_assoc_head_form_equals_literal);
    TEST(test_assoc_dedup_last_wins);
    TEST(test_assoc_dedup_order_preserved);
    TEST(test_assoc_splice_list_of_rules);
    TEST(test_assoc_splice_nested_association);
    TEST(test_assoc_symbol_keys);
    TEST(test_key_operator_form);
    TEST(test_apply_over_association_values);
    TEST(test_unicode_arrow_rule);
    TEST(test_assoc_implicit_multiplication);
    TEST(test_assoc_invalid_unevaluated);

    TEST(test_keys_basic);
    TEST(test_values_basic);
    TEST(test_keys_empty);
    TEST(test_normal_roundtrip);

    TEST(test_lookup_present);
    TEST(test_lookup_missing);
    TEST(test_lookup_default);
    TEST(test_lookup_list_of_keys);
    TEST(test_lookup_over_list_of_associations);

    TEST(test_keyexistsq);
    TEST(test_keymemberq);
    TEST(test_keyfreeq);
    TEST(test_key_predicates_rule_list);
    TEST(test_reverse_association);
    TEST(test_associationq);

    TEST(test_part_string_key);
    TEST(test_part_key_wrapper);
    TEST(test_part_positional);
    TEST(test_part_missing_key);
    TEST(test_part_key_list);
    TEST(test_part_key_list_missing);
    TEST(test_part_key_list_nested);
    TEST(test_part_zero_gives_head);

    TEST(test_keydrop_single);
    TEST(test_keydrop_list);
    TEST(test_keytake_list);
    TEST(test_keydrop_keytake_over_records);
    TEST(test_keyunion);

    TEST(test_keyvaluemap);
    TEST(test_keyvaluemap_plus);

    TEST(test_associationthread_two_lists);
    TEST(test_associationthread_rule);

    TEST(test_counts_basic);
    TEST(test_counts_strings);
    TEST(test_counts_empty);
    TEST(test_counts_over_association_values);
    TEST(test_countsby_over_association_values);

    TEST(test_groupby_parity);

    TEST(test_merge_total);
    TEST(test_merge_list);
    TEST(test_merge_association_of_associations);

    TEST(test_associate_to_add);
    TEST(test_associate_to_update);

    TEST(test_length_of_association);
    TEST(test_association_equality);
    TEST(test_nested_association);

    TEST(test_map_over_values);
    TEST(test_map_square_values);
    TEST(test_select_by_value);
    TEST(test_keysort);
    TEST(test_keysortby_length);
    TEST(test_keymap);
    TEST(test_keyselect);
    TEST(test_countsby);
    TEST(test_positionindex);
    TEST(test_associationmap);

    TEST(test_sort_by_value);
    TEST(test_total_of_values);
    TEST(test_total_exact_rationals);
    TEST(test_min_max_of_values);
    TEST(test_join_merges_associations);

    TEST(test_part_assign_update);
    TEST(test_part_assign_add_key);
    TEST(test_part_assign_key_wrapper);
    TEST(test_part_assign_positional);
    TEST(test_part_assign_read_modify_write);
    TEST(test_part_assign_nested_multi_index);
    TEST(test_part_assign_into_list_value);
    TEST(test_mean_of_values);

    TEST(test_cases_over_values);
    TEST(test_cases_pattern_head);
    TEST(test_count_over_values);
    TEST(test_deletecases_over_values);
    TEST(test_mapindexed);
    TEST(test_catenate);
    TEST(test_minmax);
    TEST(test_takewhile_lengthwhile);
    TEST(test_foldlist_over_association_values);
    TEST(test_accumulate_over_association_values);
    TEST(test_differences_over_association_values);
    TEST(test_ratios_over_association_values);
    TEST(test_stats_over_association_values);
    TEST(test_tally_commonest_over_association_values);
    TEST(test_deleteduplicatesby);
    TEST(test_deleteduplicates_over_values);

    TEST(test_alltrue_list);
    TEST(test_anytrue_list);
    TEST(test_nonetrue_list);
    TEST(test_alltrue_over_values);
    TEST(test_alltrue_indeterminate_unevaluated);
    TEST(test_memberq_over_values);

    TEST(test_sortby_list_identity);
    TEST(test_sortby_list_abs);
    TEST(test_sortby_list_stringlength);
    TEST(test_sortby_association);
    TEST(test_sortby_association_by_first);
    TEST(test_sortby_operator_form);
    TEST(test_sortby_multi_criteria);
    TEST(test_sortby_multi_criteria_strings);

    TEST(test_maximalby_list_ties);
    TEST(test_minimalby_list_ties);
    TEST(test_maximalby_association);
    TEST(test_minimalby_association);
    TEST(test_maximalby_operator_form);

    TEST(test_takelargest_list);
    TEST(test_takesmallest_list);
    TEST(test_takelargest_association);
    TEST(test_takesmallest_association);
    TEST(test_takelargestby_list);
    TEST(test_takelargestby_association);
    TEST(test_takelargest_more_than_length);
    TEST(test_take_extreme_stable_ties);

    TEST(test_groupby_reducer_total);
    TEST(test_groupby_reducer_length);
    TEST(test_groupby_reducer_mean);
    TEST(test_groupby_key_value_transform);
    TEST(test_groupby_key_value_reduce);
    TEST(test_groupby_key_value_mean);
    TEST(test_groupby_over_association);
    TEST(test_gatherby_parity);
    TEST(test_gatherby_stringlength);
    TEST(test_gatherby_over_association);

    TEST(test_reversesort_list);
    TEST(test_reversesort_association);
    TEST(test_reversesortby_list);
    TEST(test_reversesortby_association);

    TEST(test_selectfirst_found);
    TEST(test_selectfirst_missing);
    TEST(test_selectfirst_default);
    TEST(test_selectfirst_association);
    TEST(test_firstcase_found);
    TEST(test_firstcase_default);
    TEST(test_firstcase_association);
    TEST(test_firstcase_missing);

    TEST(test_deletemissing_list);
    TEST(test_deletemissing_lookup_result);
    TEST(test_deletemissing_association);
    TEST(test_deletemissing_noop);

    TEST(test_pipeline_counts_takelargest);
    TEST(test_pipeline_select_keys);
    TEST(test_pipeline_map_total);
    TEST(test_pipeline_merge_counts);
    TEST(test_pipeline_groupby_reduce_rank);
    TEST(test_pipeline_lookup_deletemissing_total);
    TEST(test_edge_empty_map_sort_keysort);

    TEST(test_append_association);
    TEST(test_append_association_updates);
    TEST(test_prepend_association);
    TEST(test_kvp_key_present);
    TEST(test_kvp_multiple_keys);
    TEST(test_kvp_absent_key);
    TEST(test_kvp_value_constraint);
    TEST(test_kvp_single_rule_form);
    TEST(test_kvp_binding_extraction);
    TEST(test_kvp_on_list_of_rules);
    TEST(test_kvp_cases_record_filter);
    TEST(test_kvp_backtracking);
    TEST(test_kvp_with_condition);
    TEST(test_kvp_cases_condition);

    TEST(test_accessor_present);
    TEST(test_accessor_missing);
    TEST(test_accessor_key_wrapper);
    TEST(test_accessor_bound_symbol);
    TEST(test_accessor_in_map);
    TEST(test_accessor_nested_multikey);
    TEST(test_accessor_nested_first_key_only);
    TEST(test_accessor_nested_missing_first);
    TEST(test_accessor_tabular);

    TEST(test_kvp_downvalue_binding);
    TEST(test_kvp_downvalue_multikey);
    TEST(test_kvp_downvalue_no_match);
    TEST(test_except_downvalue);

    TEST(test_fold_over_values);
    TEST(test_fold_seed_from_values);
    TEST(test_foldlist_over_values);
    TEST(test_scan_over_values);
    TEST(test_scan_returns_null);

    TEST(test_first_value);
    TEST(test_last_value);
    TEST(test_first_last_default);
    TEST(test_rest_entries);
    TEST(test_most_entries);
    TEST(test_take_entries);
    TEST(test_drop_entries);

    TEST(test_position_association);
    TEST(test_position_association_pattern);
    TEST(test_position_association_none);
    TEST(test_position_association_nested);
    TEST(test_position_association_nested_repeated);
    TEST(test_position_extract_roundtrip);

    TEST(test_review_part_assign_all);
    TEST(test_review_part_assign_span);
    TEST(test_review_part_assign_key_list);
    TEST(test_review_select_three_arg);
    TEST(test_review_sort_stable);
    TEST(test_review_lookup_rule_list);

    TEST(test_table_over_association);
    TEST(test_do_over_association);
    TEST(test_sum_over_association);

    TEST(test_mapat_key);
    TEST(test_mapat_string_key);
    TEST(test_mapat_positional);
    TEST(test_mapat_nested);
    TEST(test_mapat_position_composition);

    TEST(test_assoc_part_assign_does_not_alias);
    TEST(test_assoc_part_assign_nested_does_not_alias);
    TEST(test_assoc_part_assign_all_does_not_alias);
    TEST(test_assoc_part_assign_span_does_not_alias);
    TEST(test_assoc_part_assign_keylist_does_not_alias);
    TEST(test_assoc_part_assign_absent_key_still_appends);
    TEST(test_replacepart_does_not_mutate_input);
    TEST(test_assoc_rewrite_preserves_ruledelayed);
    TEST(test_replacepart_key);
    TEST(test_replacepart_bare_key);
    TEST(test_replacepart_multiple);
    TEST(test_replacepart_positional);
    TEST(test_replacepart_absent_key_noop);

    TEST(test_delete_key);
    TEST(test_delete_keys_multiple);
    TEST(test_delete_key_nested);
    TEST(test_delete_key_absent);
    TEST(test_unset_and_keydropfrom);
    TEST(test_lookup_key_wrapper);

    TEST(test_capstone_pipeline);
    TEST(test_capstone_counts_top);

    printf("All Association tests passed.\n");
    return 0;
}
