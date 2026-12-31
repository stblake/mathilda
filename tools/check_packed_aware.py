#!/usr/bin/env python3
"""
check_packed_aware.py -- does every head with an NDArray fast path opt in to it?

THE FAILURE MODE THIS EXISTS FOR. The packing transparency gate (src/eval.c,
step 2.7) materialises a packed buffer for any head that has not opted in via
src/pack.c's AWARE list. That rule makes a missing opt-in fail SAFE -- the answer
is still right -- and therefore SILENT. Nothing fails, nothing warns, and the
operation quietly runs at one Expr per element.

It has happened four times, at 30x-658x each:

    the 26 linear-algebra heads   LinearSolve of a 90x90 real system
                                  STACK-OVERFLOWED, because the gate materialised
                                  first, linalg_call_has_ndarray then read false,
                                  and a machine-real solve took the exact
                                  fraction-free path
    Nest / NestList / FixedPoint  118x -- Fold was aware, Nest was not
    the structural family         30x-237x (RotateLeft, Join, Partition,
                                  Differences, Riffle, PadLeft, PadRight)
    Fourier                       40x-80x, still open

So: a head that HAS a fast path but is not on the AWARE list is a bug, and this
script is the thing that says so. It reads the source rather than the running
system because that is where dispatch lives.

A head may be absent from AWARE deliberately -- List enforces the no-nesting
invariant, Floor and friends answer with different element heads. Those go in
EXEMPT below WITH A REASON. An unexplained absence is an error.

Usage:  python3 tools/check_packed_aware.py        (exit 1 on a finding)
        make check-packed-aware
"""

import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "src")

# ---------------------------------------------------------------------------
# Heads that are deliberately NOT packed-aware. Every entry needs a reason; the
# reason is the point of the list, so that a future reader can tell "considered
# and rejected" from "never noticed".
# ---------------------------------------------------------------------------
EXEMPT = {
    "ToBoxes": "structural (src/boxes.c): the optional edit fingerprint expands "
    "a packed list inside a held tree to match its plain List representation. "
    "Layout requires the gate to materialise top-level lists. No buffer kernel.",
    "SeriesData": "structural (src/calculus/series.c): EXPR_NDARRAY appears only "
                  "in a type switch that treats a buffer as an opaque atom while "
                  "walking a coefficient; no buffer kernel.",
    "ComposeSeries": "as SeriesData -- the same file and the same atom switch.",
    "Indexed": "structural (src/indexed.c): reads one element of a packed list by "
               "its dims for Part-style indexing; materialising the argument first "
               "is correct and the result is a scalar.",
    "ReplaceAll": "representation tolerance, not a buffer kernel (src/replace.c): "
    "the Dispatch rule index keys a packed-list LHS, and looks up a packed node met "
    "while walking, under the List head so it hashes with its plain-List twin. A "
    "packed list reaches it NESTED inside an expression the gate does not open; a "
    "top-level packed argument is matched element by element, so the gate's "
    "materialisation is what it needs.",
    "ReplaceRepeated": "as ReplaceAll -- the same rule index in src/replace.c.",
    "NDEigenvalues": "finite elements (src/numerical_calculus/fem.c): its "
    "EXPR_NDARRAY uses are the mesh function's own storage (coordinates, "
    "elements, nodal values) and reading the batch-evaluated coefficient fields, "
    "never an argument path -- the head takes an operator, a region and a count, "
    "so the gate's materialisation of a packed Polygon vertex list is all it needs.",
    "NDEigensystem": "as NDEigenvalues -- the same file and the same mesh storage.",
    "ArcLength": "structural (src/geometry_curves.c): its is_ndarray branch only "
    "UNPACKS a point buffer nested inside Line[...] (gc_unpack -> "
    "ndarray_to_nested_list) so an int64 buffer stays exact, exactly what the "
    "gate does for a top-level argument; the machine segment sum then reads that "
    "List. Going AWARE would hand it top-level buffers it has no use for.",
    "RegionMeasure": "as ArcLength -- the same file and the same gc_unpack; "
    "it delegates a Line to ArcLength.",
    "Equal": "comparison with no buffer kernel (src/comparisons.c). Its "
    "ndarray_delist_and_reeval branch exists only so a VISIBLE NDArray compares "
    "through its nested List rather than staying unevaluated; for a packed "
    "argument the gate's materialisation is exactly that delist, so going on "
    "AWARE would buy nothing.",
    "Unequal": "as Equal -- the same equal_via_lists.",
    "UnsameQ": "boundary artifact of the Expr*-only FN_DEF scan: the int-returning "
    "Equal helpers (list_equal_verdict, which calls builtin_equal per element) sit "
    "between builtin_unsameq and builtin_equal, so their text is scanned as "
    "UnsameQ's body. UnsameQ is structural identity and has no NDArray path.",
    "Permute": "structural reorder with no buffer kernel (src/funcprog.c). Its "
    "ndarray_delist_and_reeval branch exists only so a VISIBLE NDArray is answered "
    "rather than left unevaluated; for a packed argument the gate's materialisation "
    "is exactly the work that delist would do, so going on AWARE would buy nothing.",
    "StandardForm": "inert display wrapper -- StandardForm and TraditionalForm "
    "both register builtin_display_form (src/core.c), which returns NULL and has "
    "NO evaluation-time NDArray path. The EXPR_NDARRAY the audit attributes here "
    "lives in the plain-text/TeX PRINTER (print_standard/print_tex), not in a "
    "fast path, so there is no buffer for the gate to protect, and it must NOT go "
    "on AWARE. The attribution is a boundary artifact of the Expr*-only FN_DEF "
    "scan: builtin_display_form's span absorbs the adjacent series_extract_negative "
    "helper, whose negate_bigint() call the scan has itself mis-marked (its span "
    "in turn absorbs a later EXPR_NDARRAY).",
    "TraditionalForm": "as StandardForm -- its twin, the same builtin_display_form. "
    "Only one surfaces at a time because builtin_registry maps the shared C "
    "function to whichever head registers last; both are exempt so a registration "
    "reorder cannot flip which one the audit reports.",
    "AppendTo": "HoldFirst: the target's packed value is read INSIDE the builtin "
                "(evaluate(sym)), never through the gate, and handed to Append's "
                "buffer path. Marking it aware would let a packed ELEMENT argument "
                "through, and inplace_assign_back stores the new value without "
                "re-evaluation -- AppendTo[s, Range[10]] would nest a buffer inside "
                "a plain List, breaking the no-nesting invariant.",
    "PrependTo": "as AppendTo -- the same append_to_impl.",
    "List": "enforces the no-nesting invariant -- a buffer must never sit inside "
    "a plain List, which is what keeps the gate an O(argc) top-level scan",
    "NDArray": "the packing constructor itself: its is_ndarray(arg) branch makes "
    "NDArray[array] idempotent (re-presenting a visible NDArray as visible, "
    "re-casting the dtype), which is a materialise/identity guard, NOT a buffer "
    "fast path. It must NOT go on AWARE -- a packed-list argument is correctly "
    "materialised to a List by the gate and re-packed here, exactly the behaviour "
    "AWARE would suppress.",
    # Floor / Ceiling / Round / IntegerPart / Sign were exempt here until
    # 2026-07-30 for want of a narrowing float64->int64 kernel category. They
    # have one now (NDUnaryKernel.to_int), are off NOT_AWARE, and answer with the
    # exact Integers the List path does -- so they are no longer exceptions.
    "Animate": "HoldAll control-spec parsing, not a buffer path (src/graphics/"
    "animate.c parse_iter_values): the builtin evaluates each held spec itself, "
    "so a {t, {v1, ...}} value list that packs is born INSIDE the builtin, after "
    "the gate, and is materialised there to the plain List of frame values -- the "
    "same guard Manipulate's discrete controls use. Nothing numeric is computed "
    "on the buffer.",
    "CoefficientArrays": "structural, not element-wise: it decomposes a "
    "polynomial SYSTEM by total degree, and its arithmetic is Expr-level "
    "(build_monomials over Expand'ed terms), so there is nothing for a buffer to "
    "accelerate. The EXPR_NDARRAY branch is a materialise guard for the VISIBLE "
    "NDArray the gate never touches -- CoefficientArrays[NDArray[{1,2,3}], {x}] "
    "is the system of three constant polynomials, and without the guard it would "
    "fall through to \"one polynomial\", fail to be one, and answer with a "
    "silently unevaluated call. It must NOT go on AWARE: a PACKED-list argument "
    "is correctly materialised to a List by the gate, which is exactly what "
    "AWARE would suppress. Same shape as the NDArray entry above.",
    "Im": "projection kernel (to_real), so a real input yields a real 0.0 where "
    "the List gives the exact Integer 0; it needs the narrowing treatment "
    "Floor and friends got, which its to_real category cannot express",
    "Clip": "clamps to the EXACT bounds, so a clipped element comes back Integer",
    "Precision": "Listable here, so the list answers per element and a buffer "
    "path would answer with one scalar",
    "Accuracy": "as Precision",
    # Surfaced by this script on 2026-07-30 and then REJECTED by a differential
    # sweep: each answers differently for a buffer than for the same value as a
    # plain List. The observed difference is recorded so nobody re-litigates it.
    "Chop": "replaces a negligible element with the EXACT Integer 0, so "
    "Chop[{1.*^-14, 1.}] is {0, 1.} and a float64 buffer makes it "
    "{0., 1.} -- the Floor class again",
    # Quotient was exempt here until 2026-08-01 for want of a BINARY narrowing
    # kernel: real in, exact Integer out, which NDBinaryKernel could not express,
    # so Quotient[{1.,2.,3.,4.}, 2] gave {0.,1.,1.,2.} on the buffer against
    # {0,1,1,2} on the List. NDBinaryKernel now carries the same to_int trio as
    # NDUnaryKernel and Quotient supplies both arms, so it is no longer an
    # exception -- and neither is Mod, which supplies the int64 arm.
    # GEO-1 geometry heads (2026-08-27). The is_ndarray() hits in
    # src/geometry.c are the VISIBLE-NDArray argument path (Polygon[NDArray[...]],
    # ConvexHullRegion[NDArray[...]]), which these heads read directly so such an
    # argument is never left unevaluated.
    #
    # They must stay OFF the AWARE list, and the reason is about the PACKED-list
    # form, not the visible one -- the two behave differently and it is worth
    # being exact, because an earlier version of this note ran them together:
    #   * PACKED list (NDT_INT64, present_as LIST): materialising it into boxed
    #     Exprs is what keeps the answer EXACT. Verified: Area of a packed
    #     integer point list gives 20, identical to the same points as a literal
    #     nested List. Opting into AWARE would hand the head a float64-shaped
    #     buffer and silently downgrade that to 20.0.
    #   * VISIBLE NDArray[...]: float64 BY CONSTRUCTION -- NDArray[{{0,0},...}]
    #     stores and prints 0.0, so there is no exactness left to preserve and a
    #     machine answer is correct. This matches the established behaviour of
    #     existing heads (Total[NDArray[{1,2,3}]] is 6.0 while Total[{1,2,3}] is
    #     6); it is not a geometry-specific divergence.
    # geometry.c additionally reads a genuinely NDT_INT64 buffer exactly, so an
    # int64 buffer that ever reaches these heads un-materialised still agrees.
    #
    # These heads are also outside check-compile-coverage's scope by
    # construction, so no Compile EXEMPT/BASELINE entry is needed: that audit
    # builds its probe list from src/ndkernels.c kernels and pack.c's AWARE
    # list, and these have neither. They are structural heads (a Polygon in, a
    # scalar or a region out), not element-wise numeric maps.
    #
    # NOTE on attribution: this script maps a fast-path hit to a head by scanning
    # forward from each `Expr* NAME(` definition, so an is_ndarray() call inside a
    # SHARED static helper is attributed to whichever builtin happens to follow
    # it. All five heads are listed because the real answer is "all five share
    # one reader", not because five separate hits were found.
    "Area": "geometry head; packed args must materialise to stay exact, and the "
    "visible NDArray form is float64 by construction (GEO-1)",
    "Perimeter": "as Area (GEO-1)",
    "RegionCentroid": "as Area (GEO-1)",
    "RegionMember": "as Area (GEO-1)",
    "ConvexHullRegion": "as Area (GEO-1)",
    "LeafCount": "counts a packed list as ONE node (1 against 5 for a "
    "4-element vector), which would perturb Simplify's complexity "
    "metric -- the reason it was excluded by design",
    "Series": "has no NDArray kernel and needs none: a machine buffer is free of "
    "the expansion variable, so the expansion IS the argument, returned "
    "verbatim. Since v0.236 Series no longer holds its first argument, so "
    "a packed List threads element-wise instead of arriving whole -- same "
    "answer, and a visible NDArray still comes back unchanged",
    "SortBy": "its NDArray path does not sort -- SortBy[buffer, Abs] returns the "
    "input unchanged. A live gap on the VISIBLE NDArray surface too, "
    "but fixing it is a sort change, not a packing one",
    "ReverseSortBy": "delegates to SortBy, so it inherits that gap",
    "MinimalBy": "flagged only by this script's intra-file call-graph "
    "propagation from src/sort.c; maximal_minimal_by walks "
    "data.function.args directly and has no NDArray handling at all",
    "MaximalBy": "as MinimalBy",
    # The pattern-matching family, added 2026-08-01. Each gained an is_ndarray
    # test in src/patterns.c -- but it is a MATERIALISE guard, not a fast path:
    # a visible NDArray exposes no args[] for the matcher to walk, so
    # MemberQ[NDArray[Range[1., 300.]], 5.] answered False. They must NOT go on
    # AWARE: they have no buffer path to reach, and opting in would stop the gate
    # materialising the packed form, which is the only reason that form has ever
    # been right. This is the marker heuristic's other blind spot -- it cannot
    # tell "reads the buffer" from "refuses the buffer".
    "Cases": "is_ndarray in patterns.c is a materialise guard for the VISIBLE "
    "surface, not a fast path; the packed form must keep being "
    "materialised by the gate",
    # MemberQ left this list (2026-12-14): it is on AWARE/INT64_OK with a real
    # buffer path (an atomic literal scanned on the machine words) and
    # materialises its packed arguments itself for every other form.
    "Position": "as Cases",
    "FirstPosition": "as Cases (delegates to Position; added v0.155)",
    "FirstCase": "as Cases",
    "DeleteCases": "as Cases",
    "FreeQ": "as Cases, in funcprog.c",
    # src/assoc_ops.c (ops_delist_visible): structural heads over arbitrary
    # elements, whose is_ndarray test only materialises a VISIBLE NDArray.
    "Discard": "as Cases (predicate test per element, like Select), in assoc_ops.c",
    # src/funcprog.c builtin_apply: f @@@ m packs a PRIVATE copy of the rows the
    # gate has already materialised (pack_force) to evaluate the Table that is
    # @@@'s definition; it never receives a buffer, so it must not opt in.
    "Apply": "reads a private packed copy of the materialised rows (f @@@ m), in funcprog.c",
    "CountDistinct": "as Cases, in assoc_ops.c; a Tally-backed buffer path would "
    "need Compile[] lowering too, so it is left to the packed/Compile work",
    "CountDistinctBy": "as Cases (applies an arbitrary f per element), in assoc_ops.c",
    "SubsetQ": "as Cases (SameQ membership over arbitrary elements), in assoc_ops.c",
    "FlattenAt": "its is_ndarray in src/list/flatten_at.c is a materialise "
    "guard, not a fast path: a visible NDArray is atomic so the "
    "position walker cannot descend into it, and flattening one "
    "row of a rectangular array yields a RAGGED list that must "
    "never be repacked (unlike MapAt, whose result stays "
    "rectangular). Must NOT go on AWARE -- it has no buffer path "
    "to reach, and opting in would stop the gate materialising a "
    "packed-List argument, which is exactly the plain args[] the "
    "walker needs",
    "FindClusters": "its is_ndarray in src/list/find_clusters.c is a materialise "
    "guard for the VISIBLE surface, not a fast path. Everything "
    "downstream is Expr-centric and not incidentally so: the exact "
    "MST orders Rationals and bigints through internal_subtract, "
    "the boundary set compares ELEMENTS because 2^60 and 2^60+1 "
    "are distinct yet project to the same double, and the result "
    "is built from the input elements themselves -- that exactness "
    "is why one-dimensional answers are exact. Must NOT go on "
    "AWARE: opting in would stop the gate materialising a packed "
    "List, which is exactly the plain args[] all of that needs. "
    "Machine speed is already had without it -- every value in an "
    "NDArray is machine by construction, so fc_all_machine is true "
    "and fc_build_mst_machine runs, the same builder a machine "
    "List takes",
    "Sum": "HoldAll, so a packed value never arrives as a top-level ARGUMENT -- "
    "the gate has nothing to materialise. Its is_ndarray call is a probe "
    "on the already-evaluated body (sum_body_is_array, which decides "
    "whether the closed-form stage is worth attempting), not a dispatch "
    "on an argument. This is the marker heuristic's blind spot: it cannot "
    "tell 'notices the tag' from 'dispatches on the tag'",
    # The vector-analysis operators, added 2026-08-17. Each notices EXPR_NDARRAY
    # in src/vectoranal.c's normalized_copy, but only to UNPACK a visible NDArray
    # field to a plain nested List: the whole operator is Expr-centric, assembling
    # D[...] calls over the field's elements and reducing them with a single
    # evaluate(), so there is no buffer path to reach. The marker heuristic cannot
    # tell "unpacks the tag" from "dispatches on the tag" -- the same blind spot
    # the Cases / FlattenAt family sits in.
    "Grad": "its EXPR_NDARRAY test in src/vectoranal.c (normalized_copy) is a "
    "materialise guard, not a fast path: a visible NDArray field is unpacked "
    "to a plain nested List so the operator can assemble D[f, {{vars}}] and "
    "reduce it with evaluate(). Must NOT go on AWARE -- there is no buffer "
    "path, and opting in would stop the gate materialising a packed-List "
    "field, which is exactly the plain args[] the D-assembly walks",
    "Div": "as Grad -- normalized_copy unpacks a visible NDArray field, then the "
    "divergence is assembled from D[...] and reduced by evaluate(); no buffer "
    "path",
    "Curl": "as Grad -- normalized_copy unpacks a visible NDArray field, then the "
    "Levi-Civita curl is assembled from D[...] and reduced by evaluate(); no "
    "buffer path",
    "Laplacian": "as Grad -- normalized_copy unpacks a visible NDArray field, then "
    "Sum_i D[f, {x_i, 2}] is assembled and reduced by evaluate(); no buffer path",
    # Message guards, not fast paths (Wave 5): the is_ndarray test only keeps a
    # visible NDArray argument's decline silent instead of reporting it.
    "ConstantArray": "is_ndarray only keeps a visible NDArray dimension spec "
    "out of ConstantArray::ilsmn; no buffer path",
    "Pick": "is_ndarray only keeps a visible NDArray operand out of "
    "Pick::incomp; no buffer path, the packed form stays materialised by the gate",
    "Subsets": "the EXPR_NDARRAY test only keeps a visible NDArray (or sparse) "
    "argument out of Subsets::normal; no buffer path",
}


def read(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def all_sources():
    for dirpath, _dirs, files in os.walk(SRC):
        if os.sep + "external" in dirpath:
            continue
        for fn in files:
            if fn.endswith(".c"):
                yield os.path.join(dirpath, fn)


def builtin_registry():
    """builtin C function name -> registered Mathilda head name."""
    reg = {}
    pat = re.compile(
        r'symtab_add_builtin\(\s*"([A-Za-z$][A-Za-z0-9$]*)"\s*,\s*'
        r"([A-Za-z_][A-Za-z0-9_]*)\s*\)",
        re.S,
    )
    pat_sym = re.compile(
        r"symtab_add_builtin\(\s*SYM_([A-Za-z0-9_]+)\s*,\s*"
        r"([A-Za-z_][A-Za-z0-9_]*)\s*\)",
        re.S,
    )
    for path in all_sources():
        text = read(path)
        for name, fn in pat.findall(text):
            reg[fn] = name
        for name, fn in pat_sym.findall(text):
            reg.setdefault(fn, name)
    return reg


FN_DEF = re.compile(r"^(?:static\s+)?Expr\*\s*([A-Za-z_][A-Za-z0-9_]*)\s*\(", re.M)

# Evidence, inside a builtin's body, that the head has an NDArray fast path.
#
# The first group is the shared dispatch/degrade helpers. The second group is a
# DIRECT test on the tag, and leaving it out was a false negative that cost a
# real one: src/fourier.c tests `data->type == EXPR_NDARRAY` and calls
# machine_path_ndarray, a complete fast path -- but it uses none of the shared
# helpers, so the audit passed while Fourier[packedList] ran 15.7x slower than
# Fourier[NDArray[...]] on identical data. Any way of noticing the tag counts.
DISPATCH_MARKERS = (
    "linalg_call_has_ndarray",
    "ndstruct_call_has_ndarray",
    "ndstruct_delist_repack",
    "ndarray_delist_and_reeval",
    "linalg_delist_and_reeval",
    "is_ndarray(",
    "EXPR_NDARRAY",
    "is_packed_list(",
)


CALL = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(")


def heads_with_fast_paths(reg):
    """registered head name -> (file, the marker that identified it).

    Attribution is per function, then propagated ONE CALL AT A TIME through the
    file's own static helpers to a fixed point. The propagation is not
    optional: src/fourier.c tests the NDArray tag inside `fourier_compute`, a
    static helper two calls below `builtin_fourier`, so a function-local scan
    credited nothing and Fourier passed the audit while running 15.7x slower on
    a packed list than on the identical visible NDArray.

    Only intra-file calls are followed. A fast path implemented in another
    translation unit is reached through one of the shared helpers in
    DISPATCH_MARKERS, which are matched directly.
    """
    found = {}
    for path in all_sources():
        text = read(path)
        if not any(m in text for m in DISPATCH_MARKERS):
            continue
        bounds = [(m.start(), m.group(1)) for m in FN_DEF.finditer(text)]
        bodies, marked = {}, {}
        for i, (pos, fn) in enumerate(bounds):
            end = bounds[i + 1][0] if i + 1 < len(bounds) else len(text)
            bodies[fn] = text[pos:end]
            for marker in DISPATCH_MARKERS:
                if marker in bodies[fn]:
                    marked[fn] = marker
                    break
        # Propagate: a function that calls a marked function is itself marked.
        changed = True
        while changed:
            changed = False
            for fn, body in bodies.items():
                if fn in marked:
                    continue
                for callee in set(CALL.findall(body)):
                    if callee != fn and callee in marked:
                        marked[fn] = marked[callee]
                        changed = True
                        break
        for fn, marker in marked.items():
            if fn in reg:
                found.setdefault(reg[fn], (os.path.relpath(path, ROOT), marker))
    return found


def kernel_heads():
    """Heads with a registered ND kernel -- implicitly packed_aware."""
    out = set()
    pat = re.compile(r'symtab_set_ndarray_(?:unary|binary)_kernel\(\s*"?([A-Za-z]+)"?')
    # NOT line-anchored: ndkernels_init packs several per line
    # (`REG_U(Floor); REG_U(Ceiling); REG_U(Round);`), and anchoring found only
    # the first of each, which reported the rest as stale NOT_AWARE entries.
    macro = re.compile(r"REG_[UB]\(\s*([A-Za-z0-9_]+)")
    for path in all_sources():
        text = read(path)
        out.update(pat.findall(text))
        out.update(macro.findall(text))
    return out


def strip_comments(text):
    """Remove /* ... */ and // ... so quoted prose in a comment is not mistaken
    for a list entry. It was: a comment inside the NOT_AWARE initialiser reading
    `the "optimisation, not a correctness question" the note below anticipated`
    was parsed as a head named exactly that."""
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", " ", text)


def string_list(text, varname):
    """Parse `static const char* const VARNAME[] = { "A", "B", ... };`."""
    m = re.search(r"\b" + varname + r"\s*\[\s*\]\s*=\s*\{(.*?)\}\s*;", text, re.S)
    if not m:
        return None
    return set(re.findall(r'"([^"]+)"', strip_comments(m.group(1))))


def main():
    pack_c = read(os.path.join(SRC, "pack.c"))
    aware = string_list(pack_c, "AWARE")
    not_aware = string_list(pack_c, "NOT_AWARE")
    int64_ok = string_list(pack_c, "INT64_OK")
    if aware is None or not_aware is None or int64_ok is None:
        print(
            "ERROR: could not parse the AWARE / NOT_AWARE / INT64_OK lists in "
            "src/pack.c -- has their shape changed?",
            file=sys.stderr,
        )
        return 2

    reg = builtin_registry()
    fast = heads_with_fast_paths(reg)
    kernels = kernel_heads()

    # symtab_set_ndarray_*_kernel sets packed_aware itself, so a head with a
    # registered kernel is aware WITHOUT appearing in the AWARE list -- and is
    # un-aware only by appearing in NOT_AWARE. Both checks below have to reason
    # about the effective set, not the literal list; UnitStep, which is aware
    # purely through its kernel, was reported as a problem when they did not.
    effective_aware = (aware | kernels) - not_aware

    problems = []

    # (1) A head with an NDArray dispatch that is not aware and not exempt.
    for head, (path, marker) in sorted(fast.items()):
        if head in effective_aware or head in EXEMPT:
            continue
        problems.append(
            f"{head}: has an NDArray fast path ({marker} in {path}) but is not in\n"
            f"    src/pack.c's AWARE list, so the gate materialises the buffer "
            f"before it can be used.\n"
            f"    Add it to AWARE, or add it to EXEMPT in this script with a reason."
        )

    # (2) INT64_OK implies packed_aware; an entry that is not aware does nothing.
    for head in sorted(int64_ok - effective_aware):
        if head in EXEMPT:
            continue
        problems.append(
            f"{head}: is in INT64_OK but not in AWARE. INT64_OK is the narrower "
            f"claim and\n    has no effect without the broader one."
        )

    # (3) A head cleared by NOT_AWARE with no registered kernel has nothing to
    #     clear. That is harmless (clearing an unset bit is a no-op) and is
    #     sometimes deliberate belt-and-braces, so it is reported as a NOTE
    #     rather than a failure -- but it is worth seeing, because it also
    #     describes an entry that has drifted away from the code it guards.
    notes = [
        f"{h}: in NOT_AWARE but has no registered ND kernel -- the clear is "
        f"a no-op (defensive, or stale)"
        for h in sorted(not_aware - kernels)
    ]

    print(
        f"scanned {len(reg)} registered builtins; "
        f"{len(fast)} have an NDArray dispatch, "
        f"{len(kernels)} have an ND kernel"
    )
    print(
        f"AWARE={len(aware)}  NOT_AWARE={len(not_aware)}  INT64_OK={len(int64_ok)}  "
        f"EXEMPT={len(EXEMPT)}"
    )

    for n in notes:
        print("  note: " + n)

    if problems:
        print("\npacked-aware audit FAILED:\n", file=sys.stderr)
        for p in problems:
            print("  " + p + "\n", file=sys.stderr)
        print(
            f"{len(problems)} problem(s). See docs/design/packed_arrays.md.",
            file=sys.stderr,
        )
        return 1

    print(
        "OK: every head with an NDArray fast path opts in (or is exempt with a reason)."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
