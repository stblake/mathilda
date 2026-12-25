/* test_sciio_mtx.inc -- Matrix Market Import / Export (included by
 * tests/test_sciio.c).
 *
 * Every check is Mathilda source that must evaluate to True ("$D" is the
 * scratch directory). Round trips cover every field (real, integer, complex,
 * pattern) x every storage (general, symmetric, skew-symmetric, Hermitian),
 * sparse and dense (array) layouts, exact values written as reals, rank-1
 * vectors, empty, 1 x 1, rectangular and huge-index matrices; the reader is
 * checked on hand-written files (expansion of symmetric storage, the stored
 * triangle, pattern files, duplicates first-wins and summed, explicit zeros,
 * unsorted input, non-finite values, CRLF, Fortran exponents); every
 * malformed-input path must give Import::mtxbad (or the named message) and
 * $Failed, never a matrix. Matrix Market needs no library, so nothing here is
 * conditional. */
static void sciio_mtx_tests(void)
{
    SCIIO_TRUE("(mtxW[n_, s_] := Module[{st = OpenWrite[\"$D\" <> n]}, WriteString[st, s]; Close[st]; \"$D\" <> n]; True)");
    SCIIO_TRUE("(mtxRT[x_, opts___] := Import[Export[\"$D\" <> \"rt.mtx\", x, opts]]; True)");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->1.5, {2,3}->-2.25, {3,1}->4.*^-300, {3,4}->1.*^300}, {3,4}, 0.]}, mtxRT[s] === s]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->3, {2,3}->-7, {3,1}->123456789012345}, {3,4}]}, mtxRT[s] === s]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->1.5+2.5*I, {2,3}->-2.-1.*I}, {3,4}, 0.]}, mtxRT[s] === s]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->2., {2,1}->3., {1,2}->3., {3,3}->-1.}, {3,3}, 0.]}, mtxRT[s] === s && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"Symmetric\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{2,1}->3, {1,2}->-3, {3,2}->5, {2,3}->-5}, {3,3}]}, mtxRT[s] === s && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"SkewSymmetric\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->2., {2,1}->3.+1.*I, {1,2}->3.-1.*I}, {2,2}, 0.]}, mtxRT[s] === s && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"Hermitian\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->2.+1.*I, {2,1}->3.+1.*I, {1,2}->3.+1.*I}, {2,2}, 0.]}, mtxRT[s] === s && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"Symmetric\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{2,1}->1.+2.*I, {1,2}->-1.-2.*I}, {2,2}, 0.]}, mtxRT[s] === s && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"SkewSymmetric\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->2., {2,1}->3., {1,2}->3.}, {2,2}, 0.]}, mtxRT[s, \"MatrixStructure\" -> \"General\"] === s && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"General\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,2}->2., {2,1}->3.}, {2,2}, 0.]}, Export[\"$D\" <> \"p.mtx\", s, \"DataFormat\" -> \"Pattern\"]; Normal[Import[\"$D\" <> \"p.mtx\"]] === {{0, 1}, {1, 0}} && Import[\"$D\" <> \"p.mtx\", \"DataFormat\"] == \"Pattern\"]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->3, {2,2}->4}, {2,2}]}, Export[\"$D\" <> \"w.mtx\", s, \"DataFormat\" -> \"Real\"]; Import[\"$D\" <> \"w.mtx\"] === SparseArray[{{1,1}->3., {2,2}->4.}, {2,2}, 0.]]");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", SparseArray[{{1,1}->3.5}, {2,2}], \"DataFormat\" -> \"Integer\"]] === $Failed");
    SCIIO_TRUE("With[{s = SparseArray[{{1,2}->1/3, {2,1}->2}, {2,2}]}, Normal[mtxRT[s]] === {{0., N[1/3]}, {2., 0.}}]");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", SparseArray[{{1,2}->x}, {2,2}]]] === $Failed");
    SCIIO_TRUE("(Export[\"$D\" <> \"v.mtx\", SparseArray[{2->2., 5->1.}, {6}]]; Import[\"$D\" <> \"v.mtx\", \"Dimensions\"] == {6, 1} && Normal[Import[\"$D\" <> \"v.mtx\"]] === {{0.}, {2.}, {0.}, {0.}, {1.}, {0.}})");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", SparseArray[{1->2.}, {3}, 1.]]] === $Failed");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", SparseArray[{{1,1,1}->2.}, {2,2,2}]]] === $Failed");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", SparseArray[{{1,2}->2.}, {2,2}], \"MatrixStructure\" -> \"Symmetric\"]] === $Failed");
    SCIIO_TRUE("With[{m = {{1., 2., 3.}, {4., 5., 6.}}}, mtxRT[m] === m && Import[\"$D\" <> \"rt.mtx\", \"Header\"][\"Format\"] == \"array\"]");
    SCIIO_TRUE("With[{m = {{1, 2}, {2, 5}}}, mtxRT[m] === m && PackedArrayQ[Import[\"$D\" <> \"rt.mtx\"]] && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"Symmetric\"]");
    SCIIO_TRUE("With[{m = {{0., 2.}, {-2., 0.}}}, mtxRT[m] === m && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"SkewSymmetric\"]");
    SCIIO_TRUE("With[{m = {{1., 2.+1.*I}, {2.-1.*I, 3.}}}, mtxRT[m] === m && Import[\"$D\" <> \"rt.mtx\", \"MatrixStructure\"] == \"Hermitian\"]");
    SCIIO_TRUE("With[{m = {{1.5, 0.}, {0., 2.5}}}, Export[\"$D\" <> \"c.mtx\", m, \"MatrixFormat\" -> \"Coordinate\"]; Import[\"$D\" <> \"c.mtx\"] === SparseArray[m] && Import[\"$D\" <> \"c.mtx\", \"NonzeroCount\"] == 2]");
    SCIIO_TRUE("With[{m = NDArray[{{1.5, 2.5}, {3.5, 4.5}}, DataType -> \"float32\"]}, Normal[mtxRT[m]] === {{1.5, 2.5}, {3.5, 4.5}}]");
    SCIIO_TRUE("With[{m = ToNDArray[N[Partition[Range[12], 4]]]}, mtxRT[m] === Normal[m]]");
    SCIIO_TRUE("mtxRT[{1., 2., 3.}] === {{1.}, {2.}, {3.}}");
    SCIIO_TRUE("Head[Import[Export[\"$D\" <> \"nd.mtx\", {{1., 2.}, {3., 4.}}], \"ArrayType\" -> \"NDArray\"]] === NDArray");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", {{1, 2}, {3}}]] === $Failed");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"w.mtx\", {{\"a\", \"b\"}}]] === $Failed");
    SCIIO_TRUE("(Export[\"$D\" <> \"t.mtx\", SparseArray[{{1,1}->0.1, {1,2}->1/3., {2,2}->1.*^-310}, {2,2}, 0.]]; StringContainsQ[ReadString[\"$D\" <> \"t.mtx\"], \"1 1 0.1\\n\"] && Import[\"$D\" <> \"t.mtx\"][[2,2]] == 1.*^-310)");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->1., {3,1}->2., {1,4}->3., {2,2}->4.}, {3,4}, 0.]}, Export[\"$D\" <> \"cm.mtx\", s, \"EntryOrder\" -> \"ColumnMajor\"]; Import[\"$D\" <> \"cm.mtx\"] === s && StringContainsQ[ReadString[\"$D\" <> \"cm.mtx\"], \"3 4 4\\n1 1 1\\n3 1 2\\n2 2 4\\n1 4 3\\n\"]]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,1}->1., {3,1}->2., {1,3}->2., {2,3}->-5., {3,2}->-5., {3,3}->9.}, {3,3}, 0.]}, Export[\"$D\" <> \"cm.mtx\", s, \"EntryOrder\" -> \"ColumnMajor\"]; Import[\"$D\" <> \"cm.mtx\"] === s && StringContainsQ[ReadString[\"$D\" <> \"cm.mtx\"], \"symmetric\\n3 3 4\\n1 1 1\\n3 1 2\\n3 2 -5\\n3 3 9\\n\"]]");
    SCIIO_TRUE("With[{s = SparseArray[{{3,1}->2., {1,3}->-2., {2,3}->-5., {3,2}->5.}, {3,3}, 0.]}, Export[\"$D\" <> \"cm.mtx\", s, \"EntryOrder\" -> \"ColumnMajor\"]; Import[\"$D\" <> \"cm.mtx\"] === s]");
    SCIIO_TRUE("Quiet[Export[\"$D\" <> \"cm.mtx\", SparseArray[{{1,1}->1.}, {2,2}, 0.], \"EntryOrder\" -> \"Diagonal\"]] === $Failed");
    SCIIO_TRUE("(Export[\"$D\" <> \"cm.mtx\", SparseArray[{{1,1}->1.}, {1,1}, 0.], \"Comments\" -> {\"first line\", \"second\"}]; Import[\"$D\" <> \"cm.mtx\", \"Comments\"] === {\"first line\", \"second\"})");
    SCIIO_TRUE("(Export[\"$D\" <> \"cm.mtx\", SparseArray[{{1,1}->1.}, {1,1}, 0.], \"Comments\" -> \"one\"]; Import[\"$D\" <> \"cm.mtx\", \"Comments\"] === {\"one\"})");
    SCIIO_TRUE("mtxRT[SparseArray[{{1,1}->-4.5}, {1,1}, 0.]] === SparseArray[{{1,1}->-4.5}, {1,1}, 0.]");
    SCIIO_TRUE("With[{s = SparseArray[{{1,7}->1., {4,2}->2.}, {4,9}, 0.]}, mtxRT[s] === s]");
    SCIIO_TRUE("mtxRT[SparseArray[{}, {3, 4}, 0.]] === SparseArray[{}, {3, 4}, 0.]");
    SCIIO_TRUE("Import[mtxW[\"e0.mtx\", \"%%MatrixMarket matrix coordinate real general\\n0 0 0\\n\"]] === {}");
    SCIIO_TRUE("Import[mtxW[\"e1.mtx\", \"%%MatrixMarket matrix coordinate real general\\n3 0 0\\n\"]] === {{}, {}, {}}");
    SCIIO_TRUE("With[{s = SparseArray[{{1, 2^40}->1.5, {2, 1}->-1.}, {2, 2^41}, 0.]}, mtxRT[s] === s]");
    SCIIO_TRUE("Normal[Import[mtxW[\"sym.mtx\", \"%%MatrixMarket matrix coordinate real symmetric\\n% comment one\\n%second\\n3 3 3\\n1 1 1.0\\n2 1 2.0\\n3 3 3.5\\n\"]]] === {{1., 2., 0.}, {2., 0., 0.}, {0., 0., 3.5}}");
    SCIIO_TRUE("Import[\"$D\" <> \"sym.mtx\", \"Comments\"] === {\" comment one\", \"second\"}");
    SCIIO_TRUE("Normal[Import[\"$D\" <> \"sym.mtx\", \"MatrixStructure\" -> \"Stored\"]] === {{1., 0., 0.}, {2., 0., 0.}, {0., 0., 3.5}}");
    SCIIO_TRUE("Lookup[Import[\"$D\" <> \"sym.mtx\", \"Summary\"], {\"Format\", \"Layout\", \"Dimensions\", \"NonzeroCount\", \"DataFormat\", \"MatrixStructure\", \"FileSize\"}] === {\"MTX\", \"Coordinate\", {3, 3}, 3, \"Real\", \"Symmetric\", 100}");
    SCIIO_TRUE("Import[\"$D\" <> \"sym.mtx\", \"Header\"] === <|\"Object\" -> \"matrix\", \"Format\" -> \"coordinate\", \"Field\" -> \"real\", \"Symmetry\" -> \"symmetric\"|>");
    SCIIO_TRUE("Import[\"$D\" <> \"sym.mtx\", \"Elements\"] === {\"Comments\", \"Data\", \"DataFormat\", \"Dimensions\", \"Header\", \"MatrixStructure\", \"NonzeroCount\", \"Summary\"}");
    SCIIO_TRUE("Import[mtxW[\"pat.mtx\", \"%%MatrixMarket matrix coordinate pattern general\\n2 2 2\\n1 1\\n2 1\\n\"]] === SparseArray[{{1,1}->1, {2,1}->1}, {2,2}]");
    SCIIO_TRUE("Normal[Import[mtxW[\"patsym.mtx\", \"%%MatrixMarket matrix coordinate pattern symmetric\\n2 2 1\\n2 1\\n\"]]] === {{0, 1}, {1, 0}}");
    SCIIO_TRUE("Import[mtxW[\"arr.mtx\", \"%%MatrixMarket matrix array real general\\n2 3\\n1\\n2\\n3\\n4\\n5\\n6\\n\"]] === {{1., 3., 5.}, {2., 4., 6.}}");
    SCIIO_TRUE("Import[mtxW[\"arrsk.mtx\", \"%%MatrixMarket matrix array integer skew-symmetric\\n3 3\\n1\\n2\\n3\\n\"]] === {{0, -1, -2}, {1, 0, -3}, {2, 3, 0}}");
    SCIIO_TRUE("Import[mtxW[\"arrh.mtx\", \"%%MatrixMarket matrix array complex hermitian\\n2 2\\n1 0\\n2 3\\n4 0\\n\"]] === {{1., 2.-3.*I}, {2.+3.*I, 4.}}");
    SCIIO_TRUE("Normal[Import[mtxW[\"herm.mtx\", \"%%MatrixMarket matrix coordinate complex hermitian\\n2 2 2\\n1 1 1.0 0\\n2 1 2.0 3.0\\n\"]]] === {{1., 2.-3.*I}, {2.+3.*I, 0.}}");
    SCIIO_TRUE("Normal[Import[mtxW[\"skew.mtx\", \"%%MatrixMarket matrix coordinate integer skew-symmetric\\n3 3 1\\n2 1 5\\n\"]]] === {{0, -5, 0}, {5, 0, 0}, {0, 0, 0}}");
    SCIIO_TRUE("Normal[Import[mtxW[\"cskew.mtx\", \"%%MatrixMarket matrix coordinate complex skew-symmetric\\n2 2 1\\n2 1 1 2\\n\"]]] === {{0., -1.-2.*I}, {1.+2.*I, 0.}}");
    SCIIO_TRUE("Normal[Import[mtxW[\"dup.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 3\\n1 1 1.0\\n1 1 2.0\\n2 2 5\\n\"]]] === {{1., 0.}, {0., 5.}}");
    SCIIO_TRUE("Normal[Import[\"$D\" <> \"dup.mtx\", \"DuplicateEntries\" -> \"Sum\"]] === {{3., 0.}, {0., 5.}}");
    SCIIO_TRUE("Normal[Import[\"$D\" <> \"dup.mtx\"]] === Normal[SparseArray[{{1,1}->1., {1,1}->2., {2,2}->5.}, {2,2}, 0.]]");
    SCIIO_TRUE("Normal[Import[mtxW[\"dupi.mtx\", \"%%MatrixMarket matrix coordinate integer general\\n2 2 3\\n2 2 4\\n1 2 7\\n2 2 -4\\n\"], \"DuplicateEntries\" -> \"Sum\"]] === {{0, 7}, {0, 0}}");
    SCIIO_TRUE("With[{f = mtxW[\"zeros.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 2\\n1 1 0.0\\n2 2 4\\n\"]}, Import[f] === SparseArray[{{2,2}->4.}, {2,2}, 0.] && Import[f, \"NonzeroCount\"] == 2]");
    SCIIO_TRUE("Import[mtxW[\"shuf.mtx\", \"%%MatrixMarket matrix coordinate real general\\n3 3 4\\n3 1 4\\n1 3 2\\n2 2 3\\n1 1 1\\n\"]] === SparseArray[{{1,1}->1., {1,3}->2., {2,2}->3., {3,1}->4.}, {3,3}, 0.]");
    SCIIO_TRUE("Normal[Import[mtxW[\"nan.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 2\\n1 1 nan\\n2 2 -inf\\n\"]]] === {{Indeterminate, 0.}, {0., DirectedInfinity[-1]}}");
    SCIIO_TRUE("Import[mtxW[\"crlf.mtx\", \"%%MatrixMarket matrix coordinate real general\\r\\n%c\\r\\n2 2 2\\r\\n1 1 1.5D2\\r\\n\\r\\n2 2 -2.5e-3\\r\\n\"]] === SparseArray[{{1,1}->150., {2,2}->-0.0025}, {2,2}, 0.]");
    SCIIO_TRUE("Import[mtxW[\"case.mtx\", \"%%matrixmarket MATRIX Coordinate Real General\\n1 1 1\\n1 1 7\\n\"]] === SparseArray[{{1,1}->7.}, {1,1}, 0.]");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"trunc.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 2\\n1 1 1.0\\n2 \"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"trunc.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"trunc2.mtx\", \"%%MatrixMarket matrix coordinate real general\\n3 3 3\\n1 1 1.0\\n2 2 2.0\\n3 3\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"trunc2.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"badban.mtx\", \"%%MatrixMarkt matrix coordinate real general\\n2 2 1\\n1 1 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"badban.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"badfield.mtx\", \"%%MatrixMarket matrix coordinate quaternion general\\n2 2 1\\n1 1 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"badfield.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"badsize.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 x 1\\n1 1 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"badsize.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"nosize.mtx\", \"%%MatrixMarket matrix coordinate real general\\n% only comments\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"nosize.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"oorrow.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 2\\n1 1 1.0\\n3 1 2.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"oorrow.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"oorcol.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 1\\n1 0 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"oorcol.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"few.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 3\\n1 1 1.0\\n2 2 1.0\\n\\n\\n\\n\\n\\n\\n\\n\\n\\n\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"few.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"many.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 1\\n1 1 1.0\\n2 2 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"many.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"badval.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 1\\n1 1 abc\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"badval.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"trail.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 1\\n1 1 1.0 junk\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"trail.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"intovf.mtx\", \"%%MatrixMarket matrix coordinate integer general\\n2 2 1\\n1 1 99999999999999999999\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"intovf.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"nonsq.mtx\", \"%%MatrixMarket matrix coordinate real symmetric\\n2 3 1\\n1 1 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"nonsq.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"skewdiag.mtx\", \"%%MatrixMarket matrix coordinate real skew-symmetric\\n2 2 1\\n1 1 1.0\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"skewdiag.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"bignnz.mtx\", \"%%MatrixMarket matrix coordinate real general\\n2 2 1000000000000\\n1 1 1\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"bignnz.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"arrfew.mtx\", \"%%MatrixMarket matrix array real general\\n2 2\\n1\\n2\\n3\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"arrfew.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"patarr.mtx\", \"%%MatrixMarket matrix array pattern general\\n2 2\\n\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"patarr.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[mtxW[\"empty.mtx\", \"\"]], \"msg\", Import::mtxbad]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"empty.mtx\"]] === $Failed");
    SCIIO_TRUE("Quiet[Check[Import[\"$D\" <> \"missing-file.mtx\"], \"msg\", Import::nffil]] === \"msg\"");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"sym.mtx\", \"NoSuchElement\"]] === $Failed");
    SCIIO_TRUE("Quiet[Import[\"$D\" <> \"sym.mtx\", \"DuplicateEntries\" -> \"Average\"]] === $Failed");
    SCIIO_TRUE("Import[\"$D\" <> \"sym.mtx\", \"MTX\"] === Import[\"$D\" <> \"sym.mtx\"] && Import[\"$D\" <> \"sym.mtx\", {\"MatrixMarket\", \"Dimensions\"}] == {3, 3}");
    SCIIO_TRUE("With[{s = SparseArray[{{1,2}->2.5}, {2,3}, 0.]}, Import[Export[\"$D\" <> \"x.mm\", s]] === s]");
}
