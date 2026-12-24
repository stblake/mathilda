/* test_eigensystem.c -- Eigensystem (src/linalg/eigen.c, ndla_eigensystem in
 * eigen_direct.c, the WANT_BOTH arms of the eigen kernels).
 *
 * The contract: Eigensystem[args] == {Eigenvalues[args], Eigenvectors[args]}
 * in order and pairing, every A . v == lambda v, for every precision class,
 * argument form (k, -k, UpTo[k], {m, a}) and Method; reference answers pinned
 * where Mathilda prints the same form; messages; storage. */

#include "test_dense_heads.h"

/* Eigensystem[args] agrees with the separate heads (values to `tol`; vectors
 * exactly-or-to-`tol`, both from the same kernels) and pairs correctly. */
static void chk_es(const char* args, const char* tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{es = Eigensystem[%s], ev = Eigenvalues[%s], vc = Eigenvectors[%s]}, "
             "Length[es] == 2 && Length[es[[1]]] == Length[ev] && Length[es[[2]]] == Length[vc] && "
             "Max[Append[Abs[N[es[[1]] - ev]], 0]] <= %s && "
             "Max[Append[Flatten[Abs[N[Abs[es[[2]]] - Abs[vc]]]], 0]] <= %s]",
             args, args, args, tol, tol);
    chk_true(buf);
}

/* A . v == lambda v for each pair of Eigensystem[m]. */
static void chk_pairs(const char* m, const char* tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{mm = %s, es}, es = Eigensystem[mm]; "
             "Max[Table[Norm[mm . es[[2, i]] - es[[1, i]] es[[2, i]]], {i, Length[es[[1]]]}]] <= %s]",
             m, tol);
    chk_true(buf);
}

static void test_exact(void) {
    chk_if("Eigensystem[{{2,1},{1,2}}]", "{{3, 1}, {{1, 1}, {-1, 1}}}");
    chk_if("Eigensystem[{{1,1},{0,1}}]", "{{1, 1}, {{1, 0}, {0, 0}}}");
    chk_if("Eigensystem[{{0,1},{-1,0}}]", "{{I, -I}, {{-I, 1}, {I, 1}}}");
    chk_true("Simplify[Eigensystem[{{1,2},{3,4}}] - "
             "{{(5 + Sqrt[33])/2, (5 - Sqrt[33])/2}, {{(-3 + Sqrt[33])/6, 1}, {(-3 - Sqrt[33])/6, 1}}}] == "
             "{{0, 0}, {{0, 0}, {0, 0}}}");
    chk_true("Simplify[Eigensystem[{{{1,2},{3,4}},{{2,0},{0,1}}}] - "
             "{{(9 + Sqrt[97])/4, (9 - Sqrt[97])/4}, {{(-7 + Sqrt[97])/12, 1}, {(-7 - Sqrt[97])/12, 1}}}] == "
             "{{0, 0}, {{0, 0}, {0, 0}}}");
    /* exact algebraic eigenpairs come back normalised: the eigenvalue with its
     * content cancelled (3 + Sqrt[2], not (6 + 2 Sqrt[2])/2), each vector
     * component the canonical element of Q(lambda) (no nested fractions, a
     * rationalised denominator; for a Root eigenvalue, each component its own Root) */
    chk_if("Eigensystem[{{1,2},{3,4}}]",
           "{{(5 + Sqrt[33])/2, (5 - Sqrt[33])/2}, {{(-3 + Sqrt[33])/6, 1}, {(-3 - Sqrt[33])/6, 1}}}");
    chk_if("Eigensystem[{{2,1},{1,4}}]", "{{3 + Sqrt[2], 3 - Sqrt[2]}, {{-1 + Sqrt[2], 1}, {-1 - Sqrt[2], 1}}}");
    chk_if("Eigenvalues[{{3,1},{2,3}}]", "{3 + Sqrt[2], 3 - Sqrt[2]}");
    chk_if("Eigenvectors[{{1,2,0},{2,1,1},{0,1,3}}][[1]]",
           "{Root[4 - 4*#1 - 7*#1^2 + 2*#1^3 &, 2], Root[-2 - #1 + 4*#1^2 + #1^3 &, 3], 1}");
    /* each component of a Root eigenvalue's vector is its own Root, so N of
     * the exact answer -- and of what is built from it -- keeps full accuracy:
     * as a polynomial in r = 303.2 the SVD norm of this matrix lost 10 digits */
    chk_true("Module[{v = Eigenvectors[Transpose[{{1,2,3},{4,5,6},{7,8,10}}] . {{1,2,3},{4,5,6},{7,8,10}}]}, "
             "Max[Abs[N[v . v] - N[v . v, 40]]] < 10^-12]");
    chk_pairs("{{1,2,0},{2,1,1},{0,1,3}}", "10^-12");
    chk_pairs("{{2,1},{1,4}}", "10^-12");
    chk_true("Module[{es = Eigensystem[{{1,2,0},{2,1,1},{0,1,3}}]}, "
             "And @@ Table[RootReduce[{{1,2,0},{2,1,1},{0,1,3}} . es[[2, i]] - es[[1, i]] es[[2, i]]] === {0, 0, 0}, {i, 3}]]");
    chk_es("{{1,2},{3,4}}", "0");
    chk_es("{{1,2,3},{4,5,6},{7,8,10}}", "0");
    chk_es("{{1,2,3},{4,5,6},{7,8,10}}, 2", "0");
    chk_es("{{1,2,3},{4,5,6},{7,8,10}}, -1", "0");
    chk_es("{{2,0,0},{0,2,0},{0,0,3}}", "0");
    chk_es("{{{1,2},{3,4}},{{2,0},{0,1}}}", "0");
    chk_es("{{1,2,3},{4,5,6},{7,8,10}}, Cubics -> True", "0");
    /* the reference orders this {{a, b}, {{1, 0}, {0, 1}}}; Mathilda's
     * Eigenvalues orders {b, a} -- Eigensystem follows Eigenvalues, paired */
    chk_es("{{a,0},{0,b}}", "0");
    chk_true("Module[{es = Eigensystem[{{a,0},{0,b}}]}, "
             "Simplify[{{a,0},{0,b}} . es[[2,1]] - es[[1,1]] es[[2,1]]] == {0, 0}]");
    chk_true("Module[{es = Eigensystem[{{a,b},{c,d}}]}, "
             "Simplify[{{a,b},{c,d}} . es[[2,1]] - es[[1,1]] es[[2,1]]] == {0, 0}]");
}

static void test_machine(void) {
    chk_true("Max[Abs[Flatten[Eigensystem[{{1.,2.},{3.,4.}}] - {{5.372281323269014, -0.3722813232690143}, "
             "{{-0.41597355791928425, -0.9093767091321241}, {-0.8245648401323938, 0.5657674649689923}}}]]] < 10.^-14");
    chk_true("Max[Abs[Flatten[Eigensystem[{{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}, 2] - "
             "{{16.707493316124747, -0.9057401795217573}, {{-0.22351335772785175, -0.5039456275263902, -0.8343144391740168}, "
             "{-0.8658457814289262, 0.08565120135087341, 0.4929248974122573}}}]]] < 10.^-13");
    chk_true("Max[Abs[Flatten[Eigensystem[{{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}, -1] - "
             "{{0.19824686339700862}, {{0.27829648598057294, -0.8318468022052949, 0.4801895079566917}}}]]] < 10.^-13");
    chk_true("Length[Eigensystem[{{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}, UpTo[5]][[1]]] == 3");
    chk_true("Max[Abs[Flatten[Eigensystem[{{1.,2.},{3.,4.}}, UpTo[1]] - "
             "{{5.372281323269014}, {{-0.41597355791928425, -0.9093767091321241}}}]]] < 10.^-14");
    chk_if("Eigensystem[{{1.,2.},{3.,4.}}, 0]", "{{}, {}}");
    chk_es("{{1.,2.},{3.,4.}}", "10.^-14");
    chk_es("{{2.,1.},{1.,2.}}", "10.^-14");
    chk_es("{{1.,I},{2.,3.}}", "10.^-14");
    chk_es("{{2., I},{-I, 3.}}", "10.^-14");
    chk_es("{{{1.,2.},{3.,4.}},{{2.,0.},{0.,1.}}}", "10.^-13");
    chk_es("{{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}, 2", "10.^-14");
    chk_es("{{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}, -2", "10.^-14");
    chk_pairs("RandomReal[{-1, 1}, {30, 30}]", "10.^-11");
    chk_pairs("Module[{r = RandomReal[{-1, 1}, {30, 30}]}, r + Transpose[r]]", "10.^-11");
    chk_pairs("RandomComplex[{-1 - I, 1 + I}, {20, 20}]", "10.^-11");
    chk_pairs("Module[{r = RandomComplex[{-1 - I, 1 + I}, {20, 20}]}, r + ConjugateTranspose[r]]", "10.^-11");
    /* the iterative and banded methods return both parts from one run too */
    chk("big = Module[{r = RandomReal[{-1, 1}, {120, 120}]}, r + Transpose[r]]; "
        "band = SparseArray[{Band[{1, 1}] -> 2., Band[{1, 2}] -> -1., Band[{2, 1}] -> -1.}, {60, 60}] // Normal; Null",
        "Null");
    /* Arnoldi: the same Ritz pairs as Eigenvalues / Eigenvectors with the
     * same Method (whose own residual on a clustered spectrum is a known
     * limitation of the Arnoldi kernel, not of Eigensystem) */
    chk_es("big, 3, Method -> \"Arnoldi\"", "0");
    chk_true("Length[Eigensystem[big, 3, Method -> \"Arnoldi\"][[1]]] == 3");
    chk_true("Module[{es = Eigensystem[band, Method -> \"Banded\"]}, "
             "Max[Table[Norm[band . es[[2, i]] - es[[1, i]] es[[2, i]]], {i, 60}]] < 10.^-10]");
    chk_es("band, 4", "10.^-10");
}

/* Complex Hermitian input (packed and boxed) goes through zheevd: REAL
 * eigenvalues, unitary eigenvectors, same order on both surfaces (v0.6221;
 * the packed path used general zgeev and left roundoff imaginary parts). */
static void test_hermitian(void) {
    chk("SeedRandom[4]; hz = With[{c = RandomComplex[{-1 - I, 1 + I}, {80, 80}]}, c + ConjugateTranspose[c]]; "
        "{hv, hx} = Eigensystem[hz]; Null", "Null");
    chk_true("VectorQ[hv, Head[#] === Real &] && VectorQ[Eigenvalues[hz], Head[#] === Real &]");
    chk_true("Max[Abs[Flatten[hz . Transpose[hx] - Transpose[hx] . DiagonalMatrix[hv]]]] < 10.^-12");
    chk_true("Max[Abs[Flatten[Conjugate[hx] . Transpose[hx] - IdentityMatrix[80]]]] < 10.^-13");
    chk_true("OrderedQ[Reverse[Abs[hv]]]");
    chk_true("Max[Abs[Eigenvalues[Developer`FromPackedArray[hz]] - hv]] < 10.^-12");
    chk_true("Eigenvectors[hz] == hx");
    chk_true("Max[Abs[Eigenvalues[{{2., 1. - I}, {1. + I, 3.}}] - {4., 1.}]] < 10.^-14");
}

static void test_mpfr(void) {
    chk_es("N[{{1,2},{3,4}}, 30]", "10.^-25");
    chk_es("N[{{2,1},{1,2}}, 30]", "10.^-25");
    chk_es("N[{{1,I},{2,3}}, 30]", "10.^-25");
    chk_true("Module[{mm = N[{{1,2,3},{4,5,6},{7,8,10}}, 40], es}, es = Eigensystem[mm]; "
             "Precision[es[[1, 1]]] > 35 && "
             "Max[Table[Norm[mm . es[[2, i]] - es[[1, i]] es[[2, i]]], {i, 3}]] < 10^-34]");
}

static void test_storage(void) {
    chk("a = {{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}; s = {{2.,1.,0.},{1.,3.,1.},{0.,1.,4.}}; "
        "z = {{1.,I},{2.,3.}}; Null", "Null");
    chk_true("Normal /@ Eigensystem[NDArray[a]] == {Normal[Eigenvalues[NDArray[a]]], Normal[Eigenvectors[NDArray[a]]]}");
    chk_true("Normal /@ Eigensystem[NDArray[s]] == {Normal[Eigenvalues[NDArray[s]]], Normal[Eigenvectors[NDArray[s]]]}");
    chk_true("Normal /@ Eigensystem[NDArray[z]] == {Normal[Eigenvalues[NDArray[z]]], Normal[Eigenvectors[NDArray[z]]]}");
    chk_true("Max[Abs[Flatten[(Normal /@ Eigensystem[NDArray[a]]) - Eigensystem[a]]]] < 10.^-13");
    chk_true("Eigensystem[Developer`ToPackedArray[a]] == Eigensystem[a]");
    chk_true("Eigensystem[SparseArray[a]] == Eigensystem[a]");
    chk_if("Eigensystem[SparseArray[{{2,1},{1,2}}]]", "{{3, 1}, {{1, 1}, {-1, 1}}}");
}

static void test_messages(void) {
    chk_msg("Eigensystem[{{1.,2.,3.},{4.,5.,6.},{7.,8.,10.}}, 5]", "Eigensystem::take");
    chk_msg("Eigensystem[{{1,2},{3,4}}, x]", "Eigensystem::seqs");
    chk_msg("Eigensystem[{1,2}]", "Eigensystem::matsq");
    chk_msg("Eigensystem[{{1,2,3},{4,5,6}}]", "Eigensystem::matsq");
    chk_if("Attributes[Eigensystem]", "{Protected}");
    /* ragged result: documented Compile decline */
    chk_no_lower("CompileDiagnostics[{{m, _Real, 2}}, Eigensystem[m]]");
}

/* Defective inexact matrices: the vectors of a repeated eigenvalue that are
 * numerically dependent are zero vectors, as in the reference and the exact path
 * (issue #175); diagonalizable / symmetric repeated cases keep a basis.  By
 * default "repeated" means IDENTICAL as a machine number (issue #190):
 * computed eigenvalues that differ by any amount keep both vectors. */
static void test_defective(void) {
    chk_true("Eigenvectors[{{2.,1.},{0.,2.}}] == {{1.,0.},{0.,0.}}");
    chk_true("Eigensystem[{{2.,1.},{0.,2.}}] == {{2.,2.},{{1.,0.},{0.,0.}}}");
    chk_true("Eigenvectors[{{2.,1.,0},{0,2,1},{0,0,2}}] == {{1.,0.,0.},{0.,0.,0.},{0.,0.,0.}}");
    chk_true("Eigenvectors[{{2.,1.+I},{0.,2.}}] == {{1.,0.},{0.,0.}}");
    /* a rotated Jordan block: rounding usually splits the eigenvalue (Apple's
     * libm and LAPACK give 2 +- 5*^-9 I), two different numbers, so two
     * vectors (issue #190).  Whether the split happens depends on the
     * platform's rounding of the rotation and of the eigensolver (glibc +
     * reference LAPACK may return two IDENTICAL eigenvalues), so the check is
     * the contract itself: identical eigenvalues -> a zero second vector,
     * distinct ones -> two unit vectors.  A ZeroTest that calls them equal
     * gives the zero vector on every platform. */
    chk_true("Module[{r = RotationMatrix[0.3], m, ev, v}, "
             "m = r . {{2.,1.},{0.,2.}} . Transpose[r]; "
             "ev = Eigenvalues[m]; v = Eigenvectors[m]; "
             "Norm[v[[1]]] > 0.9 && "
             "If[ev[[1]] === ev[[2]], Norm[v[[2]]] == 0., Norm[v[[2]]] > 0.9]]");
    chk_true("Module[{r = RotationMatrix[0.3], v}, "
             "v = Eigenvectors[r . {{2.,1.},{0.,2.}} . Transpose[r], ZeroTest -> (Abs[#] < 10^-6 &)]; "
             "Norm[v[[2]]] == 0. && Norm[v[[1]]] > 0.9]");
    /* the zero vector closes the eigenvalue-3 group, ahead of the eigenvalue 1 */
    chk_true("Module[{v = Eigenvectors[{{3.,1.,0.},{0.,3.,0.},{0.,0.,1.}}]}, "
             "Norm[v[[1]]] > 0.9 && Norm[v[[2]]] == 0. && Norm[v[[3]]] > 0.9]");
    chk_true("Eigenvectors[{{2.,1.},{0.,2.}}, 1] == {{1.,0.}}");
    /* the same through the packed-array (NDArray) LAPACK route */
    chk_true("Module[{m = N[RotationMatrix[0.3] . {{2,1},{0,2}} . Transpose[RotationMatrix[0.3]]], v, es, two}, "
             "v = Eigenvectors[m]; es = Eigensystem[m]; "
             "two = es[[1, 1]] =!= es[[1, 2]]; "
             "es[[2]] == v && Norm[v[[1]]] > 0.9 && Norm[es[[2, 1]]] > 0.9 && "
             "If[two, Norm[v[[2]]] > 0.9 && Norm[es[[2, 2]]] > 0.9, "
             "Norm[v[[2]]] == 0. && Norm[es[[2, 2]]] == 0.]]");
    chk_true("Module[{m = N[RotationMatrix[0.3] . {{2,1},{0,2}} . Transpose[RotationMatrix[0.3]]], es}, "
             "es = Eigensystem[m, ZeroTest -> (Abs[#] < 10^-6 &)]; "
             "Norm[es[[2, 2]]] == 0. && Norm[es[[2, 1]]] > 0.9]");
    chk_true("Module[{m = Developer`ToPackedArray[{{2.,1.},{0.,2.}}]}, "
             "Developer`PackedArrayQ[m] && Eigenvectors[m] == {{1.,0.},{0.,0.}} && "
             "Eigensystem[m] == {{2.,2.},{{1.,0.},{0.,0.}}}]");
    chk_true("Eigenvectors[{{2. + I, 1.}, {0., 2. + I}}] == {{1., 0.}, {0., 0.}}");
    /* guards: independent vectors survive */
    chk_true("Eigenvectors[{{2.,0.},{0.,2.}}] == {{0.,1.},{1.,0.}} || Eigenvectors[{{2.,0.},{0.,2.}}] == {{1.,0.},{0.,1.}}");
    chk_true("Eigenvectors[IdentityMatrix[3] 1.] == Eigenvectors[IdentityMatrix[3] 1.] && "
             "MatrixRank[Eigenvectors[IdentityMatrix[3] 1.]] == 3");
    chk_true("MatrixRank[Eigenvectors[{{2.,1.},{0.,2.000001}}]] == 2");
    chk_true("MatrixRank[Eigenvectors[{{4.,1.},{2.,3.}}]] == 2");
    chk_true("MatrixRank[Eigenvectors[{{2.,1.,1.},{1.,2.,1.},{1.,1.,2.}}]] == 3");
    /* distinct eigenvalues with nearly parallel eigenvectors are NOT defective */
    chk_true("Module[{v = Eigenvectors[{{1.,10^8},{0,2}}]}, Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9]");
    chk_true("Module[{v = Eigenvectors[{{1.,1.*^8},{0,2}}]}, Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9]");
    chk_true("Module[{v = Eigenvectors[N[{{1,10^8},{10^-8,1}}]]}, Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9]");
    chk_true("Module[{v = Eigenvectors[{{1.,1},{0,1.+10^-7}}]}, Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9]");
    chk_true("Module[{v = Eigenvectors[{{1.,1},{0,1.+10^-6}}]}, Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9]");
    /* ... and so are gaps far below the computed accuracy (issue #190) */
    chk_true("Module[{v = Eigenvectors[{{1.,1},{0,1.+10^-10}}]}, Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9]");
    chk_true("Norm[Eigenvectors[{{1.,1},{0,1.+10^-10}}, ZeroTest -> (Abs[#] < 10^-6 &)][[2]]] == 0.");
    /* disguised numeric Jordan blocks: rounding splits the 5-fold eigenvalue
     * into five different numbers, so five vectors by default; a ZeroTest that
     * merges them leaves 1 vector + 4 zeros */
    chk_true("Module[{p = {{1.,2,0,1,3},{0,1,1,2,1},{2,0,1,1,0},{1,1,0,1,2},{0,3,1,0,1}}, j, v}, "
             "j = 2. IdentityMatrix[5] + DiagonalMatrix[{1,1,1,1}, 1]; "
             "v = Eigenvectors[p . j . Inverse[p]]; "
             "Count[Map[Norm[#] > 0.5 &, v], True] == 5]");
    chk_true("Module[{p = {{1.,2,0,1,3},{0,1,1,2,1},{2,0,1,1,0},{1,1,0,1,2},{0,3,1,0,1}}, j, v}, "
             "j = 2. IdentityMatrix[5] + DiagonalMatrix[{1,1,1,1}, 1]; "
             "v = Eigenvectors[p . j . Inverse[p], ZeroTest -> (Abs[#] < 10^-2 &)]; "
             "Count[Map[Norm[#] > 0.5 &, v], True] == 1]");
}

/* Issue #190: by default a zero vector replaces an eigenvector only when its
 * eigenvalue is identical, as a machine number, to one already taken and the
 * vectors are dependent; ZeroTest -> f decides eigenvalue equality with f. */
static void test_issue190(void) {
    /* distinct computed eigenvalues: two nonzero vectors */
    chk_if("Eigenvectors[{{2., 1.}, {0., 2.00000001}}]", "{{1.0, 9.99999993922529*^-9}, {1.0, 0.0}}");
    chk_true("Module[{es = Eigensystem[{{3., 1.}, {-1., 1.}}]}, "
             "es[[1, 1]] != es[[1, 2]] && Norm[es[[2, 1]]] > 0.9 && Norm[es[[2, 2]]] > 0.9 && "
             "Max[Abs[Abs[Flatten[es[[2]]]] - 0.7071067811865476]] < 10^-6 && "
             "Max[Table[Norm[{{3., 1.}, {-1., 1.}} . es[[2, i]] - es[[1, i]] es[[2, i]]], {i, 2}]] < 10^-7]");
    /* {{2., 1.}, {0., 2. + 10.^-k}}: zero only once the values coincide (k = 16) */
    chk_true("Table[Eigenvectors[{{2., 1.}, {0., 2. + 10.^-k}}][[2]], {k, {4, 8, 12, 14, 15}}] == "
             "Table[{1., 0.}, {5}]");
    chk_true("Eigenvectors[{{2., 1.}, {0., 2. + 10.^-16}}][[2]] == {0., 0.}");
    /* {{1., 1.}, {10.^-k, 1.}}: eigenvalues 1 +- 10^(-k/2) always differ */
    chk_true("And @@ Table[Module[{v = Eigenvectors[{{1., 1.}, {10.^-k, 1.}}]}, "
             "Norm[v[[1]]] > 0.9 && Norm[v[[2]]] > 0.9], {k, {8, 12, 14, 15, 16, 17, 20, 30}}]");
    /* identical machine eigenvalues still give the #175 zero vectors */
    chk_if("Eigenvectors[{{2., 1., 0.}, {0., 2., 0.}, {0., 0., 3.}}]",
           "{{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}");
    chk_if("Eigenvectors[{{2., 1.}, {0., 2.}}]", "{{1.0, 0.0}, {0.0, 0.0}}");
    chk_if("Eigensystem[{{2., 1.}, {0., 2.}}]", "{{2.0, 2.0}, {{1.0, 0.0}, {0.0, 0.0}}}");
    /* ZeroTest -> f: eigenvalue equality decided by f; the group's vectors are
     * its null space under f, padded with zero vectors */
    /* the null-space vector, not normalised: -1.00000002 to rounding */
    chk_true("Module[{v = Eigenvectors[{{3., 1.}, {-1., 1.}}, ZeroTest -> (Abs[#] < 10^-6 &)]}, "
             "Max[Abs[Flatten[v - {{-1., 1.}, {0., 0.}}]]] < 10^-6 && v[[2]] == {0., 0.} && v[[1, 2]] == 1.]");
    chk_if("Eigenvectors[{{2., 1.}, {0., 2. + 10.^-8}}, ZeroTest -> (Abs[#] < 10^-6 &)]",
           "{{1.0, 0.0}, {0.0, 0.0}}");
    chk_true("Module[{es = Eigensystem[{{3., 1.}, {-1., 1.}}, ZeroTest -> (Abs[#] < 10^-6 &)]}, "
             "es[[1]] == Eigenvalues[{{3., 1.}, {-1., 1.}}] && "
             "Max[Abs[Flatten[es[[2]] - {{-1., 1.}, {0., 0.}}]]] < 10^-6 && es[[2, 2]] == {0., 0.}]");
    chk_true("Module[{v = Eigenvectors[{{3., 1.}, {-1., 1.}}, 1, ZeroTest -> (Abs[#] < 10^-6 &)]}, "
             "Length[v] == 1 && Max[Abs[v[[1]] - {-1., 1.}]] < 10^-6]");
    chk_if("Eigenvectors[{{3., 1.}, {-1., 1.}}, ZeroTest -> Automatic] == "
           "Eigenvectors[{{3., 1.}, {-1., 1.}}]", "True");
    chk_if("Eigenvectors[{{2., 1.}, {0., 2.}}, ZeroTest -> Automatic]", "{{1.0, 0.0}, {0.0, 0.0}}");
    /* a ZeroTest that separates the values keeps the kernel's unit vectors */
    chk_true("Eigenvectors[{{3., 1.}, {-1., 1.}}, ZeroTest -> (Abs[#] < 10^-12 &)] == "
             "Eigenvectors[{{3., 1.}, {-1., 1.}}]");
    /* an equal pair of a diagonalizable matrix keeps its basis under f */
    chk_true("MatrixRank[Eigenvectors[{{1., 0, 0}, {0, 1. + 10.^-9, 0}, {0, 0, 2.}}, "
             "ZeroTest -> (Abs[#] < 10^-6 &)]] == 3");
    /* the option is declared (no ::optx), Eigenvalues accepts it too */
    chk_if("Options[Eigenvectors]",
           "{Cubics -> False, Method -> Automatic, Quartics -> False, ZeroTest -> Automatic}");
    chk_if("Options[Eigensystem]",
           "{Cubics -> False, Method -> Automatic, Quartics -> False, ZeroTest -> Automatic}");
    chk_if("Options[Eigenvalues]",
           "{Cubics -> False, Method -> Automatic, Quartics -> False, ZeroTest -> Automatic}");
    chk_true("Eigenvalues[{{3., 1.}, {-1., 1.}}, ZeroTest -> (Abs[#] < 10^-6 &)] == "
             "Eigenvalues[{{3., 1.}, {-1., 1.}}]");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();
    test_exact();
    test_machine();
    test_defective();
    test_issue190();
    test_hermitian();
    test_mpfr();
    test_storage();
    test_messages();
    if (failures) {
        fprintf(stderr, "\n%d Eigensystem test(s) FAILED\n", failures);
        return 1;
    }
    printf("All Eigensystem tests passed.\n");
    return 0;
}
