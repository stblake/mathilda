/* test_trager_lazy_context.c
 *
 * ?Trager`* and ?Bronstein`* in a fresh session.  The Trager and Bronstein
 * packages (src/internal/trager/, src/internal/bronstein/) load on first use,
 * and their libraries become visible in the public contexts when they load
 * (tragerExportLibrary).  Names -- and so ?Ctx`*, which is Names underneath --
 * loads a lazily loaded package whose context the pattern names before it
 * lists (mathilda_lazy_context_touch, src/loadmodule.c; the contexts are
 * registered by src/calculus/integrate.c).  This suite starts a kernel that has
 * NOT loaded either package and lists the contexts first.
 */
#include "trager_test_utils.h"

static void test_fresh_session(void) {
    /* nothing of Trager loaded yet; a public name mentioned before the package
     * loads (a bare symbol) still gets its alias when it loads */
    TR_TRUE("DownValues[Trager`Hnf] === {}");
    /* listing the context loads the package and shows the library */
    TR_TRUE("Length[Names[\"Trager`*\"]] > 400");
    TR_TRUE("MemberQ[Names[\"Trager`*\"], \"Trager`Hnf\" | \"Hnf\"]");
    TR_TRUE("Trager`Hnf[Trager`FieldQ[], {{x, 1}, {0, x^2}}, x] === {{x, 1}, {0, x^2}}");
    /* ?name on one name of a lazily loaded context loads its package too (Bronstein, which loads after Trager), and
     * the alias's usage begins with its public call form (as Risch`'s do) */
    TR_TRUE("StringStartsQ[ToString[Information[\"Bronstein`BrIntegrateBody\", LongForm -> False]], "
            "\"Bronstein`BrIntegrateBody[\"]");
    /* the ? form is Names underneath */
    TR_TRUE("Length[Information[\"Bronstein`*\", LongForm -> False]] > 300");
    /* a second listing does not load again, and the methods still work */
    TR_TRUE("Length[Names[\"Trager`*\"]] > 400");
    TR_TRUE("Integrate[1/Sqrt[x^2 + 1], x, Method -> \"Trager\"] === Log[x + Sqrt[1 + x^2]]");
    /* every alias has a usage; the C-registered predicate has a docstring */
    TR_TRUE("tcNoUsage = Select[Names[\"Trager`*\"], Function[nm, With[{q = If[StringStartsQ[nm, \"Trager`\"], nm, \"Trager`\" <> nm]},"
            " !StringQ[Quiet[ToExpression[\"MessageName[\" <> q <> \", \\\"usage\\\"]\"]]]]]];"
            " MatchQ[tcNoUsage, {} | {\"ElementaryIntegralQ\"} | {\"Trager`ElementaryIntegralQ\"}]");
    TR_TRUE("StringStartsQ[MessageName[Trager`Hnf, \"usage\"], \"Trager`Hnf[F, rows, x] is the Hermite normal form\"]");
    /* an unrelated pattern loads nothing new */
    TR_TRUE("Names[\"ZzzzNoSuchContext`*\"] === {}");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();          /* chdir to the repo root; LoadModule resolves */
    test_mute_messages();
    test_fresh_session();
    printf("trager_lazy_context: %d assertions passed\n", tr_assertions);
    return 0;
}
