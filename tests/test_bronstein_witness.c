/* test_bronstein_witness.c -- replayable proof witnesses of "not elementary"
 * certificates (Bronstein campaign II, Phase 0; src/internal/trager/Witness.m).
 *
 *  - the witness record (certificateWitness) and the gate in failToList
 *    (failWitnessGate): accepted -> certificate, rejected -> internal error,
 *    undecided -> implementation incomplete, unwitnessed -> unchanged; the
 *    record Trager`$LastCertificate;
 *  - relays of inner certificates (certificateRelay, certificateRelayInfo),
 *    from a returned list and from a caught tragerFail;
 *  - the "resultant-radical" checker ([B] Prop 2.6 + 2.9): the re-derived
 *    tower derivation, SplitFactor and constancy test, acceptance on real
 *    certificates (the [B] p. 139 example) and rejection of tampered data;
 *  - Bronstein`CheckCertificate, the public replay.
 */
#include "bronstein_test_utils.h"

static void test_record_and_gate(void) {
    BR_EQ("certificateWitness[\"relay\", <|\"inner\" -> 1|>][\"kind\"]", "\"relay\"");
    BR_EQ("certificateWitness[\"k\", <||>, {\"h\"}][\"hypotheses\"]", "{\"h\"}");
    BR_EQ("certificateWitness[\"k\", <||>][\"hypotheses\"]", "{}");
    /* an unwitnessed certificate goes out unchanged, and is recorded */
    BR_EQ("failToList[Catch[throwNonElementary[\"c\"], \"TragerFail\"]]", "{\"not elementary\", \"c\"}");
    BR_EQ("Trager`$LastCertificate[\"Check\"]", "\"unwitnessed\"");
    BR_EQ("Trager`$LastCertificate[\"Reason\"]", "\"c\"");
    /* a rejected witness is an internal error, never a verdict */
    BR_EQ("failToList[Catch[throwNonElementary[\"c\", <|\"witness\" -> certificateWitness[\"nosuchkind\", <||>]|>], \"TragerFail\"]]",
          "{\"failed\", \"internal: certificate witness rejected (unknown witness kind nosuchkind): c\"}");
    BR_EQ("Trager`$LastCertificate[\"Check\"][[1]]", "\"rejected\"");
    BR_EQ("certificateCheck[17]", "{\"rejected\", \"not a witness record\"}");
    /* an undecided check is no verdict: implementation incomplete */
    BR_EQ("wCheck[\"test-undecided\", _] := wUndecided[\"test\"]; "
          "failToList[Catch[throwNonElementary[\"c\", <|\"witness\" -> certificateWitness[\"test-undecided\", <||>]|>], \"TragerFail\"]]",
          "{\"implementation incomplete\", \"certificate not confirmed by its witness (test): c\"}");
    /* the gate passes every other failure through */
    BR_EQ("failWitnessGate[tragerFail[\"Decline\", \"r\", <||>]]", "tragerFail[\"Decline\", \"r\", <||>]");
    /* the time limit of one check */
    BR_TRUE("NumericQ[certificateCheckTime] && certificateCheckTime > 0");
    BR_EQ("Block[{certificateCheckTime = 10^-6}, wCheck[\"test-slow\", _] := (Do[Expand[(1 + x)^40], {200}]; \"accepted\"); "
          "certificateCheck[certificateWitness[\"test-slow\", <||>]]]", "{\"undecided\", \"time limit\"}");
}

static void test_relays(void) {
    /* a relay of an unwitnessed inner certificate is unwitnessed */
    BR_EQ("Trager`$LastCertificate = None; certificateCheck[certificateRelay[{\"not elementary\", \"inner\"}]]", "\"unwitnessed\"");
    BR_EQ("failToList[Catch[throwNonElementary[\"outer\", certificateRelayInfo[{\"not elementary\", \"inner\"}]], \"TragerFail\"]]",
          "{\"not elementary\", \"outer\"}");
    BR_EQ("Trager`$LastCertificate[\"Check\"]", "\"unwitnessed\"");
    /* from a caught tragerFail: the inner witness is replayed */
    BR_EQ("certificateCheck[certificateRelay[tragerFail[\"NonElementary\", \"r\", "
          "<|\"witness\" -> certificateWitness[\"nosuchkind\", <||>]|>]]][[1]]", "\"rejected\"");
    BR_EQ("certificateCheck[certificateWitness[\"relay\", <|\"inner\" -> {\"failed\", \"x\"}|>]][[1]]", "\"rejected\"");
    /* certificateRelayInfo keeps the other info keys, and takes a non-association */
    BR_EQ("certificateRelayInfo[{\"not elementary\", \"i\"}, <|\"a\" -> 1|>][\"a\"]", "1");
    BR_EQ("certificateRelayInfo[{\"not elementary\", \"i\"}, None][\"witness\"][\"kind\"]", "\"relay\"");
    /* the inner witness is read from Trager`$LastCertificate when the reasons match */
    BR_EQ("Trager`$LastCertificate = <|\"Reason\" -> \"i\", \"Witness\" -> certificateWitness[\"nosuchkind\", <||>], \"Check\" -> \"accepted\"|>; "
          "certificateRelay[{\"not elementary\", \"i\"}][\"data\"][\"innerWitness\"][\"kind\"]", "\"nosuchkind\"");
    BR_EQ("certificateRelay[{\"not elementary\", \"other\"}][\"data\"][\"innerWitness\"]", "None");
}

static void test_tower_helpers(void) {
    /* the re-derived derivation: x, t = Log[x], u = E^x */
    BR_EQ("wDerivation[x, {{t, 1/x, Log[x]}, {u, u, E^x}}][t^2 + u x]", "(2 t + u x + u x^2)/x");
    /* SplitFactor: theta = E^x is special, x + theta normal */
    BR_EQ("wSplitFactor[Expand[th (x + th)], th, wDerivation[x, {{th, th, E^x}}]]", "{th + x, th}");
    /* over a logarithm every polynomial is normal ([B] Lemma 1.7) */
    BR_EQ("wSplitFactor[Expand[th (x + th)], th, wDerivation[x, {{th, 1/x, Log[x]}}]]", "{th^2 + th x, 1}");
    /* tan: 1 + theta^2 is special */
    BR_EQ("wSplitFactor[Expand[(1 + th^2) (x + th)], th, wDerivation[x, {{th, 1 + th^2, Tan[x]}}]][[2]]", "1 + th^2");
    /* the constancy test: exact, then confirmed at sample points */
    BR_TRUE("wNonConstantQ[x/(1 + t), {x, t}, {}]");
    BR_FALSE("wNonConstantQ[3/7, {x, t}, {}]");
    BR_FALSE("wNonConstantQ[a^2 + 1, {x, t}, {a}]");
    BR_TRUE("wNonConstantQ[a x, {x, t}, {a}]");
    /* a monomial whose stated derivative is not its kernel's is rejected */
    BR_EQ("Catch[wCheckKernels[x, {{t, 2/x, Log[x]}}], \"WitnessCheck\"][[1]]", "\"rejected\"");
    BR_EQ("Catch[wCheckKernels[x, {{t, 1/x, Log[x]}, {u, 2 x u, E^(x^2)}, {v, (u 2 x)/(1 + u), Log[1 + E^(x^2)]}}], \"WitnessCheck\"]", "Null");
}

static void test_resultant_radical(void) {
    /* [B] p. 139: Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]) is not elementary,
       by the resultant criterion -- the witness is accepted */
    BR_EQ("Trager`$LastCertificate = None; Quiet[Integrate[Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), x, Method -> \"Bronstein\"]]; "
          "Trager`$LastCertificate[\"Check\"]", "\"accepted\"");
    BR_EQ("Trager`$LastCertificate[\"Witness\"][\"kind\"]", "\"resultant-radical\"");
    BR_TRUE("MemberQ[Trager`$LastCertificate[\"Witness\"][\"hypotheses\"], \"tower of monomials (structure theorem)\"]");
    BR_EQ("Bronstein`CheckCertificate[]", "\"accepted\"");
    BR_EQ("Bronstein`CheckCertificate[Trager`$LastCertificate[\"Witness\"]]", "\"accepted\"");
    /* more members of the family: a normal pole of c beside the radical */
    BR_EQ("Quiet[Integrate[Sqrt[Log[x]]/(x + Log[x]), x, Method -> \"Bronstein\"]]; Trager`$LastCertificate[\"Check\"]", "\"accepted\"");
    BR_EQ("Quiet[Integrate[E^x Sqrt[1 + E^x]/(x + E^x), x, Method -> \"Bronstein\"]]; Trager`$LastCertificate[\"Check\"]", "\"accepted\"");
    /* tampering: a wrong derivative, a c without a normal pole, a malformed m */
    BR_EQ("w0 = Trager`$LastCertificate[\"Witness\"]; w1 = w0; w1[\"data\", \"monos\"] = MapAt[# + 1 &, w0[\"data\", \"monos\"], {-1, 2}]; "
          "StringStartsQ[Bronstein`CheckCertificate[w1][[2]], \"the stated derivative\"]", "True");
    BR_EQ("w2 = w0; w2[\"data\", \"c\"] = 1; Bronstein`CheckCertificate[w2]",
          "{\"rejected\", \"c has no pole in theta: no normal residue to certify\"}");
    BR_EQ("w3 = w0; w3[\"data\", \"m\"] = 1; Bronstein`CheckCertificate[w3]", "{\"rejected\", \"malformed resultant-radical data\"}");
    /* a non-squarefree normal denominator is no Hermite remainder */
    BR_EQ("w4 = w0; w4[\"data\", \"c\"] = w0[\"data\", \"c\"]/Denominator[Together[w0[\"data\", \"c\"]]]; "
          "Bronstein`CheckCertificate[w4][[1]]", "\"rejected\"");
    /* the public replay with no certificate yet */
    BR_EQ("Trager`$LastCertificate = None; Bronstein`CheckCertificate[]", "None");
    /* brResultantWitness builds the record the gate replays */
    BR_EQ("Keys[brResultantWitness[<|\"x\" -> x, \"theta\" -> t, \"monos\" -> {<|\"sym\" -> t, \"D\" -> 1/x, \"kernel\" -> Log[x]|>}|>, "
          "<|\"m\" -> 2, \"G\" -> t|>, 1/(x + t)][\"data\"]]",
          "{\"x\", \"theta\", \"monos\", \"m\", \"G\", \"c\", \"params\"}");
}

int main(void) {
    br_init();
    test_record_and_gate();
    test_relays();
    test_tower_helpers();
    test_resultant_radical();
    BR_DONE("bronstein_witness_tests");
    return 0;
}
