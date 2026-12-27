/* Box layout and syntax, without a notebook front end. */
#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"

static void layout(void) {
    assert_eval_eq("MakeBoxes[1+1,StandardForm] === RowBox[{\"1\",\"+\",\"1\"}]", "True", 0);
    assert_eval_eq("ToBoxes[1+1]", "\"2\"", 0);
    assert_eval_eq("ToBoxes[f[x],TraditionalForm] === "
                   "FormBox[RowBox[{\"f\",\"(\",\"x\",\")\"}],TraditionalForm]", "True", 0);
    assert_eval_eq("MakeBoxes[(-1)^n] === SuperscriptBox["
                   "RowBox[{\"(\",RowBox[{\"-\",\"1\"}],\")\"}],\"n\"]", "True", 0);
    assert_eval_eq("MakeBoxes[x^(-k)] === SuperscriptBox[\"x\",RowBox[{\"-\",\"k\"}]]", "True", 0);
    assert_eval_eq("ToBoxes[x/2] === FractionBox[\"x\",\"2\"]", "True", 0);
    assert_eval_eq("MakeBoxes[(x!)!] === RowBox[{RowBox[{\"(\","
                   "RowBox[{\"x\",\"!\"}],\")\"}],\"!\"}]", "True", 0);
    assert_eval_eq("Check[MakeBoxes[1,InputForm],bad,MakeBoxes::boxfmt]", "bad", 0);
    assert_eval_eq("Check[ToBoxes[1,InputForm],bad,ToBoxes::boxfmt]", "bad", 0);
}

static void read_back(void) {
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\"v\"}],StandardForm]", "HoldComplete[Times[u, v]]", 1);
    assert_eval_eq("MakeExpression[FractionBox[\"a\",FractionBox[\"b\",\"c\"]],StandardForm]",
                   "HoldComplete[Times[a, Power[Times[b, Power[c, -1]], -1]]]", 1);
    assert_eval_eq("ToExpression[SqrtBox[\"x\"],StandardForm,HoldComplete]", "HoldComplete[Sqrt[x]]", 1);
    assert_eval_eq("ToExpression[RowBox[{\"2\",\"+\",\"3\"}],StandardForm]", "5", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Derivative[1,0][g][u,v]]]",
                   "HoldComplete[Derivative[1, 0][g][u, v]]", 1);
    assert_eval_eq("MakeExpression[MakeBoxes[f[\"a b\"]]] === HoldComplete[f[\"a b\"]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[(a<b)==c]]", "HoldComplete[Equal[Less[a, b], c]]", 1);
    assert_eval_eq("MakeExpression[MakeBoxes[a<b<=c]]", "HoldComplete[Inequality[a, Less, b, LessEqual, c]]", 1);
    assert_eval_eq("MakeExpression[MakeBoxes[(f+g)'[x]]]", "HoldComplete[Derivative[1][Plus[f, g]][x]]", 1);
    assert_eval_eq("MakeExpression[ToBoxes[{{1,2},{3,4}},TraditionalForm],TraditionalForm]",
                   "HoldComplete[List[List[1, 2], List[3, 4]]]", 1);
}

static void held_products(void) {
    assert_eval_eq("MakeExpression[MakeBoxes[-123456789123456789123456789]] === "
                   "HoldComplete[-123456789123456789123456789]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[+x]]", "HoldComplete[Plus[x]]", 1);
    assert_eval_eq("MakeExpression[MakeBoxes[1 x]]", "HoldComplete[Times[1, x]]", 1);
    assert_eval_eq("MakeExpression[MakeBoxes[(x-y)/2]] === HoldComplete[(x-y)/2]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[x^(-1/2)]]",
                   "HoldComplete[Times[1, Power[Sqrt[x], -1]]]", 1);
    assert_eval_eq("MakeExpression[MakeBoxes[x^(a/b)]] === HoldComplete[x^(a/b)]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[(a/b/c)/d]] === "
                   "HoldComplete[Times[a,Power[Times[Times[b,c],d],-1]]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[a (b/1)]] === HoldComplete[a b]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[x/(-y)]] === HoldComplete[-(x/y)]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[(a+b+c)/3]]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[(a/b/c)/d]]");
}

static void operators(void) {
    assert_eval_eq("MakeBoxes[-(-a)] === RowBox[{\"-\",RowBox[{\"(\","
                   "RowBox[{\"-\",\"a\"}],\")\"}]}]", "True", 0);
    assert_eval_eq("MakeBoxes[n!!] === RowBox[{\"n\",\"!!\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[x_:0] === RowBox[{\"x_\",\":\",\"0\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[##&] === RowBox[{\"##1\",\"&\"}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[(-i)++]] === HoldComplete[(-i)++]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[++j]] === HoldComplete[++j]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[(a&&b)&&c]] === HoldComplete[(a&&b)&&c]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[(a;b);c]] === HoldComplete[(a;b);c]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[x\\[Element]Reals]] === HoldComplete[Element[x,Reals]]",
                   "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[RightArrow[a,b]]] === HoldComplete[RightArrow[a,b]]",
                   "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[(u\\[Cross]v)\\[Union]w]] === "
                   "HoldComplete[Union[Cross[u,v],w]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[f::usage]] === HoldComplete[MessageName[f,\"usage\"]]",
                   "True", 0);
#if UP_VALUES
    assert_eval_leak_free("MakeExpression[MakeBoxes[TagSetDelayed[f,f[x_],x]]]");
#endif
}

static void order_and_precision(void) {
    assert_eval_eq("MakeBoxes[1+x^2,TraditionalForm] === "
                   "RowBox[{SuperscriptBox[\"x\",\"2\"],\"+\",\"1\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[x^(-3/2)] === SuperscriptBox[\"x\","
                   "RowBox[{RowBox[{\"-\",\"3\"}],\"/\",\"2\"}]]", "True", 0);
    assert_eval_eq("ToBoxes[x^(-3/2)] === FractionBox[\"1\",SuperscriptBox[\"x\","
                   "RowBox[{\"3\",\"/\",\"2\"}]]]", "True", 0);
    assert_eval_eq("ToBoxes[-2 I] === RowBox[{RowBox[{\"-\",\"2\"}],\" \","
                   "\"\\[ImaginaryI]\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[123456789.123] === \"1.23456789123`*^8\"", "True", 0);
    assert_eval_eq("MakeBoxes[0.00001] === \"0.00001`\"", "True", 0);
    assert_eval_eq("MakeBoxes[0.000001] === \"1.`*^-6\"", "True", 0);
#ifdef USE_MPFR
    assert_eval_eq("MakeBoxes[1.5`20] === \"1.5`20.\"", "True", 0);
#endif
    assert_eval_eq("MakeExpression[MakeBoxes[Log[2,x],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Log[2,x]]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[ArcTan[x],TraditionalForm],TraditionalForm]");
}

static void grouping_and_calls(void) {
    assert_eval_eq("MakeBoxes[HoldForm[a+b]^2] === SuperscriptBox["
                   "RowBox[{\"(\",MakeBoxes[HoldForm[a+b]],\")\"}],\"2\"]", "True", 0);
    assert_eval_eq("MakeBoxes[HoldForm[-1]^2] === SuperscriptBox["
                   "RowBox[{\"(\",MakeBoxes[HoldForm[-1]],\")\"}],\"2\"]", "True", 0);
    assert_eval_eq("MakeBoxes[HoldForm[a+b] c] === RowBox[{"
                   "RowBox[{\"(\",MakeBoxes[HoldForm[a+b]],\")\"}],\" \",\"c\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[Sqrt[x]!] === RowBox[{SqrtBox[\"x\"],\"!\"}]", "True", 0);
    assert_eval_eq("ToBoxes[I/3] === FractionBox[MakeBoxes[I],\"3\"]", "True", 0);
    assert_eval_eq("ToBoxes[1-I/3] === RowBox[{\"1\",\"-\",ToBoxes[I/3]}]", "True", 0);
    assert_eval_eq("MakeBoxes[f[x]+2 f'[x]+f''[x],TraditionalForm][[1,1]] === "
                   "MakeBoxes[f''[x],TraditionalForm]", "True", 0);
    assert_eval_eq("MakeBoxes[a (b c) d,TraditionalForm][[1,3]]", "\"d\"", 0);
    assert_eval_eq("MakeBoxes[Times[x],TraditionalForm] === MakeBoxes[Times[x]]", "True", 0);
    assert_eval_eq("MakeBoxes[Sequence[x],TraditionalForm] === MakeBoxes[Sequence[x]]", "True", 0);
    assert_eval_eq("MakeBoxes[Head[x],TraditionalForm] === MakeBoxes[Head[x]]", "True", 0);
    assert_eval_eq("MakeBoxes[a[b],TraditionalForm][[1,2]]", "\"(\"", 0);
    assert_eval_eq("MakeBoxes[AiryAi[x,y],TraditionalForm][[1,2]]", "\"(\"", 0);
    assert_eval_eq("MakeBoxes[myFn[x],TraditionalForm][[1,2]]", "\"(\"", 0);
    assert_eval_eq("Check[MakeBoxes[],42,MakeBoxes::argt]", "42", 0);
    assert_eval_eq("Check[MakeBoxes[a,b,c],42,MakeBoxes::argt]", "42", 0);
    assert_eval_leak_free("ToBoxes[-2 I/3]");
    assert_eval_leak_free("ToBoxes[I x/3]");
}

static void invalid_input(void) {
    assert_eval_eq("Head[MakeExpression[RowBox[{\"x\",\"+\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{}]]]", "ErrorBox", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\"},\"custom\"]] === "
                   "HoldComplete[TemplateBox[{\"x\"},\"custom\"]]", "True", 0);
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"[\",\"a\",\",\",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[GridBox[{{\"a\"},42}]]");
}

static void nested_rules(void) {
    assert_eval_eq("dest=0;MakeExpression[MakeBoxes[Put[x,dest++]]];dest", "0", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Put[a,Divide[x,y]]]] === "
                   "HoldComplete[Put[a,Divide[x,y]]]", "True", 0);
    assert_eval_eq("hits=0;tick[]:=(hits++;2);MakeBoxes[tick[]];hits", "0", 0);
    assert_eval_eq("ToBoxes[tick[]];hits", "1", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[tick[]]];hits", "1", 0);
    assert_eval_eq("tagged /: MakeBoxes[tagged[arg_],fm_] := RowBox[{\"left\",MakeBoxes[arg,fm],\"right\"}];"
                   "Format[branded[arg_],StandardForm]:=shown[arg];"
                   "MakeBoxes[branded[tagged[x]]] === RowBox[{\"shown\",\"[\","
                   "RowBox[{\"left\",\"x\",\"right\"}],\"]\"}]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[(a+b)/(1+c)]]");
    assert_eval_leak_free("ToBoxes[branded[tagged[x]]]");
}

/* Review fixes: untagged rules, attributes, ToExpression on bad boxes. */
static void review_fixes(void) {
    /* An untagged MakeBoxes rule is a DownValue; it applies when nested and
     * for the one-argument form, as a tagged rule does. */
    assert_eval_eq("MakeBoxes[ub[x_],StandardForm] := RowBox[{\"U\",MakeBoxes[x]}];"
                   "MakeBoxes[ub[1]] === RowBox[{\"U\",\"1\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[g[ub[1]]] === RowBox[{\"g\",\"[\",RowBox[{\"U\",\"1\"}],\"]\"}]",
                   "True", 0);
    assert_eval_eq("ToBoxes[{ub[2]}] === RowBox[{\"{\",RowBox[{\"U\",\"2\"}],\"}\"}]", "True", 0);
    assert_eval_eq("MakeBoxes[uc[x_],StandardForm] /; x > 0 := \"pos\";"
                   "MakeBoxes[{uc[1],uc[-1]}] === RowBox[{\"{\",RowBox[{\"pos\",\",\","
                   "MakeBoxes[uc[-1]]}],\"}\"}]", "True", 0);
    assert_eval_leak_free("MakeBoxes[h[ub[1], ub[ub[2]]]]");
    /* Attributes: no ReadProtected on a System symbol. */
    assert_eval_eq("Attributes[InterpretationBox]", "{HoldAllComplete, Protected}", 0);
    assert_eval_eq("Attributes[ToBoxes]", "{Protected}", 0);
    assert_eval_eq("Attributes[MakeExpression]", "{Listable}", 0);
    /* Boxes that do not parse: ToExpression::esntx and $Failed. */
    assert_eval_eq("Quiet[ToExpression[RowBox[{\"1\",\"+\"}],StandardForm]]", "$Failed", 0);
    assert_eval_eq("Check[ToExpression[RowBox[{\"1\",\"+\"}],TraditionalForm],bad,"
                   "ToExpression::esntx]", "bad", 0);
    assert_eval_eq("Quiet[ToExpression[FractionBox[\"x\"],StandardForm,HoldComplete]]", "$Failed", 0);
    assert_eval_eq("ToExpression[RowBox[{\"2\",\"+\",\"3\"}]]", "5", 0);
    assert_eval_leak_free("Quiet[ToExpression[RowBox[{\"1\",\"+\"}]]]");
    /* A TraditionalForm string is read by the statement parser. */
    assert_eval_eq("ToExpression[\"x\\n y\",TraditionalForm,HoldComplete]",
                   "HoldComplete[Times[x, y]]", 1);
    assert_eval_eq("Quiet[ToExpression[\"1+\",TraditionalForm]]", "$Failed", 0);
}

static void rule_priority(void) {
    assert_eval_eq("MakeBoxes[badge[x_],fm_] := \"plain\";"
                   "badge /: MakeBoxes[badge[x_],fm_] := \"tagged\";"
                   "{MakeBoxes[badge[1],StandardForm],ToBoxes[badge[1]],MakeBoxes[{badge[1]}][[1,2]]}",
                   "{\"tagged\", \"tagged\", \"tagged\"}",0);
    assert_eval_eq("Clear[badge];ToBoxes[badge[1]]","\"plain\"",0);
    assert_eval_eq("MakeBoxes[marked[x_],fm_]:=\"plain\";Format[marked[x_]]:=displayed[x];"
                   "MakeBoxes[marked[1],StandardForm] === MakeBoxes[displayed[1]]","True",0);
    assert_eval_eq("hits=0;MakeBoxes[guarded[x_],fm_] /; (hits++;False) := \"no\";"
                   "MakeBoxes[guarded[1],StandardForm];hits","1",0);
    assert_eval_eq("hits=0;MakeBoxes[step[x_],fm_] := (hits++;MakeBoxes[x,fm]);"
                   "{ToBoxes[step[step[2]]],hits}","{\"2\", 2}",0);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(layout);
    TEST(read_back);
    TEST(held_products);
    TEST(operators);
    TEST(order_and_precision);
    TEST(grouping_and_calls);
    TEST(invalid_input);
    TEST(nested_rules);
    TEST(review_fixes);
    TEST(rule_priority);
    return 0;
}
