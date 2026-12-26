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

static void invalid_input(void) {
    assert_eval_eq("Head[MakeExpression[RowBox[{\"x\",\"+\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{}]]]", "ErrorBox", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\"},\"custom\"]] === "
                   "HoldComplete[TemplateBox[{\"x\"},\"custom\"]]", "True", 0);
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"[\",\"a\",\",\",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[GridBox[{{\"a\"},42}]]");
}

static void nested_rules(void) {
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

int main(void) {
    symtab_init();
    core_init();
    TEST(layout);
    TEST(read_back);
    TEST(held_products);
    TEST(invalid_input);
    TEST(nested_rules);
    return 0;
}
