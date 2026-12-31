/* Box layout and syntax, without a notebook front end. */
#include "core.h"
#include "boxes.h"
#include "eval.h"
#include "modular.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "print_latex.h"
#include "symtab.h"
#include "notation.h"

/* This suite's inputs are TYPED input: Notation declarations are honoured only
 * by user-facing readers (the REPL, -file, the pipe, ToExpression,
 * MakeExpression), so the suite reads each input the way the REPL does --
 * notation on for the parse alone, off while what it read is evaluated. */
static Expr* typed_parse(const char* s) {
    int reading = notation_set_reading(1);
    Expr* e = parse_expression(s);
    notation_set_reading(reading);
    return e;
}
static Expr* typed_next(const char** s) {
    int reading = notation_set_reading(1);
    Expr* e = parse_next_expression(s);
    notation_set_reading(reading);
    return e;
}
static Expr* typed_sequence(const char* s, int line_statements, const char** err) {
    int reading = notation_set_reading(1);
    Expr* e = parse_statement_sequence(s, line_statements, err);
    notation_set_reading(reading);
    return e;
}
#define TEST_PARSE typed_parse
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

static void structured_layout(void) {
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{{1,2},{3,4}}]/z]] === "
                   "HoldComplete[{{1,2},{3,4}}/z]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{x,y}]]] === "
                   "HoldComplete[{x,y}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[TableForm[{{x},{y,z}}]]] === "
                   "HoldComplete[{{x},{y,z}}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Grid[{{a},{b,c}},Frame->All]]] === "
                   "HoldComplete[Grid[{{a,Null},{b,c}},Frame->All,ItemSize->{Automatic,Automatic}]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Column[{x,y},Right]]] === "
                   "HoldComplete[Column[{x,y},Alignment->Right,ItemSize->{Automatic,Automatic}]]", "True", 0);
    assert_eval_eq("MakeBoxes[Row[{x,y}]] === TemplateBox[{\"x\",\"y\"},\"RowDefault\"]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Row[{a,b},\",\"]]] === "
                   "HoldComplete[Row[{a,b},\",\"]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Piecewise[{{a,x<0},{b,x>=0}},c]]] === "
                   "HoldComplete[Piecewise[{{a,x<0},{b,x>=0}},c]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Piecewise[{{a,p},{b,q}},0],TraditionalForm],"
                   "TraditionalForm] === HoldComplete[Piecewise[{{a,p},{b,q}}]]", "True", 0);
    assert_eval_leak_free("MakeBoxes[Grid[{{1,2},{3}},Alignment->Center,Frame->True]]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[Column[{Row[{x,y}],a/b}]]]");
    assert_eval_leak_free("MakeExpression[ToBoxes[Piecewise[{{x,x>0}},-1]]]");
}

static void styled_input(void) {
    assert_eval_eq("MakeBoxes[Style[x,Bold]] === StyleBox[\"x\",Bold,StripOnInput->False]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Style[x,Bold]]] === "
                   "HoldComplete[Style[x,Bold]]", "True", 0);
    assert_eval_eq("ToExpression[MakeBoxes[Style[x,Bold]],StandardForm,HoldComplete] === "
                   "HoldComplete[x]", "True", 0);
    assert_eval_eq("ToExpression[ToBoxes[Row[{Style[x,Bold],z}]],StandardForm,HoldComplete] === "
                   "HoldComplete[Row[{Style[x,Bold],z}]]", "True", 0);
    assert_eval_eq("hits=0; MakeBoxes[Row[{Style[hits++,Bold],Column[{hits++}]}]]; hits","0",0);
    assert_eval_eq("ToBoxes[Style[hits++,Bold]]; hits","1",0);
    assert_eval_leak_free("MakeExpression[ToBoxes[Row[{Style[x,Red],Style[y,Blue]}]]]");
    assert_eval_leak_free("MakeExpression[TagBox[GridBox[{{\"x\",\"y\"}}],\"Column\"]]");
    assert_eval_leak_free("MakeExpression[TagBox[GridBox[{{\"x\"}}],\"Piecewise\"]]");
    assert_eval_leak_free("MakeExpression[TemplateBox[{},\"RowWithSeparator\"]]");
    assert_eval_leak_free("MakeExpression[StyleBox[RowBox[{}],Bold,StripOnInput->False]]");
}

static void layout_options(void) {
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{{1,2},{3}}]]] === "
                   "HoldComplete[{{1,2},{3}}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{{{1,2},{3,4}},{{5,6},{7,8}}}]]] === "
                   "HoldComplete[{{{1,2},{3,4}},{{5,6},{7,8}}}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{{a,b},{c,d}},"
                   "TableHeadings->{Automatic,Automatic}]]] === HoldComplete[{{a,b},{c,d}}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[TableForm[{a,b},TableHeadings->{{x,y}}]]] === "
                   "HoldComplete[{a,b}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Column[{a,b},Center,Frame->All]]] === "
                   "HoldComplete[Column[{a,b},Alignment->Center,Frame->All,"
                   "ItemSize->{Automatic,Automatic}]]", "True", 0);
    assert_eval_eq("MakeBoxes[Grid[{{a,b}},UnusualOption->3]][[1,4]] === "
                   "(UnusualOption->3)", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Grid[{{a,b}},Spacings->{2,3},Alignment->Left,"
                   "ItemStyle->Bold,Frame->All,Dividers->All,ItemSize->4]]] === "
                   "HoldComplete[Grid[{{a,b}},Alignment->Left,Dividers->All,Frame->All,"
                   "ItemSize->{4,Inherited},ItemStyle->Bold,Spacings->{2,3}]]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[Grid[{{x}},Background->Yellow,ItemSize->3]]]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[MatrixForm[{{}},TableHeadings->Automatic]]]");
    assert_eval_leak_free("MakeExpression[TagBox[GridBox[{{\"x\"},42}],\"Grid\"]]");
}

static void table_options(void) {
    assert_eval_eq("MakeExpression[MakeBoxes[TableForm[{{a,b,c},{d,e,f}},TableDirections->Row,"
                   "TableHeadings->Automatic]]] === HoldComplete[{{a,d},{b,e},{c,f}}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{x,y},TableDirections->Row]]] === "
                   "HoldComplete[{x,y}]", "True", 0);
    assert_eval_eq("MakeBoxes[TableForm[{{a,b}},TableSpacing->{2,4},TableAlignments->{Right,Top}]]"
                   "[[1]] === GridBox[{{\"a\",\"b\"}},RowSpacings->2,ColumnSpacings->4,"
                   "RowAlignments->Top,ColumnAlignments->Right]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Grid[{{a,SpanFromLeft},{SpanFromAbove,SpanFromBoth}},"
                   "Alignment->{{Left,Right}}]]] === HoldComplete[Grid[{{a,SpanFromLeft},"
                   "{SpanFromAbove,SpanFromBoth}},Alignment->{{Left,Right},Inherited},"
                   "ItemSize->{Automatic,Automatic}]]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[TableForm[{{a,b},{c,d}},TableDirections->Row,"
                          "TableSpacing->{2,4},TableHeadings->Automatic]]]");
    assert_eval_leak_free("MakeExpression[TagBox[GridBox[{42}],Row]]");
}

static void separators_and_styles(void) {
    assert_eval_eq("MakeBoxes[Row[{a,b},\" \"]][[1,1]] === \"\\[ThinSpace]\"", "True", 0);
    assert_eval_eq("MakeBoxes[Row[{a,b},\"  \"]][[1,1]] === \"  \"", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Row[{a,b},\" \"]]] === "
                   "HoldComplete[Row[{a,b},\" \"]]", "True", 0);
    assert_eval_eq("MakeBoxes[Style[x,Hue[0.3],Opacity[0.5]]] === "
                   "StyleBox[\"x\",Hue[0.3],Opacity[0.5],StripOnInput->False]", "True", 0);
    assert_eval_eq("Head[ToBoxes[Style[1/2,Red]^2][[1]]] === StyleBox", "True", 0);
    assert_eval_eq("Head[ToBoxes[Style[-1/2,Bold]^2][[1]]] === RowBox", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[Style[x,CMYKColor[0,1,1,0]]]]");
}

static void display_grouping(void) {
    assert_eval_eq("MakeBoxes[Style[a+b,Bold]^2][[1,1,1]]", "\"(\"", 0);
    assert_eval_eq("MakeBoxes[Piecewise[{{a,p}},b]^2][[1,1,1]]", "\"(\"", 0);
    assert_eval_eq("MakeBoxes[Superscript[x,y]^2] === SuperscriptBox[RowBox[{\"(\","
                   "TemplateBox[{\"x\",\"y\"},\"Superscript\",SyntaxForm->SuperscriptBox],"
                   "\")\"}],\"2\"]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Superscript[x,y]/z]] === "
                   "HoldComplete[Superscript[x,y]/z]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Invisible[x]]] === HoldComplete[Invisible[x]]", "True", 0);
    assert_eval_eq("ToExpression[MakeBoxes[Invisible[x]],StandardForm,HoldComplete] === "
                   "HoldComplete[x]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[Superscript[x,Invisible[y]]]]");
}

static void calculus_layout(void) {
    assert_eval_eq("MakeBoxes[Integrate[f[x],{x,0,1}]] === RowBox[{"
                   "SubsuperscriptBox[\"\\[Integral]\",\"0\",\"1\"],"
                   "RowBox[{RowBox[{\"f\",\"[\",\"x\",\"]\"}],"
                   "RowBox[{\"\\[DifferentialD]\",\"x\"}]}]}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Integrate[f[x,y],{x,a,b},{y,c,d}]]] === "
                   "HoldComplete[Integrate[f[x,y],{x,a,b},{y,c,d}]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Sum[f[i,j],{i,1,n},{j,1,i}]]] === "
                   "HoldComplete[Sum[f[i,j],{i,1,n},{j,1,i}]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Sum[Sum[u,{i,1,v}],{j,1,b}]]] === "
                   "HoldComplete[Sum[Sum[u,{i,1,v}],{j,1,b}]]", "True", 0);
    assert_eval_eq("MakeBoxes[Sum[a[i],{i,1,n}] x][[1,1,1,1]]", "\"(\"", 0);
    assert_eval_eq("MakeBoxes[Integrate[f[x],x]^2][[1,1,1]]", "\"(\"", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Product[f[k],k]]] === "
                   "HoldComplete[Product[f[k],k]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Limit[f[x],x->a,Direction->\"FromAbove\"],"
                   "TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Limit[f[x],x->a,Direction->\"FromAbove\"]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Inactive[Integrate][f[x],{x,a,b}]]] === "
                   "HoldComplete[Inactive[Integrate][f[x],{x,a,b}]]", "True", 0);
    assert_eval_eq("MakeBoxes[x^n a[n],TraditionalForm] === RowBox[{MakeBoxes[a[n],TraditionalForm],"
                   "\" \",SuperscriptBox[\"x\",\"n\"]}]", "True", 0);
    assert_eval_eq("MakeBoxes[Binomial[n+1,k] x^k,TraditionalForm][[1,1]] === "
                   "SuperscriptBox[\"x\",\"k\"]", "True", 0);
    assert_eval_eq("hits=0; MakeBoxes[Integrate[hits++,{x,hits++,hits++}]]; hits", "0", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[Inactive[Sum][k,{k,1,n}]]]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[Integrate[x y,x,y]]]");
}

static void differential_layout(void) {
    assert_eval_eq("MakeExpression[MakeBoxes[D[f[x,y],x,y]]] === "
                   "HoldComplete[D[f[x,y],x,y]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[D[f[x,y],x,y],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[D[f[x,y],{x},{y}]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Dt[y,x],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Dt[y,{x}]]", "True", 0);
    assert_eval_eq("MakeBoxes[Grad[f,{x,y}]] === TemplateBox[{\"f\",MakeBoxes[{x,y}]},"
                   "\"Grad\",SyntaxForm->Del]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Laplacian[f,{x,y}]]] === "
                   "HoldComplete[Laplacian[f,{x,y}]]", "True", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[D[f[x,y],x,{y,2}],TraditionalForm],TraditionalForm]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[HoldForm[D[Integrate[f[t],{t,a,x}],x]],"
                          "TraditionalForm],TraditionalForm]");
    assert_eval_leak_free("MakeExpression[FractionBox[RowBox[{\"\\[PartialD]\",\"f\"}],"
                          "RowBox[{\"\\[PartialD]\",\"x\",\"?\"}],MultilineFunction->None]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"\\[Integral]\",RowBox[{\"f\",\"x\"}]}]]");
}

static void notation_templates(void) {
    assert_eval_eq("MakeExpression[MakeBoxes[AngleBracket[a,b]]] === "
                   "HoldComplete[AngleBracket[a,b]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[ForAll[x,x>0]]] === HoldComplete[ForAll[x,x>0]]", "True", 0);
    /* A unary call is a plain function, without a bound variable. */
    assert_eval_eq("MakeExpression[MakeBoxes[b+ForAll[u],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Plus[ForAll[u],b]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Exists[u]+a,TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Plus[Exists[u],a]]", "True", 0);
    assert_eval_eq("MakeBoxes[OverBar[x]] === OverscriptBox[\"x\",\"_\"]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Underoverscript[x,a,b]]] === "
                   "HoldComplete[Underoverscript[x,a,b]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Binomial[n,k],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Binomial[n,k]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[FourierTransform[f[t],t,w],TraditionalForm],"
                   "TraditionalForm] === HoldComplete[FourierTransform[f[t],t,w]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Quantity[3,\"Meters\"]]] === "
                   "HoldComplete[Quantity[3,\"Meters\"]]", "True", 0);
    assert_eval_eq("hits=0; MakeExpression[TemplateBox[{\"x\"},\"Floor\","
                   "InterpretationFunction->(hits++&)]]; hits", "0", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[Gamma[x,y],TraditionalForm],TraditionalForm]");
    assert_eval_eq("Head[MakeExpression[MakeBoxes[Overscript[x,Grid[{{a,b}}]]]]]", "ErrorBox", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[Overscript[x,MatrixForm[{{a,b}}]]]]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[Sum[a[n] x^n,{n,1,m}],TraditionalForm],TraditionalForm]");
    assert_eval_leak_free("MakeExpression[TemplateBox[{\"x\",42,\"y\",\"z\"},\"InactiveSum\"]]");
}

static void traditional_notation(void) {
    assert_eval_eq("MakeBoxes[x^k y^(n-k),TraditionalForm][[1,1]] === "
                   "SuperscriptBox[\"x\",\"k\"]", "True", 0);
    assert_eval_eq("MakeBoxes[E^(-I n x) f[x],TraditionalForm][[1,1]] === "
                   "MakeBoxes[f[x],TraditionalForm]", "True", 0);
    assert_eval_eq("MakeBoxes[x'[t] f[x[t]],TraditionalForm][[1,1]] === "
                   "MakeBoxes[f[x[t]],TraditionalForm]", "True", 0);
    assert_eval_eq("MakeBoxes[f'[g[x]] g'[x],TraditionalForm][[1,1]] === "
                   "MakeBoxes[g'[x],TraditionalForm]", "True", 0);
    assert_eval_eq("MakeBoxes[Det[A B]/2,TraditionalForm] === "
                   "FractionBox[MakeBoxes[Det[A B],TraditionalForm],\"2\"]", "True", 0);
    assert_eval_eq("MakeBoxes[Log[10,x]^2,TraditionalForm] === "
                   "RowBox[{SubsuperscriptBox[\"log\",\"10\",\"2\"],\"(\",\"x\",\")\"}]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Log[b,x]^m,TraditionalForm],TraditionalForm] === "
                   "HoldComplete[Power[Log[b,x],m]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[ArcTan[x,y],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[ArcTan[x,y]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[HeavisideTheta[x,y],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[HeavisideTheta[x,y]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Exists[x,x>0,x<1]]] === "
                   "HoldComplete[Exists[x,x>0,x<1]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[ForAll[{x,y},x>0,x<y],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[ForAll[{x,y},x>0,x<y]]", "True", 0);
    assert_eval_eq("MakeBoxes[a-Sum[a[k],{k,n}]+b,TraditionalForm][[1,1,1,2]] === "
                   "MakeBoxes[Sum[a[k],{k,n}],TraditionalForm]", "True", 0);
    assert_eval_leak_free("MakeExpression[RowBox[{SubsuperscriptBox[\"log\",\"b\",\"?\"],"
                          "\"(\",\"x\",\")\"}],TraditionalForm]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[ForAll[x,x>0,x<1]]]");
}

static void interpretation_reading(void) {
    assert_eval_eq("hits=0; effect=0; ib=MakeBoxes[Interpretation[++hits,++effect]];"
                   "{hits,effect}", "{0, 0}", 0);
    assert_eval_eq("ToBoxes[Hold[Interpretation[++hits,++effect]]];"
                   "ToBoxes[HoldComplete[Interpretation[++hits,++effect]]];"
                   "ToBoxes[HoldForm[Interpretation[++hits,++effect]]];"
                   "{hits,effect}", "{0, 0}", 0);
    assert_eval_eq("ib=ToBoxes[Interpretation[++hits,++effect]]; {hits,effect}", "{1, 0}", 0);
    assert_eval_eq("MakeExpression[ib] === HoldComplete[++effect]", "True", 0);
    assert_eval_eq("ToExpression[ib,StandardForm,HoldComplete] === HoldComplete[++effect]", "True", 0);
    assert_eval_eq("effect", "0", 0);
    assert_eval_eq("ToExpression[ib,StandardForm];effect", "1", 0);
    assert_eval_eq("MakeExpression[InterpretationBox[\"x\",MatrixForm[{{a}}]]] === "
                   "HoldComplete[{{a}}]", "True", 0);
    assert_eval_eq("MakeBoxes[Interpretation[a+b,y]^2][[1,1,1]]", "\"(\"", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Tooltip[x,\"help\"]]] === "
                   "HoldComplete[Tooltip[x,\"help\",TooltipStyle->\"TextStyling\"]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Tooltip[x]]] === HoldComplete[Tooltip[x]]","True",0);
    assert_eval_eq("MakeExpression[MakeBoxes[RawBoxes[FractionBox[\"a\",\"b\"]]]] === "
                   "HoldComplete[a/b]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[DisplayForm[SuperscriptBox[\"x\",\"2\"]]]] === "
                   "HoldComplete[x^2]", "True", 0);
    assert_eval_eq("MakeBoxes[DisplayForm[RowBox[{\"x\",\"+\",\"y\"}]]^2][[1,1,1]]", "\"(\"", 0);
    assert_eval_eq("MakeExpression[TooltipBox[\"x\",7]] === HoldComplete[Tooltip[x,7]]","True",0);
    assert_eval_eq("MakeExpression[InterpretationBox[\"x\",Style[u,Bold]]] === "
                   "HoldComplete[Style[u,Bold]]","True",0);
    assert_eval_eq("MakeExpression[MakeBoxes[NumberForm[CubeRoot[x],3]]] === "
                   "HoldComplete[Surd[x,3]]","True",0);
    assert_eval_eq("Quiet[ToExpression[DynamicBox[\"x\"],StandardForm]]", "$Failed",0);
    assert_eval_leak_free("ToBoxes[Interpretation[1+1,2+3],TraditionalForm]");
    assert_eval_leak_free("MakeExpression[MakeBoxes[Tooltip[Style[f[x],Bold],1+2]]]");
}

static void template_reading(void) {
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\",\"y\"},\"trialPair\"]] === "
                   "HoldComplete[trialPair[x,y]]", "True", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\",\"y\"},\"pair\","
                   "InterpretationFunction->(RowBox[{\"v\",\"[\",#2,\",\",#1,\"]\"}]&)]] === "
                   "HoldComplete[v[y,x]]", "True", 0);
    assert_eval_eq("hits=0; MakeExpression[TemplateBox[{\"x\"},\"trial\","
                   "InterpretationFunction->((hits++;#1)&)]];hits", "0", 0);
    assert_eval_eq("Head[MakeExpression[TemplateBox[{\"x\"},\"trial\","
                   "InterpretationFunction->((hits++;#1)&)]][[1]]]", "TemplateBox", 0);
    assert_eval_eq("hits=0; MakeExpression[TemplateBox[{\"x\"},\"trial\","
                   "InterpretationFunction:>(hits++;Function[#1])]]; hits", "0", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\"},\"trial\","
                   "InterpretationFunction->(RowBox[{#1,#2}]&)]]//First//Head", "TemplateBox", 0);
    assert_eval_leak_free("MakeExpression[TemplateBox[{\"x\"},\"trial\","
                          "InterpretationFunction->(RowBox[{#1,#2}]&)]]");
    assert_eval_leak_free("MakeExpression[TemplateBox[{\"x\",42},\"bad\"]]");
}

static void numeric_display(void) {
    assert_eval_eq("MakeBoxes[NumberForm[1.25,2]][[1,1,1]] === MakeBoxes[\"1.3\"]", "True", 0);
    assert_eval_eq("MakeBoxes[PaddedForm[1.2,{5,3}]][[1,1,1]] === MakeBoxes[\"  1.200\"]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[NumberForm[1.234567,3]]] === "
                   "HoldComplete[1.234567]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[NumberForm[1+1,3]]] === HoldComplete[1+1]", "True", 0);
    assert_eval_eq("MakeExpression[ToBoxes[NumberForm[1+1,3]]] === HoldComplete[2]", "True", 0);
    assert_eval_eq("hits=0;MakeBoxes[NumberForm[1.5,3,ExponentFunction->((hits++;#)&)]];hits","0",0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[NumberForm[1.23*^10,3]]]");
    assert_eval_leak_free("MakeBoxes[PaddedForm[-1.2,{4,2}]]");
}

static void assert_screen(const char* source, const char* expected) {
    Expr* e = typed_parse(source);
    ASSERT(e != NULL);
    char* tex = expr_to_latex(e);
    ASSERT_STR_EQ(expected,tex);
    free(tex);
    expr_free(e);
}

static void box_display(void) {
    assert_screen("RawBoxes[FractionBox[\"a\",\"b\"]]","\\frac{a}{b}");
    assert_screen("DisplayForm[SuperscriptBox[\"x\",\"2\"]]","{x}^{2}");
    assert_screen("RawBoxes[InterpretationBox[\"x\",hidden]]","x");
    assert_screen("RawBoxes[TemplateBox[{\"x\",\"y\"},\"point\","
                  "DisplayFunction->(RowBox[{\"(\",#1,\",\",#2,\")\"}]&)]]","(x,y)");
    assert_screen("RawBoxes[TemplateBox[{\"a\"},\"trial\",DisplayFunction->((hits++;#)&)]]","a");
    assert_screen("RawBoxes[\"%$#&\"]","\\%\\$\\#\\&");
    assert_eval_eq("hits","0",0);
    /* Stacked scripts, accents, templates with no DisplayFunction, tokens. */
    assert_screen("RawBoxes[OverscriptBox[\"x\",\"y\"]]","\\overset{y}{x}");
    assert_screen("RawBoxes[UnderoverscriptBox[\"x\",\"i\",\"n\"]]","\\overset{n}{\\underset{i}{x}}");
    assert_screen("RawBoxes[OverscriptBox[\"x\",\"^\"]]","\\hat{x}");
    assert_screen("RawBoxes[TemplateBox[{\"x\",\"2\"},\"Superscript\"]]","{x}^{2}");
    assert_screen("RawBoxes[RowBox[{\"sin\",\"(\",\"x\",\")\"}]]","\\sin (x)");
    assert_screen("RawBoxes[\"1.5`*^20\"]","1.5\\times 10^{20}");
    assert_screen("RawBoxes[\"1.5`20.*^-7\"]","1.5\\times 10^{-7}");
    assert_screen("RawBoxes[\"3``10\"]","3");
    /* Only a whole number mark is a number: the rest is escaped text, so a
     * box string can never put live TeX (a part tag) into the notebook. */
    assert_screen("RawBoxes[\"2*x\"]","2*x");
    assert_screen("RawBoxes[\"1*^}\\\\htmlData{mp=9}{x\"]",
                  "1*\\text{\\textasciicircum{}}\\}\\backslash{}htmlData\\{mp=9\\}\\{x");
    assert_screen("RawBoxes[\"1*^2x\"]","1*\\text{\\textasciicircum{}}2x");
    assert_screen("RawBoxes[\"\\\"50% off\\\"\"]","\\text{50\\% off}");
    /* A box that is not wrapped is an ordinary value, shown as code. */
    assert_screen("SqrtBox[x]","SqrtBox[x]");
}

/* e evaluated, in the notebook's two notations. */
static void assert_notebook(const char* source, const char* traditional, const char* standard) {
    Expr* e = parse_expression(source);
    ASSERT(e != NULL);
    Expr* v = evaluate(e);
    char* t = expr_to_latex(v);
    char* s = expr_to_latex_form(v,LATEX_FORM_STANDARD);
    ASSERT_STR_EQ(traditional,t);
    ASSERT_STR_EQ(standard,s);
    free(t);
    free(s);
    expr_free(v);
    expr_free(e);
}

/* The selectable StandardForm and the parts its tags name, joined by |. */
static void assert_selectable(const char* in, const char* tex, const char* want) {
    Expr* p = parse_expression(in);
    Expr* e = evaluate(p);
    LatexParts parts;
    char* s = expr_to_latex_selectable(e, &parts);
    ASSERT_STR_EQ(s, tex);
    char text[512] = "";
    for (size_t i = 0; i < parts.count; i++) {
        if (i) strncat(text, "|", sizeof text - strlen(text) - 1);
        strncat(text, parts.text[i], sizeof text - strlen(text) - 1);
    }
    ASSERT_STR_EQ(text, want);
    free(s); latex_parts_free(&parts); expr_free(e); expr_free(p);
}

/* Subscript and its relatives are typeset without any rule. */
static void script_display(void) {
    assert_notebook("Subscript[x,i]","{x}_{i}","{\\mathrm{x}}_{\\mathrm{i}}");
    assert_notebook("Subscript[x,1,2]^2","{x}_{1,2}^{2}","{\\mathrm{x}}_{1,2}^{2}");
    /* Selectable: the exponent sits above the subscript, as in Subsuperscript,
     * so the base carries no tag of its own; alone it does. */
    assert_selectable("Subscript[x,i]^2","\\htmlData{mp=0}{{\\htmlData{mp=1}{\\mathrm{x}}}"
                      "_{\\htmlData{mp=2}{\\mathrm{i}}}^{\\htmlData{mp=3}{2}}}",
                      "Subscript[x, i]^2|x|i|2");
    assert_selectable("{Subscript[x,i]}","\\htmlData{mp=0}{\\{\\htmlData{mp=1}{"
                      "{\\htmlData{mp=2}{\\mathrm{x}}}_{\\htmlData{mp=3}{\\mathrm{i}}}}\\}}",
                      "{Subscript[x, i]}|Subscript[x, i]|x|i");
    assert_notebook("Subscript[x,\"max\"]","{x}_{\\text{max}}","{\\mathrm{x}}_{\\text{max}}");
    /* A second exponent needs a boundary: x^{2}^{2} is not TeX. */
    assert_notebook("Superscript[x,2]^2","({x}^{2})^{2}","({\\mathrm{x}}^{2})^{2}");
    assert_notebook("Subsuperscript[x,1,2]","{x}_{1}^{2}","{\\mathrm{x}}_{1}^{2}");
    assert_notebook("Overscript[x,y]","\\overset{y}{x}","\\overset{\\mathrm{y}}{\\mathrm{x}}");
    assert_notebook("Overscript[x,\"^\"]","\\hat{x}","\\hat{\\mathrm{x}}");
    assert_notebook("OverHat[abc]","\\widehat{abc}","\\widehat{\\mathrm{abc}}");
    assert_notebook("OverVector[p]","\\vec{p}","\\vec{\\mathrm{p}}");
    assert_notebook("Overscript[x]","Overscript[x]","\\mathrm{Overscript}{\\left[\\mathrm{x}\\right]}");
}

/* MakeBoxes and Format rules reach the notebook, at any depth. */
static void user_rule_display(void) {
    assert_eval_eq("MakeBoxes[ntG[x_],TraditionalForm]:=SuperscriptBox[\"g\",MakeBoxes[x,TraditionalForm]]","Null",0);
    assert_notebook("2 ntG[a]","2\\,{g}^{a}","2\\,\\mathrm{ntG}{\\left[\\mathrm{a}\\right]}");
    assert_notebook("ntG[a]^2","({g}^{a})^{2}","\\mathrm{ntG}{\\left[\\mathrm{a}\\right]}^{2}");
    assert_eval_eq("ntP/:MakeBoxes[ntP[x_],f_]:=RowBox[{MakeBoxes[x,f],\"+\",\"1\"}]","Null",0);
    assert_notebook("x^ntP[a]","x^{a+1}","\\mathrm{x}^{\\mathrm{a}+1}");
    assert_notebook("2 ntP[a]","2\\,(a+1)","2\\,(\\mathrm{a}+1)");
    assert_eval_eq("ntS/:MakeBoxes[ntS,TraditionalForm]:=\"S\"","Null",0);
    assert_notebook("{ntS}","\\{S\\}","\\{\\mathrm{ntS}\\}");
    assert_eval_eq("Format[ntF[x_]]:=x+1","Null",0);
    assert_notebook("ntF[3]","4","4");
    assert_eval_eq("Format[ntQ[x_]]:=\"yes\"/;x>0","Null",0);
    assert_notebook("{ntQ[1],ntQ[-1]}","\\{\\text{yes}, ntQ[-1]\\}",
                    "\\{\\text{yes}, \\mathrm{ntQ}{\\left[-1\\right]}\\}");
    /* A held pattern is not a value: no rule applies inside it. */
    assert_notebook("HoldPattern[ntF[3]]","HoldPattern[ntF[3]]",
                    "\\mathrm{HoldPattern}{\\left[\\mathrm{ntF}{\\left[3\\right]}\\right]}");
    /* The part a reader selects is still the expression, not its display. */
    Expr* e = parse_expression("ntF[3]");
    LatexParts parts;
    char* tex = expr_to_latex_selectable(e,&parts);
    ASSERT_STR_EQ("\\htmlData{mp=0}{4}",tex);
    ASSERT(parts.count == 1);
    ASSERT_STR_EQ("ntF[3]",parts.text[0]);
    latex_parts_free(&parts);
    free(tex);
    expr_free(e);
    /* The box writer brackets a user script or fraction under a power. */
    assert_eval_eq("MakeBoxes[ntG[a]^2,TraditionalForm]",
                   "SuperscriptBox[RowBox[{\"(\", SuperscriptBox[\"g\", \"a\"], \")\"}], \"2\"]",0);
    assert_eval_eq("ClearAll[ntP,ntS,ntF,ntQ];MakeBoxes[ntG[x_],TraditionalForm]=.","Null",0);
    /* Rules that mention their own input, or each other, display once: a
     * value left inside a rule's boxes is shown as itself, never offered to
     * the rules again (these recursed until the stack overflowed). */
    assert_eval_eq("MakeBoxes[ntC,fm_]:=SuperscriptBox[ntC,2]","Null",0);
    assert_notebook("ntC","{ntC}^{2}","{\\mathrm{ntC}}^{2}");
    assert_eval_eq("ntR/:MakeBoxes[ntR,fm_]:=ntR","Null",0);
    assert_notebook("ntR","ntR","\\mathrm{ntR}");
    assert_eval_eq("MakeBoxes[ntU,f_]:=ntV;MakeBoxes[ntV,f_]:=ntU","Null",0);
    assert_notebook("ntU","ntV","\\mathrm{ntV}");
    assert_notebook("{ntU,ntV}","\\{ntV, ntU\\}","\\{\\mathrm{ntV}, \\mathrm{ntU}\\}");
    /* A rule that returns a value rather than boxes: the value is shown in
     * the built-in notation, not as a placeholder. */
    assert_eval_eq("MakeBoxes[ntH[x_],_]:=x","Null",0);
    assert_notebook("ntH[ntH[a]]","ntH[a]","\\mathrm{ntH}{\\left[\\mathrm{a}\\right]}");
    assert_eval_eq("ClearAll[ntR];MakeBoxes[ntC,fm_]=.;MakeBoxes[ntU,f_]=.;"
                   "MakeBoxes[ntV,f_]=.;MakeBoxes[ntH[x_],_]=.","Null",0);
}

static void preserved_input(void) {
    #define SAVE BOX_KEEP_OPTION "->True"
    #define DROP BOX_KEEP_OPTION "->False"
    assert_eval_eq("Options[MakeBoxes] === {KeepExpression -> False}", "True", 0);
    assert_eval_eq("Options[ToBoxes] === {KeepExpression -> False}", "True", 0);
    assert_eval_eq("MakeBoxes[x," DROP "] === MakeBoxes[x]", "True", 0);
    assert_eval_eq("ToBoxes[x,TraditionalForm," DROP "] === ToBoxes[x,TraditionalForm]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[1+1," SAVE "]] === HoldComplete[1+1]", "True", 0);
    assert_eval_eq("MakeExpression[ToBoxes[1+1," SAVE "]] === HoldComplete[2]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[MatrixForm[{{u,v}}]," SAVE "]] === "
                   "HoldComplete[MatrixForm[{{u,v}}]]", "True", 0);
    assert_eval_eq("MakeExpression[MakeBoxes[Style[x,Bold],TraditionalForm," SAVE "],"
                   "TraditionalForm] === HoldComplete[Style[x,Bold]]", "True", 0);
    assert_eval_eq("hits=0; saved=MakeBoxes[++hits," SAVE "]; "
                   "ToExpression[saved,StandardForm,HoldComplete] === HoldComplete[++hits] && hits==0",
                   "True", 0);
    assert_eval_eq("edited=ReplacePart[saved,{1,1}->\"3\"]; "
                   "{ToExpression[edited,StandardForm],hits}", "{3, 0}", 0);
    assert_eval_eq("ToExpression[saved,StandardForm];hits", "1", 0);
    assert_eval_eq("saved=ToBoxes[++hits,TraditionalForm," SAVE "]; "
                   "edited=ReplacePart[saved,{1,1,1}->\"3\"];"
                   "{ToExpression[saved,TraditionalForm],ToExpression[edited,TraditionalForm],hits}",
                   "{2, 3, 2}", 0);
    assert_eval_eq("Check[MakeBoxes[x," BOX_KEEP_OPTION "->u],bad,MakeBoxes::opttf]", "bad", 0);
    assert_eval_eq("SetOptions[MakeBoxes," SAVE "];Head[MakeBoxes[u]]", "TagBox", 0);
    assert_eval_eq("SetOptions[MakeBoxes," DROP "];MakeBoxes[u]", "\"u\"", 0);
    assert_eval_leak_free("MakeExpression[MakeBoxes[HoldForm[x+1]," SAVE "]]");
    /* Replacing a token everywhere must not rewrite a second snapshot.
     * A payload-only or form edit discards the old interpretation too. */
    assert_eval_eq("saved=MakeBoxes[x^2+1," SAVE "]; "
                   "MakeExpression[saved/.\"2\"->\"3\"] === HoldComplete[x^3+1]", "True", 0);
    assert_eval_eq("MakeExpression[saved/.\"x\"->\"y\"] === HoldComplete[y^2+1]", "True", 0);
    assert_eval_eq("MakeExpression[saved /. 2->3] === HoldComplete[x^2+1]", "True", 0);
    assert_eval_eq("MakeExpression[saved /. x->y] === HoldComplete[x^2+1]", "True", 0);
    assert_eval_eq("saved=MakeBoxes[MatrixForm[{{x}}]," SAVE "];"
                   "MakeExpression[ToExpression[ToString[InputForm[saved]]]] === "
                   "HoldComplete[MatrixForm[{{x}}]]", "True", 0);
    assert_eval_eq("MakeExpression[saved,TraditionalForm] === HoldComplete[{{x}}]", "True", 0);
    /* Fixed vectors for visible \"1\" with integer 1 and binary64 1.25.
     * These are independent of the native byte order and pointer size. */
    char fingerprint[65];
    Expr* shown = expr_new_string("1");
    Expr* value = expr_new_integer(1);
    ASSERT(box_fingerprint(shown,value,false,fingerprint));
    ASSERT_STR_EQ("cb99c8c6850c83faebe488dd0960f2322119ea3b42c61fc7d447836717dc1bff",fingerprint);
    ASSERT(box_fingerprint(shown,value,true,fingerprint));
    ASSERT_STR_EQ("5c5f8391d18851954658f9166a06bcdf1dad1f8fa216249fa1a3f3b36e4b8d30",fingerprint);
    expr_free(value);
    value = expr_new_real(1.25);
    ASSERT(box_fingerprint(shown,value,false,fingerprint));
    ASSERT_STR_EQ("f77919843b4df7bc4abae8666be08e41010bbe71e633674ebd8483ffd19d678f",fingerprint);
    expr_free(value);
#ifdef USE_MPFR
    value = parse_expression("1.25`20");
    ASSERT(value && value->type == EXPR_MPFR);
    ASSERT(box_fingerprint(shown,value,false,fingerprint));
    expr_free(value);
    char higher[65];
    value = parse_expression("1.25`30");
    ASSERT(value && value->type == EXPR_MPFR);
    ASSERT(box_fingerprint(shown,value,false,higher));
    ASSERT(strcmp(fingerprint,higher));
    expr_free(value);
#endif
    expr_free(shown);
    /* Only a reference to the source and a fixed-size fingerprint. */
    Expr* request = parse_expression("MakeBoxes[f[a,b]," SAVE "]");
    ASSERT(request != NULL);
    Expr* result = boxes_make(request);
    ASSERT(result && result->type == EXPR_FUNCTION && result->data.function.arg_count == 2);
    Expr** pair = result->data.function.args;
    ASSERT(pair[0]->data.function.args[1] == request->data.function.args[0]);
    ASSERT(pair[1]->data.function.args[0]->type == EXPR_STRING);
    expr_free(request);
    expr_free(result);
    #undef DROP
    #undef SAVE
}

static void editor_boxes(void) {
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"+\",FractionBox[\"b\",RowBox[{\"c\",\"*\"}]]}]] === "
                   "ErrorBox[RowBox[{\"a\",\"+\",FractionBox[\"b\",ErrorBox[RowBox[{\"c\",\"*\"}]]]}]]", "True", 0);
    assert_eval_eq("MakeExpression[FractionBox[RowBox[{\"a\",\"+\"}],RowBox[{\"b\",\"*\"}]]] === "
                   "ErrorBox[FractionBox[ErrorBox[RowBox[{\"a\",\"+\"}]],RowBox[{\"b\",\"*\"}]]]", "True", 0);
    assert_eval_eq("MakeExpression[FractionBox[\"x\",\"(y\"]] === "
                   "ErrorBox[FractionBox[\"x\",ErrorBox[\"(y\"]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"+\",\"q*\"}]] === "
                   "ErrorBox[ErrorBox[RowBox[{\"x\",\"+\",\"q*\"}]]]", "True", 0);
    assert_eval_eq("MakeExpression[ErrorBox[\"x\"]] === "
                   "HoldComplete[x]", "True", 0);
    assert_eval_eq("MakeExpression[\"\"] === "
                   "HoldComplete[Null]", "True", 0);
    assert_eval_eq("MakeExpression[FractionBox[\"1\",\"\"]] === "
                   "HoldComplete[Times[1, Power[Null, -1]]]", "True", 0);
    assert_eval_eq("MakeExpression[FractionBox[\"1\",\" \"]] === "
                   "HoldComplete[Times[1, Power[Null, -1]]]", "True", 0);
    assert_eval_eq("MakeExpression[SqrtBox[\"\"]]", "HoldComplete[Sqrt[Null]]", 1);
    assert_eval_eq("MakeExpression[SubscriptBox[\"x\",\"\"]] === "
                   "HoldComplete[Subscript[x,Null]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"+\",\"\"}]] === "
                   "ErrorBox[ErrorBox[RowBox[{\"x\",\"+\",\"\"}]]]", "True", 0);
    assert_eval_eq("MakeExpression[SuperscriptBox[\"x\",\"\\[Placeholder]\"]] === "
                   "HoldComplete[x^\\[Placeholder]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"(\",\"x\",\")\"}]] === "
                   "HoldComplete[f*x]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"(\",\"x\",\")\"}],TraditionalForm] === "
                   "HoldComplete[f[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"g\",\"[\",\"x\",\"]\",\",\",\"y\",\"]\"}]] === "
                   "HoldComplete[f[g[x],y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[\",\"[\",\"2\",\"]\",\"]\"}]] === "
                   "HoldComplete[a[[2]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"<|\",\"a\",\"->\",\"1\",\"|>\"}]] === "
                   "HoldComplete[<|a->1|>]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"x\",\",\",\"]\"}]] === "
                   "HoldComplete[f[x,Null]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\"(\",\"x\",\"+\",\"y\",\")\",\"^\",\"3\"}]] === "
                   "HoldComplete[2*(x+y)^3]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"+\",\"f\",\"[\",\"a\",\"+\",\"b\",\"]\"}]] === "
                   "HoldComplete[x+f[a+b]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\",\"a\",\",\",\"{\",\"b\",\",\",\"c\",\"}\",\"}\"}]] === "
                   "HoldComplete[{a,{b,c}}]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"x\",\"]\",\"[\",\"y\",\"]\"}]] === "
                   "HoldComplete[f[x][y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"a\",\"=\", \"2\",\"]\"}]] === "
                   "HoldComplete[f[a=2]]", "True", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"(\",\"x\",\"]\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"f\",\"[\",\"x\",\",\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"x\",\")\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"(\",\"x\",\"+\",\")\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"f\",\"[\",\"g\",\"[\",\"x\",\"]\"}]]]", "ErrorBox", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"]\"}]] === "
                   "HoldComplete[f[]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\",\",\"x\",\"]\"}]] === "
                   "HoldComplete[f[Null,x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"x\",\",\",\",\",\"y\",\"]\"}]] === "
                   "HoldComplete[f[x,Null,y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[\",\"x\",\"]\",\"+\",\"b\",\"[\",\"y\",\"]\"}]] === "
                   "HoldComplete[a[x]+b[y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"(\",\"x\",\"+\",\"y\",\")\",\"(\",\"a\",\"+\",\"b\",\")\"}]] === "
                   "HoldComplete[(x+y)*(a+b)]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"[\",\"[\",\"1\",\",\",\"2\",\"]\",\"]\"}]] === "
                   "HoldComplete[x[[1,2]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"<|\",\"a\",\"->\",\"b\",\",\",\"c\",\"->\",\"d\",\"|>\"}]] === "
                   "HoldComplete[<|a->b,c->d|>]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"a\",\"]\",\"[\",\"[\",\"2\",\"]\",\"]\"}]] === "
                   "HoldComplete[f[a][[2]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"(\",\"x\",\")\",\"]\"}]] === "
                   "HoldComplete[f[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\",\"}\"}]] === "
                   "HoldComplete[{}]", "True", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"f\",\"(\",\"x\",\",\",\"y\",\")\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"(\",\"x\",\",\",\"y\",\")\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"f\",\"[\",\"x\",\"+\",\"]\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"[\",\"a\",\"]\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"x\",\"[\",\"[\",\"1\",\"]\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"a\",\"+\",\"(\",\"b\",\"*\",\")\"}]]]", "ErrorBox", 0);
    assert_eval_leak_free("MakeExpression[RowBox[{\"a\",\"+\",FractionBox[\"b\",RowBox[{\"c\",\"*\"}]]}]]");
    assert_eval_leak_free("MakeExpression[FractionBox[RowBox[{\"a\",\"+\"}],RowBox[{\"b\",\"*\"}]]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"[\",\"g\",\"[\",\"x\",\"]\",\",\",\"y\",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"<|\",\"a\",\"->\",\"1\",\"|>\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"[\",\"x\",\"+\",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"x\",\"[\",\"[\",\"1\",\"]\"}]]");
}

static void editor_spacing(void) {
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",RowBox[{\"x\",\",\",\" \"}],\"]\"}]] === "
                   "HoldComplete[f[x,Null]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\" \",\"!\"}]] === "
                   "HoldComplete[Factorial[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"x\",\",\",\" \",\"y\",\"]\"}]] === "
                   "HoldComplete[f[x, y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",RowBox[{\"x\",\",\",\" \",\"y\"}],\"]\"}]] === "
                   "HoldComplete[f[x, y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\",RowBox[{\"1\",\",\",\" \",\"2\",\",\",\" \",\"3\"}],\"}\"}]] === "
                   "HoldComplete[List[1, 2, 3]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\",\"1\",\",\",\" \",\"2\",\" \",\",\",\"3\",\"}\"}]] === "
                   "HoldComplete[List[1, 2, 3]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\" \",\"]\"}]] === "
                   "HoldComplete[f[]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\" \",\"y\"}]] === "
                   "HoldComplete[Times[x, y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"3\",\" \",\"x\",\"+\",\" \",\"1\"}]] === "
                   "HoldComplete[Plus[Times[3, x], 1]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\" \",\"+\",\" \",\"1\"}]] === "
                   "HoldComplete[Plus[x, 1]]", "True", 0);
    assert_eval_eq("MakeExpression[FractionBox[\"1\",RowBox[{\"x\",\"+\",\" \",\"1\"}]],StandardForm] === "
                   "HoldComplete[Times[1, Power[Plus[x, 1], -1]]]", "True", 0);
    assert_eval_eq("MakeExpression[SuperscriptBox[RowBox[{\"(\",RowBox[{\"x\",\" \",\"+\",\" \",\"1\"}],\")\"}],\"2\"],StandardForm] === "
                   "HoldComplete[Power[Plus[x, 1], 2]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{SubsuperscriptBox[\"\\[Integral]\",\"0\",\"1\"],RowBox[{\"x\",\" \",RowBox[{\"\\[DifferentialD]\",\"x\"}]}]}],StandardForm] === "
                   "HoldComplete[Integrate[x, List[x, 0, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[[\",\"1\",\"]]\"}]] === "
                   "HoldComplete[Part[a, 1]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"@\",\"x\"}]] === "
                   "HoldComplete[f[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"//\",\"f\"}]] === "
                   "HoldComplete[f[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"'\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Derivative[1][f][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\" \",\"+\",\" \"}]] === "
                   "ErrorBox[ErrorBox[RowBox[List[\"x\", \" \", \"+\", \" \"]]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\" \",\",\",\" \",\"]\"}]] === "
                   "HoldComplete[f[Null, Null]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\" \",\" \",\"y\"}]] === "
                   "HoldComplete[Times[x, y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\" \",\"[[\",\"1\",\"]]\"}]] === "
                   "HoldComplete[Part[a, 1]]", "True", 0);
    /* Only an entire grouped row denotes a traditional call. */
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\"(\",\"x\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[2, Plus[x, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\"(\",RowBox[{\"x\",\"+\",\"1\"}],\")\"}],TraditionalForm] === "
                   "HoldComplete[2[Plus[x, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"(\",\"a\",\"+\",\"b\",\")\",\"(\",\"c\",\"+\",\"d\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[Plus[a, b], Plus[c, d]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\" \",\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[x, Plus[y, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"sin\",\"(\",\"x\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Sin[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"(\",\"x\",\",\",\"y\",\")\"}],TraditionalForm] === "
                   "ErrorBox[ErrorBox[RowBox[List[\"f\", \"(\", \"x\", \",\", \"y\", \")\"]]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"^\",\"2\",\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[Power[x, 2], Plus[y, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"(\",\"x\",\")\",\"(\",\"y\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[f, x, y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"'\",\"(\",\"x\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[Derivative[1][f], x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\" \",\"x\",\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[2, x, Plus[y, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\"(\",\"x\",\")\"}],TraditionalForm] === "
                   "HoldComplete[2[x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"\\\"abc\\\"\",\"(\",\"x\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[\"abc\", Plus[x, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{FractionBox[\"1\",\"2\"],\"(\",\"x\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[Times[1, Power[2, -1]], Plus[x, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{SuperscriptBox[\"x\",\"2\"],\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[Power[x, 2], Plus[y, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{SubscriptBox[\"f\",\"1\"],\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[Subscript[f, 1], Plus[y, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[x, Plus[y, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"(\",\"y\",\")\"}],TraditionalForm] === "
                   "HoldComplete[x[y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"sin\",\"(\",\"x\",\"+\",\"1\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[sin, Plus[x, 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{RowBox[{\"f\",\"(\",\"x\",\")\"}],\"(\",\"y\",\")\"}],TraditionalForm] === "
                   "HoldComplete[f[x][y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{SuperscriptBox[\"x\",\"2\"],\"(\",\"y\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Power[x, 2][y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\" \",\"(\",\"x\",\")\"}],TraditionalForm] === "
                   "HoldComplete[Times[f, x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"(\",\"y\",\")\",\"+\",\"1\"}],TraditionalForm] === "
                   "HoldComplete[Plus[Times[x, y], 1]]", "True", 0);
    assert_eval_leak_free("MakeExpression[RowBox[{\"x\",\"^\",\"2\",\"(\",\"y\",\"+\",\"1\",\")\"}],TraditionalForm]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"x\",\" \",\"+\",\" \"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"a\",\" \",\"[[\",\"1\",\"]]\"}]]");
}

static void editor_postfix(void) {
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"'''\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Derivative[3][f][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"'\",\"''''\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Derivative[5][f][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"!\",\" \",\"y\"}]] === "
                   "HoldComplete[Times[Factorial[x], y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"!\",\" \",\"a\"}]] === "
                   "HoldComplete[Not[a]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"''\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Derivative[2][f][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"#\",\"+\",\"1\",\"&\"}]] === "
                   "HoldComplete[Function[Plus[Slot[1], 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"+\",\"y\",\"!\",\" \",\"z\"}]] === "
                   "HoldComplete[Plus[x, Times[Factorial[y], z]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"!\",\" \",\"a\",\" \",\"&&\",\" \",\"b\"}]] === "
                   "HoldComplete[And[Not[a], b]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"!\",\" \",\"a\",\"==\",\"b\"}]] === "
                   "HoldComplete[Not[Equal[a, b]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"!\",\" \",\"f\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Not[f[x]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"''\",\"'\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Derivative[3][f][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"'\",\"''\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Derivative[3][f][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"!!\",\" \",\"y\"}]] === "
                   "HoldComplete[Times[Factorial2[x], y]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\" \",\"#\",\"+\",\"1\",\" \",\"&\"}]] === "
                   "HoldComplete[Function[Plus[Times[2, Slot[1]], 1]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"#\",\"+\",\"1\",\"&\",\"[\",\"x\",\"]\"}]] === "
                   "HoldComplete[Function[Plus[Slot[1], 1]][x]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"!\",\"^\",\"2\"}]] === "
                   "HoldComplete[Power[Factorial[x], 2]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"^\",\"2\",\"!\"}]] === "
                   "HoldComplete[Power[x, Factorial[2]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"=\",\"#\",\"+\",\"1\",\"&\"}]] === "
                   "HoldComplete[Set[a, Function[Plus[Slot[1], 1]]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"!\",\" \",\"a\",\",\",\"x\",\"!\",\"]\"}]] === "
                   "HoldComplete[f[Not[a], Factorial[x]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"+\",\"!\"}]] === "
                   "ErrorBox[ErrorBox[RowBox[List[\"x\", \"+\", \"!\"]]]]", "True", 0);
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"''\",\"[\",\"x\",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"x\",\"+\",\"y\",\"!\",\" \",\"z\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"#\",\"+\",\"1\",\"&\",\"[\",\"x\",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"x\",\"+\",\"!\"}]]");
}

static void editor_slots(void) {
    assert_eval_eq("MakeExpression[RowBox[{\"f\", \"[\", \"\", \"]\"}]] === "
                   "HoldComplete[f[]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\", RowBox[{\"a\", \",\", \"\", \",\", \"b\"}], \"}\"}]] === "
                   "HoldComplete[{a,Null,b}]", "True", 0);
    assert_eval_eq("MakeExpression[GridBox[{{\"1\", RowBox[{\"2\", \"+\"}]}, {\"3\", \"4\"}}]] === "
                   "ErrorBox[GridBox[{{\"1\",ErrorBox[RowBox[{\"2\",\"+\"}]]},{\"3\",\"4\"}}]]", "True", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\",RowBox[{\"2\",\"+\"}]},\"RowDefault\"]] === "
                   "ErrorBox[RowBox[{\"Row\",\"[\",RowBox[{\"{\",\"x\",\",\",ErrorBox[RowBox[{\"2\",\"+\"}]],\"}\"}],\"]\"}]]", "True", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\",RowBox[{\"2\",\"+\"}]},\"custom\"]] === "
                   "ErrorBox[RowBox[{\"custom\",\"[\",\"x\",\",\",ErrorBox[RowBox[{\"2\",\"+\"}]],\"]\"}]]", "True", 0);
    assert_eval_eq("MakeExpression[TagBox[GridBox[{{\"\\[Piecewise]\",GridBox[{{\"a\",RowBox[{\"2\",\"+\"}]},{\"b\",\"False\"}}]}}],\"Piecewise\"]] === "
                   "ErrorBox[RowBox[{\"Piecewise\",\"[\",GridBox[{{\"a\",ErrorBox[RowBox[{\"2\",\"+\"}]]},{\"b\",\"False\"}}],\"]\"}]]", "True", 0);
    assert_eval_eq("MakeExpression[GridBox[{{\"1\",\"x+\"},{\"2\",\"3\"}}]] === "
                   "ErrorBox[GridBox[{{\"1\",ErrorBox[\"x+\"]},{\"2\",\"3\"}}]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\",\"\",\"}\"}]] === "
                   "HoldComplete[{}]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"a\",\",\",\"\",\",\",\"b\",\"]\"}]] === "
                   "HoldComplete[f[a,Null,b]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"g\",\"[\",\"\",\"]\",\"]\"}]] === "
                   "HoldComplete[f[g[]]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"g\",\"[\",\"x\",\"]\",\",\",\"\",\"]\"}]] === "
                   "HoldComplete[f[g[x],Null]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",\"\",\",\",\"\",\"]\"}]] === "
                   "HoldComplete[f[Null,Null]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"{\",RowBox[{\"a\",\",\",RowBox[{\"b\",\"+\"}]}],\"}\"}]] === "
                   "ErrorBox[RowBox[{\"{\",\"a\",\",\",ErrorBox[RowBox[{\"b\",\"+\"}]],\"}\"}]]", "True", 0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",RowBox[{\"\"}],\"]\"}]] === "
                   "HoldComplete[f[Null]]", "True", 0);
    assert_eval_leak_free("MakeExpression[GridBox[{{\"1\", RowBox[{\"2\", \"+\"}]}, {\"3\", \"4\"}}]]");
    assert_eval_leak_free("MakeExpression[TemplateBox[{\"x\",RowBox[{\"2\",\"+\"}]},\"RowDefault\"]]");
    assert_eval_leak_free("MakeExpression[TagBox[GridBox[{{\"\\[Piecewise]\",GridBox[{{\"a\",RowBox[{\"2\",\"+\"}]},{\"b\",\"False\"}}]}}],\"Piecewise\"]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"{\",RowBox[{\"a\",\",\",RowBox[{\"b\",\"+\"}]}],\"}\"}]]");
    assert_eval_leak_free("MakeExpression[TemplateBox[{\",\",\"a\",RowBox[{\"x\",\"+\"}]},\"RowWithSeparator\"]]");
}

static void invalid_input(void) {
    assert_eval_eq("Head[MakeExpression[RowBox[{\"x\",\"+\"}]]]", "ErrorBox", 0);
    assert_eval_eq("Head[MakeExpression[RowBox[{}]]]", "ErrorBox", 0);
    assert_eval_eq("MakeExpression[TemplateBox[{\"x\"},\"custom\"]] === "
                   "HoldComplete[custom[x]]", "True", 0);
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
    assert_eval_eq("Attributes[Interpretation]", "{HoldAll, Protected}", 0);
    assert_eval_eq("Attributes[TooltipBox]", "{Protected}", 0);
    assert_eval_eq("Attributes[TemplateBox]", "{Protected}", 0);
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
    assert_eval_eq("hits=0;MakeBoxes[guarded[1]," BOX_KEEP_OPTION "->True];hits","1",0);
    assert_eval_eq("hits=0;MakeBoxes[guarded[1],TraditionalForm," BOX_KEEP_OPTION "->True];hits","1",0);
    assert_eval_eq("hits=0;MakeBoxes[step[x_],fm_] := (hits++;MakeBoxes[x,fm]);"
                   "{ToBoxes[step[step[2]]],hits}","{\"2\", 2}",0);
}

static void coordinate_notation(void) {
    const char* declare = "Notation[RowBox[{\"k\",\"z\"}] ⟺ co[z],\"kz\"]";
    const char* remove = "RemoveNotation[RowBox[{\"k\",\"z\"}] ⟺ co[z],\"kz\"]";
    const char* fraction = "Notation[FractionBox[\"k\",RowBox[{\"k\",\"z\"}]] ⟺ base[z],\"k/kz\"]";
    assert_eval_eq("Quiet[Notation[RowBox[{\"k\",\"z\"}] ⟺ co[x],\"kz\"]]","$Failed",0);
    assert_eval_eq("Quiet[Notation[RowBox[{\"k\",\"z\"}] ⟺ co[z],\"kq\"]]","$Failed",0);
    assert_eval_eq(declare,"Null",0);
    assert_eval_eq("HoldComplete[kz,kz1,Foo`kz]","HoldComplete[co[z], kz1, Foo`kz]",1);
    assert_eval_eq("Block[{},RemoveNotation[RowBox[{\"k\",\"z\"}] ⟺ co[z],\"kz\"];"
                   "ToExpression[\"kz\",InputForm,HoldComplete]]","HoldComplete[kz]",1);
    assert_eval_eq("MakeExpression[ToBoxes[kz]]","HoldComplete[co[z]]",1);
    assert_eval_eq(fraction,"Null",0);
    assert_eval_eq("HoldComplete[k/kz,k / kz]","HoldComplete[base[z], Times[k, Power[kz, -1]]]",1);
    assert_eval_eq("MakeExpression[ToBoxes[k/kz]]","HoldComplete[base[z]]",1);
    assert_eval_eq("RemoveNotation[FractionBox[\"k\",RowBox[{\"k\",\"z\"}]] ⟺ base[z],\"k/kz\"]","Null",0);
    assert_eval_eq(remove,"Null",0);
    assert_eval_eq("HoldComplete[kz]","HoldComplete[kz]",1);
}

static void ordered_input(void) {
    const char* grid = "Notation[RowBox[{\"[\",GridBox[g_],\"]\"}] ⟺ g_]";
    const char* space = "Notation[RowBox[{a_,\" \",b_}] ⟹ beside[a_,b_]]";
    const char* dot = "Notation[RowBox[{a_,\".\",b_}] ⟹ contract[a_,b_]]";
    const char* script = "Notation[SuperscriptBox[a_,\"T\"] ⟹ raised[a_]]";
    const char* plain = "HoldComplete[Times[Power[u, T], v]]";
    const char* read = "MakeExpression[RowBox[{SuperscriptBox[\"u\",\"T\"],\" \",\"v\"}]]";
    const char* square = "MakeExpression[RowBox[{\"[\",GridBox[{{\"1\"},{\"2\"}}],\"]\"}]]";
    assert_eval_eq("HoldComplete[u^T v]",plain,1);
    assert_eval_eq(read,plain,1);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"[\",GridBox[{{\"1\"}}],\"]\"}]]]",
                   "ErrorBox",1);
    assert_eval_eq(grid,"Null",0);
    assert_eval_eq(space,"Null",0);
    assert_eval_eq(script,"Null",0);
    assert_eval_eq(dot,"Null",0);
    assert_eval_eq("Quiet[Notation[RowBox[{a_,\" \",b_}] ⟹ other[a_,b_]]]","$Failed",0);
    assert_eval_eq("Quiet[Notation[SuperscriptBox[a_,\"Q\"] ⟹ other[b_]]]","$Failed",0);
    assert_eval_eq("Quiet[Notation[RowBox[{\"[\",GridBox[g_],\"]\"}] ⟺ h_]]","$Failed",0);
    assert_eval_eq("HoldComplete[u^T v,v u^T,u^T A v,u (v w)]",
                   "HoldComplete[beside[raised[u], v], beside[v, raised[u]], "
                   "beside[beside[raised[u], A], v], beside[u, beside[v, w]]]",1);
    assert_eval_eq("HoldComplete[u*v,Times[u,v],u.v,Dot[u,v],Power[u,T],u^(T),u^Q]",
                   "HoldComplete[Times[u, v], Times[u, v], contract[u, v], Dot[u, v], "
                   "Power[u, T], Power[u, T], Power[u, Q]]",1);
    assert_eval_eq("HoldComplete[f[x],a[[1]],2u]","HoldComplete[f[x], Part[a, 1], beside[2, u]]",1);
    assert_eval_eq(read,"HoldComplete[beside[raised[u], v]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"v\",SuperscriptBox[\"u\",\"T\"]}]]",
                   "HoldComplete[beside[v, raised[u]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\".\",\"v\"}]]","HoldComplete[contract[u, v]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\"*\",\"v\"}]]","HoldComplete[Times[u, v]]",1);
    assert_eval_eq(square,"HoldComplete[List[List[1], List[2]]]",1);
    /* Declared grid literals in flat rows. Only a directly preceding
     * name, call, derivative or part consumes the grid as an argument. */
    #define GRID_ONE "\"[\",GridBox[{{\"1\"}}],\"]\""
    assert_eval_eq("MakeExpression[RowBox[{\"Det\",\"[\"," GRID_ONE ",\"]\"}]]",
                   "HoldComplete[Det[List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"Dot\",\"[\"," GRID_ONE ",\",\",\" \","
                   "\"[\",GridBox[{{\"2\"}}],\"]\",\"]\"}]]",
                   "HoldComplete[Dot[List[List[1]], List[List[2]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[\",\"[\",\"1\",\"]\",\"]\"}]]",
                   "HoldComplete[Part[a, 1]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[\",\"[\",\"1\",\",\",\" \",\"2\",\"]\",\"]\"}]]",
                   "HoldComplete[Part[a, 1, 2]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[[\",GridBox[{{\"1\"}}],\"]]\"}]]",
                   "HoldComplete[Part[a, List[List[1]]]]",1);
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"[\"," GRID_ONE ",\"]\"}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"f\",\"[\"," GRID_ONE "}]]");
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\" \"," GRID_ONE "}]]",
                   "HoldComplete[beside[2, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"2\"," GRID_ONE "}]]",
                   "HoldComplete[beside[2, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\" \"," GRID_ONE "}]]",
                   "HoldComplete[beside[u, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\"," GRID_ONE "}]]",
                   "HoldComplete[u[List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"(\",\"a\",\"+\",\"b\",\")\",\" \"," GRID_ONE "}]]",
                   "HoldComplete[beside[Plus[a, b], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"(\",\"a\",\"+\",\"b\",\")\"," GRID_ONE "}]]",
                   "HoldComplete[beside[Plus[a, b], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"(\",\"u\",\")\"," GRID_ONE "}]]",
                   "HoldComplete[beside[u, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{RowBox[{\"(\",\"u\",\")\"}]," GRID_ONE "}]]",
                   "HoldComplete[beside[u, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{RowBox[{\"2\"," GRID_ONE "}]," GRID_ONE "}]]",
                   "HoldComplete[beside[beside[2, List[List[1]]], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{RowBox[{\"f\"," GRID_ONE "}]," GRID_ONE "}]]",
                   "HoldComplete[f[List[List[1]]][List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{RowBox[{\"f\",\"[\",\"x\",\"]\",\"+\",\"g\",\"[\",\"y\",\"]\"}],"
                   GRID_ONE "}]]","HoldComplete[beside[Plus[f[x], g[y]], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"sin\"," GRID_ONE "}],TraditionalForm]",
                   "HoldComplete[Sin[List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{SuperscriptBox[RowBox[{" GRID_ONE "}],\"T\"],\" \"," GRID_ONE "}]]",
                   "HoldComplete[beside[raised[List[List[1]]], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{SuperscriptBox[RowBox[{" GRID_ONE "}],\"T\"]," GRID_ONE "}]]",
                   "HoldComplete[beside[raised[List[List[1]]], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\" \"," GRID_ONE "}],TraditionalForm]",
                   "HoldComplete[beside[2, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"-\"," GRID_ONE "}]]",
                   "HoldComplete[Times[-1, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"f\"," GRID_ONE ",\" \"," GRID_ONE "}]]",
                   "HoldComplete[beside[f[List[List[1]]], List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"'\"," GRID_ONE "}]]",
                   "HoldComplete[Derivative[1][f][List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[[\",\"1\",\"]]\"," GRID_ONE "}]]",
                   "HoldComplete[Part[f, 1][List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"a\",\"[[\",\"1\",\"]]\"}]]",
                   "HoldComplete[Part[a, 1]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\" \",\"[\",\" \",GridBox[{{\"1\"}}],\" \",\"]\"}]]",
                   "HoldComplete[beside[u, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"x\",\"+\",\"2\"," GRID_ONE "}]]",
                   "HoldComplete[Plus[x, beside[2, List[List[1]]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\" \",\"[\",\"x\",\"]\"}]]",
                   "HoldComplete[f[x]]",1);
    assert_eval_leak_free("MakeExpression[RowBox[{\"u\",\" \"," GRID_ONE "}]]");
    assert_eval_leak_free("MakeExpression[RowBox[{\"-\"," GRID_ONE "}]]");
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",GridBox[{{\"1\"}}],\"]\"}]]",
                   "HoldComplete[f[List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\",GridBox[{{\"1\"}}],\"]\","
                   "\"[\",GridBox[{{\"2\"}}],\"]\"}]]",
                   "HoldComplete[f[List[List[1]]][List[List[2]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"[\",GridBox[{{\"1\"}}],\"]\",\" \","
                   "\"[\",GridBox[{{\"2\"}}],\"]\",\"[\",GridBox[{{\"3\"}}],\"]\"}]]",
                   "HoldComplete[beside[beside[List[List[1]], List[List[2]]], List[List[3]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"[\",GridBox[{{\"1\"},{\"2\"}}],\"]\","
                   "\"[\",GridBox[{{\"3\",\"4\"}}],\"]\"}]]",
                   "HoldComplete[beside[List[List[1], List[2]], List[List[3, 4]]]]",1);
    assert_eval_eq("Head[MakeExpression[RowBox[{\"[\",GridBox[{{\"1\"},{\"2\",\"3\"}}],\"]\"}]]]",
                   "ErrorBox",1);
    assert_eval_eq("MakeExpression[ToBoxes[{{11}}]]","HoldComplete[List[List[11]]]",1);
    assert_eval_eq("ToBoxes[{{1,2}}]===RowBox[{\"[\",GridBox[{{\"1\",\"2\"}}],\"]\"}]","True",0);
    assert_eval_eq("MakeExpression[ToBoxes[{{1,2},{3,4}}]]",
                   "HoldComplete[List[List[1, 2], List[3, 4]]]",1);
    assert_eval_eq("RemoveNotation[SuperscriptBox[a_,\"T\"] ⟹ raised[a_]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{a_,\".\",b_}] ⟹ contract[a_,b_]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{a_,\" \",b_}] ⟹ beside[a_,b_]]","Null",0);
    assert_eval_eq("Notation[SuperscriptBox[a_,\"T\"] ⟺ raised[a_]]","Null",0);
    assert_eval_eq("Notation[RowBox[{a_,\" \",b_}] ⟺ beside[a_,b_]]","Null",0);
    assert_eval_eq("Notation[RowBox[{a_,\".\",b_}] ⟺ contract[a_,b_]]","Null",0);
    assert_eval_eq("ToString[p^T q]===\"p^T q\"","True",0);
    assert_eval_eq("ToExpression[ToString[p^T q],InputForm,HoldComplete]",
                   "HoldComplete[beside[raised[p], q]]",1);
    assert_eval_eq("MakeExpression[ToBoxes[p^T q]]","HoldComplete[beside[raised[p], q]]",1);
    assert_eval_eq("MakeExpression[ToBoxes[(p q)^T (r s)]]",
                   "HoldComplete[beside[raised[beside[p, q]], beside[r, s]]]",1);
    assert_eval_eq("ToString[(p q) . r]===\"(p q) . r\"","True",0);
    assert_eval_eq("RemoveNotation[SuperscriptBox[a_,\"T\"] ⟺ raised[a_]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{a_,\" \",b_}] ⟺ beside[a_,b_]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{a_,\".\",b_}] ⟺ contract[a_,b_]]","Null",0);
    assert_eval_eq("MakeExpression[RowBox[{\"2\",\" \"," GRID_ONE "}]]",
                   "HoldComplete[Times[2, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\" \"," GRID_ONE "}]]",
                   "HoldComplete[Times[u, List[List[1]]]]",1);
    assert_eval_eq("RemoveNotation[RowBox[{\"[\",GridBox[g_],\"]\"}] ⟺ g_]","Null",0);
    assert_eval_eq("MakeExpression[RowBox[{\"f\",\"[\"," GRID_ONE ",\"]\"}]]",
                   "HoldComplete[Part[f, List[List[1]]]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"f\"," GRID_ONE ",\" \"," GRID_ONE "}]]",
                   "HoldComplete[f[List[List[1]]][List[List[1]]]]",1);
    #undef GRID_ONE
    assert_eval_eq(read,plain,1);
    assert_eval_eq("HoldComplete[u^T v]",plain,1);
    assert_eval_eq("FreeQ[ToBoxes[{{1,2}}],_GridBox]","True",0);
}

static void declared_notation(void) {
    const char* install = "Notation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]]";
    const char* remove = "RemoveNotation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]]";
    assert_eval_eq("Quiet[ToExpression[\"<1,2>\"]]", "$Failed", 0);
    assert_eval_eq("HoldComplete[Notation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]]];"
                   "Quiet[ToExpression[\"<1,2>\"]]", "$Failed", 0);
    assert_eval_eq("Block[{},Notation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]];"
                   "ToExpression[\"<1,2>\"]]", "nv[1, 2]", 1);
    assert_eval_eq("Quiet[ToExpression[\"<1,2>\"]]", "$Failed", 0);
    assert_eval_eq(install,"Null",0);
    assert_eval_eq("Quiet[Notation[RowBox[{\"<\",b__,\">\"}] ⟺ other[b__]]]", "$Failed", 0);
    assert_eval_eq("Quiet[Notation[RowBox[{\"(\",b__,\")\"}] ⟺ nv[b__]]]", "$Failed", 0);
    assert_eval_eq("Quiet[Notation[RowBox[{\"(\",b__,\")\"}] ⟺ np[a__]]]", "$Failed", 0);
    assert_eval_eq("HoldComplete[a=1; <x,y>] === HoldComplete[a=1; nv[x,y]]","True",0);
    assert_eval_eq("HoldComplete[a;(* gap *)<x,y>+b] === HoldComplete[a;nv[x,y]+b]","True",0);
    assert_eval_eq("HoldComplete[a;\n<x,y>] === HoldComplete[a;nv[x,y]]","True",0);
    assert_eval_eq("HoldComplete[a; <x,\ny>] === HoldComplete[a;nv[x,y]]","True",0);
    assert_eval_eq("HoldComplete[a;;<x,y>] === HoldComplete[Span[a,nv[x,y]]]","True",0);
    assert_eval_eq("HoldComplete[a; < b] === HoldComplete[Less[CompoundExpression[a,Null],b]]","True",0);
    assert_eval_eq("ToExpression[\"a=1; <x,y>\",InputForm] === nv[x,y]","True",0);
    assert_eval_eq("Clear[a]","Null",0);
    const char* stream = "a=1; <x,y>";
    Expr* first = typed_next(&stream);
    Expr* second = typed_next(&stream);
    Expr* expected = typed_parse("nv[x,y]");
    ASSERT(first && second && expected && expr_eq(second,expected));
    expr_free(first); expr_free(second); expr_free(expected);
    assert_eval_eq("3<a,b>+c === 3*nv[a,b]+c", "True", 0);
    assert_eval_eq("ToExpression[\"3<a,b>+c\",InputForm,HoldComplete] === HoldComplete[3*nv[a,b]+c]", "True", 0);
    assert_eval_eq("HoldComplete[{3<a,b>c,3<a,b>+c,<1,2>,3<a,b>,x<a,y>=2}] === "
                   "HoldComplete[{3<a,b>c,3<a,b>+c,nv[1,2],3*nv[a,b],x<a,y>=2}]", "True", 0);
    assert_eval_eq("HoldComplete[f[3<a,b>-c]]","HoldComplete[f[Less[3, a], Greater[b, Times[-1, c]]]]",1);
    assert_eval_eq("HoldComplete[f[3<a,b>],{3<a,b>.<c,d>}] === "
                   "HoldComplete[f[3*nv[a,b]],{3*nv[a,b].nv[c,d]}]", "True", 0);
    assert_eval_eq("HoldComplete[<<1,2>,<3,4>>]","HoldComplete[nv[nv[1, 2], nv[3, 4]]]",1);
    assert_eval_eq("HoldComplete[<<file]","HoldComplete[Get[\"file\"]]",1);
    assert_eval_eq("HoldComplete[f[<<file,a>b,c>d]] === HoldComplete[f[Get[\"file\"],a>b,c>d]]","True",0);
    assert_eval_eq("HoldComplete[\"a\"<>\"b\",<|a->1|>,a>>file] === "
                   "HoldComplete[StringJoin[\"a\",\"b\"],Association[a->1],Put[a,\"file\"]]","True",0);
    assert_eval_eq("Quiet[ToExpression[\"3<a,b>>file\",InputForm,HoldComplete]]","$Failed",0);
    assert_eval_eq("Quiet[ToExpression[\"<a,,b>\"]]","$Failed",0);
    assert_eval_eq("Quiet[ToExpression[\"x<a\\n,b>\"]]","$Failed",0);
    const char* bad = "f[<1,2>,<3,,4>]";
    const char* error = NULL;
    ASSERT(typed_sequence(bad,1,&error) == NULL);
    ASSERT(error == strstr(bad,",,") + 1);
    assert_eval_eq("nv[x>y,z]","<(x > y), z>",0);
    assert_eval_eq("nv[1,2]","<1, 2>",0);
    assert_eval_eq("ToString[nv[1,2],InputForm]","\"nv[1, 2]\"",0);
    assert_screen("nv[1,2]","\\left\\langle 1,2\\right\\rangle");
    assert_eval_eq("Notation[RowBox[{\"(\",a__,\")\"}] ⟺ np[a__]]","Null",0);
    assert_eval_eq("HoldComplete[(a),2(1,3),f[(1,2)],(f[x],y),(3<a,b>),(3<a,b>c,d)] === "
                   "HoldComplete[a,2*np[1,3],f[np[1,2]],np[f[x],y],3*nv[a,b],np[3<a,b>c,d]]","True",0);
    assert_eval_eq("Notation[RowBox[{\"∇\",u_}] ⟺ Grad[u_,{x,y}]]","Null",0);
    assert_eval_eq("Notation[RowBox[{\"∇·\",u_}] ⟺ Div[u_,{x,y}]]","Null",0);
    assert_eval_eq("Notation[RowBox[{\"∇×\",u_}] ⟺ Curl[u_,{x,y}]]","Null",0);
    assert_eval_eq("Notation[RowBox[{\"∇²\",u_}] ⟺ Laplacian[u_,{x,y}]]","Null",0);
    assert_eval_eq("HoldComplete[∇f[x,y]+g,∇(f g),f ∇g,∇·(f F),∇·∇f,∇×∇f,∇·F G,-∇f,∇f.<1,0>,∇²f] === "
                   "HoldComplete[Grad[f[x,y],{x,y}]+g,Grad[f*g,{x,y}],f*Grad[g,{x,y}],Div[f*F,{x,y}],"
                   "Div[Grad[f,{x,y}],{x,y}],Curl[Grad[f,{x,y}],{x,y}],Div[F,{x,y}]*G,"
                   "-Grad[f,{x,y}],Grad[f,{x,y}].nv[1,0],Laplacian[f,{x,y}]]","True",0);
    assert_eval_eq("ToCharacterCode[\"\\[Nabla]\\[Del]\\[CapitalDelta]\"]", "{8711, 8711, 916}", 0);
    assert_eval_eq("HoldComplete[\\[Nabla]f,\\[Nabla]\\[Cross]v,\\[Nabla]^2 f] === "
                   "HoldComplete[Grad[f,{x,y}],Curl[v,{x,y}],Laplacian[f,{x,y}]]","True",0);
    assert_eval_eq("MakeExpression[RowBox[{\"\\[Nabla]\",\"f\"}]] === "
                   "HoldComplete[Grad[f,{x,y}]]","True",0);
    assert_eval_eq("HoldComplete[\\[Del]f^2,\\[Del]\\[Times]v] === "
                   "HoldComplete[Grad[f^2,{x,y}],Curl[v,{x,y}]]","True",0);
    assert_eval_eq("HoldComplete[∇\\[Cross]v,∇\uF4A0v,∇^2 f,\\[Del]^2 f] === "
                   "HoldComplete[Curl[v,{x,y}],Curl[v,{x,y}],Laplacian[f,{x,y}],Laplacian[f,{x,y}]]","True",0);
    assert_eval_eq("Quiet[ToExpression[\"∇^20 f\",InputForm,HoldComplete]]","$Failed",0);
    assert_eval_eq("ToString[TeXForm[nv[a,b]]] === \"\\\\langle a, b\\\\rangle\"","True",0);
    assert_eval_eq("ToString[TeXForm[np[a,b]]] === \"\\\\left(a, b\\\\right)\"","True",0);
    assert_eval_eq("∇×{-y,x}","2",0);
    assert_eval_eq("∇·∇(x^2+y^2)","4",0);
    assert_eval_eq("MakeBoxes[Grad[f,{x,y}]] === RowBox[{\"∇\",\"f\"}]","True",0);
    assert_eval_eq("Head[MakeBoxes[Grad[f,{x,y,z}]]]","TemplateBox",0);
    assert_screen("Grad[f,{x,y}]","\\nabla f");
    assert_eval_eq("Quiet[InfixNotation[\"×\",pair]]","$Failed",0);
    assert_eval_eq("InfixNotation[\"⊙\",pair]","Null",0);
    assert_eval_eq("HoldComplete[x⊙y]","HoldComplete[pair[x, y]]",1);
    assert_eval_eq("MakeExpression[MakeBoxes[nv[np[f[x],y],nv[a,b]]]] === "
                   "HoldComplete[nv[np[f[x],y],nv[a,b]]]","True",0);
    assert_eval_eq("MakeExpression[MakeBoxes[nv[np[f[x],y],nv[a,b]],TraditionalForm],TraditionalForm] === "
                   "HoldComplete[nv[np[f[x],y],nv[a,b]]]","True",0);
    assert_eval_eq("MakeExpression[MakeBoxes[Div[Grad[f,{x,y}],{x,y}]]] === "
                   "HoldComplete[Div[Grad[f,{x,y}],{x,y}]]","True",0);
    assert_eval_eq("MakeExpression[MakeBoxes[pair[x,pair[y,z]]]] === HoldComplete[pair[x,pair[y,z]]]","True",0);
    /* With several declarations in scope, an ordinary Block must keep
     * cached values valid. Restoring either direction is a real change. */
    uint64_t before = eval_clock_get();
    void* frame = mth_block_enter(NULL, 0);
    mth_block_leave(frame);
    ASSERT(eval_clock_get() == before);
    frame = mth_block_enter(NULL, 0);
    assert_eval_eq("RemoveNotation[RowBox[{\"<\",a__,\">\"}] ⟹ nv[a__]]","Null",0);
    before = eval_clock_get();
    mth_block_leave(frame);
    ASSERT(eval_clock_get() != before);
    frame = mth_block_enter(NULL, 0);
    assert_eval_eq("RemoveNotation[RowBox[{\"<\",a__,\">\"}] ⟸ nv[a__]]","Null",0);
    before = eval_clock_get();
    mth_block_leave(frame);
    ASSERT(eval_clock_get() != before);
    assert_eval_eq("<1,2>","<1, 2>",0);
    assert_eval_leak_free("Block[{},RemoveNotation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]]]");
    assert_eval_eq("Catch[Block[{},RemoveNotation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]];Throw[42]]]","42",0);
    assert_eval_eq("<1,2>","<1, 2>",0);
    assert_eval_eq(remove,"Null",0);
    assert_eval_eq("Notation[RowBox[{\"<\",a__,\">\"}] ⟹ nv[a__]]","Null",0);
    assert_eval_eq("<1,2>","nv[1, 2]",0);
    assert_eval_eq("Notation[RowBox[{\"<\",a__,\">\"}] ⟸ nv[a__]]","Null",0);
    assert_eval_eq("<1,2>","<1, 2>",0);
    assert_eval_eq(remove,"Null",0);
    assert_eval_eq("Quiet[ToExpression[\"<1,2>\"]]","$Failed",0);
    assert_eval_eq("RemoveInfixNotation[\"⊙\",pair]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{\"(\",a__,\")\"}] ⟺ np[a__]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{\"∇\",u_}] ⟺ Grad[u_,{x,y}]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{\"∇·\",u_}] ⟺ Div[u_,{x,y}]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{\"∇×\",u_}] ⟺ Curl[u_,{x,y}]]","Null",0);
    assert_eval_eq("RemoveNotation[RowBox[{\"∇²\",u_}] ⟺ Laplacian[u_,{x,y}]]","Null",0);
    assert_eval_eq("nv[1,2]","nv[1, 2]",0);
}

/* Declarations are honoured only by user-facing readers. A library file loaded
 * lazily while evaluating (RSolve's, FourierTransform's), a C-side
 * parse_expression building internal rules, and a user's own Get all read plain
 * syntax; a lazy load under a declaration once stored its definitions garbled,
 * and they stayed broken after RemoveNotation. Runs FIRST, so those packages
 * load here, under every kind of declaration. */
static const char* const k_every_kind[] = {
    "Notation[RowBox[{\"<\",a__,\">\"}] ⟺ nv[a__]]",
    "Notation[RowBox[{\"(\",a__,\")\"}] ⟺ np[a__]]",
    "Notation[RowBox[{\"∇\",u_}] ⟺ Grad[u_,{x,y}]]",
    "InfixNotation[\"⊙\",pair]",
    "Notation[RowBox[{\"[\",GridBox[g_],\"]\"}] ⟺ g_]",
    "Notation[RowBox[{a_,\" \",b_}] ⟺ beside[a_,b_]]",
    "Notation[SuperscriptBox[a_,\"T\"] ⟺ raised[a_]]",
    "Notation[RowBox[{\"k\",\"z\"}] ⟺ co[z],\"kz\"]",
};

static void notation_scope(void) {
    size_t kinds = sizeof k_every_kind / sizeof *k_every_kind;
    for (size_t i = 0; i < kinds; i++) assert_eval_eq(k_every_kind[i],"Null",0);
    /* The suite's own inputs are typed: the declarations are in force. */
    assert_eval_eq("HoldComplete[<1,2>, u v]","HoldComplete[nv[1, 2], beside[u, v]]",1);
    ASSERT(!notation_is_reading());
    /* Lazy library loads during evaluation read plain syntax. (The inputs
     * themselves are typed, so they write products with *: a space is
     * beside[...] here.) */
    assert_eval_eq("RSolve[{a[n+1]==2*a[n],a[0]==1},a[n],n]","{{a[n] -> 2^n}}",0);
    assert_eval_eq("FourierTransform[Exp[-x^2],x,w]","1/(Sqrt[2] E^(1/4 w^2))",0);
    assert_eval_eq("LaplaceTransform[t^2*Exp[t],t,s]","2/(-1 + s)^3",0);
    /* A C-side parse is plain too: off unless a reader turns it on. */
    Expr* plain = parse_expression("HoldComplete[u v]");
    Expr* times = parse_expression("HoldComplete[Times[u, v]]");
    ASSERT(plain && times && expr_eq(plain,times));
    expr_free(plain); expr_free(times);
    /* ToExpression and MakeExpression honour notation; a Get does not, not
     * even one ToExpression evaluates, and a ToExpression inside the file
     * honours it again for its own string. */
    assert_eval_eq("ToExpression[\"HoldComplete[<1,2>]\"]","HoldComplete[nv[1, 2]]",1);
    assert_eval_eq("MakeExpression[RowBox[{\"u\",\" \",\"v\"}]]","HoldComplete[beside[u, v]]",1);
    assert_eval_eq("ntf = FileNameJoin[{$TemporaryDirectory,\"mathilda_notation_get.m\"}];"
                   "WriteString[ntf,\"ntPlain = HoldComplete[u v];\\n\"];"
                   "WriteString[ntf,\"ntTyped = ToExpression[\\\"HoldComplete[u v]\\\"];\\n\"];"
                   "Close[ntf]; Get[ntf]; {ntPlain, ntTyped}",
                   "List[HoldComplete[Times[u, v]], HoldComplete[beside[u, v]]]",1);
    assert_eval_eq("ntPlain =.; ToExpression[\"Get[ntf]\"]; ntPlain",
                   "HoldComplete[Times[u, v]]",1);
    assert_eval_eq("ToExpression[ReadString[ntf]]; ntPlain","HoldComplete[beside[u, v]]",1);
    assert_eval_eq("DeleteFile[ntf]","Null",0);
    ASSERT(!notation_is_reading());
    /* A timeout inside a ToExpression cannot leave the reader switched on. */
    assert_eval_eq("TimeConstrained[ToExpression[\"While[True]\"],0.2,\"late\"]","\"late\"",0);
    ASSERT(!notation_is_reading());
    /* LaTeX of the one-argument kinds reads no second argument. */
    assert_screen("raised[u]","u^{T}");
    assert_screen("co[z]","kz");
    /* Removing a declaration that is not in effect says so. */
    assert_eval_eq("Quiet[Check[RemoveNotation[RowBox[{\"<\",b__,\">\"}] ⟺ other[b__]],\"msg\"]]","\"msg\"",0);
    assert_eval_eq("Quiet[RemoveNotation[RowBox[{\"<\",b__,\">\"}] ⟺ other[b__]]]","$Failed",0);
    for (size_t i = 0; i < kinds; i++) {
        const char* d = k_every_kind[i];
        char call[256];
        snprintf(call, sizeof call, "Remove%s", d);
        assert_eval_eq(call,"Null",0);
    }
    /* Definitions loaded under the declarations are intact after removal. */
    assert_eval_eq("RSolve[{a[n+1]==3*a[n],a[0]==1},a[n],n]","{{a[n] -> 3^n}}",0);
    assert_eval_eq("FourierTransform[Exp[-x^2],x,w]","1/(Sqrt[2] E^(1/4 w^2))",0);
    assert_eval_eq("Quiet[ToExpression[\"<1,2>\"]]","$Failed",0);
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();   /* the production environment: RSolve's lazy loads */
    TEST(notation_scope);
    TEST(layout);
    TEST(read_back);
    TEST(held_products);
    TEST(operators);
    TEST(order_and_precision);
    TEST(grouping_and_calls);
    TEST(structured_layout);
    TEST(styled_input);
    TEST(layout_options);
    TEST(table_options);
    TEST(separators_and_styles);
    TEST(display_grouping);
    TEST(calculus_layout);
    TEST(differential_layout);
    TEST(notation_templates);
    TEST(traditional_notation);
    TEST(interpretation_reading);
    TEST(template_reading);
    TEST(numeric_display);
    TEST(box_display);
    TEST(script_display);
    TEST(user_rule_display);
    TEST(preserved_input);
    TEST(invalid_input);
    TEST(editor_boxes);
    TEST(editor_spacing);
    TEST(editor_postfix);
    TEST(editor_slots);
    TEST(nested_rules);
    TEST(review_fixes);
    TEST(rule_priority);
    TEST(ordered_input);
    TEST(coordinate_notation);
    TEST(declared_notation);
    return 0;
}
