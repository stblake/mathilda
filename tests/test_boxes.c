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
    TEST(invalid_input);
    TEST(nested_rules);
    TEST(review_fixes);
    TEST(rule_priority);
    return 0;
}
