/* info_symbols.c -- help text for the System symbols that are not functions:
 * truth values, domains, option names and settings, attributes, and the heads
 * of patterns and displayed objects. They are registered through the attribute
 * table or used as bare symbols, so no module of their own documents them.
 */
#include "info.h"
#include "symtab.h"

static const struct { const char* name; const char* doc; } SYMBOL_DOCS[] = {
    { "True", "True\n\tis the truth value true. Tests such as 1 < 2 and EvenQ[2] give it, and And, Or, Not and If act on it." },
    { "False", "False\n\tis the truth value false. Tests that fail, such as 2 < 1, give it. A test that cannot be decided stays unevaluated instead." },
    { "Null", "Null\n\tis the value of an expression that has no result to show, such as a; or Do[...]. It is not displayed when it is the whole result." },
    { "None", "None\n\tis a setting that turns an option off or says that there is nothing of the kind, as in PlotLegends -> None." },
    { "All", "All\n\tselects everything: all elements in Part (m[[All, 1]]), all levels or the whole range in an option such as PlotRange -> All." },
    { "Automatic", "Automatic\n\tis the setting of an option that is to be chosen by the function itself." },
    { "Infinity", "Infinity\n\tis a positive infinite quantity, represented as DirectedInfinity[1]. It can be a limit of integration, summation or iteration, a level specification, or a value of arithmetic such as 1/Infinity." },
    { "MachinePrecision", "MachinePrecision\n\tis the precision of machine numbers, about 15.95 decimal digits. Precision gives it for a machine number; WorkingPrecision -> MachinePrecision and N[expr, MachinePrecision] ask for machine arithmetic." },
    { "$Aborted", "$Aborted\n\tis the result of a computation that was stopped, by Abort[], by an interrupt, or by TimeConstrained and MemoryConstrained when their limit is reached." },
    { "$Failed", "$Failed\n\tis the result of an operation that could not be carried out, such as reading a file that does not exist. A message usually says why." },

    { "Integers", "Integers\n\tis the domain of integers, as in Element[n, Integers] or Solve[eqn, vars, Integers]." },
    { "Rationals", "Rationals\n\tis the domain of rational numbers, as in Element[x, Rationals]." },
    { "Reals", "Reals\n\tis the domain of real numbers, as in Element[x, Reals] or Solve[eqn, vars, Reals]." },
    { "Complexes", "Complexes\n\tis the domain of complex numbers, as in Element[z, Complexes] or Solve[eqn, vars, Complexes]." },
    { "Integer", "Integer\n\tis the head of integers of any size. _Integer is a pattern for an integer." },

    { "Pattern", "Pattern[x, patt], written x:patt\n\tis a pattern that matches what patt matches and gives the match the name x. x_ stands for Pattern[x, Blank[]]." },
    { "PatternTest", "PatternTest[patt, test], written patt?test\n\tis a pattern that matches patt when test applied to each matched expression gives True." },
    { "Condition", "Condition[patt, test], written patt /; test\n\tis a pattern that matches only if test gives True. lhs := rhs /; test is a definition that applies only if test gives True." },
    { "Alternatives", "Alternatives[p1, p2, ...], written p1 | p2 | ...\n\tis a pattern that matches any of the pi." },
    { "OptionsPattern", "OptionsPattern[]\n\tis a pattern for a sequence of options (zero or more rules), whose values OptionValue gives in the right-hand side.\nOptionsPattern[f] takes the defaults from Options[f].\nOptionsPattern[{opt1 -> val1, ...}] takes them from an explicit list." },

    { "Protected", "Protected\n\tis an attribute that prevents a symbol's values from being changed. Protect and Unprotect set and clear it. Built-in functions have it." },
    { "Listable", "Listable\n\tis an attribute that makes a function apply to each element of a list: f[{a, b}] becomes {f[a], f[b]}." },
    { "NumericFunction", "NumericFunction\n\tis an attribute that says the value of f[x1, x2, ...] is a numeric quantity whenever every xi is one. NumericQ uses it." },
    { "Temporary", "Temporary\n\tis an attribute of the local symbols that Module creates. Such a symbol is removed when nothing refers to it any more." },

    { "Method", "Method\n\tis an option that names the algorithm a function is to use, as in Integrate[f, x, Method -> \"RischNorman\"] or NIntegrate[..., Method -> \"MonteCarlo\"]. The usual default is Automatic. The page of each function lists its methods." },
    { "Assumptions", "Assumptions\n\tis an option of functions such as Integrate, Limit and Simplify that gives conditions on the symbols in an expression, as in Assumptions -> a > 0. Its default, $Assumptions, is set by Assuming." },
    { "TimeConstraint", "TimeConstraint\n\tis an option that limits the time, in seconds, a function such as Simplify or FullSimplify spends on its search for a better result. Infinity means no limit." },
    { "IgnoreCase", "IgnoreCase\n\tis an option of string functions such as StringMatchQ and StringReplace. IgnoreCase -> True treats lowercase and uppercase letters as the same." },
    { "Overlaps", "Overlaps\n\tis an option of string functions such as StringCases, StringCount and StringPosition. Overlaps -> True also finds matches that share characters with an earlier one." },

    { "ChessboardDistance", "ChessboardDistance\n\tis a setting of DistanceFunction for image functions such as DistanceTransform: the largest coordinate difference, Max[Abs[u - v]]." },

    { "DiracDelta", "DiracDelta[x]\n\tis the Dirac delta distribution: zero for real x other than 0, with integral 1 over any interval that contains 0 in its interior.\nDiracDelta[x1, x2, ...] is the product of the deltas of the xi." },

    { "PaddedForm", "PaddedForm[expr, n]\n\tin a notebook, displays the numbers in expr with room for n digits, padded with spaces on the left so that columns line up.\nPaddedForm[expr, {n, f}] displays exactly f digits after the decimal point." },
    { "DisplayForm", "DisplayForm[boxes]\n\tin a notebook, displays box expressions such as RowBox[{\"a\", \"b\"}] as what they describe instead of as code." },
    { "Interpretation", "Interpretation[e, expr]\n\tdisplays as e and stands for expr when it is used as input." },
    { "InterpretationBox", "InterpretationBox[boxes, expr]\n\tis the box form of Interpretation[e, expr]: it is displayed as boxes and read as expr." },
    { "RawBoxes", "RawBoxes[boxes]\n\tputs boxes into the displayed form of an expression as they are, without converting them." },
    { "TemplateBox", "TemplateBox[{b1, b2, ...}, \"tag\"]\n\tis a box that displays the boxes bi in the layout that tag names." },
    { "Tooltip", "Tooltip[expr, label]\n\tdisplays as expr and shows label when the pointer is over it, in an interface that supports it." },
    { "TooltipBox", "TooltipBox[boxes, label]\n\tis the box form of Tooltip[expr, label]." },

    { "ShortTimeFourierData", "ShortTimeFourierData[...]\n\tis the object that ShortTimeFourier gives. obj[\"prop\"] gives a property: \"Data\" (the transform), \"PartitionSize\", \"PartitionOffset\", \"SmoothingWindow\", \"PartitionPadding\", \"FourierParameters\", \"SampleRate\" or \"DataType\"; obj[\"Properties\"] lists them." },
};

void info_symbols_init(void) {
    for (size_t i = 0; i < sizeof(SYMBOL_DOCS) / sizeof(SYMBOL_DOCS[0]); i++)
        symtab_set_docstring(SYMBOL_DOCS[i].name, SYMBOL_DOCS[i].doc);
}
