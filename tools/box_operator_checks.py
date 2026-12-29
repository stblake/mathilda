# pyright: strict
"""Box layout regression check over every operator the parser knows.

The cases come from the parser's own operator table (src/parse.c) and the
named-character classes (src/strings/named_char_class.inc), so a new operator
is covered without being listed here.

Default mode: lay out each case with MakeBoxes in StandardForm and
TraditionalForm, run the generated script with ./Mathilda -file, and compare
the one-line results with the checked-in snapshot
tests/data/box_operator_layouts.txt. A difference is either a regression or an
intended layout change; after checking the new layouts, accept them with
--update. A missing label means the run stopped early (a crash).

--nested: replace each operand of each case by every other case and read the
layout back with MakeExpression. The check is
that the run completes, every label is printed, nothing is written to stderr,
and only the known ill-formed layouts return ErrorBox. This exhaustive
sweep runs separately from the quick C test suite.

Exit status 0 when the check passes, 1 otherwise.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "tests" / "data" / "box_operator_layouts.txt"


def operators(src: Path) -> dict[str, str]:
    parser = (src / "parse.c").read_text(encoding="utf-8")
    start = parser.index("static OperatorDef get_operator(")
    body = parser[start:parser.index("\n}", start)]
    heads = re.findall(r'def\.head_name\s*=\s*"(\w+)"', body)
    if not heads:
        raise ValueError("No operators found in get_operator")
    cases = {head: f"{head}[a,b]" for head in heads}

    # Prefixes are parsed separately. Postfix operators take one argument.
    unary = ("Factorial Factorial2 Increment Decrement PreIncrement PreDecrement "
             "Not Unset Repeated RepeatedNull Derivative Get Information")
    for head in unary.split():
        cases[head] = f"{head}[a]"

    classes = (src / "strings/named_char_class.inc").read_text(encoding="utf-8")
    named = re.findall(r'U8C_(INFIX|PREFIX|POSTFIX),[^"\n]+?"(\w+)"', classes)
    if not named:
        raise ValueError("No named operators found")
    for kind, head in named:
        args = "a,b" if kind == "INFIX" else "a"
        cases.setdefault(head, f"{head}[{args}]")

    # Some parser tokens desugar into calls or have constrained arguments.
    cases.update(
        Apply1="Apply[a,b,{1}]", Prefix="a@b", Postfix="a//b",
        Pattern="Pattern[a,b]", TagSet="TagSet[a,b,c]",
        MessageName='MessageName[a,"b"]', Part="Part[a,b]",
        Function="Function[a,b]", Slot="Slot[1]", SlotSequence="SlotSequence[1]",
        Optional="Optional[Pattern[a,Blank[]],0]", UnaryMinus="-a", UnaryPlus="+a",
        Pure="a&", Blank="Blank[]", BlankSequence="BlankSequence[]",
        BlankNullSequence="BlankNullSequence[]", TagSetDelayed="TagSetDelayed[a,b,c]",
        TagUnset="TagUnset[a,b]", Inequality="a<b<=c",
    )
    cases.update(
        MatrixForm="MatrixForm[{{a,b}}]", TableForm="TableForm[{{a,b}}]",
        Grid="Grid[{{a,b}}]", Column="Column[{a,b}]", Row="Row[{a,b}]",
        PiecewiseCases="Piecewise[{{a,b>0}},c]", Style="Style[a+b,Bold]",
        Superscript="Superscript[a,b]", Invisible="Invisible[a+b]",
    )
    cases.update(
        Integrate="Integrate[a,x]", BoundedIntegral="Integrate[a,{x,b,c}]",
        MultiIntegral="Integrate[a,{x,0,1},{y,0,1}]", FiniteSum="Sum[a,{i,1,b}]",
        FiniteProduct="Product[a,{i,1,b}]", Limit="Limit[a,x->b]",
        DirectedLimit='Limit[a,x->b,Direction->"FromAbove"]',
        D="D[a,x]", MixedD="D[a,x,y]", HigherD="D[a,{x,2}]",
        Dt="Dt[a]", TotalDerivative="Dt[a,x]", Grad="Grad[a,{x,y}]",
        Div="Div[a,{x,y}]", Curl="Curl[a,{x,y,z}]", Laplacian="Laplacian[a,{x,y}]",
        InactiveIntegral="Inactive[Integrate][a,{x,0,1}]",
        InactiveSum="Inactive[Sum][a,{i,1,n}]", Quantity='Quantity[a,"Meters"]',
        Binomial="Binomial[a,b]", NormOrder="Norm[a,b]", AngleBracket="AngleBracket[a,b]",
        Overscript="Overscript[a,b]", Underscript="Underscript[a,b]", Gamma2="Gamma[a,b]",
    )
    for head in ("Abs Floor Ceiling Norm Inverse Det Transpose Conjugate ConjugateTranspose "
                 "OverBar UnderBar OverVector OverHat OverDot OverTilde SuperStar "
                 "Gamma Erf Erfc DiracDelta UnitStep EllipticE FresnelS SinIntegral "
                 "ArcSin ArcTan ArcSinh").split():
        cases[head] = f"{head}[a]"
    for head in ("Beta BesselJ ChebyshevT KroneckerDelta LegendreP PolyLog").split():
        cases[head] = f"{head}[a,b]"
    cases.update(
        IndefiniteSum="Sum[a,k]", IndefiniteProduct="Product[a,k]",
        Underoverscript="Underoverscript[a,b,c]", BoundForAll="ForAll[x,a]", BoundExists="Exists[x,a]",
        Max="Max[a,b]", Min="Min[a,b]", C="C[a]", Zeta="Zeta[a]",
        FourierTransform="FourierTransform[a,t,w]", LaplaceTransform="LaplaceTransform[a,t,w]",
        VectorD="D[a,{{x,y}}]",
        ConditionalForAll="ForAll[x,a,b]", ConditionalExists="Exists[x,a,b]",
        HeavisideTheta="HeavisideTheta[a]", ArcTan2="ArcTan[a,b]",
        LogPower="Log[a,b]^c",
    )
    cases.update(
        Interpretation="Interpretation[a,b]", Tooltip="Tooltip[a,b]",
        NumberForm="NumberForm[a,3]", PaddedForm="PaddedForm[a,{5,2}]",
        RawBoxes='RawBoxes[FractionBox["x","y"]]',
        DisplayForm='DisplayForm[SuperscriptBox["x","2"]]',
        UserTemplate='RawBoxes[TemplateBox[{"x","y"},"trialPair"]]',
    )
    return cases


def expressions(cases: dict[str, str], nested: bool) -> Iterator[tuple[str, str]]:
    substitutions = {"a": "u", "b": "v", "c": "w"}
    inner = {name: re.sub(r"\b[abc]\b", lambda m: substitutions[m[0]], expr)
             for name, expr in cases.items()}
    for name, expr in cases.items():
        yield name, expr
        if not nested:
            continue
        for var in substitutions:
            # A message tag is a string literal, not a second argument slot.
            operand = re.compile(r'(?<!")\b' + var + r'\b')
            if not operand.search(expr):
                continue
            for child, value in inner.items():
                yield f"{name}-{var}-{child}", operand.sub(f"({value})", expr)


def generate(out: TextIO, nested: bool) -> list[str]:
    """Write the script; return its labels in order."""
    labels: list[str] = []
    cases = operators(ROOT / "src")
    for name, expr in expressions(cases, nested):
        for form in ("StandardForm", "TraditionalForm"):
            label = f"{name}|{form}"
            labels.append(label)
            tree = f"MakeBoxes[{expr},{form}]"
            if nested:
                tree = f"MakeExpression[{tree},{form}]"
            line = f'Print["{label}|",ToString[FullForm[{tree}]]]'
            # The parser rewrites a literal Sqrt even under a hold.
            # Substitute the head after parsing so the walker sees Sqrt.
            if "Sqrt[" in expr:
                line = line.replace("Sqrt[", "squareRootHead[")
                line = f"ReleaseHold[HoldComplete[{line}] /. squareRootHead -> Sqrt]"
            print(line + ";", file=out)
    return labels


def run(binary: Path, nested: bool) -> tuple[list[str], list[str], str]:
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / "box_operator_checks.m"
        with script.open("w", encoding="utf-8") as out:
            labels = generate(out, nested)
        proc = subprocess.run([str(binary), "-file", str(script)], capture_output=True,
                              text=True, encoding="utf-8", errors="replace", check=False)
    return labels, proc.stdout.splitlines(), proc.stderr


def by_label(lines: list[str]) -> dict[str, str]:
    results: dict[str, str] = {}
    for line in lines:
        name, sep, rest = line.partition("|")
        form, sep2, value = rest.partition("|")
        if sep and sep2:
            results[f"{name}|{form}"] = value
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", type=Path, default=ROOT / "Mathilda",
                        help="Mathilda executable (default: ./Mathilda)")
    parser.add_argument("--nested", action="store_true",
                        help="Read back every ordered pair of operators.")
    parser.add_argument("--update", action="store_true",
                        help="Rewrite the snapshot from this run.")
    parser.add_argument("--emit", type=Path,
                        help="Only write the generated .m script to this path.")
    args = parser.parse_args()

    if args.emit:
        with args.emit.open("x", encoding="utf-8") as out:
            generate(out, args.nested)
        return 0

    labels, lines, stderr = run(args.binary, args.nested)
    got = by_label(lines)
    missing = [label for label in labels if label not in got]
    failures: list[str] = []
    if missing:
        failures.append(f"{len(missing)} of {len(labels)} results missing, first {missing[0]}")
    if stderr.strip():
        failures.append("stderr: " + stderr.strip().splitlines()[0])

    if args.nested:
        # A second differential in the integrand slot is ill-formed,
        # as are these tagged boxes in the script slot. Check both directions.
        errors = {f"{op}-a-{dx}" for op in ("Integrate", "BoundedIntegral", "MultiIntegral")
                  for dx in ("DifferentialD", "CapitalDifferentialD")}
        errors.update(f"Overscript-b-{head}" for head in
                      ("MatrixForm", "TableForm", "Grid", "Column", "PiecewiseCases",
                       "Tooltip", "NumberForm", "PaddedForm", "DisplayForm"))
        expected = {f"{name}|{form}" for name in errors
                    for form in ("StandardForm", "TraditionalForm")}
        actual = {label for label, value in got.items() if "ErrorBox" in value}
        if actual - expected:
            first = min(actual - expected)
            failures.append(f"{len(actual - expected)} unexpected ErrorBox results, first {first}: {got[first]}")
        if expected - actual:
            failures.append(f"{len(expected - actual)} expected ErrorBox results missing, first {min(expected - actual)}")
    elif args.update:
        if failures:
            print("not updating:", *failures, sep="\n  ")
            return 1
        SNAPSHOT.parent.mkdir(parents=True, exist_ok=True)
        SNAPSHOT.write_text("".join(f"{label}|{got[label]}\n" for label in labels),
                            encoding="utf-8")
        print(f"wrote {len(labels)} layouts to {SNAPSHOT.relative_to(ROOT)}")
        return 0
    else:
        want = by_label(SNAPSHOT.read_text(encoding="utf-8").splitlines())
        changed = [label for label in labels if label in want and label in got
                   and want[label] != got[label]]
        new = [label for label in labels if label not in want]
        for label in changed[:20]:
            print(f"{label}\n  snapshot: {want[label]}\n  now:      {got[label]}")
        if changed:
            failures.append(f"{len(changed)} layouts differ from the snapshot")
        if new:
            failures.append(f"{len(new)} cases have no snapshot entry (first {new[0]}); "
                            "rerun with --update")

    if failures:
        print("FAIL:", *failures, sep="\n  ")
        return 1
    print(f"OK: {len(labels)} box layouts"
          + (" read back" if args.nested else " match the snapshot"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
