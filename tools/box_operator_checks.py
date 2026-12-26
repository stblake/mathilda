# pyright: strict
"""Emit held box checks from the parser's operators, including named characters.

Run the emitted .m file with each kernel in a fresh session. The one-line
results have stable labels so a comparison can detect missing output.
With --nested each operand is replaced in turn. This is intentionally a
separate, exhaustive check rather than part of the quick C test suite.
"""
from __future__ import annotations

import argparse
import re
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO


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


def generate(out: TextIO, index: TextIO, nested: bool) -> None:
    cases = operators(Path(__file__).resolve().parents[1] / "src")
    for number, (name, expr) in enumerate(expressions(cases, nested)):
        print(number, name, expr, sep="\t", file=index)
        for form in ("StandardForm", "TraditionalForm"):
            tree = f"MakeBoxes[{expr},{form}]"
            if nested:
                tree = f"MakeExpression[{tree},{form}]"
            line = f'Print["n{number}{form[0]}|",ToString[FullForm[{tree}]]]'
            # Literal Sqrt is rewritten by the source parser even under a
            # hold. Substitute the head after parsing so both walkers see Sqrt.
            if "Sqrt[" in expr:
                line = line.replace("Sqrt[", "squareRootHead[")
                line = f"ReleaseHold[HoldComplete[{line}] /. squareRootHead -> Sqrt]"
            print(line + ";", file=out)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New .m file. Also creates a .tsv index.")
    parser.add_argument("--nested", action="store_true",
                        help="Check both readers on every ordered pair of operators.")
    args = parser.parse_args()
    dest: Path = args.output
    if dest.suffix != ".m":
        parser.error("output must have the .m extension")
    with (dest.open("x", encoding="utf-8") as out,
          dest.with_suffix(".tsv").open("x", encoding="utf-8") as index):
        generate(out, index, args.nested)


if __name__ == "__main__":
    main()
