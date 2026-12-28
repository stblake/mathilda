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

--nested: replace each operand of each case by every other case (about 385,000
held expressions) and read the layout back with MakeExpression. The check is
that the run completes, every label is printed, nothing is written to stderr,
and no read-back is an ErrorBox. This is the exhaustive sweep; it takes a few
seconds and is not part of the quick C test suite.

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
        bad = [label for label, value in got.items() if "ErrorBox" in value]
        if bad:
            failures.append(f"{len(bad)} read-backs are ErrorBox, first {bad[0]}: {got[bad[0]]}")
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
