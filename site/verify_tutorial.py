#!/usr/bin/env python3
"""Tutorial example verifier / transcript generator.

Drives the compiled ``./Mathilda`` exactly like ``generate.py`` does (its
``run_session``, over the NDJSON pipe protocol), so the worked transcripts in
``site/docs/tutorials/**.md`` are checked against the real binary.

Usage:
  # Run a newline-separated list of input expressions and print In/Out pairs.
  python3 site/verify_tutorial.py transcript inputs.txt

  # Check every fenced block of one or more tutorial pages: parse its
  # In[k]:= / Out[k]= pairs, re-run the inputs, and report each Out[k]= that
  # disagrees with the binary. Exit status is nonzero on any mismatch.
  python3 site/verify_tutorial.py check site/docs/tutorials/04-arithmetic.md

  # Check every tutorial page (what `make check-tutorials` runs).
  python3 site/verify_tutorial.py check-all

A page is run as ONE continuous session (state carries across blocks), and
inputs are matched to outputs by position; the displayed In[k]/Out[k] numbers
are cosmetic and ignored.

An ``In[k]:=`` may span several lines: it continues until the input is
complete by the REPL's Return rule (brackets balanced outside strings and
comments; see ``transcript.py``), and the whole input is sent as one request.
An ``Out[k]=`` continues until the next In/Out line or the end of the fence.
A multi-line Out is a wrapped display of a one-line result, so it is compared
with runs of whitespace collapsed; a single-line Out is compared exactly.
"""
import concurrent.futures
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import generate  # noqa: E402  (run_session + the $MATHILDA_BIN-aware binary path)
import transcript  # noqa: E402

ROOT = generate.ROOT
MATHILDA = generate.MATHILDA
TUTORIALS = ROOT / "site" / "docs" / "tutorials"
FENCE = "```"

# A whole tutorial session can run minutes (the integration-method pages);
# override with $MATHILDA_TUTORIAL_TIMEOUT (seconds).
TIMEOUT = float(os.environ.get("MATHILDA_TUTORIAL_TIMEOUT", "1200"))

# Outputs that no replay can reproduce. Only genuinely nondeterministic output
# (wall-clock timings, memory sizes, random draws) belongs here; a drifted
# answer is fixed on the page instead. Keyed by the page path relative to
# site/docs/tutorials, each entry maps an input (exactly as it appears after
# multi-line joining) to a one-line reason. The input is still RUN -- only its
# Out comparison is skipped -- so the session state downstream is unchanged.
EXEMPT = {
}


def extract_inputs(md_text):
    """Return ``[(input, expected_or_None), ...]`` from every fenced block.

    A fence may be indented (inside a list item or an admonition); its lines
    are dedented by the fence's own indent before they are read."""
    pairs, fence, indent = [], None, 0
    for line in md_text.splitlines():
        stripped = line.lstrip(" ")
        if stripped.startswith(FENCE):
            if fence is None:
                fence, indent = [], len(line) - len(stripped)
            else:
                pairs.extend(transcript.extract_pairs(fence))
                fence = None
        elif fence is not None:
            pad = len(line) - len(line.lstrip(" "))
            fence.append(line[min(pad, indent):])
    if fence:
        pairs.extend(transcript.extract_pairs(fence))
    return pairs


def run_inputs(inputs):
    """Run `inputs` in one session; one output string per input, in order."""
    if not inputs:
        return []
    result = generate.run_session_sandboxed(inputs, timeout=TIMEOUT,
                                            all_results=True)
    if result is None:
        return None
    return result[0]


def run_session(lines, timeout=TIMEOUT):
    """One session over `lines`; one output string per line, in order.

    The book's generators (book/tools/build_examples.py, gen_figures.py) import
    this name so their transcripts come from the same driver as the tutorial
    checker. Unlike run_inputs it runs in the caller's directory and raises on
    a timeout, since a book build must not silently drop a transcript."""
    if not lines:
        return []
    result = generate.run_session(lines, timeout=timeout, all_results=True)
    if result is None:
        raise RuntimeError(f"Mathilda session timed out after {timeout} s")
    return result[0]


def _same(expected, actual):
    if "\n" in expected:
        return " ".join(expected.split()) == " ".join(actual.split())
    return expected == actual


def cmd_transcript(path):
    lines = [ln.rstrip("\n") for ln in Path(path).read_text().splitlines()
             if ln.strip() and not ln.lstrip().startswith("#")]
    outs = run_inputs(lines)
    if outs is None:
        sys.exit(f"!! session timed out after {TIMEOUT:.0f} s")
    for i, (expr, out) in enumerate(zip(lines, outs), 1):
        print(f"In[{i}]:= {expr}")
        print(f"Out[{i}]= {out}\n")


def check_page(path):
    """Check one page; return ``(mismatch_count, report_text)``."""
    path = Path(path).resolve()
    try:
        rel = str(path.relative_to(TUTORIALS))
    except ValueError:
        rel = path.name
    exempt = EXEMPT.get(rel, {})
    pairs = extract_inputs(path.read_text())
    inputs = [p[0] for p in pairs]
    outs = run_inputs(inputs)
    if outs is None:
        return 1, f"FAIL: {rel}: session timed out after {TIMEOUT:.0f} s"
    nbad = nchecked = 0
    out = []  # buffered, not printed: pages run in parallel
    for (expr, expected), actual in zip(pairs, outs):
        if expected is None or expr in exempt:
            continue  # setup line, or a nondeterministic output
        nchecked += 1
        actual = actual.strip()
        if not _same(expected, actual):
            nbad += 1
            out += [f"MISMATCH  {rel}", f"    In   : {expr}",
                    f"    page : {expected!r}", f"    build: {actual!r}\n"]
    for expr in exempt:
        if expr not in inputs:
            nbad += 1
            out.append(f"STALE EXEMPT  {rel}: no input {expr!r} on the page\n")
    out.append(f"{'OK  ' if nbad == 0 else 'FAIL'}: {rel}: {len(inputs)} inputs, "
               f"{nchecked} outputs checked, {nbad} mismatch(es)")
    return nbad, "\n".join(out)


def all_pages():
    return [p for p in sorted(TUTORIALS.rglob("*.md")) if p.name != "index.md"]


def main(argv):
    if len(argv) < 2 or argv[1] not in ("transcript", "check", "check-all") \
            or (argv[1] != "check-all" and len(argv) < 3):
        print(__doc__)
        return 2
    if not MATHILDA.exists():
        sys.exit(f"error: {MATHILDA} not found; run `make` first.")
    if argv[1] == "transcript":
        cmd_transcript(argv[2])
        return 0
    pages = all_pages() if argv[1] == "check-all" else argv[2:]
    # Each page is its own session, so pages run concurrently; reports are
    # printed whole, in page order.
    workers = min(os.cpu_count() or 4, 6)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(check_page, pages))
    bad = []
    for page, (nbad, report) in zip(pages, results):
        print(report)
        if nbad:
            bad.append(page)
    if len(pages) > 1:
        print(f"\n{'FAIL' if bad else 'OK'}: {len(pages)} tutorial pages, "
              f"{len(bad)} with mismatches")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
