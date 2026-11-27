"""Shared lexing and transcript extraction for the site tooling.

Three tools read Mathilda source text out of Markdown: ``generate.py`` splits a
trailing ``(* note *)`` off an example input, ``verify_docs_examples.py``
re-runs the ``In[]:=``/``Out[]=`` pairs on the generated reference pages, and
``verify_tutorial.py`` re-runs the hand-written tutorial transcripts. All three
need the same lexical facts about a line of Mathilda input -- where its string
literals and (nestable) comments are, and whether its brackets are balanced --
so they share this one scanner instead of each approximating it with a regex.

The completeness rule is the one the REPL uses to decide whether Return
evaluates or opens a continuation line (``term_lex_input_complete`` in
``src/term/``): no unterminated ``"..."`` string, no unterminated ``(* ... *)``
comment, and every ``(``, ``[``, ``{`` matched.

Self-test: ``python3 site/transcript.py`` (runs the doctests below).
"""
import re

IN_RE = re.compile(r"^In\[\d+\]:=\s?(.*)$")
OUT_RE = re.compile(r"^Out\[\d+\]=\s?(.*)$")


def scan(text):
    """Lex `text` and return ``(depth, in_string, comment_depth, comments)``.

    ``depth`` is the open-bracket count outside strings and comments,
    ``in_string`` / ``comment_depth`` describe the state at the end of the
    text (an unterminated string, or how many comments are still open), and
    ``comments`` lists the ``(start, end)`` spans of every *top-level*
    comment, ``end`` exclusive. Comments nest, as in the language: ``(* a (* b
    *) c *)`` is one top-level span. A ``(*`` inside a string literal is text.

    >>> scan('f[x, "(*"]')
    (0, False, 0, [])
    >>> scan('g[ (* a (* b *) c *) ]')[3]
    [(3, 20)]
    >>> scan('Integrate[x, {x, 0, 1},')[0]
    1
    """
    depth, in_str, cdepth = 0, False, 0
    comments, cstart = [], -1
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if in_str:
            if c == "\\":
                i += 2
                continue
            if c == '"':
                in_str = False
        elif cdepth:
            if text.startswith("(*", i):
                cdepth += 1
                i += 2
                continue
            if text.startswith("*)", i):
                cdepth -= 1
                i += 2
                if cdepth == 0:
                    comments.append((cstart, i))
                continue
        elif text.startswith("(*", i):
            cdepth, cstart = 1, i
            i += 2
            continue
        elif c == '"':
            in_str = True
        elif c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        i += 1
    return depth, in_str, cdepth, comments


def input_complete(text):
    """True when `text` is a complete input by the REPL's Return rule.

    >>> input_complete('Integrate[Sin[a x]^2/x^2, {x, 0, Infinity},')
    False
    >>> input_complete('Integrate[Sin[a x]^2/x^2, {x, 0, Infinity},\\n  Method -> "DiffUnderInt"]')
    True
    >>> input_complete('StringLength["[[["]')
    True
    >>> input_complete('f[x] (* an open (* nested *) comment')
    False
    """
    depth, in_str, cdepth, _ = scan(text)
    return depth <= 0 and not in_str and cdepth == 0


def split_trailing_note(expr):
    """Split an example input into ``(code, note)``.

    The note is the LAST top-level ``(* ... *)`` comment outside string
    literals when nothing but whitespace follows it -- or, failing that, the
    FIRST one when nothing but whitespace precedes it (a note written ahead of
    the input). ``note`` is its inner text, stripped, or None when the input
    carries no note. A comment elsewhere in the input is code and is kept.

    >>> split_trailing_note('Expand[(x+1)^3]  (* binomial coefficients *)')
    ('Expand[(x+1)^3]', 'binomial coefficients')
    >>> split_trailing_note('{SyntaxQ["(* c *)"]}  (* note *)')
    ('{SyntaxQ["(* c *)"]}', 'note')
    >>> split_trailing_note('{SyntaxQ["(* c *)"]}')
    ('{SyntaxQ["(* c *)"]}', None)
    >>> split_trailing_note('f[1]  (* outer (* inner *) still outer *)')
    ('f[1]', 'outer (* inner *) still outer')
    >>> split_trailing_note('(* a colour ramp *) Image[{{0.5}}]')
    ('Image[{{0.5}}]', 'a colour ramp')
    >>> split_trailing_note('f[(* arg *) 1]')
    ('f[(* arg *) 1]', None)
    """
    _, in_str, cdepth, comments = scan(expr)
    if in_str or cdepth or not comments:
        return expr, None
    start, end = comments[-1]
    if not expr[end:].strip():
        return expr[:start].rstrip(), expr[start + 2:end - 2].strip()
    start, end = comments[0]
    if not expr[:start].strip():
        return expr[end:].lstrip(), expr[start + 2:end - 2].strip()
    return expr, None


def extract_pairs(lines, out_stops_at_blank=False):
    """Return ``[(input, expected_or_None), ...]`` from the lines of ONE fence.

    An ``In[k]:=`` input continues onto the following lines until it is
    complete (:func:`input_complete`); continuation lines are joined with a
    newline, which the parser reads as whitespace. A continuation never
    swallows an ``In``/``Out`` line, so an input that is genuinely incomplete
    (a syntax-error example) is still reported against its own output.

    An ``Out[k]=`` continues until the next ``In``/``Out`` line or the end of
    the fence -- or, with ``out_stops_at_blank``, the first blank line (the
    generated reference pages separate a result from the next cell that way).
    ``expected`` is None for an input with no ``Out`` (a setup line).

    >>> extract_pairs(['In[1]:= f[x,', '   y]', 'Out[1]= f[x, y]'])
    [('f[x,\\ny]', 'f[x, y]')]
    >>> extract_pairs(['In[1]:= m', 'Out[1]= {{1, 2},', '         {3, 4}}', '', 'In[2]:= a = 1;'])
    [('m', '{{1, 2},\\n         {3, 4}}'), ('a = 1;', None)]
    """
    pairs = []
    i, n = 0, len(lines)
    while i < n:
        m = IN_RE.match(lines[i])
        if not m:
            i += 1
            continue
        parts = [m.group(1).strip()]
        i += 1
        while (not input_complete("\n".join(parts)) and i < n
               and not IN_RE.match(lines[i]) and not OUT_RE.match(lines[i])):
            parts.append(lines[i].strip())
            i += 1
        expr = "\n".join(p for p in parts if p)
        mo = OUT_RE.match(lines[i]) if i < n else None
        if mo:
            out_lines = [mo.group(1)]
            i += 1
            while i < n:
                ln = lines[i]
                if IN_RE.match(ln) or OUT_RE.match(ln):
                    break
                if out_stops_at_blank and ln.strip() == "":
                    break
                out_lines.append(ln.rstrip())
                i += 1
            pairs.append((expr, "\n".join(out_lines).strip()))
        elif expr:
            pairs.append((expr, None))
    return pairs


if __name__ == "__main__":
    import doctest
    import sys
    failed, tried = doctest.testmod()
    print(f"{'FAIL' if failed else 'OK'}: {tried} doctests, {failed} failed")
    sys.exit(1 if failed else 0)
