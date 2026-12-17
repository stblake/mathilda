#!/usr/bin/env python3
"""docsync -- keep an SI II chapter's .tex source and its Claude Doc in step.

Each chapter (si2/chapters/chNN.tex) is mirrored as an editable Claude Doc so the
author can edit prose in a browser; the edits are then pulled back into the .tex.
The doc is a *view*: the .tex stays the source of truth, and every construct the
doc cannot show faithfully is either carried verbatim or kept out of the doc.

    docsync.py push   chNN          tex -> si2/sync/chNN.md + chNN.manifest.json
    docsync.py record chNN EXPORT   the doc's markdown export becomes the base
    docsync.py pull   chNN EXPORT   apply the doc's edits (export vs base) to the tex
    docsync.py status chNN          what is recorded

EXPORT is the doc tab's markdown export: a .md file, or the JSON tool result the
harness saved (it holds the export as base64 in data.bytes_b64).

Mapping (tex -> doc), one doc block per item:
  * \\chapter/\\section/\\subsection   -> # / ## / ### heading (rest of line kept)
  * paragraph                        -> paragraph; $..$ and \\(..\\) -> code span
                                        `$..$` (Docs have no inline math);
                                        \\emph/\\textit -> *..*, \\textbf -> **..**;
                                        \\index/\\label hidden, re-attached on pull
  * \\[..\\], equation, align, ...     -> ```latex block (renders as display math)
  * theorem/lemma/.../proof          -> **Theorem** (title). run-in on its first
                                        paragraph; \\begin/\\end lines stay in tex
  * simple itemize/enumerate         -> bullet / numbered list
  * \\mtranscript{p}                  -> ```text block of the generated transcript
                                        (read only: edit si2/examples/p.m)
  * any other environment            -> ```text block of the raw LaTeX, verbatim
  * comment lines, lone \\label/\\index, layout commands -> not in the doc

Pull is patch-style: each changed doc block becomes a hunk (old tex -> new tex)
applied to the CURRENT .tex by unique substring replacement, so tex-side edits
made since the push survive; a hunk whose old text is gone is a conflict.
"""
import base64
import difflib
import hashlib
import html
import json
import re
import sys
import textwrap
from pathlib import Path

SI2 = Path(__file__).resolve().parents[1]
# DOCSYNC_TEST_DIR redirects chapters/ and sync/ (for the self-test only).
_T = __import__("os").environ.get("DOCSYNC_TEST_DIR")
CHAPTERS = Path(_T) / "chapters" if _T else SI2 / "chapters"
SYNC = Path(_T) / "sync" if _T else SI2 / "sync"
GEN = SI2 / "generated"

MATH_ENVS = {"equation", "equation*", "align", "align*", "gather", "gather*",
             "multline", "multline*", "displaymath", "eqnarray", "eqnarray*",
             "flalign", "flalign*", "alignat", "alignat*"}
# KaTeX renders these wrappers inside a display block; the tex env is kept aside.
WRAP = {"align": "aligned", "align*": "aligned", "flalign": "aligned",
        "flalign*": "aligned", "eqnarray": "aligned", "eqnarray*": "aligned",
        "gather": "gathered", "gather*": "gathered"}
THEOREMS = {"theorem": "Theorem", "lemma": "Lemma", "corollary": "Corollary",
            "proposition": "Proposition", "definition": "Definition",
            "example": "Example", "remark": "Remark"}
HEADINGS = {"chapter": 1, "section": 2, "subsection": 3, "subsubsection": 4}
LAYOUT_CMD = re.compile(r"^\s*\\(?!item\b|B\b|cite\b|emph\b|textbf\b|todo\b|noindent\b)"
                        r"[A-Za-z@]+\*?(\[[^\]]*\])?(\{[^{}]*\})*\s*(%.*)?$")
DOC_NOTE = ("> Synced with si2/chapters/{ch}.tex. Edit the prose freely. Inline math is "
            "in code spans: keep the dollar signs. Grey blocks marked latex are display "
            "math; grey text blocks are raw LaTeX (algorithms, tables, exercises), edited "
            "as LaTeX. Blocks starting % transcript are generated: edit the session's "
            ".m file instead. Theorem titles are edited in the .tex.")


# --------------------------------------------------------------- utilities ---
def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()[:16]


def match_brace(s, i):
    """s[i] == '{' -> index just past its matching '}' (backslash-escapes skipped)."""
    depth = 0
    j = i
    while j < len(s):
        c = s[j]
        if c == "\\":
            j += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return j + 1
        j += 1
    raise ValueError(f"unbalanced brace at {i}: {s[i:i+40]!r}")


def md_escape(text):
    """Escape plain tex text so markdown shows it literally."""
    out = []
    for c in text:
        if c in "\\*_`[]<~":   # ~ (a LaTeX tie) is GFM strikethrough
            out.append("\\" + c)
        else:
            out.append(c)
    s = "".join(out)
    # Line-start markers that would turn a paragraph into a heading/list/quote.
    s = re.sub(r"^(#|>|-|\+|(\d+)\.)", lambda m: "\\" + m.group(0) if not m.group(2)
               else m.group(2) + "\\.", s)
    return s


# ------------------------------------------------------ inline tex -> markdown ---
def tex_inline_to_md(tex, anchors):
    """Convert paragraph tex to one markdown line. \\index/\\label are removed and
    recorded in `anchors` as (command, tex text before it) for re-attachment."""
    out = []
    plain = []          # pending plain text, escaped on flush

    def flush():
        if plain:
            out.append(md_escape("".join(plain)))
            plain.clear()

    i, n = 0, len(tex)
    while i < n:
        c = tex[i]
        if c == "%" and (i == 0 or tex[i - 1] != "\\"):
            j = tex.find("\n", i)
            j = n if j < 0 else j
            anchors.append(("%" + tex[i + 1:j], tex[:i]))
            i = j
            continue
        if c == "$" and (i == 0 or tex[i - 1] != "\\"):
            dd = tex.startswith("$$", i)
            close = tex.find("$$" if dd else "$", i + (2 if dd else 1))
            while close > 0 and tex[close - 1] == "\\":
                close = tex.find("$$" if dd else "$", close + 1)
            if close < 0:
                raise ValueError(f"unclosed $ near {tex[i:i+40]!r}")
            end = close + (2 if dd else 1)
            flush()
            out.append("`" + re.sub(r"\s*\n\s*", " ", tex[i:end]) + "`")
            i = end
            continue
        if tex.startswith("\\(", i) or tex.startswith("\\[", i):
            close = tex.find("\\)" if tex[i + 1] == "(" else "\\]", i + 2)
            if close < 0:
                raise ValueError(f"unclosed {tex[i:i+2]} near {tex[i:i+40]!r}")
            flush()
            out.append("`" + re.sub(r"\s*\n\s*", " ", tex[i:close + 2]) + "`")
            i = close + 2
            continue
        m = re.match(r"\\(emph|textit|textbf)\s*\{", tex[i:])
        if m:
            b = i + m.end() - 1
            e = match_brace(tex, b)
            inner = tex_inline_to_md(tex[b + 1:e - 1], anchors)
            flush()
            mark = "**" if m.group(1) == "textbf" else "*"
            out.append(mark + inner + mark)
            i = e
            continue
        m = re.match(r"\\(index|label)\s*\{", tex[i:])
        if m:
            b = i + m.end() - 1
            e = match_brace(tex, b)
            anchors.append((tex[i:e], tex[:i]))
            i = e
            continue
        if c == "\\" and i + 1 < n:       # any other control sequence: verbatim
            plain.append(tex[i:i + 2])
            i += 2
            continue
        if c == "\n":
            plain.append(" ")
            i += 1
            continue
        plain.append(c)
        i += 1
    flush()
    return re.sub(r"[ \t]{2,}", " ", "".join(out)).strip()


# ------------------------------------------------------ markdown inline -> tex ---
def md_inline_to_tex(md):
    """Inverse of tex_inline_to_md for one block of inline markdown."""
    out = []
    i, n = 0, len(md)
    while i < n:
        c = md[i]
        if c == "\\" and i + 1 < n:
            out.append(md[i + 1])
            i += 2
            continue
        if c == "`":
            ticks = len(md[i:]) - len(md[i:].lstrip("`"))
            close = md.find("`" * ticks, i + ticks)
            if close < 0:
                out.append(md[i:i + ticks])
                i += ticks
                continue
            body = md[i + ticks:close]
            if ticks > 1:
                body = body.strip()
            if body.startswith(("$", "\\(", "\\[")):
                out.append(body)
            else:
                out.append("\\texttt{" + body + "}")
            i = close + ticks
            continue
        if md.startswith("**", i) or md.startswith("__", i):
            mk = md[i:i + 2]
            close = find_unescaped(md, mk, i + 2)
            if close > 0:
                out.append("\\textbf{" + md_inline_to_tex(md[i + 2:close]) + "}")
                i = close + 2
                continue
        if c in "*_":
            close = find_unescaped(md, c, i + 1)
            if close > 0 and not md.startswith(c * 2, close):
                out.append("\\emph{" + md_inline_to_tex(md[i + 1:close]) + "}")
                i = close + 1
                continue
        if c == "&":
            m = re.match(r"&(#\d+|#x[0-9a-fA-F]+|[A-Za-z]+);", md[i:])
            if m:
                out.append(html.unescape(m.group(0)))
                i += m.end()
                continue
        out.append(c)
        i += 1
    return "".join(out)


def find_unescaped(s, mark, start):
    """Next occurrence of `mark` at or after `start` not inside a code span."""
    i = start
    while i < len(s):
        if s[i] == "\\":
            i += 2
            continue
        if s[i] == "`":
            ticks = len(s[i:]) - len(s[i:].lstrip("`"))
            close = s.find("`" * ticks, i + ticks)
            i = (close + ticks) if close >= 0 else i + ticks
            continue
        if s.startswith(mark, i):
            return i
        i += 1
    return -1


def wrap_tex(s, width=80):
    """Re-wrap a paragraph of tex onto lines (never inside a word)."""
    return "\n".join(textwrap.wrap(s, width=width, break_long_words=False,
                                   break_on_hyphens=False)) or s


def reattach(tex, anchors):
    """Put each recorded \\index/\\label/%comment back after the same preceding text."""
    warnings = []
    comments = []
    for cmd, before in anchors:
        if cmd.startswith("%"):
            comments.append(cmd)
            continue
        ctx = re.sub(r"\s+", " ", before)[-30:].strip()
        flat = re.sub(r"\s+", " ", tex)
        pos = flat.find(ctx) if ctx else 0
        if ctx and pos >= 0 and flat.count(ctx) == 1:
            # Map the position in the whitespace-flattened text back to `tex`.
            k = idx_in_original(tex, pos + len(ctx))
            tex = tex[:k] + cmd + tex[k:]
        else:
            tex = tex.rstrip() + cmd
            warnings.append(f"{cmd[:50]} re-attached at paragraph end (context gone)")
    if comments:                       # a source comment survives as its own line
        tex = tex.rstrip() + "\n" + "\n".join(comments)
    return tex, warnings


def idx_in_original(tex, flat_pos):
    """Index into `tex` of the char at position flat_pos of its \\s+-collapsed form."""
    flat_i = 0
    i = 0
    while i < len(tex) and flat_i < flat_pos:
        if tex[i].isspace():
            while i < len(tex) and tex[i].isspace():
                i += 1
            flat_i += 1
        else:
            i += 1
            flat_i += 1
    return i


# ----------------------------------------------------------- tex scanning ---
class Item:
    """A run of tex and (unless frozen) the one doc block it shows as."""

    def __init__(self, kind, tex, md=None, meta=None):
        self.kind = kind          # heading/para/math/list/raw/transcript/frozen/marker
        self.tex = tex
        self.md = md
        self.meta = meta or {}
        self.sep = ""

    def to_json(self):
        return {"kind": self.kind, "tex": self.tex, "md": self.md,
                "meta": self.meta, "sep": self.sep}


def find_env_end(lines, i, env):
    """lines[i] opens \\begin{env}; return the index of its matching \\end line."""
    depth = 0
    for j in range(i, len(lines)):
        depth += lines[j].count("\\begin{" + env + "}")
        depth -= lines[j].count("\\end{" + env + "}")
        if depth == 0:
            return j
    raise ValueError(f"\\begin{{{env}}} at line {i+1} has no \\end")


def is_block_start(line):
    s = line.lstrip()
    return (s.startswith(("\\begin{", "\\[", "\\mtranscript{", "\\bibnotes", "%"))
            or re.match(r"\\(chapter|section|subsection|subsubsection)\*?[\[{]", s)
            or LAYOUT_CMD.match(line) is not None)


def scan(lines, items, ch):
    i = 0
    while i < len(lines):
        line = lines[i]
        s = line.strip()
        if not s:
            if not items:
                items.append(Item("frozen", ""))
                items[-1].sep = line + "\n"
            else:
                items[-1].sep += line + "\n"
            i += 1
            continue
        start = len(items)
        if s.startswith("%"):
            items.append(Item("frozen", line))
            i += 1
        elif re.match(r"\\(chapter|section|subsection|subsubsection)\*?[\[{]", s):
            m = re.match(r"(\s*\\(chapter|section|subsection|subsubsection)\*?(\[[^\]]*\])?)\{", line)
            b = m.end() - 1
            e = match_brace(line, b)
            title = line[b + 1:e - 1]
            anchors = []
            md = "#" * HEADINGS[m.group(2)] + " " + tex_inline_to_md(title, anchors)
            items.append(Item("heading", line, md,
                              {"template": line[:b + 1] + "{{T}}" + line[e - 1:]}))
            i += 1
        elif s.startswith("\\bibnotes"):
            items.append(Item("heading", line, "## Bibliographic notes",
                              {"fixed": True}))
            i += 1
        elif s.startswith("\\mtranscript{"):
            path = re.match(r"\\mtranscript\{([^}]*)\}", s).group(1)
            gen = GEN / (path + ".tex")
            body = gen.read_text().rstrip("\n") if gen.exists() else "(not generated: run make examples)"
            md = (f"```text\n% transcript {path}: generated, edit si2/examples/{path}.m\n"
                  f"{body}\n```")
            items.append(Item("transcript", line, md))
            i += 1
        elif s.startswith("\\["):
            j = i
            while "\\]" not in lines[j] or (j == i and lines[j].strip() == "\\["):
                j += 1
                if j >= len(lines):
                    raise ValueError(f"\\[ at line {i+1} never closed")
            block = "\n".join(lines[i:j + 1])
            inner = block.strip()[2:-2]
            items.append(math_item(block, "\\[\n", inner, "\n\\]"))
            i = j + 1
        elif s.startswith("\\begin{"):
            env = re.match(r"\\begin\{([^}]*)\}", s).group(1)
            j = find_env_end(lines, i, env)
            block = "\n".join(lines[i:j + 1])
            if env in MATH_ENVS and s.startswith("\\begin{" + env + "}"):
                head = "\\begin{" + env + "}"
                tail = "\\end{" + env + "}"
                inner = block.strip()[len(head):-len(tail)]
                items.append(math_item(block, head + "\n", inner, "\n" + tail, env))
            elif env in THEOREMS or env == "proof":
                scan_theorem(lines, i, j, env, items, ch)
            elif env in ("itemize", "enumerate") and simple_list(lines[i + 1:j]):
                items.append(list_item(block, env, lines[i + 1:j]))
            else:
                items.append(Item("raw", block, "```text\n" + block + "\n```"))
            i = j + 1
        elif LAYOUT_CMD.match(line):
            items.append(Item("frozen", line))
            i += 1
        else:
            j = i
            while j + 1 < len(lines) and lines[j + 1].strip() and not is_block_start(lines[j + 1]):
                j += 1
            block = "\n".join(lines[i:j + 1])
            anchors = []
            md = tex_inline_to_md(block, anchors)
            if md:
                items.append(Item("para", block, md, {"anchors": anchors}))
            else:                        # only \index/\label: keep out of the doc
                items.append(Item("frozen", block))
            i = j + 1
        items[-1].sep = "\n"
    return items


def math_item(block, head, inner, tail, env=None):
    labels = re.findall(r"\\label\{[^}]*\}", inner)
    body = re.sub(r"\s*\\label\{[^}]*\}", "", inner).strip("\n")
    shown = body
    if env in WRAP:
        shown = "\\begin{" + WRAP[env] + "}\n" + body + "\n\\end{" + WRAP[env] + "}"
    return Item("math", block, "```latex\n" + shown.strip() + "\n```",
                {"head": head, "tail": tail, "labels": labels, "wrap": WRAP.get(env)})


def simple_list(body_lines):
    body = "\n".join(body_lines)
    return ("\\begin{" not in body and "\\item[" not in body
            and body.strip().startswith("\\item"))


def list_item(block, env, body_lines):
    body = "\n".join(body_lines)
    parts = [p.strip() for p in re.split(r"(?m)^\s*\\item\b", body) if p.strip()]
    mds = []
    for k, p in enumerate(parts, 1):
        md = tex_inline_to_md(p, [])
        mds.append(("- " if env == "itemize" else f"{k}. ") + md)
    return Item("list", block, "\n".join(mds), {"env": env})


def scan_theorem(lines, i, j, env, items, ch):
    """\\begin{env}[title] ... \\end{env}: begin/end frozen, the body scanned; the
    first body paragraph shows a **Name** (title). run-in."""
    open_line = lines[i]
    m = re.match(r"\s*\\begin\{" + re.escape(env) + r"\}(\[([^\]]*)\])?(.*)$", open_line)
    title, rest = (m.group(2), m.group(3)) if m else (None, "")
    name = THEOREMS.get(env)
    marker = (f"**{name}**" + (f" ({tex_inline_to_md(title, [])})" if title else "") + ".") \
        if name else "*Proof.*"
    body_lines = lines[i + 1:j]
    if rest.strip():                       # text on the \begin line itself
        items.append(Item("frozen", open_line))
    else:
        items.append(Item("frozen", open_line))
    items[-1].sep = "\n"
    k0 = len(items)
    scan(body_lines, items, ch)
    first = next((it for it in items[k0:] if it.md is not None), None)
    if first is not None and first.kind == "para":
        first.md = marker + " " + first.md
        first.meta["marker"] = marker
    else:
        mk = Item("marker", "", marker, {})
        items.insert(k0, mk)
    items.append(Item("frozen", lines[j]))
    items[-1].sep = "\n"


# --------------------------------------------------------- markdown blocks ---
def md_blocks(md):
    """Split markdown into top-level blocks (blank-line separated, fences intact)."""
    blocks, cur, fence = [], [], None
    for line in md.split("\n"):
        if fence:
            cur.append(line)
            if line.startswith(fence) and line.strip() == fence:
                fence = None
            continue
        m = re.match(r"^(```+)", line)
        if m:
            if cur and not cur[-1].startswith("```"):
                pass
            fence = m.group(1)
            cur.append(line)
            continue
        if not line.strip():
            if cur:
                blocks.append("\n".join(cur))
                cur = []
            continue
        cur.append(line)
    if cur:
        blocks.append("\n".join(cur))
    return blocks


def canon(block):
    """Compare form of a block: unescaped, whitespace-collapsed."""
    s = html.unescape(block)
    s = re.sub(r"\\([\\`*_{}\[\]()#+\-.!<>|~])", r"\1", s)
    return re.sub(r"\s+", " ", s).strip()


# ----------------------------------------------------- doc block -> tex ---
def block_to_tex(md, old=None):
    """Convert one doc block to tex. `old` (an Item json) supplies the template
    when the block replaces an item of the same shape. Returns (tex, warnings)."""
    w = []
    if md.startswith("```"):
        lang = md.split("\n", 1)[0][3:].strip()
        body = md.split("\n", 1)[1].rsplit("```", 1)[0].rstrip("\n")
        if body.startswith("% transcript"):
            w.append("edit to a generated transcript ignored (edit its .m file)")
            return (old["tex"] if old else ""), w
        if lang == "latex":
            if old and old["kind"] == "math":
                mt = old["meta"]
                if mt.get("wrap"):
                    wr = mt["wrap"]
                    body = re.sub(r"^\s*\\begin\{" + wr + r"\}\s*\n?", "", body)
                    body = re.sub(r"\n?\s*\\end\{" + wr + r"\}\s*$", "", body)
                lab = ("\n" + "\n".join(mt["labels"])) if mt["labels"] else ""
                if len(mt["labels"]) > 1:
                    w.append("several \\label in an edited display: all placed first")
                return mt["head"].rstrip("\n") + lab + "\n" + body + mt["tail"], w
            return "\\[\n" + body + "\n\\]", w
        return body, w                     # raw LaTeX
    if md.startswith("#"):
        level = len(md) - len(md.lstrip("#"))
        title = md_inline_to_tex(md[level:].strip())
        if old and old["kind"] == "heading":
            if old["meta"].get("fixed"):
                return old["tex"], w
            return old["meta"]["template"].replace("{{T}}", title), w
        cmd = {1: "chapter", 2: "section", 3: "subsection"}.get(level, "subsubsection")
        return f"\\{cmd}{{{title}}}", w
    if md.startswith(">"):
        return "", ["blockquote ignored (doc-only note)"]
    if re.match(r"^(- |\* |\d+\. )", md):
        ordered = bool(re.match(r"^\d+\. ", md))
        items = re.split(r"\n(?=- |\* |\d+\. )", md)
        env = "enumerate" if ordered else "itemize"
        lines = ["\\begin{" + env + "}"]
        for it in items:
            text = re.sub(r"^(- |\* |\d+\. )", "", it.strip())
            lines.append("  \\item " + md_inline_to_tex(re.sub(r"\s*\n\s*", " ", text)))
        lines.append("\\end{" + env + "}")
        return "\n".join(lines), w
    text = re.sub(r"\s*\n\s*", " ", md)
    if old and old["meta"].get("marker"):
        mk = old["meta"]["marker"]
        if text.startswith(mk):
            text = text[len(mk):].lstrip()
        else:
            w.append(f"theorem run-in {mk!r} changed: the tex title is unchanged")
            text = re.sub(r"^(\*\*[A-Z][a-z]+\*\*( \([^)]*\))?\.|\*Proof\.\*)\s*", "", text)
    if old and old["kind"] == "marker":
        return "", ["theorem run-in edited: change its title in the tex"]
    tex = md_inline_to_tex(text)
    tail = ""
    if old and old["kind"] == "para":
        tex, ww = reattach(tex, [tuple(a) for a in old["meta"].get("anchors", [])])
        w += ww
        if "\n%" in tex:
            tex, tail = tex.split("\n%", 1)
            tail = "\n%" + tail
    return wrap_tex(tex) + tail, w


# -------------------------------------------------------------- commands ---
def chapter_items(ch):
    tex = (CHAPTERS / f"{ch}.tex").read_text()
    lines = tex.split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    items = scan(lines, [], ch)
    # Exact reconstruction check: the items must give back the file byte for byte.
    rebuilt = "".join(it.tex + it.sep for it in items)
    if rebuilt.rstrip("\n") != tex.rstrip("\n"):
        a, b = rebuilt.rstrip("\n"), tex.rstrip("\n")
        k = next((x for x in range(min(len(a), len(b))) if a[x] != b[x]), min(len(a), len(b)))
        raise SystemExit(f"docsync: internal error, scan does not round-trip {ch}.tex "
                         f"at char {k}: {b[k-40:k+40]!r}")
    return tex, items


def doc_markdown(ch, items):
    head = [DOC_NOTE.format(ch=ch)]
    return head, [it.md for it in items if it.md is not None]


def cmd_push(ch):
    tex, items = chapter_items(ch)
    head, blocks = doc_markdown(ch, items)
    # The title heading first, then the note, then the body.
    if blocks and blocks[0].startswith("# "):
        order = [blocks[0]] + head + blocks[1:]
        nhead = 1
    else:
        order = head + blocks
        nhead = 0
    SYNC.mkdir(exist_ok=True)
    md = "\n\n".join(order) + "\n"
    (SYNC / f"{ch}.md").write_text(md)
    man = {"chapter": ch, "tex_sha": sha(tex), "note_index": nhead,
           "items": [it.to_json() for it in items]}
    (SYNC / f"{ch}.manifest.json").write_text(json.dumps(man, indent=1))
    n = sum(1 for it in items if it.md is not None)
    print(f"docsync: {ch}: {n} doc blocks, {len(md)} bytes -> {SYNC / (ch + '.md')}")


def read_export(path):
    p = Path(path)
    s = p.read_text()
    if s.lstrip().startswith("{"):
        d, _ = json.JSONDecoder().raw_decode(s.lstrip())
        b64 = d.get("data", {}).get("bytes_b64") or d.get("bytes_b64")
        if not b64:
            raise SystemExit("docsync: no bytes_b64 in the JSON export")
        s = base64.b64decode(b64).decode("utf-8")
    return s


def doc_body_blocks(man, export_md):
    """The export's blocks with the doc-only note removed (item blocks only)."""
    blocks = md_blocks(export_md)
    ni = man["note_index"]
    if ni < len(blocks) and blocks[ni].startswith(">"):
        blocks = blocks[:ni] + blocks[ni + 1:]
    return blocks


def cmd_record(ch, export):
    man = json.loads((SYNC / f"{ch}.manifest.json").read_text())
    blocks = doc_body_blocks(man, read_export(export))
    mds = [it["md"] for it in man["items"] if it["md"] is not None]
    bad = [(k, a, b) for k, (a, b) in enumerate(zip(mds, blocks)) if canon(a) != canon(b)]
    if len(mds) != len(blocks) or bad:
        print(f"docsync: {ch}: doc has {len(blocks)} blocks, manifest {len(mds)}")
        for k, a, b in bad[:8]:
            print(f"  block {k}:\n    sent: {canon(a)[:120]}\n    doc:  {canon(b)[:120]}")
        raise SystemExit("docsync: record refused: the doc does not match the push")
    (SYNC / f"{ch}.base.md").write_text("\n\n".join(blocks) + "\n")
    print(f"docsync: {ch}: base recorded ({len(blocks)} blocks)")


def cmd_pull(ch, export):
    man = json.loads((SYNC / f"{ch}.manifest.json").read_text())
    base = md_blocks((SYNC / f"{ch}.base.md").read_text())
    cur = doc_body_blocks(man, read_export(export))
    items = [it for it in man["items"] if it["md"] is not None]
    if len(items) != len(base):
        raise SystemExit("docsync: base and manifest disagree: push + record again")
    texpath = CHAPTERS / f"{ch}.tex"
    tex = texpath.read_text()
    sm = difflib.SequenceMatcher(a=[canon(b) for b in base], b=[canon(b) for b in cur],
                                 autojunk=False)
    hunks, warns = [], []
    for op, a0, a1, b0, b1 in sm.get_opcodes():
        if op == "equal":
            continue
        olds, news = items[a0:a1], cur[b0:b1]
        pairs = min(len(olds), len(news))
        new_tex = []
        for k in range(pairs):
            t, w = block_to_tex(news[k], olds[k])
            new_tex.append(t)
            warns += [f"block {a0+k}: {x}" for x in w]
        for k in range(pairs, len(news)):
            t, w = block_to_tex(news[k])
            new_tex.append(t)
            warns += [f"new block: {x}" for x in w]
        if olds:
            # Replace the old items' tex (each located uniquely in the current tex).
            for k, it in enumerate(olds):
                repl = new_tex[k] if k < len(new_tex) else None
                if k == len(olds) - 1 and len(new_tex) > len(olds):
                    repl = "\n\n".join(new_tex[k:])
                hunks.append((it["tex"], repl, a0 + k))
        else:
            # Pure insertion: after the previous doc item (or before the next).
            anchor = items[a0 - 1]["tex"] if a0 > 0 else None
            hunks.append((anchor, ("INSERT_AFTER", "\n\n".join(new_tex)), a0))
    conflicts = 0
    for old, new, k in hunks:
        if old is None:
            warns.append("insertion at the very top of the chapter skipped")
            continue
        if old == "" :
            continue                       # a doc-only marker block
        cnt = tex.count(old)
        if cnt != 1:
            conflicts += 1
            print(f"docsync: CONFLICT at block {k}: old tex found {cnt} times; skipped:\n"
                  f"  {old[:100]!r}")
            continue
        if isinstance(new, tuple):
            tex = tex.replace(old, old + "\n\n" + new[1], 1)
        elif new is None or new == "":
            tex = tex.replace(old + "\n\n", "", 1) if (old + "\n\n") in tex else tex.replace(old, "", 1)
        else:
            tex = tex.replace(old, new, 1)
    texpath.write_text(tex)
    for w in warns:
        print("docsync: warning:", w)
    print(f"docsync: {ch}: {len(hunks)} hunk(s) applied, {conflicts} conflict(s)")
    # The doc as it now stands becomes the base; the manifest follows the new tex.
    cmd_push(ch)
    man2 = json.loads((SYNC / f"{ch}.manifest.json").read_text())
    mds = [it["md"] for it in man2["items"] if it["md"] is not None]
    drift = [k for k, (a, b) in enumerate(zip(mds, cur)) if canon(a) != canon(b)]
    if len(mds) != len(cur):
        print(f"docsync: {ch}: the tex now has {len(mds)} doc blocks, the doc {len(cur)}: "
              "re-upload the tab (push, then replace its content) before more edits")
    else:
        (SYNC / f"{ch}.base.md").write_text("\n\n".join(cur) + "\n")
        if drift:
            print(f"docsync: {ch}: {len(drift)} block(s) render differently from the doc "
                  f"(cosmetic; next push normalises): {drift[:10]}")


def cmd_status(ch):
    for suf in (".manifest.json", ".base.md", ".md"):
        p = SYNC / (ch + suf)
        print(f"{p.name:28s} {'present' if p.exists() else 'missing'}")
    p = SYNC / f"{ch}.manifest.json"
    if p.exists():
        man = json.loads(p.read_text())
        cur = sha((CHAPTERS / f"{ch}.tex").read_text())
        print("tex changed since push" if cur != man["tex_sha"] else "tex unchanged since push")


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    cmd, ch = argv[0], argv[1]
    if cmd == "push":
        cmd_push(ch)
    elif cmd == "record":
        cmd_record(ch, argv[2])
    elif cmd == "pull":
        cmd_pull(ch, argv[2])
    elif cmd == "status":
        cmd_status(ch)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
