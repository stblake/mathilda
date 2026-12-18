# SI II: conventions for writers

`si2/` holds *Symbolic Integration II: The Integration of Algebraic Functions*, a
follow-on to Bronstein's *Symbolic Integration I: Transcendental Functions*
(Springer, 2nd ed. 2005). The whole-book plan is the Claude Doc
<https://claude.ai/artifact/WVUs9fgD7XHcsrgyKfGh9u>; its section outline is the
contract for what each chapter contains. Worked examples are catalogued in
`docs/notes/SI2_EXAMPLES.md` (E1, E2, ...). Primary sources are in
`/Users/user/Mathilda_dev/research/SI-II/` (outside the repo, copyrighted:
never copy a PDF into the repo).

## House style (from SI I)

`STYLE.md` is the full guide to writing in Bronstein's style, from a close study of SI I,
with a 24-rule checklist (its section 7). Apply it paragraph by paragraph to every chapter.
In brief:
- a one-paragraph opener: "We describe in this chapter …", ending "Throughout this chapter, …";
- the authorial "we", "Then," after a Let-clause, never a sentence-initial "So";
- no slogans, timings, internal function names or implementation remarks in the body;
- the derivation before an algorithm box and a worked example right after it;
- examples computed by hand, ending "Thus, …", then the transcript and at most three
  sentences of walk-through;
- sources in theorem headers, `\begin{theorem}[{\cite[loc]{key}}]` (note the braces).


- Each chapter opens with an unnumbered introduction, before §c.1.
- Definitions, theorems, lemmas, corollaries and examples share one counter,
  numbered per section (Theorem 3.2.1). This departs from SI I, which numbers each
  kind separately; the shared counter is deliberate. Use the environments in `si2.sty`. Proofs
  use `proof` and end with the box.
- Algorithms are named, not numbered:
  `\begin{sialgorithm}{HermiteReduce}{A, D}{Given ..., return ...}` with a
  `(* Given ..., return ... *)` contract, then pseudocode in `tabbing`: `\\`
  between lines, `\>` to indent, `\kw{if}`, `$\gets$`, `\kw{return}`. Call
  another algorithm with `\call{Name}{args}`.
- The voice is SI I's: terse and definitional, results before discussion, and a
  worked example straight after each algorithm. The prose is original. SI I is
  a model of style, never a source of text, so do not paraphrase it closely.
- Notation follows SI I: `'` for the derivation, `\nu_p` for the order at p, the
  canonical representation. New symbols follow the plan's notation table
  (F(x, y), C, K(C), K_0, places \mathfrak{p}, \nu_\mathfrak{p}, e_\mathfrak{p},
  div f, Res_\mathfrak{p}, g, integral basis w_1..w_n, R(Z), \delta_\alpha, J(C),
  L_p(T), RootSum).
- Each chapter ends with `\begin{exercises} ... \end{exercises}`, where each item
  is `\exercise[20]{\rec\chk} text`. Ratings follow TAOCP, 00–50. The marks are
  `\rec` (recommended), `\Mmark` (more mathematics), `\HMmark` (mathematics outside
  the book) and `\chk` (Mathilda can check it). After the exercises comes
  `\bibnotes` with the bibliographic notes. Inline citations are `\cite{key}`.
- Index concept terms by hand at their defining mention:
  `\index{topic!subtopic}`.
  People are indexed too, as `\index{Surname, Given names}` (names as in the
  bib files; a sort key for accents, `\index{Gunther@G\"unther, Siegmund}`): at the
  first prose mention in each section, not where the name is only part of a
  method's name (Hermite reduction, Riemann--Roch), and not inside the exercises,
  which the chapter docs carry as raw LaTeX. Algorithms index themselves through `sialgorithm`.
  Mathilda builtins are written `\B{Integrate}`.
- `\todo{...}` marks a known gap: a missing source, an unverified claim, or a
  blocked deficiency such as R4-A02. Never invent a fact, date, page number or
  quotation to avoid a `\todo`.

## Verified Mathilda sessions (non-negotiable)

Nothing printed as `Out[...]` is typed by hand. The inputs go in
`si2/examples/chNN/<name>.m`, one expression per line; `#` lines are comments,
and one file is one session. Their output comes only from
`make examples` (`../book/tools/build_examples.py --root si2`). The output is
included with `\mtranscript{chNN/<name>}`, and the prose walks through it. The
Trager internals load with `LoadModule["trager/Trager.m"]`, and their functions
live in ``Trager`Private` ``.

## Building

- `make pdf` builds the whole book (SI2.pdf).
- `make check-ch02` builds one chapter alone as check-ch02.pdf, so chapters can
  be built concurrently.
- `make todo` lists the `\todo` markers.
- Each chapter has its own bibliography file, `bib/chNN.bib`. Before adding a
  key, check the other files for it and reuse it. Key format: `trager1984`,
  `bronstein2005si1`, `rosenlicht1968`.

## Chapter docs (editable mirrors of the .tex)

Each chapter is mirrored as a Claude Doc. `sync/docs.json` gives each doc's link
and its tab and body ids. The .tex stays the source of truth, and
`tools/docsync.py` moves edits between the two:

1. `docsync.py push chNN` writes `sync/chNN.md` and `sync/chNN.manifest.json`.
   Each paragraph, heading, display formula, list or raw environment becomes
   one doc block.
2. The `.md` is uploaded as an asset of the doc, recorded as a blob, and becomes
   the tab's body (a new prose node `"as":"markdown"` from the blob), so nothing
   is retyped.
3. The tab's Markdown export goes through `docsync.py record chNN <export>` and
   becomes the base.
4. To bring the author's doc edits back, export the tab again and run
   `docsync.py pull chNN <export>`. This diffs the doc against the base block by
   block, turns each changed block back into LaTeX, applies it to the current
   .tex as a uniquely located hunk (a missing hunk is reported as a conflict),
   then pushes and records again. Rebuild with `make check-chNN` afterwards.

What the doc shows:
- Inline math appears as code spans (`` `$\nu_p(f)$` ``), because Docs have no
  inline math.
- Display math is a ```latex block.
- Algorithms, tables, exercises and other environments are raw LaTeX in
  ```text blocks.
- Transcripts are read-only: edit the `.m` file instead.
- `\index`, `\label` and comments are hidden and re-attached on pull.
- Theorem titles are edited in the .tex.

Pull before any tex-side edit, then push and re-upload, because a re-upload
replaces the tab and detaches comments anchored in it.
