# Writing Chapter 5 in Bronstein's style: a working guide

Source studied: M. Bronstein, *Symbolic Integration I: Transcendental Functions*,
2nd ed. (Springer 2005). I read the prefaces, Chapter 1 §§1.1–1.3, all of Chapter 2
(§§2.1–2.9 and its exercises), Chapter 3 §§3.1–3.2 and its exercises, Chapter 4
§§4.1–4.2, Chapter 5 §§5.1–5.4 and the opening of §5.5 and its exercises, and the
openings of Chapters 6, 8, 9 and 10. Page numbers below are the printed book pages
(PDF page = book page + 17). Every quotation is under 25 words. The model is the
*style*. Per `si2/CONTEXT.md`, never paraphrase SI I's text closely.

---

## 1. Chapter architecture

**Opening.** Every chapter opens with one short unnumbered paragraph, typically 6–15
printed lines, placed before §c.1. It nearly always starts with a "We *verb* in this
chapter" sentence:

- "We review in this chapter the basic algebraic structures and algorithms that will be used throughout this book." (p. 1)
- "We describe in this chapter algorithms for the integration of rational functions." (p. 35)
- "We develop in this chapter the algebraic machinery in which the integration algorithms can be presented and proved correct." (p. 75)
- "We introduce in this chapter the order function at an element, which will be our main tool…" (p. 107)
- Chapters 8, 9 and 10 open the same way ("We describe / present in this chapter …").

The opener does three things and stops:

1. It says what the chapter does.
2. It says in one sentence why it matters: "This case … is important because the algorithms for integrating more complicated functions are essentially generalizations…" (p. 35).
3. It fixes the standing hypotheses: "Throughout this chapter, let K be a field of characteristic 0, x an indeterminate over K…" (p. 35), or "From now on, and without further mention, all the fields in this book are of characteristic 0." (p. 129).

When the chapter is one long algorithm, the opener ends with a numbered plan. Chapter 6
has "The algorithm we present in this chapter proceeds as follows:" followed by five
one-line steps (p. 181).

Two exceptions. Chapter 2 adds a separate unnumbered "Introduction" section of about
one page of history: Newton, Leibniz, Bernoulli, Ostrogradsky, Hermite, Horowitz
(pp. 35–36). §5.5 opens with a paragraph of history ending "See Chap. IX of [61] for
the fascinating history of Liouville's Theorem in the 19th century." (p. 142). History
appears only at these entry points, never inside proofs or examples.

**Section openings.** Most sections open with one sentence of purpose, then the
standing hypotheses for that section:

- "We study in this section the problem of extending a given derivation to a larger ring or field." (p. 79)
- "We give in this section precise definitions of elementary functions…" (p. 129)
- "Throughout this section and the next one, let D be a unique factorization domain…" (p. 107)

"In this section" occurs about 30 times in the book. Some sections open straight with a
Definition instead, for example §4.2 Localizations (p. 110). A section that generalises
an earlier one opens by recalling it: "We have seen in Sect. 2.2 that the Hermite
reduction rewrites any rational function as the sum of…" (p. 138).

**Order inside a section.** The usual sequence is:

1. Motivation, 1–3 sentences.
2. Definition.
3. A short remark on the definition.
4. Lemma(s), each with proof.
5. Theorem, with proof.
6. A derivation in prose of the algorithm the theorem justifies.
7. The algorithm box.
8. An example that runs the box.
9. A paragraph on variants or cost.

For instance, §2.2 runs: derivation of the reduction step, then the box
HermiteReduce, then Example 2.2.1, then the quadratic variant, then a box, then
Example 2.2.2, then Mack's variant, then a box, then Example 2.2.3. Definitions are
usually followed at once by a one-line Example showing them in a small case
(Examples 1.1.1–1.1.14, Examples 3.1.1–3.1.3). Examples also show where a hypothesis
cannot be dropped: "which shows that the equality in (i) above does not always hold
if a is not irreducible." (p. 108).

**Section endings.** A section ends on the last example or a short remark. There is no
summary paragraph. When it points forward, it does so in one sentence: "A simpler form
for the logarithmic part will be obtained by the algorithm of Sect. 2.7." (p. 53).

**Exercises.** These come at the end of the chapter, under an unnumbered "Exercises"
heading.

- Chapter 2 has 8 exercises, Chapter 3 has 11, Chapter 4 has 4, and Chapter 5 has about 6.
- They come in three kinds:
  - Computations: "Compute ∫ … dx using the Hermite reduction and the Rothstein–Trager algorithm." (p. 72)
  - Proofs: "Show that…", "Prove that…"
  - Implementation: "Write procedures for the Hermite Reduction, the Lazard–Rioboo–Trager algorithm and the Rioboo algorithm using your favourite… system." (p. 73)
- Multi-part exercises use a), b), c).
- Some exercises have a title, "Exercise 3.1 (Logarithmic derivative identity)", or a source, "Exercise 2.5 ([66])".
- Hints are parenthetical: "(Hint: use Exercise 1.15)" (p. 105).
- Some exercises ask the reader to probe a known pitfall: "What happens if the subresultants are not made primitive before evaluating them?" (p. 73).
- A short prose paragraph can sit between exercises to set up a group (before Exercise 3.7, p. 104).

**Bibliographic notes.** SI I has none. Citations stay in the text, and side credits
go in footnotes.

## 2. The voice

- **Person and tense.** The author is "we", used constantly: "we postpone the proof", "we recall", "we get", "we can assume". He writes in the present tense. The reader is addressed only as "the reader" ("The reader willing to accept the algorithm without proof can skip those sections…", p. X).
- **Sentence shape.** Sentences are medium length and chained with connectives rather than cut short. Typical forms:
  - "…, so …"
  - "…, hence …"
  - "…, which implies that …"
  - Sentences opening with "Thus," or "Hence,"
  - Sentences opening with "Conversely," (44 times in the book)
  - "Note that …"

  He never starts a sentence with "So". He uses "Then," with a comma after a "Let" clause.
- **Statements.** He states results in "Let … Then, …" form. Hypotheses come in the "Let" clause, and conclusions come as (i), (ii), (iii) in italics.
- **Motivation.** Motivation is short and functional. A result is usually introduced by a sentence that names the problem it solves: "The problem is thus to compute the residues of f without factoring D." (p. 47). A theorem is often introduced by a sentence that credits its source: "Trager [89] and Rothstein [83] independently proved the following theorem." (p. 47). After a theorem, one or two sentences say what it buys: "Part (iii) of Theorem 2.4.1 shows that the splitting field of R is the minimal algebraic extension…" (p. 47). He does not write slogans, aphorisms or rhetorical questions. The only questions are the formal research questions Q1 and Q2, introduced with "In order to have a complete and efficient algorithm, we have to answer the following questions:" (p. 38).
- **Deferred proofs.** These are stated plainly: "Since this theorem is a special case of results that will be proven in Chaps. 4 and 5, we delay its proof until then." (p. 47). Or: "Since Gröbner bases are beyond the scope of this book, we do not present a proof of his theorem here…" (p. 53).
- **Proofs.**
  - They start "Proof." and end with a box.
  - Steps are joined by "so", "hence", "Thus", "by Lemma 3.1.1", "by part (ii)".
  - Proofs with several conclusions are taken part by part: "(i) Let a ∈ R and c ∈ Const_D(R). Then, …" (p. 76).
  - Typical openings are "Suppose first that …", "Let … and suppose that …", and "we can assume without loss of generality that n ≤ m." (p. 108).
  - Trivial cases are dispatched in one sentence: "All the statements are trivial if either x or y is 0, so suppose that x ≠ 0 ≠ y." (p. 108).
  - A proof ends by restating what was shown: "which proves the theorem." (p. 56), "so D* is a derivation on R/I." (p. 78).
  - Routine parts are delegated: "(v) is left as Exercise 3.1 at the end of this chapter." (p. 77).
  - Lengths range from 3 lines to a full page (Theorem 2.5.1, pp. 49–50).
- **Back-references.** These are bare and frequent: "by Lemma 3.2.1", "by Theorem 1.4.1", "by (1.11)", "see Sect. 2.7", "Chap. 9", "(Exercise 2.7)". There is no "recall that in Section 3 we proved …" padding.
- **Caveats and remarks.** These are brief, in the first person plural, and inline: "We remark that it is possible to perform all the variants of Hermite's reduction over a UFD rather than a field…" (p. 43), "One should be careful that our definition of monomial in Chap. 3 does not require…" (p. 131).

## 3. Algorithms

**Box format.** Each algorithm is set in a ruled box (see p. 44):

```
HermiteReduce(A, D)          (* Hermite Reduction - Mack's linear version *)

  (* Given a field K and A, D ∈ K[x] with D nonzero and coprime with A,
     return g, h ∈ K(x) such that A/D = dg/dx + h and h has a squarefree
     denominator. *)
  g ← 0
  D⁻ ← gcd(D, dD/dx)
  while deg(D⁻) > 0 do
      ...
      (B, C) ← ExtendedEuclidean(-D* dD⁻/dx / D⁻, D⁻*, A)
      A ← C - dB/dx D*/D⁻*                               (* new numerator *)
  return(g, A/D*)
```

- The name is in bold CamelCase, followed by its arguments.
- A short title comment sits on the header line. When several versions of one name exist, it says which: "original version", "quadratic version", "Mack's linear version". The same name is reused for each variant.
- The contract is always "(* Given …, return … *)". It states the ground structure ("a field K of characteristic 0"), every hypothesis on the inputs, and the exact output specification.
- Keywords are bold: `for … to … step … do`, `while … do`, `if … then … else`, `such that` (in loop headers), `return(...)`, `error "..."` (pp. 13, 41, 51).
- Assignment uses ←. Multiple assignments share a line, separated by commas.
- Other algorithms are called by their bold names (`SquareFree`, `ExtendedEuclidean`, `PolyDivide`, `SubResultant`, `factor`).
- Right-aligned `(* … *)` comments assert invariants or flag exact divisions: "(* exact division *)", "(* a = bq + r *)", "(* r must be 0 *)".
- Boxes are 5–15 lines. A long algorithm is split into named sub-algorithms, and a driver box calls them. IntegrateRationalFunction is a 4-line driver (p. 52).

**Placement.** The box comes after its derivation: the prose or proof that shows why
each step is correct. It is followed immediately by "Example c.s.n." In Chapter 2, every
box is followed by an example. Variants are introduced with "We also mention the
following variant…" (p. 41).

**Running examples.** The same integrand is pushed through successive algorithms so they
can be compared:

- Example 2.2.1 is reused in 2.2.2, 2.2.3 and 2.3.1.
- Example 2.4.1 is reused in 2.5.1, 2.6.1 and §2.8.

Comparisons are stated in one closing sentence: "which is equivalent to the result
obtained from the Hermite reduction, but only 2 reduction steps were needed instead of
3." (p. 45).

**Complexity.** Complexity is discussed qualitatively or in O-notation, and only to
choose between variants:

- "the number of reduction steps in the worst case is 1 + 2 + ⋯ + (m − 1), which is O(m²)…" (p. 41)
- "While the complexity of this algorithm is very good for rational functions [45], it does not generalize as easily…" (p. 46)

He gives no timings and names no implementation in the body.

## 4. Worked examples

- They open with "Example 2.4.1. Consider f = …" or "Let k = Q(x) with D = d/dx, and let t be a monomial over k satisfying…" (p. 138), or "Here is HermiteReduce on …" (p. 40), or "Let us compute the integral of …" (p. 53). "Let" and "Consider" open about 50 of the 110 examples.
- **Everything is computed by hand.** Intermediate values are shown in one of two ways.
  - A table whose columns are the algorithm's variable names, one row per loop pass: `i V j A B C` in Example 2.2.1, `Q R δ T` in Example 1.2.1, and the subresultant PRS table in Example 2.5.1.
  - Numbered steps that mirror the lines of the box: "1. D⁻ = gcd(D, dD/dx) = x⁵ + 4x³ + 4x, 2. D* = …" (Example 2.2.3).
- No computer-algebra session appears anywhere.
- **Length.** Most examples are 5 to 25 printed lines. Results are displayed equations. Intermediate polynomials are displayed in full.
- **Ending.** An example ends with "Thus," or "so we have" and the final integral as a display. Often one comparison sentence follows: "which is the same integral that was obtained in example 2.4.1." (p. 54), or "Note that there exists an integral of f expressible without √−1, namely (2.2)." (p. 38).
- **Negative examples.** Some examples show a method failing. Example 2.1.3 computes in Q(√−1) needlessly. The §2.8 example gets a wrong definite integral, ≈ −3.46 (pp. 59–61).

## 5. Notation and typography

- **Numbering.** Theorems, lemmas, definitions, examples and corollaries are numbered c.s.n. Each kind has its *own* counter in SI I: Lemma 2.8.1 and Theorem 2.8.1 both exist (pp. 60, 62), and so do Definition 1.1.1, Example 1.1.1 and Theorem 1.1.1. Equations are numbered (c.n) per chapter, and only when referenced later. Figures are numbered "Fig. 2.1".
- **Theorem headers.** These carry the name and the source in parentheses: "Theorem 1.1.10 (Weak Nullstellensatz, [92] §16.5)", "Theorem 2.4.1 ([83, 89])", "Theorem 5.5.3 (Liouville's Theorem — Strong version)". A classical result is stated with its citation in the header and no proof (Theorems 1.1.2, 1.1.4, 1.1.6).
- **Defined terms.** These are in italics at their defining occurrence, inside or outside a Definition: "a_i is called the *residue of f at x = a_i*" (p. 47). Theorem statements are in italics.
- **Fields and derivations.** SI I writes D or ′ for the derivation, (K, D) for a differential field, Const_D(K), and k(t) with "t a monomial over k". It also uses ν_p for the order at p, deg, lc, pp, gcd, resultant_x and "the canonical representation (f_p, f_s, f_n)". SI II uses ′ per CONTEXT.md.
- **Citations in text.** Numeric brackets, sometimes with a locator: "[54] Chap. V §6, [92] §5.4", "([75] Prop. 1.1)". Groups of references are given as lists: "[8, 9, 11, 14, 29, 73, 74, 76, 91]".
- **Footnotes.** He uses about one per chapter, for credits and side remarks that would interrupt the argument:
  - "Although he did not publish it, Trager programmed this algorithm in his axiom implementation…" (p. 49)
  - "This requirement, which was overlooked in the original publication of Theorem 2.5.1, has been pointed out by Mulders [66]…" (p. 51)
- **Unnumbered subheadings.** These are rare and functional: "Recognizing Derivatives" and "Recognizing Logarithmic Derivatives" in §2.9, and run-in "Primitive case:" and "Hyperexponential case:" inside a proof (p. 132).
- **Spelling.** SI I is American ("factorization", "generalize"). SI II's chapters are consistently British; keep British for consistency.

## 6. Things Bronstein does not do

- No history inside proofs, examples or algorithm discussion. History appears only in a chapter or section opener (Ch. 2 Introduction, §5.5), with citations.
- No timings, benchmarks, implementation names, internal function names or bug stories in the body. An implementation credit goes in a footnote (p. 49).
- No rhetorical hooks, aphorisms, or one-line paragraphs that "land" a point. There is no "This is the bridge from X to Y", and no "The answer is that …".
- No sentence-initial "So"; he writes "…, so …" or "Thus, …". No sentence fragments ("Second, the parameters.").
- No meta-commentary on how other books present the material. Other works are cited for results, not critiqued for presentation.
- No long chapter introductions. Even Chapter 5, the heart of the book, has a 7-line opener.
- No summary or "In this section we have shown" closings.
- He does use "We now turn to …" occasionally ("We now turn to algebraic extensions of differential fields.", p. 82), so it is not forbidden. It is a single transition sentence, not a paragraph.
- No colon-subtitled or question-style section titles. Titles are noun phrases naming a concept or algorithm: "The Hermite Reduction", "Rioboo's Algorithm for Real Rational Functions", "The Normal Part of the Denominator".

## 7. Checklist (apply paragraph by paragraph)

1. The chapter opener is a single paragraph of at most about 15 lines. It begins "We *describe / develop / introduce / present* in this chapter …". It ends by fixing the standing hypotheses ("Throughout this chapter, let …"). Add a numbered plan only if the chapter is one algorithm.
2. Each section's first sentence says what the section does ("We … in this section …") or recalls the earlier result it generalises. Section-wide hypotheses come next.
3. The section title is a noun phrase naming the concept or algorithm. No colon subtitles, no "and Where It Stops".
4. The author is "we". A page with no "we" is suspect; SI I averages about one "we" per 100–150 words.
5. No sentence starts with "So". Use ", so", "Thus,", "Hence,", "Therefore," or "which implies that".
6. No sentence fragments and no slogans. Delete any sentence whose only job is to sound conclusive ("This is the bridge…", "Almost every … needs no … at all.").
7. A result is stated as "Let … Then, (i) … (ii) …", with all hypotheses in the statement.
8. A cited result carries its source in the theorem header, `\begin{theorem}[name, \cite[loc]{key}]`, not in a following "This is \cite{…}." sentence.
9. A theorem is preceded by at most about 3 sentences of motivation, ideally one that names the problem it solves. It is followed by at most about 3 sentences on what it gives.
10. Every proof states its strategy in the first clause ("We proceed by induction on m = …", "Suppose first that …"). It handles parts (i), (ii) in order and ends by restating the conclusion. Deferred or omitted proofs say why, in one sentence, with a pointer.
11. Back-references are bare: "by Lemma 5.2.1", "(Exercise 5.4)", "see Section 4.3". No "as we saw earlier in this chapter".
12. Every algorithm box has `(* Given …, return … *)` with the ground field, every input hypothesis and the exact output specification. Bold calls to other boxes, ← for assignment, right-aligned `(* … *)` for invariants and exact divisions. At most about 15 lines; split into sub-algorithms beyond that.
13. The derivation or correctness argument comes before the box, and an example comes immediately after it.
14. Reuse one running integrand across the algorithms of a section or chapter, and close each later example with a one-sentence comparison to the earlier one.
15. The worked example shows the intermediate values by hand: a table with the algorithm's variable names, or numbered steps mirroring the box lines. It ends with "Thus," and the final displayed integral.
16. A Mathilda transcript (mandatory in SI II) comes *after* the hand computation, followed by at most about 3 sentences of walk-through. Cite `In[n]` only where a value is not already in the hand computation.
17. Complexity appears only as O-bounds or qualitative comparisons used to choose a variant. No wall-clock timings, kernel names, file names or library names in the body.
18. No bug narratives ("a routine that … produced …"). State the correct rule. If the pitfall is instructive, make it an exercise ("What happens if …?").
19. History and attribution beyond a one-clause credit go to the opener, a footnote or `\bibnotes`. Keep them out of proofs and examples.
20. A defined term is italicised (`\emph`) at its definition and indexed there. A Definition is followed soon by a small Example.
21. Use an example to show that a hypothesis cannot be dropped ("which shows that … does not hold if …").
22. Use `\paragraph{}` run-in headings sparingly: at most about one per section, for genuinely separate sub-problems or cases.
23. The section ends on its last example or remark. No closing summary. A forward pointer is one sentence at most.
24. Exercises mix computations ("Compute ∫ … using …"), proofs ("Show that …"), one implementation exercise, and one probe of a pitfall. Multi-part exercises use a), b). Hints are parenthetical. Credit the source in the exercise's title.

---

## 8. Where the existing chapters depart from Bronstein

These are measured on `si2/chapters/ch02.tex`, `ch03.tex` and `ch04.tex` against SI I's
Chapters 2, 3 and 5. Counts are rough, from grep.

### 8.1 Deliberate departures (per CONTEXT.md), to keep

| Departure | Where | Status |
|---|---|---|
| Verified Mathilda sessions (`\mtranscript`) with prose walk-through | all chapters, e.g. ch04:142–147, ch02:241–264 | Deliberate and non-negotiable. SI I has no sessions. |
| Rated TAOCP-style exercises with `\rec \Mmark \HMmark \chk` | ch04:923–987 | Deliberate |
| `\bibnotes` section after the exercises; history moved there | ch04:990–1028, ch02:940–973 | Deliberate. SI I has no notes and keeps history in openers and footnotes. |
| One shared counter for theorem, lemma, definition and example | si2.sty:25–31 | Deliberate, but CONTEXT.md calls it "House style (from SI I)", which is inaccurate. SI I numbers each kind separately (Lemma 2.8.1 and Theorem 2.8.1 both exist, pp. 60, 62). Harmless; keep it. |
| `'` for the derivation instead of D | throughout | Deliberate (CONTEXT notation) |
| British spelling | throughout | Consistent house practice. Keep. |
| `\todo` markers for unverified citations | ch04:79, 758, 999 | Deliberate |
| Personal names indexed, `\B{}` builtins | throughout | Deliberate |

### 8.2 Drift worth avoiding in Chapter 5

**(a) Chapter openers are 2–3× SI I's length and lack the "We … in this chapter"
frame.**

- ch04:10–31 is three paragraphs. It opens with a mathematical claim, and the second paragraph argues a thesis: "What is not classical is the computational point of view. A place is not a point of a curve but a branch through one…" (ch04:23–24).
- ch02:5–52 is about 48 source lines. It includes a bullet roadmap, a slogan ("the one part of symbolic integration that is finished", ch02:5–6; "The answer is that every algorithm survives…", ch02:22–23), and a paragraph about Mathilda contexts (ch02:49–52).
- ch03:10–48 is built on "Four needs recur. First, … Second, the parameters. Third, … Fourth, …" (ch03:16, 25).

For Chapter 5, write one paragraph. Start with "We describe in this chapter …", then a "Throughout this chapter" sentence. If needed, add a 4–6 step numbered plan, as in SI I Chapter 6.

**(b) The authorial "we" has nearly vanished, and the connective texture has changed.**

| Measure | SI I Ch. 2 / 3 / 5 | ch02 / ch03 / ch04 |
|---|---|---|
| "we" / "We" | 116, 53, 53 | 5, 14, 10 |
| Sentence-initial "So" | 0, 0, 0 | 2, 13, 14 |
| "Then," | 12, 34, 11 | 0 in all three |
| "which implies that" | 3, 4, 6 | 0 in all three |

The ch04 "we" count is about 1 per 670 words, against about 1 per 120 in SI I. Examples
of sentence-initial "So": ch04:262, 276, 281, 353, 375. The new chapters read as
impersonal assertion ("The zero test is exact.", ch04:59; "The degree is read from the
matrix.", ch04:633). Restore "we", "Then,", "Thus," and "Hence,", and replace
sentence-initial "So".

**(c) Aphorisms and hooks.** Examples:

- "Almost every fibre needs no Puiseux series at all." (ch04:245)
- "Its consequences for this book are few but essential." (ch04:579)
- "This is the bridge from integration to arithmetic." (ch04:852)
- "What remains after the logarithmic part is subtracted has no residues. One more fact then decides elementarity." (ch04:865–866)

SI I never writes like this. Replace each with a functional sentence that names the
problem the next result solves.

**(d) Implementation detail, timings and internal names in the body.** This is the
largest drift, and it is not covered by the session mandate.

- ch03:211–221: FLINT `fq_nmod`, "1.9 s with it and 93 s with generic routines".
- ch03:517–520: "took 10 s by the Euclidean algorithm. The method of this section took 0.01 s".
- ch03:1032–1037: `FieldRowReduce`, "LU elimination took 13.2 s and the fraction-free routine 1.5 s".
- ch03:1079–1081: "more than 160 s … 0.5 s".
- ch02:625 "in a few milliseconds"; ch02:652 "over 600 s".
- ch03:773 `hnfModDet`.
- ch03:800 "We use the first index because Mathilda's kernel does."
- ch04:268–271 "Mathilda does not factor F(a,y)"; ch04:472; ch04:1017 `ac_puiseux.c`.
- ch02:371 "Mathilda's radical engine"; ch02:95 "The version that Mathilda uses by default".

SI I gives cost only as O-bounds or comparative remarks, and implementation credits only
in a footnote (p. 49). For Chapter 5:

- Express cost as O-bounds, or as "avoids an algebraic extension" or "avoids computing in K(α)".
- Move "what Mathilda does" into the transcript walk-through, one sentence at most, or into `\bibnotes`.
- Drop wall-clock numbers entirely.

**(e) Bug history in the body.** ch03:269–273: "A routine that formed the common
denominator of a derivation over a number field this way produced a denominator that was
not squarefree…". The project's own memory rule is that SI II states the final state
only, with no bug history. Turn such material into a statement of the correct rule and
an exercise.

**(f) Long attribution discussions in the body.** ch02:174–187 spends 14 lines on the two
readings of "the remainder of degree n" in Lazard–Rioboo, Mulders's indexing, Axiom 2.0
and the four remedies. SI I handles the same point with a two-line footnote (p. 51) and
an exercise (Exercise 2.5). ch02:112–119 comments on how SI I itself presents the
material ("whose complexity SI I calls very good… leaves Mack's linear version to its
Exercise 5.2"). Put such material in `\bibnotes` or a footnote.

**(g) Citation placed after the theorem instead of in its header.** ch04 writes "This is
\cite[…]{…}." twelve times. Examples: ch04:203 after the fundamental equality, ch04:578
after Riemann–Roch, ch04:621, and ch04:775 after the residue theorem. SI I writes
"Theorem 1.1.9 ([54] Chap. VII §2, [92] §10.1)." and moves on. ch02 is closer to SI I
("[Rothstein, Trager; SI I, Theorem 2.4.1]", ch02:131). Use the header form in
Chapter 5.

**(h) Section titles with colons or rhetoric.** Examples:

- ch02:276 "Hermite on a Curve: What Replaces the Squarefree Factorisation"
- ch02:659 "Rioboo's Real Form, and Where It Stops on a Curve"
- ch02:760 "The New Obstruction: Torsion"
- the chapter title, ch02:3 "Rational Functions, and What Carries Over"

ch03 and ch04 titles are fine ("Places and Valuations", "Inverses by the Adjugate").
Chapter 5 should follow ch04.

**(i) Example layout is inconsistent between chapters.**

- ch02 puts the transcript *inside* the example. The hand computation is then replaced by a narration of session inputs, with `In[n]` citations in nearly every clause (ch02:243–264: eleven `In[...]` references in 22 lines; also ch02:619–636).
- ch04's pattern is much closer to SI I. The example is computed by hand inside `example`, the transcript follows, and then comes a 1–3 sentence `\noindent` walk-through. Examples: ch04:367–379 then 287–292 (Duval: every algorithm variable q, m, ℓ, Φ, u, v, ξ, μ, β, G shown), and ch04:441–449 then 484–490.

Follow ch04. Add what neither chapter does yet:

- a table or numbered steps keyed to the algorithm's variables;
- an ending of the form "Thus, ∫ … = …";
- a running integrand reused across the chapter's algorithms. ch04 partly does this with y² = x³ + 1 across `ch4:ex:ellcurve`, `ch4:ex:ideal`, `ch4:ex:residues` and `ch4:ex:liouville`, which is good.

**(j) Algorithm justification follows the box rather than preceding it.** ch04:330–349
gives the box, ch04:351–365 explains why the substitution works, and only then comes
the example. SI I derives the step first (§2.2, pp. 39–40), then gives the box, then
the example. In Chapter 5, put the correctness argument (or the theorem it rests on)
before the box, so the box is followed immediately by its example.

**(k) Run-in `\paragraph{}` used as the main structuring device.** ch04 uses 9 of them
(for example 70, 88, 232, 244, 294, 451, 602, 713, 742), and ch03 uses 8. SI I uses
unnumbered subheads in only a few places (§2.9, §5.1). If a section needs four
`\paragraph`s, it probably wants to be two sections, or its paragraphs want opening
sentences instead.

**(l) Odd result labels.** ch03:549 "[Lemma A]" and ch03:1048 "[Lemma F]"
print as "Lemma 3.3.2 (Lemma A)". SI I gives titles only to named results (Weak
Nullstellensatz, Liouville's Theorem). Use a descriptive name or none.

**(m) Proof endings.** Several ch04 proofs stop on a construction or a citation without
restating the conclusion. For example, ch04:827–829 ends "…replace the v_i by u_j = …
and the c_i by β_j/N." SI I closes with the claim ("which proves the theorem"). This is
minor, but cheap to fix.

**(n) Footnotes are unused.** Material that SI I would footnote (credits, side remarks,
"Trager implemented this without publishing") sits in the body: ch02:158 and ch02:180.
CONTEXT.md does not forbid footnotes. A footnote is the SI I-faithful place for a one-line
credit that is not history.

### 8.3 What the existing chapters do well (keep in Chapter 5)

- Definitions are crisp, with italicised and indexed terms (ch04:37–46, 159–174).
- Small examples follow definitions closely (ch04:132–140, right after the derivation theorem).
- Proofs are Bronstein-like where they are written out in full. ch04:423–439 works through cases, cites results by number, and ends with the conclusion.
- Back-references to SI I are bare and precise: "SI I, Theorem 3.2.3" (ch04:112), "SI I, Lemma 3.3.2" (ch04:116).
- The enumerated algorithm outline at the end of §4.6 (ch04:887–898) is in the spirit of SI I §5.2 and the Chapter 6 opener.
- Algorithm boxes follow the format, with contract, `\kw`, `\call` and `(* … *)` comments (ch04:330–349, ch02:100–110). One small gap: the `sialgorithm` macro has no slot for SI I's header-line title comment ("(* Hermite Reduction — quadratic version *)"). ch02:190 works around this by putting "Lazard–Rioboo–Trager." at the start of the contract, which is acceptable.
