# Makefile for "Symbolic Integration II".
#
#   make pdf       regenerate the verified Mathilda transcripts, then build SI2.pdf
#   make examples  run every si2/examples/**/*.m through ../Mathilda
#   make todo      list the \todo markers left in the chapters
#   make clean     remove LaTeX build artefacts
#
# Transcripts are produced by ../book/tools/build_examples.py --root si2, the
# same driver the Mathilda book uses, so no Out[] is ever typed by hand.

DOC      := SI2
PYTHON   := python3
MATHILDA := ../Mathilda
LATEXMK  := latexmk
EXAMPLES := $(shell find examples -name '*.m' 2>/dev/null)
SOURCES  := $(shell find chapters frontmatter backmatter bib -name '*.tex' -o -name '*.bib' 2>/dev/null)

.PHONY: all pdf examples todo clean

all: pdf

$(MATHILDA):
	$(MAKE) -C .. -j

examples: | $(MATHILDA)
	$(PYTHON) ../book/tools/build_examples.py --root si2

generated/.examples.stamp: $(EXAMPLES) ../book/tools/build_examples.py | $(MATHILDA)
	$(PYTHON) ../book/tools/build_examples.py --root si2
	@mkdir -p generated && touch $@

# The Colophon names the Mathilda that produced the transcripts: its $$Version,
# written as \sitwoversion whenever the binary changes.
generated/version.tex: $(MATHILDA) tools/version.m
	@mkdir -p generated
	$(MATHILDA) -file tools/version.m > $@

pdf: generated/.examples.stamp generated/version.tex $(SOURCES) si2.sty
	$(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error $(DOC).tex

# Build one chapter alone (\includeonly) under its own jobname, so chapters can be
# checked concurrently: `make check-ch02` -> check-ch02.pdf.  Index entries are
# dropped in these builds: memoir writes them into each chapter's .aux tagged
# with the jobname, and a build under another jobname stops on them.
check-ch%: generated/version.tex | $(MATHILDA)
	$(PYTHON) ../book/tools/build_examples.py --root si2 ch$*
	$(LATEXMK) -pdf -jobname=check-ch$* -interaction=nonstopmode -halt-on-error \
	  -usepretex='\includeonly{chapters/ch$*}\AtBeginDocument{\renewcommand{\index}[2][]{}}' $(DOC).tex

todo:
	@grep -n '\\todo{' chapters/*.tex || echo "no TODO markers"

clean:
	$(LATEXMK) -c $(DOC).tex
