# Build the translation guide:  make            (pdflatex x3 + bibtex; latexmk is not required)
#                         make clean      (move auxiliary files to ./aux_old)
# The common style and bibliography are found through TEXINPUTS/BIBINPUTS; to run
# pdflatex by hand:  TEXINPUTS=.:../common: BIBINPUTS=../common: pdflatex <name>
DOC = translation_guide
SRC = $(DOC).tex $(wildcard ch*.tex app*.tex) ../common/rcslacpol-doc.sty ../common/references.bib
ENV = TEXINPUTS=.:../common: BIBINPUTS=../common:
LATEX = $(ENV) pdflatex -interaction=nonstopmode -halt-on-error

$(DOC).pdf: $(SRC)
	$(LATEX) $(DOC) > build.log
	$(ENV) bibtex $(DOC) >> build.log
	$(LATEX) $(DOC) >> build.log
	$(LATEX) $(DOC) >> build.log
	@grep -E "undefined|Overfull|multiply defined" $(DOC).log || echo "no undefined references, no overfull boxes"

clean:
	mkdir -p aux_old && for f in $(DOC).aux $(DOC).bbl $(DOC).blg $(DOC).log $(DOC).out $(DOC).toc build.log; do [ -f $$f ] && mv $$f aux_old/ || true; done

.PHONY: clean
