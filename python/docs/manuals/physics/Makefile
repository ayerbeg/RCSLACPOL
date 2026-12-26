# Build the physics manual:    make            (pdflatex x3 + bibtex; latexmk is not required)
#                         make clean      (move auxiliary files to ./aux_old)
# The common style and bibliography are found through TEXINPUTS/BIBINPUTS; to run
# pdflatex by hand:  TEXINPUTS=.:../common: BIBINPUTS=../common: pdflatex <name>
DOC = physics_manual
SRC = $(DOC).tex $(wildcard ch*.tex app*.tex) ../common/rcslacpol-doc.sty ../common/references.bib
ENV = TEXINPUTS=.:../common: BIBINPUTS=../common:
LATEX = $(ENV) pdflatex -interaction=nonstopmode -halt-on-error

$(DOC).pdf: $(SRC)
	$(LATEX) $(DOC) > build.log
	$(ENV) bibtex $(DOC) >> build.log
	$(LATEX) $(DOC) >> build.log
	$(LATEX) $(DOC) >> build.log
	@grep -E "undefined|Overfull|multiply defined" $(DOC).log || echo "no undefined references, no overfull boxes"

# Regenerate the computed figures (about two and a half hours on an idle machine, most of it
# the two nuclear-target runs; needs matplotlib):  make figures.  The package folder (python/)
# is put on the Python path.
PY ?= python3
RUN = PYTHONPATH=$(abspath ../../..) $(PY) -m rcslacpol
figures:
	cd figures && $(RUN) res_eg1b.toml --force && $(RUN) dis_e155.toml --force \
	  && $(RUN) res_eg1b_nd3.toml --force && $(RUN) dis_e142_he3.toml --force \
	  && $(PY) make_figures.py && $(PY) model_figures.py

clean:
	mkdir -p aux_old && for f in $(DOC).aux $(DOC).bbl $(DOC).blg $(DOC).log $(DOC).out $(DOC).toc build.log; do [ -f $$f ] && mv $$f aux_old/ || true; done

.PHONY: clean figures
