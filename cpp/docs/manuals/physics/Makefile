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

# Regenerate the computed figures (needs the built library and program and ROOT):  make figures
# The two nuclear-target runs take about 5 min each; the model tables about 1 s.
EXE ?= ../../../../build/rcslacpol_cpp
LIB ?= ../../../../build/librcslacpol.a
CXX ?= g++
figures:
	cd figures && $(EXE) res_eg1b.toml --force && $(EXE) dis_e155.toml --force \
	  && $(EXE) res_eg1b_nd3.toml --force && $(EXE) dis_e142_he3.toml --force \
	  && root -l -b -q make_figures.C
	cd figures && $(CXX) -std=c++17 -O2 -I../../../../include model_tables.cpp $(LIB) -o model_tables.exe \
	  && ./model_tables.exe ../../../../data && root -l -b -q make_model_figures.C

clean:
	mkdir -p aux_old && for f in $(DOC).aux $(DOC).bbl $(DOC).blg $(DOC).log $(DOC).out $(DOC).toc build.log; do [ -f $$f ] && mv $$f aux_old/ || true; done

.PHONY: clean figures
