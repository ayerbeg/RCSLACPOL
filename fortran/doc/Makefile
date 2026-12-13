# Build the documentation of the Fortran package:  make   (pdflatex twice; TeX Live)
DOC = rcslacpol_fortran
LATEX = pdflatex -interaction=nonstopmode -halt-on-error

$(DOC).pdf: $(DOC).tex rcslacpol-fortran.sty
	$(LATEX) $(DOC) > build.log
	$(LATEX) $(DOC) >> build.log
	@grep -E "undefined|Overfull|multiply defined" $(DOC).log || echo "no undefined references, no overfull boxes"
