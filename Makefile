# Build every mark scheme PDF and run every verification script.
#   make              all years
#   make YEAR=1987    one year
#   make verify       verification scripts only
#   make clean        remove LaTeX auxiliary files
YEAR ?= [12][09][0-9][0-9]
TEX  := $(wildcard $(YEAR)/*-MS.tex)
PDF  := $(TEX:.tex=.pdf)
PY   := $(wildcard $(YEAR)/verify/verify_*.py)

.PHONY: all pdf verify clean
all: verify pdf

pdf: $(PDF)

%.pdf: %.tex tex/stepms.sty
	cd $(dir $<) && latexmk -pdf -interaction=nonstopmode -halt-on-error $(notdir $<)

verify:
	@set -e; for f in $(PY); do echo "== $$f"; python3 $$f; done

clean:
	for d in $(dir $(TEX)); do (cd $$d && latexmk -c); done
