SOURCES := main.tex references.tex $(wildcard sections/*.tex) ../figures/parallel-ring.png ../figures/cylinder-packings.png
TECTONIC ?=
PANDOC ?= pandoc

.PHONY: pdf markdown check

pdf: main.pdf

main.pdf: $(SOURCES)
ifneq ($(strip $(TECTONIC)),)
	$(TECTONIC) --keep-logs main.tex
else
	latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
endif

markdown: cylinder-packings.md

cylinder-packings.md: $(SOURCES) markdown.lua
	$(PANDOC) --from=latex --to=gfm-tex_math_gfm+tex_math_dollars --lua-filter=markdown.lua --output=$@ main.tex

check:
	$(MAKE) -B main.pdf
	@rg -ni 'undefined|multiply defined|Overfull|LaTeX Error' main.log; test $$? -eq 1
