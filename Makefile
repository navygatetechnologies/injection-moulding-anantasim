PDF := build/main.pdf

# Prefer a TeX Live install when one sits next to an older system TeX (natbib's .bst files).
TEXLIVE_BIN := $(firstword $(wildcard /usr/local/texlive/*/bin/x86_64-linux))
ifneq ($(TEXLIVE_BIN),)
export PATH := $(TEXLIVE_BIN):$(PATH)
endif

.PHONY: all clean figures

all: $(PDF)

$(PDF): main.tex refs.bib $(wildcard chapters/*.tex) $(wildcard figures/*)
	latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex

# Figures are rebuilt from the case files by the scripts in scripts/ (see README.md).
figures:
	cd scripts && python3 make_figures.py

clean:
	latexmk -C -outdir=build main.tex
	rm -rf build
