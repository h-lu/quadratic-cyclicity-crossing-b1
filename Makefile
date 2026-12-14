.NOTPARALLEL:
.PHONY: all pdf check verify kit clean

PYTHON ?= python3
export PYTHONDONTWRITEBYTECODE := 1
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
export MKL_NUM_THREADS := 1
export TZ := UTC
export SOURCE_DATE_EPOCH := 1797292800
export FORCE_SOURCE_DATE := 1

all: pdf check

build:
	mkdir -p build

pdf: | build
	$(PYTHON) figures/transition.py
	latexmk -norc -pdf -file-line-error -halt-on-error -interaction=nonstopmode -outdir=build crossing.tex
	$(PYTHON) checks/check_pdf.py
	mkdir -p output/pdf
	cp build/crossing.pdf output/pdf/crossing.pdf

check: | build
	@set -e; for name in identities edge_identities transition_bounds witness right_witness edge_values flow; do \
	  echo "Running checks/$$name.py"; \
	  $(PYTHON) checks/$$name.py; \
	done > build/checks.txt
	@cat build/checks.txt

verify: all
	cmp checks/results.txt build/checks.txt

kit: verify
	$(PYTHON) checks/make_kit.py

# Only generated TeX and diagnostic intermediates are removed.
clean:
	rm -f build/graphics.tex build/transition.tex build/loss.tex build/crossing.aux build/crossing.fdb_latexmk \
	  build/crossing.fls build/crossing.log build/crossing.out \
	  build/crossing.pdf build/checks.txt
