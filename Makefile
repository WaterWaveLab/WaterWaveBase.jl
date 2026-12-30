# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@WaterWaveLab:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index tutorial-shoaling tutorial-regime tutorial-solver tutorial-precision tutorial-breaking surface waves models units solver adjoint precision breaking problems domains fields interface operators
.NOTPARALLEL:
.PHONY: docs check measure figures tutorials
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	for f in docs/examples/tut_*.jl; do $(JULIA) --startup-file=no --project=. "$$f" || exit 1; done
measure:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
	$(MAKE) figures
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(PYTHON) -B docs/plots/draw_tutorials.py
