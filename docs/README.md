<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Building the WaterWaveBase.jl manual and web pages

Both the PDF manual (`manual.pdf`) and the searchable HTML and plain-text web pages are generated from one shared source using `WaterWaveDocs`.

## Requirements

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this repository or export `TOOL` with its absolute path. Follow the tool versions in the `WaterWaveDocs` README (GNU Make, Julia 1.10 or later, Documenter 1.20.0, Pandoc 3.7.0.2 and Typst 0.15.1). Regenerating the CSV data and SVG figures with `make measure` or `make figures` additionally requires Python 3 with NumPy and Matplotlib.

## Build and check the book and pages

From the `WaterWaveBase` root directory, prepare `WaterWaveDocs` once and build the documentation (the solver example in `solver.md` also requires `WaterWaveTestSuite` to be available in `@WaterWaveLab` or beside this folder):

```sh
julia --startup-file=no --project="${TOOL:-../WaterWaveDocs}" -e 'using Pkg; Pkg.instantiate(; allow_autoprecomp=false)'
make docs
make check
```

## Run tutorials and regenerate measurements

Run all five progressive tutorials, including the [animated breaking tutorial](src/tutorial-breaking.md), with this command.

```sh
make tutorials
```

Recompute `docs/numbers.json`, all CSV datasets under `docs/data/` and all SVG figures and looping GIFs under `docs/figures/` with the following command.

```sh
make measure
```
