<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification and validation of WaterWaveBase.jl

WaterWaveBase.jl provides shared conventions, linear dispersion laws, regime guards, solver interfaces, symmetry and operator contracts, optimal binomial checkpointing and mixed-precision escalation policies across WaterWaveLab. Every mathematical claim and printed number is verified by automated tests against exact identities or high-precision independent references.

## Verification coverage

- **Linear dispersion and wavenumber inversion.** Angular frequency, phase speed, group speed and inverse wavenumber are checked against independent 1,024-bit central-difference and Newton calculations across `Float16`, `Float32`, `Float64` and `BigFloat`, including extreme capillary and deep-water exponents, zero-wavenumber limits, device-array broadcasts and zero-allocation checks (`test/dispersion.jl`, `test/wavenumber.jl`).
- **Wave regimes and sea checks.** Relative phase-speed errors of all five built-in models (shallow water, Korteweg–de Vries, Serre–Green–Naghdi, improved Serre–Green–Naghdi and deep water) are verified against 1,024-bit formulas, monotonicity proofs and Pierson–Moskowitz limiting peaks. Strict and warning decisions of `check_regime` are verified for scale, permutation and zero-mode invariance right on the exact `1/40` and `1/10` boundaries (`test/regime.jl`).
- **Domains, invariants, symmetries and operators.** Domain validation, physical-constant defaults, solver capability checks, overturning guards, interchange schemas (`HDF5_SCHEMA`, `MULTIBLOCK_HDF5_SCHEMA`, `CF_NETCDF_SCHEMA`, `MESH_EXPORT_SCHEMA`, `VTU_SCHEMA`), continuous and discrete symmetry actions, and matrix-free `residual`, `jacobian_action`, `adjoint_action` and `taylor_jet` contracts are checked across scalar precisions (`test/runtests.jl`, `test/symmetries.jl`, `test/operators.jl`).
- **Optimal binomial checkpointing.** Exact binomial capacities, Griewank–Walther repetition counts, write counts and materialized action schedules are verified against brute-force dynamic programming and discrete reverse-adjoint replay (`test/checkpointing.jl`).
- **Mixed-precision escalation.** Higham normwise conditioning bounds, exact dyadic significand-bit counts (`required_precision_bits`), multi-threaded `BigFloat` thread safety, exact `spectral_tail_ratio` cutoffs, ladder termination and non-mutating `escalate_precision` promotion are checked across `Float16`, `Float32`, `Float64`, `MockDouble64` and `BigFloat` (`test/precision.jl`).
- **Tutorials, manual and web-page parity.** All examples in docstrings, `README.md`, `llms.txt` and the five progressive tutorials (`docs/examples/tut_*.jl`) execute cleanly on Julia 1.10 and stable Julia, and `make check` verifies that every number, table, figure, example output, citation and cross-reference agrees between the PDF manual and the online pages (`test/readers.jl`, `test/manual.jl`).

The breaking tutorial also checks the fixed-gauge rise rate and slope against independent differences of the prescribed surface at six stations. The checks cover the first slope and rate flags, the event clock and the masks for opposing currents.

## Running the verification suite

Run all unit tests, docstring checks and example checks from the repository root with Julia 1.10 or later:

```sh
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
```

Run the five standalone tutorials with the following command.

```sh
make tutorials
```

Run the multi-threaded precision checks explicitly:

```sh
JULIA_NUM_THREADS=4 julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
```
