<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.4

Link all five tutorials in `README.md` to their rendered pages on
`waterwavelab.org`, update installation instructions for Julia's `General`
registry, run the fifth breaking-onset tutorial (`tut_breaking.jl`) in automated
tests, and collect Linux stable test coverage with Codecov upload.

## 0.1.3

Add three wave-breaking criteria for a tracked crest, a shallow front and a
breaking zone. The new queries separate onset from solver-owned dissipation.
The [worked example](docs/examples/breaking.jl) and [manual chapter](docs/manual/breaking.typ)
show which tests count equality and how to track an ageing front.
The [fifth tutorial](docs/src/tutorial-breaking.md) follows a wave up a beach
with two illustrations, a looping animation and four matching snapshots in the manual.

## 0.1.2

- Add five new static SVG illustrations (`tut_shoaling_schematic`, `tut_shoaling_capillary`, `tut_regime_surfaces`, `tut_solver_symmetries`, and `tut_precision_ladder`) across all four tutorials (`tutorial-shoaling`, `tutorial-regime`, `tutorial-solver`, and `tutorial-precision`).
- Add four physics-accurate wave animations (`tut_shoaling_anim`, `tut_regime_anim`, `tut_solver_anim`, and `tut_precision_anim`) as looping GIFs for the online documentation alongside synchronized four-panel static key-frame SVG montages for the 89-page Typst PDF manual and print view.

## 0.1.1

- Add verified primary bibliographic citations across all public Julia docstrings (`src/**/*.jl`), online pages, tutorials, model catalogue entries, and the 87-page PDF manual (`refs.bib` expanded from 27 to 32 verified works), linked directly to the permanent sidebar Bibliography.
- Include the standard `TagBot` workflow for Julia General registry releases.

## 0.1.0

- Obtain standard gravity in the chosen precision with `standard_gravity`.
- Obtain the reference density of fresh water with `fresh_water_density`.
- Obtain the reference density of seawater with `seawater_density`.
- Obtain the reference surface tension of water with `water_surface_tension`.
- Compute angular frequency at finite or infinite depth, optionally including capillarity with `linear_dispersion`.
- Find the wavenumber of a wave from its period and the depth with `wavenumber`.
- Compute the speed of a crest with `phase_speed`.
- Compute the speed of a wave packet with `group_speed`.
- Learn whether the water is shallow or deep for a wave, and the error of its speed in five simpler models, with `wave_regime`.
- Compare seven models of one wave on the page of models, each with its equation, assumptions, laws, an exact wave and its source.
- See there how far the solitary waves of three models lie from the exact one, for heights up to 0.7 of the depth.
- Specify a domain’s horizontal dimension and number type with `AbstractWaveDomain`.
- Define a solver’s wave problem with `AbstractWaveProblem`.
- Define the fields a solver advances with `AbstractWaveState`.
- Define a type for solver measurements with `AbstractWaveDiagnostics`.
- Specify periods and grid sizes for a periodic wave with `PeriodicBoxDomain`.
- Describe a bounded basin and its wavemaker or absorbing region with `BoundedBasinDomain`.
- Specify Cartesian limits or spherical limits in degrees, a datum and nesting with `CoastalGridDomain`.
- Define a way to represent a surface with `SurfaceRepresentation`.
- Describe a single-valued elevation with `GraphSurface`.
- Describe a surface that can fold over with `ParametricSurface`.
- Describe a complex amplitude along a wave train with `EnvelopeSurface`.
- Query the number of horizontal dimensions with `horizontal_dimension`.
- Identify how the solver represents the surface with `surface_representation`.
- Describe a solver’s geometry, arithmetic and physical properties with `SolverCapabilities`.
- Query the features a solver supports with `capabilities`.
- Identify a missing solver operation with `NotImplementedError`.
- Signal that the surface has several heights at one location with `OverturningSurfaceError`.
- Stop a solver before it carries a sea at wrong speeds with `check_regime`, or let it go on with a warning.
- Refuse a wave outside of the range of a model with `RegimeValidityError`.
- Retrieve the solver’s domain with `domain`.
- Query still-water depth with `bathymetry`.
- Read ordered points along a surface with `surface_nodes`.
- Read height above still water with `surface_elevation`.
- Obtain the velocity potential at the surface with `surface_potential`.
- Measure velocity along the outward unit normal with `normal_velocity`.
- Obtain surface flux per unit horizontal area on a graph with `dirichlet_neumann`.
- Request velocity, acceleration and dynamic pressure inside the fluid with `subsurface_kinematics`.
- Request velocity alone at interior points with `subsurface_velocity`.
- Retrieve the invariants a solver reports with `conserved_quantities`.
- Integrate total depth over the horizontal domain with `volume`.
- Integrate signed elevation over the same domain with `excess_volume`.
- Obtain the energy of the motion with `kinetic_energy`.
- Obtain the potential energy with `potential_energy`.
- Return the Hamiltonian from its kinetic and potential parts or a solver method with `energy`.
- Query horizontal momentum or impulse with `momentum`.
- Gather instantaneous measurements with `diagnostics`.
- Advance a state by one step through the solver interface with `step!`.
- Advance a state over a specified interval with `evolve!`.
- Reverse the direction of flow in place with `reverse_flow!`.
- Request the discrepancy after a forward and reversed run with `time_reversal_check`.
- Identify the version of the shared file layouts with `INTERCHANGE_SCHEMA_VERSION`.
- Look up groups and attributes for restart files with `HDF5_SCHEMA`.
- Look up coastal field names and conventions with `CF_NETCDF_SCHEMA`.
- Inspect the supported mesh formats and vertex data with `MESH_EXPORT_SCHEMA`.
- Check whether a mesh format is listed with `is_supported_mesh_format`.
- Inspect the unstructured VTK XML grid layout and Lagrange cell codes with `VTU_SCHEMA`, `is_supported_vtu_cell` and `vtu_cell_code`.
- Inspect the hierarchical nested and adaptive multi-block HDF5 layout with `MULTIBLOCK_HDF5_SCHEMA`.
- Declare continuous and discrete symmetries with `AbstractSymmetry`, `ContinuousSymmetry`, `DiscreteSymmetry`, `Translation1D`, `Translation2D`, `PhaseRotation`, `GalileanBoost`, `SpatialReflection`, `ShiftReflect` and `TimeReversal`.
- Query symmetry properties and act on solver states with `symmetry_dimension`, `symmetry_order`, `is_reversing`, `symmetries`, `apply_symmetry` and `symmetry_generator`.
- Expose matrix-free operator evaluations, linearisations, adjoints and Taylor jets with `residual`, `jacobian_action`, `adjoint_action` and `taylor_jet`.
- Compute optimal Griewank–Walther binomial checkpointing plans and reverse-adjoint action schedules with `binomial_capacity`, `CheckpointingPlan`, `CheckpointAction` and `checkpoint_schedule`.
- Compute unit roundoffs, non-narrowing accumulator types, Higham normwise conditioning bounds, exact significand-bit requirements and spectral tail energy ratios with `unit_roundoff`, `accumulator_precision`, `conditioning_error_bound`, `required_precision_bits` and `spectral_tail_ratio`.
- Monitor Hamiltonian drift, spectral tail decay and matrix conditioning and promote wave domains or solver states with `PrecisionPolicy`, `PrecisionVerdict`, `assess_precision` and `escalate_precision`.
- Ship four progressive, assertion-checked tutorials (`tutorial-shoaling`, `tutorial-regime`, `tutorial-solver` and `tutorial-precision`, runnable via `make tutorials`) synchronized between the online pages and Chapter 12 of the Typst manual.
