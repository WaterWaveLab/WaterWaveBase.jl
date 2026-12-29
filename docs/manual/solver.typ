// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What if one solver uses metres? <scales>

A tank sends a wave of length twenty metres to a solver whose unit of length is the water depth. The receiving program must change the frequency as well as the wavelength. A floating-point number carries no information about this choice.

Choose length $L_0$, speed $U_0$ and reference density equal to the fluid density $ρ$. Divide all coordinates, $η$ and $d$ by $L_0$, time by $L_0/U_0$ and potentials by $L_0 U_0$ since the gradient of a potential is a velocity. The phase must be unchanged. Thus
$ k' = k L_0, quad ω'=ω L_0/U_0, quad c'=c/U_0, quad c'_g=c_g/U_0. $
Here primes denote scaled quantities. In @bernoulli each velocity squared carries a factor $U_0^2$. Curvature carries a factor $1/L_0$. Dividing through gives
$ g'=(g L_0)/U_0^2, quad p'=p/(ρ U_0^2), quad σ'=σ/(ρ U_0^2 L_0), quad ρ'=1. $ <scaled>
Substituting in @dispersion leaves $k d$, $B$ and the speed ratio unchanged (see #cite(<Whitham1974>,supplement:[p. 403])). The following choices set one of the two restoring coefficients to one.

#table(columns:(1.55fr,1fr,1fr,1fr,1fr), align:(left,center,center,center,center),
 table.header([*Unit of length*],[$L_0$],[$U_0$],[$g'$],[$σ'$]),
 [Finite depth],[$d$],[$sqrt(g d)$],[$1$],[$B$],
 [Carrier scale],[$1/k_0$],[$sqrt(g/k_0)$],[$1$],[$τ k_0^2/g$],
 [Capillary scale],[$L_0$],[$sqrt(τ/L_0)$],[$g L_0^2/τ$],[$1$])

For a carrier use its inverse angular wavenumber, so its period in space is $2π$ in the new coordinates. The last row needs positive tension. If the elevation has its own scale $a$ and horizontal distance its own scale $L_0$, record both. For example #cite(<Lannes2013>,supplement:[p. 13, Eq. (1.17)]) keeps the amplitude ratio $a/d$ and the squared depth ratio $(d/L_0)^2$ separately. An array of elevations in units of amplitude then needs the factor $a/L_0$ to go into a solver using a single length.

#example("units")

For $D$ horizontal coordinates the volume scale is $L_0^(D+1)$, momentum uses $ρ U_0 L_0^(D+1)$ and energy uses $ρ U_0^2 L_0^(D+1)$, by counting factors in the integrals of @balances. In a section these give values per unit width. For spatial means remove a factor $L_0^D$. Restore density once if a code reports energy per unit density.

== Which numbers enter the calculation? <input-scale>

A missing density is harmless for a gravity wave. For a capillary wave the restoring term contains $σ\/ρ$. Replacing fresh water by unit density without changing the units would multiply this term by a thousand. Give the density whenever the tension is positive. Without it the dispersion functions and #name("wavenumber") stop with an `ArgumentError`. With zero tension they need no density. @fluid-values lists the values that the library holds.

#figure(kind:table,placement:none,numbers-table("constants",compact:true),caption:[Reference values in SI units. The ratios specify the inputs before rounding. The two densities and the tension are convenient choices for examples. Use measurements for a particular temperature and salinity.]) <fluid-values>

The standard acceleration of gravity is a convention. It need not equal the local acceleration. The numerator of its ratio exceeds the `Float16` range. Julia 1.10 could therefore overflow before dividing. For this type alone the conversion goes through `Float64` and gives #number("gravityHalf") m/s². In a basin or a coastal grid the bounds, basin depth where present and explicit fluid data determine the floating-point type before the default gravity and density are evaluated. A periodic box starts with the floating-point type of the lengths, fills in infinite depth and unit gravity and density where omitted, then promotes with the given data.

*Why check an input twice?* Conversion can turn a tiny negative number into signed zero or two distinct endpoints into one. Lengths, gravity and density must be positive and stay finite and positive. A depth may be positive infinity for the dispersion laws and the periodic box. Finite depths must remain finite and positive. For wavenumber magnitude, angular frequency and tension the original must be nonnegative, and conversion must preserve zero in both directions. A vanishing positive wavenumber would silently select the long-wave speed. The amplitude in #name("wave_regime") follows the same rule in the wider calculation of @ratio-limits. These checks concern inputs. Products and returned values can still round to zero.

Each pair of bounds must be finite and increasing both as given and as stored. Each periodic direction needs at least two points and the number of nested levels is at least one. Both counts must fit `Int`. A basin needs a finite depth and one vertical interval after the horizontal ones. For a spherical map the second horizontal interval must lie within $[-90°,90°]$. The library cannot infer the units of a length or decide whether two descriptions of a bed agree.

= How does a solver join in? <solver>

Consider a standing wave on a periodic interval of length $2π$. It takes two real numbers to continue its motion. The solver can keep these amplitudes privately and still give another program the same samples and integrals that a grid solver would return.

== A problem, a state and a clock <contract>

Subtype #name("AbstractWaveProblem") with the number of horizontal coordinates and the scalar type. Store the geometry and fixed parameters there. Keep the changing data in a separate state. A vector suffices here. A larger solver can define its own #name("AbstractWaveState"). Allocate fresh storage for each new solution.

Read fields with the problem first and the state second. Supply #name("domain"), #name("bathymetry") and #name("surface_representation") so that a reader knows how to interpret the samples. Over a rectangle the coordinate $x$ runs along the first axis of an array and $y$ along the second. The momentum is then a pair. Extend the existing functions in WaterWaveBase by qualifying their names. A private function of the same spelling would be invisible to a caller using the shared interface.

Advance with the state first. Pass the stepper and then the step length to #name("step!"). Here the problem itself serves as stepper. The last argument of #name("evolve!") is the duration from the current state. For a nonautonomous problem store the current time too. The operation #name("reverse_flow!") applies the reversal of @reverse in place. Report the properties of the problem with #name("capabilities"). Leave an unsupported operation to the library, which ordinarily raises #name("NotImplementedError").

== A standing wave with a known answer <standing>

Set $η=a(t)cos x$ and $ψ=b(t)cos x$. Use $ρ=1$, $g=2$, $σ=0$ and $d=(ln 3)/2$. Then $tanh d=(3-1)/(3+1)=1/2$, so @linear-system gives $a'=b/2$, $b'=-2a$. The pair $(a,b/2)$ rotates clockwise at unit angular speed. Over duration $s$,
$ a(t+s)&=a(t)cos s+b(t)/2 sin s, \
  b(t+s)&=b(t)cos s-2a(t)sin s. $ <rotation>
Start with $(a,b)=(1,2)\/64$. The exact amplitudes at time $t$ are therefore $(cos t+sin t,2cos t-2sin t)\/64$. Velocity reversal changes only $b$.

The integral of $cos^2 x$ is $π$. In the quadratic Hamiltonian take $G(0)$ for the kinetic energy. Thus $K=π b^2/4$ and $E=π a^2$. The sum is $π/2048$ because rotation preserves the radius. The excess volume vanishes since cosine has zero mean. The total volume is $2π d=π ln 3$. The product in @impulse integrates to zero since sine and cosine are orthogonal. These values are independent of the sampled grid.

Use one Julia environment with WaterWaveBase and WaterWaveTestSuite. Run the following program in a fresh session. The solver takes a scalar duration, as required by `check_solver`.

== A complete solver and its checks <program>

#example("mode")

== What does a pass mean? <checks>

The function `make` gives a fresh problem and state at each precision. The tests compare the amplitudes themselves. They check the state, four conserved quantities, return after reversal, the solution and the gain in precision. The solution comparison starts at zero, samples the motion at $1\/2$ and ends at $5\/4$. Each time is measured from the initial condition. An interior time makes it harder for a wrong frequency to go unnoticed.

The absolute tolerance is 32 times the spacing above one in the requested precision. These are scaled quantities of order one or smaller, apart from the volume, which is less than four. The allowance covers rounding in the short products, sums and trigonometric evaluations of a rotation and its return. It is a test budget for this problem. The precision comparison also demands at least a factor of sixteen reduction in error at each increase of precision against one `BigFloat` answer. Using a depth rounded to double precision throughout would compromise the volume comparison.

A pass says nothing about spatial convergence. This mode is exact in space by construction. The two vanishing integrals are identically zero in this subspace, so they cannot test quadrature on a general profile. The separate assertions at time zero check both sampled fields on all sixteen nodes. For a grid solver use the #link("https://waterwavelab.org/docs/WaterWaveTestSuite/refine.html")[refinement tests of WaterWaveTestSuite].

== What travels with a state? <exchange>

A #name("PeriodicBoxDomain") gives periods and counts. Its defaults are infinite depth and unit gravity and density. A #name("BoundedBasinDomain") stores the vertical bounds last and defaults to standard gravity and fresh water. A #name("CoastalGridDomain") specifies horizontal bounds, the datum and the number of nested levels, with standard gravity and seawater by default. For spherical coordinates give longitude first and latitude second, in degrees. A transect has longitude alone. Convert an angular interval to a distance along the chosen direction before computing a wavenumber in radians per metre.

A graph gives one elevation per horizontal point. For a parametric surface preserve the node order and orientation. For a wave envelope (as in #cite(<Zakharov1968>,supplement:[p. 192]) and #cite(<Hasimoto1972>,supplement:[p. 807])) agree on carrier and reconstruction before comparing elevations. Check the version before reading a file. The solver supplies its own reader and writer.

== What can a reader infer from a state? <metadata>

The type carries the scalar type and, for a domain, problem or state, the horizontal dimension $D$. A solver description requires $D=1$ or $2$. Its domain type must be a subtype of `AbstractWaveDomain` and its intersection with `AbstractWaveDomain{D}` must be nonempty. Thus a general periodic box fits either dimension, while a box restricted to a section cannot advertise a three-dimensional flow. This tests compatibility only. The short display of #name("SolverCapabilities") omits flags, so read the record itself before relying on a conservation law.

A periodic box and a coastal grid normally carry a graph and a basin a parametric surface. A solver declares its own representation. When asked for nodes, elevation or potential with a problem and a state, the default method asks the state alone. The default energy adds kinetic and potential energy. Other operations, including reversal tests and the list of conserved quantities, need a method from the solver. A missing method raises #name("NotImplementedError"). It supplies no measurement of zero.

== Which names must agree? <schema>

All five formats of exchange, uniform HDF5, multi-block HDF5, NetCDF, surface meshes and unstructured VTU grids, share version `1.0.0`. For `waterwavelab-hdf5` the root attributes are `schema_format`, `schema_version`, `library`, `domain_type`, `surface_representation` and `scalar_type`. The groups are `domain`, `state`, `diagnostics` and `gauges`. For nested coastal grids, adaptive refinements and domain-decomposed meshes, #name("MULTIBLOCK_HDF5_SCHEMA") (`waterwavelab-multiblock-hdf5`) appends `block_count` and `level_count` to those root attributes, stores each block's geometry and state under `blocks` with block attributes `block_id`, `level`, `parent_id`, `refinement_ratio`, `ghost_width` and `unstructured`, and records neighbour and parent-child links under `connectivity`.

In `waterwavelab-cf-netcdf` the CF-1.11 names distinguish a positive depth from a signed elevation.

#table(columns:(1fr,1.3fr),align:left,
 table.header([*Quantity*],[*Variable*]),
 [Time],[`time`],
 [Elevation],[`sea_surface_height_above_datum`],
 [Still-water depth],[`sea_floor_depth_below_datum`],
 [Eastward velocity],[`eastward_sea_water_velocity`],
 [Northward velocity],[`northward_sea_water_velocity`],
 [Inundation depth],[`water_depth`])

For `waterwavelab-mesh` the vertical axis points upwards. Require `position` and `normal` and allow `phi`, `speed`, `curvature` and `pressure` at vertices. The format check #name("is_supported_mesh_format") tests membership in the pair `(:ply, :obj)`. Thus `:ply` passes while `:stl` fails. The check says nothing about the orientation of a particular normal.

For unstructured finite-volume, finite-element, discontinuous-Galerkin and boundary-element grids, #name("VTU_SCHEMA") (`waterwavelab-vtu`, XML file extension `.vtu`) builds on VTK's unstructured-grid data model, see #cite(<Schroeder2000>,supplement:[p. 25]), using the VTK XML UnstructuredGrid format version `2.2` and its standard cell-type identifiers. The layout keeps the vertical axis upwards, requires the arrays `points`, `connectivity`, `offsets` and `types`, allows point fields `elevation`, `potential`, `velocity`, `pressure` and `bathymetry`, and allows cell fields `depth`, `vorticity`, `level` and `block_id`. The predicate #name("is_supported_vtu_cell") tests cell names and #name("vtu_cell_code") returns the VTK integer cell code, covering linear, quadratic and arbitrary-order Lagrange elements.

#table(columns:(1.05fr,0.45fr,1.75fr,0.45fr,1.85fr,0.45fr),align:(left,center,left,center,left,center),
 table.header([*Linear cell*],[*Code*],[*Quadratic cell*],[*Code*],[*Lagrange cell*],[*Code*]),
 [`vertex`],[$1$],[`quadratic_edge`],[$21$],[`lagrange_curve`],[$68$],
 [`line`],[$3$],[`quadratic_triangle`],[$22$],[`lagrange_triangle`],[$69$],
 [`triangle`],[$5$],[`quadratic_quad`],[$23$],[`lagrange_quad`],[$70$],
 [`quad`],[$9$],[`quadratic_tetra`],[$24$],[`lagrange_tetra`],[$71$],
 [`tetra`],[$10$],[`quadratic_hexahedron`],[$25$],[`lagrange_hexahedron`],[$72$],
 [`hexahedron`],[$12$],[],[],[],[],
 [`wedge`],[$13$],[],[],[],[],
 [`pyramid`],[$14$],[],[],[],[])

Return finally to the two gauges of @first. Check that the mean is preserved by the transfer, that the crest moves towards the expected gauge and that one integral with known units agrees. The mean tests the datum, the crest tests the phase and the integral tests the scale. Together they answer a question that a picture of the initial surface cannot settle.
