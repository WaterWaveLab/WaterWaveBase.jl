# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    INTERCHANGE_SCHEMA_VERSION

The version number identifies the shared file layouts for uniform HDF5
restarts, multi-block HDF5 archives, coastal NetCDF fields, closed surface
meshes and unstructured VTU grids. Compare it with the version stored in a
file.

```jldoctest
julia> using WaterWaveBase

julia> INTERCHANGE_SCHEMA_VERSION
v"1.0.0"
```
"""
const INTERCHANGE_SCHEMA_VERSION = v"1.0.0"

"""
    HDF5_SCHEMA

This named tuple gives the format, version, root attributes and group
names of an HDF5 file used to restart a calculation.

```jldoctest
julia> using WaterWaveBase

julia> HDF5_SCHEMA.groups.state
"state"
```
"""
const HDF5_SCHEMA = (
    format = "waterwavelab-hdf5",
    version = string(INTERCHANGE_SCHEMA_VERSION),
    root_attrs = (:schema_format, :schema_version, :library, :domain_type, :surface_representation, :scalar_type),
    groups = (
        domain = "domain",
        state = "state",
        diagnostics = "diagnostics",
        gauges = "gauges",
    ),
)

"""
    CF_NETCDF_SCHEMA

This named tuple gives the names of coastal fields in a NetCDF file.
Elevation is positive above the datum and bed depth below it, in metres.
Velocity in m/s is positive eastwards and northwards.

```jldoctest
julia> using WaterWaveBase

julia> CF_NETCDF_SCHEMA.variables.elevation
"sea_surface_height_above_datum"
```
"""
const CF_NETCDF_SCHEMA = (
    format = "waterwavelab-cf-netcdf",
    version = string(INTERCHANGE_SCHEMA_VERSION),
    conventions = "CF-1.11",
    variables = (
        time = "time",
        elevation = "sea_surface_height_above_datum",
        bathymetry = "sea_floor_depth_below_datum",
        velocity_x = "eastward_sea_water_velocity",
        velocity_y = "northward_sea_water_velocity",
        inundation_depth = "water_depth",
    ),
)

"""
    MESH_EXPORT_SCHEMA

This named tuple lists the formats and vertex data for a closed surface
mesh. Each vertex needs a position and a normal. The vertical axis points up.

```jldoctest
julia> using WaterWaveBase

julia> MESH_EXPORT_SCHEMA.required_attributes
(:position, :normal)
```
"""
const MESH_EXPORT_SCHEMA = (
    format = "waterwavelab-mesh",
    version = string(INTERCHANGE_SCHEMA_VERSION),
    supported_formats = (:ply, :obj),
    required_attributes = (:position, :normal),
    optional_vertex_fields = (:phi, :speed, :curvature, :pressure),
    vertical_axis = :upward,
)

"""
    is_supported_mesh_format(fmt::Symbol)

Return `true` for a surface mesh in PLY or OBJ format. Use a lower-case
symbol for the format.

```jldoctest
julia> using WaterWaveBase

julia> is_supported_mesh_format(:ply), is_supported_mesh_format(:stl)
(true, false)
```
"""
@inline is_supported_mesh_format(fmt::Symbol) = fmt in MESH_EXPORT_SCHEMA.supported_formats

"""
    VTU_SCHEMA

This named tuple defines the VTK XML unstructured grid (`.vtu`) layout for
adaptive, finite-volume, finite-element, discontinuous-Galerkin and
boundary-element meshes, built on VTK's unstructured-grid data model in
[Schroeder et al. (2000)](@cite:Schroeder2000), p. 25. The `cell_types` table
maps each supported cell name to its integer VTK cell type code, including
arbitrary-order Lagrange elements. The vertical axis points upwards.

```jldoctest
julia> using WaterWaveBase

julia> VTU_SCHEMA.cell_types.triangle, VTU_SCHEMA.cell_types.lagrange_quad
(5, 70)
```
"""
const VTU_SCHEMA = (
    format = "waterwavelab-vtu",
    version = string(INTERCHANGE_SCHEMA_VERSION),
    vtk_version = "2.2",
    file_extension = ".vtu",
    cell_types = (
        vertex = 1,
        line = 3,
        triangle = 5,
        quad = 9,
        tetra = 10,
        hexahedron = 12,
        wedge = 13,
        pyramid = 14,
        quadratic_edge = 21,
        quadratic_triangle = 22,
        quadratic_quad = 23,
        quadratic_tetra = 24,
        quadratic_hexahedron = 25,
        lagrange_curve = 68,
        lagrange_triangle = 69,
        lagrange_quad = 70,
        lagrange_tetra = 71,
        lagrange_hexahedron = 72,
    ),
    required_arrays = (:points, :connectivity, :offsets, :types),
    optional_point_fields = (:elevation, :potential, :velocity, :pressure, :bathymetry),
    optional_cell_fields = (:depth, :vorticity, :level, :block_id),
    vertical_axis = :upward,
)

"""
    MULTIBLOCK_HDF5_SCHEMA

This named tuple defines the hierarchical multi-block HDF5 layout for nested
coastal grids, domain-decomposed meshes and adaptive refinements. Root
attributes extend [`HDF5_SCHEMA`](@ref) with `:block_count` and `:level_count`,
and each block stores its geometry and state under `blocks` with neighbour and
parent-child links under `connectivity`.

```jldoctest
julia> using WaterWaveBase

julia> MULTIBLOCK_HDF5_SCHEMA.groups.blocks, MULTIBLOCK_HDF5_SCHEMA.groups.connectivity
("blocks", "connectivity")
```
"""
const MULTIBLOCK_HDF5_SCHEMA = (
    format = "waterwavelab-multiblock-hdf5",
    version = string(INTERCHANGE_SCHEMA_VERSION),
    root_attrs = (
        :schema_format,
        :schema_version,
        :library,
        :domain_type,
        :surface_representation,
        :scalar_type,
        :block_count,
        :level_count,
    ),
    groups = (
        domain = "domain",
        blocks = "blocks",
        connectivity = "connectivity",
        diagnostics = "diagnostics",
        gauges = "gauges",
    ),
    block_attrs = (:block_id, :level, :parent_id, :refinement_ratio, :ghost_width, :unstructured),
    block_groups = (
        geometry = "geometry",
        state = "state",
    ),
)

"""
    is_supported_vtu_cell(cell::Symbol)

Return `true` when `cell` is a supported cell name in [`VTU_SCHEMA`](@ref).
Use a lower-case symbol such as `:triangle`, `:quad` or `:lagrange_quad`.

```jldoctest
julia> using WaterWaveBase

julia> is_supported_vtu_cell(:triangle), is_supported_vtu_cell(:polygon)
(true, false)
```
"""
@inline is_supported_vtu_cell(cell::Symbol) = haskey(VTU_SCHEMA.cell_types, cell)

"""
    vtu_cell_code(cell::Symbol)

Return the integer VTK cell type code for `cell` in [`VTU_SCHEMA`](@ref),
following VTK's unstructured-grid cell convention in
[Schroeder et al. (2000)](@cite:Schroeder2000), p. 25.
Throw an `ArgumentError` listing the supported names when `cell` is unknown.

```jldoctest
julia> using WaterWaveBase

julia> vtu_cell_code(:quad), vtu_cell_code(:lagrange_curve)
(9, 68)
```
"""
function vtu_cell_code(cell::Symbol)
    haskey(VTU_SCHEMA.cell_types, cell) && return getfield(VTU_SCHEMA.cell_types, cell)
    valid = join(string.(keys(VTU_SCHEMA.cell_types)), ", ")
    throw(ArgumentError(lazy"Got VTU cell = :$cell. Choose one of: $valid."))
end
