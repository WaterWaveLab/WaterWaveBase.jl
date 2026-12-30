# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function Base.show(io::IO, d::Union{PeriodicBoxDomain, BoundedBasinDomain, CoastalGridDomain})
    print(io, nameof(typeof(d)), "{", horizontal_dimension(d), ", ", eltype(d), "}(")
    if d isa PeriodicBoxDomain
        print(io, "lengths=", d.lengths, ", sizes=", d.sizes)
    else
        print(io, "bounds=", d.bounds)
    end
    if d isa CoastalGridDomain
        print(io, ", coordinates=:", d.coordinates)
        d.coordinates === :spherical && print(io, ", units=degrees")
        print(io, ", levels=", d.nested_levels,
              ", unstructured=", d.unstructured, ", datum=:", d.datum)
    else
        print(io, ", depth=", d.depth)
    end
    print(io, ", g=", d.gravity, ", density=", d.density)
    if d isa BoundedBasinDomain
        print(io, ", wavemaker=", d.has_wavemaker, ", sponge=", d.has_sponge,
              ", immersed bodies=", d.has_immersed_bodies)
    end
    print(io, ")")
end

function Base.show(io::IO, c::SolverCapabilities)
    print(io, "SolverCapabilities(horizontal_dimension=", c.horizontal_dimension, ", domain=", c.domain_type,
          ", surface=", nameof(typeof(c.surface)), ", overturning=", c.overturning,
          ", arbitrary_precision=", c.arbitrary_precision, ", gpu=", c.gpu_capable, ")")
end

function Base.show(io::IO, s::Union{Translation1D, GalileanBoost, SpatialReflection})
    print(io, nameof(typeof(s)), "(axis=", s.axis, ")")
end

function Base.show(io::IO, s::ShiftReflect)
    print(io, "ShiftReflect(shift_axis=", s.shift_axis, ", reflect_axis=", s.reflect_axis, ")")
end

function Base.show(io::IO, p::CheckpointingPlan)
    print(io, "CheckpointingPlan(steps=", p.steps, ", checkpoints=", p.checkpoints,
          ", repetitions=", p.repetitions, ", forward_steps=", p.forward_steps,
          ", writes=", p.writes, ", reads=", p.reads, ")")
end

function Base.show(io::IO, a::CheckpointAction)
    print(io, "CheckpointAction(:", a.kind, ", step=", a.step)
    if a.kind === :advance || a.kind === :reverse
        print(io, ", target=", a.target)
    else
        print(io, ", slot=", a.slot)
    end
    print(io, ")")
end

function Base.show(io::IO, p::PrecisionPolicy)
    print(io, "PrecisionPolicy(ladder=", p.ladder, ", mode=:", p.mode,
          ", target_accuracy=", p.target_accuracy, ", accumulator_min=", p.accumulator_min, ")")
end

function Base.show(io::IO, v::PrecisionVerdict)
    print(io, "PrecisionVerdict(:", v.action, ", ", v.current_type)
    v.target_type !== v.current_type && print(io, " -> ", v.target_type)
    print(io, ", accumulator=", v.accumulator_type)
    !isempty(v.reasons) && print(io, ", reasons=", v.reasons)
    print(io, ")")
end

function Base.show(io::IO, c::BarthelemyBannerCriterion{T}) where T
    print(io, "BarthelemyBannerCriterion(", T, "; threshold=", c.threshold, ")")
end

function Base.show(io::IO, c::DAlessandroCriterion{T}) where T
    print(io, "DAlessandroCriterion(", T, "; ctfn=", c.ctfn, ")")
end

function Base.show(io::IO, c::KazoleaRicchiutoCriterion{T}) where T
    print(io, "KazoleaRicchiutoCriterion(", T, "; slope_onset=", c.slope_onset,
          ", rate_onset=", c.rate_onset, ", rate_final=", c.rate_final,
          ", duration_factor=", c.duration_factor, ", froude_onset=", c.froude_onset, ")")
end
