# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf

struct EnvelopeLattice{T <: AbstractFloat} <: AbstractWaveProblem{1, T}
    box::PeriodicBoxDomain{1, T}
    gamma::T
    dt::T
end
struct EnvelopeField{T <: AbstractFloat} <: AbstractWaveState{1, T}
    u::Vector{Complex{T}}
end
WaterWaveBase.domain(p::EnvelopeLattice) = p.box
WaterWaveBase.surface_representation(::EnvelopeLattice) = EnvelopeSurface()
WaterWaveBase.capabilities(::EnvelopeLattice) = SolverCapabilities(;
    horizontal_dimension = 1, domain_type = PeriodicBoxDomain,
    surface = EnvelopeSurface(), time_reversible = true,
    conserves_energy = true, differentiable = true)
WaterWaveBase.symmetries(::EnvelopeLattice) =
    (PhaseRotation(), SpatialReflection(), TimeReversal())
WaterWaveBase.apply_symmetry(::EnvelopeLattice, ::PhaseRotation, u, θ) =
    cis(θ) .* u
WaterWaveBase.apply_symmetry(::EnvelopeLattice, ::SpatialReflection, u) =
    circshift(reverse(u), 1)
WaterWaveBase.apply_symmetry(::EnvelopeLattice, ::TimeReversal, u) =
    conj.(u)
WaterWaveBase.symmetry_generator(::EnvelopeLattice, ::PhaseRotation, u) =
    im .* u
function lattice_laplacian(box::PeriodicBoxDomain{1}, u)
    n = length(u)
    h = only(box.lengths) / n
    inv_h2 = inv(h^2)
    return [inv_h2 * (u[mod1(j + 1, n)] - 2 * u[j] + u[mod1(j - 1, n)])
            for j in 1:n]
end
WaterWaveBase.residual(p::EnvelopeLattice, u) =
    im .* (lattice_laplacian(p.box, u) .+ p.gamma .* abs2.(u) .* u)

env_box = PeriodicBoxDomain(2π, 16)
env_prob = EnvelopeLattice(env_box, 1.5, 0.01)
env_u0 = [ComplexF64(0.4 * cos(2π * (j - 1) / 16) + 0.15,
                     0.25 * sin(4π * (j - 1) / 16) - 0.1) for j in 1:16]
env_state = EnvelopeField(copy(env_u0))
env_rot, env_refl, env_trev = symmetries(env_prob)
env_trev_err = maximum(abs,
    residual(env_prob, apply_symmetry(env_prob, env_trev, env_u0)) .+
    apply_symmetry(env_prob, env_trev, residual(env_prob, env_u0)))
env_refl_err = maximum(abs,
    residual(env_prob, apply_symmetry(env_prob, env_refl, env_u0)) .-
    apply_symmetry(env_prob, env_refl, residual(env_prob, env_u0)))
env_even = [ComplexF64(cos(2π * (j - 1) / 16)) for j in 1:16]
@assert maximum(abs, apply_symmetry(env_prob, env_refl, env_even) .- env_even) < 1e-14
@assert symmetry_dimension(env_rot) == 1 && symmetry_order(env_refl) == 2
@assert is_reversing(env_trev) && env_trev_err == 0.0 && env_refl_err < 1e-14
@printf("surface: %s   symmetries: %d   trev=%.1e  refl=%.1e\n",
        surface_representation(env_prob), length(symmetries(env_prob)),
        env_trev_err, env_refl_err)
##
real_pairing(a, b) = sum(real(conj(aj) * bj) for (aj, bj) in zip(a, b))
WaterWaveBase.jacobian_action(p::EnvelopeLattice, u, v) =
    im .* (lattice_laplacian(p.box, v) .+
           p.gamma .* (2 .* abs2.(u) .* v .+ (u .^ 2) .* conj.(v)))
WaterWaveBase.adjoint_action(p::EnvelopeLattice, u, w) =
    -im .* lattice_laplacian(p.box, w) .+
    im .* p.gamma .* (-2 .* abs2.(u) .* w .+ (u .^ 2) .* conj.(w))

env_v = [ComplexF64(sin(2π * j / 16), cos(6π * j / 16)) for j in 1:16]
env_w = [ComplexF64(cos(4π * j / 16), -sin(2π * j / 16)) for j in 1:16]
env_gen = symmetry_generator(env_prob, env_rot, env_u0)
env_goldstone = maximum(abs,
    jacobian_action(env_prob, env_u0, env_gen) .-
    symmetry_generator(env_prob, env_rot, residual(env_prob, env_u0)))
env_pair_err = abs(real_pairing(jacobian_action(env_prob, env_u0, env_v), env_w) -
                   real_pairing(env_v, adjoint_action(env_prob, env_u0, env_w)))
@assert env_goldstone < 1e-14 && env_pair_err < 1e-14
@printf("exact Goldstone = %.2e   real adjoint pairing = %.2e\n",
        env_goldstone, env_pair_err)
##
buggy_holomorphic_jacobian(p::EnvelopeLattice, u, v) =
    im .* (lattice_laplacian(p.box, v) .+ 3 .* p.gamma .* abs2.(u) .* v)

env_bug_pair = abs(real_pairing(buggy_holomorphic_jacobian(env_prob, env_u0, env_v), env_w) -
                   real_pairing(env_v, adjoint_action(env_prob, env_u0, env_w)))
env_bug_gold = maximum(abs,
    buggy_holomorphic_jacobian(env_prob, env_u0, env_gen) .-
    symmetry_generator(env_prob, env_rot, residual(env_prob, env_u0)))
env_missing = try
    dirichlet_neumann(env_prob, env_state)
    ""
catch err
    err isa NotImplementedError ? sprint(showerror, err) : rethrow()
end
@assert env_bug_pair > 0.05 && env_bug_gold > 0.05 && !isempty(env_missing)
@printf("holomorphic bug: pairing = %.4f   Goldstone = %.4f\n",
        env_bug_pair, env_bug_gold)
@printf("unimplemented verb guard: %s\n", first(split(env_missing, '\n')))
##
function WaterWaveBase.taylor_jet(p::EnvelopeLattice, u, v, order)
    z = zero(u)
    f2 = im .* p.gamma .* (2 .* u .* abs2.(v) .+ conj.(u) .* (v .^ 2))
    f3 = im .* p.gamma .* abs2.(v) .* v
    terms = (residual(p, u), jacobian_action(p, u, v), f2, f3)
    return ntuple(k -> k <= 4 ? terms[k] : z, order + 1)
end

env_jp = taylor_jet(env_prob, env_u0, env_v .+ env_w, 2)
env_jm = taylor_jet(env_prob, env_u0, env_v .- env_w, 2)
env_bilin_pol = (env_jp[3] .- env_jm[3]) ./ 2
env_bilin_exact = im .* env_prob.gamma .*
    (2 .* env_u0 .* (conj.(env_v) .* env_w .+ env_v .* conj.(env_w)) .+
     2 .* conj.(env_u0) .* env_v .* env_w)
env_pol_err = maximum(abs, env_bilin_pol .- env_bilin_exact)
@assert env_pol_err < 1e-14

# Explicit Euler serves solely as a simple discrete step to check the adjoint.
function envelope_adjoint_grad(p::EnvelopeLattice, u0, target, plan)
    fwd(u) = u .+ p.dt .* residual(p, u)
    adj(u, w) = w .+ p.dt .* adjoint_action(p, u, w)
    slots = Vector{typeof(u0)}(undef, plan.checkpoints)
    cur, w, first_rev = u0, zero(u0), true
    for act in checkpoint_schedule(plan)
        if act.kind === :advance
            for _ in act.step:(act.target - 1); cur = fwd(cur); end
        elseif act.kind === :store
            slots[act.slot] = cur
        elseif act.kind === :restore
            cur = slots[act.slot]
        else
            nxt = fwd(cur)
            first_rev && ((w, first_rev) = (nxt .- target, false))
            w = adj(cur, w)
        end
    end
    return w
end
function envelope_loss(p::EnvelopeLattice, u0, target, m)
    cur = u0
    for _ in 1:m; cur = cur .+ p.dt .* residual(p, cur); end
    return 0.5 * sum(abs2, cur .- target)
end

env_plan = CheckpointingPlan(64, 4)
@assert binomial_capacity(4, 4) == 70
@assert (env_plan.repetitions, env_plan.forward_steps,
         env_plan.writes, env_plan.reads) == (4, 200, 29, 63)
env_target = 0.9 .* env_u0
env_grad = envelope_adjoint_grad(env_prob, env_u0, env_target, env_plan)
env_eps = 1e-6
env_fd = (envelope_loss(env_prob, env_u0 .+ env_eps .* env_v, env_target, 64) -
          envelope_loss(env_prob, env_u0 .- env_eps .* env_v, env_target, 64)) /
         (2 * env_eps)
env_dir = real_pairing(env_grad, env_v)
env_grad_err = abs(env_fd - env_dir) / abs(env_dir)
@assert env_grad_err < 1e-8
@printf("polarization err = %.2e   64-step 4-slot adjoint err = %.2e\n",
        env_pol_err, env_grad_err)
##
for s in (2, 4, 8, 14, 32)
    pl = CheckpointingPlan(10_000, s)
    @printf("m=10000 s=%2d  reps=%3d  ratio=%6.2f×  writes=%5d\n",
            s, pl.repetitions, pl.forward_steps / pl.steps, pl.writes)
end
@assert CheckpointingPlan(10_000, 14).forward_steps / 10_000 < 5.0
@assert INTERCHANGE_SCHEMA_VERSION == v"1.0.0"
@assert is_supported_mesh_format(:ply) && is_supported_vtu_cell(:lagrange_quad)
@assert vtu_cell_code(:lagrange_quad) == 70
@printf("schemas v%s: HDF5=%s  CF=%s  VTU lagrange_quad=%d\n",
        INTERCHANGE_SCHEMA_VERSION, HDF5_SCHEMA.format,
        CF_NETCDF_SCHEMA.conventions, vtu_cell_code(:lagrange_quad))
