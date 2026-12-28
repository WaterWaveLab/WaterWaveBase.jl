<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names for symmetries, operators and precision

Declare continuous and discrete symmetries, apply matrix-free tangent, adjoint and Taylor-jet operators, plan optimal binomial checkpointing schedules and configure automatic mixed-precision escalation.

## Symmetries

```@docs
AbstractSymmetry
ContinuousSymmetry
DiscreteSymmetry
Translation1D
Translation2D
PhaseRotation
GalileanBoost
SpatialReflection
ShiftReflect
TimeReversal
symmetry_dimension
symmetry_order
is_reversing
symmetries
apply_symmetry
symmetry_generator
```

## Differential operators

```@docs
residual
jacobian_action
adjoint_action
taylor_jet
```

## Binomial checkpointing

```@docs
binomial_capacity
CheckpointingPlan
CheckpointAction
checkpoint_schedule
```

## Mixed-precision escalation

```@docs
unit_roundoff
accumulator_precision
conditioning_error_bound
required_precision_bits
spectral_tail_ratio
PrecisionPolicy
PrecisionVerdict
assess_precision
escalate_precision
```
