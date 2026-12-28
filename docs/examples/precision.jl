# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf

box32 = PeriodicBoxDomain(100.0f0, 256; depth = 10.0f0,
                          gravity = standard_gravity(Float32))
policy = PrecisionPolicy()

calm = assess_precision(box32, policy;
                        energy_drift = 2e-5, condition_number = 25)
k = collect(0:24)
tail = spectral_tail_ratio(k, [0.0; [0.8^j for j in 1:24]])
steep = assess_precision(box32, policy; spectral_tail = tail)
box64 = escalate_precision(box32, steep.target_type)
narrow = assess_precision(box64, policy; condition_number = 1e13)
bits = required_precision_bits(1e13, policy.target_accuracy)

@printf("calm:   %-8s  type = %-8s  acc = %s\n",
        calm.action, calm.target_type, calm.accumulator_type)
@printf("steep:  %-8s  type = %-8s  tail = %.4f\n",
        steep.action, eltype(box64), tail)
@printf("narrow: %-8s  type = %-8s  required bits = %d\n",
        narrow.action, narrow.target_type, bits)
