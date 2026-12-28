# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase
box = PeriodicBoxDomain(20, 128; depth=2, gravity=standard_gravity(),
                        density=seawater_density())
η = [-0.10, 0.15]
H = box.depth .+ η
println(horizontal_dimension(box), " horizontal direction")
println("bed ", -box.depth, " m, water columns ", H, " m")
