# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Printf
N = 16
x = 2π .* (0:N-1) ./ N
u = @. 1 + 3cos(2x) - 2sin(3x)
a = [sum(u .* cis.(-j .* x))/N for j in 0:N-1]
@assert sum(abs2,u)/N ≈ sum(abs2,a)
half = abs2(a[1]) + 2sum(abs2,a[2:N÷2]) + abs2(a[N÷2+1])
@assert half ≈ sum(abs2,a)
@printf("mean %.2f   Re a₂ %.2f   Im a₃ %.2f   mean square %.2f\n",
        real(a[1]), real(a[3]), imag(a[4]), half)
