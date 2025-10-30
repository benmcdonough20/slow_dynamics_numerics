using Plots
using Polynomials
using ProgressBars
using LaTeXStrings

pyplot()

α = .5/2π
z = exp(2π*1im*α)

function res(n)
    iter = Base.product([[0,1,-1] for k in 1:n]...)
    iter_flat = Iterators.take(iter, length(iter))
    zs = [Polynomial([collect(σ);[1]])(z) for σ in iter_flat]
    angles = angle.(zs)
    pairs = [angles[i]-angles[j] for j in 1:length(angles) for i in 1:length(angles)]
    min_diff = 1/4*minimum([abs(mod(2(2π*α*n+p), 2π)) for p in pairs])
    min_res = minimum(abs.(zs))
    min_diff*min_res #account for smallest |z_\sigma| and translation by n
end

A = [res(n) for n in 1:9]

scatter(
    1:9,
    A,
    yaxis = :log,
    label = "numerics",
    guidefontsize = 14,
    legendfontsize = 11,
    tickfontsize = 10,
    color = :darkblue,
    linestyle = :none,
    marker = :X,
    markersize = 6
)
plot!(
    1:9,
    x->.25*exp(-2.5*x),
    label = L"\frac{1}{4}\exp(-2.5V_\ast)",
    linewidth = 3,
    color = RGB(.4, .65, 1)
)
xlabel!(L"V_\ast")
ylabel!(L"\Delta_{\rm{min}}")
yticks!(10.0 .^ (0:-2:-11))
xticks!(1:9)
savefig("figures/irrational_potential_scaling.png")