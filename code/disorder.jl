using Plots
using ProgressBars
using LaTeXStrings
using StatsBase
using LsqFit

pyplot()

#get the "resonances" (signed sums) of an array recursively
function res(arr)
    if length(arr) == 1
        return [arr[1]]
    end
    return vcat([r .+ arr[end] .* [2, 0, -2] for r in res(arr[1:end-1])]...)
end

dats = []
samples = 50

#generate disorder and then find the minimum resonance at each scale
for i in 1:samples
    dat = [minimum(abs.(res([2*rand()-1 for n in 0:m]))) for m in ProgressBar(1:15)]
    push!(dats, dat)
end

scatter(
    1:15,
    mean(dats),
    label = "numerics",
    yaxis = :log,
    guidefontsize = 11,
    legendfontsize = 11,
    tickfontsize = 10,
    linewidth = 3,
    color = :darkblue,
    markersize =7,
    marker = :X
)

xlabel!(L"V_\ast")
ylabel!(L"$\min_{\vec \sigma}\left|S_{\vec \sigma}\right|$")

@.model(x,p) = p[1]*(x-1) + p[2]

p = curve_fit(model, 1:15, log.(mean(dats)), [-1.0,0.0])
plot!(
    1:15,
    x->exp(p.param[1]*(x-1)+p.param[2]),
    label = L"%$(round(exp(p.param[2]), digits = 3)) \exp(%$(round(p.param[1], digits = 3))(V_\ast-1))",
    color = RGB(.4, .65, 1),
    linewidth = 3
)

xticks!(1:15)
yticks!(10.0 .^ (-6:-1))

savefig("figures/uniform_disorder_nonresonance.svg")

dats_reshape = [[dats[i][r] for i in 1:samples] for r in 1:15]

nores(r) = .1*exp(-(r-1)) #test an exponential non-resonance condition

#compute the non-resonance probability
cts = [sum(dats_reshape[r] .>= nores(r)) for r in 1:15]/samples
yerr = [
        std(
            [sum(
                sample(dats_reshape[r],round(Int, samples/5)) .> nores(r))/samples
                for i in 1:5
            ]
            )/sqrt(5) for r in 1:15
        ]

bar(
    cts,
    yerr = yerr,
    color = RGB(.4, .65, 1),
    label = "numerics",
    guidefontsize = 11,
    legendfontsize = 11,
    tickfontsize = 10,
)
ylims!(0, 1)
xlabel!(L"V_\ast")
ylabel!(L"1-p_{\text{viol}}")
xticks!(1:15)
savefig("figures/uniform_disorder_nonresonance_probability.svg")