using LinearAlgebra
using Random
using LaTeXStrings
using Plots
using StatsBase
using LsqFit

pyplot()

rmax = 10
res = 100
num_pres = 10^(-11)
ks = LinRange(-π/2, π/2, rmax*res)
kstep = pi/(rmax * res)
vcat(ks, [ks[end]+kstep])

function gen_potential(r)
    h = (0:r-1) ./ (r-1)
    h
end

function bands(h, ϵ)
    r = length(h)
    H(k) = ϵ.*(
    circshift(diagm([exp(1im*k) for i in 1:r]), (0,1)) 
    + circshift(diagm([exp(-1im*k) for i in 1:r]), (0,-1))
    ) + diagm(h)
    evals = [eigen(H((k .+ π/r)%(2π/r)-π/r)).values for k in ks]
    [[real(e[i]) for e in evals] for i in 1:r]
end

function max_vel(h, ϵ)
    maxs = []
    for band in bands(h, ϵ)
        push!(maxs, maximum(abs.(diff(band)) / kstep))
    end
    maximum(maxs)
end

#illustrate how the bands flatten with r_*
ϵ = 1/15
rs = [2,3, 5]
cols = palette([:lightblue, :darkblue], 3)
plot(
    guidefontsize = 11, 
    tickfontsize = 10,
    legendfontsize = 12
)
for (c,r) in zip(cols,rs)
    h = gen_potential(r)
    for (i,b)  in enumerate(bands(h, ϵ))
        label = ""
        if i == 1
            label = L"r_\ast = %$(r)"
        end
            plot!(ks[1:end-1], diff(b)/kstep, color = c, linewidth = 2, label = label)
    end
end
xlabel!("k")
xticks!(pi ./ [-2,-3,-5, Inf, 5, 3, 2], 
    [L"-\pi/2", L"-\pi/3", L"-\pi/5", L"0", L"\pi/5", L"\pi/3", L"\pi/2"]
)
ylabel!(L"v_{g,m}")
yticks!(-.02:0.005:.02)
ylims!(-0.019, 0.022)
savefig("figures/group_velocities.png")

#Plot the maximum group velocity as a scaling function of ϵ and r_*
@.model(x,p) = p[1]x + p[2]
epsilons = exp.(-3:-1:-7)

dats = []

for r in 2:rmax
    h = gen_potential(r)
    ydat = (x->max_vel(h,x)).(epsilons)
    dat = [(r,x,y) for (x, y) in zip(epsilons, ydat) if y > num_pres] 
    (x->push!(dats, x)).(dat)
end

function model(x,p)
    r = x[1,:]
    ϵ = x[2,:]
    @. p[1] + r * p[2] + r * ϵ
end

xdata = [
    getindex.(dats, 1)' ;
    log.(getindex.(dats, 2))'
    ]
ydata = log.(getindex.(dats,3))

model(xdata, [1,2])

cfit = curve_fit(model, xdata, ydata, [1.0, 1.0])

(C, A) = cfit.param

colors = Iterators.cycle(palette([:lightblue, :darkblue], 7))

plt = plot(
    guidefontsize = 11, 
    tickfontsize = 10,
    legendfontsize = 12
)

for (r,c) in zip(2:rmax, colors)
    for (r, ϵ , v) in [(q,ϵ,v) for (q,ϵ,v) in dats if q == r]
        scatter!(
            [(log(v)-C)/r], 
            [log(ϵ)], 
            color = c, 
            label = "",
            markersize = 10,
            markerstrokewidth = 0
        )
    end
end

plot!(
    -5.5:0.1:-1,
    x->x-A, 
    color = :black, 
    linewidth = 2, 
    label = L"\log(\epsilon) - a"
)

scatter!(
    [-4], [-6], 
    legend = :topleft,
    color = :transparent,
    label = "numerics",
    markerstrokewidth = 0
)

ylabel!(L"\frac{\log(v)-C}{r_\ast}")
xlabel!(L"\log(\epsilon)")

savefig("figures/group_velocity_scaling.png")