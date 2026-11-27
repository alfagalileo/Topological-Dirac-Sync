# =====================================================================
#  TDO on a K = 1 Eulerian cycle: validity-preserving rewrite
#  + (gamma0, gamma1) sweep  + Monte Carlo over initial conditions
#
#  Theory checks (matching the manuscript):
#    - cost  g(x) = 1/2 (x - z*)^2  =>  grad g = (x - z*),  nu = 1
#    - equilibrium / global optimum  Phi* = Ub (x) z*  with Ub = 1 (cycle)
#    - weighted Dirac (2.4):  gamma0 weights B1 (boundary, edge->node)
#                             gamma1 weights B1' (coboundary, node->edge)
#    - rate  kappa = nu - b_max * sqrt(gamma0 gamma1),  b_max = sigma_max(B1)
#    - stability (4.5):  gamma0 gamma1 < (nu / b_max)^2
# =====================================================================

using SparseArrays
using LinearAlgebra
using OrdinaryDiffEq
import DiffEqBase: terminate!
using Random
using Statistics
using CairoMakie
using LaTeXStrings
using ProgressBars

# ---------------------------------------------------------------------
# Complex: oriented N-cycle (Eulerian, every node has even degree)
# ---------------------------------------------------------------------
struct LoopGraph
    N::Int
    B1::SparseMatrixCSC{Float64,Int}
end

function LoopGraph(N::Int)
    edges = [(j, mod(j, N) + 1) for j in 1:N]   # edge j = (tail, head)
    N1 = length(edges)
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    for (e, (tail, head)) in enumerate(edges)
        push!(rows, tail)
        push!(cols, e)
        push!(vals, -1.0)   # -1 at tail
        push!(rows, head)
        push!(cols, e)
        push!(vals, +1.0)   # +1 at head
    end

    B1 = sparse(rows, cols, vals, N, N1)
    return LoopGraph(N, B1)
end

# weighted topological Dirac for K = 1  (eq. 2.4 with no faces)
function weighted_dirac(tc::LoopGraph, g0::Float64, g1::Float64)
    B1 = tc.B1
    N0, N1 = size(B1)
    D = [spzeros(N0, N0) g0.*B1;
        g1.*B1' spzeros(N1, N1)]
    return sparse(D)
end

# spectral radius of the complex:  b_max = max singular value of B1
spectral_radius(tc::LoopGraph) = maximum(svdvals(Matrix(tc.B1)))


# Dynamics:  ds/dt = -grad G(s) - D s  with  grad g = (s - z*)
#   params p = (D, z_star, nu);  here nu = 1 (Hessian of the quadratic)
function tdo_rhs_clear!(ds, s, p, t)
    D, zstar, nu = p
    mul!(ds, D, s)            # ds = D*s
    @. ds = -nu * (s - zstar) - ds   # ds = -nu(s - z*) - D s
    return nothing
end

# residual to the synchronized optimum Phi* = z* * ones  (Ub = 1)
residual(s, Phi) = norm(s .- Phi)


# Single run: integrate and (optionally) stop at consensus tolerance.
#   Returns the full solution object.
function run_tdo(tc::LoopGraph, g0, g1, s0;
    zstar=0.5, nu=1.0, tend=2000.0, saveat=0.05,
    stop_tol=nothing)
    D = weighted_dirac(tc, Float64(g0), Float64(g1))
    Phi = fill(zstar, size(D, 1))
    p = (D, zstar, nu)

    cb = nothing
    if stop_tol !== nothing
        cond(u, t, integ) = residual(u, Phi) < stop_tol
        affect!(integ) = terminate!(integ)
        cb = DiscreteCallback(cond, affect!)
    end

    prob = ODEProblem(tdo_rhs_clear!, collect(s0), (0.0, tend), p)

    sol = isnothing(cb) ?
          solve(prob, Vern9(); reltol=1e-9, abstol=1e-11, saveat=saveat) :
          solve(prob, Vern9(); reltol=1e-9, abstol=1e-11, saveat=saveat, callback=cb)
    return sol, Phi
end

# consensus time:  first t with ||s - Phi*|| < tol  (manuscript definition)
function consensus_time(tc, g0, g1, s0; tol=1e-3, kw...)
    sol, Phi = run_tdo(tc, g0, g1, s0; stop_tol=tol, kw...)
    return sol.t[end]
end


# Empirical asymptotic decay rate: slope of log||s(t) - Phi*|| on the
# asymptotic tail.  We skip the (possibly non-normal) transient by
# fitting only where the residual lies in [tail_hi, tail_lo].
function empirical_rate(
    tc, g0, g1, s0;
    tail_hi=1e-1, tail_lo=1e-7, kw...
)
    sol, Phi = run_tdo(tc, g0, g1, s0; stop_tol=nothing, kw...)
    t = sol.t
    r = [residual(u, Phi) for u in sol.u]
    mask = (r .< tail_hi) .& (r .> tail_lo)

    if count(mask) < 5
        return NaN
    end

    tt = t[mask]
    lr = log.(r[mask])

    # least squares slope of lr vs tt;  rate = -slope
    A = hcat(ones(length(tt)), tt)
    coef = A \ lr
    return -coef[2]
end


#  EXPERIMENT 1 — (gamma0, gamma1) sweep
#  Validates: (a) symmetry of t_c about the diagonal (product structure),
#             (b) empirical rate == kappa = nu - b_max sqrt(g0 g1).
function gamma_sweep(; N=9, ng=200, gmax=0.33, nu=1.0, zstar=0.5)
    tc = LoopGraph(N)
    bmax = spectral_radius(tc)
    gstab = (nu / bmax)^2                   # stability boundary on the product g0 g1
    @info "b_max = $(round(bmax,digits=5)), product stability bound = $(round(gstab,digits=5))"

    gs = collect(LinRange(0.0, gmax, ng))
    tc_grid = fill(NaN, ng, ng)
    rate_grid = fill(NaN, ng, ng)
    kappa_grid = fill(NaN, ng, ng)

    Random.seed!(1234)
    s0 = 0.5 .+ 0.4 .* (rand(2N) .- 0.5)   # fixed IC across the grid

    for i in ProgressBar(1:ng), j in 1:ng
        g0 = gs[i]
        g1 = gs[j]
        kappa_grid[i, j] = nu - bmax * sqrt(g0 * g1)   # theoretical rate

        if g0 * g1 < gstab                              # only where stable
            tc_grid[i, j] = consensus_time(tc, g0, g1, s0; tol=1e-3, tend=3000.0)
            rate_grid[i, j] = empirical_rate(tc, g0, g1, s0; tend=3000.0)
        end
    end
    return gs, tc_grid, rate_grid, kappa_grid, bmax, gstab
end


function plot_gamma_sweep(gs, tc_grid, rate_grid, kappa_grid, bmax, nu=1.0)
    with_theme(theme_latexfonts()) do
        fig = Figure(fontsize=18, size=(1050, 350))

        # (a) consensus-time landscape (log10) -- expect symmetry about diagonal
        ax1 = Axis(
            fig[1, 1],
            xlabel=L"\gamma_0",
            ylabel=L"\gamma_1",
            title="(a)",
            aspect=1
        )

        hm1 = heatmap!(ax1, gs, gs, log10.(tc_grid); colormap=:inferno, interpolate=true)
        Colorbar(fig[1, 2], hm1, label=L"\log_{10} t_c")

        # (b) empirical vs theoretical rate: residual kappa_emp - kappa_theory
        ax2 = Axis(
            fig[1, 3],
            xlabel=L"\gamma_0",
            ylabel=L"\gamma_1",
            title="(b)",
            aspect=1
        )

        hm2 = heatmap!(ax2, gs, gs, rate_grid .- kappa_grid; colormap=:balance)
        Colorbar(fig[1, 4], hm2, label=L"\kappa_{\mathrm{num}} - \kappa_{\mathrm{theory}}",)

        # (c) product collapse: rate vs (gamma0 gamma1)
        ax3 = Axis(
            fig[1, 5],
            xlabel=L"\gamma_0\,\gamma_1",
            ylabel=L"\kappa",
            xgridvisible=false,
            ygridvisible=false,
            title="(c)",
            aspect=1
        )

        prod = vec([gs[i] * gs[j] for i in eachindex(gs), j in eachindex(gs)])
        remp = vec(rate_grid)
        ok = .!isnan.(remp)
        scatter!(ax3, prod[ok], remp[ok]; markersize=4, color=(:dodgerblue, 0.4),
            label="Numerical")

        pr = LinRange(0, maximum(prod[ok]), 200)

        lines!(ax3, pr, nu .- bmax .* sqrt.(pr); color=:black, linewidth=2,
            label=L"\nu - b_{\max}\sqrt{\gamma_0\gamma_1}")

        axislegend(
            ax3;
            position=:rt,
            labelsize=14,
            framevisible=false
        )

        save("sweep_TDO.pdf", fig)
        display(fig)
    end
end



#  EXPERIMENT 2 — Monte Carlo over initial conditions
#  Validates Theorem 4.3: convergence from *any* IC, and that the
#  asymptotic rate is deterministic (= kappa) while only the
#  prefactor / consensus time varies with the IC.
function monte_carlo(; N=9, M=500, g0=0.2, g1=0.2, nu=1.0, zstar=0.5,
    spread=5.0, seed=2025)
    tc = LoopGraph(N)
    bmax = spectral_radius(tc)
    kappa = nu - bmax * sqrt(g0 * g1)
    @assert g0 * g1 < (nu / bmax)^2 "Chosen (g0,g1) violates the stability bound."

    Random.seed!(seed)
    rates = Vector{Float64}(undef, M)
    tcs = Vector{Float64}(undef, M)
    converged = falses(M)

    for k in ProgressBar(1:M)
        s0 = zstar .+ spread .* (rand(2N) .- 0.5)   # IC far from Phi*
        rates[k] = empirical_rate(tc, g0, g1, s0; tend=3000.0)
        tcs[k] = consensus_time(tc, g0, g1, s0; tol=1e-3, tend=3000.0)
        sol, Phi = run_tdo(tc, g0, g1, s0; tend=3000.0)
        converged[k] = residual(sol.u[end], Phi) < 1e-2
    end

    @info "converged: $(count(converged))/$M"
    @info "rate  mean=$(round(mean(rates),digits=5))  std=$(round(std(rates),digits=6))  kappa=$(round(kappa,digits=5))"
    @info "t_c   mean=$(round(mean(tcs),digits=3))  std=$(round(std(tcs),digits=3))"
    return rates, tcs, kappa
end


function plot_monte_carlo(rates, tcs, kappa)
    with_theme(theme_latexfonts()) do
        fig = Figure(fontsize=18, size=(700, 320))

        ax1 = Axis(
            fig[1, 1],
            xlabel=L"\kappa_{\mathrm{emp}}",
            ylabel="count",
            title="asymptotic rate (should concentrate at " * L"\kappa" * ")"
        )

        hist!(ax1, filter(!isnan, rates); bins=40, color=(:dodgerblue, 0.7))
        vlines!(ax1, [kappa]; color=:red, linewidth=2.5,
            label=L"\kappa = \nu - b_{\max}\sqrt{\gamma_0\gamma_1}")

        axislegend(
            ax1;
            position=:rt,
            labelsize=11
        )

        ax2 = Axis(
            fig[1, 2],
            xlabel=L"t_c",
            ylabel="count",
            title="consensus time (IC-dependent prefactor)"
        )
        hist!(ax2, filter(!isnan, tcs); bins=40, color=(:seagreen, 0.7))

        save("montecarlo_TDO.pdf", fig)
        display(fig)
    end
end


#  Driver
function main()
    println("=== (gamma0, gamma1) sweep ===")
    gs, tcg, rateg, kappag, bmax, gstab = gamma_sweep(; N=9, ng=100, gmax=0.33)
    plot_gamma_sweep(gs, tcg, rateg, kappag, bmax)

    println("\n=== Monte Carlo over initial conditions ===")
    rates, tcs, kappa = monte_carlo(; N=9, M=500, g0=0.2, g1=0.2)
    plot_monte_carlo(rates, tcs, kappa)
end

main()
