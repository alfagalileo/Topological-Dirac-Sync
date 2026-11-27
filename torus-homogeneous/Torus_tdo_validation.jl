# =====================================================================
#  TDO on the Square Lattice Tessellation of the Torus (SLTT, K = 2)
#  Validation of Theorem 4.2:  kappa = nu - b_max * sqrt(gamma0 gamma1)
#
#  Tasks:
#    (1) heatmap  kappa_num - kappa_theory  over (gamma0, gamma1)
#    (2) theoretical vs numerical convergence-rate comparison
#    (3) Monte Carlo over initial conditions
#
#  Coherence fixes vs the original script:
#    * DIRECTION weighting (paper eq. 2.4): gamma0 on B1 & B2 (boundary),
#      gamma1 on B1' & B2' (coboundary).  The original sector weighting
#      (gamma,gamma,*,*) yields nu - b_max*max(g0,g1), NOT the product law.
#    * HOMOGENEOUS Hessian (nu = 1) so Theorem 4.2 (isotropic) applies.
#      For heterogeneous coefficients use spectral_rate() (Remark 4.2).
#    * stopping / residual measured as ||s - Phi*||  (manuscript t_c def).
# =====================================================================

using SparseArrays
using LinearAlgebra
using OrdinaryDiffEq
import DiffEqBase: terminate!          # not re-exported to Main in some versions
using Random
using Statistics
using CairoMakie
using LaTeXStrings
using ProgressBars

# ---------------------------------------------------------------------
# Complex: square lattice tessellation of the 2-torus
# ---------------------------------------------------------------------
struct ToroidalComplex
    Nx::Int
    Ny::Int
    B1::SparseMatrixCSC{Float64,Int}
    B2::SparseMatrixCSC{Float64,Int}
end

function ToroidalComplex(Nx::Int, Ny::Int)
    nidx(i, j) = mod(i, Nx) + mod(j, Ny) * Nx + 1
    N0 = Nx * Ny

    edges = Tuple{Int,Int}[]
    for j in 0:Ny-1, i in 0:Nx-1
        push!(edges, (nidx(i, j), nidx(i + 1, j)))     # horizontals
    end
    for j in 0:Ny-1, i in 0:Nx-1
        push!(edges, (nidx(i, j), nidx(i, j + 1)))     # verticals
    end
    N1 = length(edges)
    edict = Dict(e => k for (k, e) in enumerate(edges))

    # face boundary = +bottom +right -top -left  (counter-clockwise)
    faces = NTuple{4,Int}[]
    for j in 0:Ny-1, i in 0:Nx-1
        n00 = nidx(i, j)
        n10 = nidx(i + 1, j)
        n11 = nidx(i + 1, j + 1)
        n01 = nidx(i, j + 1)
        eb = edict[(n00, n10)]
        er = edict[(n10, n11)]
        et = edict[(n01, n11)]
        el = edict[(n00, n01)]
        push!(faces, (eb, er, -et, -el))
    end

    rows = Int[]
    cols = Int[]
    vals = Float64[]
    for (e, (t, h)) in enumerate(edges)
        push!(rows, t)
        push!(cols, e)
        push!(vals, -1.0)
        push!(rows, h)
        push!(cols, e)
        push!(vals, +1.0)
    end
    B1 = sparse(rows, cols, vals, N0, N1)

    rows = Int[]
    cols = Int[]
    vals = Float64[]
    for (f, fe) in enumerate(faces), e in fe
        if e > 0
            push!(rows, e)
            push!(cols, f)
            push!(vals, +1.0)
        else
            push!(rows, -e)
            push!(cols, f)
            push!(vals, -1.0)
        end
    end
    B2 = sparse(rows, cols, vals, N1, length(faces))

    @assert norm(B1 * B2) < 1e-12 "Exactness B1 B2 = 0 violated"
    return ToroidalComplex(Nx, Ny, B1, B2)
end


# Weighted Dirac with DIRECTION weighting (paper eq. 2.4):
#   gamma0 -> boundary maps B1, B2 ;  gamma1 -> coboundary maps B1', B2'
function weighted_dirac(tc::ToroidalComplex, g0::Float64, g1::Float64)
    B1, B2 = tc.B1, tc.B2
    N0, N1 = size(B1)
    _, N2 = size(B2)
    D = [spzeros(N0, N0) g0.*B1 spzeros(N0, N2);
        g1.*B1' spzeros(N1, N1) g0.*B2;
        spzeros(N2, N0) g1.*B2' spzeros(N2, N2)]
    return sparse(D)
end

# b_max = spectral radius of the complex = max singular value of B1, B2
function spectral_radius(tc::ToroidalComplex)
    return max(maximum(svdvals(Matrix(tc.B1))),
        maximum(svdvals(Matrix(tc.B2))))
end

# total signal dimension
ncells(tc) = size(tc.B1, 1) + size(tc.B1, 2) + size(tc.B2, 2)

# ---------------------------------------------------------------------
# Dynamics  ds/dt = -nu (s - z*) - D s   (homogeneous Hessian => nu I).
#   p = (D, zstar, nu)
# ---------------------------------------------------------------------
function tdo_rhs!(ds, s, p, t)
    D, zstar, nu = p
    mul!(ds, D, s)                       # ds = D s
    @. ds = -nu * (s - zstar) - ds       # ds = -nu(s - z*) - D s
    return nothing
end

residual(s, Phi) = norm(s .- Phi)

# Exact (heterogeneous-safe) theoretical rate: spectral abscissa of -(HG + D).
# For homogeneous nu this equals nu - b_max sqrt(g0 g1); kept for Remark 4.2.
function spectral_rate(tc, g0, g1; nu=1.0)
    D = Matrix(weighted_dirac(tc, Float64(g0), Float64(g1)))
    M = -(nu * I + D)
    return -maximum(real, eigvals(M))
end

# ---------------------------------------------------------------------
# Single integration (optional early stop at ||s - Phi*|| < stop_tol)
# ---------------------------------------------------------------------
function run_tdo(
    tc, g0, g1, s0; zstar=0.5, nu=1.0,
    tend=600.0, saveat=0.25, stop_tol=nothing
)
    D = weighted_dirac(tc, Float64(g0), Float64(g1))
    Phi = fill(zstar, ncells(tc))
    p = (D, zstar, nu)

    cb = nothing
    if stop_tol !== nothing
        cond(u, t, integ) = residual(u, Phi) < stop_tol
        cb = DiscreteCallback(cond, integ -> terminate!(integ))
    end

    prob = ODEProblem(tdo_rhs!, collect(s0), (0.0, tend), p)

    sol = isnothing(cb) ?
          solve(prob, Vern9(); reltol=1e-9, abstol=1e-11, saveat=saveat) :
          solve(prob, Vern9(); reltol=1e-9, abstol=1e-11, saveat=saveat, callback=cb)

    return sol, Phi
end

consensus_time(tc, g0, g1, s0; tol=1e-3, kw...) =
    run_tdo(tc, g0, g1, s0; stop_tol=tol, kw...)[1].t[end]

# numerical asymptotic rate: slope of log||s - Phi*|| fitted on the tail
function empirical_rate(tc, g0, g1, s0; tail_hi=1e-1, tail_lo=1e-7, kw...)
    sol, Phi = run_tdo(tc, g0, g1, s0; stop_tol=nothing, kw...)
    r = [residual(u, Phi) for u in sol.u]
    mask = (r .< tail_hi) .& (r .> tail_lo)
    count(mask) < 5 && return NaN
    tt = sol.t[mask]
    lr = log.(r[mask])
    A = hcat(ones(length(tt)), tt)
    return -(A\lr)[2]
end

# =====================================================================
#  TASK 1 + 2 — (gamma0, gamma1) sweep, residual map, rate comparison
# =====================================================================
function gamma_sweep(; Nx=16, Ny=8, ng=30, gmax=0.33, nu=1.0, zstar=0.5)
    tc = ToroidalComplex(Nx, Ny)
    bmax = spectral_radius(tc)
    gstab = (nu / bmax)^2
    @info "SLTT $(Nx)x$(Ny):  b_max=$(round(bmax,digits=5))  product bound=$(round(gstab,digits=5))"

    gs = collect(LinRange(0.0, gmax, ng))
    kn = fill(NaN, ng, ng)      # kappa_num
    kt = fill(NaN, ng, ng)      # kappa_theory (isotropic closed form)
    tcg = fill(NaN, ng, ng)     # consensus time t_c

    Random.seed!(1234)
    s0 = zstar .+ 5.0 .* (rand(ncells(tc)) .- 0.5)   # fixed IC across grid

    for i in ProgressBar(1:ng), j in 1:ng
        g0, g1 = gs[i], gs[j]
        kt[i, j] = nu - bmax * sqrt(g0 * g1)
        if g0 * g1 < gstab
            kn[i, j] = empirical_rate(tc, g0, g1, s0; tend=800.0)
            tcg[i, j] = consensus_time(tc, g0, g1, s0; tol=1e-3, tend=800.0)
        end
    end
    return gs, kn, kt, tcg, bmax, nu, gstab
end

function plot_gamma_sweep(gs, kn, kt, tcg, bmax, nu)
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
        hm1 = heatmap!(ax1, gs, gs, log10.(tcg); colormap=:inferno)
        Colorbar(fig[1, 2], hm1, label=L"\log_{10} t_c")

        # (b) residual map: kappa_num - kappa_theory
        ax2 = Axis(
            fig[1, 3],
            xlabel=L"\gamma_0",
            ylabel=L"\gamma_1",
            title="(b)",
            aspect=1
        )
        hm2 = heatmap!(ax2, gs, gs, kn .- kt; colormap=:balance)
        Colorbar(fig[1, 4], hm2, label=L"\kappa_{\mathrm{num}} - \kappa_{\mathrm{theory}}")

        # (c) product collapse: rate vs gamma0 gamma1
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
        y = vec(kn)
        ok = .!isnan.(y)
        scatter!(ax3, prod[ok], y[ok]; markersize=4, color=(:dodgerblue, 0.35),
            label="numerical")

        pr = LinRange(0, maximum(prod[ok]), 200)
        lines!(ax3, pr, nu .- bmax .* sqrt.(pr); color=:black, linewidth=2,
            label=L"\nu - b_{\max}\sqrt{\gamma_0\gamma_1}")

        axislegend(
            ax3;
            position=:rt,
            labelsize=14,
            framevisible=false
        )

        save("torus_gamma_sweep.pdf", fig)
        display(fig)
    end
end


# Monte Carlo over initial conditions (Theorem 4.3)
function monte_carlo(; Nx=16, Ny=8, M=300, g0=0.1, g1=0.1, nu=1.0,
    zstar=0.5, spread=10.0, seed=2025)
    tc = ToroidalComplex(Nx, Ny)
    bmax = spectral_radius(tc)
    kappa = nu - bmax * sqrt(g0 * g1)
    @assert g0 * g1 < (nu / bmax)^2 "(g0,g1) violates the stability bound."
    Random.seed!(seed)

    rates = Vector{Float64}(undef, M)
    tcs = similar(rates)
    converged = falses(M)

    for k in ProgressBar(1:M)
        s0 = zstar .+ spread .* (rand(ncells(tc)) .- 0.5)
        rates[k] = empirical_rate(tc, g0, g1, s0; tend=800.0)
        sol, Phi = run_tdo(tc, g0, g1, s0; stop_tol=1e-3, tend=800.0)
        tcs[k] = sol.t[end]
        converged[k] = residual(sol.u[end], Phi) < 1e-2
    end

    @info "converged $(count(converged))/$M"
    @info "rate mean=$(round(mean(rates),digits=5)) std=$(round(std(rates),digits=6)) kappa=$(round(kappa,digits=5))"

    return rates, tcs, kappa
end

function plot_monte_carlo(rates, tcs, kappa)
    with_theme(theme_latexfonts()) do
        fig = Figure(fontsize=18, size=(720, 320))
        ax1 = Axis(
            fig[1, 1],
            xlabel=L"\kappa_{\mathrm{num}}",
            ylabel="count",
            title="rate concentrates at " * L"\kappa"
        )

        hist!(ax1, filter(!isnan, rates); bins=35, color=(:dodgerblue, 0.7))
        vlines!(ax1, [kappa]; color=:red, linewidth=2.5, label=L"\kappa")
        axislegend(ax1; position=:rt, labelsize=12)

        ax2 = Axis(
            fig[1, 2],
            xlabel=L"t_c",
            ylabel="count",
            title="consensus time (IC-dependent)"
        )

        hist!(ax2, filter(!isnan, tcs); bins=35, color=(:seagreen, 0.7))
        save("torus_montecarlo.pdf", fig)
        display(fig)
    end
end

# =====================================================================
function main()
    println("=== (gamma0, gamma1) sweep: t_c, residual, product collapse ===")
    gs, kn, kt, tcg, bmax, nu, gstab = gamma_sweep(; Nx=16, Ny=8, ng=100, gmax=0.33)
    plot_gamma_sweep(gs, kn, kt, tcg, bmax, nu)

    # println("\n=== Monte Carlo over initial conditions ===")
    # rates, tcs, kappa = monte_carlo(; Nx=16, Ny=8, M=300, g0=0.1, g1=0.1)
    # plot_monte_carlo(rates, tcs, kappa)
end

main()
