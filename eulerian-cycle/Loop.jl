using SparseArrays
using CairoMakie
using DelimitedFiles
using LinearAlgebra
using OrdinaryDiffEq, DiffEqCallbacks
import DiffEqBase: terminate!
using Random
using LinearAlgebra
using ProgressBars
using LaTeXStrings

canon_pair(u, v) = isless(u, v) ? (u, v) : (v, u)

# Estructura del complejo
struct LoopGraph
    N::Int
    nodes::Vector{Int}
    edges::Vector{Tuple{Int,Int}}
    B1::SparseMatrixCSC{Float64,Int}
end


# Construcción del complejo
function LoopGraph(N::Int; write_to_file=true)
    nodes = collect(1:N)
    edges = Tuple{Int,Int}[]

    # horizontales
    for j in 1:N
        push!(edges, (j, mod(j, N) + 1))
    end

    N1 = length(edges)

    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for (e_idx, (tail, head)) in enumerate(edges)
        push!(rows, tail)
        push!(cols, e_idx)
        push!(vals, -1.0)
        push!(rows, head)
        push!(cols, e_idx)
        push!(vals, 1.0)
    end

    B1 = sparse(rows, cols, vals, N, N1)
    # writedlm( "B1.csv", Array(B1), '\t' )

    if write_to_file
        writedlm("nodes_idx.csv", Array(nodes), '\t')
        writedlm("edges_idx.csv", Array(edges), '\t')
    end

    LoopGraph(N, nodes, edges, B1)
end


function split_state(tc, Ψ)
    N0 = size(tc.B1, 1)
    N1 = size(tc.B1, 2)

    x = Ψ[1:N0]
    y = Ψ[N0+1:N0+N1]

    return x, y
end


function plot_individual_state(tc, Ψ)
    N0 = size(tc.B1, 1)
    N1 = size(tc.B1, 2)

    data = Matrix{ComplexF64}(undef, length(Ψ.u), N0 + N1)

    for i in 1:length(Ψ.u)
        data[i, :] = Ψ.u[i]
    end

    with_theme(theme_latexfonts()) do
        f = Figure(fontsize=20, size=(500, 350))

        ax = Axis(f[1, 1],
            xlabel="Time",
            ylabel="Amplitude",
            xgridvisible=false,
            ygridvisible=false,
            xticks=collect(0:25:100)
        )

        xlims!(ax, 0, 100)
        ylims!(ax, 0, 1)

        lines!(ax, abs.(data[:, 1]), linewidth=2.5, color=:red, label="Nodes")
        for row in eachcol(data[:, 1:N0])
            lines!(ax, abs.(row), linewidth=2.5, color=:red)
        end

        lines!(ax, abs.(data[:, N0+1]), linewidth=2.5, color=:blue, label="Edges")
        for row in eachcol(data[:, N0+2:end])
            lines!(ax, abs.(row), linewidth=2.5, color=:blue)
        end

        axislegend(ax, position=:rt)

        save("plot1.pdf", f)

        display(f)
    end
end


function build_topological_dirac(tc::LoopGraph, γ01::Float64, γ11::Float64)
    B1 = tc.B1

    N0, N1 = size(B1)

    D = [
        spzeros(N0, N0) B1*γ01;
        B1'*γ11 spzeros(N1, N1)
    ]

    return sparse(D)
end


function gradient_dirac!(dΨ, Ψ, D, t)
    dΨ .= -1.0 * (Ψ .- 0.5) .- D * Ψ
end


function gts_gradient()
    tc = LoopGraph(9)

    N0 = size(tc.B1, 1)
    N1 = size(tc.B1, 2)

    γ0 = 0.1
    D = build_topological_dirac(tc, γ0, γ0)

    Ntot = size(D, 1)
    Ψ0 = rand(Float64, Ntot)

    prob = ODEProblem(gradient_dirac!, Ψ0, (0.0, 10.0), D)
    sol = solve(prob, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=0.1)

    dyn_nodes = Array{Float64}(undef, N0, length(sol.t))
    dyn_edges = Array{Float64}(undef, N1, length(sol.t))

    for (i, ci) in enumerate(eachcol(Array(sol)))
        dyn_nodes[:, i] = split_state(tc, ci)[1]
        dyn_edges[:, i] = split_state(tc, ci)[2]
    end

    writedlm("dyn_nodes.csv", dyn_nodes, '\t')
    writedlm("dyn_edges.csv", dyn_edges, '\t')

    plot_individual_state(tc, sol)
end

function consensus_measure(u::AbstractVector)
    n = length(u)
    mean_val = sum(u) / n
    variance = sum((x - mean_val)^2 for x in u) / n
    return sqrt(variance)
end

function condition(u, t, integrator)
    consensus_value = consensus_measure(u)
    return consensus_value <= 1e-6
end

function consensus_time_behavior(tc::LoopGraph)
    affect!(integrator) = terminate!(integrator)
    cb = DiscreteCallback(condition, affect!)

    Random.seed!(1234)
    D = build_topological_dirac(tc, 0.2, 0.2)
    Ntot = size(D, 1)
    Ψ0 = 0.8 * rand(Float64, Ntot)

    γrange = LinRange(0.0, 0.33, 100)
    size_γr = length(γrange)
    consensus_t = Vector{Float64}(undef, size_γr)

    for (i, γ0) ∈ ProgressBar(enumerate(γrange))
        D = build_topological_dirac(tc, γ0, γ0)
        prob = ODEProblem(gradient_dirac!, Ψ0, (0.0, 1000.0), D)
        sol = solve(prob, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=0.1, callback=cb)
        consensus_t[i] = sol.t[end]
    end

    return γrange, consensus_t
end

function plot_consensus_time()
    tc = LoopGraph(9)
    γrange, T = consensus_time_behavior(tc)

    with_theme(theme_latexfonts()) do
        fig = Figure(fontsize=20, size=(500, 350))

        ax = Axis(fig[1, 1],
            xlabel=L"\gamma_0",
            ylabel=L"\log_{10}(t_c)",
            xgridvisible=false,
            ygridvisible=false,
        )

        lines!(ax, γrange, log10.(T), linewidth=2)
        save("plot2.pdf", fig)
        display(fig)
    end
end

gts_gradient()
plot_consensus_time()
