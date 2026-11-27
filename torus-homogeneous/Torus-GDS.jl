using DiffEqCallbacks: interpolate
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
struct ToroidalComplex
    Nx::Int
    Ny::Int
    nodes::Vector{Tuple{Int,Int}}
    edges::Vector{Tuple{Int,Int}}
    faces::Vector{NTuple{4,Int}}
    B1::SparseMatrixCSC{Float64,Int}
    B2::SparseMatrixCSC{Float64,Int}
end


# Construcción del complejo
function ToroidalComplex(Nx::Int, Ny::Int)
    node_index(i, j) = mod(i, Nx) + mod(j, Ny) * Nx + 1
    nodes = [(i, j) for j in 0:Ny-1 for i in 0:Nx-1]
    N0 = Nx * Ny

    edges = Tuple{Int,Int}[]

    # horizontales
    for j in 0:Ny-1
        for i in 0:Nx-1
            push!(edges, (node_index(i, j), node_index(i + 1, j)))
        end
    end

    # verticales
    for j in 0:Ny-1
        for i in 0:Nx-1
            push!(edges, (node_index(i, j), node_index(i, j + 1)))
        end
    end

    N1 = length(edges)

    edge_dict = Dict{Tuple{Int,Int},Int}()
    for (k, e) in enumerate(edges)
        edge_dict[e] = k
    end

    faces = NTuple{4,Int}[]

    for j in 0:Ny-1
        for i in 0:Nx-1
            n00 = node_index(i, j)
            n10 = node_index(i + 1, j)
            n11 = node_index(i + 1, j + 1)
            n01 = node_index(i, j + 1)

            e_bottom = edge_dict[n00, n10]
            e_right = edge_dict[n10, n11]
            e_top = edge_dict[n01, n11]
            e_left = edge_dict[n00, n01]

            push!(faces, (e_bottom, e_right, -e_top, -e_left))
        end
    end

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

    B1 = sparse(rows, cols, vals, N0, N1)
    # writedlm( "B1.csv", Array(B1), '\t' )

    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for (f_idx, face_edges) in enumerate(faces)
        for e in face_edges
            if e > 0
                push!(rows, e)
                push!(cols, f_idx)
                push!(vals, 1.0)
            else
                push!(rows, -e)
                push!(cols, f_idx)
                push!(vals, -1.0)
            end
        end
    end

    B2 = sparse(rows, cols, vals, N1, length(faces))
    #writedlm( "B2.csv", Array(B2), '\t' )

    println("Check B1*B2 = ", norm(B1 * B2))
    ToroidalComplex(Nx, Ny, nodes, edges, faces, B1, B2)
end


function split_state(tc, Ψ)
    N0 = size(tc.B1, 1)
    N1 = size(tc.B1, 2)
    N2 = size(tc.B2, 2)

    x = Ψ[1:N0]
    y = Ψ[N0+1:N0+N1]
    z = Ψ[N0+N1+1:end]

    return x, y, z
end


function plot_state_on_torus(tc, Ψ; R=3.0, r=1.0)
    x, y, z = split_state(tc, Ψ)

    Nx, Ny = tc.Nx, tc.Ny
    coords = Vector{Point3f}(undef, length(tc.nodes))

    # serialización de los datos
    writedlm("nodes_idx.csv", Array(tc.nodes), '\t')
    writedlm("edges_idx.csv", Array(tc.edges), '\t')
    writedlm("faces_idx.csv", Array(tc.faces), '\t')

    for (idx, (i, j)) in enumerate(tc.nodes)
        φ = 2π * i / Nx
        θ = 2π * j / Ny
        X = (R + r * cos(θ)) * cos(φ)
        Y = (R + r * cos(θ)) * sin(φ)
        Z = r * sin(θ)
        coords[idx] = Point3f(X, Y, Z)
    end

    fig = Figure(backgroundcolor=:white)
    ax = LScene(fig[1, 1], show_axis=false)

    # edges
    for (e, (tail, head)) in enumerate(tc.edges)
        amp = abs(y[e])
        lines!(ax,
            [coords[tail], coords[head]],
            linewidth=2.5,
            color=amp)
    end

    scatter!(ax,
        coords,
        markersize=18,
        color=abs.(x))

    fig
end



function plot_individual_state(tc, Ψ)
    N0 = size(tc.B1, 1)
    N1 = size(tc.B1, 2)
    N2 = size(tc.B2, 2)

    f = Figure()

    ax = Axis(f[1, 1],
        xlabel="Time",
        ylabel="Amplitude",
    )

    data = Matrix{ComplexF64}(undef, length(Ψ.u), N0 + N1 + N2)

    for i in 1:length(Ψ.u)
        data[i, :] = Ψ.u[i]
    end

    for (i, row) in enumerate(eachcol(data))
        lines!(ax, abs.(row))
    end

    return f
end


function build_dirac(tc::ToroidalComplex)
    B1 = tc.B1
    B2 = tc.B2

    N0, N1 = size(B1)
    _, N2 = size(B2)

    D = [
        spzeros(N0, N0) B1 spzeros(N0, N2);
        B1' spzeros(N1, N1) B2;
        spzeros(N2, N0) B2' spzeros(N2, N2)
    ]

    return sparse(D)
end


function build_topological_dirac(tc::ToroidalComplex, γ01::Float64, γ11::Float64, γ12::Float64, γ22::Float64)
    B1 = tc.B1
    B2 = tc.B2

    N0, N1 = size(B1)
    _, N2 = size(B2)

    D = [
        spzeros(N0, N0) B1*γ01 spzeros(N0, N2);
        B1'*γ11 spzeros(N1, N1) B2*γ12;
        spzeros(N2, N0) B2'*γ22 spzeros(N2, N2)
    ]

    return sparse(D)
end


function harmonic_modes(tc::ToroidalComplex)
    B1 = tc.B1
    B2 = tc.B2

    Δ1 = B1' * B1 + B2 * B2'

    vals, vecs = eigen(Matrix(Δ1))

    idx = findall(abs.(vals) .< 1e-8)

    return vals[idx], vecs[:, idx]
end


function stuart_landau_dirac!(dΨ, Ψ, p, t)
    μ, ω, σ, D = p

    dΨ .= (μ .+ im * ω) .* Ψ
    dΨ .-= abs2.(Ψ) .* Ψ
    dΨ .-= σ .* (D * Ψ)
end


function gts_stuart_landau()
    tc = ToroidalComplex(4, 2)

    # D = build_dirac( tc )
    D = build_topological_dirac(tc, 1.0, 1.0, 1.0, 1.0)

    # parámetros de Stuart Landau
    Ntot = size(D, 1)
    μ = 1.0
    ω = 2.0
    σ = 0.5
    p = (μ, ω, σ, D)

    # condiciones iniciales
    Random.seed!(123)
    Ψ0 = 0.8 * rand(ComplexF64, Ntot)

    prob = ODEProblem(stuart_landau_dirac!, Ψ0, (0.0, 30.0), p)
    sol = solve(prob, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=0.1)

    # fig = plot_state_on_torus(tc, sol[1]; R = 3.0, r = 1.0 )
    fig = plot_individual_state(tc, sol)
end


function gradient_dirac!(dΨ, Ψ, D, t)
    dΨ .= -1.0 * (Ψ .- 0.5) .- D * Ψ
end


function gts_gradient()
    tc = ToroidalComplex(16, 8)

    N0 = size(tc.B1, 1)
    N1 = size(tc.B1, 2)
    N2 = size(tc.B2, 2)

    γ0 = 0.1
    γ1 = 0.1
    D = build_topological_dirac(tc, γ0, γ1, γ0, γ1)

    U, S, V = svd(Array(tc.B1))
    @assert sum(S .< 1 / sqrt(γ0 * γ1)) == length(S) "Stability condition unreachable"

    Ntot = size(D, 1)
    # Ψ0 = Float64.( 1.0:Ntot )
    Ψ0 = 0.8 * rand(Float64, Ntot)

    prob = ODEProblem(gradient_dirac!, Ψ0, (0.0, 10.0), D)
    sol = solve(prob, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=0.1)

    dyn_nodes = Array{Float64}(undef, N0, length(sol.t))
    dyn_edges = Array{Float64}(undef, N1, length(sol.t))
    dyn_faces = Array{Float64}(undef, N2, length(sol.t))

    for (i, ci) in enumerate(eachcol(Array(sol)))
        dyn_nodes[:, i] = split_state(tc, ci)[1]
        dyn_edges[:, i] = split_state(tc, ci)[2]
        dyn_faces[:, i] = split_state(tc, ci)[3]
    end

    writedlm("dyn_nodes.csv", dyn_nodes, '\t')
    writedlm("dyn_edges.csv", dyn_edges, '\t')
    writedlm("dyn_faces.csv", dyn_faces, '\t')

    # fig = plot_state_on_torus(tc, sol[end]; R=3.0, r=1.0)
    fig = plot_individual_state(tc, sol)
    display(fig)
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

function consensus_time_behavior(tc::ToroidalComplex)
    affect!(integrator) = terminate!(integrator)
    cb = DiscreteCallback(condition, affect!)

    Random.seed!(1234)
    D = build_topological_dirac(tc, 0.1, 0.1, 0.1, 0.1)
    Ntot = size(D, 1)
    Ψ0 = 0.8 * rand(Float64, Ntot)

    γrange = LinRange(0.0, 0.33, 200)
    size_γr = length(γrange)
    consensus_t = Matrix{Float64}(undef, size_γr, size_γr)

    for (i, γ0) ∈ ProgressBar(enumerate(γrange))
        for (j, γ1) ∈ enumerate(γrange)
            D = build_topological_dirac(tc, γ0, γ1, γ0, γ1)
            prob = ODEProblem(gradient_dirac!, Ψ0, (0.0, 1000.0), D)
            sol = solve(prob, Tsit5(), reltol=1e-8, abstol=1e-8, saveat=0.1, callback=cb)
            consensus_t[i, j] = sol.t[end]
        end
    end

    return γrange, consensus_t
end

function plot_consensus_time()
    tc = ToroidalComplex(16, 8)
    γrange, T = consensus_time_behavior(tc)

    with_theme(theme_latexfonts()) do
        fig = Figure(fontsize=20, size=(500, 400))
        ax = Axis(fig[1, 1], xlabel=L"\gamma_0", ylabel=L"\gamma_1")
        hm = heatmap!(ax, γrange, γrange, log10.(T), interpolate=true, colormap=:inferno)
        Colorbar(fig[1, 2], hm, label=L"\log_{10}(t_c)")
        save("my_figure.pdf", fig)
        display(fig)
    end
end

plot_consensus_time()
