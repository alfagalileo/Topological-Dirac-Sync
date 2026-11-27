
# Distributed Optimization over Simplicial Complexes via Topological Dirac Synchronization

<p align="center">
  <a href="https://arxiv.org/abs/2610.22628">
    <img src="https://img.shields.io/badge/arXiv-2610.22628-b31b1b?style=flat-square&logo=arxiv" alt="arXiv"/>
  </a>
  <img src="https://img.shields.io/badge/Julia-1.12-9558B2?style=flat-square&logo=julia" alt="Julia"/>
  <img src="https://img.shields.io/badge/Asymptote-3D%20figures-orange?style=flat-square" alt="Asymptote"/>
  <img src="https://img.shields.io/badge/License-GPL--3.0-blue?style=flat-square" alt="License"/>
  <img src="https://img.shields.io/badge/Status-Preprint-yellow?style=flat-square" alt="Status"/>
</p>

---

## 📄 Paper

**Title:** Distributed Optimization over Simplicial Complexes via Topological Dirac Synchronization

**Authors:** Christian D. Rodríguez-Camargo, Andrés F. Urquijo-Rodríguez, Eduardo Mojica-Nava

**Preprint:** [arXiv:2610.22628](https://arxiv.org/abs/2610.22628)

> **Summary:** We propose a distributed optimization framework (DOSC) for systems with higher-order interactions modeled as simplicial or cell complexes. Each cell (node, edge, face) follows the gradient flow of a strongly convex local objective, and neighbouring cells of different dimension are coupled through the weighted **topological Dirac operator**. The synchronized equilibrium coincides with the minimizer of the aggregate cost, with no Lagrange multipliers, dual variables or saddle-point dynamics. In the isotropic case a Master Stability Function analysis yields a local stability condition, and a weighted Lyapunov argument gives global exponential convergence at the same rate. A topological admissibility condition guarantees invariance of the synchronization manifold, with no counterpart in graph-based methods.

This work continues our previous studies on distributed optimization over multilayer structures:

- [Consensus-based-Distributed-Optimization](https://github.com/alfagalileo/Consensus-based-Distributed-Optimization) — multiplex networks via the supra-Laplacian (IEEE TNSE, 2024).
- [Consensus-Multilayers](https://github.com/alfagalileo/Consensus-Multilayers) — multilayer networks via tensor-Laplacian dynamics (IEEE Systems Journal, 2025).

Here the pairwise (graph) Laplacian is replaced by the Dirac operator of a complex, so that signals living on nodes, edges and faces optimize **jointly**.

---

## 🗂️ Repository Structure

```
.
├── README.md
├── LICENSE
├── Project.toml                      # Julia dependencies
├── Manifest.toml                     # Exact environment (Julia 1.12.5)
├── .gitignore
│
├── eulerian-cycle/                   # K = 1 complex: 9-node Eulerian cycle
│   ├── Loop.jl                       # Dynamics + snapshots data (Figs. 2–3)
│   ├── Loop_tdo_validation.jl        # (γ₀, γ₁) sweep, rate vs. theory, Monte Carlo (Fig. 4)
│   └── Plot.asy                      # Asymptote rendering of node/edge snapshots (Fig. 2)
│
├── torus-homogeneous/                # K = 2 complex: square lattice tessellation of the torus (SLTT)
│   ├── Torus-GDS.jl                  # Dynamics on the 16×8 SLTT, identical local costs (Fig. 5)
│   ├── Torus_tdo_validation.jl       # (γ₀, γ₁) sweep, rate vs. theory, Monte Carlo (Fig. 6)
│   ├── plot-torus.asy                # 3D snapshot of node/edge/face signals on the torus
│   └── animate-torus.asy             # Multipage PDF animation of the same dynamics
│
├── torus-heterogeneous/              # SLTT with dimension-dependent local costs
│   ├── Torus-GDS.jl                  # Multi-resource dynamics + consensus-time landscape (Figs. 7–8)
│   ├── plot-torus.asy
│   └── animate-torus.asy
│
└── figures/                          # Figures as they appear in the manuscript
    ├── eulerian-cycle/
    ├── torus-homogeneous/
    └── torus-heterogeneous/
```

---

## 🔬 Overview

### Oriented complex and weighted Dirac operator

A $K$-dimensional oriented complex with $N_0$ nodes, $N_1$ edges and $N_2$ faces is encoded by its incidence (boundary) matrices $B_1 \in \mathbb{R}^{N_0\times N_1}$ and $B_2 \in \mathbb{R}^{N_1\times N_2}$, with $B_1 B_2 = 0$. The topological signal stacks the cell states,

$$z = (\theta,\ \phi,\ \psi) \in \mathbb{R}^{N_0 + N_1 + N_2},$$

and the cells interact through the **weighted topological Dirac operator**

$$
\mathcal{D} =
\begin{pmatrix}
0 & \gamma_0 B_1 & 0 \\
\gamma_1 B_1^{\top} & 0 & \gamma_0 B_2 \\
0 & \gamma_1 B_2^{\top} & 0
\end{pmatrix},
$$

where $\gamma_0$ weights the boundary maps (edge → node, face → edge) and $\gamma_1$ the coboundary maps (node → edge, edge → face). For $K = 1$ only the upper-left $2\times 2$ block survives.

### DOSC dynamics

Each cell $\sigma$ of dimension $k$ holds a strongly convex local cost $F_k^\sigma$, and the whole complex evolves as

$$\dot z = -\nabla F(z) - \mathcal{D}\, z, \qquad F(z) = \sum_{k}\sum_{\sigma} F_k^\sigma(z_k^\sigma).$$

Under the admissibility condition $\mathcal{D}\hat U = 0$ the equilibrium is the synchronized optimum $\Phi^\ast = \hat U \otimes z^\ast$. In the isotropic case ($\nabla^2 F = \nu I$) the equilibrium is exponentially stable whenever

$$\gamma_0\gamma_1 < \frac{\nu^2}{b_{\max}^2}, \qquad \kappa = \nu - b_{\max}\sqrt{\gamma_0\gamma_1},$$

with $b_{\max}$ the largest singular value of $B_1, B_2$ and $\kappa$ the convergence rate. The consensus time $t_c$ is the first time at which $\lVert z(t) - \Phi^\ast\rVert < 10^{-3}$.

### Experiments implemented

**1. Eulerian cycle, $K=1$** (`eulerian-cycle/`)

`LoopGraph(N)` builds an oriented $N$-cycle and its $B_1$. `Loop.jl` integrates the node–edge dynamics with local costs $\tfrac12(x - z^\ast)^2$, exports the trajectories to `dyn_nodes.csv` / `dyn_edges.csv` and plots their time evolution. `Loop_tdo_validation.jl` maps $\log_{10} t_c$ over $(\gamma_0,\gamma_1)$, compares the numerical asymptotic rate (log-linear fit of the residual tail) with $\kappa$, and runs a Monte Carlo over random initial conditions.

**2. Homogeneous SLTT, $K=2$** (`torus-homogeneous/`)

`ToroidalComplex(Nx, Ny)` builds the square lattice tessellation of the torus ($16\times 8$: $N_0 = 128$, $N_1 = 256$, $N_2 = 128$, $b_{\max} = 2\sqrt{2}$) and checks $B_1 B_2 = 0$. All cells share the same quadratic cost ($\nu = 1$). `Torus_tdo_validation.jl` performs the same three diagnostics as for the cycle: consensus-time landscape, residual map $\kappa_{\rm num} - \kappa_{\rm theory}$ and the collapse of the rate onto $\nu - b_{\max}\sqrt{\gamma_0\gamma_1}$. `Torus-GDS.jl` also contains an exploratory Stuart–Landau–Dirac oscillator model (`gts_stuart_landau`) and the harmonic modes of the Hodge Laplacian $L_1$ (`harmonic_modes`), not used in the manuscript.

**3. Heterogeneous SLTT — multi-resource model** (`torus-heterogeneous/`)

Same complex, but the Hessian depends on the cell dimension (coefficient vector `coeff = [1 on nodes; 2 on edges; 3 on faces]`), modelling generation (nodes), flows (edges) and circulations (faces). Because the coupling is no longer isotropic, the consensus-time landscape loses its symmetry about the diagonal $\gamma_0 = \gamma_1$.

---

## ⚙️ Installation

### Prerequisites

- [Julia](https://julialang.org/downloads/) 1.12 (the `Manifest.toml` was generated with Julia 1.12.5)
- (Optional) [Asymptote](https://asymptote.sourceforge.io/) ≥ 2.80 with a LaTeX distribution, to render the 3D snapshots of the complexes

### Setup

```bash
git clone https://github.com/alfagalileo/Topological-Dirac-Sync.git
cd Topological-Dirac-Sync
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

### Dependencies

| Package | Role |
|---|---|
| `OrdinaryDiffEq` | ODE solvers (`Tsit5`, `Vern9`) |
| `DiffEqBase`, `DiffEqCallbacks` | Discrete callbacks that stop the integration at consensus (`terminate!`) |
| `SparseArrays`, `LinearAlgebra` | Incidence matrices, Dirac operator, singular values / spectra |
| `CairoMakie`, `LaTeXStrings` | Time series, heatmaps and histograms (PDF output) |
| `DelimitedFiles` | Export of trajectories and cell indices to `.csv` (read by Asymptote) |
| `Random`, `Statistics` | Seeded initial conditions and Monte Carlo statistics |
| `ProgressBars` | Progress bars for the parameter sweeps |

---

## 🚀 Usage

All scripts write their output (`.csv`, `.pdf`) to the **current working directory**, and the Asymptote files read the `.csv` files from that same directory. Run each experiment from inside its folder:

```bash
cd eulerian-cycle
julia --project=.. Loop.jl
```

### Eulerian cycle

```julia
include("Loop.jl")             # runs gts_gradient() and plot_consensus_time()

gts_gradient()                 # 9-node cycle, γ₀ = γ₁ = 0.1, t ∈ [0, 10]
                               #   → dyn_nodes.csv, dyn_edges.csv, plot1.pdf
plot_consensus_time()          # t_c along the diagonal γ₀ = γ₁ ∈ [0, 0.33]

include("Loop_tdo_validation.jl")   # runs main()
gamma_sweep(; N=9, ng=100, gmax=0.33, nu=1.0, zstar=0.5)
monte_carlo(; N=9, M=500, g0=0.2, g1=0.2)
#   → sweep_TDO.pdf, montecarlo_TDO.pdf
```

Snapshots of the cycle (Fig. 2):

```bash
asy Plot.asy                   # uses nodes_idx.csv, edges_idx.csv, dyn_*.csv
```

### Homogeneous torus

```julia
include("Torus-GDS.jl")
gts_gradient()                 # 16×8 SLTT, γ₀ = γ₁ = 0.1 → dyn_nodes/edges/faces.csv
plot_consensus_time()          # 200×200 (γ₀, γ₁) landscape of t_c

include("Torus_tdo_validation.jl")
gamma_sweep(; Nx=16, Ny=8, ng=100, gmax=0.33)   # → torus_gamma_sweep.pdf
monte_carlo(; Nx=16, Ny=8, M=300, g0=0.1, g1=0.1) # → torus_montecarlo.pdf
```

```bash
asy plot-torus.asy             # snapshot at the frame index `i` set in the file
asy animate-torus.asy          # multipage PDF animation
```

`plot_state_on_torus(tc, Ψ)` gives a quick interactive preview of a state in Makie, without Asymptote.

### Heterogeneous torus

```julia
include("Torus-GDS.jl")        # runs plot_consensus_time()
gts_gradient()                 # coefficients (1, 2, 3) on nodes, edges, faces
```

> ⚠️ The full $(\gamma_0, \gamma_1)$ sweeps on the torus (200 × 200 integrations of a 512-dimensional system) take a while. Reduce `γrange` or `ng` for a quick test.

---

## 📊 Reproducing Paper Figures

| Figure | Content | Script → entry point | Rendering |
|---|---|---|---|
| Fig. 1 | Oriented simplicial complex (conventions) | — (schematic) | — |
| Fig. 2 | Snapshots of topological consensus on the Eulerian cycle | `eulerian-cycle/Loop.jl` → `gts_gradient()` | `Plot.asy` |
| Fig. 3 | Time evolution of node and edge signals | `eulerian-cycle/Loop.jl` → `gts_gradient()` | CairoMakie |
| Fig. 4 | Cycle diagnostics vs. $(\gamma_0,\gamma_1)$: $t_c$, rate residual, rate vs. $\gamma_0\gamma_1$ | `eulerian-cycle/Loop_tdo_validation.jl` → `gamma_sweep()` | CairoMakie |
| Fig. 5 | Snapshots of node/edge/face signals on the homogeneous SLTT | `torus-homogeneous/Torus-GDS.jl` → `gts_gradient()` | `plot-torus.asy` |
| Fig. 6 | Same diagnostics as Fig. 4 for the homogeneous SLTT | `torus-homogeneous/Torus_tdo_validation.jl` → `gamma_sweep()` | CairoMakie |
| Fig. 7 | Snapshots of the heterogeneous (multi-resource) SLTT | `torus-heterogeneous/Torus-GDS.jl` → `gts_gradient()` | `plot-torus.asy` |
| Fig. 8 | Asymmetric consensus-time landscape, heterogeneous SLTT | `torus-heterogeneous/Torus-GDS.jl` → `plot_consensus_time()` | CairoMakie |

The `figures/` folder contains the PDFs as used in the manuscript.

---

## 🔑 Key Parameters

| Symbol | Code variable | Description |
|---|---|---|
| $\gamma_0$ | `γ0`, `γ01`, `g0` | Weight of the boundary maps $B_1, B_2$ |
| $\gamma_1$ | `γ1`, `γ11`, `g1` | Weight of the coboundary maps $B_1^\top, B_2^\top$ |
| $\nu$ | `nu` | Strong-convexity constant (Hessian of the local costs) |
| $z^\ast$ | `zstar` | Local optimum ($z^\ast = 0.5$ in the scripts) |
| $b_{\max}$ | `bmax`, `spectral_radius(tc)` | Largest singular value of $B_1, B_2$ |
| $\kappa$ | `kappa`, `kt` | Theoretical rate $\nu - b_{\max}\sqrt{\gamma_0\gamma_1}$ |
| $t_c$ | `consensus_t`, `tcg`, `tcs` | Consensus time |
| $N$, $N_x \times N_y$ | `N`, `Nx`, `Ny` | Size of the cycle / of the torus lattice |
| — | `coeff` | Dimension-dependent Hessian (heterogeneous model) |

---

## 📝 Citation

If you use this code, please cite:

```bibtex
@misc{RodriguezCamargo2026Dirac,
  title         = {Distributed Optimization over Simplicial Complexes via Topological Dirac Synchronization},
  author        = {Rodr{\'i}guez-Camargo, Christian D. and Urquijo-Rodr{\'i}guez, Andr{\'e}s F. and Mojica-Nava, Eduardo},
  year          = {2026},
  eprint        = {2610.22628},
  archivePrefix = {arXiv},
  url           = {https://arxiv.org/abs/2610.22628}
}
```

Related works:

```bibtex
@article{RodriguezCamargo2024Multiplex,
  title   = {Consensus-based Distributed Optimization for Multi-agent Systems over Multiplex Networks},
  author  = {Rodr{\'i}guez-Camargo, Christian D. and Urquijo-Rodr{\'i}guez, Andr{\'e}s F. and Mojica-Nava, Eduardo},
  journal = {IEEE Transactions on Network Science and Engineering},
  year    = {2024}
}

@article{RodriguezCamargo2025Multilayer,
  title   = {Distributed Optimization in Multilayer Networks via Tensor-Laplacian Dynamics},
  author  = {Rodr{\'i}guez-Camargo, Christian D. and Urquijo-Rodr{\'i}guez, Andr{\'e}s F. and Mojica-Nava, Eduardo},
  journal = {IEEE Systems Journal},
  year    = {2025},
  doi     = {10.1109/JSYST.2025.3640067}
}
```

---

## 👥 Authors

- **Christian D. Rodríguez-Camargo** — Department of Physics and Astronomy, University College London, UK; Department of Physics, Universidad Nacional de Colombia
- **Andrés F. Urquijo-Rodríguez** — Department of Physics, Universidad Nacional de Colombia
- **Eduardo Mojica-Nava** (corresponding author) — Department of Electrical and Electronics Engineering, Universidad Nacional de Colombia

## 📬 Contact

Questions and bug reports are welcome through [GitHub Issues](https://github.com/alfagalileo/Topological-Dirac-Sync/issues) or directly with the corresponding author.

## 📜 License

This project is distributed under the GNU General Public License v3.0; see [`LICENSE`](LICENSE).
