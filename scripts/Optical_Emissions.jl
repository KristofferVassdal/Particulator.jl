module Optical

using Particulator
const co = Particulator.co
using PyPlot
using JLD2
using LinearAlgebra
using Statistics

"""
Lists all snapshots from a saved run. Usually not called directly. 
"""
function list_snapshots(dir)
    found = Tuple{Int, String}[]
    for fn in readdir(dir)
        m = match(r"^snapshot_loop(\d+)\.jld2$", fn)
        isnothing(m) || push!(found, (parse(Int, m[1]), joinpath(dir, fn)))
    end
    sort!(found)
    return first.(found), last.(found)
end

"""
Main function to call when calculating the excitation rate. Requires the path to a run file. For one specific product, default N2*(C3Πu) 337.1 nm emissions. 
"""
function Excitation_Rate_Prod(dir; product= "N2*(C3Πu)", Emax=1.2e3*co.eV)
    Lxcat_path = joinpath(@__DIR__, "..", "data", "Cross_section_N2_O2.txt")
    Lxcat_file = open(Lxcat_path, "r")
    cross = parse_bolsigplus(Lxcat_file)
    colls = collision_table_from_lxcat(cross, SlowElectron, 0.0, Emax)
    j = findfirst(d -> get(d, :product, "") == product, cross)
    isnothing(j) && error("Process $product not found")

    Emin_grid, Emax_grid = first(colls.energy), last(colls.energy)
    loops, files = list_snapshots(dir)
    t = Float64[]
    R = Float64[]
    
    for file in files
        jldopen(file, "r") do f
            push!(t, f["t"])
            haskey(f, "slow_electron") || (push!(R, 0.0); return)
            g = f["slow_electron"]
            w = g["w"]
            E = g["K_eV"] .* co.eV
            Rk = 0.0
            for i in eachindex(w)
                E[i] < Emin_grid && continue           # below 0.1 eV: no C3Πu excitation
                pre = presample(colls, nothing, min(E[i], prevfloat(Emax_grid)))
                Rk += w[i] * rate(colls, j, pre)
        end
        push!(R, Rk)
    end
    end
    return(; loops, t, R)
end


"""
    runaway_threshold(efield, composition) -> ε_th [J]

Lowest kinetic energy at which the electric force eE exceeds the collisional friction F(ε) of an
electron, i.e. the lower root of F(ε) = eE on the falling branch of the friction curve. F is the
unrestricted Bethe–Bloch stopping power from `ContinuumLoss` (Tcut = Inf), with the same `nel` and
`I` as in swarm.jl. Returns `Inf` when E is below the break-even field (min F > eE): no runaways.
"""
function runaway_threshold(efield, composition; εlo = 1e3 * co.eV, εhi = 1e9 * co.eV)
    nN2, nO2 = composition["N2"], composition["O2"]
    nel = nN2 * 14 + nO2 * 16
    I   = (nN2 * 82 + nO2 * 95) * co.eV / (nN2 + nO2)
    cl  = ContinuumLoss(Float64(nel), Float64(I), Inf)     # Tcut = Inf -> full Møller loss
    F(ε) = Particulator.energy_loss(cl, ElectronState, ε)
    eE  = co.elementary_charge * abs(efield)

    grid = exp.(range(log(εlo), log(εhi), length = 400))
    Fs   = F.(grid)
    kmin = argmin(Fs)
    Fs[kmin] >= eE && return Inf                 # below break-even field
    Fs[1]    <= eE && return εlo                 # Bethe-Bloch not valid below εlo; clamp

    # F is decreasing on [εlo, ε_min]: bisect in log ε for F(ε) = eE
    a, b = log(grid[1]), log(grid[kmin])
    for _ in 1:60
        m = (a + b) / 2
        F(exp(m)) > eE ? (a = m) : (b = m)
    end
    return exp(b)
end

"""
    runaway_weight(g, ε_th; z1, z2, forward=false)

Total weight of the electrons in snapshot group `g` that are runaways: kinetic energy ≥ `ε_th` and
inside the field region `z1 < z < z2` (DoubleLayerField in swarm.jl; defaults match `Swarm.main`).
With `forward = true` they must also move along the electric force (+z for E along -z).
"""
function runaway_weight(g, ε_th; z1 = 0.0, z2 = 1e9, forward = false)
    K, x, p, w = g["K_eV"] .* co.eV, g["x"], g["p"], g["w"]
    sel = (K .>= ε_th) .& (z1 .< x[:, 3] .< z2)
    p2 = vec(sum(abs2, p;dims=2))
    gamma = sqrt.(1 .+ co.c^2 .* p2 / co.electron_mc2^2)
    vz = p[sel, 3] .* (1 ./ (co.electron_mass * gamma[sel]))
    forward && (sel .&= p[:, 3] .> 0)
    return sum(w[sel]; init = 0.0), vz
end


function Avalanche_Length(E)
    """Return the avalanche length in metres for a field in kV/m."""
    Eta_0 = 2.55e25
    Eta = 6.46e24
    n = Eta/Eta_0
    lambda_e = (7300)/(E-276)
    return lambda_e
end

function Excitation_Rate(dir; Emax=1.2e3*co.eV, z1 = 0.0, z2 = 1e9, forward = false)
    Lxcat_path = joinpath(@__DIR__, "..", "data", "Cross_section_N2_O2.txt")
    Lxcat_file = open(Lxcat_path, "r")
    cross = parse_bolsigplus(Lxcat_file)
    # N2+(B2Σu+) 391.4 nm EMISSION cross section (Itikawa 2006), units 1e-18 cm² = 1e-22 m².
    # Diagnostics only: this table must never be used for the MC run (already part of IONIZATION).
    cross_B = Dict(:kind      => "EXCITATION",
                   :target    => "N2",
                   :product   => "N2+(B2Σu+)",
                   :threshold => 18.75,
                   :data      => [[E, σ * 1e-22] for (E, σ) in B_Emission])
    push!(cross, cross_B)
    composition = Dict("N2" => co.nair * 0.79,
                                 "O2" => co.nair * 0.21)
    colls = collision_table_from_lxcat(cross, SlowElectron, 0.0, Emax, composition)
    
    #radiating = ["N2*(C3Πu)", "N2*(B3Πg)", "N2*(W3Δu)", "N2*(B'3Σu-)", "N2+(B2Σu+)"]
    radiating = ["N2*(C3Πu)", "N2+(B2Σu+)"]
    j_t  = findall(d -> d[:kind] == "EXCITATION" && get(d, :product, "") in radiating, cross)
    isempty(j_t) && error("No EXCITATION process found in Lxcat_path")
    iB = findfirst(j -> cross[j][:product] == "N2+(B2Σu+)", j_t)


    Emin_grid, Emax_grid = first(colls.energy), last(colls.energy)
    loops, files = list_snapshots(dir)
    isempty(files) && error("no snapshot files in $dir")
    # Field and gas are run parameters, identical in every snapshot
    ε_th = jldopen(first(files), "r") do f
        runaway_threshold(f["params/efield"], f["params/composition"])
    end
    @info "Runaway threshold: $(ε_th / co.eV / 1e3) keV"
    t = Float64[]
    R = Vector[]
    R_fastB = Float64[]
    n_RE = Float64[]
    vel = Float64[]
    nN2 = jldopen(f -> f["params/composition"]["N2"], first(files), "r")

    for file in files
        jldopen(file, "r") do f
            push!(t, f["t"])
            n_RRE, vel2 = runaway_weight(f["electron"], ε_th; z1, z2, forward)
            vel2 = mean(vel2)
            push!(vel, vel2)
            push!(n_RE, n_RRE)
            νB_fast = fast_B_rate(f["electron"], nN2)
            push!(R_fastB, νB_fast)
            if !haskey(f, "slow_electron")
                Rk = zeros(length(j_t))
                Rk[iB] += νB_fast
                push!(R, Rk)
                return
            end
            g = f["slow_electron"]
            w = g["w"]
            E = g["K_eV"] .* co.eV
            Rk = Float64[]
            for j in j_t
                Rk_t = 0
            for i in eachindex(w)
                E[i] < Emin_grid && continue           # below 0.1 eV: no C3Πu excitation
                pre = presample(colls, nothing, min(E[i], prevfloat(Emax_grid)))
                Rk_t += w[i] * sum(x -> rate(colls, x, pre), j)
                end
                push!(Rk, Rk_t)
        end
        Rk[iB] += νB_fast                              # add fast-electron 391.4 nm excitation
        push!(R, Rk)
    end
    end
    return(; loops, t, n_RE, ε_th, R, R_fastB, vel)
end

function main(dir)
    (; loops, t, n_RE, R, R_fastB, vel) = Excitation_Rate(dir)
    ν_m = [r[1] for r in R]
    v_n = [r[2] for r in R]
    @info "1N excitation rate: total $v_n s⁻¹, of which fast electrons $R_fastB s⁻¹"
    
    N_N = co.nair*0.79
    N_O = co.nair*0.21
    
    τ_m = 1/(2.7*10^(7) + N_N*10^(-17) + N_O*3*10^(-16))
    n_m = ν_m .* τ_m
    N_ph_m = 2.7*10^(7)*n_m
    
    τ_n = 1/(1.156*10^(7) + N_N*4.53*10^(-16) + N_O*7.36*10^(-16))
    n_n = v_n .* τ_n
    N_ph_n = 1.156*10^(7)*n_n

    N_ph = N_ph_m + N_ph_n

    @info "N_ph is $N_ph per second and we have $n_RE runaway electrons with RREA velocity $vel"
    
    λ_e = Avalanche_Length(430)
    Ph_per_RRE = N_ph ./ vel ./ n_RE
    
    @info "The number of optical photons per meter per runaway electron: $Ph_per_RRE"
end


A2u = 8.71e-17

const B_Emission = [   # (E [eV], σ [1e-18 cm²]) — must stay sorted in E
19   => 0.103,
19.2 => 0.205,
19.6 => 0.408,
20   => 0.608,
21   => 1.15 ,
22   => 1.68 ,
23   => 2.22 ,
24   => 2.77 ,
25   => 3.31 ,
26   => 3.86 ,
27   => 4.41 ,
30   => 6.10 ,
35   => 8.60 ,
40   => 10.3 ,
45   => 11.6 ,
50   => 12.5 ,
55   => 13.1 ,
60   => 13.6 ,
70   => 14.2 ,
80   => 14.6 ,
90   => 14.7 ,
100  => 14.8 ,
110  => 14.8 ,
120  => 14.7 ,
140  => 14.3 ,
160  => 13.9 ,
180  => 13.4 ,
200  => 12.9 ,
250  => 12.0 ,
300  => 11.1 ,
330  => 10.6 ,
400  => 9.53 ,
450  => 8.85 ,
500  => 8.33 ,
600  => 7.45 ,
700  => 6.74 ,
800  => 6.17 ,
900  => 5.70 ,
1000 => 5.3
]


# ---------------------------------------------------------------------------------------------
# Relativistic extrapolation of the N2+(B2Σu+) 391.4 nm emission cross section above the table.
#
# B2Σu+ ← X is dipole-allowed, so at high energy σ follows the relativistic Bethe–Fano form
#     σ β² = A [ ln(β²γ²) − β² + C ]
# i.e. σβ² is linear in x = ln(β²γ²) − β² (a "Fano plot"). A is a least-squares slope over the
# high-energy part of the Itikawa table (E ≥ Efit); C is then fixed so that the curve passes
# exactly through the last tabulated point, keeping σ continuous at the junction.
# ---------------------------------------------------------------------------------------------

const MC2_EV = co.electron_mc2 / co.eV

"β² and β²γ² for an electron with kinetic energy `K_eV` (eV)."
function beta2(K_eV)
    τ = K_eV / MC2_EV
    b2g2 = τ * (τ + 2)
    return b2g2 / (1 + τ)^2, b2g2
end

"Fit (A [1e-18 cm²], C) of the Bethe–Fano form to `table` for E ≥ `Efit` eV."
function fano_fit(table; Efit = 300.0)
    pts = [(E, σ) for (E, σ) in table if E >= Efit]
    x = [(b = beta2(E); log(b[2]) - b[1]) for (E, _) in pts]
    y = [σ * beta2(E)[1] for (E, σ) in pts]
    A = cov(x, y) / var(x)
    Elast, σlast = last(table)
    β2, b2g2 = beta2(Elast)
    C = σlast * β2 / A - (log(b2g2) - β2)
    return A, C
end

const FANO_B = fano_fit(B_Emission)

"""
    sigma_B(E_eV) -> σ [m²]

391.4 nm emission cross section: log-log interpolation of the Itikawa table up to 1 keV,
relativistic Bethe–Fano extrapolation (`FANO_B`) above.
"""
function sigma_B(E_eV)
    Es = first.(B_Emission)
    E_eV < first(Es) && return 0.0
    if E_eV > last(Es)
        A, C = FANO_B
        β2, b2g2 = beta2(E_eV)
        return A * (log(b2g2) - β2 + C) / β2 * 1e-22
    end
    k = min(searchsortedlast(Es, E_eV), length(Es) - 1)
    (E1, s1), (E2, s2) = B_Emission[k], B_Emission[k + 1]
    return exp(log(s1) + log(s2 / s1) * log(E_eV / E1) / log(E2 / E1)) * 1e-22
end

"""
    fast_B_rate(g, nN2) -> Σ w n_N2 σ_B(E) v  [s⁻¹]

391.4 nm emission rate from the fast (`electron`) population in snapshot group `g`. These
electrons have no excitation channel in the MC, so this contribution is otherwise missing.
(C3Πu is spin-forbidden, σ ∝ E⁻³, so its fast-electron contribution is negligible.)
"""
function fast_B_rate(g, nN2)
    Rk = 0.0
    for (K, w) in zip(g["K_eV"], g["w"])
        β2, _ = beta2(K)
        Rk += w * nN2 * sigma_B(K) * co.c * sqrt(β2)
    end
    return Rk
end


end