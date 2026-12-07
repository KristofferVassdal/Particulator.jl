# Particulator.jl

**Particulator.jl** is a 3D relativistic Monte Carlo particle transport code in Julia. It simulates coupled populations of **electrons ($e^-$)**, **positrons ($e^+$)** and **photons ($\gamma$, X-rays and gamma rays)** that propagate and multiply in a gas under electric and magnetic fields.

This repository is a fork of [aluque/Particulator.jl](https://github.com/aluque/particulator.jl). On top of the original high-energy code it adds a **low-energy (slow) electron population** that follows electrons from 1 keV down to 0.1 eV using LXCat/BOLSIG+ cross sections. This makes it possible to compute the full electron energy spectrum of a runaway avalanche, from MeV energies down to the eV range, and the optical emissions it produces. See [Differences from the original Particulator](#differences-from-the-original-particulator) for the full list of changes.

Typical applications:
* **Relativistic Runaway Electron Avalanches (RREAs)** in thunderstorm electric fields
* **Terrestrial Gamma-ray Flashes (TGFs)** and **thunderstorm gamma-ray glows**
* **Relativistic feedback** driven by backward-propagating positrons and bremsstrahlung gamma rays
* **Low-energy electron spectra and optical emissions** (N₂ 2P 337 nm, N₂⁺ 1N 391.4 nm) produced by RREAs

## Installation

Requires **Julia 1.11** or later. Clone the repository and install the package dependencies:

```bash
git clone https://github.com/KristofferVassdal/Particulator.jl
cd Particulator.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The scripts in `scripts/` (including `swarm.jl`) have their own environment with plotting and I/O packages (PyPlot, JLD2, StatsBase, ...). This environment loads Particulator from the parent folder (`path = ".."`), so it always uses your local copy of the source. Install it once:

```bash
julia --project=scripts -e 'using Pkg; Pkg.instantiate()'
```

PyPlot needs a Python installation with `matplotlib`. If none is found, PyCall installs a private Conda environment the first time PyPlot is loaded.

To run the test suite:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

## Running a simulation: `scripts/swarm.jl`

The main entry point is the `Swarm` module in [`scripts/swarm.jl`](scripts/swarm.jl). It sets up a RREA in air with all four populations (electrons, slow electrons, photons and positrons), runs it in loops, and writes snapshots of every population to disk. Read this file as a template when you set up your own simulations.

Always start Julia with several threads. Particle advancement is parallelised with Polyester.jl:

```bash
julia --project=scripts --threads=auto
```

Then, from the REPL:

```julia
julia> include("scripts/swarm.jl")     # or includet(...) with Revise.jl to pick up edits
julia> res = Swarm.main()              # default run
julia> res = Swarm.main(efield = 5e5, nloops = 20, seed = 1)   # change any keyword
```

You can also run the defaults directly from the shell:

```bash
julia --project=scripts --threads=auto scripts/swarm.jl
```

### What `Swarm.main` does

1. Builds the collision tables: the relativistic tables for electrons, positrons and photons (see [Physics](#physics-and-numerical-methods)), and an LXCat table for slow electrons read from `data/Cross_section_N2_O2.txt`.
2. Starts `n_init_particles` electrons at `init_energy` at the origin, moving along $+z$, in a uniform field $E_z = -$`efield` between `z1` and `z2`.
3. Runs `nloops` loops of `tstep` seconds each. Between loops, the electron population is reduced to `ntarget` particles by Russian roulette (and photons to `ntarget_ph`).
4. Adds the slow-electron population only for the **last three loops** (from loop `max(1, nloops - 2)` on). Until then, electrons below `Zero_cut` (1 keV) are dropped. This lets the high-energy avalanche reach a steady spectrum cheaply before the expensive low-energy tail is followed.
5. After every loop, appends the particle counts and wall time to `loop_log.csv`. Once slow electrons are active (and always on the last loop), it writes a snapshot file `snapshot_loopNNN.jld2`.

Output goes to `runs/swarm_<yyyymmdd_HHMMSS>/` (git-ignored). Each snapshot has one group per population (`electron`, `photon`, `positron`, `slow_electron`) with columns `x` (n×3, m), `p` (n×3, kg m/s; `v` in m/s for slow electrons), `w`, `t` (s) and `K_eV`, plus the run parameters under `params/`.

`main` returns a `NamedTuple` of all its local variables, so you can inspect the final state in the REPL, for example `res.electrons`, `res.slow_electrons`, `res.mpopl` or `res.outdir`.

### Main keyword arguments

| Keyword | Default | Meaning |
| :-- | :-- | :-- |
| `n_init_particles` | `2000` | Number of seed electrons |
| `init_energy` | `7e6 * co.eV` | Kinetic energy of the seed electrons |
| `efield` | `4.3e5` | Field magnitude (V/m); applied along $-z$, so electrons accelerate toward $+z$ |
| `z1`, `z2` | `0.0`, `1e9` | Field region $z_1 < z < z_2$ (m) |
| `dt` | `2.5e-11` | Timestep (s) |
| `tstep`, `nloops` | `1e-7`, `13` | Duration of one loop (s) and number of loops |
| `ntarget` | `30000` | Electron count kept by roulette between loops |
| `ntarget_ph` | `30000` | Roulette target applied to photons between loops |
| `Kthresh` | `1e5 * co.eV` | Energy cut for photons and positrons, and $T_{\text{cut}}$ of the positron continuous loss |
| `Zero_cut` | `1000 * co.eV` | Energy cut of the relativistic electrons and handover energy to slow electrons |
| `safety` | `1.15` | Safety factor of the null-collision rate bounds |
| `maxp` | `80_000_000` | Maximum number of particles per population |
| `zwall` | `nothing` | If set, records particles that cross the plane $z =$ `zwall` (`WallCallback`) |
| `seed`, `save_every`, `outdir`, `composition` | | Random seed, snapshot interval, output folder, gas densities |

The slow-electron population is created inside `main` with an energy cut of 0.1 eV and a kill-at-birth threshold of 100 eV (see [Slow electrons](#5-slow-electrons-and-the-low-energy-handover)).

### Post-processing

`swarm.jl` also contains plotting helpers that read a run folder:

```julia
julia> Swarm.plot_snapshots(res.outdir)          # energy spectra of every snapshot, coloured by time
julia> Swarm.plot_snapshots("runs/swarm_20261125_143946";
                            references = ["Xu et al., 4.3 kV/cm" => "data/Xu_4p3kVcm_extracted.csv"])
julia> Swarm.plotspec(res.electrons, res.slow_electrons)   # spectrum of the in-memory populations
```

By default, the spectra are normalised to the electron weight between 1 and 100 MeV. Use `norm_range = nothing` to plot raw weighted counts.

[`scripts/Optical_Emissions.jl`](scripts/Optical_Emissions.jl) (module `Optical`) computes optical emissions from a run folder. It evaluates the N₂(C³Πᵤ) 337 nm and N₂⁺(B²Σᵤ⁺) 391.4 nm excitation rates from the slow-electron snapshots, applies radiative and collisional quenching, and reports the number of photons per metre per runaway electron:

```julia
julia> include("scripts/Optical_Emissions.jl")
julia> Optical.main("runs/swarm_20261125_143946")
```

### Units

All inputs and outputs are in **SI units**: length in m, time in s, energy in J, momentum in kg·m/s, electric field in V/m, magnetic field in T and number density in m⁻³.

The module `Particulator.Constants` (usually aliased as `const co = Particulator.co`) provides constants and conversions, for example:
* `co.eV`: $1.6021766\times 10^{-19}$ J (multiply a value in eV by `co.eV` to get joules)
* `co.nair`: $2.6867811\times 10^{25}$ m⁻³ (air molecular density at STP)
* `co.c`, `co.electron_mass`, `co.elementary_charge`, `co.electron_mc2`, `co.r_e`, `co.a_0`, `co.fine_structure`

## Differences from the original Particulator

The upstream code tracks relativistic electrons down to an energy cut (typically a few keV) and then drops them. This fork keeps following those electrons as **slow electrons** so the low-energy part of the spectrum is resolved. The changes are:

**Slow-electron population (`src/slow-electron.jl`)**
* `SlowElectronState` now has a time field `t` and a rate bound `r`, like the other particle states, so slow electrons can share a `MultiPopulation` and the null-collision loop with the other populations.
* Slow electrons use relativistic kinematics: the kinetic energy is $(\gamma - 1)m_e c^2$ and speeds come from $\gamma$. They are advanced by the same `RK2Pusher` as the other charged particles, and `ElectromagneticField` now acts on them.
* Slow-electron ionization (`Ionization`) samples an RBEB orbital, the secondary energy and the Lehtinen (1999) emission angles, as for relativistic electrons. The original split the available energy equally between the two electrons and emitted them isotropically.
* New `has_slow(mpopl)`, which tells whether a `MultiPopulation` contains a `:slow_electron` population.

**Runtime handover between electron populations (`src/mixed_population.jl`, `src/run.jl`, `src/slow-electron.jl`)**
* When a slow population is present, relativistic electrons below the electron energy cut (`Zero_cut`, 1 keV in `swarm.jl`) are converted into slow electrons instead of being dropped. Slow electrons that gain more than the cut in the field are converted back.
* The conversion also applies to secondaries: a new electron from ionization, bremsstrahlung, Compton scattering, photoabsorption or pair production that is born below the cut goes straight into the slow population (`add_new!`).
* `run!` performs the handover after every step and applies a weight-window roulette to slow electrons below 2 eV, capping them at `window_thresh` super-particles (`roulette_window!`, keyword of `run!`, default 500 000). 

**LXCat / BOLSIG+ cross sections (`src/lxcat.jl`, `src/collision_table.jl`)**
* `parse_bolsigplus(io)` reads a BOLSIG+ cross-section file. It is a Julia translation of the parser in Alejandro Luque's `bolos` package and supports `EFFECTIVE`, `ELASTIC`, `MOMENTUM`, `EXCITATION`, `IONIZATION`, `ATTACHMENT` and `THREE` (three-body attachment) blocks.
* `collision_table_from_lxcat(cross, SlowElectron, Fdt, Emax, composition; safety)` builds a slow-electron `CollisionTable` on a log grid from 0.1 eV to `Emax`. It interpolates the cross sections log-log, subtracts the inelastic processes from `EFFECTIVE` to get the elastic part, converts three-body attachment to a two-body rate, and computes the rate bound over the energy window reachable in one step. `composition` is a `Dict` of molecular densities (m⁻³) with keys `"N2"` and `"O2"`; other targets default to `co.nair`.
* `data/Cross_section_N2_O2.txt` holds the N₂/O₂ cross sections used by `swarm.jl`, including three-body O₂ attachment.

**Population control (`src/population.jl`)**
* `Population(maxp, particles, collisions, energy_cut, cull)` takes a new optional `cull` threshold. A particle born with kinetic energy $K <$ `cull` survives with probability $p = \max(10^{-2}, K/\text{cull})$, and its weight is raised to $w/p$ (kill at birth). This removes the many sub-100 eV secondaries without biasing the weighted spectrum.
* `add_particle!` now rejects only particles strictly below the energy cut (`<` instead of `<=`).

**Smaller changes**
* `run!(...; t0 = 0.0, ...)` takes a start time, so a simulation can be continued in loops as `swarm.jl` does.
* `RBEB` returns a null outcome when the electron energy is below the orbital binding energy, instead of failing.
* New exports: `SlowElectron`, `SlowElectronState`, `Excitation`, `Ionization`, `Elastic`, `Attachment`, `collision_table_from_lxcat`, `load_lxcat`, `parse_bolsigplus`, `has_slow`, `presample`, `rate`.
* A new test suite in `test/` (`physics.jl`, `transport.jl`) covers kinematics, stopping power, collision tables, the LXCat table, slow-electron processes, kill at birth, roulette and splitting, pushers and the electron/slow-electron handover, plus an end-to-end `run!` with all four populations.
* New scripts: `scripts/swarm.jl` (rewritten, see above), `scripts/Optical_Emissions.jl` (optical yields compared with Xu et al.) and `scripts/Field_Forcing.jl` (an example of a custom Lorentz-force forcing). `data/Xu_4p3kVcm_extracted.csv` is a digitised reference spectrum at 4.3 kV/cm.

## Repository Structure

* `src/`: package source.
  * `electron.jl`, `positron.jl`, `photon.jl`, `particledefs.jl`: relativistic kinematics and state definitions.
  * `slow-electron.jl`: slow-electron state, LXCat processes (`Elastic`, `Excitation`, `Ionization`, `Attachment`) and the conversion of electrons to slow electrons.
  * `relativistic_coulomb.jl`, `rbeb.jl`, `moller.jl`, `seltzer.jl`: electron scattering, ionization and bremsstrahlung.
  * `bhaba.jl`, `anihilation.jl`: positron ionization and annihilation.
  * `photo_electric.jl`, `static_sandia_data.jl`, `atomic_shells.jl`, `compton.jl`, `bethe_heitler.jl`: photon absorption, scattering and pair production.
  * `continuum.jl`: restricted Bethe-Bloch stopping power (`ContinuumLoss`, `ChebContinuumLoss`).
  * `field.jl`, `pusher.jl`: field geometries, forcings and `RK2Pusher`.
  * `cheby.jl`, `collision_table.jl`, `collisions.jl`: Chebyshev interpolation, collision tables (including `collision_table_from_lxcat`) and null-collision sampling.
  * `population.jl`, `mixed_population.jl`, `callback.jl`, `run.jl`: population management, roulette, splitting and culling, electron handover, callbacks and the main loop.
  * `lxcat.jl`: BOLSIG+ parser and LXCat loader. `zhelezniak_photon.jl`: Zhelezniak photoionization photons.
* `scripts/`: simulation and analysis scripts with their own Julia environment (`swarm.jl`, `Optical_Emissions.jl`, `Field_Forcing.jl`, and the older `beam.jl`).
* `dev/`: development scripts from the original repository (`dev/swarm.jl`, `dev/withplot.jl` for live GLMakie plotting). They do not use slow electrons.
* `data/`:
  * `brem_SB/`: Seltzer-Berger bremsstrahlung tables (`br1` to `br100`).
  * `xcom/`: NIST XCOM photon cross sections for $Z = 1, 7, 8$.
  * `Cross_section_N2_O2.txt`: BOLSIG+ cross sections for N₂ and O₂ (slow electrons).
  * `Xu_4p3kVcm_extracted.csv`: digitised reference electron spectrum (Xu et al., 4.3 kV/cm).
* `test/`: test suite (`Pkg.test()`).
* `runs/`: output of `swarm.jl` (git-ignored).

## Physics and Numerical Methods

`Particulator.jl` tracks individual super-particles in 3D space and relativistic momentum space $(\mathbf{x}, \mathbf{p}, t)$ with statistical weights $w$. Relativistic particles are followed from the keV range up to hundreds of MeV, and slow electrons from 1 keV down to 0.1 eV. Between discrete collisions, particles move under the external fields and, where it is enabled, a continuous stopping power. At collisions, secondary electrons, positrons and photons are created in the appropriate populations.

### 1. Relativistic Dynamics and Continuous Energy Loss

Charged particles ($e^-$ and $e^+$) with rest mass $m_e$ and charge $q = \pm e$ obey the relativistic equations of motion:

$$\frac{d\mathbf{x}}{dt} = \mathbf{v} = \frac{\mathbf{p}}{\gamma m_e}, \qquad \frac{d\mathbf{p}}{dt} = q\left(\mathbf{E}(\mathbf{x}, t) + \mathbf{v} \times \mathbf{B}(\mathbf{x}, t)\right) + \mathbf{F}_{\text{loss}}(\mathbf{p})$$

where $\gamma = \sqrt{1 + |\mathbf{p}|^2 / (m_e c)^2}$ is the Lorentz factor and $K = (\gamma - 1)m_e c^2$ is the kinetic energy. Photons propagate ballistically at speed $c$ with velocity $\mathbf{v} = c\,\mathbf{p}/|\mathbf{p}|$ and energy $E_\gamma = c|\mathbf{p}|$.

When impact ionization is modeled discretely only above a kinetic energy threshold $T_{\text{cut}}$ (as in Møller or Bhabha scattering), soft energy losses from excitations and sub-threshold ionizations ($W < T_{\text{cut}}$) are included as a continuous friction force $\mathbf{F}_{\text{loss}} = -(dE/dx)\,\mathbf{p}/|\mathbf{p}|$. `ContinuumLoss` (and its Chebyshev-interpolated counterpart `ChebContinuumLoss`) implements the **Bethe-Bloch restricted stopping power** for electrons and positrons following the Geant4 Physics Reference Manual (Chapter 11):

$$-\frac{dE}{dx} = \frac{2\pi r_e^2 m_e c^2 n_{\text{el}}}{\beta^2} \left[ \ln\left(\frac{2(\gamma + 1)}{(I / m_e c^2)^2}\right) + F^\pm(\tau, \tau_{\text{up}}) - \delta \right]$$

where $n_{\text{el}}$ is the medium's bound electron density, $I$ is the mean excitation energy (e.g., $I_{\text{N}_2} = 82\text{ eV}$, $I_{\text{O}_2} = 95\text{ eV}$ from ICRU Report 37), $\tau = K / (m_e c^2)$, $\tau_{\text{up}} = \min(T_{\text{cut}}/m_e c^2, \tau_{\max})$, $F^\pm$ is the Møller ($e^-$) or Bhabha ($e^+$) restricted shell term, and $\delta$ is Sternheimer's density-effect correction.

### 2. Electron Interactions ($e^-$)

* **Relativistic Screened Coulomb Scattering (`RelativisticCoulomb(Z)`):**
  Elastic angular deflection of electrons by atomic nuclei of atomic number $Z$. Uses the relativistic screened Rutherford cross section with the Wentzel-Moliere screening radius $a = 1.3413\,Z^{-1/3} a_0$ and screening parameter $\alpha = \hbar^2 / (4|\mathbf{p}|^2 a^2)$:

  $$\frac{d\sigma}{d\Omega} \propto \frac{1 - \beta^2 \sin^2(\theta/2)}{\left(\sin^2(\theta/2) + \alpha\right)^2}$$

* **Relativistic Binary-Encounter-Bethe Impact Ionization (`RBEB(B, U, N)` and `ORBITALS`):**
  Discrete impact ionization of molecular and atomic orbitals down to the orbital binding energy $B$, parameterized by binding energy $B$, mean orbital kinetic energy $U$, and electron occupation number $N$.
  * Pre-configured orbital sets for molecular nitrogen (`ORBITALS["N2"]`) and molecular oxygen (`ORBITALS["O2"]`) combine valence molecular orbitals from Hwang et al., *J. Chem. Phys.* **104**, 2956 (1996) with K-shell ($1s$) orbitals from Santos et al., *J. Phys. B* **36**, 4211 (2003).
  * Because `RBEB` resolves ionization all the way down to the valence ionization threshold (~12--15 eV), no artificial continuous stopping power is needed for electrons when `RBEB` is used.
  * Secondary and scattered electron polar angles follow relativistic two-body kinematics (Lehtinen et al., 1999):

    $$\cos\theta_{1,2} = \sqrt{\frac{E_{1,2}(E_0 + 2m_e c^2)}{E_0(E_{1,2} + 2m_e c^2)}}$$

* **Møller Scattering (`Moller(Z, tcut)`):**
  Relativistic free electron-electron impact ionization producing knock-on electrons with kinetic energy $E_2 \ge T_{\text{cut}}$ (Geant4 Physics Reference Manual, Chapter 10). Intended to be used alongside `ContinuumLoss` for energy transfers below $T_{\text{cut}}$.

* **Bremsstrahlung Emission (`SeltzerBerger(Z)`):**
  Radiative emission of a photon ($e^- + Z \to e^- + \gamma + Z$) in the electrostatic field of target nuclei ($Z = 1\text{--}100$).
  * Differential and total cross sections are interpolated from the **Seltzer & Berger (1986)** scaled bremsstrahlung tables (*Atom. Data Nucl. Data Tables* **35**, 345--418), included in `data/brem_SB/` for elements $Z = 1$ to $100$.
  * Emitted photon polar angles are sampled from Geant4's modified Tsai distribution (`G4ModifiedTsai`), and the primary electron recoils with momentum $\mathbf{p}_{e}' = \mathbf{p}_e - \mathbf{p}_\gamma$.

### 3. Positron Interactions ($e^+$)

* **Relativistic Screened Coulomb Scattering (`RelativisticCoulomb(Z)`):**
  Elastic nuclear scattering using the same screened relativistic Coulomb formulation as electrons.
* **Bhabha Impact Ionization (`Bhaba(Z, tcut)`):**
  Relativistic positron-electron scattering ($e^+ + e^- \to e^+ + e^-$) liberating secondary electrons with kinetic energy above $T_{\text{cut}}$ (Geant4 Physics Reference Manual, Chapter 10). Typically paired with `ContinuumLoss` (restricted to `PositronState`) to account for soft energy losses below $T_{\text{cut}}$.
* **In-Flight and At-Rest Two-Photon Annihilation (`PositronAnihilation(Z)`):**
  * **In flight:** Annihilation of a relativistic positron with an atomic electron ($e^+ + e^- \to \gamma_1 + \gamma_2$) using the Heitler two-quantum annihilation cross section and exact relativistic energy-angle kinematics (Geant4 Physics Reference Manual, Section 10.3).
  * **At rest (sub-cutoff):** Whenever a positron's kinetic energy drops below the population cutoff energy $K_{\text{thresh}}$, `drop(::PositronState)` automatically annihilates it at rest into two counter-propagating $511\text{ keV}$ ($m_e c^2$) photons emitted isotropically.

### 4. Photon Interactions ($\gamma$)

* **Photoelectric Absorption (`PhotoElectric(Z)`):**
  Absorption of a photon by an atom ($Z = 1\text{--}100$) accompanied by the emission of a photoelectron ($E_e = E_\gamma - B_{\text{shell}}$).
  * Total cross sections are computed from the analytical piecewise polynomial fits of Biggs & Lighthill (1990) / Sandia National Laboratories (`G4StaticSandiaData`), with atomic shell binding energies from `src/atomic_shells.jl`.
  * Photoelectron emission angles follow the relativistic **Sauter-Gavrila distribution** as formulated in the PENELOPE manual.
* **Compton (Incoherent) Scattering (`Compton(Z)` and `KleinNishinaCompton(Z)`):**
  Inelastic photon scattering off atomic electrons ($\gamma + e^- \to \gamma' + e^-$), generating a scattered photon and a recoil electron.
  * `Compton(Z)` uses Geant4's empirical parameterization (`G4KleinNishinaCompton`), which matches the Klein-Nishina cross section at high energies ($E_\gamma \gtrsim 100\text{ keV}$) while accounting for atomic binding suppression at low photon energies.
  * `KleinNishinaCompton(Z)` uses the exact bare-electron Klein-Nishina total cross section (Landau & Lifshitz Vol. 4, Section 86).
* **Bethe-Heitler Electron-Positron Pair Production (`BetheHeitler(Z)`):**
  Conversion of a high-energy photon ($E_\gamma > 2m_e c^2 \approx 1.022\text{ MeV}$) into an $e^- + e^+$ pair in the field of a nucleus and its atomic electrons ($\sigma \propto Z(Z + 1)$).
  * Cross sections, atomic screening functions, and high-energy Coulomb corrections ($E_\gamma > 50\text{ MeV}$) follow Geant4's `G4BetheHeitlerModel`, with lepton emission angles sampled from the modified Tsai distribution.

### 5. Slow Electrons and the Low-Energy Handover

Below the electron energy cut (1 keV in `swarm.jl`), electrons are moved to a separate `SlowElectron` population that stores velocity instead of momentum. They use the same relativistic kinematics and `RK2Pusher` as the other charged particles, but their collisions come from an LXCat table built by `collision_table_from_lxcat`:

* **Elastic (`Elastic(m/M)`):** built from the LXCat `EFFECTIVE` cross section minus all inelastic processes of the same molecule. The electron is scattered isotropically in the centre-of-mass frame, which accounts for the small recoil energy loss set by the mass ratio $m/M$.
* **Excitation (`Excitation(threshold)`):** each LXCat excitation level is a separate process. The electron loses the threshold energy and is scattered isotropically. Because every level has its own rate, excitation rates of individual states (such as N₂(C³Πᵤ)) can be read from the table afterwards, as `Optical_Emissions.jl` does.
* **Ionization (`Ionization(threshold, ORBITALS[target])`):** the total rate comes from LXCat. Each event picks an RBEB orbital weighted by its cross section, samples the secondary energy from the RBEB distribution, and sets both electron directions with the Lehtinen (1999) angles above.
* **Attachment (`Attachment`):** two-body dissociative attachment and three-body O₂ attachment (`THREE`, converted to a rate using the O₂ density) remove the electron.

How the two electron populations interact:
* **Handover:** after every step, relativistic electrons with $K \le$ `Zero_cut` become slow electrons, and slow electrons with $K >$ `Zero_cut` become relativistic electrons again. Secondaries born below the cut go straight into the slow population.
* **Kill at birth:** a slow electron born with $K <$ `cull` (100 eV in `swarm.jl`) is kept with probability $p = \max(10^{-2}, K/\text{cull})$ and its weight becomes $w/p$. The expected weight at each energy is unchanged, but the number of low-energy super-particles drops sharply.
* **Weight window:** slow electrons below 2 eV are limited to `window_thresh` super-particles (keyword of `run!`, default 500 000) by roulette (`roulette_window!`), which keeps the thermalised part of the population from filling memory.

### 6. Summary of Physical Processes

| Species | Process Type | Constructor | Physical Model & Reference | Target Density Scaling |
| :-- | :-- | :-- | :-- | :-- |
| $e^-$ | Elastic scattering | `RelativisticCoulomb(Z)` | Screened Rutherford/Mott (Wentzel-Moliere) | Per atom (`2 * n_N2`) |
| $e^-$ | Bremsstrahlung | `SeltzerBerger(Z)` | Seltzer & Berger (1986) tables + Tsai angle | Per atom (`2 * n_N2`) |
| $e^-$ | Impact ionization | `RBEB(B, U, N)` / `ORBITALS` | Relativistic Binary-Encounter-Bethe (Hwang 1996; Santos 2003) | Per molecule (`n_N2`) |
| $e^-$ | Impact ionization | `Moller(Z, tcut)` | Relativistic Møller scattering ($E_2 \ge T_{\text{cut}}$) | Per atom (`2 * n_N2`) |
| slow $e^-$ | Elastic, excitation, ionization, attachment | `collision_table_from_lxcat` | LXCat/BOLSIG+ cross sections; RBEB secondaries | Per molecule (`composition["N2"]`, `composition["O2"]`) |
| $e^+$ | Elastic scattering | `RelativisticCoulomb(Z)` | Screened Rutherford/Mott (Wentzel-Moliere) | Per atom (`2 * n_N2`) |
| $e^+$ | Impact ionization | `Bhaba(Z, tcut)` | Relativistic Bhabha scattering ($E_2 \ge T_{\text{cut}}$) | Per atom (`2 * n_N2`) |
| $e^+$ | Annihilation | `PositronAnihilation(Z)` | Heitler 2$\gamma$ in-flight + automatic 2$\times$511 keV at rest | Per atom (`2 * n_N2`) |
| $\gamma$ | Photoelectric effect | `PhotoElectric(Z)` | Sandia/Biggs-Lighthill CS + Sauter-Gavrila angle | Per atom (`2 * n_N2`) |
| $\gamma$ | Compton scattering | `Compton(Z)` / `KleinNishinaCompton(Z)` | Klein-Nishina with/without low-$E$ binding correction | Per atom (`2 * n_N2`) |
| $\gamma$ | Pair production | `BetheHeitler(Z)` | Screened Bethe-Heitler ($E_\gamma > 2m_e c^2$) | Per atom (`2 * n_N2`) |
| $e^-, e^+$ | Continuous stopping | `ContinuumLoss(nel, I, Tcut)` | Restricted Bethe-Bloch ($W < T_{\text{cut}}$) + density effect | Electron density `nel` |

> **Important Note on Target Densities (Atomic vs. Molecular):**
> Processes parameterized by atomic number `Z` (`RelativisticCoulomb(7)`, `SeltzerBerger(7)`, `PhotoElectric(7)`, `Compton(7)`, `BetheHeitler(7)`, `Moller(7, tcut)`, `Bhaba(7, tcut)`, `PositronAnihilation(7)`) return cross sections **per atom**. For diatomic molecules such as $\text{N}_2$ ($Z=7$) and $\text{O}_2$ ($Z=8$), multiply the molecular number density by **2** when building collision tables: `(2 * comp["N2"], RelativisticCoulomb(7))`.
> Conversely, the `RBEB` orbitals in `ORBITALS["N2"]` and `ORBITALS["O2"]` already account for all electrons in the molecule, so their cross sections are **per molecule**: `(comp["N2"], orb)`.

### 7. Electromagnetic Field Configurations

* `HomogeneousField(v::SVector{3, T})`: Spatially and temporally uniform field $\mathbf{F}(\mathbf{x}, t) = \mathbf{v}$.
* `DoubleLayerField(z1, z2, v::SVector{3, T})`: Uniform field $\mathbf{v}$ confined to the altitude slab $z_1 < z < z_2$, and zero outside.
* `StepField(z0, v1::SVector{3, T}, v2::SVector{3, T})`: Field equal to $\mathbf{v}_1$ for $z < z_0$ and $\mathbf{v}_2$ for $z \ge z_0$.
* `ConfinedDoubleLayerField(sx, sy, sz, ez0)`: 3D analytical divergence-free approximation to a finite thunderstorm double layer with Gaussian widths $s_x, s_y, s_z$ and peak axial field $E_{z0}$:

  $$E_x = -\frac{E_{z0}\, x z}{s_x^2} e^{-\left(\frac{x^2}{2s_x^2} + \frac{y^2}{2s_y^2} + \frac{z^2}{2s_z^2}\right)}, \quad E_y = -\frac{E_{z0}\, y z}{s_y^2} e^{-\left(\frac{x^2}{2s_x^2} + \frac{y^2}{2s_y^2} + \frac{z^2}{2s_z^2}\right)}, \quad E_z = E_{z0}\left(1 - \frac{z^2}{s_z^2}\right) e^{-\left(\frac{x^2}{2s_x^2} + \frac{y^2}{2s_y^2} + \frac{z^2}{2s_z^2}\right)}$$

* **Custom Fields:** Any Julia function or callable struct `f(x, t) -> SVector{3, Float64}` can be passed to `ElectromagneticField(efield, bfield)`.

### 8. Null-Collision Method with Dynamic Rate Bounds

In an external electric field, a charged particle's kinetic energy $K$ changes continuously between collisions, which means its total collision rate $\nu_{\text{tot}}(K) = \sum_j n_j v(K) \sigma_j(K)$ also varies along its trajectory.

`Particulator.jl` handles this exactly using the **null-collision (thinning) method**:
1. Each particle carries a dimensionless optical depth to its next collision, $s \sim \text{Exp}(1)$, and a local upper-bound collision rate $r$ computed at the start of the timestep $\Delta t$.
2. Because a particle with charge $q$ in an electric field $E$ can gain at most momentum $\Delta p = |q| E \Delta t \equiv F_{\Delta t}$ during a timestep, its energy can change by at most $\Delta K \approx \gamma^3 v F_{\Delta t}$. `collision_table_from_processes` precomputes a rate upper bound (`compratebound`):

   $$r(K) = \nu_{\text{tot}}(K) + s_{\text{safety}}\, \gamma^3 v(K) F_{\Delta t} \left|\frac{d\nu_{\text{tot}}}{dK}\right|$$

   For slow electrons, `collision_table_from_lxcat` instead takes the maximum of $\nu_{\text{tot}}$ over the energy window $K \pm s_{\text{safety}}\, v(K) F_{\Delta t}$.
3. During a timestep $\Delta t$, the time to the next candidate collision is $\Delta t_{\text{coll}} = s / r$. The particle is pushed forward by $\min(\Delta t_{\text{rem}}, \Delta t_{\text{coll}})$ using Ralston's 2nd-order Runge-Kutta integrator (`RK2Pusher`).
4. If a collision occurs within the step, a random number $\xi \in [0, r)$ selects either a physical process $j$ (with probability $\nu_j(K_{\text{new}}) / r$) or a `NullCollision` (with probability $1 - \nu_{\text{tot}}(K_{\text{new}}) / r$). Collision processes are sorted from highest to lowest maximum rate and unrolled at compile time via a `@generated` function (`do_one_collision!`) for branch efficiency.

### 9. Fast $O(1)$ Cross-Section Lookups via Binary-Interval Chebyshev Expansions

Cross sections vary rapidly at low energies (near ionization thresholds) and smoothly at high energies. Instead of using large linear grids or slow binary searches (`searchsorted`), `ChebyshevCollisionTable` partitions the energy domain $(0, E_{\max}]$ into $k$ logarithmically spaced binary intervals (`BinaryIntervals`):

$$I_0 = \left(0,\, 2^{-k} E_{\max}\right], \qquad I_i = \left(2^{i - k - 1} E_{\max},\, 2^{i - k} E_{\max}\right] \quad (i = 1, \dots, k)$$

Within each binary interval, the collision rate $\nu_j(K)$ is approximated by a low-order Chebyshev polynomial expansion (`chebfit`, default order 3). At runtime, `precheb` extracts the floating-point binary exponent of $K / E_{\max}$ in $O(1)$ hardware instructions using `frexp`, mapping $K$ directly to its interval index $i$ and local coordinate $\xi \in [-1, 1]$ without any conditional search loop. The slow-electron LXCat table uses a plain `CollisionTable` on a 10 000-point log-linear grid instead.

### 10. Statistical Weight Control

In exponentially growing avalanches, simulating every secondary particle with unit weight quickly exhausts memory. Conversely, in sub-threshold or strongly attenuating regimes, particle counts may dwindle. Each super-particle carries a statistical weight `w`, and the following unbiased techniques are available:
* **Russian Roulette (`roulette!(p_survive, popl)` and `RouletteCallback(target_n)`):** When the active super-particle count $N_{\text{act}}$ exceeds `target_n`, each particle is retained with probability $p = N_{\text{target}} / N_{\text{act}}$ (and its weight is scaled to $w / p$) or deactivated with probability $1 - p$.
* **Particle Splitting (`split!(mean_new, popl)` and `SplitCallback{S}(target_n, min_frac)`):** When the active super-particle count of species `S` falls below `target_n * min_frac`, each active super-particle is split into $1 + \text{Poisson}(\lambda)$ copies with reduced weight $w / (1 + \lambda)$.
* **Kill at birth (`cull` argument of `Population`) and weight windows (`roulette_window!`):** see [Slow electrons](#5-slow-electrons-and-the-low-energy-handover).

### 11. Memory Layout, Multi-Threading, and Callbacks

* **Structure of Arrays (`StructArrays.jl`):** Each `Population` stores its particles in a `StructVector{PS}` so fields like `active`, `x`, `p`, `w`, `t`, `s`, and `r` are stored in contiguous arrays. Inactive slots created by absorbed or dropped particles are compacted in-place via `repack!(popl)`.
* **Low-Overhead Threading (`Polyester.jl`):** Particle advancement and collisions are parallelized across CPU threads with `@batch`, while secondary particles created during a timestep are appended thread-safely using atomic index increments (`Atomic{Int}`) and advanced in subsequent sub-sweeps until all secondaries reach `t + dt`.
* **Callbacks (`AbstractCallback`):** Custom diagnostics, boundary conditions, or live visualizations can be implemented by subtyping `AbstractCallback` and overloading `oncollision`, `onadvance`, `onstep`, or `onoutput`. Built-in callbacks include `ParticleCountCallback`, `CollisionCounter`, `RouletteCallback`, `SplitCallback`, `PopulationTargetCallback` and `WallCallback` (records particles crossing a plane, used by the `zwall` option of `swarm.jl`).

## License

MIT License. Copyright (c) 2025 Alejandro Luque Estepa (`aluque@iaa.es`) and contributors. See [`LICENSE`](LICENSE) for details.
