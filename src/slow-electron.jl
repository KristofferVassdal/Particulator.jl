#
# Non-relativistic dynamics
#
const SlowElectron = ParticleType{:slow_electron}

" Charge in units of the elementary charge. "
charge(::Type{SlowElectron}) = -1

struct SlowElectronState{T} <: ParticleState{T}
    x::SVector{3, T}
    v::SVector{3, T}
    w::T
    t::T
    s::T
    r::T    
    active::Bool
    SlowElectronState{T}(x::SVector{3, T}, v::SVector{3, T}, w::T=1.0, t::T=0.0, s::T=nextcoll(),
                     r::T=0.0, active=true) where T = new{T}(x, v, w, t, s, r, active)
    SlowElectronState(x::SVector{3, T}, v::SVector{3, T}, w::T=1.0, t::T=0.0, s::T=nextcoll(),
                  r::T=0.0, active=true) where T = new{T}(x, v, w, t, s, r, active)
end

#SlowElectronState(x, v, w=1.0, s=nextcoll(), active=true) = SlowElectronState(x, v, w, s, active)

particle_type(::Type{SlowElectronState{T}}) where T = SlowElectron
particle_type(::SlowElectronState) = SlowElectron
new_particle(::Type{SlowElectron}, x, v) = SlowElectronState(x, v, 1.0, nextcoll(), true)

mass(p::SlowElectronState) = co.electron_mass
mass(::Type{SlowElectron}) = co.electron_mass
mass(::SlowElectron) = co.electron_mass
gamma(p::SlowElectronState) = 1.0 / sqrt(1.0 - dot(p.v, p.v) / co.c^2)
charge(p::SlowElectronState) = -co.elementary_charge
#speed(p::SlowElectronState) = momentum(p) * (1 / (co.electron_mass * gamma(p)))
speed(::Type{SlowElectron}, eng) = co.c * sqrt(1 - (co.electron_mc2 / (co.electron_mc2 + eng))^2)
momentum(p::SlowElectronState) = mass(p) * gamma(p) * p.v
kinenergy(p::SlowElectronState) = (sqrt(co.electron_mc2^2 + co.c^2 * dot(momentum(p), momentum(p))) - co.electron_mc2)
velocity(p::SlowElectronState) = p.v

@inline function advance_free_leapfrog(p::SlowElectronState, efield, Δt)
    # Leapfrog integration. Note that x and v are not synchronous.
    Δv = -(Δt * co.elementary_charge / mass(p)) .* efield(p.x)
    v1 = p.v .+ Δv

    SlowElectronState(p.x .+ Δt * v1, v1, p.w, p.s)
end


const w0 = -2^(1/3) / (2 - 2^(1/3))
const w1 = 1 / (2 - 2^(1/3))
const c1 = w1 / 2
const c2 = (w0 + w1) / 2
const c3 = c2
const c4 = c1
const d1 = w1
const d2 = w0
const d3 = d1

"""
Yoshida 4th order integrator.
"""
@inline function advance_free_yoshida(p::SlowElectronState, efield, Δt)
    x1 = p.x + c1 * Δt * p.v
    v1 = p.v + d1 * Δt * (charge(p) / mass(p)) * efield(x1)
    x2 = x1 + c2 * Δt * v1
    v2 = v1 + d2 * Δt * (charge(p) / mass(p)) * efield(x2)
    x3 = x2 + c3 * Δt * v2
    v3 = v2 + d3 * Δt * (charge(p) / mass(p)) * efield(x3)
    x4 = x3 + c4 * Δt * v3
    v4 = v3
    
    SlowElectronState(x4, v4, p.w, p.s)
end

@inline advance_free(p::SlowElectronState, efield, Δt) = advance_free_yoshida(p, efield, Δt)


#
# Collisional processes and collision outcomes
#
struct Excitation{T} <: CollisionProcess
    threshold::T
end

struct Ionization{T} <: CollisionProcess
    threshold::T
    orbitals::Vector{RBEB{T}}
end

struct Attachment{T} <: CollisionProcess
    threshold::T
end

struct Elastic{T} <: CollisionProcess
    mass_ratio::T
end

# This photo-emission. The energy loss and ionization are already included in
# other processes, so this only creates a new photon.
struct PhotoEmission{T} <: CollisionProcess;
    log_νmin::T
    log_νmax::T

    # `photon_multiplier` is used to produce a smoother distribution of photons.
    # The cross-section is multiplied by this factor and the weight is divided
    # by it.
    photon_multiplier::T

    # This is to reduce noise even beyond real physical noise, which can be
    # useful for comparing with fluid simulations.
    photon_weight::T
    
    function PhotoEmission(νmin, νmax, weight_scale, photon_weight)
        lmin, lmax = promote(log(νmin), log(νmax))
        new{typeof(lmin)}(lmin, lmax, weight_scale, photon_weight)
    end
end


function collide(c::Excitation, p::SlowElectronState{T}, energy) where T
    E1 = max(0, energy - c.threshold)
    vabs = speed(SlowElectron, E1)
    v1 = randsphere() .* vabs

    StateChangeOutcome(SlowElectronState{T}(p.x, v1, p.w, p.t))
end


"""
    Ionizing collisions for slow electrons now follow same scheme as fast. Close to 1keV ionizing events not isotropic. 
"""
function collide(c::Ionization, p::SlowElectronState{T}, energy) where T
    mc2 = co.electron_mc2
    E0 = energy
    wts = [totalcs(o, E0) for o in c.orbitals]
    s = sum(wts)
    E0 > 0 || return NullOutcome{SlowElectronState{T}}()
    B = wsample(c.orbitals, wts).B
    
    E2 = rbeb_sample(E0, B)
    E1 = E0 - E2 - B


    p1 = sqrt(E1^2 + 2 * mc2 * E1) / co.c
    p2 = sqrt(E2^2 + 2 * mc2 * E2) / co.c

    # Lehtinen 1999
    cosθ1 = sqrt(E1 * (E0 + 2mc2) / (E0 * (E1 + 2mc2)))    
    cosθ2 = sqrt(E2 * (E0 + 2mc2) / (E0 * (E2 + 2mc2)))

    ϕ = 2π * rand()

    v1 = turn(p.v, cosθ1, ϕ, p1) / (mass(p) * (1 + E1 / mc2))
    v2 = turn(p.v, cosθ2, -ϕ, p2) / (mass(p) * (1 + E2 / mc2))

    p1 = SlowElectronState{T}(p.x,  v1, p.w, p.t)
    p2 = SlowElectronState{T}(p.x, v2, p.w, p.t)
    NewParticleOutcome(p1, p2)
end

function collide(c::Attachment, p::SlowElectronState, energy)
    RemoveParticleOutcome(p)
end

function collide(c::Elastic, p::SlowElectronState{T}, energy) where T
    # Velocity in the center-of-mass frame
    v_cm = (c.mass_ratio / (1 + c.mass_ratio)) .* p.v
    v_final = randsphere() .* norm(p.v - v_cm) .+ v_cm

    StateChangeOutcome(SlowElectronState{T}(p.x, v_final, p.w, p.t))
end

function collide(c::PhotoEmission, p::SlowElectronState{T}, energy) where T
    nphot = rand(Poisson(p.w / c.photon_multiplier / c.photon_weight))
    MultiplePhotonOutcome(nphot, p, c)
end


@inline function add_new!(mpopl, s::ElectronState)
    if has_slow(mpopl) && kinenergy(s) <= get(mpopl, Electron).energy_cut
        add_new!(mpopl, to_slow(s))
    else
        popl = get(mpopl, Electron)
        j = add_particle!(popl, s)
        j > 0 && setr!(popl, j)
    end
end

@inline function apply!(mpopl, outcome::NewParticleOutcome{<:ElectronState, PS2}, i) where PS2
    popl1 = get(mpopl, Electron)
    s1 = outcome.state1
    if has_slow(mpopl) && kinenergy(s1) <= popl1.energy_cut
        remove_particle!(popl1, i)
        add_new!(mpopl, to_slow(s1))
    else
        popl1.particles[i] = s1
        setr!(popl1, i)
    end
    add_new!(mpopl, outcome.state2)
end

"""
    Converts electron state to slow electrons state. Used at runtime after collisions or acceleration. 
"""
to_slow(s::ElectronState{T}) where T =
    SlowElectronState{T}(s.x, s.p / (mass(s) * gamma(s)), s.w, s.t)

has_slow(mpopl) = haskey(mpopl.index, :slow_electron)