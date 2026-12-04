""" I believe this to be the proper declension
"""
abstract type Osculator{T} end

#--- Cartesian State ---
struct Cartesian{T, V} <: Osculator{T}
    position::V
    velocity::V
    epoch::T
    gm::T
end

struct Cometary{T} <: Osculator{T}
    q::T
    e::T
    i::T
    Om::T
    w::T
    tp::T
    epoch::T
    gm::T
end

struct Keplerian{T} <: Osculator{T}
    a::T
    e::T
    i::T
    Om::T
    w::T
    M::T
    epoch::T
    gm::T
end

function Cartesian(elements::Cometary)
    q       = elements.q
    e       = elements.e
    i       = elements.i
    Om      = elements.Om
    w       = elements.w
    tp      = elements.tp
    epoch   = elements.epoch
    gm      = elements.gm

    # compute periapse pos, vel in perifocal frame
    vq  = sqrt(gm*(1 + e)/q)
    pos = SVector{3}(q, 0.0, 0.0)
    vel = SVector{3}(0.0, vq, 0.0)

    # rotate 
    R  = zrot(Om)*xrot(i)*zrot(w)
    
    pos = R*pos
    vel = R*vel
    # propagate to epoch
    pos, vel = propagate(pos, vel, epoch - tp, gm)
    return Cartesian(pos, vel, epoch, gm)
end

Cartesian(elements::Keplerian) = Cartesian(Cometary(elements))

# """ Get the variational equations  
# """
# function variations(state::Cartesian, t)

# end

#--- Keplerian Elements ---
Keplerian(state::Cartesian) = Keplerian(Cometary(state))

function Keplerian(elements::Cometary)
    q       = elements.q
    e       = elements.e
    i       = elements.i
    Om      = elements.Om
    w       = elements.w
    tp      = elements.tp
    epoch   = elements.epoch
    gm      = elements.gm

    a = q/(1.0 - e)
    n = sqrt(gm/a^3)
    M = tp*n
    return Keplerian(a, e, i, Om, w, M, epoch, gm)
end

#--- Cometary Elements ---
function Cometary(elements::Keplerian)
    q  = elements.a * (1.0 - elements.e) 
    n  = sqrt(elements.gm/elements.a^3)
    tp = elements.M/n
    return Cometary(q, elements.e, elements.i, elements.Om, elements.w, tp, elements.epoch, elements.gm)
end

""" See Vallado
"""
function Cometary(state::Cartesian)
    pos   = state.position
    vel   = state.velocity
    gm    = state.gm
    epoch = state.epoch

    v2   = dot(vel, vel)
    r    = norm(pos)
    rdr  = dot(pos, vel)

    xvec = SVector{3}(1.0, 0.0, 0.0)
    zvec = SVector{3}(0.0, 0.0, 1.0)
    hvec = cross(pos, vel)
    nvec = cross(zvec, hvec)
    evec = ((v2 - gm/r)*pos - dot(pos, vel)*vel)/gm

    h2 = dot(hvec, hvec)
    e  = norm(evec)

    q  = h2/gm/(1 + e) # periapse distance'
    i  = vec_angle(hvec, zvec)
    Om = vec_angle(nvec, xvec)
    if nvec[2] < 0
        Om = 2pi - Om
    end

    w = vec_angle(nvec, evec)
    if evec[3] < 0
        w = 2pi - w
    end

    # compute time from periapse
    f = vec_angle(pos, evec)
    b = b = 2gm/r - v2
    s = if e == 1
        # sqrt(p)*tan(f/2)
        rdr/gm # see battin
    elseif e < 1
        E = 2atan(sqrt((1-e)/(1+e))*tan(f/2))
        E/sqrt(b)
    elseif e > 1
        H = 2atan(sqrt((e-1)/(e+1))*tan(f/2))
        H/sqrt(-b)
    else # should be impossible (literally impossible) but the compiler prob doesn't know that
        throw("Invalid eccentricity (how'd you do that?)")
    end

    dt = universal_kepler(q, 0.0, b, gm, s)

    return Cometary(q, e, i, Om, w, epoch - dt , epoch, gm)
end

# function Cometary(state::Cartesian)
#     pos   = state.position
#     vel   = state.velocity
#     gm    = state.gm
#     epoch = state.epoch

#     # shape params
#     hvec = cross(pos, vel)
#     node = normalize(cross(SVector{3}(0.0, 0.0, 1.0), hvec))
#     v2   = dot(vel, vel)
#     r    = norm(pos)
#     evec = ((v2 - gm/r)*pos - dot(pos, vel)*vel)/gm
#     e    = norm(evec)
#     h2   = dot(hvec, hvec)
#     h    = sqrt(h2)
#     q    = h2/gm/(1 + e)
#     l    = (1-e)/(1+e)

#     # I = SVector{3}()
#     # angles
#     # i = acos(hvec[3]/h)
#     i = atan(sqrt(hvec[1]^2 + hvec[2]^2), hvec[3])

#     # Om = acos(node[1])
#     Om = atan(sqrt(node[2]^2 + node[3]^2), node[1])
#     if node[2] < 0
#         Om = 2pi - Om
#     end

#     # w = acos(dot(node, evec)/e)
#     # w = atan()
#     w = vec_angle(node, evec)
#     if evec[3] < 0
#         w = 2pi - w
#     end

#     # nu = acos(dot(evec, pos)/(e*r))
#     nu = vec_angle(evec, pos)
#     if dot(pos, vel) < 0
#         nu = 2pi - nu
#     end
#     tau = tan(nu/2)
#     # should make a better parablic case computation to smooth numeric problems
#     # series given in Fukushima (1999)
#     y = if l > 0
#         2atan(sqrt(l)*tau)/sqrt(l)
#     elseif l < 0
#         2atanh(sqrt(-l)*tau)/sqrt(-l)
#     else
#         2tau
#     end

#     # times
#     # v = sqrt(gm*(1 + e)/(q^3))
#     # k1 = 1.0
#     # # k2 = dr0/(v*(q^2))
#     # k2 = 0.0
#     # k3 = gm/((v^2)*(q^3))
#     # L  = universal_kepler(y, l, k1, k2, k3)
#     # dt = L/v

#     # find s
#     b = 2gm/r - v2
#     f = vec_angle(pos, evec)
    

#     s = if e == 1
#         (sqrt(h2/gm)*tan(f/2))
#     elseif e > 1
#         H = atanh(sqrt(e^2 - 1)*sin(f)/(e + cos(f)))
#         H/sqrt(abs(b))
#     else
#         E = atan(sqrt(1 - e^2)*sin(f), e + cos(f))
#         E/sqrt(abs(b))
#     end

#     _,  u1, _, u3 = universal03(b, s)
#     dt = q*u1 + gm*u3

#     # return q, e, i, Om, w, epoch - dt
#     return Cometary(q, e, i, Om, w, epoch - dt, epoch, gm)
# end

# TODO
#--- Equinoctial Elements ---
# struct ModifiedEquinoctialState{T}

# end

