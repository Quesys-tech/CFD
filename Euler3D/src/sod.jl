const SOD_LEFT = (1.0, 1.0)      # (density, pressure), both velocities zero
const SOD_RIGHT = (0.125, 0.1)
const SOD_TIME = 0.2

function pressure_curve(p, ρ, p0)
    if p > p0
        A = 2 / ((GAMMA+1)*ρ)
        B = GM1*p0 / (GAMMA+1)
        return (p-p0)*sqrt(A/(p+B))
    end
    a = sqrt(GAMMA*p0/ρ)
    return 2a/GM1 * ((p/p0)^(GM1/(2GAMMA)) - 1)
end

struct SodExact
    pstar::Float64
    ρleft_star::Float64
    ρright_star::Float64
    speeds::NTuple{4,Float64}    # rarefaction head, tail, contact, shock
end

function sod_exact()
    ρl, pl = SOD_LEFT
    ρr, pr = SOD_RIGHT
    lo, hi = pr, pl
    for _ in 1:60
        p = (lo+hi)/2
        if pressure_curve(p, ρl, pl) + pressure_curve(p, ρr, pr) < 0
            lo = p
        else
            hi = p
        end
    end
    p = (lo+hi)/2
    u = (pressure_curve(p, ρr, pr) - pressure_curve(p, ρl, pl))/2
    al, ar = sqrt(GAMMA*pl/ρl), sqrt(GAMMA*pr/ρr)
    alstar = al*(p/pl)^(GM1/(2GAMMA))
    ratio = GM1/(GAMMA+1)
    shock = ar*sqrt((GAMMA+1)/(2GAMMA)*(p/pr) + GM1/(2GAMMA))
    return SodExact(p, ρl*(p/pl)^(1/GAMMA), ρr*(p/pr+ratio)/(ratio*p/pr+1),
                    (-al, u-alstar, u, shock))
end

function sod_density(exact, x, t)
    ξ = (x-0.5)/t
    head, tail, contact, shock = exact.speeds
    if ξ < head
        return SOD_LEFT[1]
    elseif ξ < tail
        return SOD_LEFT[1] * (2/(GAMMA+1) - GM1/(GAMMA+1)*ξ/(-head))^5
    elseif ξ < contact
        return exact.ρleft_star
    elseif ξ < shock
        return exact.ρright_star
    else
        return SOD_RIGHT[1]
    end
end

function sod_cell_average(exact, left, right, t)
    # Split at all waves. Three Gauss nodes integrate the degree-five fan density.
    limits = (left, clamp.(0.5 .+ t .* exact.speeds, left, right)..., right)
    integral = 0.0
    for j in 1:5
        half = (limits[j+1] - limits[j])/2
        mid = limits[j] + half
        half == 0 && continue
        offset = sqrt(3/5)*half
        integral += half * (5sod_density(exact, mid-offset, t) +
                            8sod_density(exact, mid, t) +
                            5sod_density(exact, mid+offset, t))/9
    end
    return integral/(right-left)
end
