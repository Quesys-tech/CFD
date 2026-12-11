using Plots


G(x, β, z) = exp(-β * (x - z)^2)
F(x, α, a) = sqrt(max(1 - α^2 * (x - a)^2, 0))

function u_exact(x)
    z = -0.7
    δ = 0.005
    β = log(2) / 36δ^2
    a = 0.5
    α = 10
    if -0.8 <= x <= -0.6
        return 1 / 6 * (G(x, β, z - δ) + 4G(x, β, z) + G(x, β, z + δ))
    elseif -0.4 <= x <= -0.2
        return 1
    elseif 0 <= x <= 0.2
        return 1 - abs(10 * (x - 0.1))
    elseif 0.4 <= x <= 0.6
        return 1 / 6 * (F(x, α, a - δ) + 4F(x, α, a) + F(x, α, a + δ))
    else
        return 0
    end
end

function u_exact(x, t, c)
    y = x - c * t
    z = ifelse(-1 <= y <= 1, y, mod(y + 1, 2) - 1)
    return u_exact(z)
end

function init(Δx::T) where {T}
    x = -1:Δx:(1 - Δx)
    u = zeros(T, length(x))
    u .= u_exact.(x)
    return x, u
end

function wenoz!(u⁺::Vector{T}, u::Vector{T}, c::T, Δx::T, Δt::T, ϵ = 1.0e-10) where {T}
    N = length(u)
    @assert length(u⁺) == N
    @assert c > 0
    @assert Δx > 0
    @assert Δt > 0

    f(i) = c * u[mod1(i, N)]

    # flux[i] is the shared numerical flux at the interface i + 1/2.
    flux = map(eachindex(u)) do i
        fᵢ₋₂ = f(i - 2)
        fᵢ₋₁ = f(i - 1)
        fᵢ = f(i)
        fᵢ₊₁ = f(i + 1)
        fᵢ₊₂ = f(i + 2)

        b₁ = fᵢ₋₂ / 3 - 7fᵢ₋₁ / 6 + 11fᵢ / 6
        b₂ = -fᵢ₋₁ / 6 + 5fᵢ / 6 + fᵢ₊₁ / 3
        b₃ = fᵢ / 3 + 5fᵢ₊₁ / 6 - fᵢ₊₂ / 6
        S₁ = 13 / 12 * (fᵢ₋₂ - 2fᵢ₋₁ + fᵢ)^2 + 1 / 4 * (fᵢ₋₂ - 4fᵢ₋₁ + 3fᵢ)^2
        S₂ = 13 / 12 * (fᵢ₋₁ - 2fᵢ + fᵢ₊₁)^2 + 1 / 4 * (fᵢ₋₁ - fᵢ₊₁)^2
        S₃ = 13 / 12 * (fᵢ - 2fᵢ₊₁ + fᵢ₊₂)^2 + 1 / 4 * (3fᵢ - 4fᵢ₊₁ + fᵢ₊₂)^2
        τ₅ = abs(S₁ - S₃)
        α₁ = 0.1 * (1 + (τ₅ / (S₁ + ϵ))^2)
        α₂ = 0.6 * (1 + (τ₅ / (S₂ + ϵ))^2)
        α₃ = 0.3 * (1 + (τ₅ / (S₃ + ϵ))^2)
        return (α₁ * b₁ + α₂ * b₂ + α₃ * b₃) / (α₁ + α₂ + α₃)
    end

    for i in eachindex(u)
        u⁺[i] = u[i] - (Δt / Δx) * (flux[i] - flux[mod1(i - 1, N)])
    end
    return
end

function main()
    c = 1.0
    Δx = 0.01
    Δt = 0.5Δx / c

    ν = c * Δt / Δx
    @show ν

    x, u = init(Δx)
    u⁺ = similar(u)

    return @gif for n in 0:400
        plot(x, u, label = "WENO")
        t = n * Δt
        plot!(x, u_exact.(x, t, c), label = "Exact")
        wenoz!(u⁺, u, c, Δx, Δt)
        u .= u⁺
    end every 5
end

main()
