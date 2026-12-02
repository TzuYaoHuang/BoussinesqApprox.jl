using BoussinesqApprox
using WaterLily
using Test

# Steady conduction between a hot inner cylinder (θ=1, radius Ri) and a cold outer wall
# (θ=0, radius Ro), with no flow. Exact heat flux per unit length: Q = 2πκ/ln(Ro/Ri).
function annulus(N; T=Float32, κ=0.1f0, ν=0.01f0)
    Ri = T(N/8); Ro = T(3N/8); c = T(N/2)
    inner = AutoBody((x,t)->√sum(abs2,x .- c) - Ri)
    outer = AutoBody((x,t)->Ro - √sum(abs2,x .- c))
    Rm = (Ri+Ro)/2
    θb(x,t) = √sum(abs2,x .- c) < Rm ? one(T) : zero(T)
    sim = ThermalSimulation((N,N),(0,0),Ri; U=1, ν, κ, θb, body=inner ∪ outer, T)
    sim, inner, Ri, Ro
end

@testset "BoussinesqApprox.jl" begin
    @testset "annulus conduction heat flux" begin
        err = Float64[]
        for N in (32,64)
            sim, inner, Ri, Ro = annulus(N)
            κ, ν = sim.flow.κ, sim.flow.ν
            sim_step!(sim, (Ro-Ri)^2/κ/sim.L; remeasure=false) # one diffusion time ≈ π² e-foldings of the slowest mode
            @test !any(isnan, sim.flow.θ)
            @test sim.flow.Δt[end] ≤ inv(5(ν+κ)) # CFL must include the thermal diffusivity
            Qex = 2π*κ/log(Ro/Ri)
            Q = heat_flux(sim.flow, inner) # measure the inner cylinder only
            push!(err, abs(Q/Qex-1))
            # insensitive to the shell offset once it is outside the smoothing region
            @test heat_flux(sim.flow, inner; d⁺=3) ≈ Q rtol=0.02
        end
        @test err[1] < 0.10 # Ri = 4 cells
        @test err[2] < 0.06 # Ri = 8 cells
        @test err[2] < err[1]
    end
end
