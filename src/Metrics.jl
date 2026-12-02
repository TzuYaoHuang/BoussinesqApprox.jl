using StaticArrays
import WaterLily: kern, kern₀
import LinearAlgebra:⋅

"""
    heat_flux(sim; d⁺=1+sim.ϵ)

Total heat flux leaving the immersed body, `Q = ∮ -κ∂θ/∂n dS`, measured with a one-sided
Derivative Informed Kernel (DIK, Weymouth 2008 PhD thesis §4.3).

Inside the BDIM smoothing region (`|d|<ϵ`) the temperature is a blend of the fluid and body
values, so `∇θ` there is not the wall gradient; a kernel centred on the wall (`WaterLily.nds`)
under-predicts `Q` badly. Instead, the kernel is shifted to `d⁺` so it only samples the
fluid (`d ∈ [d⁺-1,d⁺+1]`), and the energy equation `∂ₜθ + ∇⋅(uθ - κ∇θ) = 0` is used to
carry the wall flux out to that shell:

    Q = ∮_shell (uθ - κ∇θ)⋅n̂ dS + d/dt ∫_{wall→shell} θ dV

The convective term carries the heat swept tangentially past the body inside the thermal
boundary layer, and the storage term uses `θ-θ⁰` from the last time step (it averages to
zero in a statistically stationary flow).
"""
heat_flux(sim;d⁺=1+sim.ϵ) = heat_flux(sim.flow,sim.body;d⁺)
function heat_flux(flow,body;d⁺=2,t=WaterLily.time(flow))
    θ = flow.θ; Tθ = eltype(θ)
    dt = length(flow.Δt)>1 ? flow.Δt[end-1] : zero(Tθ) # Δt[end] is the *next* step
    s = iszero(dt) ? zero(Tθ) : Tθ(inv(dt))
    heat_flux(θ,flow.θ⁰,flow.u,flow.κ,s,flow.Ψ,body,t,Tθ(d⁺))
end
function heat_flux(θ,θ⁰,u,κ,s,dq,body,t,d⁺)
    dq .= zero(eltype(θ))
    @loop dq[I] = qdik(I,θ,θ⁰,u,κ,s,body,t,d⁺) over I ∈ inside(θ)
    sum(promote_type(Float64,eltype(θ)),dq)
end
@inline function qdik(I::CartesianIndex{D},θ,θ⁰,u,κ,s,body,t,d⁺) where D
    T = eltype(θ)
    d,n,_ = measure(body,loc(0,I,T),t,fastd²=(d⁺+1)^2)
    ξ = clamp(d-d⁺,-one(T),one(T))
    w = kern₀(clamp(d,-one(T),one(T)))*(1-kern₀(ξ)) # fluid fraction × inside-shell weight
    k = kern(ξ)                                     # one-sided kernel on the shell
    q = iszero(k) ? zero(T) : k*((𝐮(I,u)*θ[I]-κ*𝛁θ(I,θ))⋅n)
    q + w*s*(θ[I]-θ⁰[I])
end
@inline 𝛁θ(I::CartesianIndex{D},θ) where D = SVector{D}((θ[I+δ(i,I)]-θ[I-δ(i,I)])/2 for i∈1:D)
@inline 𝐮(I::CartesianIndex{D},u) where D = SVector{D}((u[I,i]+u[I+δ(i,I),i])/2 for i∈1:D)
