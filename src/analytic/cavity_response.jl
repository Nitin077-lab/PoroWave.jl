"""Fourier assembly for the independent finite-compressibility cavity reference.
The incident sampler is supplied explicitly; no FE/material/free-field helper is
imported here. Positive theta is counterclockwise from +x, exp(in theta-iwt).
All stresses are TOTAL stress and w is relative fluid volume displacement.
"""
module CavityResponse
using LinearAlgebra
include("biot_cavity.jl")
using .BiotCavityReference
export wall_traces, response, synthesize, coefficients, BiotCavityReference

function wall_traces(U,relative_w,stress,p,theta)
    c,s=cos(theta),sin(theta)
    xx,yy,xy=stress
    ComplexF64[c*U[1]+s*U[2],-s*U[1]+c*U[2],
      c*c*xx+s*s*yy+2c*s*xy,(yy-xx)*s*c+(c*c-s*s)*xy,p,
      c*relative_w[1]+s*relative_w[2],s*s*xx+c*c*yy-2c*s*xy,
      -s*relative_w[1]+c*relative_w[2]]
end
function coefficients(samples,theta,orders)
    length(samples)==length(theta) || error("Sample/angle mismatch")
    [sum(samples[j]*cis(-n*theta[j]) for j in eachindex(theta))/length(theta) for n in orders]
end
synthesize(c,orders,theta)=[sum(c[j]*cis(orders[j]*t) for j in eachindex(orders)) for t in theta]

function response(material,omega,R,sampler;liner,interface=:bonded,hydraulic=:sealed,leakance=nothing,nmax=16,nsample=512)
    nsample>=8nmax || error("At least eight angular samples per highest mode required")
    theta=[2pi*j/nsample for j in 0:nsample-1]
    samples=hcat([sampler(t) for t in theta]...)
    size(samples,1)==8 && all(isfinite,samples) || error("Eight finite incident traces required")
    orders=collect(-nmax:nmax)
    incident=permutedims(hcat([coefficients(vec(samples[j,:]),theta,orders) for j in 1:8]...))
    values=Dict(q=>ComplexF64[] for q in ("N","M","p","stt","ur","ut","srr","srt","wr"))
    conditions=Float64[];residuals=Float64[];scattered=Vector{ComplexF64}[]
    for (j,n) in enumerate(orders)
        q=solve_mode(material,omega,n,R,incident[:,j];liner,interface,hydraulic,leakance)
        for (name,v) in zip(("N","M","p","stt","ur","ut","srr","srt","wr"),
                (q.liner_state[5],q.liner_state[6],q.total[5],q.total[7],q.total[1],q.total[2],q.total[3],q.total[4],q.total[6]))
            push!(values[name],v)
        end
        push!(scattered,copy(q.coefficients[1:3]))
        push!(conditions,q.condition);push!(residuals,q.scaled_residual)
    end
    (;orders,values,conditions,residuals,incident,theta,samples,scattered_coefficients=hcat(scattered...))
end
end
