"Real-stretch selection for a Rayleigh wave and a declared opening radius."
function rayleigh_pml_policy(k,R;reach=30.,cutoff=100.)
    all(isfinite,(k,R,reach,cutoff)) && k>0 && R>0 && reach>=0 && cutoff>0 ||
        throw(ArgumentError("Positive real wavenumber/radius/cutoff and nonnegative reach required"))
    LR=2pi/(k*R)
    short=LR<cutoff*(1-32eps(Float64))
    (;lambda_over_R=LR,requested_reach=Float64(reach),applied_reach=short ? 0. : Float64(reach),
      cutoff=Float64(cutoff),policy="zero real stretch below lambda/R=$(Float64(cutoff)); requested reach at or above that cutoff",
      scope="Branch policy motivated by measured short-wave sensitivity; independent domain/PML and mesh checks remain required")
end

"Wavelength-aware Rayleigh PML; the imaginary attenuation formula is unchanged."
function design_rayleigh_pml(;R,x0,y0,L,k,xref,attenuation=10.,reach=30.,m=2)
    policy=rayleigh_pml_policy(k,R;reach)
    design_pml(;x0,y0,L,k,xref,attenuation,reach=policy.applied_reach,m)
end
