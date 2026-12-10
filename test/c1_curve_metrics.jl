# Shared observer only; never launches a solver. Full native Fourier band.
function c1_native_band(v,angles,target)
    n=length(v);length(angles)==n && iseven(n) || error("Even native curve required")
    ids=mod.(round.(Int,angles.*(n/(2pi))),n);length(unique(ids))==n || error("Aliased angular grid")
    exact=ids.*(2pi/n)
    maximum(abs.(mod.(angles-exact.+pi,2pi).-pi))<5.1e-7 || error("Angular metadata mismatch")
    orders=collect(-n÷2:n÷2)
    coefficients=[sum(v.*cis.(-q.*exact))/n*(abs(q)==n÷2 ? .5 : 1.) for q in orders]
    [sum(coefficients.*cis.(orders.*t)) for t in target]
end
function c1_compare(a,b)
    out=Dict{String,Any}()
    for q in keys(b.curves)
        old=c1_native_band(a.curves[q],a.angles[q],b.angles[q]);fine=b.curves[q]
        pk=maximum(abs,fine);l2=norm(fine);delta=old-fine
        if pk==0 || l2==0
            out[q]=(;peak=nothing,L2=nothing,absolute_peak=maximum(abs,delta),pass=all(iszero,delta),
                scope="Exactly zero target; no relative division or denominator floor")
        else
            peak=maximum(abs,delta)/pk;L2=norm(delta)/l2
            out[q]=(;peak,L2,signed_peak_demand=(maximum(abs,old)-pk)/pk,
                reference_peak=pk,pass=max(peak,L2)<.005,
                scope="Full native coarse band at fine angles, fixed fine whole-curve peak/L2; no fit/filter")
        end
    end
    (;pass=all(r.pass for r in values(out)),metrics=out)
end
