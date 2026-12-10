"""Select a nested radial factor from physical geometry, before any response.

The square-to-opening direction is quadratic on each circumferential Q9 edge.
Its Bernstein control vectors bound the entire across-cell step. Multiplying
by the largest radial fraction increment bounds every O-grid soil cell, and
the first increment bounds the wall-adjacent cells. These are geometry bounds,
not continuum accuracy or map-conditioning bounds. Explicit integer factors
retain their exact historical geometry and report any missed cap.
"""
function opening_radial_design(o,outer,square,base_nr,gr,hmax)
    nj=length(outer)
    nj==length(square)==2o.Nth || error("Opening direction coverage mismatch")
    direction(j)=[square[j][1]-outer[j][1],square[j][2]-outer[j][2]]
    direction_bound=0.
    for j in 1:o.Nth
        a,b,c=direction(2j-1),direction(2j),direction(mod1(2j+1,nj))
        direction_bound=max(direction_bound,norm(a),norm(2b-(a+c)/2),norm(c))
    end
    requested=o.radial_refinement;auto=requested===:auto
    candidates=[]
    for factor in (auto ? (1,2,4,8) : (requested,))
        f(t)=opening_radial_fraction(t,base_nr,gr,factor)
        increments=[f(2i)-f(2i-2) for i in 1:base_nr*factor]
        all(>(0),increments) || throw(ArgumentError("Nonpositive nested radial increment"))
        bound=maximum(increments)*direction_bound;first_bound=first(increments)*direction_bound
        cap=bound<=hmax*(1+128eps(Float64)) && first_bound<=o.dr*(1+128eps(Float64))
        row=(;factor,maximum_across_cell_step_bound=bound,first_cell_step_bound=first_bound,
            nearfield_cap=hmax,wall_step_cap=o.dr,cap_pass=cap)
        push!(candidates,row)
        if !auto || cap
            return (;factor,requested,candidates,direction_bound,
                maximum_across_cell_step_bound=bound,first_cell_step_bound=first_bound,
                nearfield_cap=hmax,wall_step_cap=o.dr,cap_pass=cap,
                policy=auto ? "Smallest supported nested factor meeting physical near-field and first-wall-step bounds" : "Explicit historical factor; missed physical caps remain visible")
        end
    end
    throw(ArgumentError("No supported radial_refinement<=8 meets the physical near-field/wall-step caps; use a separately designed mesh, do not silently coarsen"))
end
