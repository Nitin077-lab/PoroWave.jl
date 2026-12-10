function rt_column(m,omega,L,lines,top;ps=m.G,order=0)
    mesh=column_mesh(lines); dm=order==0 ? P.conservative_dofs(mesh) : P.conservative_rt1_dofs(mesh); c=P.Constraints()
    for k in axes(mesh.X,2); P.fix!(c,dm.U[1,k]); end
    for k in mesh.sets[:base]; P.fix!(c,dm.U[2,k],1e-6); end
    for owners in dm.owners
        length(owners)==1 || continue
        e,j=only(owners)
        # Bottom moving with skeleton is impermeable; side faces sealed.
        j==3 && top==:drained && continue
        for d in (order==0 ? [dm.F[j,e]] : dm.F[2j-1:2j,e]); P.fix!(c,d); end
    end
    A=P.conservative_matrix(mesh,dm,[m],omega;ps)
    T,g=P.conservative_transformation(dm,c)
    x,_=P.solve_constrained(A,zeros(ComplexF64,dm.n),T,g;refine=3)
    audit=P.conservative_audit(mesh,dm,x,[m],omega;ps)
    reactions=-P.accurate_residual(A,x,zeros(ComplexF64,dm.n))
    power=real(dot(-im*omega*x[vec(dm.U[:,mesh.sets[:base]])],reactions[vec(dm.U[:,mesh.sets[:base]])]))/2
    ex=P.column_solution(m,omega,L;ub=1e-6+0im,top)
    pref=maximum(abs(ex(y)[3]) for y in range(-L,0.;length=4001))
    qref=maximum(abs(-im*omega*m.n*(ex(y)[2]-ex(y)[1])) for y in range(-L,0.;length=4001))
    ep=eq=ep2=eq2=p2=q2=0.
    for e in axes(mesh.E,2)
        for (xi,eta,w) in P.gauss2d(5)
            f=P.conservative_fields(mesh,dm,x,e,xi,eta;ps); ref=ex(f.position[2]); qr=-im*omega*m.n*(ref[2]-ref[1])
            dp=abs(f.p-ref[3]); dq=abs(-im*omega*f.r[2]-qr); wt=w*f.detJ
            ep2+=dp^2*wt; eq2+=dq^2*wt; p2+=abs2(ref[3])*wt; q2+=abs2(qr)*wt
            ep=max(ep,dp); eq=max(eq,dq)
        end
        # Both traces at cell boundaries, including drained top: no pressure recovery.
        for eta in (-1.,1.)
            f=P.conservative_fields(mesh,dm,x,e,0.,eta;ps); ref=ex(f.position[2]); qr=-im*omega*m.n*(ref[2]-ref[1])
            ep=max(ep,abs(f.p-ref[3])); eq=max(eq,abs(-im*omega*f.r[2]-qr))
        end
    end
    (;elements=length(lines)-1,pressure_peak_relative=ep/pref,pressure_L2_relative=sqrt(ep2/p2),
      discharge_peak_relative=eq/qref,discharge_L2_relative=sqrt(eq2/q2),closure=audit.closure,
      maximum_cell_defect=maximum(abs,audit.defect),activity=audit.activity,face_jump=audit.face_jump,
      power_defect_relative=abs(power-audit.darcy_power)/audit.darcy_power,
      boundary_power=power,darcy_power=audit.darcy_power,
      skeleton_energy=audit.skeleton_energy,fluid_energy=audit.fluid_energy,kinetic_energy=audit.kinetic_energy)
end
