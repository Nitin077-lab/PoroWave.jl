# VTK XML UnstructuredGrid writer (no dependency): .vtu files with cell type 28 (VTK_BIQUADRATIC_QUAD, Q9) or 23
# (VTK_QUADRATIC_QUAD, Q8), and .pvd collections for phase snapshots.
#
# Encoding: inline base64 ("format=binary", uncompressed, header_type UInt64): every DataArray holds base64 of
# [UInt64 byte count | raw little-endian data]. ParaView and meshio read this directly; it is 1.33 x the raw size and
# about half of an ASCII file, and avoids the offset bookkeeping of appended data.
#
# Point data (complex harmonic fields, time factor e^{-i omega t}): for every requested field F in U, W, Wrec, p,
# stress (total sigma_xx, sigma_yy, sigma_xy) and stress_eff (Biot effective), the arrays F_re, F_im, F_abs
# (component-wise modulus) and F_phase (component-wise argument, rad). Vectors are padded to 3 components (z = 0).
# p is the Q1 pressure interpolated to the midside / centre nodes (equal-order mode: nodal average of the pointwise p);
# stresses are nodal averages over the adjacent elements (interface nodes mix the two materials); Wrec is the
# recovered fluid displacement (`recovered_W` with the ZZ-recovered pressure gradient) on nodes with pressure, zero on
# others. `total=true` adds the incident field at the nodes that carry the scattered field (outside the DRM interior,
# including the PML, whose cells should be thresholded away with region == 4). "drm_interior" (UInt8) marks the nodes
# of the total field. Cell data: "material" (1 soil, 2 liner) and "region" (1 interior, 2 layer, 3 exterior, 4 pml).
# `phases = N` additionally writes N real snapshots Re(F e^{-i omega t_j}), t_j = j T / N, as <stem>_pNNN.vtu with
# the collection <stem>.pvd (timestep = t_j in seconds).
using Base64

xml_escape(s) = replace(string(s), "&"=>"&amp;", "<"=>"&lt;", ">"=>"&gt;", "\""=>"&quot;", "'"=>"&apos;")

const VTK_REGION_ID = Dict(:interior => 1, :layer => 2, :exterior => 3, :pml => 4)
const VTK_FIELD_NAMES = Dict(:U => "U", :W => "W", :Wrec => "Wrec", :p => "p", :stress => "stress")

vtk_typename(::Type{Float64}) = "Float64"
vtk_typename(::Type{Float32}) = "Float32"
vtk_typename(::Type{Int64}) = "Int64"
vtk_typename(::Type{Int32}) = "Int32"
vtk_typename(::Type{UInt8}) = "UInt8"

"One <DataArray> in inline base64 (UInt64 header). A: ncomp x N matrix or a vector (ncomp = 1)."
function vtk_data_array(io::IO, name::AbstractString, A::AbstractArray{T}; indent="        ") where {T}
    ncomp = ndims(A) == 1 ? 1 : size(A, 1)
    data = ndims(A) == 1 ? collect(A) : vec(collect(A))          # column-major = VTK's interleaved component order
    nbytes = UInt64(sizeof(T) * length(data))
    buf = IOBuffer()
    write(buf, nbytes); write(buf, data)
    print(io, indent, "<DataArray type=\"", vtk_typename(T), "\" Name=\"", xml_escape(name), "\" NumberOfComponents=\"", ncomp, "\" format=\"binary\">\n", indent, "  ")
    print(io, base64encode(take!(buf)))
    print(io, "\n", indent, "</DataArray>\n")
end

"""
    write_vtu_file(path, X, E; pointdata=[], celldata=[])

Raw writer: X (2 x Nn or 3 x Nn), E (9 x Ne -> cell type 28, 8 x Ne -> 23, 1-based), pointdata / celldata as
`name => array` pairs (arrays ncomp x N or vectors, element types Float64/Float32/Int64/Int32/UInt8).
"""
function write_vtu_file(path::AbstractString, X::AbstractMatrix, E::AbstractMatrix{<:Integer}; pointdata=[], celldata=[])
    ENDIAN_BOM == 0x04030201 || error("write_vtu_file: little-endian host required")
    Nn = size(X, 2); nn, ne = size(E)
    ctype = nn == 9 ? UInt8(28) : nn == 8 ? UInt8(23) : error("write_vtu_file: elements with $nn nodes are not supported (Q9 or Q8)")
    pts = zeros(Float64, 3, Nn); pts[1:size(X, 1), :] .= X
    open(path, "w") do io
        print(io, "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n")
        print(io, "  <UnstructuredGrid>\n    <Piece NumberOfPoints=\"", Nn, "\" NumberOfCells=\"", ne, "\">\n")
        print(io, "      <Points>\n"); vtk_data_array(io, "Points", pts); print(io, "      </Points>\n")
        print(io, "      <Cells>\n")
        vtk_data_array(io, "connectivity", Int64.(vec(E) .- 1))
        vtk_data_array(io, "offsets", Int64.(nn .* (1:ne)))
        vtk_data_array(io, "types", fill(ctype, ne))
        print(io, "      </Cells>\n")
        print(io, "      <PointData>\n")
        for (name, A) in pointdata
            size(A, ndims(A)) == Nn || error("point data \"$name\": $(size(A)) does not match $Nn nodes")
            vtk_data_array(io, name, A)
        end
        print(io, "      </PointData>\n      <CellData>\n")
        for (name, A) in celldata
            size(A, ndims(A)) == ne || error("cell data \"$name\": $(size(A)) does not match $ne cells")
            vtk_data_array(io, name, A)
        end
        print(io, "      </CellData>\n    </Piece>\n  </UnstructuredGrid>\n</VTKFile>\n")
    end
    path
end

"ParaView collection file for a list of (file, time) snapshots (file names relative to the .pvd)."
function write_pvd(path::AbstractString, files::AbstractVector{<:AbstractString}, times::AbstractVector{<:Real})
    length(files) == length(times) || error("write_pvd: files and times differ in length")
    open(path, "w") do io
        print(io, "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n  <Collection>\n")
        for (f, t) in zip(files, times)
            print(io, "    <DataSet timestep=\"", t, "\" group=\"\" part=\"0\" file=\"", xml_escape(basename(f)), "\"/>\n")
        end
        print(io, "  </Collection>\n</VTKFile>\n")
    end
    path
end

mesh_celldata(mesh::Mesh) = ["material" => Int32.(mesh.mat), "region" => Int32[get(VTK_REGION_ID, r, 0) for r in mesh.region],
    "physical_region" => UInt8[r in (:interior,:exterior) for r in mesh.region]]

"Mesh only (cell data material and region)."
write_vtu(path::AbstractString, mesh::Mesh) = write_vtu_file(path, mesh.X, mesh.E; celldata=mesh_celldata(mesh))

"""
    nodal_fields(sol; fields=(:U,:W,:p,:Wrec,:stress), total=true) -> Dict{Symbol,Matrix{ComplexF64}}

Complex nodal arrays of the solution (ncomp x Nn): :U, :W, :Wrec (2 components), :p (1), :stress and :stress_eff (3:
xx, yy, xy). See the header of this file for the conventions.
"""
function nodal_fields(sol::Solution; fields=(:U, :W, :p, :Wrec, :stress), total::Bool=true)
    mesh, dm, x = sol.mesh, sol.dm, sol.x
    Nn = size(mesh.X, 2)
    fields = Symbol.(collect(fields))
    for f in fields
        f in VTU_FIELDS || error("nodal_fields: unknown field $f (allowed: $(join(VTU_FIELDS, ", ")))")
    end
    U = zeros(ComplexF64, 2, Nn); W = zeros(ComplexF64, 2, Nn); hasW = falses(Nn)
    for k in 1:Nn
        U[1, k] = x[dm.U[1, k]]; U[2, k] = x[dm.U[2, k]]
        if dm.W[1, k] > 0
            W[1, k] = x[dm.W[1, k]]; W[2, k] = x[dm.W[2, k]]; hasW[k] = true
        end
    end
    P = zeros(ComplexF64, 1, Nn); cntp = zeros(Int, Nn)
    S = zeros(ComplexF64, 3, Nn); S2 = zeros(ComplexF64, 3, Nn); cnts = zeros(Int, Nn)
    if :p in fields || :stress in fields
        for e in axes(mesh.E, 2)
            nodes = mesh.E[:, e]; m = sol.mats[mesh.mat[e]]
            Xe = mesh.X[:, nodes]; ue = local_solution(dm, mesh, x, e, m)
            hasp = isbiot(m) && !(m isa Biot && pressure_free(m))
            for (ln, k) in enumerate(nodes)
                f = point_fields(Xe, m, ue, REF_XI[ln], REF_ETA[ln]; ps=sol.ps)
                if hasp
                    P[1, k] += f.p; cntp[k] += 1
                end
                S[1, k] += f.st[1]; S[2, k] += f.st[2]; S[3, k] += f.st[3]
                S2[1, k] += f.s2[1]; S2[2, k] += f.s2[2]; S2[3, k] += f.s2[3]
                cnts[k] += 1
            end
        end
        for k in 1:Nn
            cntp[k] > 0 && (P[1, k] /= cntp[k])
            cnts[k] > 0 && (S[:, k] ./= cnts[k]; S2[:, k] ./= cnts[k])
        end
    end
    Wrec = zeros(ComplexF64, 2, Nn); hasrec = false
    if :Wrec in fields
        gp = gradp(sol)
        if gp === nothing
            @warn "nodal_fields: Wrec requested but the soil has no pressure unknowns (pressure-free, elastic or equal-order mode); Wrec is omitted"
        else
            hasrec = true
            m = sol.mats[1]
            # nodes with pressure: corner nodes carry p dofs, midside / centre nodes of pressure elements have a recovered gradient
            isp = falses(Nn)
            for e in axes(mesh.E, 2)
                me = sol.mats[mesh.mat[e]]
                (me isa Biot && haspdofs(me)) && (isp[mesh.E[:, e]] .= true)
            end
            for k in 1:Nn
                isp[k] || continue
                Wrec[:, k] .= recovered_W(m, sol.omega, U[:, k], gp[:, k])
            end
        end
    end
    if total
        for k in 1:Nn
            sol.inint[k] && continue
            fi = field(sol.inc, mesh.X[1, k], mesh.X[2, k])
            U[:, k] .+= fi.U
            hasW[k] && (W[:, k] .+= fi.W)
            cntp[k] > 0 && (P[1, k] += fi.p)
            if cnts[k] > 0
                S[1, k] += fi.st[1]; S[2, k] += fi.st[2]; S[3, k] += fi.st[3]
                S2[1, k] += fi.s2[1]; S2[2, k] += fi.s2[2]; S2[3, k] += fi.s2[3]
            end
            hasrec && hasW[k] && (Wrec[:, k] .+= fi.W)
        end
    end
    out = Dict{Symbol,Matrix{ComplexF64}}()
    :U in fields && (out[:U] = U)
    :W in fields && (out[:W] = W)
    :p in fields && (out[:p] = P)
    hasrec && (out[:Wrec] = Wrec)
    if :stress in fields
        out[:stress] = S; out[:stress_eff] = S2
    end
    out
end

pad3(A::AbstractMatrix) = size(A, 1) == 2 ? vcat(A, zeros(eltype(A), 1, size(A, 2))) : A

"Re / Im / abs / phase point-data arrays of the complex nodal fields (fixed order of the field names)."
function complex_pointdata(nf::Dict{Symbol,Matrix{ComplexF64}})
    pd = Pair{String,Any}[]
    for f in (:U, :W, :Wrec, :p, :stress, :stress_eff)
        haskey(nf, f) || continue
        A = pad3(nf[f]); n = string(f)
        push!(pd, n * "_re" => real.(A), n * "_im" => imag.(A), n * "_abs" => abs.(A), n * "_phase" => angle.(A))
    end
    pd
end

"Real snapshot arrays Re(F e^{-i omega t})."
function snapshot_pointdata(nf::Dict{Symbol,Matrix{ComplexF64}}, omega, t)
    ph = cis(-omega * t)
    pd = Pair{String,Any}[]
    for f in (:U, :W, :Wrec, :p, :stress, :stress_eff)
        haskey(nf, f) || continue
        push!(pd, string(f) => real.(pad3(nf[f]) .* ph))
    end
    pd
end

"""
    write_vtu(path, sol; fields=(:U,:W,:p,:Wrec,:stress), phases=0, total=true)

Solution fields on the mesh (see the header of src/post/vtu.jl). Returns a named tuple (vtu, snapshots, pvd) with the
written paths (`snapshots`, `pvd` empty / `nothing` unless `phases > 0`).
"""
function write_vtu(path::AbstractString, sol::Solution; fields=(:U, :W, :p, :Wrec, :stress), phases::Int=0, total::Bool=true)
    phases >= 0 || error("write_vtu: phases must be >= 0")
    nf = nodal_fields(sol; fields=fields, total=total)
    mesh = sol.mesh
    pd = complex_pointdata(nf)
    push!(pd, "drm_interior" => UInt8.(sol.inint))
    cd = mesh_celldata(mesh)
    write_vtu_file(path, mesh.X, mesh.E; pointdata=pd, celldata=cd)
    snaps = String[]; pvd = nothing
    if phases > 0
        stem = first(splitext(path))
        T = 2pi / sol.omega
        times = [T * (j - 1) / phases for j in 1:phases]
        for (j, t) in enumerate(times)
            f = @sprintf("%s_p%03d.vtu", stem, j - 1)
            spd = snapshot_pointdata(nf, sol.omega, t)
            push!(spd, "drm_interior" => UInt8.(sol.inint))
            write_vtu_file(f, mesh.X, mesh.E; pointdata=spd, celldata=cd)
            push!(snaps, f)
        end
        pvd = write_pvd(stem * ".pvd", snaps, times)
    end
    (; vtu=path, snapshots=snaps, pvd)
end
