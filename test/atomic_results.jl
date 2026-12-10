# Preserve the established JSON schema (complex -> [real,imag], nonfinite ->
# strings). Stream recursive containers rather than allocating a second raw
# sample tree. A failed write keeps the previous complete result and its partial.
function stream_result(io,x::Union{NamedTuple,AbstractDict})
    write(io,'{');firstitem=true
    for (k,v) in pairs(x)
        firstitem || write(io,',');firstitem=false
        JSON3.write(io,string(k));write(io,':');stream_result(io,v)
    end
    write(io,'}')
end
function stream_result(io,x::Union{AbstractVector,Tuple})
    write(io,'[');firstitem=true
    for v in x
        firstitem || write(io,',');firstitem=false;stream_result(io,v)
    end
    write(io,']')
end
stream_result(io,x::Complex)=stream_result(io,(real(x),imag(x)))
stream_result(io,x::AbstractFloat)=JSON3.write(io,isfinite(x) ? x : string(x))
stream_result(io,x)=JSON3.write(io,x)
function write_atomic_result(path,d)
    partial=path*".partial."*string(getpid())*"."*string(time_ns())
    open(partial,"w") do io
        stream_result(io,d);write(io,'\n');flush(io)
    end
    # Same-directory rename replaces atomically. Avoid mv's destructive
    # fallback on rename errors; keep the old complete result if publication
    # fails (quota/permission/filesystem errors remain visible to the caller).
    Base.Filesystem.rename(partial,path)
    path
end
