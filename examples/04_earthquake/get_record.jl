# Download the El Centro 1940 north-south record (time [s], acceleration [g]) and check its SHA-256.
# The record is not redistributed with PoroWave. Usage: julia get_record.jl
using Downloads, SHA
const URL = "http://www.vibrationdata.com/elcentro_NS.dat"
const SHA256 = "fd6e0ec6ec0d8eb8ff01152ce86b8f2a815f18fd95bdc32fc7a655cd70dd45b0"
file = joinpath(@__DIR__, "elcentro_NS.dat")
isfile(file) || Downloads.download(URL, file)
digest = bytes2hex(sha256(read(file)))
digest == SHA256 || error("elcentro_NS.dat has SHA-256 $digest; expected $SHA256 (delete the file and download again)")
println("elcentro_NS.dat ready (", countlines(file), " lines, SHA-256 verified)")
