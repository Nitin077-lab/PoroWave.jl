<p align="center">
  <img src="docs/brand/porowave-2d-horizontal-color.svg" alt="PoroWave 2D" width="560">
</p>
<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25032739"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25032739.svg" alt="DOI 10.5281/zenodo.25032739"></a>
</p>

# PoroWave

PoroWave is a frequency domain finite element program for the undrained and partially drained seismic analysis of
lined openings in saturated ground. It solves the complete Biot equations (displacements of the solid and of the pore
water, and the pore pressure). Analyses at one frequency apply body and Rayleigh waves as the exact saturated free
field through the domain reduction method, absorb scattered waves in classical poroelastic perfectly matched layers,
and model liners of any smooth shape with impermeable, free-draining or leaky walls. Earthquake records are analyzed
for circular openings through transfer functions, with the free field of a one-dimensional finite element column,
multiaxial absorbing layers and equivalent-linear soil updated from the strains of the two-dimensional model. Every
analysis is defined in an input file and run from the command line; the mesh of an earthquake analysis is designed
automatically by the rules of the paper.

**Start here: [docs/PoroWave_User_Guide.pdf](docs/PoroWave_User_Guide.pdf)**. It covers installation,
a first run in five minutes, the input files, worked examples with expected results (including an earthquake analysis
of your own tunnel), checking a result, the verification checks and the reproduction of the paper.
[docs/PoroWave_User_Manual.pdf](docs/PoroWave_User_Manual.pdf) adds the theory and algorithms of the program and the
catalogue of all verification checks with their acceptance criteria.

## Installation

PoroWave needs [Julia](https://julialang.org) 1.12 (tested with 1.12.7).

```bash
git clone --branch v1.0.1 https://github.com/Nitin077-lab/PoroWave.jl.git
cd PoroWave.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## First run

```bash
julia --project=. bin/porowave.jl validate examples/01_first_run/tunnel_unlined.json
julia --project=. bin/porowave.jl run examples/01_first_run/tunnel_unlined.json --out out/first_run
```

The output folder holds `summary.json`, `wall.json` (stresses, pore pressure and displacements on the wall) and
`field.vtu` (open it in ParaView).

## Earthquake analysis of your own tunnel

```bash
cd examples/04_earthquake && julia get_record.jl && cd ../..          # El Centro 1940 NS, SHA-256 checked
julia --project=. bin/porowave.jl validate examples/04_earthquake/tunnel_eql_box.json
julia --project=. bin/porowave.jl earthquake examples/04_earthquake/tunnel_eql_box.json --out out/eq --workers 8
```

Copy the input file and give your tunnel (radius, depth, liner), your soil (G or Vs, Poisson's ratio, porosity,
permeability, Darendeli parameters) and your record (any two-column file, scaled to a target PGA, as outcrop, within
or surface motion). PoroWave designs the mesh, the absorbing layers and the frequencies, and writes the peak liner
forces and pore pressure with their time and angle, the histories, the free-field column and the equivalent-linear
soil around the tunnel. `--refine` repeats the analysis on the next finer mesh and reports the change; the summary
warns when the strains leave the range of the equivalent-linear method.

## Examples

| Folder | Content |
|---|---|
| `examples/01_first_run` | unlined circular tunnel under a Rayleigh wave (problem file) |
| `examples/02_lined_tunnel` | lined tunnel with an impermeable and a free-draining liner |
| `examples/03_shapes` | rounded box (built-in mesh) and horseshoe (Gmsh) liners under an SV wave |
| `examples/04_earthquake` | earthquake input files: equivalent-linear analyses of the paper (Sections 6.1 and 6.3) and a linear analysis with the workflow of Section 6.2 |
| `examples/05_python` | the first example driven from Python |
| `examples/tunnel`, `examples/body_waves` | further problem files |

## Verification

```bash
POROWAVE_TEST_TIER=portable julia --project=. -t 4 runtests.jl     # self-contained checks, minutes
julia --project=. -t 8 runtests.jl g1 g2 g18                       # selected checks
# all checks (hours): G51 starts from the stored G49 state of the data archive (see "Reproducing the paper")
mkdir -p results/paper && tar -xzf PoroWave-1.0-paper-results.tar.gz -C results/paper
POROWAVE_G49_SEED="$PWD/results/paper/g49_seed" julia --project=. -t 8 runtests.jl
```

Without `POROWAVE_G49_SEED`, a run of all checks skips G51 with a note.

PASS or FAIL comes from the acceptance tests of each check. Each run writes its results to
`results/runs/<time>_<process>/` and reports, for every check, whether its record is identical to the stored results
in `test/ref` within 1e-8. A larger difference is reported, not failed: it is common on another computer, but read the
per-quantity record `gNN_regression.json` before attributing it to round-off (see `test/ref/README.md`).
The full set needs `gfortran` (G1, G12), Python 3 with NumPy, SciPy and mpmath (`pip install numpy scipy mpmath`;
G37, G38, G41-G51) and the optional MUMPS.jl (G94); checks whose requirement is missing are skipped with a note and listed in
`summary.json`.

## Reproducing the paper

`scripts/paper/REPRODUCE.md` gives, for every table and figure of the main text of the paper, the command that
recomputes it or the stored result it is drawn from. The stored
results of the paper's runs are in the data archive `PoroWave-1.0-paper-results.tar.gz` of the release, archived at [doi.org/10.5281/zenodo.25033107](https://doi.org/10.5281/zenodo.25033107) (extract it
into `results/paper/`). The inclined SV study, checks G54-G59 and G61, the body-wave columns of Table 9 and the
partially permeable liner and u-p studies (Sections 6.6 and 6.7) are given as stored results only; their drivers are
not part of the release. The El Centro record is not redistributed: `examples/04_earthquake/get_record.jl` downloads it and checks its
SHA-256.

## Third-party software

PoroWave is MIT-licensed. It uses, without redistributing them: UMFPACK through Julia's SparseArrays (SuiteSparse,
GPL-2.0-or-later), optionally MUMPS (CeCILL-C) through MUMPS.jl, and optionally Gmsh (GPL-2.0-or-later) as an
external mesher.

## Citation

Please cite the software (see `CITATION.cff`) and the paper:
N. Tiwari, S. Subedi, S. Khare, N. S. H. Chy, O. Adekunle, B. Nepal. *PoroWave: a frequency domain finite element
program for undrained and partially drained seismic analysis of lined openings in saturated ground*. Computers and
Geotechnics (under review).

## License

MIT License, Copyright (c) 2026 Nitin Tiwari. See `LICENSE`.
