# Reproducing the tables and figures of the paper

This file lists, for every table, figure and quoted number of the main text, the commands that produce it from the
repository root, the environment, the approximate cost and the output file, or the stored result when no driver is
released. Rerun scripts are included for the earthquake analyses, the static shape comparisons and the comparisons
with pyStrata and OpenSees. Checks G54-G59 and G61, the body-wave columns of Table 9, the studies of Sections 6.6 and
6.7 and the comparison with the Abaqus user elements are given as stored results only; their drivers are not part of
the release. Figure 5(c) is replotted from stored figure data.

Costs are taken from the logs of the runs of the paper (AMD EPYC 7702P and Intel Xeon Silver 4214 nodes, one thread
per process unless stated). "Not traced" means that the command line of the paper run was not kept. The command given
was reconstructed from the recorded options and the output file name; check a rerun against the configuration fields
of the stored result.

## 1. Stored results

The results of the paper are in the data archive `PoroWave-1.0-paper-results.tar.gz` (archived at https://doi.org/10.5281/zenodo.25033107 and
attached to the release). Extract it so that its folders lie in `results/paper/`:

```bash
mkdir -p results/paper
tar -xzf PoroWave-1.0-paper-results.tar.gz -C results/paper
```

| Folder in `results/paper/` | Content |
|---|---|
| `eql/` | `B_rows.json` (rows of the meshes, levels 0-2) |
| `P2/` | 0.1 g analyses of Sections 4.4 and 6.1 (`C_*.json`); `results_dump.tsv` is not stored, `dump_results.py` writes it (Section 4.4) |
| `P2G4/` | 0.4 g analyses of Section 4.4 |
| `P2JAC/` | Jacobian (Arnoldi) estimates of Section 4.4 |
| `PD/` | absorbing-layer study of Section 3.4 (`PD_L0_*.json`) |
| `P2CK/` | earthquake checks A(a)-A(c), B(c)-2D, B(d) |
| `P2A3/` | El Centro demonstration (Section 6.2, Figure 7) |
| `P2B/` | equivalent-linear tunnel analyses (Section 6.3, check B(e)) |
| `box32x16_runs/`, `rev1/results/`, `rev1b/results/`, `rev1c/` | timing (Table 3), horseshoe profiles (Table 8), pyStrata and OpenSees comparisons |
| `eql_raw/` | column checks B(a)-B(c) (`B_column.json`, `Ba_surface_tf.csv`), column profiles `Bb_column_<pga>g_profile.csv` and `C_std_L0.json` used by the closed-form and liquefaction scripts |
| `runs/` | mesh refinement and timing records (`richardson*.json`) |
| `verification/` | stored records of the checks of Table 5 and the Supplementary Material (G1-G17, G54-G56, G58, G61, G74-G79, inclined waves, published solutions, shallow tunnel, shapes) and of the closed-form (Table 6) and Rayleigh-wave (Table 9) rows; subfolders listed in `README.txt` of the archive |

Stored results of supplementary studies quoted in the main text are in four further folders:
`results/paper/fig5` (data of Figure 5), `results/paper/body` (Table 9, body waves), `results/paper/up`
(Section 6.7) and `results/paper/hydraulic` (Section 6.6). `results/paper/g49_seed` holds the stored G49 state for
check G51 (`test/ref/README.md`).

The save helper of the earthquake scripts (`save` in `scripts/eql/common.jl`) stops with an error instead of replacing
an existing JSON result (`EQL_OVERWRITE=1` replaces it); other outputs may be overwritten. Reruns below therefore
write to `results/rerun/<folder>`. Compare them with `results/paper/<folder>`.

## 2. Setup

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.add("MUMPS")'   # MUMPS.jl: needed by the full workflow
julia --project=. examples/04_earthquake/get_record.jl                  # El Centro 1940 NS -> examples/04_earthquake/elcentro_NS.dat
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 POROWAVE_MUMPS_WORKSPACE_PERCENT=100
export EQL_RECORD=examples/04_earthquake
RR=results/rerun
FIGENV=$HOME/figenv   # Julia environment with CairoMakie, LaTeXStrings, MathTeXEngine and JSON (any path)
```

- The full workflow needs MUMPS (MUMPS.jl): the earthquake scripts use it by default (`scripts/eql/common.jl`;
  `EQL_BACKEND=umfpack` selects UMFPACK), `EQL_REUSE=1` reuses its analysis and check G94 requires it.
- The paper drivers read `/proc` for memory statistics. They run on Linux only.
- `test/shapes_common.jl` passes the Gmsh script path to a shell unquoted. Use a checkout path without spaces.
- `EQL_WORKERS=n` solves the frequencies on n local processes, each with one single-threaded MUMPS instance.
- The figure scripts need a Julia environment with CairoMakie, LaTeXStrings, MathTeXEngine and JSON
  (`$FIGENV` above). The figure data scripts need `PW_SRC=$PWD`.
- Python 3 with NumPy is required. `scripts/eql/eql_column.jl` calls `python3 -I python/eql_shake.py`. The
  external comparisons need `pystrata==0.5.4` and `openseespy` (OpenSees 3.7.1). Gmsh (Python API) is needed for
  the horseshoe meshes, and SciPy and Gmsh for the independent static program (`python/independent_static`).

Rows of the earthquake meshes and the column checks B(a)-B(c), all three levels (single process, minutes):

```bash
mkdir -p $RR/eql
env EQL_OUT=$RR/eql EQL_ROW_LEVELS=0,1,2 julia --project=. scripts/eql/eql_column.jl   # B_rows.json, B_column.json, Bb_column_*_profile.csv
prep() { mkdir -p "$1" && cp $RR/eql/B_rows.json "$1/"; }                               # every new EQL_OUT folder needs B_rows.json
```

Scripts that read `B_rows.json` include `compare_practice.jl`, `eql_2d.jl`, `pml_diag.jl`, `bench_phases.jl`,
`column_export.jl`, `check_paper_models.jl` and `eql_fields.jl`. `a3_elcentro.jl` and `b_timedomain.jl` do not read it.

### User-level route

Three problem files run the main earthquake cases without the paper scripts:

```bash
julia --project=. bin/porowave.jl earthquake examples/04_earthquake/tunnel_linear_surface.json --out out/eq_linear --workers 8   # workflow of Section 6.2 (small-strain damping; the paper used none: a3_elcentro.jl)
julia --project=. bin/porowave.jl earthquake examples/04_earthquake/tunnel_eql_box.json --out out/eq_box --workers 8        # Section 6.1, full analysis, kD 1e-5, impermeable, 0.1 g
julia --project=. bin/porowave.jl earthquake examples/04_earthquake/tunnel_eql_demo.json --out out/eq_demo --workers 8       # Section 6.3
```

The paper scripts below remain the reference route.

### Helper for the earthquake analyses

`camp` runs `compare_practice.jl` with the settings of the paper campaign. Arguments after the case override them,
and all variables are set per call through `env`.

```bash
camp() {  # camp <EQL_OUT> <case> [VAR=value ...]
  out=$1; c=$2; shift 2
  env EQL_OUT=$out CMP_PGA=0.1 CMP_BOX=32:16 CMP_LEVEL=0 EQL_WORKERS=10 EQL_MAXIT=30 EQL_TRACE=1 EQL_REUSE=1 \
      EQL_ASSEMBLY=planned "$@" julia --heap-size-hint=12G --project=. scripts/eql/compare_practice.jl $c
}
```

Campaign settings: level 0 uses `EQL_WORKERS=10`, levels 1 and 2 use `EQL_WORKERS=12`. An analysis needs four to six
sweeps of 110 frequencies. On one thread, one frequency of the level-0 model takes 8.9-10.0 s (Table 3). The level-1
and level-2 sweeps of `eql_2d.jl` took 1.9 and 3.8 times as long as level 0.

## Figures 1, 3 and 4 (schematics)

```bash
bash scripts/paper/make_tikz_figures.sh results/rerun/figures      # Figure_1.pdf, Figure_3.pdf, Figure_4.pdf
```

Requires pdflatex. No computation.

## Table 1

Comparison with published programs. No computation.

## Figure 2 (meshes)

```bash
prep $RR/figdata
# circular liner, reference mesh (default box 16 x 12 m); reruns the 0.4 g full analysis and writes its fields
env PW_SRC=$PWD EQL_OUT=$RR/figdata EQL_WORKERS=8 julia --project=. scripts/figs/eql_fields.jl full5   # fig_eql_full5.jls
# horseshoe and circle, finest dynamic level; the meshes come from the Table 8 runs ($RR/rev1/shapes/meshes)
env PW_SRC=$PWD POROWAVE_RESULTS=$RR/figdata julia --project=. scripts/figs/shapes_fields.jl $RR/rev1/shapes/meshes hs_sv
env PW_SRC=$PWD POROWAVE_RESULTS=$RR/figdata julia --project=. scripts/figs/shapes_fields.jl $RR/rev1/shapes/meshes ci_sv
julia --project=$FIGENV scripts/figs/figs_rewrite.jl $RR/figdata $RR/figures meshes                   # fig_meshes.pdf
```

Only the meshes are drawn.

## Table 2 (rules) and the numbers it quotes

| Check | Command | Output |
|---|---|---|
| Absorbing layers, domain doubled, ≤0.23 % | `julia --project=. runtests.jl g4`; `env VERIF2_OUT=$RR/verif2 julia --project=. scripts/verif2/pml_rule.jl rayleigh` | `pml_rayleigh.json` |
| El Centro model, transfer functions at four frequencies, ≤0.34 % | `scripts/eql/a3_elcentro.jl` (Figure 7) | `A3_elcentro.json`, key `pml_domain_check` |
| Midpoints added, ≤1.6e-4 | `scripts/eql/eql_2d.jl demo` (Section 6.3); printed as "interpolation check (midpoints added)" | `B_2d_demo_ramp_2_2.json` |
| Pulse window doubled, 1.3e-6; frequency step halved, 9.4e-5 | `scripts/eql/b_timedomain.jl`; `scripts/eql/a3_elcentro.jl` | `A_b_timedomain.json`; `A3_elcentro.json`, key `interp_check` |
| Column against pyStrata and the transfer-matrix program | Table 5 | |
| Six-mesh extrapolation, uncertainty < 0.2 % | Table 5 | |

## Section 3.4: absorbing layers of the layered model

```bash
prep $RR/PD
# classical layer (ratio 0), 32 x 16 m box, 16, 32, 48 and 64 elements across the 16 m layer, two factorizations per
# frequency, 13 frequencies (default PD_FREQS)
for n in 16 32 48 64; do env EQL_OUT=$RR/PD CMP_LEVEL=0 EQL_PML_RATIO=0 PD_FAST=0 CMP_BOX=16:16 CMP_PML=16:$n julia --project=. scripts/eql/pml_diag.jl; done
# classical layer, reference box 96 x 16 m
env EQL_OUT=$RR/PD CMP_LEVEL=0 EQL_PML_RATIO=0 PD_FAST=0 CMP_BOX=48:16 julia --project=. scripts/eql/pml_diag.jl
# multiaxial layer (default ratio 0.02), the five frequencies of the stored runs
F=0.05,0.1,0.2,0.5,1.0
for n in 16 32 48 64; do env EQL_OUT=$RR/PD CMP_LEVEL=0 PD_FAST=1 PD_FREQS=$F CMP_BOX=16:16 CMP_PML=16:$n julia --project=. scripts/eql/pml_diag.jl; done
for b in 32:16 48:16; do env EQL_OUT=$RR/PD CMP_LEVEL=0 PD_FAST=1 PD_FREQS=$F CMP_BOX=$b julia --project=. scripts/eql/pml_diag.jl; done
julia --project=. runtests.jl g100
```

Each classical case solves 13 frequencies and each multiaxial case five, on one process, in minutes. Output:
`PD_L0_<tags>.json`. The command lines of the stored files are not traced; the settings (`box`, `pml`, `freqs` and,
in the multiaxial runs, `pml_ratio`) are recorded in each file. The current script appends `_mpml<ratio>` to the
name only when the ratio differs from the default 0.02, whereas the stored files were named by the earlier script.
Compare by box, layers and ratio:

| Rerun (`$RR/PD`) | Stored (`results/paper/PD`) | Box, elements across the layer, ratio |
|---|---|---|
| `PD_L0_box_16_16_pml_16_16_mpml0p0.json` | `PD_L0_box_16_16.json` | 32 x 16 m, 16, classical |
| `PD_L0_box_16_16_pml_16_<n>_mpml0p0.json` | `PD_L0_box_16_16_pml_16_<n>.json` | 32 x 16 m, n = 32, 48, 64, classical |
| `PD_L0_box_48_16_mpml0p0.json` | `PD_L0_box_48_16.json` | 96 x 16 m, 16, classical |
| `PD_L0_box_16_16_pml_16_<n>.json` | `PD_L0_box_16_16_pml_16_<n>_mpml0p02.json` | 32 x 16 m, n = 16, 32, 48, 64, ratio 0.02 |
| `PD_L0_box_32_16.json` | `PD_L0_box_32_16_mpml0p02.json` | 64 x 16 m, 16, ratio 0.02 |
| `PD_L0_box_48_16.json` | `PD_L0_box_48_16_mpml0p02.json` | 96 x 16 m, 16, ratio 0.02 |

The stored `PD_L0_box_32_16.json` holds ratio 0.1, not 0.02, and the stored `PD_L0_box_32_16_mpml0p0.json` is the
classical layer on the 64 x 16 m box at the five frequencies. The other stored `PD` files (`_mpml0p05`, `_mpml0p1`,
`_mpml0p2`, `_bs`, `_bmax`, `_bre`, `_nq`) are trial designs of the layer (options `PD_MPML`, `PD_BETA_SCALE`,
`PD_BETA_MAX`, `PD_BETA_RE`, `PD_PML_NQ` of `pml_diag.jl`).

## Section 3.6: numbers of the implementation

- Absorbing-layer resolution limit (0.013 % → 0.5 % and 6 %): `julia --project=. scripts/checks/calib_pml.jl`.
  It writes `scripts/checks/calib_pml.json` next to the script.
- Model checks on the level-0 mesh (32 x 16 m box, prescribed row moduli G/Gmax = 0.5-0.9, absorbing layers not
  counted; smallest value 15.35 elements per shear wavelength at 8 Hz):
  `prep $RR/checks; env EQL_OUT=$RR/checks CMP_BOX=16:16 julia --project=. scripts/checks/check_paper_models.jl`.
  Output: `check_paper_models.json`.
- 6 s per frequency: stored results, `results/paper/runs/richardson.json`.
- 21.9 GB for 1.6e6 unknowns: stored results, `results/paper/runs/fifth_followup_summary.json`, from the backend
  benchmark of check G62.

## Table 3 (cost)

```bash
# combination of frequencies against HHT on the same model (single thread; about 1.2 h: 474-779 s for the 122
# frequencies plus 539, 1 184 and 2 106 s for the three HHT runs; peak memory 5.5-6.0 GB)
mkdir -p $RR/rev1
env EQL_OUT=$RR/rev1 julia --project=. scripts/eql/b_timedomain.jl                                   # A_b_timedomain.json
# steps of one frequency of the earthquake model (single thread; minutes)
prep $RR/rev1b
env EQL_OUT=$RR/rev1b CMP_BOX=16:16 julia --project=. scripts/eql/bench_phases.jl                    # bench_phases.json
# full equivalent-linear analysis: default, then with assembly pattern and reuse (8 processes; 710 s and 569 s)
prep $RR/box32x16_runs; prep $RR/rev1c/results_T
env EQL_OUT=$RR/box32x16_runs EQL_WORKERS=8 CMP_PGA=0.1 CMP_BOX=16:16 \
  julia --heap-size-hint=12G --project=. scripts/eql/compare_practice.jl full:1e-5:impermeable
env EQL_OUT=$RR/rev1c/results_T EQL_WORKERS=8 CMP_PGA=0.1 CMP_BOX=16:16 EQL_REUSE=1 EQL_ASSEMBLY=planned \
  julia --heap-size-hint=12G --project=. scripts/eql/compare_practice.jl full:1e-5:impermeable
# timings of the rerun (section "T7 timing" of paper_numbers.py, from the four output folders above)
python3 scripts/paper/paper_numbers.py --only T7 --rev1 $RR/rev1 --rev1b $RR/rev1b --box32 $RR/box32x16_runs --rev1c $RR/rev1c
# timings of the paper (stored results, defaults under results/paper/)
python3 scripts/paper/paper_numbers.py --only T7
```

Times depend on the machine. The paper values were measured on one AMD EPYC 7702P node; without the folder options,
`paper_numbers.py` prints these archived timings, not those of a rerun.

Without `--only`, `paper_numbers.py` prints all its sections. It then reads the folders `box32x16_runs`, `rev1`,
`rev1b` and `rev1c` (options `--box32`, `--rev1`, `--rev1b`, `--rev1c`; defaults under `results/paper/`), which must be
complete, so run it on the stored results or on a complete rerun. `--only T4,T7` prints only the named sections and
reads only their files.

## Table 4 (soils)

Input data. α and M follow from `src/material.jl`.

## Figure 5 (verification)

| Panel | Source |
|---|---|
| (a) lined cavity against the series | stored results: `results/paper/fig5/verification_fe_series.json`, built from the records of check G58 |
| (b) horseshoe against the static program | stored results: `results/paper/fig5/indep_hs_drained_shear.csv` (`python/independent_static/run_cases.py`, check (b)) |
| (c) ellipse against Inglis | stored figure data: `results/paper/fig5/verif_inglis.csv` (finite element and exact hoop stress on the wall; `test/shapes_static.jl`, check (a), finest mesh, vertical stress) |
| (d) Ricker pulse, combination of frequencies against HHT | `scripts/eql/b_timedomain.jl` → `b_timedomain_histories.csv` |

```bash
mkdir -p $RR/fig5 && cp results/paper/fig5/* $RR/fig5/ && cp $RR/rev1/b_timedomain_histories.csv $RR/fig5/
julia --project=$FIGENV scripts/figs/figs_rewrite.jl $RR/fig5 $RR/figures verification              # fig_verification.pdf
```

`fig5/` holds the figure data `verif_hs_geometry.csv`, `verif_hs_joins.csv` and `verif_inglis.csv` written by
`scripts/figs/verif_export.jl`. Its input for panel (c), the finest-level static result of the ellipse, is not
distributed, so panel (c) is reproduced from the stored figure data.

## Table 5 (verification checks)

| Rows | Command | Status |
|---|---|---|
| G1-G17, G71, G72 | `julia --project=. runtests.jl g{1..17} g71 g72` | executable gates. G1 needs gfortran and the Fortran routine in `test/fortran`. G5-G7, G9, G10 and G72 compare with closed-form values stored in `test/oracles/tust_recorded.json` |
| G74-G79, G93-G98, G100 | `julia --project=. runtests.jl g{74..79} g{93..98} g100` | executable gates |
| G54-G59, G61, inclined SV, partially permeable liner | drivers not part of the release | stored results only (Supplementary Material; `results/paper/verification`, indexed in `results/paper/README.txt`; final G58 and G59 records in `results/paper/runs/fifth_followup_summary.json`) |
| Published solutions (Bobet 2003, Mei 1984, Hasheminejad 2008) | | stored results (Supplementary Material) |
| Shallow tunnel, second implementation (Abaqus user elements) | | stored results only |
| Soil column against pyStrata | see below | rerunnable |
| Horseshoe liner against OpenSees | see below | rerunnable |
| Earthquake checks A(a)-A(d) | `scripts/eql/a_freefield.jl`, `a3_undrained.jl`, `b_timedomain.jl`, `a3_elcentro.jl`, each with `EQL_OUT` set | rerunnable |
| Column checks B(a)-B(c) | `scripts/eql/eql_column.jl` (Setup) | rerunnable |
| Tunnel checks B(c)-2D, B(d), B(e) | `prep $RR/P2CK; env EQL_OUT=$RR/P2CK EQL_ZONE=ramp:2:2 EQL_WORKERS=12 julia --project=. scripts/eql/eql_2d.jl small` (and `ff`); `mesh`, `mesh2` and `demo` in `$RR/P2B` | rerunnable. One sweep of 110 frequencies took 60 s (level 0), 114 s (level 1) and 228 s (level 2) on 12 workers |
| Liners of any shape (a)-(c) | `test/shapes_static.jl`, `python/independent_static/run_cases.py`, `test/shapes_compare_static.jl`, `test/shapes_dynamic.jl` (`ci_gen` at level 1.0 and `ci_sv` at level 1.6, for check (c)), `test/shapes_assess.jl`, in the order given below | scripts and stored results (`results/paper/verification/shapes`) |
| Six-mesh uncertainty, circular liner | `env VERIF2_OUT=$RR/verif2 julia --project=. scripts/verif2/gci4.jl h2_kD1e-5`, then `h2_kD1e-3`, then `scripts/verif2/assess_gci_pml.jl` → `gci4.json` | rerunnable; large meshes, several hours. Six meshes are computed; the reported uncertainty is the fit to the finest four (`ls_finest4`). The key `budget` of the stored `gci4.json` (the uncertainty budget of the Supplementary Material) is archive-only: it was added from these results and is not written by the scripts |
| Six-mesh uncertainty, horseshoe | `for c in hs_sv hs_ray; do env POROWAVE_RESULTS=$RR/shapes6 SHAPES_CASE=$c SHAPES_LEVELS=0.8,1.0,1.25,1.6,2.0,2.5 julia --project=. test/shapes_dynamic.jl; done`, then `env POROWAVE_RESULTS=$RR/shapes6 julia --project=. test/shapes_assess.jl`. Without `SHAPES_LEVELS`, `shapes_dynamic.jl` uses the four levels of Table 8 | scripts and stored results |

Checks of the liners of any shape, in dependency order (needs Gmsh with its Python API, NumPy and SciPy for the
independent program, and MUMPS for `shapes_dynamic.jl`). Check (a) is the ellipse against Inglis; check (b) compares
the finest PoroWave level with the independent program on four meshes (`INDEP_LEVELS=4`; the default is three), as in
the stored verdict. Check (c) compares the circular liner on the general path (`ci_sv`, level 1.6) with the circular
liner on the mesh of the built-in generator (`ci_gen`, level 1.0); both runs must be in the results directory of the
assessor, which otherwise leaves out the comparisons (c1) and (c2) without an error:

```bash
SS=$RR/shapes_static
env POROWAVE_RESULTS=$SS SHAPES_STATIC=inglis julia --project=. test/shapes_static.jl        # static/S2a_inglis_verdict.json (check (a))
env POROWAVE_RESULTS=$SS SHAPES_STATIC=independent julia --project=. test/shapes_static.jl   # static/shapes_definitions.json, static/indep_*.json
env INDEP_LEVELS=4 python3 python/independent_static/run_cases.py $SS/static/shapes_definitions.json $SS/indep   # 8 cases x 4 meshes
env POROWAVE_RESULTS=$SS julia --project=. test/shapes_compare_static.jl                     # S2b_independent_verdict.json (check (b))
env POROWAVE_RESULTS=$SS SHAPES_CASE=ci_gen julia --project=. test/shapes_dynamic.jl         # dynamic/ci_gen_1.0.json (default level 1.0)
env POROWAVE_RESULTS=$SS SHAPES_CASE=ci_sv SHAPES_LEVELS=1.6 julia --project=. test/shapes_dynamic.jl   # dynamic/ci_sv_1.6.json
env POROWAVE_RESULTS=$SS julia --project=. test/shapes_assess.jl                             # S4_dynamic_assessment.json, entries c1, c2 (check (c))
```

Without `SHAPES_STATIC`, `shapes_static.jl` runs only check (a). Compare with
`results/paper/verification/shapes/S2a_inglis_verdict.json`, `S2b_independent_verdict.json` and the entries `c1` and
`c2` of `S4_dynamic_assessment.json`. With only the two circle runs in `$SS`, the assessor reports the other cases of
`S4_dynamic_assessment.json` as missing; they come from the dynamic runs of Table 8 and of the six-mesh uncertainty.

pyStrata comparison (4 threads; minutes):

```bash
prep $RR/rev1
env EQL_OUT=$RR/rev1 CMP_BOX=16:16 EQL_COL_TOL=0.001 JULIA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 \
  julia --project=. scripts/eql/column_export.jl                                          # column_export.json
python python/pystrata_compare.py $RR/rev1/column_export.json $RR/rev1/pystrata_compare.json
python python/pystrata_iterations.py $RR/rev1/column_export.json                          # convergence of the pyStrata iteration
```

OpenSees comparison (three meshes, up to 1.0e6 unknowns; time and memory not recorded):

```bash
python python/opensees_horseshoe.py results/paper/fig5 $RR/rev1/opensees_hs.json 1,2,3   # reads indep_hs_drained_{shear,uniaxial}.csv
```

## Section 4.4 (two-dimensional iteration and its boundary zone)

```bash
prep $RR/P2
# standard analyses (64 x 16 m box, levels 0-2; 96 x 16 m box, level 0)
camp $RR/P2 std
camp $RR/P2 std CMP_LEVEL=1 EQL_WORKERS=12
camp $RR/P2 std CMP_LEVEL=2 EQL_WORKERS=12
camp $RR/P2 std CMP_BOX=48:16
# reference: full analysis with update, kD = 1e-5 m/s, impermeable liner, levels 0, 1, 2
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_LEVEL=1 EQL_WORKERS=12
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_LEVEL=2 EQL_WORKERS=12
# box 96 x 16 m: levels 0, 1, 2; box 96 x 18 m: levels 0, 1
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=48:16
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=48:16 CMP_LEVEL=1 EQL_WORKERS=12
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=48:16 CMP_LEVEL=2 EQL_WORKERS=12
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=48:18
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=48:18 CMP_LEVEL=1 EQL_WORKERS=12
# smaller (1/2 m) and larger (3/6 m) boundary zone: levels 0 and 1
for z in ramp:1:1 ramp:3:3; do
  camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_ZONE=$z
  camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_ZONE=$z CMP_LEVEL=1 EQL_WORKERS=12; done
# tolerance 0.2 % (level 0)
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_TOL=0.002
# box narrowed to 32 x 16 m, 48 elements across the absorbing layers (level 1)
camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=16:16 CMP_PML=16:48 CMP_LEVEL=1 EQL_WORKERS=12
# update restricted to 1.5R, 2R and 3R of the centre (kD = 1e-5 m/s, impermeable liner, level 0: the values of the text)
for z in 3:1 4:2 6:2; do camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_RADIAL=$z; done
# leading eigenvalue of the linearized update (Arnoldi, ten directions): levels 0 and 1
prep $RR/P2JAC
camp $RR/P2JAC full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_JACOBIAN=10
camp $RR/P2JAC full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_JACOBIAN=10 CMP_LEVEL=1 EQL_WORKERS=12
# summaries
python3 scripts/paper/dump_results.py $RR/P2 > $RR/P2/results_dump.tsv
NS_DEPTH=1.4 python3 scripts/paper/near_surface.py $RR/P2/C_full_1e-5_impermeable_L*_box_32_16_diagall_pga0p1.json
```

The stored folder `P2` also holds radial-zone runs for the other seven cases at level 0, and for kD = 1e-7 and
1e-5 m/s (impermeable liner) and 1e-2 m/s (both liners) at level 1. These runs use the same command with the case
and level changed. The commands of the tolerance, narrowed-box and Jacobian runs were reconstructed from the recorded
options and output file names; the original command lines were not kept. Check a rerun against the configuration
fields of each stored result. `REGION_TOL=0.01 julia --project=. scripts/eql/region_check.jl <runs in order of
increasing region>` applies the region check of the program, with the 1 % tolerance of the paper, to such a set of runs.

0.4 g paragraph (stored folder `P2G4`; cost not recorded; not traced line by line):

```bash
prep $RR/P2G4
for L in 0 1 2; do W=$([ $L = 0 ] && echo 10 || echo 12)
  camp $RR/P2G4 std CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_LEVEL=$L EQL_WORKERS=$W
  camp $RR/P2G4 full:1e-5:impermeable CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_LEVEL=$L EQL_WORKERS=$W; done
camp $RR/P2G4 full:1e-5:impermeable CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 CMP_BOX=48:16
camp $RR/P2G4 full:1e-5:impermeable CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_TOL=0.002
camp $RR/P2G4 full:1e-5:impermeable CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_RELAX=0.5
camp $RR/P2G4 full:1e-5:impermeable CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_RELAX=0.5 CMP_LEVEL=1 EQL_WORKERS=12
camp $RR/P2G4 full:1e-5:impermeable CMP_PGA=0.4 EQL_DIAG=_diagall EQL_DIAG_ALL=1 EQL_ANDERSON=5 EQL_VARIABLE=strain
python3 scripts/paper/dump_results.py $RR/P2G4 > $RR/P2G4/results_dump.tsv
```

Liquefaction factor of safety (Sections 4.4 and 6.1). It needs the column profiles of `eql_column.jl` and the standard
analysis without `CMP_PGA` and `CMP_BOX` (file `C_std_L0.json`, both PGAs):

```bash
prep $RR/eql_raw && cp $RR/eql/Bb_column_*_profile.csv $RR/eql_raw/
env EQL_OUT=$RR/eql_raw EQL_WORKERS=10 julia --heap-size-hint=12G --project=. scripts/eql/compare_practice.jl std
python3 scripts/paper/liquefaction_check.py $RR/eql_raw                 # stored inputs: results/paper/eql_raw
```

## Table 6, Figure 6 and Section 6.1

```bash
prep $RR/P2
CASES="1e-7:impermeable 1e-5:impermeable 1e-3:impermeable 1e-2:impermeable 1e-7:free_draining 1e-5:free_draining 1e-3:free_draining 1e-2:free_draining"
skip() { [ -e "$1" ]; }   # skip if the result file exists (already produced in Section 4.4)
skip $RR/P2/C_std_L0_box_32_16_pga0p1.json || camp $RR/P2 std                     # standard undrained and drained
for c in $CASES; do camp $RR/P2 full:$c CMP_NOLOCAL=1; done                       # full analysis without update
for c in $CASES; do f=$RR/P2/C_full_${c/:/_}_L0_box_32_16_diagall_pga0p1.json    # full analysis with update
  skip $f || camp $RR/P2 full:$c EQL_DIAG=_diagall EQL_DIAG_ALL=1; done
python3 scripts/paper/dump_results.py $RR/P2 > $RR/P2/results_dump.tsv
python3 scripts/paper/table6.py $RR/P2/results_dump.tsv                           # rows, ratios and numbers of Section 6.1
python3 scripts/paper/closed_form_rows.py results/paper/eql_raw                   # closed-form row (relative stiffness method)
```

The total-stress two-dimensional row is the full analysis with update at kD = 1e-7 m/s and an impermeable liner.
There are 17 analyses at level 0; each is estimated at 10-20 min on 10 processes. `closed_form_rows.py` reads
`Bb_column_0.1g_profile.csv` and `Bb_column_0.4g_profile.csv` (folder as for the liquefaction check).

Further analyses quoted in Section 6.1 (kD = 1e-5 m/s, impermeable liner, level 0; each run as `camp $RR/P2 std <VAR>`,
`camp $RR/P2 full:1e-5:impermeable CMP_NOLOCAL=1 <VAR>` and `camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 <VAR>`):

| Quantity | `<VAR>` |
|---|---|
| Concrete liner (also kD = 1e-2 m/s, free-draining liner) | `CMP_LINER=concrete` |
| Interface stiffness | `CMP_INTERFACE=spring:Inf:3e6`, `3e7`, `3e8`, `3e9`; full slip `CMP_INTERFACE=slip` |
| Lower bound of 10 kPa on the mean effective stress | `EQL_SIGMA_FLOOR=10` |
| Constant drained bulk modulus (also kD = 1e-2 m/s, free-draining liner) | `EQL_BULK=constant_K` |

Figure 6 (box 64 x 16 m, 0.1 g):

```bash
prep $RR/figdata6
for c in full5 std; do env PW_SRC=$PWD EQL_OUT=$RR/figdata6 FIG_PGA=0.1 CMP_BOX=32:16 EQL_WORKERS=10 \
  julia --project=. scripts/figs/eql_fields.jl $c; done                    # fig_eql_{full5,std}_pga0p1_box_32_16.jls
cp $RR/figdata6/fig_eql_full5_pga0p1_box_32_16.jls $RR/figdata6/fig_eql_full5.jls
cp $RR/figdata6/fig_eql_std_pga0p1_box_32_16.jls $RR/figdata6/fig_eql_std.jls
julia --project=$FIGENV scripts/figs/figs_rewrite.jl $RR/figdata6 $RR/figures practice   # fig_practice.pdf
```

## Table 7 (assumptions on the soil)

The analyses are the standard analyses and the full analyses with update (kD = 1e-5 m/s, impermeable liner, level 0).
Each row runs `camp $RR/P2 std <VAR>` and `camp $RR/P2 full:1e-5:impermeable EQL_DIAG=_diagall EQL_DIAG_ALL=1 <VAR>`:

| Row | `<VAR>` |
|---|---|
| Strain measure γxy / octahedral | `EQL_GAMMA=xy` / `EQL_GAMMA=octahedral` (full analysis only; the standard analysis is the reference) |
| Rγ = 0.5 / 0.7 | `EQL_RG=0.5` / `EQL_RG=0.7` |
| Gmax ∝ (σ'm)^0.5 above the axis | `EQL_GMAX=0.5` |
| Full depth, G0 at the axis | `EQL_GMAX=0.5 EQL_GMAX_BELOW=power` |
| Full depth, G0 at the base | `EQL_GMAX=0.5 EQL_GMAX_BELOW=power EQL_GMAX_REF=20` |

Values come from `dump_results.py`, files `*_diagall_{gxy,goct,rg0p5,rg0p7,gmax0p5,gmax0p5_gfull,gmax0p5_gref20_gfull}_pga0p1.json`
and the standard analyses with the same tag. The commands of these full analyses were reconstructed from the recorded
options and output file names; check a rerun against the configuration fields of each stored result.

## Figure 7 and Section 6.2 (El Centro record, linear soil)

```bash
mkdir -p $RR/P2A3
env EQL_OUT=$RR/P2A3 julia --project=. scripts/eql/a3_elcentro.jl             # A3_elcentro.json, A3_elcentro_*_histories.csv
python3 scripts/paper/elcentro_pgv.py examples/04_earthquake/elcentro_NS.dat   # PGA raw and processed, PGV, PGV/Vs
mkdir -p $RR/figdata && cp $RR/P2A3/A3_elcentro_*_histories.csv $RR/figdata/
julia --project=$FIGENV scripts/figs/figs_rewrite.jl $RR/figdata $RR/figures elcentro   # fig_elcentro.pdf
```

The response is combined from 160 frequencies per conductivity. For kD = 1e-5 m/s the script also solves the 159
midpoint frequencies of check A(d) and the doubled-domain model at four frequencies. The paper run took 1 806 s for
kD = 1e-5 m/s (with these checks) and 344 s for kD = 1e-3 m/s, with a peak memory of 4.4 GB.

## Section 6.3 (linear and equivalent-linear soil)

```bash
prep $RR/P2B
env EQL_OUT=$RR/P2B EQL_ZONE=ramp:2:2 EQL_WORKERS=12 julia --project=. scripts/eql/eql_2d.jl demo     # B_2d_demo_ramp_2_2.json
```

With 12 workers, the paper run took 60 s for the linear sweep and about 36 s for each later sweep of the iteration.
Peak memory per process was 1.6 GB. The 0.4 g values of the Supplementary Material are in the same file.

## Table 8, Figure 8 and Section 6.4 (horseshoe liners)

```bash
mkdir -p $RR/rev1/shapes
for c in hs_sv ci_sv hs_sv_rc050 hs_sv_rc0125 hs_sv_ri2_rc050 hs_sv_rw3; do
  env POROWAVE_RESULTS=$RR/rev1/shapes SHAPES_CASE=$c julia --project=. test/shapes_dynamic.jl; done   # dynamic/<case>_<level>.json, meshes/
python3 scripts/paper/paper_numbers.py --rev1 $RR/rev1 --horseshoe-only   # section "T4 horseshoe profiles", from $RR/rev1/shapes/dynamic
```

Each profile is meshed at four levels with Gmsh (`scripts/gmsh_general_openings.py`). The cost was not recorded.

Figure 8: `scripts/figs/shapes_fields.jl $RR/rev1/shapes/meshes hs_sv` and `ci_sv` (see Figure 2), then
`julia --project=$FIGENV scripts/figs/figs_rewrite.jl $RR/figdata $RR/figures shapes` → `fig_shapes.pdf`.
The numerical uncertainty of the peaks is in Table 5, last row.

## Figure 9 and Section 6.5 (drainage)

```bash
julia --project=. -t 8 scripts/paper/run_fields.jl $RR/fields undrained transition drained       # *.jls
julia --project=$FIGENV scripts/paper/plot_fields.jl $RR/fields $RR/figures regimes             # fields_regimes.pdf
```

The plotting step prints max|w|/A for the three cases. The cost of the run was not recorded.

## Table 9 (effect of drainage)

- Rayleigh-wave columns: `julia --project=. scripts/chi_sweep.jl` → `results/chi_sweep/chi_sweep.json` and
  `chi_sweep.md`. The run covers five conductivities with two meshes each: 121 953-126 305 unknowns on the coarse
  and 187 162-193 690 on the fine meshes (stored: `results/paper/verification/table9_rayleigh/chi_sweep.json`).
- SV and fast-P columns: stored results only, in `results/paper/body` (`body_application.csv`). Of the drivers, only
  the shared definitions `test/g70_body_common.jl` are part of the release.

## Sections 6.6 and 6.7

- Partially permeable liner (Section 6.6): stored results only, in `results/paper/hydraulic`. The drivers are not
  part of the release.
- u-p formulation (Section 6.7): stored results only, in `results/paper/up` (`up_full_comparison.csv`,
  `campaign_tables.txt`). Of the drivers, only the shared definitions `test/g68_study_common.jl` are part of the
  release.
