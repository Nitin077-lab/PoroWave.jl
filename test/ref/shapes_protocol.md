# General-shape openings and linings: verification protocol

Declared 23 October 2026, before any verification solve (branch `dev/shapes`). Development tests S0
(wall paths, observer patch tests, estimator unit tests) and S1 (mesh audit) were run while writing the code
and are not verification checks. Any later change of a criterion is recorded as a dated addendum with its reason;
results are reported against the criteria below whether they pass or fail.

## Geometry and materials

| Tag | Opening | Definition |
|---|---|---|
| H | horseshoe | semicircular crown radius r, straight side walls, corner fillets r/4, invert arc radius 3r, invert bottom r below the crown centre; scaled to the area of the R = 2 m circle (r = 1.9099 m); centroid 4 m deep (H/R_eq = 2) |
| RR(r_f) | rounded rectangle | B = 4 m wide, 3 m high, fillet r_f = 0.2, 0.4, 1.0 m (r_f/B = 0.05, 0.1, 0.25), centre 4 m deep |
| E | ellipse | semi-axes 2 m (x) and 1 m (y), unlined |
| C | circle | R = 2 m, centre 4 m deep (equal area with H) |

Lining: uniform thickness t = 0.1 m normal to the wall (t/R_eq = 0.05), E_l = 100 E_d, nu_l = 0.2,
rho_l = 2500 kg/m^3, bonded unless stated. Ground: reference soil (`production_material`), k_D = 1e-5 m/s unless
stated. Every join of H and RR is tangent-continuous with a jump of curvature.

## Meshes

Gmsh through `scripts/gmsh_general_openings.py` (problem file `mesh.gmsh`): wall stations by arc length with
spacing h(s) = min(h_max, theta_e/kappa, h_jump + (g - 1) d_jump(s))/rho (h_max = 0.1 m, theta_e = 2 pi/96,
h_jump = 0.02 m, g = 1.15) and a node at every curvature jump; 4 rho lining layers; ground band 0.4 m with
12 rho geometric layers from 0.01/rho m; all band and lining nodes on the exact normal-offset map. Four levels
rho = 1, 1.5, 2, 2.5 (h_i/h_1 = 2.5/rho_i). Dynamic box: half-space, DRM interior |x| < 8 m, y > -12 m, physical
box 16 x 20 m, PML 16 m, h_max = 0.8 m. Static domain: circle R_out = 20 m (E: 16 m).

## Observables

* Lining thrust N, moment M (about the mid-surface, positive for tension on the ground-side fibre) and shear V
  on sections along the local wall normal at 720 uniform wall arc-length stations plus every curvature jump
  (two-sided average where a section lies on an element edge).
* Wall (ground-side) hoop stress sigma_tt and pore pressure p at the same stations; chord convergence Delta d of
  the intrados in 36 directions through the area centroid.
* Grid uncertainty: least-squares procedure of Eca & Hoekstra (2014) with p_th = 2 as implemented in
  `src/post/grid_uncertainty.jl` (rules stated in its header), applied to peak moduli and to the moduli at every
  curvature jump.

## Checks and criteria

**(a) Ellipse, unlined, static.** Exact Inglis displacement on the outer circle, traction-free wall; drained
(nu = 0.3) and ideal undrained; far-field pure shear and uniaxial stress. Pass if, at the finest level, the peak
wall hoop-stress error <= 0.10 % of the peak exact value and the L2 error <= 0.05 %, and the observed order of the
peak error (least-squares fit over the four levels) >= 1.5. Also reported: whether the E&H uncertainty of the
peak hoop stress covers its actual error.

**(b) Independent static code.** `python/independent_static/indep_static_fe.py` (written from scratch: own
geometry, unstructured P2 triangles, Taylor-Hood P2/P1 ground in the undrained limit, own section integration).
[Release note: the code used for the verdict of (b) has a P2+bubble ground with discontinuous P1 pressure in the
undrained limit; see the note on check (b), first independent run, below.]
H and RR(0.2), bonded lining, outer circle R_out = 20 m with the uniform far-field displacement, drained
(nu = 0.3) and ideal undrained (nu = 0.5), pure shear tau = 100 kPa and uniaxial sigma_yy = -100 kPa (8 cases).
PoroWave static load path at its finest level against the independent code at its finest mesh. Pass if
max_s |N_PW - N_ind| <= 1 % of max |N_ind|, the same for M and the wall hoop stress, and
max_theta |Delta d_PW - Delta d_ind| <= 1 % of max |Delta d_ind|. The independent code must itself change by
<= 0.3 % of each peak between its two finest meshes; otherwise the reference is declared insufficient.

**(c) Circle through the general path.** (c1) Same mesh, two observers: curved-beam sections against
`ring_resultants` on a solved generator (`opening_mesh`) circle under the reference SV case; pass if the
difference at the element mid-angles <= 0.1 % of the peak for N and M. (c2) Gmsh general path (C, finest level)
against the generator mesh (Nth = 256, 8 lining layers), same SV case: pass if max differences of N, M, wall
sigma_tt and p <= 0.1 % of the respective peaks.

**(d) Horseshoe, dynamic.** H, bonded impermeable lining, impermeable surface, vertical SV (0.33 Hz) and
Rayleigh wave (L_w/R_eq = 10), four levels. Reported: E&H observed order p and uncertainty U of the peak |N|,
|M|, |p| (wall) and of their values at the six curvature jumps. Pass if U <= 1 % of the value for the peaks and
U <= 2 % of the peak at every jump.

**(e) Partially drained, k_D = 1e-3 m/s.** H under vertical SV at 3.3 Hz (decay length delta of the slow wave
computed from the material), impermeable and free-draining lining. Mesh rule at the fillets: first ground cell
<= delta/16 and at least 8 band layers within delta at every level, tangential spacing <= delta/4. Pass if the
rule holds and the E&H U of |p| at every curvature jump (four levels) <= 2 % of the peak |p|.

**Rounded rectangle diagnosis and fix.** RR(0.2), static drained, uniaxial and shear: the graded family above
against an ungraded family (same geometry and band, uniform tangential spacing h_max/rho, no jump grading).
Then RR(0.2) under SV with the graded family (four levels). The fix is accepted if, for the graded family, the
E&H U of N and M at every jump <= 2 % of the peak and the peaks have U <= 1 % (static and SV). The geometry of the
earlier (S8.5) meshes is audited for wall-node offset, quadratic-edge deviation from the exact wall, tangential
element size at the joins and lining radial-line misalignment.

**Demonstration.** H against C (equal area, centroid 4 m deep) under the same SV wave: N, M along the lining,
peaks and positions, wall pore pressure, at the finest level, with the (d) uncertainties.

Resources: one job at a time, <= 15 GiB each (peak RSS recorded), Reference quota < 380 GB.

## Addendum 1 (23 October 2026, before any dynamic verification run)

Two dynamic resource probes (H under SV, rho = 1 and 1.5, 32 PML cells) used 8.8 and 12.0 GB at 14 718 and
21 888 elements (0.44 GB per 1000 elements). The declared levels would need about 19 GB at rho = 2.5, above the
15 GiB job limit. Dynamic studies therefore use the levels rho = 0.8, 1, 1.25, 1.6 (same ratio range 2 as
1-2.5 in h_max/h_min terms: 2.0 against 2.5) with the declared base mesh rule unchanged, and
N_PML = max(20, sqrt|beta|, L_PML/h_max) cells across the PML instead of 32 (0.8 m cells; the shortest wavelength
in any dynamic case is 20 m). "Finest level" in (c2), (d), (e), the fix and the demonstration means rho = 1.6.
The probe results are not used. Criteria are unchanged.

## Note on check (b), first independent run (23 October 2026)

The first run of the independent code (unstructured triangles, Taylor-Hood ground) gave a wall pore pressure and
hoop stress with random node-to-node scatter of the order of the signal in the ideal undrained limit, growing
under refinement. The cause was loss of accuracy of the sparse LU (SuperLU) in the pressure unknowns: the
pressure block was unscaled while the lining stiffness is 260 G. The corrected code scales the pressure unknown by
E_l, applies three steps of iterative refinement, uses structured triangles in the lining and a 0.2 m ground band
and a Crouzeix-Raviart P2+bubble/P1-discontinuous ground in the undrained limit. Verified on a lined circle: the
scatter fell from 60-98 % to 0.1-0.2 % and decreases under refinement; unlined Kirsch hoop stress within 0.45 %
(finite R_out). Only the corrected code is used for the verdict of (b); the first run is kept in
results `S2/indep_v1` for the record. Criteria are unchanged.

## Addendum 2 (23 October 2026, after the first dynamic campaign, before the reruns listed here)

* PML count: sqrt|beta| = 38.7 governs in every SV case (39 cells), so the change of Addendum 1 had no effect
  on these meshes.
* (c2): the generator reference with Nth = 256 and 8 lining layers was stopped by the 15 GiB watchdog
  (16.1 GB). It is replaced by Nth = 192, 6 layers, first wall step 0.005 m. The criterion is unchanged.
* (e): the wall pore pressure of the free-draining lining is zero by its boundary condition. For both linings
  the (e) criterion is applied to |p| inside the ground at d = delta/8 from the wall at every curvature join
  (profile d = delta/16, delta/8, delta/4, delta/2 recorded), in addition to the wall |p| of the impermeable lining.
  The two (e) cases are rerun with this output (identical meshes).
* Diagnosis only (no criterion): the circle and the horseshoe under SV are rerun with the patch square, and so
  the whole structured far field, identical at all four levels (`*_fp`), to separate the far-field/PML
  discretization from the near field in the convergence of the thrust.

## Addendum 3 (24 October 2026, reporting)

* A second lining-force recovery, `curved_beam_barlow` (sections along the local normal at the tangential
  Barlow points of each lining column, linear in arc length, averaged at column boundaries: the recovery of
  `ring_resultants` for a general wall), is reported next to the direct sections (`Nb`, `Mb`). Its results are
  given for every check beside the direct sections; the criteria are applied to both and both are reported.
* The Reference watchdog of 23 October summed the RSS once per thread; the kills of the generator circle at
  "16 GB" and of gates g9/g10 were at true RSS of about 8 GB. The generator circle was rerun (11.0 GB true peak).

## Addendum 4 (26 October 2026, before the reruns of (b), (c1), (c2) and (d) listed here)

The physical criteria of (b), (c1), (c2) and (d) are unchanged. This addendum changes the observer used as the
default for general walls, restores two numerical choices that Addenda 1 and 2 had reduced, and adds a patch
recovery to the independent reference.

* **Default lining observer for general walls.** The direct sections (`curved_beam_sections`) sample the
  stresses at the stations where they are requested. On the default stations these are element edges and
  mid-side lines of the Q9 lining, where quadratic elements are least accurate (an O(h^2) error that changes
  sign from element to element). In the first (c1) run the direct thrust differed from `ring_resultants` by
  0.34 % at the element mid-angles. The Barlow sections of Addendum 3 differed by 1e-6. The default observer is
  now `curved_beam_recovered`:
  - sections along the local wall normal at the two tangential Barlow stations of every lining column, i.e. the
    projections of z = -+1/sqrt(3) of the ground-side lining edge;
  - 2-point Gauss-Legendre integration through every crossed lining element. On a structured lining these are
    the 2 x 2 Gauss points of the Q9 elements, and the rule is exact for the element's polynomial
    through-thickness stress;
  - interpolation in wall arc length between the Barlow stations by local cubic Lagrange interpolation over the
    four nearest stations. A stencil never crosses a curvature jump. At a jump the two one-sided values are
    averaged.

  The wall stresses of the ground (`hoop`, normal stress and shear on the wall) are recovered in the same way on
  the ground-side wall edges (`boundary_recovered`). The wall pore pressure is a continuous nodal field and
  remains the direct sample. The direct sections, the linear Barlow recovery of Addendum 3 and the direct wall
  samples are reported as diagnostics; the criteria are applied to the default observer. The observer of
  generator circles (`ring_resultants`) is unchanged.
* **(c1) stations.** `ring_resultants` labels its angles rounded to 1e-6 rad. The curved-beam observers are
  evaluated at the exact nodal angles of the lining-outer nodes. A rounded label lies up to 2e-6 m off a column
  boundary, where a one-sided value would be taken. The criterion location is unchanged: the element mid-angles.
  The all-angle difference is reported as a diagnostic.
* **(c) generator reference.** Addendum 2 replaced the declared generator circle (Nth = 256, 8 lining layers,
  first wall step 0.004 m) after the faulty watchdog had stopped it. The true peak of the replacement
  (Nth = 192) was 5.8 GB. The declared mesh is restored for (c1) and (c2). The general Gmsh level of (c2) remains
  rho = 1.6 (Addendum 1).
* **(d) levels.** Addendum 1 reduced the declared levels on a memory forecast that had been over-counted by the
  same watchdog fault. The true peak at rho = 1.6 was 6.6 GB. (d) now uses six levels: rho = 0.8, 1.0, 1.25,
  1.6, 2.0 and 2.5, with the same base mesh rule. The E&H procedure is applied to all six levels, so the
  least-squares order is fitted over a refinement ratio of 3.1. If the rho = 2.5 job exceeds the 15 GiB limit,
  the five levels 0.8-2.0 are used. The result over the four levels of Addendum 1 is reported for comparison
  only. The demonstration remains at rho = 1.6 for both shapes.
* **(b) independent reference.** The pointwise P2 stresses of the independent code are piecewise linear on
  structured triangles with alternating diagonals. In the first run they changed by 0.5-2 % between its two
  finest meshes. The reference quantities are now taken from the code's own patch recovery:
  - least-squares fits of the stresses at the 7 quadrature points of every element, in the local wall frame;
  - a patch of +-3.5 local wall element lengths that never crosses a curvature jump;
  - lining: quadratic in arc length x cubic through the thickness, integrated over the thickness for N, M and V;
  - ground: quadratic x quadratic in arc length and wall distance, with a patch depth equal to its half-width,
    evaluated on the wall for the hoop stress.

  The half-width was chosen from 1.5, 2.0, 2.5 and 3.5 element lengths by the reference's own self-change on two
  development cases (rr05 drained shear, hs ideal undrained shear; three meshes each), before any comparison with
  PoroWave. With 3.5 the self-change between the two finest meshes was 0.21 / 0.03 / 0.35 % (N / M / hoop, rr05)
  and 0.03 / 0.01 / 0.11 % (hs). A fourth, finer independent mesh is added (h_wall = 0.025/3.375 m). If a case
  exceeds the 15 GiB job limit, its three meshes are used. The pointwise values are kept as diagnostics, and the
  PoroWave side uses its default observer. The sufficiency rule of the reference is unchanged: self-change
  <= 0.3 % of each peak between its two finest meshes. The target of this rerun is <= 0.1 %. A quantity whose
  reference fails the rule is reported as insufficient for that quantity, not as a pass.
* **Logs and memory.** One log per job attempt (`logs/<name>.a<k>.log`, never overwritten). The Julia
  `--heap-size-hint` is 8 GB in every launch script, and the 15 GiB per-job watchdog is unchanged.
