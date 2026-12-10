# Stored results of the verification checks

Each check (gate) `gN` writes a JSON record to its run folder `results/runs/<time>_<process>/`. Its acceptance tests
(the physical criteria of the paper) decide PASS or FAIL. In addition, `runtests.jl` compares the record with the
stored results in this folder:

| `POROWAVE_REGRESSION` | Behaviour |
|---|---|
| `report` (default) | compare and report on the line of each gate: `identical within 1e-8`, `differs beyond 1e-8`, or `no stored values yet`. A difference does not fail the gate: the stored values were computed on the reference computers, and other computers (processor, BLAS, sparse solver) differ by round-off. A missing or unreadable record, a broken SHA-256 binding or a changed case does fail the gate. |
| `strict` (or `1`) | a gate also fails when its record differs from the stored results beyond 1e-8 (relative to the peak and in the L2 norm of each stored quantity). Used on the reference computers. |
| `0` | no comparison. |

Contents:

- `gN.json`: the stored quantities of gate N with their tolerances (no absolute floor; integer counts exact).
- `reference_20261011/`: the reference family of G1-G17, bound to the records by SHA-256 (`contract.json`,
  `dual_baseline_policy.json`).
- `liner/`: frozen liner-force subsets (Fourier coefficients of N, M, p, hoop stress and radial motion).
- Gates whose contract has `"values_status": "pending"` have no stored values yet; they report `no stored values yet`.
  `test/freeze_pending_references.jl` writes the values from a passing run of the reference computer.
- `g51_seed_contract.json`: G51 starts from the stored state of a G49 run (SHA-256 bound). The data archive of the
  release holds this state in `g49_seed/` (`exit_status` and `results/` with the two files named in the contract).
  After extracting the archive into `results/paper/` (`scripts/paper/REPRODUCE.md`), set
  `POROWAVE_G49_SEED=$PWD/results/paper/g49_seed` in the repository root; without it, a full run skips G51 with a note.

The closed-form references of G3, G5, G6, G7, G9, G10 and G72 are stored in `test/oracles/tust_recorded.json`.
The caches `results/*ref*.json` hold the independent reference solutions of G3, G8, G9 and G12; they were computed by
the authors' separate programs and are compared as stored values.
