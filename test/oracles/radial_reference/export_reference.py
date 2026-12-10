"""Stand-alone evaluation of the frozen independent G8 oracle; no FE imports.

Usage: python -I export_reference.py OUTPUT.json
Writes a fresh atomic result only; existing results are never overwritten.
"""
from pathlib import Path
import hashlib
import json
import os
import sys

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import axisymmetric_liner_reference as ar


def pair(z):
    return [float(mp.re(z)), float(mp.im(z))]


def main():
    output = Path(sys.argv[1])
    if output.exists():
        raise RuntimeError("Never overwrite an existing oracle evaluation")
    manifest = json.loads((HERE / "manifest.json").read_text())
    for name, info in manifest["files"].items():
        data = (HERE / name).read_bytes()
        assert len(data) == info["bytes"]
        assert hashlib.sha256(data).hexdigest() == info["sha256"]
    material = json.loads(
        (HERE / "UW_Q8_SAT_sealed_h025_native_manifest.json").read_text()
    )["material"]
    liner = dict(E_Pa=2.6e10, nu=0.2, density_kg_m3=2500.0)
    radii = ["2.0", "2.01", "2.05", "2.1", "2.5", "3.0", "4.0", "6.0", "8.0"]
    evaluations = []
    high_precision = []
    for digits in [50, 80]:
        sol = ar.solve(material, liner, radius=2.0, thickness=0.1,
                       frequency=1.0, amplitude=1e-5, digits=digits)
        audit = ar.audit(sol)
        soil = [list(sol["soil"](mp.mpf(r))) for r in radii]
        incident = [list(sol["incident"](mp.mpf(r))) for r in radii]
        porosity = sol["material"]["n"]
        soil_relative = [porosity*(v[1]-v[0]) for v in soil]
        incident_relative = [porosity*(v[1]-v[0]) for v in incident]
        a, b = sol["inner_radius"], sol["outer_radius"]
        midpoint = (a + b) / 2
        thrust = mp.quad(lambda r: sol["lining"](r)[4], [a, b])
        moment = mp.quad(lambda r: sol["lining"](r)[4] * (r - midpoint), [a, b])
        lining = [list(sol["lining"](r)) for r in [a, midpoint, b]]
        fields = [*soil, *incident, *lining]
        high_precision.append(dict(fields=fields, thrust=thrust, moment=moment))
        evaluations.append(dict(digits=digits, audit=audit,
                                soil=[[pair(z) for z in row] for row in soil],
                                incident=[[pair(z) for z in row] for row in incident],
                                soil_relative_normal=[pair(z) for z in soil_relative],
                                incident_relative_normal=[pair(z) for z in incident_relative],
                                lining=[[pair(z) for z in row] for row in lining],
                                thrust=pair(thrust), moment=pair(moment)))
    mp.mp.dps = 80
    low, high = high_precision
    field_absolute = max(abs(x-y) for a, b in zip(low["fields"], high["fields"])
                         for x, y in zip(a, b))
    force_relative = {q: abs(low[q]-high[q])/abs(high[q]) for q in ["thrust", "moment"]}
    assert field_absolute < mp.mpf("1e-25")
    assert max(force_relative.values()) < mp.mpf("1e-25")
    payload = dict(
        pass_oracle_precision=True, material=material, liner=liner, tau=1.0,
        radius_m=2.0, inner_radius_m=1.9, frequency_Hz=1.0,
        omega_rad_per_s=float(2*mp.pi), incident_solid_wall_amplitude_m=1e-5,
        radii_m=[float(r) for r in radii],
        field_order=["solid_ur", "absolute_fluid_Wr", "p", "total_srr", "total_stt"],
        evaluations=evaluations,
        precision_pair_maximum_absolute_field_change=float(field_absolute),
        precision_pair_relative_force_changes={k: float(v) for k, v in force_relative.items()},
        oracle_source_manifest=manifest,
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        dependency=dict(python=sys.version, mpmath=mp.__version__),
        supported="n=0 regular fast-P J0 plus outgoing fast/slow; tau=1; dynamic elastic liner; sealed wall",
        limitations="No draining oracle, nonaxisymmetric slip, free surface, Rayleigh excitation, PML or global energy acceptance.")
    output.parent.mkdir(parents=True, exist_ok=True)
    pending = output.with_name(output.name + ".partial")
    with pending.open("x") as stream:
        json.dump(payload, stream, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    pending.rename(output)
    print("Independent radial oracle precision/boundary/PDE checks passed:", output)


if __name__ == "__main__":
    main()
