"""Run the first example from Python and read the wall results (needs numpy; run from the PoroWave root folder):

    python3 examples/05_python/run_from_python.py
"""
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "python"))
import porowave as pw  # noqa: E402

prob = pw.load_problem(root / "examples" / "01_first_run" / "tunnel_unlined.json")
prob["analysis"] = {"type": "harmonic", "f": 1.0}          # change the frequency to 1 Hz
prob["outputs"] = [{"type": "summary"}, {"type": "wall"}]  # no VTU file
report = pw.validate(prob)
print("valid:", report["ok"], "| elements:", report["mesh"]["elements"])
pw.run(prob, root / "out" / "python_1Hz")
wall = pw.read_wall(root / "out" / "python_1Hz")
print("wall nodes:", len(wall["theta"]), "| peak |p| [Pa]: %.1f" % float(abs(wall["p"]).max()))
