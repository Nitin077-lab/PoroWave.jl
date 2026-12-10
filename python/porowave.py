"""Thin Python wrapper around the PoroWave command line (subprocess + JSON; no Julia FFI).

Uses Julia with the PoroWave project instantiated (release validation uses Julia 1.12.7) (``julia --project=. -e 'using Pkg; Pkg.instantiate()'``
in the package root) and, for ``read_vtu``, ``meshio`` (``pip install meshio``).

Example::

    import porowave as pw

    prob = pw.load_problem("examples/tunnel/tunnel_g5.json")      # plain dict, edit freely
    prob["analysis"] = {"type": "harmonic", "lambda_over_R": 200}
    report = pw.validate(prob)                                      # mesh statistics, omega, k, regime numbers
    summary = pw.run(prob, "out/g5_L200")                           # solves; writes wall.json, field.vtu, summary.json
    wall = pw.read_wall("out/g5_L200")                              # numpy complex arrays on the wall nodes
    stt = wall["stt"] / wall["AkG"]                                 # normalised hoop stress amplitude
    normal_family = -stt.imag                                       # TUST drained "normal" family (see wall["families"])

Every function raises ``ProblemError`` for an invalid problem file (message from the Julia validator) and
``RuntimeError`` for other failures.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

_ROOT = Path(__file__).resolve().parent.parent     # package root (holds Project.toml and bin/porowave.jl)


class ProblemError(ValueError):
    """The problem definition was rejected by the validator."""


def _julia_cmd(julia: str, project: str | os.PathLike | None, threads: int | None) -> list[str]:
    proj = str(project) if project is not None else str(_ROOT)
    cmd = [julia, f"--project={proj}"]
    if threads:
        cmd.insert(1, f"--threads={threads}")
    cmd.append(str(Path(proj) / "bin" / "porowave.jl"))
    return cmd


def _problem_path(problem: str | os.PathLike | dict, workdir: Path) -> Path:
    if isinstance(problem, dict):
        workdir.mkdir(parents=True, exist_ok=True)
        p = workdir / "problem_in.json"
        p.write_text(json.dumps(problem, indent=1))
        return p
    p = Path(problem)
    if not p.is_file():
        raise FileNotFoundError(p)
    return p


def _call(cmd: list[str]) -> subprocess.CompletedProcess:
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode == 2:
        raise ProblemError(res.stdout.strip() or res.stderr.strip())
    if res.returncode != 0:
        raise RuntimeError(f"porowave failed ({res.returncode}):\n{res.stdout}\n{res.stderr}")
    return res


def load_problem(path: str | os.PathLike) -> dict:
    """Problem JSON file as a dict."""
    return json.loads(Path(path).read_text())


def validate(problem: str | os.PathLike | dict, *, julia: str = "julia", project=None, threads: int | None = None) -> dict:
    """Validate a problem (file path or dict) and return the validator report (mesh statistics, omega, k, regime)."""
    with tempfile.TemporaryDirectory() as td:
        p = _problem_path(problem, Path(td))
        res = _call(_julia_cmd(julia, project, threads) + ["validate", str(p)])
    return json.loads(res.stdout)


def run(problem: str | os.PathLike | dict, out_dir: str | os.PathLike, *, phases: int | None = None, vtu: bool = True,
        julia: str = "julia", project=None, threads: int | None = None, quiet: bool = True) -> dict:
    """Solve a problem (file path or dict); outputs go to ``out_dir``. Returns the content of summary.json."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    # A supplied dictionary is staged away from the output directory so a
    # rejected repeat cannot overwrite an earlier input before CLI validation.
    with tempfile.TemporaryDirectory() as td:
        p = _problem_path(problem, Path(td))
        return _run_path(p, out, phases=phases, vtu=vtu, julia=julia,
                         project=project, threads=threads, quiet=quiet)


def _run_path(p, out, *, phases, vtu, julia, project, threads, quiet):
    cmd = _julia_cmd(julia, project, threads) + ["run", str(p), "--out", str(out)]
    if phases is not None:
        cmd += ["--phases", str(int(phases))]
    if not vtu:
        cmd.append("--no-vtu")
    if quiet:
        cmd.append("--quiet")
    res = _call(cmd)
    if not quiet:
        sys.stdout.write(res.stdout)
    return json.loads((out / "summary.json").read_text())


def _complexify(d: dict) -> dict:
    """Turn {"re": [...], "im": [...]} entries into numpy complex arrays (numpy optional: lists otherwise)."""
    try:
        import numpy as np
    except ImportError:  # pragma: no cover
        np = None
    out: dict[str, Any] = {}
    for k, v in d.items():
        if isinstance(v, dict) and set(v) == {"re", "im"}:
            out[k] = (np.asarray(v["re"]) + 1j * np.asarray(v["im"])) if np is not None else [complex(a, b) for a, b in zip(v["re"], v["im"])]
        elif isinstance(v, list) and len(v) == 2 and k in ("k", "ux0") and all(isinstance(x, (int, float)) for x in v):
            out[k] = complex(v[0], v[1])
        elif isinstance(v, list) and np is not None and v and all(isinstance(x, (int, float)) for x in v):
            out[k] = np.asarray(v, dtype=float)
        else:
            out[k] = v
    return out


def read_wall(out_dir: str | os.PathLike) -> dict:
    """wall.json of a run as a dict of complex arrays (theta real)."""
    return _complexify(json.loads((Path(out_dir) / "wall.json").read_text()))


def read_liner(out_dir: str | os.PathLike) -> dict:
    """liner.json of a run (N, M, V complex arrays)."""
    return _complexify(json.loads((Path(out_dir) / "liner.json").read_text()))


def read_summary(out_dir: str | os.PathLike) -> dict:
    return json.loads((Path(out_dir) / "summary.json").read_text())


def read_vtu(path: str | os.PathLike):
    """field.vtu through meshio (points, cells, point_data, cell_data)."""
    import meshio  # noqa: WPS433 (optional dependency)
    return meshio.read(str(path))


if __name__ == "__main__":  # minimal CLI passthrough: python porowave.py run problem.json --out DIR
    sys.exit(subprocess.call(_julia_cmd("julia", None, None) + sys.argv[1:]))
