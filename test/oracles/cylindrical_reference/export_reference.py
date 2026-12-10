"""Stand-alone , independent mpmath K oracle for outgoing Hankel ratios.
Usage: python -I export_reference.py OUTPUT.json
Arguments are decimal strings; no PoroWave or Julia evaluator is imported.
"""
from pathlib import Path
import hashlib
import json
import os
import sys
import mpmath as mp

POINTS = [("1e-8", "1e-30"), ("0.03", "1e-20"), ("1", "1"),
          ("20", "40"), ("80", "80"), ("20", "500"),
          ("200", "0.001"), ("100000", "100000")]
ORDERS = [0, 1, 2, 5, 8, 32, 64, 128]


def evaluate(n, a, b, digits):
    mp.mp.dps = digits
    z = mp.mpc(a, b)
    # DLMF10.27.8: avoids cancellation between exponentially growing J,Y.
    def h(j):
        return 2/(mp.pi*1j)*mp.exp(-1j*mp.pi*j/2)*mp.besselk(j, -1j*z)
    hm = h(n)
    ratio = h(n+1)/hm
    first = z*(h(n-1)-h(n+1))/(2*hm)
    second = z*z*(h(n-2)-2*hm+h(n+2))/(4*hm)
    return [ratio, first, second]


def main():
    output = Path(sys.argv[1])
    if output.exists():
        raise RuntimeError("Never overwrite a previous oracle evaluation")
    rows = []
    for a, b in POINTS:
        for n in ORDERS:
            low = evaluate(n, a, b, 90)
            high = evaluate(n, a, b, 140)
            mp.mp.dps = 140
            change = max(abs(x-y)/max(abs(y), 1) for x, y in zip(low, high))
            assert change < mp.mpf("1e-80")
            pairs = [[mp.nstr(mp.re(v), 135), mp.nstr(mp.im(v), 135)] for v in high]
            rows.append(dict(n=n, real_z=a, imag_z=b, ratio=pairs[0],
                             first_wall_derivative=pairs[1], second_wall_derivative=pairs[2],
                             precision_relative_change=mp.nstr(change, 30)))
    payload = dict(pass_oracle_precision=True, rows=rows,
                   precision_digits=[90, 140], radius_m=1,
                   method="H_j^(1)(z)=2/(pi*i)*exp(-i*pi*j/2)*K_j(-i*z); independent first/second neighbouring-order derivatives",
                   source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   mpmath=mp.__version__, python=sys.version,
                   sources=["https://dlmf.nist.gov/10.27.E8", "https://dlmf.nist.gov/10.6"],
                   scope="Finite64point reference set; no uniform outgoing-wave accuracy claim.")
    output.parent.mkdir(parents=True, exist_ok=True)
    pending = output.with_name(output.name + ".partial")
    with pending.open("x") as stream:
        json.dump(payload, stream, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    pending.rename(output)


if __name__ == "__main__":
    main()
