"""Independent floating-point replay of all four sets of certified paired cusps."""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "frontier_calibration_and_iwasawa" / "rank1" / "ordinary.json"
N = 196794
LIMIT = 2_000_000


def main():
    gp = sys.argv[1] if len(sys.argv) > 1 else os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
    if not gp:
        gp = Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
    cmd = f"E=ellinit([1,-1,0,-672055191,-6705708066275]);print(E.omega[1]);print(ellan(E,{LIMIT}));quit;\n"
    proc = subprocess.run([str(gp), "-fq", "-s", "250M"], input=cmd.encode(), capture_output=True, timeout=65, check=True)
    if proc.stderr:
        raise RuntimeError(proc.stderr.decode(errors="replace"))
    period_line, coefficients = proc.stdout.decode().splitlines()
    omega = float(period_line)
    an = np.fromstring(coefficients.strip()[1:-1], dtype=np.int64, sep=",")
    assert len(an) == LIMIT
    indices = np.arange(1, LIMIT+1)
    s0 = an / indices
    prior = json.loads(PRIOR.read_text(encoding="utf8"))
    results = []
    for level in [5, 25, 125, 625]:
        decay = 2 * math.pi / (level*math.sqrt(N))
        folded = np.bincount(indices % level, weights=s0*np.exp(-decay*indices), minlength=level)
        cosine_sum = np.fft.fft(folded).real
        reps = [a for a in range(1,(level+1)//2) if a%5]
        fricke = [-pow(N*a, -1, level) % level for a in reps]
        symbols = (cosine_sum[reps] - cosine_sum[fricke])/omega
        archived = np.array(prior["paired_symbols"][str(level)])
        max_difference = float(np.max(np.abs(symbols-archived)))
        assert max_difference < 1E-8
        residue_rounds = [int(round(v)) for v in symbols]
        assert residue_rounds == list(archived)
        results.append({"denominator": level, "count": len(reps), "max_difference_from_certified_value": max_difference})
    out = {"conductor": N, "coefficients": LIMIT, "positive_real_period": omega, "gp_timeout_seconds": 65, "checks": results}
    (HERE / "independent_fourier.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    print(out)


if __name__ == "__main__":
    main()
