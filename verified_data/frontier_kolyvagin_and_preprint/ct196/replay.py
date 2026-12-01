"""Rebuild height controls and cyclotomic coefficients on fixed marked bases."""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "frontier_calibration_and_iwasawa" / "rank1" / "ordinary.json"


def coefficients():
    old = json.loads(PRIOR.read_text(encoding="utf8"))
    symbols = {}
    for level, values in old["paired_symbols"].items():
        n = int(level)
        reps = [a for a in range(1, (n + 1) // 2) if a % 5]
        symbols[n] = dict(zip(reps, values, strict=True))
    outcome = []
    for row in old["rows"]:
        m = row["modulus"]
        n = 5 * m
        depth = next(i for i in range(1, 5) if 5**i == n)
        alpha, = (a for a in range(m) if a % 5 == 2 and (a*a-2*a+5) % m == 0)
        logs = {pow(6, 4*j, n): j for j in range(m)}
        coeffs = [0]*5
        for a, symbol in symbols[n].items():
            parent = a % m
            mass = pow(alpha,-depth,m)*symbol - pow(alpha,-depth-1,m)*symbols[m][min(parent,m-parent)]
            log_index = logs[pow(a,4,n)]
            for k in range(len(coeffs)):
                coeffs[k] = (coeffs[k] + mass * math.comb(log_index, k)) % m
        assert coeffs[1] == row["c1"]
        outcome.append({"modulus": m, "denominator": n, "c0_through_c4": coeffs})
    return outcome


def main():
    gp = sys.argv[1] if len(sys.argv) > 1 else os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
    if not gp:
        gp = Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
    proc = subprocess.run([str(gp), "-fq"], input=(HERE / "heights.gp").read_bytes(), capture_output=True, timeout=70, check=True)
    output = proc.stdout.decode().replace("\r", "")
    if proc.stderr or output.splitlines()[-1] != "PASS":
        raise RuntimeError(proc.stderr.decode(errors="replace") + output)
    (HERE / "heights.txt").write_text(output, encoding="utf8")
    rows = coefficients()
    (HERE / "coefficients.json").write_text(json.dumps(rows, indent=2) + "\n", encoding="utf8")
    tag = "determinant and rational height "
    heights = [json.loads(line.removeprefix(tag)) for line in output.splitlines() if line.startswith(tag)]
    assert len(heights) == 2 and heights[0] == heights[1]
    det, h = heights[0]
    c1 = rows[-1]["c0_through_c4"][1]
    c3 = rows[0]["c0_through_c4"][3]
    assert c1 % 25 == 0 and all(c % 5 == 0 for c in rows[0]["c0_through_c4"][:3])
    square = (c1 // 25) * det * pow(c3*h, -1, 5) % 5
    assert square == 4
    result = {"c1_divided_by_25": c1//25, "c3": c3, "height_determinant": det,
              "height_on_MW_line": h, "CT_numerator_squared": square, "modulus": 5}
    (HERE / "marked_square.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print(output, rows, result)


if __name__ == "__main__":
    main()
