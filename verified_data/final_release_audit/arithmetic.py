"""Replay the four arithmetic release claims, using one bounded GP job per curve."""
import argparse
import ast
from collections import Counter
import csv
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


HERE = Path(__file__).resolve().parent
DATA = HERE.parent
SURVEY = DATA / "claude_experimental_angles"
BRACKETS = DATA / "frontier_twoprime_kolyvagin"
HEIGHT = DATA / "frontier_cassels_tate_sign" / "height"


def run(command, program=None):
    result = subprocess.run(command, input=program, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=75, check=True)
    if result.stderr.strip():
        raise RuntimeError(result.stderr)
    return result.stdout.strip()


def descent(gp):
    sample = json.loads((SURVEY / "rank2_meta.json").read_bytes())
    positives = sorted((row for row in sample if row["sha"] == 4), key=lambda row: row["N"])
    assert len(sample) == 16706 and len(positives) == 17
    assert len({r["ainvs"] for r in positives}) == len(positives)
    rows = []
    for row in positives:
        model = json.loads(row["ainvs"])
        program = (
            f"E=ellinit({model});g=ellrank(E);"
            "print([ellglobalred(E)[1],g[1],g[2],elltors(E)[1],#ell2cover(E),"
            "E[1..5]==ellminimalmodel(E)[1..5]]);quit;\n"
        )
        values = json.loads(run([gp, "-fq", "-s", "128M"], program))
        assert row["N"] > 500000 and values == [row["N"], 2, 2, 1, 4, 1], (model, values)
        rows.append(dict(label=row["label"], ainvs=model, conductor=values[0],
                         rank_bounds=values[1:3], torsion_order=values[3],
                         selmer_dimension=values[4], sha2_dimension=values[4] - values[1]))
    return rows


def normalization(gp):
    good = []
    failed = 0
    for line in (SURVEY / "pc_all.txt").read_text().splitlines():
        label, prime, sha, _, result = line.split(";")
        if result.startswith("err"):
            assert "stack" in result or "memory" in result
            failed += 1
            continue
        p, s = int(prime), int(sha)
        rank, valuation, residue = ast.literal_eval(result)
        order, n = 0, s
        while n % p == 0:
            n //= p
            order += 1
        assert rank == 0 and valuation == order
        multiplier, = [m for m in (1, 2) if (residue - m * s) % p**4 == 0]
        conductor = int(re.match(r"\d+", label)[0])
        good.append((label, p, conductor, multiplier))
    doubles = [(label, p) for label, p, _, m in good if m == 2]
    even_single = sum(n % 2 == 0 and m == 1 for _, _, n, m in good)
    assert len(good) == 62 and failed == 51 and len(doubles) == 10
    assert all(n % 2 == 0 for _, _, n, m in good if m == 2)
    assert even_single == 46
    sample = []
    for p in (3, 5, 7):
        cmd = (
            f"E=ellinit([0,-1,0,-2760,59344]);p={p};"
            "g=ellsaturation(E,ellrank(E)[4],100);b=ellpadicbsd(E,p,8);"
            "v=b[2]/ellpadicregulator(E,p,8,g);"
            "print([ellglobalred(E)[1],#g,b[1],ellap(E,p),padicprec(v,p),lift(v)]);quit;\n"
        )
        conductor, rank, order, trace, precision, residue = json.loads(run([gp, "-fq", "-s", "256M"], cmd))
        assert (conductor, rank, order) == (2704, 1, 1)
        assert trace % p and precision >= 4 and (residue - 2) % p**precision == 0
        sample.append(dict(prime=p, precision=precision, residue=residue, trace=trace))
    return dict(completed=len(good), failed=failed, congruence_modulus="p^4",
                twice_sha=doubles, even_with_multiplier_one=even_single,
                rank_one_2704a1=sample)


def brackets(gp):
    sweep = run([sys.executable, "-B", str(BRACKETS / "brackets/run.py"), "--check", "--gp", gp])
    points = run([sys.executable, "-B", str(BRACKETS / "verify.py")])
    with (BRACKETS / "classes.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    counts = Counter((int(r["bracket_nonzero"]), int(r["dual_projective_at_19"] or 0) != 0) for r in rows)
    assert counts == {(1, True): 26, (1, False): 4, (0, False): 8}
    return dict(anchor=19, bound=10000, nonzero=30, zero=8, both=26, second_only=4,
                exact_comparison=points, independent_sweep=sweep.splitlines()[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.getenv("BSD_GP") or shutil.which("gp"))
    args = parser.parse_args()
    if not args.gp:
        parser.error("supply --gp or BSD_GP")
    version = json.loads(run([args.gp, "-fq"], "print(version());quit;\n"))
    heights = run([args.gp, "-fq", "-s", "128M", str(HEIGHT / "historical1058.gp")])
    assert heights == (HEIGHT / "historical1058.txt").read_text().strip()
    receipt = dict(pari=version, brackets=brackets(args.gp), heights_1058c1="two precisions match archived output",
                   sha2=descent(args.gp), normalization=normalization(args.gp))
    (HERE / "arithmetic.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("Confirmed all 38 brackets, the formal 1058c1 matrix, 17 Sha[2] planes, and the p-adic controls.")


if __name__ == "__main__":
    main()
