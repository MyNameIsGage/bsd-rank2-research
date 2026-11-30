"""Replay the period and Kummer comparison on a degree-two neighbor of 194040.cu1."""
import argparse
from decimal import Decimal, localcontext
import json
from math import comb
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    source = json.loads((HERE.parent/"194040/bins.json").read_bytes())["rows"]
    cases = [[row[k] for k in ("q","r","g")] for row in source]
    code = (HERE.parent/"389/scan.gp").read_text(encoding="utf8")
    code += "\n" + (HERE/"curve.gp").read_text(encoding="utf8")
    code += f"\niferr(control({cases}),e,print(e);quit(1));\nquit(0)\n"
    run = subprocess.run([args.gp,"-fq"], input=code, capture_output=True, text=True)
    if run.returncode or run.stderr:
        raise RuntimeError(f"{run.stdout}\n{run.stderr}")
    metadata, *rows = map(json.loads,run.stdout.splitlines())
    assert len(rows) == len(source) == len({tuple(case) for case in cases})
    for row, base in zip(rows,source):
        q = row["q"]
        assert all(row[k] == base[k] for k in ("q","r","g"))
        assert 2*row["w"] % q == base["w"]
        assert all(a%2==0 for a in base["bins"])
        bins = [a//2 for a in base["bins"]]
        h = sum(z*comb((-j)%q,2) for j,z in enumerate(bins))%q
        assert sum(bins) == 0 and sum(z*((-j)%q) for j,z in enumerate(bins))%q == 0
        row.update(bins=bins, h=h, unit=(h*pow(row["w"],-2,q)%q if row["w"] else None))
    original = json.loads((HERE.parents[1]/"nontrivial_sha/intervals/194040.cu1.json").read_bytes())
    with localcontext() as ctx:
        ctx.prec = 120
        sha_interval = [str(Decimal(x)/4) for x in original["194040.cu1"]["real_BSD_quotient"]]
    metadata.update(source="194040.cu1", full_period_ratio="2", regulator_ratio="1/4",
                    tamagawa_over_torsion_squared=8, analytic_sha_quotient_interval=sha_interval,
                    normalization="same normalized newform / target Neron identity-component period",
                    rows=rows)
    (HERE/"control.json").write_text(json.dumps(metadata,indent=2)+"\n",encoding="utf8")
    for q in (5,7):
        group = [row for row in rows if row["q"] == q and row["w"]]
        print(q,len(group),sorted({row["unit"] for row in group}),
              "bare matches",sum(row["unit"]==-2%q for row in group))


if __name__ == "__main__":
    main()
