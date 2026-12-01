"""Unpack input records. GP evaluates the moments, local forms and quotients."""
import ast
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import zlib

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
TAME = HERE.parent / "tame"
CAL = DATA / "frontier_calibration_and_iwasawa"


def read(path):
    return json.loads(path.read_bytes())


def target(row):
    return [row[k] if row[k] is not None else -1 for k in
            ("mixed_integer", "digit", "determinant", "D", "kappa")]


def gp_args(*args):
    return ",".join(json.dumps(a, separators=(",", ":")) for a in args)


def bridge():
    steps = []
    for name in ("389", "1141"):
        new = read(TAME / f"{name}.json")
        for i, row in enumerate(new["rows"]):
            a = read(DATA / row["source"])
            geom = a["geometry"]
            old = [a[k] for k in ("full_symbol_numerator", "full_symbol_denominator",
                                  "determinant", "weighted_square", "kappa")]
            args = gp_args(a["pair"], row["roots"], a["horizontal_histogram"], geom["den"],
                           geom["invariants"][-1], geom["rows"], old, row["localization_rows"],
                           row["local_weights"], row["modulus"], target(row))
            steps.append(f"bridge({args})")
            if i == 0:
                steps.append(f'require_eq({gp_args(target(row),target(new["direct"]))},"fresh direct control")')
    return steps


def flatten(grid):
    for item in grid:
        if isinstance(item, list):
            yield from flatten(item)
        else:
            yield item


def visible():
    pre = ['curve=ellinit([1,-1,1,-8109,-279017]); ms=msfromell(curve,1)']
    src = read(CAL / "calibration/visibility.json")["rows"]
    lookup = {row[0]: row for row in src}
    local = read(TAME / "2834.json")
    for row in local:
        L = row["support"]
        archive = [lookup[l] for l in L]
        roots = [a[2] for a in archive]
        args = gp_args(5, L, roots, row["roots"], [a[5] for a in archive],
                       [a[4] for a in archive], row["localization_rows"],
                       row["local_weights"], row["transport"])
        pre.append(f'bins=fullhist(ms,curve,{gp_args(L,roots)});visible(bins,{args},matid(2),{gp_args(target(row))})')

    ar = read(CAL / "rank1/fourier.json")["rows"]
    for row in ar:
        grid = list(flatten(row["grid"]))
        ones = [1 for _ in row["primes"]]
        pre.append(f'require_eq(moment({gp_args(grid,5,ones)}),{row["signed_full_integer"]},"lower-support Fourier grid")')

    # Original visibility coordinates and raw partner Tate logs. Local point
    # generators here can differ from the present ones, so compare rank-one forms.
    old = [ast.literal_eval(line.split("] ", 1)[1]) for line in
           (CAL / "visibility_rank1/receipt.txt").read_text().splitlines()
           if line.startswith("F [ell,")]
    row0 = ar[-1]
    for row in read(TAME / "196794.json"):
        args = gp_args(list(flatten(row0["grid"])), 5, row0["primes"], row0["primitive_roots"],
                       row["roots"], [r[-1] for r in old], [r[-2] for r in old],
                       row["localization_rows"], row["local_weights"], row["transport"])
        pre.append(f'visible({args},[2,1,0;1,0,1;1,0,0],{gp_args(target(row))})')
    return pre


def quartets():
    folder = DATA / "selmer_determinant_and_sw49k/quartets"
    local = read(TAME / "53295337.json")
    blob = zlib.decompress((folder / "full_grids.i64le.zlib").read_bytes())
    if sha256(blob).hexdigest() != local["full_grid_sha256"]:
        raise ValueError("quartet archive hash mismatch")
    ref = read(DATA / "length4_and_sw_extension/quartets/weights.json")["rows"]
    L = [r[0] for r in ref]
    flex = read(DATA / local["localization_source"])["local_rows"]
    cols = [flex[str(l)]["classes"] for l in L]
    opposite = [flex[str(l)]["opposite_classes"] for l in L]
    steps = [f'primeset={gp_args(L)};wt={gp_args(ref)};locs={gp_args(cols)};bw=apply(r->r[4],wt)',
             f'basecheck(primeset,wt,{gp_args(opposite)},locs);counts=matrix(4,3);covered=List()']
    samples = {tuple(r["support"]): r for r in local["examples"]}
    with (folder / "rows.csv").open(newline="") as stream:
        for row, grid in zip(csv.DictReader(stream), struct.iter_unpack("<81q", blob), strict=True):
            support = tuple(int(row[f"ell{i}"]) for i in range(1, 5))
            cols_gp = [L.index(l) + 1 for l in support]
            ref_row = [int(row[k]) for k in ("conductor", "rank", "det_mod3", "weight_product",
                                             "prediction", "mixed_integer", "digit")]
            cmd = f'v=quartet({gp_args(cols_gp,grid)},primeset,bw,locs,{gp_args(ref_row)})'
            if support in samples:
                sample = samples.pop(support)
                cmd += f';require_eq(v,{gp_args(target(sample))},"published sample");print("quartet sample ",{gp_args(support)},v)'
            steps.append(cmd)
    if samples:
        raise ValueError("missing sample support")
    steps.append(f'finish495(primeset,{gp_args(local["digit_counts"] + [local["unit_supports"]])})')
    return steps


def run(gp, name, commands):
    script = ['read("verify.gp");', 'print("PARI ",version());']
    script.extend(f'iferr({cmd},err,print(err);quit(1));' for cmd in commands)
    script.append('print("PASS");quit(0);')
    p = subprocess.run([gp, "-fq", "-s", "500M"], input="\n".join(script)+"\n", cwd=HERE,
                       capture_output=True, text=True, timeout=75)
    if p.returncode or p.stderr or not p.stdout.endswith("PASS\n"):
        raise RuntimeError(p.stderr + p.stdout)
    print(name, "PASS")
    return p.stdout


if __name__ == "__main__":
    gp = sys.argv[1] if len(sys.argv) > 1 else os.getenv("BSD_GP") or shutil.which("gp")
    if not gp:
        raise SystemExit("Supply a PARI/GP executable as the first argument or set BSD_GP.")
    result = []
    for task in (bridge, visible, quartets):
        result.append(task.__name__ + "\n" + run(gp, task.__name__, task()))
    (HERE / "transcript.txt").write_text("\n".join(result), encoding="utf-8")
