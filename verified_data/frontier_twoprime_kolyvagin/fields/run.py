"""Scan the four discriminants and compare local tests against Stein's Table 8.2."""
import argparse
import ast
import csv
import io
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
COLUMNS = ("ell", "trace", "common_exponent", "curve_order", "twist_order",
           "dP", "dQ", "twist_point_order", "twist_survives")
DISCRIMINANTS = (-7, -11, -19, -23)
COEFFICIENTS = (3, 5, 7, 13)
FOLLOW_UP = ((-7,11),)
ANCHORS = {(-7,3):(41,5), (-7,5):(419,19), (-11,3):(233,17),
           (-11,5):(149,19), (-19,3):(59,41)}


def gp_executable():
    path = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
    if not path:
        raise SystemExit("Set BSD_GP to the PARI/GP executable.")
    return path


def parse_run(exe, d, q, bound=5000):
    source = (HERE / "fields.gp").read_text(encoding="utf-8")
    program = f"{source}\nrun({d},{q},{bound});\nquit()\n"
    result = subprocess.run([exe, "-fq", "-s", "200000000"], text=True,
                            input=program, capture_output=True, cwd=HERE, timeout=45)
    if result.returncode or "***" in result.stdout + result.stderr:
        raise RuntimeError(result.stdout + result.stderr)
    out = {"rows": []}
    for line in result.stdout.splitlines():
        label, *v = line.split("|")
        if label == "META":
            out.update(D=int(v[0]), h=int(v[1]), splitting=int(v[2]),
                       ranks=ast.literal_eval(v[3]), model=ast.literal_eval(v[4]),
                       torsion=int(v[5]), q=q)
        elif label == "POINT":
            out["U"] = v[0]
        elif label == "ROW":
            out["rows"].append(dict(zip(COLUMNS, map(int, v), strict=True)))
        elif line.strip():
            raise ValueError(line)
    assert out["D"] == d
    return out


def csv_text(keys, records):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, keys, lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return stream.getvalue()


def tests_and_summary(runs):
    controls = []
    for header in csv.DictReader((HERE / "stein_controls.csv").read_text().splitlines()):
        d, q, r = (int(header[key]) for key in ("D", "q", "detector"))
        rows = {row["ell"]: row for row in runs[d, q]["rows"]}
        v = rows[r]
        for observed, column in enumerate(("zero_conductors", "nonzero_conductors")):
            for c in map(int, header[column].split()):
                w = rows[c]
                det = (w["dP"] * v["dQ"] - w["dQ"] * v["dP"]) % q
                predicted = int(bool(w["twist_survives"] and det))
                controls.append(dict(D=d, q=q, c=c, r=r, twist=w["twist_survives"],
                                     det=det, predicted=predicted, observed=observed))
    comparisons = {(x["D"],x["q"],x["c"],x["r"]):x for x in controls}
    calibrations = []
    for (d,q),(a,r) in ANCHORS.items():
        rows = {w["ell"]:w for w in runs[d,q]["rows"]}
        observed = comparisons[d,q,a,r]
        anchors = (rows[a],rows[r])
        assert observed["observed"] and observed["det"]
        assert all(w["twist_survives"] and w["common_exponent"]==1 for w in anchors)
        for c,w in rows.items():
            available = [v["ell"] for v in anchors
                         if (w["dP"]*v["dQ"]-w["dQ"]*v["dP"])%q]
            nonzero = bool(w["twist_survives"] and available)
            if nonzero:
                assert available[0] != c
                u,v = w["dQ"]%q, (-w["dP"])%q
                scale = pow(u or v,-1,q)
                k1,k2 = u*scale%q, v*scale%q
            else:
                k1,k2 = 0,0
            calibrations.append(dict(D=d,q=q,c=c,common_exponent=w["common_exponent"],
                                     U_nonzero=w["twist_survives"],nonzero=int(nonzero),
                                     kP=k1,kQ=k2,detector=available[0] if nonzero else ""))
    cross = []
    for q in COEFFICIENTS:
        for d1,d2 in itertools.combinations(DISCRIMINANTS,2):
            maps = [{x["ell"]: x for x in runs[d,q]["rows"]} for d in (d1,d2)]
            overlap = sorted(maps[0].keys() & maps[1].keys())
            flips = [c for c in overlap
                     if maps[0][c]["twist_survives"] != maps[1][c]["twist_survives"]]
            if overlap:
                cross.append(dict(q=q,D1=d1,D2=d2,shared=len(overlap),
                                  twist_flips=len(flips),first_flips=flips[:4]))
    all_rows, summary = [], []
    for (d,q), run in runs.items():
        rows = run["rows"]
        all_rows.extend(dict(D=d, q=q, **row) for row in rows)
        candidates = [w["ell"] for w in rows if (w["dP"] or w["dQ"]) and w["twist_survives"]]
        summary.append(dict(**{k:v for k,v in run.items() if k!="rows"}, eligible=len(rows),
                            both=len(candidates), first=candidates[:5]))
    candidate_pairs = []
    for q in (11,13):
        rows = runs[-7,q]["rows"]
        candidates = ((w,v) for w in rows for v in rows
                      if w["twist_survives"] and (w["dP"]*v["dQ"]-w["dQ"]*v["dP"])%q)
        for w,v in candidates:
            u1,u2 = w["dQ"]%q,(-w["dP"])%q
            scale = pow(u1 or u2,-1,q)
            candidate_pairs.append(dict(D=-7,q=q,c=w["ell"],r=v["ell"],
                v_c=[w["dP"],w["dQ"]],v_r=[v["dP"],v["dQ"]],
                det=(w["dP"]*v["dQ"]-w["dQ"]*v["dP"])%q,
                kernel_c=[u1*scale%q,u2*scale%q],U_c=w["twist_survives"],
                U_r=v["twist_survives"]))
            break
    return {"rows.csv": csv_text(("D","q",*COLUMNS), all_rows),
            "comparisons.csv": csv_text(controls[0].keys(), controls),
            "calibrated.csv": csv_text(calibrations[0].keys(), calibrations),
            "summary.json": json.dumps(dict(field_tests=summary, shared_prime_tests=cross,
                candidate_pairs=candidate_pairs,
                published_readouts=len(controls), matches=sum(t["predicted"]==t["observed"] for t in controls)),
                indent=2)+"\n"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    exe = gp_executable()
    runs = {(d,q):parse_run(exe,d,q) for d in DISCRIMINANTS for q in COEFFICIENTS}
    runs.update({(d,q):parse_run(exe,d,q) for d,q in FOLLOW_UP})
    result = tests_and_summary(runs)
    extension = parse_run(exe,-7,11,30000)["rows"]
    assert [row for row in extension if row["ell"] <=5000] == runs[-7,11]["rows"]
    result["q11_extension.csv"] = csv_text(COLUMNS,extension)
    for name,content in result.items():
        path = HERE / name
        if args.verify:
            if path.read_text(encoding="utf-8") != content:
                raise SystemExit(f"Mismatch for {name}")
        else:
            path.write_text(content, encoding="utf-8", newline="\n")
    print("Four discriminants, five coefficient primes; receipts", "verified." if args.verify else "written.")


if __name__ == "__main__":
    main()
