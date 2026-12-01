"""Reproduce the three ordinary 389a1 certificates with the archived common kernel."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = ROOT / "verified_data/kurihara_length2_codex_audit/large_q"
sys.path.insert(0, str(BASE))
import gp_run

spec = importlib.util.spec_from_file_location("previous_moments", BASE / "run.py")
moment = importlib.util.module_from_spec(spec)
spec.loader.exec_module(moment)
gp_run.HERE = moment.HERE = HERE


def fields(transcript):
    return {name: json.loads(value) for line in transcript["stdout"]
            for name, _, value in [line.partition(" ")]}


def save(filename, data):
    (HERE / filename).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--chunk", nargs=4)
    parser.add_argument("--select", action="store_true")
    parser.add_argument("--prime", type=int)
    parser.add_argument("--geometry", type=int)
    parser.add_argument("--control", action="store_true")
    args = parser.parse_args()
    if args.chunk:
        q, dll, start, stop = args.chunk
        print(json.dumps(moment.part(int(q), dll, int(start), int(stop))))
        return
    if args.select:
        gp_run.gp_run(HERE / "select.gp", "selection")
        gp_run.gp_run(HERE / "fricke.gp", "fricke")
        return
    if args.geometry:
        q = args.geometry
        for src, stem in ((BASE / "curve.gp","curve"), (HERE / "height4.gp","height4"),
                          (HERE / "saturation.gp", "saturation"), (BASE / "symbols.gp","symbols")):
            gp_run.gp_run(src, f"{stem}-{q}", q)
        return
    q = 139 if args.control else args.prime
    if q is None: parser.error("specify --select, --geometry Q, --prime Q, or --control")
    direct = None
    if args.control:
        direct = gp_run.gp_run(BASE.parent / "discovery/H139.gp", "direct-139")
        gp_run.gp_run(BASE / "symbols.gp", "symbols-139", 139)
    with tempfile.TemporaryDirectory(dir=HERE, prefix=".build-") as folder:
        os.environ.update(TEMP=folder, TMP=folder, TMPDIR=folder)
        dll, _, compiler = moment.compile_native(folder, str(BASE / "moments.c"))
        analytic = moment.run(q, dll, direct)
    if args.control:
        assert analytic["coefficients_mod_q"][2] == 50
        return
    read = lambda stem: json.loads((HERE / f"{stem}-{q}.json").read_text())
    geom = fields(read("curve"))
    height = fields(read("height4"))["height"]
    assert height[:2] == geom["height"][:2] and height[3:] == geom["height"][3:]
    a = geom["height"][1]
    assert a == analytic["ap"] and geom["model"] == [389,389,1,5,2,2,1,2]
    p0, ar, disc, legendre = geom["frobenius"]
    assert disc == ar**2 - 4*p0 and pow(disc,(q-1)//2,q) == q-1 and legendre == -1
    lines = [json.loads(line) for line in read("saturation")["stdout"]]
    assert lines[-1][0] == "transverse"
    red1, red2 = lines[0], lines[-2]
    u,v = red1[4]; x,y = red2[4]
    det = (u*y-v*x)%q
    assert det and all(row[0] == q and row[2] == row[3]*q and row[3]%q for row in [red1,red2])
    reg = height[4]%q
    epsilon = (1-pow(a,-1,q))**2%q
    c2 = analytic["coefficients_mod_q"][2]
    final = dict(prime=q, trace=a, c2=c2, normalized_regulator_mod_q=reg,
                 normalized_regulator_mod_q2=height[4], normalized_regulator_valuation=height[3],
                 ordinary_euler_factor_mod_q=epsilon, ratio=c2*pow(epsilon*reg,-1,q)%q,
                 frobenius=[p0,ar,disc,legendre],
                 saturation_rows=[[red1[1],red1[4]], [red2[1],red2[4]]],
                 saturation_determinant_mod_q=det, compiler=compiler)
    assert c2 and reg and epsilon and final["ratio"] == 1
    save(f"result-{q}.json", final)
    print(json.dumps(final))


if __name__ == "__main__":
    main()
