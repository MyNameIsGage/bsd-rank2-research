"""Run from any directory with Python 3.11+ and PARI/GP 2.19.1."""
import csv
from fractions import Fraction
from hashlib import sha256
import json
from math import prod
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GP = os.getenv("GP") or Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
URL = "https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999"
DIGEST = "d4200efe89ce8cb7874040711878fa11f04468e3181e9b8e43fd0f84ae0f1175"


def gp_value(v):
    if isinstance(v, (int, Fraction)):
        return str(v)
    if isinstance(v, str) and re.fullmatch(r"[0-9]+[a-z]+[0-9]+", v):
        return json.dumps(v)
    if isinstance(v, list):
        return "[" + ",".join(map(gp_value, v)) + "]"
    raise ValueError(v)


def run(command, rows=None):
    # No target code or receipt is an input to GP.
    src = 'read("local.gp");read("heights.gp");read("edges.gp");\n'
    if rows is not None:
        src += 'payload=List();\n' + ''.join(f'listput(payload,{gp_value(r)});\n' for r in rows)
    src += command + ';\nprint("PASS");\n'
    p = subprocess.run([GP, "-fq", "-s", "256M"], cwd=HERE, input=src,
                       text=True, capture_output=True, timeout=85, check=True)
    if p.stderr or not p.stdout.endswith("PASS\n"):
        raise RuntimeError(p.stdout[-900:] + p.stderr[:1800])
    return p.stdout


def point(token):
    x, y, z = map(int, token.strip("[]").split(":"))
    return [Fraction(x, z), Fraction(y, z)]


def torsion(raw):
    for line in raw.decode("ascii").splitlines():
        n, iso, num, co, rk, tor, *pts = line.split()
        r = int(rk)
        for p in [3, 5, 7]:
            if r and int(n) % p and prod(json.loads(tor)) % p == 0:
                yield [n+iso+num, json.loads(co), list(map(point, pts[:r])),
                       p, int(n), point(pts[r])]


def main():
    if len(sys.argv) > 1:
        raw = Path(sys.argv[1]).read_bytes()
    else:
        with urlopen(URL, timeout=40) as response:
            raw = response.read()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Cremona block changed")
    src = ROOT / "verified_data/exp8_codex_audit"
    inputs = json.loads((src / "inputs.json").read_bytes())
    models = {k: v[0] for group in inputs["classes"].values() for k, v in group.items()}
    with (src / "pairs.csv").open() as file:
        census = [[models[r["label"]], int(r["m"]), int(r["local_tor"])]
                  for r in csv.DictReader(file) if r["p"] == "3"]
    exp = ROOT / "experiments/anomalous_prime_census"
    cases = json.loads((exp / "candidates.json").read_bytes())["candidates"]
    rank = [[q["label"], q["ainvs"], [list(map(Fraction, P)) for P in q["gens"]]]
            for q in cases if q["rank"] == 3 and q["p"] == 3]
    glob = list(torsion(raw))
    if [len(census),len(rank),len(glob)] != [913,15,512]:
        raise ValueError("input count")
    output = run("print(version());symbolic();models();sample(1);sample(2);sample(3,Vec(payload))", census)
    heights = run("rankthree(Vec(payload))", rank)
    with (exp / "census_table.csv").open() as file:
        expected = {r["label"]: list(map(int, (r["m"], r["local_tor"], r["v_R"], r["v_K"])))
                    for r in csv.DictReader(file) if r["rank"]=="3" and r["p"]=="3"}
    actual = {k: json.loads(v) for k,v in re.findall(r"^rank3 (\w+\d) (\[.*?\])", heights, re.M)}
    if {k:v[:4] for k,v in actual.items()} != expected or sum(v[5]==1 for v in actual.values())!=6:
        raise ValueError("rank 3 discrepancy")
    output += heights + run("scan(Vec(payload))",glob)
    if output.count("\nPASS\n") != 3:
        raise ValueError("incomplete GP output")
    allcurves = {k: v for group in inputs["classes"].values() for k, v in group.items()}
    labels = ("2257a1 2797a1 3799a1 4069b1 4717b1 4799c1 5143b1 5171a1 5302d1 "
              "5576i1 5629a1 5798a1 389a1 433a1 794a1 15040bk1 19844d1 46462a1").split()
    labels += [k for k,p,_ in inputs["excluded"] if p == 3]
    extra = [[k, models[k], [list(map(Fraction,P)) for P in allcurves[k][-1]]] for k in labels]
    if len(extra) != 28:
        raise ValueError("extra cases")
    edges = run("edges(Vec(payload))", rank + extra)
    path = HERE / "results.txt"
    if path.exists() and path.read_text() != output:
        raise ValueError("receipt changed\n"+output)
    if not path.exists():
        path.write_text(output, encoding="ascii", newline="\n")
    path = HERE / "edges.txt"
    if path.exists() and path.read_text() != edges:
        raise ValueError("edge receipt changed")
    if not path.exists():
        path.write_text(edges, encoding="ascii", newline="\n")
    print(output + edges, end="")


if __name__=="__main__":
    main()
