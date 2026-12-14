"""Offline receipt checker for the 234446a1 regulator scan, plus optional allgens audit."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
from urllib.request import urlopen

from regulator_saturation import verify

HERE = Path(__file__).resolve().parent
REV = "6fedd3ab463a70e52061ebc0b04832ad19fd2e01"
URL = f"https://raw.githubusercontent.com/JohnCremona/ecdata/{REV}/allgens/allgens.230000-239999"
SHA256 = "345d94bb8d21c27107dd258048b68be4d7f664cdacd176319e3dbc0f24c1231a"
ENTRY = "234446 a 1 [1,-1,0,-79,289] 4 [] [6:-1:1] [4:3:1] [5:-2:1] [8:7:1]"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def provenance():
    with urlopen(URL, timeout=20) as stream:
        data = stream.read()
    check(hashlib.sha256(data).hexdigest() == SHA256, "allgens hash")
    matches = [s for s in data.decode("ascii").splitlines() if s.startswith("234446 a ")]
    check(matches == [ENTRY], "Cremona isogeny class")
    print("Verified pinned source and single class member", matches[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    parser.add_argument("--write", action="store_true", help="replace the two receipts")
    parser.add_argument("--source", action="store_true", help="also refetch pinned public allgens data")
    args = parser.parse_args()
    if args.source:
        provenance()
    command = [args.gp, "-q", "-f", "-s", "128M", "regulator.gp"]
    job = subprocess.run(command, input="", cwd=HERE, text=True, capture_output=True, timeout=80)
    if job.returncode or job.stderr or not job.stdout.endswith("DONE\n"):
        raise RuntimeError(job.stderr[:500] + job.stdout[-500:])
    lines = job.stdout.splitlines()[:-1]
    idx = next(i for i, s in enumerate(lines) if s.startswith("p,ap,"))
    table = list(csv.DictReader(lines[idx:]))
    primes = [p for p in range(5, 501) if all(p % f for f in range(2, int(p**0.5)+1))]
    check([int(row["p"]) for row in table] == primes, "missing prime")
    hits = []
    for row in table:
        p, a, m = map(int, (row["p"], row["ap"], row["m"]))
        check(None not in row and None not in row.values() and m == p+1-a, row)
        if row["kind"] == "supersingular":
            check(a % p == 0 and not row["vR"], row)
            continue
        check(row["kind"] == "ordinary" and a % p, row)
        alpha = int(row["alpha_mod_p2"])
        check((alpha**2 - a*alpha + p) % (p*p) == 0 and alpha % p, row)
        # Reconstruct the unit root with extra digits in the anomalous case.
        for _ in range(2):
            alpha = (a - p*pow(alpha, -1, p**4)) % p**4
        eps = (1 - pow(alpha, -1, p**4))**2 % p**4
        v = int(row["vR"])
        check(v >= -2 and eps % (p*p) == int(row["eps_mod_p2"]), row)
        check(int(row["v_eps"]) == (2 if p == m or 2*p == m else 0), row)
        check((eps * p**max(v, 0)) % p**max(-v, 0) == 0, row)
        scale = eps * p**max(v, 0) // p**max(-v, 0)
        rhs = 2 * int(row["Runit_mod_p3"]) * scale % (p*p)
        check(rhs == int(row["product_mod_p2"]), row)
        q, aq, d = map(int, (row["witness_ell"], row["witness_ap"], row["witness_disc"]))
        check(q != p and 234446 % q and d == aq**2 - 4*q and pow(d, (p-1)//2, p) == p-1, row)
        if p <= 13 or v:
            print(f"p={p}, a_p={a}, v(R)={v}, Tam*eps*R mod p^2={rhs}")
        if v >= 1:
            hits.append(p)
    print(f"Checked {len(table)} primes, exceptional primes {hits}.")
    command[-1] = "regulator_saturation.gp"
    sat = subprocess.run(command, input="", cwd=HERE, text=True, capture_output=True, timeout=80)
    if sat.returncode or sat.stderr or not sat.stdout.endswith("DONE\n"):
        raise RuntimeError(sat.stderr[:500] + sat.stdout[-500:])
    witnesses = sat.stdout.splitlines()[:-1]
    print("Reduction determinants modulo p", verify(witnesses))
    for name, items in [("regulator.csv", lines[idx:]), ("regulator_curve.txt", lines[:idx]),
                        ("regulator_saturation.csv", witnesses)]:
        content = "\n".join(items) + "\n"
        if args.write:
            (HERE / name).write_text(content, encoding="ascii", newline="\n")
        else:
            check((HERE / name).read_text(encoding="ascii") == content, f"mismatch in {name}")


if __name__ == "__main__":
    main()
