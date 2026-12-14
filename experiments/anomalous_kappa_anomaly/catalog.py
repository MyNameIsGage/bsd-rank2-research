"""Optional regeneration of the small input table from pinned Cremona allgens."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
REV = "6fedd3ab463a70e52061ebc0b04832ad19fd2e01"
BASE = f"https://raw.githubusercontent.com/JohnCremona/ecdata/{REV}/allgens/"
STRATA = [(5, 10), (5, 5), (7, 7), (11, 11), (13, 13)]
# Include surplus candidates, then filter Tamagawa and index in GP.
CAP = {2: 80, 3: 32}


def cardinality(a, p):
    a1, a2, a3, a4, a6 = a
    values = [(2*y)**2 % p for y in range(p)]
    return 1 + sum(values.count(((a1*x + a3)**2 + 4*(((x+a2)*x+a4)*x+a6)) % p)
                   for x in range(p))


def affine(s):
    x, y, z = map(int, s[1:-1].split(":"))
    return "[" + str(Fraction(x, z)) + "," + str(Fraction(y, z)) + "]"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write inputs instead of checking")
    parser.add_argument("--cache", type=Path, help="read local allgens files instead of HTTPS")
    args = parser.parse_args()
    counts = {(r, p, m): 0 for r in CAP for p, m in STRATA}
    rows, hashes, extra = [], [], []
    for start in range(0, 500000, 10000):
        name = f"allgens.{start:05}-{start+9999:05}"
        if args.cache:
            data = (args.cache / name).read_bytes()
        else:
            with urlopen(BASE + name, timeout=25) as response:
                data = response.read()
        hashes.append(f"{hashlib.sha256(data).hexdigest()}  {name}")
        for raw in data.decode("ascii").splitlines():
            n, iso, number, model, rank, torsion, *points = raw.split()
            r = int(rank)
            if number != "1" or r not in CAP:
                continue
            if all(counts[r, p, m] == CAP[r] for p, m in STRATA) and (r != 2 or len(extra) == 500):
                continue
            a = json.loads(model)
            if len(a) != 5 or not all(type(t) is int for t in a) or not iso.isalpha():
                raise ValueError(raw)
            for p, m in STRATA:
                key = (r, p, m)
                holdout = counts[key] == CAP[r]
                if holdout and (key != (2, 5, 10) or len(extra) == 500):
                    continue
                if int(n) % p == 0 or cardinality(a, p) != m:
                    continue
                if len(points) != r + len(json.loads(torsion)):
                    raise ValueError(raw)
                pts = ",".join(map(affine, points[:r]))
                target = extra if holdout else rows
                target.append(f'["{int(n)}{iso}1",{int(n)},{a},[{pts}],{p},{m}]')
                counts[key] += int(not holdout)
        print(name, list(counts.values()), flush=True)
        if all(counts[k] == CAP[k[0]] for k in counts):
            break
    if min(counts.values()) < 20 or len(extra) != 500:
        raise ValueError(counts)
    for path, lines in [("candidates.txt", rows), ("holdout.txt", extra), ("sources.sha256", hashes)]:
        content = "\n".join(lines) + "\n"
        if args.write:
            (HERE / path).write_text(content, encoding="ascii", newline="\n")
        elif (HERE / path).read_text(encoding="ascii") != content:
            raise ValueError(f"regeneration mismatch in {path}")


if __name__ == "__main__":
    main()
