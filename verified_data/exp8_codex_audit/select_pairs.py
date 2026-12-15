"""Optional rebuild from the public Cremona tables, outside the offline replay."""
import hashlib
import json
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import prod
from pathlib import Path
from urllib.request import urlopen

REV = "6fedd3ab463a70e52061ebc0b04832ad19fd2e01"
CACHE = Path(tempfile.gettempdir()) / ("ecdata-audit-" + REV)
BASE = f"https://raw.githubusercontent.com/JohnCremona/ecdata/{REV}/"
HERE = Path(__file__).resolve().parent


def read_table(key):
    path = CACHE / key.split("/")[-1]
    if not path.exists():
        with urlopen(BASE + key, timeout=25) as response:
            data = response.read()
        assert data[0:1].isdigit()
        path.write_bytes(data)
    return key, hashlib.sha256(path.read_bytes()).hexdigest()


def points(fields):
    for point in fields[6:6+int(fields[4])]:
        x, y, z = map(int, point.strip("[]").split(":"))
        yield [str(Fraction(x, z)), str(Fraction(y, z))]


def count(a, p):
    u, v, w, b, c = a
    return 1 + sum((y*y+(u*x+w)*y-x**3-v*x*x-b*x-c) % p == 0
                   for x in range(p) for y in range(p))


def tables():
    for n in range(0, 200000, 10000):
        yield [f"{t}/{t}.{n:05d}-{n+9999:05d}" for t in ("allbsd", "allgens")]


def rows(key):
    with (CACHE / key.split("/")[-1]).open(encoding="ascii") as f:
        for line in f:
            fields = line.split()
            if fields:
                yield "".join(fields[:3]), fields


def rebuild():
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(5) as pool:
        hashes = dict(pool.map(read_table, [k for pair in tables() for k in pair]))
    selected, excluded, classes = {}, [], {}
    totals = Counter()
    for bsd, gens in tables():
        catalog = defaultdict(dict)
        for label, f in rows(bsd):
            n, i, r, t, tam = map(int, (f[0], f[2], f[4], f[5], f[6]))
            if r not in (1, 2, 3) or (r == 1 and n >= 50000) or (r == 2 and n >= 20000):
                continue
            sha = round(float(f[10]))
            a = json.loads(f[3])
            catalog[f[0]+f[1]][label] = [a, t, tam, sha]
            for p in (3, 5, 7, 11, 13):
                primary = i == 1 and r >= 2 and totals[r, p] < {2: 30, 3: 15}[r]
                probes = []
                if r == 1 and p <= 7 and sha == p*p:
                    probes.append(3)
                if r == 2 and n < 10000 and p <= 5:
                    probes.append(1 if i == 1 else 2)
                if r == 2 and n >= 10000 and i == 1 and p == 3:
                    probes.append(4)
                if n % p == 0 or not (primary or probes):
                    continue
                m = count(a, p)
                if m % p:
                    continue
                if tam % p == 0:
                    if primary:
                        excluded.append([label, p, tam])
                    continue
                if probes == [1] and p == 5 and m != 5:
                    probes = []
                if primary:
                    probes.insert(0, 0)
                    totals[r, p] += 1
                if probes:
                    selected[label, p] = [probes, label, p, m, f[0]+f[1]]
        lookup = {label: f for label, f in rows(gens) if f[4] in ("1", "2", "3")}
        needed = {x[-1] for x in selected.values()} | {x[0][:-1] for x in excluded}
        for tag in needed & catalog.keys():
            classes[tag] = catalog[tag]
            for label, entry in classes[tag].items():
                f = lookup[label]
                assert json.loads(f[3]) == entry[0] and prod(json.loads(f[5])) == entry[1]
                entry.append(list(points(f)))
    assert len(selected) == 1178 and len(excluded) == 13, (len(selected), len(excluded), totals)
    payload = dict(ecdata=REV, sha256=hashes, pairs=list(selected.values()),
                   excluded=excluded, classes=classes)
    if (HERE / "inputs.json").exists():
        expected = json.loads((HERE / "inputs.json").read_bytes())
        assert expected["sha256"] == hashes
    (HERE / "inputs.json").write_text(json.dumps(payload, separators=(",", ":"), sort_keys=True)
                                       + "\n", encoding="ascii", newline="\n")
    print(totals, len(selected), len(excluded))


if __name__ == "__main__":
    rebuild()
