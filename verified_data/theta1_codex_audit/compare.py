"""Compare two 389a1 theta1 sweep CSVs against the supersingular prime list."""

import argparse
import csv
from pathlib import Path
import re
import sys


COLUMNS = ("p", "c2_plus_connected_mod_p", "c2_plus_full_mod_p")
UNSIGNED = re.compile(r"0|[1-9][0-9]*")


def read_table(path, allowed, required):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        if sorted(header) != sorted(COLUMNS):
            raise ValueError(f"{path}: expected columns {', '.join(COLUMNS)}")
        order = [header.index(key) for key in COLUMNS]
        for fields in reader:
            where = f"{path}:{reader.line_num}"
            if len(fields) != len(COLUMNS):
                raise ValueError(f"{where}: expected three fields")
            if not all(UNSIGNED.fullmatch(s) for s in fields):
                raise ValueError(f"{where}: expected canonical unsigned decimal integers")
            p, connected, full = (int(fields[i]) for i in order)
            if p not in allowed:
                raise ValueError(f"{where}: p={p} is outside the manifest")
            if p in rows:
                raise ValueError(f"{where}: duplicate p={p}")
            if connected >= p or full >= p:
                raise ValueError(f"{where}: residue outside [0,{p})")
            if (2 * full - connected) % p:
                raise ValueError(f"{where}: period conversion failed at p={p}")
            rows[p] = (connected, full)
    missing = sorted(required - rows.keys())
    if missing:
        raise ValueError(f"{path}: missing primes {', '.join(map(str, missing))}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("independent", type=Path)
    parser.add_argument("peer", type=Path)
    parser.add_argument("--include-107", action="store_true",
                        help="require the 107 control in both tables")
    args = parser.parse_args()
    manifest = Path(__file__).with_name("primes.txt")
    try:
        allowed = set(map(int, manifest.read_text(encoding="ascii").split()))
        required = allowed if args.include_107 else allowed - {107}
        left = read_table(args.independent, allowed, required)
        right = read_table(args.peer, allowed, required)
    except (OSError, ValueError, csv.Error) as exc:
        print(exc, file=sys.stderr)
        return 2

    compared = sorted(left.keys() & right.keys())
    differences = [p for p in compared if left[p] != right[p]]
    for p in differences:
        print(f"p={p}: independent={left[p]} peer={right[p]} (connected, full)")
    print(f"{len(compared) - len(differences)}/{len(compared)} primes agree")
    return int(bool(differences))


if __name__ == "__main__":
    sys.exit(main())
