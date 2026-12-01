"""Replay integer consistency checks on the two actual GP transcripts and emit CSV."""
import ast
import csv
import io
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TATE_MATRIX = re.compile(r"\[(\d+, \d+); (\d+, \d+)\]")


def verify_transcript(conductor, prediction):
    raw = (HERE / f"run_{conductor}.txt").read_bytes()
    encoding = "utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    lines = raw.decode(encoding).splitlines()
    if not lines[-1].startswith("PASS | "):
        raise ValueError(f"incomplete transcript for {conductor}")
    rows = []
    for line in lines:
        if not line.startswith("ROW | "):
            continue
        values = TATE_MATRIX.sub(r"[[\1], [\2]]", line.removeprefix("ROW | "))
        r, g, order, cyc, epsilon, tate, bins, H, h, w2, ratio = ast.literal_eval(values)
        d = tate[0][0] * tate[1][1] - tate[1][0] * tate[0][1]
        h_from_bins = sum(math.comb(j, 2) * v for j, v in enumerate(bins))
        assert r % 49 == 1 and order == math.prod(cyc) and cyc[1] % 7 == 0
        assert len(bins) == 7 and sum(bins) == 0 and h_from_bins == H and H % 7 == h
        assert pow(d * pow(epsilon, -1, 7), 2, 7) == w2
        assert (ratio == (h * pow(w2, -1, 7)) % 7) if w2 else (ratio == "-" and not h)
        assert h == prediction * w2 % 7
        rows.append([conductor, r, g, order, *cyc, *bins, H, h, w2, ratio])
    independent = sum(row[-1] != "-" for row in rows)
    assert independent == 5 and len(rows) > independent
    assert lines[-1].split(" | ")[1].endswith(f", {len(rows)}, {independent}, {len(rows)-independent}]")
    assert all(a[1] < b[1] for a, b in zip(rows, rows[1:]))
    return rows


def main():
    rows = verify_transcript(1325, 1) + verify_transcript(13120, 3)
    target = io.StringIO(newline="")
    writer = csv.writer(target, lineterminator="\n")
    writer.writerow(["conductor", "r", "g", "cardinality", "invariant1", "invariant2",
                     *(f"B{j}" for j in range(7)), "H", "h_mod7", "w2_mod7", "ratio"])
    writer.writerows(rows)
    sys.stdout.write(target.getvalue())


if __name__ == "__main__":
    main()
