"""Join the two normalizations of the bracket and audit the ordinary anchors."""
import argparse
import ast
import csv
from io import StringIO
from pathlib import Path

from brackets.replay import Curve, decode, prime

HERE = Path(__file__).resolve().parent


def bracket_table():
    points = {}
    for line in (HERE / "howard_points_5.txt").read_text().splitlines():
        ell, value = line.split(" ", 1)
        points[int(ell)] = ast.literal_eval(value)
    with (HERE / "brackets" / "rows.csv").open() as file:
        local = [decode(r) for r in csv.DictReader(file)]
    assert set(points) == {r["ell"] for r in local} - {19}
    output = StringIO(newline="")
    table = csv.writer(output, lineterminator="\n")
    table.writerow(("ell", "conductor", "howard_x", "howard_y", "dual_projective_at_19",
                    "dual_projective_at_ell", "bracket_nonzero", "strict_plus_dim",
                    "strict_minus_dim", "transverse_plus_dim", "transverse_minus_dim"))
    for r in local:
        b = r["ell"]
        if b == 19:
            continue
        curve = Curve(b, (1, 1, -2, 0))
        base = curve.point(r["gp_x"], r["gp_y"])
        value = curve.coordinates(curve.multiple(base, (-r["r_minus"]) % 5))
        assert points[b] == (list(value) if value else [0])
        assert bool(value) == bool(r["transverse_ell"])
        if value:
            assert (4*r["projective_19"] + r["u"]*r["projective_ell"]) % 5 == 0
        strict_plus = 2-r["pair_rank"]
        table.writerow((b, 19*b, *(value or ("O", "O")), r["projective_19"],
                        r["projective_ell"], int(value is not None), strict_plus,
                        0, 2*strict_plus, 1))
    return output.getvalue()


def check_references():
    for q in (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        data = (HERE / f"ordinary_references_{q}.txt").read_text().splitlines()
        inv, base_inv, first, second = [ast.literal_eval(row.split(" ", 1)[1]) for row in data]
        assert base_inv == [q, [2, 0]]
        assert inv[0] == q and inv[3] == [1, 0] and inv[1] % q and inv[2] % q
        assert first[1] < second[1] and (first[3][0]*second[3][1]-first[3][1]*second[3][0]) % q
        for coeff, ell, trace, row, twist in (first, second):
            assert coeff == q and prime(ell) and (ell+1) % q == trace % q == 0
            assert pow(-7, (ell-1)//2, ell) == ell-1
            e = Curve(ell, (1, 1, -2, 0))
            t = Curve(ell, (-7, 7, -98, -98))
            assert e.count() == ell+1-trace and t.count() == ell+1+trace
            u = t.multiple(t.point(16, 22), (ell+1+trace)//q)
            assert list(t.coordinates(u)) == twist and t.multiple(u, q) is None
            size = (ell+1-trace)//q
            p, s = [e.multiple(e.point(x, 0), size) for x in (0, 1)]
            if p is None:
                assert s is not None and row == [0, 1]
            else:
                assert row[0] == 1 and e.multiple(p, row[1]) == s


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = bracket_table()
    path = HERE / "classes.csv"
    if args.write:
        path.write_text(data, encoding="ascii", newline="\n")
    else:
        assert path.read_text() == data
    check_references()
    print("Verified 38 point and projective bracket records and 22 ordinary reference rows.")
