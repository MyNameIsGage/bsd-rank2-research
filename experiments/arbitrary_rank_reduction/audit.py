"""Run the 234446a1 experiments. Read symbols once, then evaluate three ways."""
import argparse
import csv
from ctypes import c_int
import io
import json
from math import comb, factorial
import os
import subprocess
import tempfile

from symbols import (AP, HERE, PRIMES, N, MAX_TERMS, check, compile_kernel, extract,
                     key, walk)


def coset(g):
    c, d = g[2:]
    return tuple((c*pow(d, -1, q)) % q if d%q else q for q in (2, 117223))


def relative(g, v):
    a, b, c, d = g
    e, f, h, j = v
    A, B, C, D = a*j-b*h, b*e-a*f, c*j-d*h, d*e-c*f
    check(C % N == 0 and A*D-B*C == 1, "Gamma_0")
    return A, B, C, D


def index(t, change, p):
    A, B, C, D = change
    den, num = (C, D) if t == p else (A+t*C, B+t*D)
    return num*pow(den, -1, p) % p if den%p else p


class Row:
    def __init__(self, p, v, entries, edge):
        self.p, self.v, self.edge = p, v, edge
        self.values = (c_int*(p+1))(*entries)
        self.total = sum(entries)
        check(self.total == AP[p]*edge, ("Hecke relation", p, v))
        self.first = sum(u*entries[u] for u in range(p)) % p
        self.h = (c_int*p)(*(sum(entries[u]*pow(u-x, -1, p) for u in range(p) if u != x) % p
                               for x in range(p)))

    def moment(self, lib, g):
        args = [a%self.p for a in relative(g, self.v)]
        answer = lib.weighted(self.p, self.values, self.total, self.first, self.h, *args)
        check(answer >= 0, "invalid projective change")
        return answer

    def transport_check(self, lib):
        # Put the same edge in a second basis with C != 0 mod p.
        a, b, c, d = self.v
        v2 = a, b, c+N*a, d+N*b
        change = relative(v2, self.v)
        labels = [index(t, change, self.p) for t in range(self.p+1)]
        check(sorted(labels) == list(range(self.p+1)), "projective permutation")
        alt = Row(self.p, v2, [self.values[i] for i in labels], self.edge)
        check(alt.moment(lib, self.v) == self.first, "non-affine convolution")


def build_rows(lib, p, s):
    rows = {}
    for b in range(1, p*p):
        if b%p == 0:
            continue
        for g in walk(b, p*p):
            tag = coset(g)
            if tag in rows:
                continue
            a, x, c, y = g
            # For this sparse prototype, keep the first lift encountered.
            entries = [s(x+t*y, p*y)-s(a+t*c, p*c) for t in range(p)]
            entries.append(s(p*x, y)-s(p*a, c))
            row = Row(p, g, entries, s(x, y)-s(a, c))
            row.transport_check(lib)
            rows[tag] = row
    return rows


def connected_path(lib, p, rows, b):
    # One walk, two endpoints in the constant term, and one cached moment per edge.
    s2 = s1 = correction = 0
    for g in walk(b, p*p):
        row = rows[coset(g)]
        s2 += row.edge
        s1 += row.values[index(p, relative(g, row.v), p)]
        correction += row.moment(lib, g)
    return s2, s1, correction % p


def paired(lib, p, r, b, packet):
    out = (c_int*3)()
    ok = lib.parent(p, r, b, AP[p], 2, *packet, out)
    check(ok, "C parent")
    return tuple(out)


def stirling(r):
    # Signed first kind, independent of the dual-number C evaluation.
    coeff = [1]
    for i in range(r):
        coeff = [a-i*b for a, b in zip([0]+coeff, coeff+[0])]
    return coeff


def logs(p):
    # A discrete-log table in (Z/p^3)^x, no truncated-log arithmetic.
    d = {}
    for a in range(1, p):
        u = pow(a, p*p, p**3)
        for i in range(p*p):
            d[u] = i
            u = u*(1+p) % p**3
    check(len(d) == (p-1)*p*p, "log table")
    return d


def raw_parent(b, p, rows, s, eta, ia):
    # All p^2 parents, no pairing. Explicit relabeling, no C convolution.
    m = p*p
    mass = (ia**2*s(b, m)-ia**3*s(b, p)) % m
    y = eta[b]
    moment = 0
    for g in walk(b, m):
        row = rows[coset(g)]
        change = relative(g, row.v)
        moment += sum(t*row.values[index(t, change, p)] for t in range(1, p))
    beta = p*ia**3*pow(b, -1, p)*moment
    return [mass] + [(pow(y, k, m)*mass + k*pow(y, k-1, p)*beta) % m for k in range(1, p)]


def direct(p, s, eta, ia):
    # Enumerate all units in the depth-three layer with the original measure.
    m = p*p
    data = {b: [0]*p for b in range(1, m) if b%p}
    for a in range(1, p**3):
        if a%p:
            mu = (ia**3*s(a, p**3)-ia**4*s(a, m))*pow(2, -1, m) % m
            for r in range(p):
                data[a%m][r] += comb(eta[a], r)*mu
    return {b: [v % m for v in values] for b, values in data.items()}


def audit(lib, p, symbols, parents, table):
    s = lambda x, y: symbols[key(x, y)]
    m, a = p*p, AP[p]
    rows = build_rows(lib, p, s)
    for tag, row in sorted(rows.items()):
        table.append([p, *tag, *row.v, row.edge, row.total, row.first,
                      " ".join(map(str, row.values)), " ".join(map(str, row.h))])
    # Lift X^2-aX+p by direct search, independently of C and the regulator.
    alpha, = [i for i in range(a%p, m, p) if (i*i-a*i+p)%m == 0]
    ia = pow(alpha, -1, m)
    eta = logs(p)
    layer = direct(p, s, eta, ia)
    moments = [0]*p
    totals = [0]*p
    constant = linear = wrong = 0
    nonzero = 0
    for b, children in layer.items():
        raw = raw_parent(b, p, rows, s, eta, ia)
        for k in range(p):
            moments[k] += raw[k]
        packet = connected_path(lib, p, rows, b)
        check(packet[:2] == (s(b, m), s(b, p)), ("walk", p, b))
        check(packet[2] == sum(t*s(b+t*m, p**3) for t in range(p))%p, "packet moment")
        check(raw[0] == 2*children[0]%m, "measure additivity")
        shifted = (packet[0], packet[1], (packet[2]-(a*packet[0]-packet[1]))%p)
        negative = (packet[0], packet[1], -packet[2]%p)
        if 2*b < m:
            totals[0] += raw[0]
        for r in range(1, p):
            c, l, y = paired(lib, p, r, b, packet)
            check(y == eta[b] and (c+l)%m == children[r], ("depth three", p, b, r))
            for rep, arg in ((b+m, shifted), (-b, negative)):
                c1, l1, y1 = paired(lib, p, r, rep, arg)
                check(y1 == eta[rep % p**3] and (c1+l1)%m == children[r], "representative")
            coeff = stirling(r)
            cv = sum(u*v for u, v in zip(coeff, raw))*pow(2*factorial(r), -1, m) % m
            check(cv == children[r], ("parent raw", p, b, r))
            if 2*b < m:
                totals[r] += 2*(c+l)
            if r == 4:
                parents.append([p, b, y, *packet, c, l, cv, children[4], *raw[:5]])
                nonzero += int(l != 0)
                if 2*b < m:
                    constant += 2*c
                    linear += 2*l
                    wrong += 2*(c+paired(lib, p, 3, b, packet)[1])
    moments = [v%m for v in moments]
    via_rows = [v%m for v in totals]
    via_raw = [sum(u*v for u, v in zip(stirling(r), moments))*pow(2*factorial(r), -1, m)%m
               for r in range(p)]
    via_direct = [sum(x[r] for x in layer.values())%m for r in range(p)]
    check(via_rows == via_raw == via_direct, "conversion")
    check(not any(moments[:4]) and not any(via_direct[:4]), "lower coefficients")
    return dict(p=p, ap=a, alpha_mod_p2=alpha, depth3_units=len(eta), parents=len(layer),
                pairs=len(layer)//2, hecke_rows=len(rows), nonaffine_replays=len(rows),
                rank4_nonzero_corrections=nonzero, parent_weight_checks=(p-1)*len(layer),
                M=moments, paired=via_rows, raw=via_raw, direct=via_direct,
                c4_constant=constant%m, c4_linear=linear%m, cubic_derivative_control=wrong%m)


def csv_data(header, rows):
    f = io.StringIO()
    w = csv.writer(f, lineterminator="\n")
    w.writerow(header.split())
    w.writerows(rows)
    return f.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    ap.add_argument("--cc", default=os.environ.get("BSD_CC", "clang"))
    ap.add_argument("--write", action="store_true", help="replace the generated receipts")
    args = ap.parse_args()
    parents, rows = [], []
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        lib = compile_kernel(args.cc, tmp)
        try:
            symbols, stats, digest = extract(args.gp, lib)
            audits = [audit(lib, p, symbols, parents, rows) for p in PRIMES]
        finally:
            if os.name == "nt":
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
    # Only now read the arithmetic predictions.
    with (HERE/"regulator.csv").open(encoding="ascii") as f:
        regs = {int(x["p"]): x for x in csv.DictReader(f)}
    for item in audits:
        p = item["p"]
        row = regs[p]
        item["bsd_product"] = int(row["product_mod_p2"])
        item["vR"] = int(row["vR"])
        check(int(row["alpha_mod_p2"]) == item["alpha_mod_p2"], "unit root")
        check(item["bsd_product"] == item["paired"][4], ("BSD comparison", item))
        print(p, "M0..4", item["M"][:5], "c4", item["paired"][4],
              "constant,linear", item["c4_constant"], item["c4_linear"],
              "wrong derivative", item["cubic_derivative_control"], "rows", item["hecke_rows"])
    controls = subprocess.run([args.gp, "-q", "-f", "-s", "128M", "controls.gp"], cwd=HERE,
                              input="", text=True, capture_output=True, timeout=80, check=True)
    check(not controls.stderr and controls.stdout.endswith("DONE\n"), controls.stderr)
    for line in controls.stdout.splitlines():
        if "/" in line:
            frac, z1, _ = line.split("  ", 2)
            a, m = map(int, frac.split("/"))
            check(round(float(z1.replace(" ", ""))) == symbols[key(a, m)], line)
    result = dict(curve="234446a1", terms=MAX_TERMS, an_sha256_le_i32=digest,
                  finite_symbols=len(symbols)-1, denominators=len(stats),
                  max_residual_bound_trillionths=max(x[-1] for x in stats), audits=audits)
    outputs = {
        "audit.json": json.dumps(result, indent=2)+"\n",
        "controls.txt": controls.stdout,
        "symbols.csv": csv_data("a m s", ((a, m, v) for (a, m), v in sorted(symbols.items()) if m)),
        "rounding.csv": csv_data("m Q terms count residual_ceiling_trillionths", stats),
        "rows.csv": csv_data("p mod2 mod117223 a b c d edge total first B H", rows),
        "parents.csv": csv_data("p b eta s2 s1 S constant linear raw_c4 direct_c4 M0 M1 M2 M3 M4", parents),
    }
    for name, value in outputs.items():
        if args.write:
            (HERE/name).write_text(value, encoding="ascii", newline="\n")
        else:
            check((HERE/name).read_text(encoding="ascii") == value, "receipt mismatch "+name)
    print("Checked", len(parents), "parents and", len(rows), "Hecke rows.")


if __name__ == "__main__":
    main()
