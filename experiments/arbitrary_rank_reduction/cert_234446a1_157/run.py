"""Rebuild and compare the rank-four exceptional-prime certificate."""
import argparse
from contextlib import contextmanager
import csv
from ctypes import CDLL, POINTER, c_int, c_longlong, c_ulonglong
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from manin import HERE, L, W, build, check, compare, digest, symbols, walk
from audit import coset, csv_data, index, relative, stirling

P = 157
PTR = POINTER(c_int)


@contextmanager
def fast_kernel(cc):
    with tempfile.TemporaryDirectory(dir=HERE) as folder:
        dll = Path(folder) / ("fast.dll" if os.name == "nt" else "fast.so")
        flags = ["-shared", "-O3", "-Wall", "-Wextra", "-Werror"]
        if os.name == "nt":
            flags += ["--target=x86_64-w64-windows-gnu", "-ffreestanding", "-nostdlib",
                      "-fuse-ld=lld", "-Wl,--entry,rankfour_entry"]
        else:
            flags += ["-fPIC"]
        subprocess.run([cc, *flags, str(HERE/"fast.c"), "-o", str(dll)], timeout=30, check=True)
        lib = CDLL(str(dll))
        try:
            lib.fold.argtypes = [PTR, c_int, c_int, c_ulonglong, POINTER(c_longlong)]
            lib.weighted.argtypes = [c_int, PTR, c_int, c_int, PTR]+[c_int]*4
            lib.parent.argtypes = [c_int]*8+[PTR]
            lib.cusp.argtypes = [c_int]*2+[PTR]*2
            lib.hecke.argtypes = [c_int]*5+[PTR]*5
            lib.layer.argtypes = [c_int]*2+[PTR]*4
            lib.relabel.argtypes = [c_int, PTR, PTR]+[c_int]*4
            yield lib
        finally:
            if os.name == "nt":
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)


def ptr(a):
    check(a.dtype == np.int32 and a.flags.c_contiguous, "C int buffer")
    return a.ctypes.data_as(PTR)


def inverses(q):
    return np.array([0]+[pow(j, -1, q) for j in range(1, q)], dtype=np.int32)


def log_table(p):
    m = p*p
    table = np.full(m, -1, dtype=np.int32)
    u, step = 1, pow(1+p, p-1, p*m)
    for i in range(m):
        check(u % p == 1 and table[u//p] < 0, "log bijection")
        table[u//p] = i
        u = u*step % (p*m)
    check(u == 1, "log period")
    return table


def integrate(lib, tables, manin, p, ap, parents):
    m = p*p
    alpha, = [i for i in range(ap%p, m, p) if (i*i-ap*i+p) % m == 0]
    ia = pow(alpha, -1, m)
    logs = log_table(p)
    direct = np.zeros((m, 9), dtype=np.int32)
    check(lib.layer(p, ia, *tables, ptr(logs), ptr(direct)), "direct sum")
    ip = ptr(np.tile(inverses(p), 2))
    rows, rowhash = {}, sha256()
    pairs, affine, nonaffine = 0, 0, 0
    constant = correction = wrong = dropped_bad = wrong_bad = 0
    d4 = lambda y: 4*y**3-18*y**2+22*y-6
    diff = lambda y: d4(y)-4*(3*y**2-6*y+2)
    roots = [[y for y in range(p) if f(y)%p == 0] for f in (d4, diff)]
    zero_first = different = 0
    moments = [0]*5
    out = (c_int*3)()
    inv48 = pow(48, -1, m)
    for b in range(1, m):
        if not b % p:
            continue
        paired = 2*b < m
        s2 = s1 = first = conv = 0
        for g in walk(b, m):
            tag = coset(g)
            if tag not in rows:
                edge = int(manin[tag])
                row, h = (c_int*(p+1))(), (c_int*p)()
                total = lib.hecke(p, *g, *tables, ip, row, h)
                check(total == ap*edge == sum(row), ("Hecke", p, g))
                j = sum(t*row[t] for t in range(p)) % p
                rows[tag] = g, edge, row, total, j, h
                rowhash.update(np.array([*tag, *g, edge, *row, *h], dtype="<i4").tobytes())
            v, edge, row, total, j, h = rows[tag]
            change = tuple(e%p for e in relative(g, v))
            s2 += edge
            s1 += row[index(p, change, p)]
            u = lib.relabel(p, row, ip, *change)
            first += u
            if paired:
                w = lib.weighted(p, row, total, j, h, *change)
                check(w == u, ("row permutation", p, g))
                conv += w
                if change[2]:
                    nonaffine += 1
                else:
                    affine += 1
        first %= p
        s2d, s1d, fd, c4d, *raw_d = direct[b].tolist()
        check((s2, s1, first) == (s2d, s1d, fd), ("direct symbols", p, b))
        # Raw moments in connected units, including both signs individually.
        y = int(logs[pow(b, p-1, p*m)//p])
        mass = (ia**2*s2-ia**3*s1) % m
        beta = p*((ia**3*pow(b, -1, p)*first) % p)
        raw = [mass]+[(y**k*mass+k*y**(k-1)*beta) % m for k in range(1, 5)]
        check(raw == raw_d == direct[m-b, 4:].tolist(), ("raw moments", p, b))
        cv = (raw[4]-6*raw[3]+11*raw[2]-6*raw[1])*inv48 % m
        check(cv == c4d == direct[m-b, 3], ("binomial and sign", p, b))
        moments = [(x+v) % m for x, v in zip(moments, raw)]
        if paired:
            pairs += 1
            check(lib.parent(p, 4, b, ap, 2, s2, s1, conv%p, out), "C parent")
            c, l, yp = out
            check(yp == y and (c+l)%m == cv, ("paired", p, b))
            constant += 2*c
            correction += 2*l
            check(lib.parent(p, 3, b, ap, 2, s2, s1, conv%p, out), "control")
            wrong += 2*(c+out[1])
            dropped_bad += int(l != 0)
            wrong_bad += int(out[1] != l)
            zero_first += int(first == 0)
            different += int((l != 0) != (out[1] != l))
            check((l == 0) == (not first or y%p in roots[0]), "quartic roots")
            check((out[1] == l) == (not first or y%p in roots[1]), "difference roots")
            if p == P:
                parents.append([b, y, s2, s1, first, c, l, cv, c4d, *raw])
    raw4 = sum(k*x for k, x in zip(stirling(4), moments))*inv48 % m
    direct4 = int(direct[:, 3].sum(dtype=np.int64)) % m
    paired4 = (constant+correction) % m
    check(raw4 == paired4 == direct4 and 2*pairs == m-p, "totals")
    check(not any(moments[:4]), ("lower moments", p, moments))
    return dict(p=p, ap=ap, alpha_mod_p2=alpha, depth3_units=m*(p-1), parents=m-p,
                pairs=pairs, rows=len(rows), affine_edges=affine, nonaffine_edges=nonaffine,
                row_sha256=rowhash.hexdigest(), direct_sha256=digest(direct),
                M_mod_p2=moments, constant=constant%m, correction=correction%m,
                paired=paired4, raw=raw4, direct=direct4, cubic_control=wrong%m,
                pairs_failing_constant=dropped_bad, pairs_failing_cubic=wrong_bad,
                roots_quartic_and_difference=roots, zero_S_pairs=zero_first,
                control_symmetric_difference=different)


def compute(cc, gp):
    parents = []
    with fast_kernel(cc) as lib:
        manin, info, stats = build(lib, gp)
        tables = ptr(manin), ptr(inverses(L))
        info["old_cusps_reproduced"] = compare(lib, tables)
        print("Manin", info, flush=True)
        controls = []
        for p, ap in symbols.AP.items():
            controls.append(integrate(lib, tables, manin, p, ap, parents))
            print(p, controls[-1]["M_mod_p2"], controls[-1]["paired"], flush=True)
        audit = integrate(lib, tables, manin, P, 9, parents)
        print(audit, flush=True)
    return info, stats, controls, audit, parents


def arithmetic(gp, audit):
    # Run the height and Frob checks only after the coefficient is fixed.
    import regulator_saturation as sat
    p, m = P, P**2
    with (HERE.parent/"regulator.csv").open(encoding="ascii") as f:
        old, = [x for x in csv.DictReader(f) if int(x["p"]) == p]
    with (HERE.parent/"regulator_saturation.csv").open(encoding="ascii") as f:
        index_det = sat.verify(f)[p]
    receipt = subprocess.run([gp, "-q", "-f", "-s", "128M", "arithmetic.gp"], cwd=HERE,
                             input="", text=True, capture_output=True, timeout=75, check=True)
    text = receipt.stdout
    check(not receipt.stderr and text.endswith("PASS\n"), receipt.stderr)
    check(f"det(reductions) mod 157 = {index_det}\n" in text, "index determinant")
    alpha = audit["alpha_mod_p2"]
    eps = (1-pow(alpha, -1, m))**2 % m
    R = (int(old["Runit_mod_p3"])*p**int(old["vR"])) % m
    product = 2*eps*R % m
    check(f"[alpha,epsilon,R_gamma,2*epsilon*R_gamma] mod p^2 = {[alpha, eps, R, product]}\n"
          in text, "GP regulator replay")
    check((alpha, eps, product) == tuple(int(old[k]) for k in
          ("alpha_mod_p2", "eps_mod_p2", "product_mod_p2")), "scan")
    c4 = audit["paired"]
    check(all(v % p == 0 and v % m != 0 for v in (R, c4, product)), "valuations")
    ratio = (c4//p)*pow(product//p, -1, p) % p
    check(ratio == 1 and c4 == product, "leading unit")
    a = p+1-sat.order(p)
    check(a == audit["ap"] == int(old["ap"]) and a % p not in (0, 1), "ordinary")
    ell = int(old["witness_ell"])
    trace = ell+1-sat.order(ell)
    delta = trace**2-4*ell
    check(ell == 11 and pow(delta, (p-1)//2, p) == p-1, "irreducible Frobenius")
    return text, dict(model=[1, -1, 0, -79, 289], basis=sat.POINTS, conductor=234446,
                      minimal_discriminant=468892, tamagawa=[2, 1], torsion=1,
                      ordinary=True, nonanomalous=True, cardinality=p+1-a,
                      reduction_det_mod_p=index_det, frobenius=[ell, trace, delta],
                      multiplicative_prime=117223, v_discriminant_at_117223=1,
                      surjective_mod_p=True, epsilon_mod_p2=eps, R_gamma_mod_p2=R,
                      v_R_gamma=1, v_c4=1, product_mod_p2=product, c4_over_p_mod_p=c4//p,
                      product_over_p_mod_p=product//p, ratio_mod_p=ratio,
                      rank=4, analytic_T_order=4, algebraic_T_order=4,
                      sha_primary_order_upper_bound=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    parser.add_argument("--cc", default=os.environ.get("BSD_CC", "clang"))
    parser.add_argument("--write", action="store_true", help="replace generated receipts")
    args = parser.parse_args()
    info, stats, controls, audit, parents = compute(args.cc, args.gp)
    earlier = json.loads((HERE.parent/"audit.json").read_text(encoding="ascii"))
    check(info["ellan_sha256"] == earlier["an_sha256_le_i32"], "Fourier coefficients")
    for new, old in zip(controls, earlier["audits"], strict=True):
        for k, v in (("p", old["p"]), ("rows", old["hecke_rows"]), ("M_mod_p2", old["M"][:5]),
                     ("paired", old["paired"][4]), ("constant", old["c4_constant"]),
                     ("correction", old["c4_linear"]), ("cubic_control", old["cubic_derivative_control"])):
            check(new[k] == v, ("benchmark", k, v))
    gp_text, arith = arithmetic(args.gp, audit)
    result = dict(curve="234446a1", base="b5f581caae3910a8f2873854c408a3f94b3926b1",
                  gamma=1+P, modulus=P**2, components=2,
                  normalization="connected M_j, full-period c4, R_gamma = Reg_p / log_p(gamma)^4",
                  symbols=info, coefficient=audit, arithmetic=arith, controls=controls,
                  conclusion="Sha(234446a1/Q)[157^infinity] = 0 by the ordinary upper bound",
                  justification="See README.md and hypotheses.md")
    outputs = {"certificate.json": json.dumps(result, indent=2)+"\n",
               "parents.csv": csv_data("b eta s2 s1 S constant linear raw_c4 direct_c4 M0 M1 M2 M3 M4",
                                       parents),
               "rounding.csv": csv_data("m Q terms count residual_ceiling_trillionths", stats),
               "arithmetic.txt": gp_text}
    for name, body in outputs.items():
        if args.write:
            (HERE/name).write_text(body, encoding="ascii", newline="\n")
        else:
            check((HERE/name).read_text(encoding="ascii") == body, "receipt mismatch "+name)
    print("R_gamma =", arith["R_gamma_mod_p2"], "product =", arith["product_mod_p2"],
          "ratio mod 157 =", arith["ratio_mod_p"], "PASS")


if __name__ == "__main__":
    main()
