"""Independent scalar cross-check using real paired edges and Euclidean paths.

The archived path for denominator n and y gives the symbol at +/-y^{-1}/n.
As inversion negates each local log, four factors preserve the residue. We
sum over 1 <= y <= n//2, counting each unit sign pair exactly once.
"""
from array import array
import hashlib
import json
from math import prod
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
LEVEL = 53295337


def primitive_root(p):
    return next(g for g in range(2,p) if len({pow(g,i,p) for i in range(p-1)}) == p-1)


def paired_path(n, y, edge, inv):
    symbol = 0
    while y:
        symbol += edge[n*inv[y % LEVEL] % LEVEL]
        n, y = y, n % y
    return symbol


def verify_orientation(edge, inv):
    n = 27
    numerators = [pow(4, j, n) for j in range(9)]
    path_at_inverse = [paired_path(n, pow(a, -1, n), edge, inv) for a in numerators]
    path_at_numerator = [paired_path(n, a, edge, inv) for a in numerators]
    source = HERE.parent / "lower_bound/signed.json"
    fourier = json.loads(source.read_bytes())["doubled_symbols"]
    assert path_at_inverse == fourier and path_at_numerator != fourier
    assert path_at_numerator == [fourier[-j % 9] for j in range(9)]
    return dict(conductor=n, numerators=numerators, direct_fourier_source="../lower_bound/signed.json",
                direct_fourier_symbols=fourier, path_with_inverse_numerators=path_at_inverse,
                path_with_numerators=path_at_numerator,
                distinguishing_indices=[j for j in range(9) if path_at_numerator[j] != fourier[j]])


def verify(primes, edge, inv):
    n = prod(primes)
    gs = [primitive_root(p) for p in primes]
    # Chosen representatives 0,1,2; log(0) contributes zero by omission of nonunits.
    tables = [[0]*p for p in primes]
    for p, g, table in zip(primes, gs, tables):
        for k in range(p-1):
            table[pow(g,k,p)] = k % 3
    weighted = 0
    terms = 0
    for y in range(1,n//2+1):
        w = prod(log[y%p] for p,log in zip(primes,tables))
        if not w:
            continue
        digit = paired_path(n, y, edge, inv)
        terms += 1
        weighted += w*digit
    assert terms == prod(2*(p-1)//3 for p in primes)//2
    return dict(auxiliaries=primes,conductor=n,least_positive_primitive_roots=gs,
                contributing_sign_pairs=terms,weighted_integer_in_inverse_log_representatives=weighted,
                digit_mod_3=weighted%3)


def main():
    assert __debug__ and sys.byteorder == "little"
    edge = array("b")
    with (CACHE/"paired_edges.i8").open("rb") as f:
        edge.fromfile(f,LEVEL)
    inv = array("I")
    assert inv.itemsize == 4
    with (CACHE/"inverses.u32").open("rb") as f:
        inv.fromfile(f,LEVEL)
    reference = json.loads((HERE/"receipt.json").read_bytes())
    assert hashlib.sha256(edge).hexdigest() == reference["paired_edge_sha256"]
    assert hashlib.sha256(inv).hexdigest() == reference["inverse_sha256"]
    orientation = verify_orientation(edge, inv)
    (HERE/"orientation27.json").write_text(json.dumps(orientation,indent=2)+"\n",encoding="utf-8")
    rows = []
    for ps in [(13,31,37,43),(13,19,31,37)]:
        started = monotonic()
        row = verify(ps, edge, inv)
        row["seconds"] = round(monotonic()-started,3)
        assert row["seconds"] < 85
        rows.append(row)
        (HERE/"scalar_crosscheck.json").write_text(json.dumps(rows,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
