"""Evaluate all selected 389a1 cusps with exact Manin edges and different log periods."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
sys.path.insert(0, str(DATA / "prime16231"))
from finite_layer import compile_native

N = 389


def edge_table():
    receipt = json.loads((DATA / "mt_converse_audit/analytic_receipt.json").read_bytes())
    archived = json.loads((DATA / "prime16231/manin_table.json").read_bytes())
    edges = archived["numerators"]
    assert archived["model"] == [0, 1, 1, -2, 0] and archived["common_denominator"] == 1
    assert archived["plus_component_period"] and archived["level"] == N and edges[N] == 0
    assert sha256(bytes(x+128 for x in edges)).hexdigest() == receipt["edge_sha256_offset_128"]
    assert receipt["max_normalized_integral_interval_width_billionths"] == 8155
    assert all(edges[t] == edges[-t % N] for t in range(N))
    inv = [0] + [pow(t, -1, N) for t in range(1, N)]
    table = (ct.c_int8*(N*N))(*(edges[u*inv[l] % N] if l else edges[N]
                               for l in range(N) for u in range(N)))
    return table


def signed_pair(lo, hi):
    unsigned = lo + (hi << 64)
    return unsigned - (1 << 128) if unsigned >= (1 << 127) else unsigned


def compute(row, table, kernel, pool, workers):
    q, r, g = (row[k] for k in ("q", "r", "g"))
    half = (r-1)//2
    inverse_g = pow(g, -1, r)
    assert r < 2**31 and half % (q*q) == 0 and pow(g, half, r) == r-1
    # At most twice the denominator bitlength in each Euclidean path.
    symbol_bound = 2*r.bit_length()*max(map(abs, table))
    assert symbol_bound*r < 2**63 and symbol_bound*r*comb(r, 2) < 2**127
    cuts = [half*i//workers for i in range(workers+1)]

    def piece(first, stop):
        bins = (ct.c_int64*q)()
        words = (ct.c_uint64*12)()
        next_u = kernel(q,r,inverse_g,pow(inverse_g,first,r),first,stop,table,bins,words)
        assert next_u == pow(inverse_g,stop,r)
        return list(bins) + [signed_pair(words[2*j], words[2*j+1]) for j in range(6)]

    totals = list(map(sum, zip(*pool.map(piece, cuts[:-1], cuts[1:]))))
    bins = totals[:q]
    linear, quadratic, even_linear, even_quadratic, opposite, even_opposite = totals[q:]
    lift = sum(b*comb((-j)%q,2) for j,b in enumerate(bins))
    assert sum(bins) == 0 and sum(b*((-j)%q) for j,b in enumerate(bins)) % q == 0
    assert linear % q == even_linear % q == 0
    assert lift % q == quadratic % q == even_quadratic % q == opposite % q == even_opposite % q
    return dict(q=q, r=r, g=g, bins=bins, h=lift%q, lift_order_q=lift,
                full_linear=linear, full_quadratic=quadratic, even_linear=even_linear,
                even_quadratic=even_quadratic, full_quadratic_inverse_root=opposite,
                even_quadratic_inverse_root=even_opposite)


def check_direct(row, table):
    """Forward continued fractions over every unit, with positive exponents in both orders."""
    q, r, g = (row[k] for k in ("q","r","g"))
    values = [0]*6
    bins = [0]*q
    a = 1
    for j in range(r-1):
        x, y, previous, current = r, a, 0, 1
        symbol = 0
        while y:
            quotient, rem = divmod(x,y)
            following = previous + quotient*current
            symbol += table[(current % N)*N+following%N]
            previous, current, x, y = current, following, y, rem
        bins[j%q] += symbol
        full, even = (-j)%(r-1), (-j)%((r-1)//2)
        weights = [full, comb(full,2), even, comb(even,2), comb(j,2), comb(j%((r-1)//2),2)]
        values = [v+symbol*w for v,w in zip(values,weights)]
        a = a*g%r
    keys = ["full_linear", "full_quadratic", "even_linear", "even_quadratic",
            "full_quadratic_inverse_root", "even_quadratic_inverse_root"]
    assert a == 1 and bins == row["bins"] and values == [row[k] for k in keys]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.workers <= 32:
        parser.error("Enable assertions and choose 1..32 workers")
    table = edge_table()
    audit = json.loads((DATA / "mt_converse_audit/analytic_receipt.json").read_bytes())
    archived_bins = {(a["q"],a["r"],a["g"]):a["bins"] for a in audit["rows"]}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as build:
        library_path, _, compiler = compile_native(build, str(HERE / "lifts.c"))
        native = ct.CDLL(str(library_path))
        kernel = native.lifts
        kernel.restype = ct.c_uint32
        kernel.argtypes = [ct.c_uint32]*6 + [ct.POINTER(ct.c_int8), ct.POINTER(ct.c_int64),
                                             ct.POINTER(ct.c_uint64)]
        print(compiler, flush=True)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            for q in (5,7,11,13):
                cases = [json.loads(line) for line in (HERE/f"arithmetic-{q}.jsonl").read_text().splitlines()]
                results = []
                for case in cases:
                    row = compute(case,table,kernel,pool,args.workers)
                    key = q,case["r"],case["g"]
                    if key in archived_bins:
                        assert row["bins"] == archived_bins[key]
                    if case["r"] in (13001,38711):
                        check_direct(row,table)
                    results.append(row)
                (HERE/f"moments-{q}.jsonl").write_text(
                    "".join(json.dumps(row,separators=(",", ":"))+"\n" for row in results),encoding="utf8")
                matches = sum(row["h"] == -2*case["w"]**2%q for row,case in zip(results,cases))
                print(f"q={q}: {matches}/{len(results)} equalities", flush=True)


if __name__ == "__main__":
    main()
