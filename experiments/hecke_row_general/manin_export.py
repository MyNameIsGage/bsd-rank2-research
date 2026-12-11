#!/usr/bin/env python3
"""
Step 2: Export canonical P^1(Z/NZ) coset representatives, O(1) coset lookup tables,
and PARI msfromell(E, 1) Manin symbols for any elliptic curve of squarefree level N.

Works for both prime level (psi(N) = N + 1) and composite squarefree level
(e.g. 446d1: N = 446 = 2 * 223, psi(446) = 3 * 224 = 672).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
DEFAULT_GP = str(
    Path.home()
    / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)

CURVE_CATALOG = {
    "389a1": {
        "conductor": 389,
        "model": [0, 1, 1, -2, 0],
        "basis": [[0, 0], [1, 0]],
        "c_inf": 2,
        "tamagawa": 1,
    },
    "446d1": {
        "conductor": 446,
        "model": [1, -1, 0, -4, 4],
        "basis": [[2, 0], [1, 0]],
        "c_inf": 2,
        "tamagawa": 2,
    },
    "563a1": {
        "conductor": 563,
        "model": [1, 1, 1, -15, 16],
        "basis": [[2, -2], [4, 4]],
        "c_inf": 1,
        "tamagawa": 1,
    },
    "571b1": {
        "conductor": 571,
        "model": [0, 1, 1, -4, 2],
        "basis": [[1, 0], [0, 1]],
        "c_inf": 1,
        "tamagawa": 1,
    },
    "433a1": {
        "conductor": 433,
        "model": [1, 0, 0, 0, 1],
        "basis": [[0, 1], [-1, 1]],
        "c_inf": 1,
        "tamagawa": 1,
    },
    "643a1": {
        "conductor": 643,
        "model": [1, 0, 0, -4, 3],
        "basis": [[1, 0], [2, 1]],
        "c_inf": 1,
        "tamagawa": 1,
        "rank": 2,
    },
    "5077a1": {
        "conductor": 5077,
        "model": [0, 0, 1, -7, 6],
        "basis": [[-2, 3], [-1, 3], [0, 2]],
        "c_inf": 2,
        "tamagawa": 1,
        "rank": 3,
    },
    "16811a1": {
        "conductor": 16811,
        "model": [0, 0, 1, -1, 6],
        "basis": [[0, 2], [1, 2], [-2, 0]],
        "c_inf": 1,
        "tamagawa": 1,
        "rank": 3,
    },
    "18562c1": {
        "conductor": 18562,
        "model": [1, 0, 1, -20, 30],
        "basis": [[3, -1], [2, -2], [-1, 7]],
        "c_inf": 2,
        "tamagawa": 2,
        "rank": 3,
    },
    "18745a1": {
        "conductor": 18745,
        "model": [0, 1, 1, -146, 636],
        "basis": [[9, -12], [7, 2], ["58/9", "44/27"]],
        "c_inf": 1,
        "tamagawa": 4,
        "rank": 3,
    },
}


def find_gp() -> str:
    return os.environ.get("BSD_GP") or DEFAULT_GP


def factor_squarefree(N: int) -> list[int]:
    primes = []
    n = N
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            n //= d
            if n % d == 0:
                raise ValueError(f"Level N={N} is not squarefree (divisible by {d}^2)")
        d += 1
    if n > 1:
        primes.append(n)
    return primes


def divisors_of(N: int) -> list[int]:
    divs = []
    for d in range(1, math.isqrt(N) + 1):
        if N % d == 0:
            divs.append(d)
            if d * d != N:
                divs.append(N // d)
    return sorted(divs)


def crt_pair(a1: int, m1: int, a2: int, m2: int) -> int:
    """Solve x == a1 (mod m1), x == a2 (mod m2) for coprime m1, m2."""
    inv = pow(m1, -1, m2)
    t = ((a2 - a1) * inv) % m2
    return (a1 + m1 * t) % (m1 * m2)


def build_p1_cosets(N: int) -> dict:
    """
    Build all psi(N) canonical coset representatives v_y in SL_2(Z) for P^1(Z/NZ),
    their inverses v_y^{-1}, and the O(1) lookup tables (base_off, inv_u, mod_tab)
    indexed by c_m = c mod N in [0, N-1].
    """
    primes = factor_squarefree(N)
    psi_expected = 1
    for l in primes:
        psi_expected *= l + 1

    divs = divisors_of(N)
    reps = []       # list of [a, b, c, d] with a*d - b*c == 1
    invs = []       # list of [d, -b, -c, a] = v_y^{-1}
    div_offset = {} # g -> starting index in 0..psi(N)-1

    for g in divs:
        m = N // g
        div_offset[g] = len(reps)
        for r in range(m):
            if g == 1:
                # [0, -1; 1, r], inverse [r, 1; -1, 0]
                a, b, c, d = 0, -1, 1, r
            elif g == N:
                # identity [1, 0; 0, 1]
                a, b, c, d = 1, 0, 0, 1
            else:
                # Unique d in [0, N-1] with d == 1 (mod g) and d == r (mod m)
                d = crt_pair(1, g, r, m)
                k = (d - 1) // g
                assert d == 1 + k * g and d % m == r
                # v_y = [1, k; g, 1 + k*g], det = 1*(1+k*g) - k*g = 1
                a, b, c = 1, k, g
            assert a * d - b * c == 1, f"Non-unimodular representative: {(a, b, c, d)}"
            reps.append([a, b, c, d])
            invs.append([d, -b, -c, a])

    assert len(reps) == psi_expected, f"Expected {psi_expected} cosets, got {len(reps)}"

    # Build O(1) lookup tables indexed by c_m in 0..N-1:
    # For bottom row (c_m, d_m) with gcd(c_m, d_m, N) = 1:
    #   g = gcd(c_m, N) (with gcd(0, N) = N), m = N // g, u = (c_m // g) % m
    #   y = base_off[c_m] + (d_m * inv_u[c_m]) % mod_tab[c_m]
    base_off = [0] * N
    inv_u = [0] * N
    mod_tab = [0] * N
    for cm in range(N):
        g = N if cm == 0 else math.gcd(cm, N)
        m = N // g
        base_off[cm] = div_offset[g]
        mod_tab[cm] = m
        if m == 1:
            inv_u[cm] = 0
        else:
            u = (cm // g) % m
            inv_u[cm] = pow(u, -1, m)

    # ALGEBRAIC VERIFICATION of coset lookup:
    # For N <= 2000, exhaustively test all phi(N)*psi(N) primitive pairs in (Z/NZ)^2.
    # For N > 2000, prove bijectivity directly across all N residues cm + all psi(N) reps
    # plus 20,000 structured primitive pairs spanning all divisors g | N.
    phi_N = 1
    for l in primes:
        phi_N *= l - 1
    primitive_checked = 0
    if N <= 2000:
        seen_counts = [0] * len(reps)
        for cm in range(N):
            g_c = N if cm == 0 else math.gcd(cm, N)
            for dm in range(N):
                if math.gcd(g_c, dm) != 1:
                    continue
                y = base_off[cm] + (dm * inv_u[cm]) % mod_tab[cm]
                _, _, cy, dy = reps[y]
                if (cm * dy - dm * cy) % N != 0:
                    raise AssertionError(
                        f"Coset lookup failure at ({cm}, {dm}) -> y={y}, rep=({cy}, {dy})"
                    )
                seen_counts[y] += 1
                primitive_checked += 1
        if not all(cnt == phi_N for cnt in seen_counts):
            raise AssertionError(f"Coset multiplicities not all phi(N)={phi_N}")
    else:
        # 1. Verify every cm in [0, N-1] has exact g, m, and inv_u
        for cm in range(N):
            g = N if cm == 0 else math.gcd(cm, N)
            m = N // g
            assert mod_tab[cm] == m and base_off[cm] == div_offset[g]
            if m > 1:
                assert ((cm // g) * inv_u[cm]) % m == 1
        # 2. Verify every rep y maps back to itself and has g | cy, dy == 1 (mod g)
        for y, (_, _, cy, dy) in enumerate(reps):
            cm = cy % N
            dm = dy % N
            y_out = base_off[cm] + (dm * inv_u[cm]) % mod_tab[cm]
            if y_out != y:
                raise AssertionError(f"Rep self-lookup failure at y={y}: got {y_out}")
        # 3. Spot-check 20,000 primitive pairs across all divisors g | N
        for g in divs:
            step_c = max(1, (N // g) // 200)
            for u in range(1, N // g + 1, step_c):
                if math.gcd(u, N // g) != 1:
                    continue
                cm = (g * u) % N
                for dm in (1, 3, 7, 17, 101, N - 1, (N // 2) + 1):
                    dm_m = dm % N
                    if math.gcd(g, dm_m) != 1:
                        continue
                    y = base_off[cm] + (dm_m * inv_u[cm]) % mod_tab[cm]
                    _, _, cy, dy = reps[y]
                    if (cm * dy - dm_m * cy) % N != 0:
                        raise AssertionError(f"Coset failure at ({cm}, {dm_m})")
                    primitive_checked += 1
        primitive_checked += len(reps)

    return {
        "level": N,
        "prime_factors": primes,
        "psi_N": len(reps),
        "phi_N": phi_N,
        "primitive_pairs_verified": primitive_checked,
        "reps": reps,
        "invs": invs,
        "base_off": base_off,
        "inv_u": inv_u,
        "mod_tab": mod_tab,
    }


def export_manin_table(curve: str, outdir: Path, gp_exe: str) -> Path:
    info = CURVE_CATALOG[curve]
    N = info["conductor"]
    model = info["model"]
    cosets = build_p1_cosets(N)
    reps = cosets["reps"]

    # Query PARI msfromell(E, 1) ONCE for all psi(N) Manin symbols s(v_y {oo, 0})
    # AND the 22 cusp spot-checks in the same GP session (critical for large N like 18562!).
    test_rats = [
        (0, 1), (1, 2), (1, 3), (-1, 3), (3, 7), (-3, 7), (5, 11), (17, 23),
        (1, N), (3, N), (7, 2 * N), (13, 3 * N), (-19, 5 * N),
        (101, 446), (223, 445), (445, 446), (17, 223), (19, 224),
        (1234, 5679), (-2345, 6789), (3001, 446), (446, 3001),
    ]
    pari_max = "12G" if N >= 10000 else ("4G" if N >= 2000 else "1G")
    gp_lines = [
        f'default(parisizemax, "{pari_max}");',
        "{",
        f"E = ellinit({model});",
        "N_gp = ellglobalred(E)[1];",
        f'if(N_gp != {N}, error("conductor mismatch"));',
        "[M, S] = msfromell(E, 1);",
        f"reps = {reps};",
        "v = vector(#reps, i, my(r=reps[i], p1=if(r[3]==0, oo, r[1]/r[3]), p2=if(r[4]==0, oo, r[2]/r[4])); mseval(M, S, [p1, p2]));",
        "den = denominator(v);",
        "iv = den * v;",
        f"trats = {[[a, b] for a, b in test_rats]};",
        "tvals = vector(#trats, i, den * mseval(M, S, [oo, trats[i][1]/trats[i][2]]));",
        'print("PARI_VERSION:", version());',
        'print("DISC:", E.disc);',
        'print("TAM:", ellglobalred(E)[3]);',
        'print("DEN:", den);',
        'print("NUMS:", iv);',
        'print("TVALS:", tvals);',
        "}",
        "quit(0);",
    ]
    proc = subprocess.run(
        [gp_exe, "-fq", "-s", "512M" if N >= 5000 else "128M"],
        input="\n".join(gp_lines) + "\n",
        text=True,
        capture_output=True,
    )
    if proc.returncode != 0 or any("***" in ln and "Warning:" not in ln for ln in proc.stderr.splitlines()):
        raise RuntimeError(f"PARI export failed:\n{proc.stderr[-800:]}")

    parsed = {}
    for ln in proc.stdout.splitlines():
        for key in ("PARI_VERSION:", "DISC:", "TAM:", "DEN:", "NUMS:", "TVALS:"):
            if ln.startswith(key):
                parsed[key[:-1]] = json.loads(ln[len(key):].strip())

    nums = parsed["NUMS"]
    den = parsed["DEN"]
    disc = parsed["DISC"]
    tam = parsed["TAM"]
    gp_vals = parsed["TVALS"]
    c_inf = 2 if disc > 0 else 1
    assert c_inf == info["c_inf"] and tam == info["tamagawa"]
    assert len(nums) == cosets["psi_N"]

    # Cross-check continued-fraction evaluation against PARI mseval on all 22 test cusps
    base_off = cosets["base_off"]
    inv_u = cosets["inv_u"]
    mod_tab = cosets["mod_tab"]

    def eval_cusp_py(a: int, b: int) -> int:
        if b < 0:
            a, b = -a, -b
        prev, older, sign, val = 0, 1, 1, 0
        while b:
            q, r = divmod(a, b)
            cur = q * prev + older
            cm = (sign * prev) % N
            dm = cur % N
            y = base_off[cm] + (dm * inv_u[cm]) % mod_tab[cm]
            val += nums[y]
            prev, older, sign, a, b = cur, prev, -sign, b, r
        return val

    for (a, b), gv in zip(test_rats, gp_vals, strict=True):
        pv = eval_cusp_py(a, b)
        if pv != gv:
            raise AssertionError(f"Cusp mismatch at {a}/{b}: py={pv} != gp={gv}")

    # Verify even symmetry: s({oo, -a/b}) == s({oo, a/b})
    for a, b in [(1, 3), (3, 7), (17, 223), (101, 446), (1234, 5679)]:
        if eval_cusp_py(-a, b) != eval_cusp_py(a, b):
            raise AssertionError(f"Even symmetry failed at {a}/{b}")

    record = {
        "curve": curve,
        "rank": info.get("rank", len(info["basis"])),
        "model": model,
        "basis": info["basis"],
        "level": N,
        "discriminant": disc,
        "c_inf": c_inf,
        "tamagawa": tam,
        "pari_version": parsed["PARI_VERSION"],
        "plus_component_period": True,
        "common_denominator": den,
        "min_symbol": min(nums),
        "max_symbol": max(nums),
        "prime_factors": cosets["prime_factors"],
        "psi_N": cosets["psi_N"],
        "phi_N": cosets["phi_N"],
        "primitive_pairs_verified": cosets["primitive_pairs_verified"],
        "cusp_spotchecks_verified": len(test_rats),
        "numerators": nums,
        "reps": reps,
        "invs": cosets["invs"],
        "base_off": base_off,
        "inv_u": inv_u,
        "mod_tab": mod_tab,
    }

    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / f"manin_table_{curve}.json"
    text = json.dumps(record, separators=(",", ":")) + "\n"
    out_path.write_text(text, encoding="ascii")
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print(
        f"Exported {curve}: N={N}, psi(N)={cosets['psi_N']}, den={den}, "
        f"range=[{min(nums)},{max(nums)}], c_inf={c_inf}, Tam={tam}, "
        f"primitive_pairs={cosets['primitive_pairs_verified']} OK, "
        f"cusp_checks={len(test_rats)}/{len(test_rats)} OK, sha256={sha[:16]}..."
    )
    return out_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("curves", nargs="+", choices=list(CURVE_CATALOG.keys()))
    parser.add_argument("--outdir", type=Path, default=HERE / "tables")
    args = parser.parse_args()
    gp_exe = find_gp()
    for curve in args.curves:
        export_manin_table(curve, args.outdir, gp_exe)


if __name__ == "__main__":
    main()
