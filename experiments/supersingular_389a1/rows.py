"""Prime-level a_p=0 signed moments. Run with replay.py (Python, NumPy, Numba)."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import time

import numba
import numpy as np
from numba import njit

THREADS = min(8, os.cpu_count() or 1)
CASES = [(1613, 5), (389, 107)]   # integral connected s, s(0)=0, c_inf=2


def check(ok, name):
    if not ok:
        raise ValueError(name)


def inverses(q):
    return np.array([0] + [pow(i, -1, q) for i in range(1, q)], dtype=np.int64)


@njit(inline="always")
def index(c, d, inv):
    N = len(inv)
    return N if c % N == 0 else (d % N * inv[c % N]) % N


@njit(nogil=True)
def symbol(a, b, inv, s):
    # Even, periodic, and s(infinity) = 0.
    if b == 0:
        return 0
    b = abs(b)
    a = abs(a) % b
    old, cur, sign, total = 1, 0, 1, 0
    while b:
        q = a // b
        new = q * cur + old
        total += s[index(sign * cur, new, inv)]
        old, cur, sign = cur, new, -sign
        a, b = b, a - q * b
    return total


@njit(nogil=True)
def raw_rows(p, inv, s):
    N = len(inv)
    R = np.zeros((N + 1, p + 1), dtype=np.int64)
    for y in range(N + 1):
        a, b, c, d = (1, 0, 0, 1) if y == N else (0, -1, 1, y)
        for u in range(p):
            R[y, u] = (symbol(b + u*d, p*d, inv, s)
                       - symbol(a + u*c, p*c, inv, s))
        R[y, p] = symbol(p*b, d, inv, s) - symbol(p*a, c, inv, s)
    return R


def pack_rows(p, ip, R):
    # H_y(z)=sum_{u != z} B_y(u)/(u-z) over F_p by exact cyclic convolution.
    check(p * (p-1)**2 < 2**32, "packing carry bound")
    check(np.all(R.sum(axis=1) == 0), "a_p=0 row identity")
    K = int.from_bytes(np.asarray(ip[(-np.arange(p)) % p], dtype="<u4").tobytes(), "little")
    B = R[:, :p] % p
    H = np.empty_like(B)
    for y, row in enumerate(B):
        v = int.from_bytes(row.astype("<u4").tobytes(), "little")
        a = np.frombuffer((v*K).to_bytes(8*p, "little"), dtype="<u4").astype(np.int64)
        H[y] = (a[:p]+a[p:]) % p
    # Independent finite-field dot products at every pole (audit only).
    U = np.arange(p)
    check(np.array_equal(H, (B @ ip[(U[:, None]-U) % p]) % p), "Cauchy transform")
    return B, H, B.sum(axis=1) % p, (B @ U) % p


@njit(nogil=True)
def weighted(a, b, inv, ip, B, H, M0, M1):
    """Weighted numerator sum W for the path infinity -> a/b."""
    p, N = len(ip), len(inv)
    l, m, r, s = 1, 0, 0, 1
    sign, val = 1, 0
    while b:
        q = a // b
        f, g = l*q + r, m*q + s
        y = index(sign*m, g, inv)
        # [sign*l,f;sign*m,g] * v_y^{-1} in Gamma_0(N)
        A, D = sign*l, sign*m
        if y == N:
            C, D, U = D, g, f
        else:
            C, U = D*y-g, A
            A = A*y-f
        C %= p
        if C:
            t = ip[C]
            z = (D % p) * t % p
            val += t*((A % p)*B[y, z]-t*H[y, z])
        else:
            val += ip[D % p]*((A % p)*M1[y]-(U % p)*M0[y])
        l, m, r, s = f, g, l, m
        a, b, sign = b, a-q*b, -sign
    return val % p


@njit(nogil=True)
def plain_walk(start, p, n, inv, s):
    # Pair each residue with its negative. Reduce j choose 2 before accumulating.
    h = p**n
    d = p*h
    a, c0, c1, c2 = start, 0, 0, 0
    for j in range(h):
        v = 2*symbol(a, d, inv, s)
        c0 += v
        c1 += j*v
        c2 += (j*(j-1)//2 % h)*v
        a = a*(1+p) % d
    return c0, c1, c2


@njit(nogil=True)
def compressed_walk(start, p, n, inv, s, ip, B, H, M0, M1, parents):
    # start = Teich(r) mod p^(n+1). F(j)=binom(j,2).
    d = p**n
    h = d//p
    x, ia, half = start, ip[start % p], (p+1)//2
    low, lin, q0, main1, carry1, main2, carry2 = 0, 0, 0, 0, 0, 0, 0
    for j in range(h):
        a = x % d
        b = x // d
        v = parents[a % h]
        w = weighted(a, d, inv, ip, B, H, M0, M1)
        low -= v
        lin -= j*v
        q0 -= (j*(j-1)//2 % d)*v
        main1 += w
        carry1 += b*v
        main2 += (j % p-half)*w
        carry2 += (j % p-half)*b*v
        x = x*(p+1) % (p*d)
    return 2*low, 2*lin, 2*q0, 2*ia*main1, 2*ia*carry1, 2*ia*main2, 2*ia*carry2


@njit(nogil=True)
def parent_table(h, p, inv, s):
    V = np.zeros(h, dtype=np.int64)
    for a in range(1, h//2+1):
        if a % p:
            V[a] = V[h-a] = symbol(a, h, inv, s)
    return V


def walk(pool, fn, p, n, *args):
    ts = time.perf_counter()
    starts = [pow(i, p**n, p**(n+1)) for i in range(1, (p+1)//2)]
    jobs = [pool.submit(fn, a, p, n, *args) for a in starts]
    sums = [sum(group) for group in zip(*(job.result() for job in jobs))]
    return sums, round(1000*(time.perf_counter()-ts), 3)


def packets(p, n, inv, s, ip, rows):
    d = p**n
    # Test both signs, including paths beyond the half-range.
    tested = 0
    for a in sorted({1, d-1, *(1+(i*7919+37*i*i) % (d-1) for i in range(61))}):
        if a % p == 0:
            continue
        V = [symbol(a+t*d, p*d, inv, s) for t in range(p)]
        W = weighted(a, d, inv, ip, *rows)
        check(sum(V) == -symbol(a, d//p, inv, s), "packet mass")
        check(sum(i*v for i, v in enumerate(V)) % p == W, "packet first moment")
        check((weighted(d-a, d, inv, ip, *rows)+W+sum(V)) % p == 0, "reflection")
        tested += 1
    return tested


def signed(S, n, p):
    div = p**(n//2)
    q = p**((n+1)//2)
    check(S[0] == 0 and S[1] % p**n == 0 and S[2] % div == 0, "integral signed quotient")
    return (-1)**(1+n//2)*(S[2]//div) % q


def run(N, p, s, refs):
    check((N,p) in CASES and len(s) == N+1 and max(abs(s)) <= 2 and s[N] == 0, "scope")
    inv, ip = inverses(N), inverses(p)
    # Compile outside timings, then rebuild the rows from the full table.
    t = time.perf_counter()
    rows = pack_rows(p, ip, raw_rows(p, inv, s))
    parents = parent_table(p, p, inv, s)
    compressed_walk(1, p, 2, inv, s, ip, *rows, parents)
    plain_walk(1, p, 1, inv, s)
    warm = round(1000*(time.perf_counter()-t), 3)
    t = time.perf_counter()
    rows = pack_rows(p, ip, raw_rows(p, inv, s))
    info = dict(N=N, p=p, warmup_ms=warm, hecke_setup_ms=round(1000*(time.perf_counter()-t),3),
                rows=N+1, checked_poles=(N+1)*p, layers=[])
    with ThreadPoolExecutor(max_workers=THREADS) as pool:
        for n in range(1,5):
            d, h = p**n, p**(n-1)
            rec = dict(n=n, denominator=d*p, sign="+" if n%2 else "-", units=d*(p-1))
            if n < 4 or p == 5:
                direct, elapsed = walk(pool, plain_walk, p, n, inv, s)
                rec.update(direct_ms=elapsed, direct_mod=[v % d for v in direct])
                if n in refs:
                    check(direct[:2] == refs[n][:2] and (direct[2]-refs[n][2]) % d == 0, "GP moments")
                S = direct
            if n >= 2:
                rec["packets_checked"] = packets(p,n,inv,s,ip,rows)
                ts = time.perf_counter()
                V = parent_table(h, p, inv, s)
                rec["parent_ms"] = round(1000*(time.perf_counter()-ts),3)
                parts, elapsed = walk(pool, compressed_walk, p, n, inv, s, ip, *rows, V)
                z, l, v, m1, b1, m2, b2 = parts
                S = [z, l+h*(m1+b1), v+h*(m2+b2)]
                rec.update(compressed_ms=elapsed, paths=h*(p-1)//2,
                           coarse2_mod=v % d, weighted2_mod_p=m2 % p, carry2_mod_p=b2 % p,
                           compressed_mod=[x % d for x in S])
                if "direct_mod" in rec:
                    check(rec["compressed_mod"] == rec["direct_mod"], "compressed vs direct")
                if n in refs:
                    check(rec["compressed_mod"] == [x % d for x in refs[n]], "compressed vs GP")
            Q = p**((n+1)//2)
            c = signed(S,n,p)
            if n >= 3:
                check(c % p == info["layers"][n-3]["connected"], "projection")
            rec.update(modulus=Q, connected=c, full=c*pow(2,-1,Q) % Q)
            print(N,rec,flush=True)
            info["layers"].append(rec)
    return info


def main():
    data = Path("layers.txt").read_text(encoding="utf-8").splitlines()
    check("PASS all GP layers" in data, "GP completion")
    result = dict(numpy=np.__version__, numba=numba.__version__, threads=THREADS, cases=[])
    for N,p in CASES:
        j = next(j for j,l in enumerate(data) if l.startswith(f"TABLE {N} "))
        s = np.array(json.loads(data[j].split(" ",2)[2]), dtype=np.int64)
        refs = {}
        for line in data[j+1:]:
            if line.startswith("N="):
                break
            if line.startswith("n="):
                refs[int(line[2])] = json.loads(line.split("moments=")[1].split(" direct_ms")[0])
        check(set(refs) == set(range(5 if p == 5 else 3)), "GP reference coverage")
        check(refs[0] == [0,0,0], "constant layer")
        result["cases"].append(run(N,p,s,refs))
    Path("rows.json").write_text(json.dumps(result,indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
