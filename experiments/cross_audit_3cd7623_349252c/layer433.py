"""Integer Manin path replay for the prime conductor 433 and modulus 433^3."""
import ast
from hashlib import sha256
from math import comb
import numpy as np
from numba import njit
from run import ROOT, gp

P = 433
M = P**2
D = P**3


@njit
def path(a, table, inv):
    # The adjacent convergents have bottom row (u,v).  Changing the sign
    # of one column does not change a plus symbol in this table.
    b, u, v = D, 0, 1
    total = table[P]  # infinity -> 0
    while a:
        k, t = divmod(b, a)
        b, a = a, t
        u, v = v, (k*v + u) % P
        total += table[v*inv[u] % P if u else P]
    return total


@njit
def distribution(table, inv, teichinv):
    hist = np.zeros(M, np.int64)
    counts = np.zeros(M, np.int64)
    for a in range(1, D//2 + 1):
        b = a % P
        if b == 0:
            continue
        y = ((a * teichinv[b] % D) - 1) // P
        j = (y - P * (y*(y-1)//2)) % M
        hist[j] += path(a, table, inv)
        counts[j] += 1
    return hist, counts


def main():
    tests = sorted({a for j in range(1, 257)
                    for a in [1+(j**5 + 17*j) % (D//2)] if a % P} |
                   {1, 2, P-1, P+1, M-1, M+1, D//2, D-1})
    out = gp(f"""
E=ellinit([1,0,0,0,1]);[L,f]=msfromell(E,1);
print([ellglobalred(E)[1],E.disc,denominator(f)]);
print(concat(vector({P},i,2*mseval(L,f,[0,if(i==1,oo,-1/(i-1))])),[2*mseval(L,f,[oo,0])]));
v={tests};print(vector(#v,i,2*mseval(L,f,[oo,v[i]/{D}])));
print(vector(#v,i,znlog(Mod(v[i],{D})^432,Mod(434,{D})^432,{M})));
""")
    model, values, check, logs = map(ast.literal_eval, out.splitlines())
    assert model == [P, -P, 2]
    assert len(values) == P+1 and all(type(x) is int for x in values)
    assert all(values[t] == values[-t % P] for t in range(P))
    table = np.array(values, dtype=np.int64)
    inv = np.array([0]+[pow(i, -1, P) for i in range(1, P)], dtype=np.int64)
    teich = np.array([0]+[pow(i, -M, D) for i in range(1, P)], dtype=np.int64)
    for a, expected, log in zip(tests, check, logs, strict=True):
        assert path(a, table, inv) == expected
        y = (a*int(teich[a % P]) % D - 1)//P
        assert (y-P*comb(y, 2)) % M == log
    # A partial sum is bounded by the number of cusps times a bound
    # on Euclidean steps times the largest absolute table value.
    assert D * (2*D.bit_length()+1) * max(map(abs, values)) < 2**63
    hist, counts = distribution(table, inv, teich)
    assert np.all(counts == (P-1)//2)
    # The table stores twice the connected symbol, absorbing the pair a,-a.
    # Python integers are used for every moment, including degrees 5 and 6.
    moments = [sum(int(w) * comb(j, k) for j, w in enumerate(hist)) for k in range(7)]
    c = [n % M for n in moments]
    assert c[:3] == [0]*3 and (2*c[4]+3*c[3]) % M == 0
    assert all(hist[j] == -hist[-j] for j in range(M))
    receipt = [
        f"conductor,disc,denominator={model}", f"table={values}",
        f"denominator={D} units={2*sum(map(int,counts))} pairs={sum(map(int,counts))}",
        f"mseval_and_znlog_checks={len(tests)} count_per_bin={(P-1)//2}",
        "signed_bins_little_endian_int64_sha256="+sha256(hist.astype('<i8').tobytes()).hexdigest(),
        "exact_inversion_antisymmetry=True", f"moments={moments}",
        f"modulus={M} connected={c} full={c}",
        f"FE_c4={-3*c[3]*pow(2,-1,M)%M}",
    ]
    print(*receipt[2:], sep="\n")
    (ROOT/"layer433.txt").write_text("\n".join(receipt)+"\n", encoding="ascii")


if __name__ == "__main__":
    main()
