"""Claude's own Manin-symbol table for 234446a1 (plus part, Omega^+ units) and a vectorised
continued-fraction evaluator.  Independent of Codex's manin.py / symbols.py / kernel.c.

Construction: every class (c:d) of P^1(Z/N) gets the Gauss-reduced lift of least Fourier cost
(lifts.py).  Classes with cost <= CAP are evaluated DIRECTLY as x(g) = s(g oo) - s(g 0) from
fourier.py; the remaining ~2.6% are filled from the 2-term, 3-term and conjugation relations.
Every relation is then re-tested on the whole table (direct entries test each other).
Global check: the CF walk must reproduce direct Fourier values at whole denominators.
"""
import numpy as np
from math import gcd
import fourier as F
from lifts import short_lifts, cost, cls, representatives, NCLS

CAP = 6.0e5
SP = "C:/Users/BanyAI/AppData/Local/Temp/claude/s/780902897901/scratchpad/"


def s_vec(num, den, vals):
    """plus symbol at num/den (den >= 0 after normalisation; den = 0 means oo)."""
    num = np.where(den < 0, -num, num); den = np.abs(den)
    out = np.zeros(len(num), np.int64)
    for m in np.unique(den):
        if m == 0:
            continue                          # s(oo) = 0
        sel = den == m
        out[sel] = vals[int(m)][num[sel] % m]
    return out


def build():
    c, d = short_lifts()
    direct = np.maximum(cost(c), cost(d)) <= CAP
    # complete lift g = [a, b; c, d] with a d - b c = 1
    a = np.zeros_like(c); b = np.zeros_like(c)
    for i in np.nonzero(direct)[0]:
        ci, di = int(c[i]), int(d[i])
        if ci == 0:
            a[i], b[i] = 1, 0                 # d = 1
        else:
            ai = pow(di, -1, abs(ci)) if abs(ci) > 1 else 0
            if abs(ci) == 1:
                ai = 0 if di != 0 else -ci    # a*d - b*c = 1 with c = +-1
                bi = (ai * di - 1) // ci
            else:
                bi = (ai * di - 1) // ci
            a[i], b[i] = ai, bi
    dsel = np.nonzero(direct)[0]
    assert np.all(a[dsel] * d[dsel] - b[dsel] * c[dsel] == 1)
    dens = np.unique(np.concatenate([np.abs(c[dsel]), d[dsel]]))
    dens = [int(m) for m in dens if m > 0]
    vals, worst = {}, 0.0
    for m in dens:
        vals[m], res = F.values(m)
        worst = max(worst, res)
    x = np.zeros(NCLS, np.int64)
    x[dsel] = s_vec(a[dsel], c[dsel], vals) - s_vec(b[dsel], d[dsel], vals)
    known = direct.copy()
    c0, d0 = representatives()
    S = cls(-d0, c0); U1 = cls(d0, -c0 - d0); U2 = cls(-c0 - d0, c0); J = cls(-c0, d0)
    for _ in range(100):
        before = known.sum()
        for src, sgn in ((S, -1), (J, 1)):
            new = ~known & known[src]
            x[new] = sgn * x[src[new]]; known |= new
        new = ~known & known[U1] & known[U2]
        x[new] = -(x[U1[new]] + x[U2[new]]); known |= new
        if known.sum() == before:
            break
    assert known.all()
    rel = dict(two_term=int(np.count_nonzero(x + x[S])),
               three_term=int(np.count_nonzero(x + x[U1] + x[U2])),
               conjugation=int(np.count_nonzero(x - x[J])))
    info = dict(classes=NCLS, direct=int(direct.sum()), filled=int((~direct).sum()),
                denominators=len(dens), max_denominator=max(dens),
                max_rounding_residual=worst, relation_failures=rel,
                min_value=int(x.min()), max_value=int(x.max()))
    return x, info


def cf_eval(table, num, den):
    """s(num/den) for arrays num, den (den > 0) via Manin symbols of consecutive convergents."""
    num = np.asarray(num, np.int64).copy(); den = np.asarray(den, np.int64).copy()
    total = np.zeros(len(num), np.int64)
    q1 = np.zeros_like(num); q2 = np.ones_like(num)     # q_{k-1}, q_{k-2}
    sgn = -1                                            # det_k = (-1)^(k-1)
    active = np.ones(len(num), bool)
    while active.any():
        A = np.where(active, np.floor_divide(num, np.where(den == 0, 1, den)), 0)
        qk = A * q1 + q2
        idx = cls(qk, sgn * q1)
        total += np.where(active, table[idx], 0)
        rem = num - A * den
        num = np.where(active, den, num); den = np.where(active, rem, den)
        q2 = np.where(active, q1, q2); q1 = np.where(active, qk, q1)
        active &= den != 0
        sgn = -sgn
    return total


if __name__ == "__main__":
    import json, time
    t = time.time()
    table, info = build()
    info["seconds"] = round(time.time() - t, 1)
    np.save(SP + "manin_table.npy", table)
    print(json.dumps(info))
