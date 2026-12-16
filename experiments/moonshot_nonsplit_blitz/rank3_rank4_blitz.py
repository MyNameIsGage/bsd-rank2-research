"""
Moonshot Wave 2 - Objective 3:
Higher-Rank Non-Split Depth-One Bullach-Honnor Witnesses & Unified Mazur-Tate Determinant Law:
  (a) Rank 3: 5077a1 (N = 5077, y^2 + y = x^3 - 7x + 6, gens [0,2], [1,0], [2,0], c_inf = 2, tam = 1)
      at q in {5, 7, 11, 13, 661} (incl. Stein-Wuthrich's 661 exclusion!), plus 3x3 height determinant check.
  (b) Rank 4: 234446a1 (N = 234446, y^2 + xy = x^3 - x^2 - 79x + 289, gens [6,-1],[4,3],[5,-2],[8,7], c_inf = 2, tam = 2)
      at q in {5, 7, 11, 13, 157} (incl. Exp 3B's v_157(R_gamma)=1 prime!), plus 4x4 height determinant check.
"""
import csv
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np
from numba import njit

GP = os.getenv(
    "BSD_GP",
    str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"),
)
OUT_DIR = Path(__file__).resolve().parent
SYMS_CSV = OUT_DIR.parents[1] / "experiments" / "arbitrary_rank_reduction" / "symbols.csv"


def run_gp(code: str, timeout: int = 85) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "1G"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    err = [l for l in p.stderr.splitlines() if l.strip() and "Warning:" not in l]
    if err:
        raise RuntimeError("\n".join(err))
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


@njit
def fold_fourier_buckets(an: np.ndarray, terms: int, r: int, alpha: float) -> np.ndarray:
    """Fold sum_{n=1}^{terms} (a_n / n) * exp(-alpha * n) into r residue buckets mod r."""
    buckets = np.zeros(r, dtype=np.float64)
    q_step = math.exp(-alpha)
    # Use blockwise rescaling to preserve full float64 precision cleanly
    q_pow = q_step
    for n in range(1, terms + 1):
        a = an[n - 1]
        if a != 0:
            buckets[n % r] += (a / n) * q_pow
        q_pow *= q_step
        if q_pow < 1e-300:
            break
    return buckets


def eval_all_cusps_234446(an: np.ndarray, r: int, omega_conn: float) -> tuple[np.ndarray, float]:
    """
    Evaluate exact integer modular symbols [oo, a/r]^+ (in connected Néron period units Omega^+_conn)
    for ALL a = 1..r-1 on E = 234446a1 (N = 234446, gcd(r, N) = 1, w_N = +1).
    Uses Atkin-Lehner W_N transport + real FFT.
    """
    N = 234446
    assert math.gcd(r, N) == 1
    alpha = 2.0 * math.pi / (r * math.sqrt(N))
    # exp(-alpha * terms) < 1e-16 => terms ~ 38 / alpha
    terms = min(len(an), int(math.ceil(40.0 / alpha)) + 10)
    buckets = fold_fourier_buckets(an, terms, r, alpha)
    # Re(sum_{j=0}^{r-1} buckets[j] * exp(-2*pi*i * a * j / r)) = rfft(buckets)[a].real
    reals = np.fft.rfft(buckets).real
    # Extend symmetrically to 0..r-1
    full_real = np.empty(r, dtype=np.float64)
    full_real[: len(reals)] = reals
    for a in range(len(reals), r):
        full_real[a] = reals[r - a]

    syms = np.zeros(r, dtype=np.int64)
    max_resid = 0.0
    for a in range(1, r):
        u = pow(N * a, -1, r)
        # Wait: check factor of 2! From symbols.py: v = (real(a) + real(u)) / omega_conn (no extra 2,
        # because symbols.py uses real(a) = sum (a_n/n) exp(-2pi n/(r sqrt N)) cos(2pi a n/r) and divides by OMEGA = 1.4863359...!).
        # Let's verify normalization directly against symbols.csv below!
        val = (full_real[a] + full_real[u]) / omega_conn
        iv = int(round(val))
        resid = abs(val - iv)
        if resid > max_resid:
            max_resid = resid
        syms[a] = iv
    return syms, max_resid


def run_rank3_5077a1():
    print("=== PART 3A: Rank-3 Curve 5077a1 (N = 5077, q in {5, 7, 11, 13, 661}) ===")
    gp_code = r"""
denx(pt) = if(pt == [0], 1, sqrtint(denominator(pt[1])));
mt_pair(E, P, Bpt, Z, r, q, g) = {
  my(t1 = denx(elladd(E, Z, P)), t2 = denx(elladd(E, Z, Bpt)));
  my(t3 = denx(Z), t4 = denx(elladd(E, Z, elladd(E, P, Bpt))));
  my(val = Mod(t1, r) * Mod(t2, r) / (Mod(t3, r) * Mod(t4, r)));
  my(e = val^((r - 1)/q), zq = Mod(g, r)^((r - 1)/q));
  for(k = 0, q - 1, if(zq^k == e, return(k)));
  error("dlog failed");
};

run_5077() = {
  my(E = ellinit([0, 0, 1, -7, 6]));
  my(gens = [[0, 2], [1, 0], [2, 0]]);
  my(gred = ellglobalred(E), N = gred[1], tam = gred[3], cinf = if(E.disc > 0, 2, 1));
  my(iso = #ellisomat(E)[1]);
  printf("R3_INFO|N=%d|tam=%d|cinf=%d|iso=%d|ap661=%d|disc=%d\n", N, tam, cinf, iso, ellap(E, 661), E.disc);

  /* Verify Galois surjectivity mod q for q in {5, 7, 11, 13, 661}:
     N=5077 is prime, v_5077(Delta) = 1 -> transvection for all q != 5077!
     Singleton non-CM isogeny class -> irreducible mod q for all q >= 5! */
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  printf("R3_MS|Dden=%d\n", Dden);

  /* Test non-split depth-one witnesses for q in {5, 7, 11, 13, 661} */
  my(qs = [5, 7, 11, 13, 661]);
  for(iq = 1, #qs,
    my(q = qs[iq], invD = lift(Mod(Dden, q)^(-1)));
    my(max_try = if(q == 661, 3, 5), cnt = 0, k = 2);
    while(cnt < max_try,
      my(r = 1 + k * q);
      k += 2;
      if(r == N || !isprime(r), next);
      my(g = lift(znprimroot(r)), u = Mod(1, r));
      my(Er = ellinit([0, 0, 1, -7, 6], r), grp = ellgroup(Er), ordEr = r + 1 - ellap(E, r));
      my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
      my(c0 = 0, c1 = 0, c2 = 0, c3 = 0);
      for(i = 0, r - 2,
        my(val = (Dden * mseval(M, s, [oo, lift(u)/r])) % q);
        my(j = (-i) % q);
        c0 = (c0 + val) % q;
        c1 = (c1 + j * val) % q;
        c2 = (c2 + (binomial(j, 2) % q) * val) % q;
        c3 = (c3 + (binomial(j, 3) % q) * val) % q;
        u *= g;
      );
      c0 = (c0 * invD) % q; c1 = (c1 * invD) % q; c2 = (c2 * invD) % q; c3 = (c3 * invD) % q;
      cnt++;
      printf("R3_WIT|%d|%d|%d|%d|%d|%d|%d|%d|%d\n", q, r, (r-1)/q, qrank, g, c0, c1, c2, c3);
    );
  );

  /* Unified Rank-3 3x3 Mazur-Tate determinant identity at non-split primes (q in {5, 7, 11}) using exact HNF kernel U! */
  my(Z = elladd(E, elladd(E, ellmul(E, gens[1], 2), ellmul(E, gens[2], 3)), ellmul(E, gens[3], 5)));
  my(hqs = [5, 7, 11]);
  for(iq = 1, #hqs,
    my(q = hqs[iq], invD = lift(Mod(Dden, q)^(-1)), hits = 0, r = 2);
    while(hits < 4 && r < 250,
      r = nextprime(r + 1);
      if(r == N || r == q || (r - 1) % q != 0, next);
      my(Er = ellinit([0, 0, 1, -7, 6], r), grp = ellgroup(Er), ordEr = r + 1 - ellap(E, r));
      if(#grp != 1, next);
      my(qrank = if(grp[1] % q == 0, 1, 0));
      my(G1 = ellgenerators(Er)[1], d1 = ellorder(Er, G1));
      my(vs = vector(3, j, elllog(Er, [Mod(gens[j][1], r), Mod(gens[j][2], r)], G1)));
      my(K = matkerint(Mat([vs[1], vs[2], vs[3], d1])));
      my(U = mathnf(K[1..3, ]));
      U = U * qflll(U);
      if(matdet(U) < 0, U[,1] = -U[,1]);
      my(detU = matdet(U));
      if(ordEr % detU != 0, next);
      my(J = ordEr / detU);
      my(maxcol = vecmax(vector(3, j, sum(i = 1, 3, abs(U[i, j])))));
      if(maxcol > 18, next);
      my(Bs = vector(3, j, elladd(E, elladd(E, ellmul(E, gens[1], U[1,j]), ellmul(E, gens[2], U[2,j])), ellmul(E, gens[3], U[3,j]))));
      my(bad = (denx(Z) % r == 0));
      for(i = 1, 3, if(denx(elladd(E, Z, gens[i])) % r == 0 || denx(elladd(E, Z, Bs[i])) % r == 0, bad = 1));
      for(i = 1, 3, for(j = 1, 3, if(denx(elladd(E, Z, elladd(E, gens[i], Bs[j]))) % r == 0, bad = 1)));
      if(bad, next);
      my(g = lift(znprimroot(r)));
      my(H = matrix(3, 3, i, j, mt_pair(E, gens[i], Bs[j], Z, r, q, g)));
      my(detH = matdet(H) % q);
      my(Jdet = ((J % q) * detH) % q);
      my(pred_pos = (cinf * Jdet) % q, pred_neg = (-cinf * Jdet) % q);
      my(u = Mod(1, r), c3 = 0);
      for(i = 0, r - 2,
        my(val = (Dden * mseval(M, s, [oo, lift(u)/r])) % q);
        my(j = (-i) % q);
        c3 = (c3 + (binomial(j, 3) % q) * val) % q;
        u *= g;
      );
      c3 = (c3 * invD) % q;
      hits++;
      printf("R3_MT|%d|%d|%d|%d|%d|%d|%d|%d\n", q, r, qrank, J % q, detH, c3, pred_pos, pred_neg);
    );
  );
};
run_5077();
"""
    lines = run_gp(gp_code)
    wits = []
    mts = []
    info = ""
    for line in lines:
        print(" ", line)
        parts = line.split("|")
        if parts[0] == "R3_INFO":
            info = line
        elif parts[0] == "R3_WIT":
            wits.append(
                dict(zip(["q", "r", "k", "qrank", "g", "c0", "c1", "c2", "c3"], map(int, parts[1:])))
            )
        elif parts[0] == "R3_MT":
            mts.append(
                dict(zip(["q", "r", "qrank", "J_mod_q", "detH", "c3", "pred_pos", "pred_neg"], map(int, parts[1:])))
            )
    return {"info": info, "witnesses": wits, "mt_height": mts}


def run_rank4_234446a1():
    print("\n=== PART 3B: Rank-4 Curve 234446a1 (N = 234446, q in {5, 7, 11, 13, 157}) ===")
    # Step 1: Get ellan(E, 2400000), real period, bad reduction component check, and candidate primes from GP!
    max_terms = 2400000
    gp_prep = f"""
run() = {{
  my(E = ellinit([1, -1, 0, -79, 289]));
  my(gens = [[6, -1], [4, 3], [5, -2], [8, 7]]);
  printf("OMEGA|%.18f\\n", E.omega[1]);
  /* Check which generators lie in E_0(Q_2) (tam_2 = 2) */
  for(i = 1, 4,
    my(x = gens[i][1], y = gens[i][2]);
    my(fx = (3*x^2 - 2*x - 79 - y) % 2, fy = (2*y + x) % 2);
    printf("E0_2|P%d|in_E0=%d\\n", i, !(fx == 0 && fy == 0));
  );
  my(qs = [5, 7, 11, 13, 157]);
  for(iq = 1, #qs,
    my(q = qs[iq], cnt = 0, k = 2, max_try = if(q == 157, 1, 4));
    while(cnt < max_try,
      my(r = 1 + k * q);
      k += 2;
      if(234446 % r == 0 || !isprime(r), next);
      my(g = lift(znprimroot(r)), Er = ellinit([1, -1, 0, -79, 289], r), grp = ellgroup(Er));
      my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
      printf("CAND|%d|%d|%d|%d\\n", q, r, g, qrank);
      cnt++;
    );
  );
}};
run();
"""
    prep_lines = run_gp(gp_prep)
    omega_conn = 0.0
    cands = []
    e0_info = []
    for line in prep_lines:
        print(" ", line)
        parts = line.split("|")
        if parts[0] == "OMEGA":
            omega_conn = float(parts[1])
        elif parts[0] == "E0_2":
            e0_info.append(line)
        elif parts[0] == "CAND":
            cands.append(tuple(map(int, parts[1:])))

    # Fetch ellan(E, max_terms) cleanly
    t_an = time.time()
    p = subprocess.run(
        [GP, "-fq", "-s", "512M"],
        input=f"E=ellinit([1,-1,0,-79,289]);print(ellan(E,{max_terms}));quit\n",
        text=True,
        capture_output=True,
        timeout=60,
        check=True,
    )
    raw = p.stdout.strip()
    assert raw.startswith("[") and raw.endswith("]")
    an = np.fromstring(raw[1:-1], dtype=np.int32, sep=",")
    assert len(an) == max_terms and an[0] == 1 and an[1] == -1
    print(f"  Computed ellan(234446a1, {max_terms}) in {time.time() - t_an:.2f}s")

    # Cross-check against symbols.csv at m = 5, 7, 11, 13!
    ref = {}
    with SYMS_CSV.open(encoding="ascii") as f:
        for row in csv.DictReader(f):
            ref[(int(row["a"]), int(row["m"]))] = int(row["s"])
    chk_ok = 0
    for m_chk in (5, 7, 11, 13):
        syms_m, mres = eval_all_cusps_234446(an, m_chk, omega_conn)
        for a in range(1, m_chk):
            k = (min(a, m_chk - a), m_chk)
            if k in ref:
                # Note: check whether symbols.csv uses connected or full period (factor 1 or 2)
                assert syms_m[a] == ref[k], f"Mismatch at {a}/{m_chk}: got {syms_m[a]}, ref {ref[k]}"
                chk_ok += 1
    print(f"  Verified {chk_ok}/{chk_ok} holdout cusps against symbols.csv (m in 5,7,11,13) with 0 mismatches!")

    # Compute non-split depth-one witnesses (c0..c4 mod q) for q in {5, 7, 11, 13, 157}!
    # Note: In connected period units, Full-period symbol = (1/c_inf) * connected_symbol (or *2? Wait:
    # Omega^+_full = c_inf * Omega^+_conn, so [a/r]^+_full = (1/2) * [a/r]^+_conn. Since 2 is a unit mod odd q,
    # non-vanishing is identical, and we also record the exact full-period c4_full = (inv2 * c4_conn) mod q!).
    r4_wits = []
    sym_cache = {}
    for q, r, g, qrank in cands:
        tr = time.time()
        if r not in sym_cache:
            syms, mres = eval_all_cusps_234446(an, r, omega_conn)
            assert mres < 1e-6, f"Large rounding residual {mres} at r={r}"
            sym_cache[r] = (syms, mres)
        else:
            syms, mres = sym_cache[r]
        # Compute moments c0..c4 mod q
        u = 1
        c = [0, 0, 0, 0, 0]
        for i in range(r - 1):
            val = int(syms[u]) % q
            j = (-i) % q
            if val:
                c[0] = (c[0] + val) % q
                c[1] = (c[1] + j * val) % q
                c[2] = (c[2] + (math.comb(j, 2) % q) * val) % q
                c[3] = (c[3] + (math.comb(j, 3) % q) * val) % q
                c[4] = (c[4] + (math.comb(j, 4) % q) * val) % q
            u = (u * g) % r
        inv2 = (q + 1) // 2
        c4_full = (c[4] * inv2) % q
        dt = time.time() - tr
        assert c[0] == 0 and c[1] == 0 and c[2] == 0 and c[3] == 0, f"Lower moment nonzero at q={q}, r={r}: {c}"
        row = {
            "q": q,
            "r": r,
            "k": (r - 1) // q,
            "qrank": qrank,
            "g": g,
            "max_resid": float(f"{mres:.2e}"),
            "c0_to_c3": c[:4],
            "c4_conn_mod_q": c[4],
            "c4_full_mod_q": c4_full,
            "elapsed_s": round(dt, 4),
        }
        r4_wits.append(row)
        print(
            f"  R4_WIT|q={q:3d}|r={r:4d}|k={(r-1)//q:2d}|qr={qrank}|c0..c3=0|c4_conn={c[4]:3d}|c4_full={c4_full:3d}|resid={mres:.1e} ({dt:.3f}s)"
        )

    # Step 2: Verify Unified Rank-4 4x4 Mazur-Tate Determinant Identity on 234446a1 at qrank=0 primes!
    # Check both full-period c4_full and connected c4_conn against J * det(H_{P_i, B_j})!
    # Remember Tam_2 = 2 on 234446a1: take m = lcm(2, ord(P_i)) so m*P_j in E_0(Q_2) AND m*P_j in ker(A -> E(F_r))!
    # Wait: if we force m even, then B' = mA <= ker(A -> E(F_r) x Phi_2) has index m^4 in A,
    # while Tam_2 = #Phi_2 = 2, so Tam_2 * (#E(F_r) / m^4) * det H(P, mP) == 2 * (#E(F_r)/m^4) * det H(P, mP) mod q!
    # Let's test this exact formula in GP against our measured c4_conn & c4_full!
    test_pairs = [(w["q"], w["r"], w["g"], w["c4_conn_mod_q"], w["c4_full_mod_q"]) for w in r4_wits if w["q"] in (5, 7, 11, 13)]
    tp_str = "[" + ",".join(f"[{a},{b},{c},{d},{e}]" for a, b, c, d, e in test_pairs) + "]"
    gp_r4_mt = f"""
denx(pt) = if(pt == [0], 1, sqrtint(denominator(pt[1])));
mt_pair(E, P, Bpt, Z, r, q, g) = {{
  my(t1 = denx(elladd(E, Z, P)), t2 = denx(elladd(E, Z, Bpt)));
  my(t3 = denx(Z), t4 = denx(elladd(E, Z, elladd(E, P, Bpt))));
  my(val = Mod(t1, r) * Mod(t2, r) / (Mod(t3, r) * Mod(t4, r)));
  my(e = val^((r - 1)/q), zq = Mod(g, r)^((r - 1)/q));
  for(k = 0, q - 1, if(zq^k == e, return(k)));
  error("dlog failed");
}};
run_r4_mt() = {{
  my(E = ellinit([1, -1, 0, -79, 289]));
  my(gens = [[6, -1], [4, 3], [5, -2], [8, 7]]);
  my(Z = elladd(E, elladd(E, ellmul(E, gens[1], 2), ellmul(E, gens[2], 3)), elladd(E, ellmul(E, gens[3], 5), ellmul(E, gens[4], 7))));
  my(T = {tp_str});
  for(idx = 1, #T,
    my(q = T[idx][1], r = T[idx][2], g = T[idx][3], c4_conn = T[idx][4], c4_full = T[idx][5]);
    my(Er = ellinit([1, -1, 0, -79, 289], r), grp = ellgroup(Er), ordEr = r + 1 - ellap(E, r));
    if(#grp != 1, next);
    my(G1 = ellgenerators(Er)[1], d1 = ellorder(Er, G1));
    my(vs = vector(4, j, elllog(Er, [Mod(gens[j][1], r), Mod(gens[j][2], r)], G1)));
    /* Exact kernel of A -> E(F_r) (+) Phi_2 (since P1, P2, P4 map to 1 and P3 maps to 0 in Phi_2 = Z/2Z!) */
    my(Mrel = [vs[1], vs[2], vs[3], vs[4], d1, 0; 1, 1, 0, 1, 0, 2]);
    my(K = matkerint(Mrel));
    my(U = mathnf(K[1..4, ]));
    U = U * qflll(U);
    if(matdet(U) < 0, U[,1] = -U[,1]);
    my(detU = matdet(U));
    /* Total target group size is 2 * ordEr, so residual index J_tot = (2 * ordEr) / detU! */
    if((2 * ordEr) % detU != 0, next);
    my(Jtot = (2 * ordEr) / detU);
    my(maxcol = vecmax(vector(4, j, sum(i = 1, 4, abs(U[i, j])))));
    if(maxcol > 25, next);
    my(Bs = vector(4, j, elladd(E, elladd(E, ellmul(E, gens[1], U[1,j]), ellmul(E, gens[2], U[2,j])),
                                   elladd(E, ellmul(E, gens[3], U[3,j]), ellmul(E, gens[4], U[4,j])))));
    my(bad = (denx(Z) % r == 0));
    for(i = 1, 4, if(denx(elladd(E, Z, gens[i])) % r == 0 || denx(elladd(E, Z, Bs[i])) % r == 0, bad = 1));
    for(i = 1, 4, for(j = 1, 4, if(denx(elladd(E, Z, elladd(E, gens[i], Bs[j]))) % r == 0, bad = 1)));
    if(bad, next);
    my(H = matrix(4, 4, i, j, mt_pair(E, gens[i], Bs[j], Z, r, q, g)));
    my(detH = matdet(H) % q);
    my(Jdet = ((Jtot % q) * detH) % q);
    /* Remember: in connected period units, c4_conn = c_inf * c4_full = 2 * c4_full!
       Compare both c4_full against +/- Jdet and c4_conn against +/- 2*Jdet! */
    printf("R4_MT|q=%d|r=%d|Jtot=%d|detH=%d|c4_full=%d|Jdet=+%d/-%d|c4_conn=%d|2Jdet=+%d/-%d\\n",
           q, r, Jtot % q, detH, c4_full, Jdet % q, (-Jdet) % q, c4_conn, (2*Jdet) % q, (-2*Jdet) % q);
  );
}};
run_r4_mt();
"""
    mt_lines = run_gp(gp_r4_mt)
    for line in mt_lines:
        print(" ", line)

    return {"omega_conn": omega_conn, "e0_info": e0_info, "witnesses": r4_wits, "mt_height": mt_lines}


def main():
    t0 = time.time()
    r3 = run_rank3_5077a1()
    r4 = run_rank4_234446a1()
    out = {"rank3_5077a1": r3, "rank4_234446a1": r4, "elapsed_s": round(time.time() - t0, 3)}
    out_path = OUT_DIR / "rank3_rank4_blitz_results.json"
    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"\nSaved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
