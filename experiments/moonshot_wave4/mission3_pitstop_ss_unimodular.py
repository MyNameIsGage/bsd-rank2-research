"""
Grand Prix Wave 4 - Mission 3 (Pit-Stop Penalty Defense):
Algebraic & exact numerical verification of the Supersingular Unimodular Separation Law
and clean diagnosis/correction of the Wave 3 Section 2.1 normalization & sign typo.

Checks:
  1. Exact algebraic identity for (1 - 1/alpha)^2 * (R_w - alpha * R_phiw) with alpha^2 = -p:
       C_2^+ := p * Even = (p - 1)*R_w + 2*p*R_phiw
       C_2^- := p * Odd  = 2*R_w + (1 - p)*R_phiw
     Matrix M_p = [[p-1, 2p], [2, 1-p]] has det(M_p) = -(p+1)^2 in Z_p^x for every prime p!
     Hence min(v_p(C_2^+), v_p(C_2^-)) = min(v_p(R_w), v_p(R_phiw)) with NO extra factor of p!
  2. Exact PARI/GP verification across all 7 Wave 3 supersingular curves
     (1613a1/5, 1483a1/5, 2117a1/5, 2059a1/7, 1933a1/7, 53295337a1/3, 1531_ctrl/3),
     including exact integer theta_2 and theta_4 modular-symbol check on 2059a1/7
     proving v_7(C_2^+) = 0, v_7(C_2^-) = 1 (whereas naive v_7(2*R_w + R_phiw) = 2),
     and directly falsifying min(v_7(7*C_2^+), v_7(C_2^-)) = 1 != 0 = min(v_7(R_w), v_7(R_phiw)).
"""
import hashlib
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent
CAND_PATH = OUT_DIR.parents[1] / "experiments" / "anomalous_prime_census" / "candidates.json"
SS3_PATH = OUT_DIR.parents[1] / "experiments" / "nontrivial_sha_rank2" / "probe_53295337_ss3.json"


def main():
    t0 = time.time()
    cand = json.loads(CAND_PATH.read_text(encoding="utf-8"))
    by_lbl = {c["label"]: c for c in cand["candidates"] if c["rank"] == 2}
    ss3_all = json.loads(SS3_PATH.read_text(encoding="utf-8"))
    ctrl = ss3_all["control_N1531_ss3"]

    calls = []
    for lbl, p, sha in [
        ("1613a1", 5, 1),
        ("1483a1", 5, 1),
        ("2117a1", 5, 1),
        ("2059a1", 7, 1),
        ("1933a1", 7, 1),
    ]:
        c = by_lbl[lbl]
        a_str = "[" + ",".join(map(str, c["ainvs"])) + "]"
        P_str = "[" + ",".join(c["gens"][0]) + "]"
        Q_str = "[" + ",".join(c["gens"][1]) + "]"
        calls.append(f'check_curve("{lbl}", {a_str}, {P_str}, {Q_str}, {p}, {sha});')

    calls.append('check_curve("53295337a1", [1, -1, 0, 94, 9], [0, 3], [8, 31], 3, 9);')
    c_a = "[" + ",".join(map(str, ctrl["curve"]["ainvs"])) + "]"
    c_p1 = "[" + ",".join(ctrl["curve"]["pts"][0]) + "]"
    c_p2 = "[" + ",".join(ctrl["curve"]["pts"][1]) + "]"
    calls.append(f'check_curve("1531_ctrl", {c_a}, {c_p1}, {c_p2}, 3, 1);')

    # Exact modular symbol check on 2059a1/7 for theta_1..theta_4 (confirming v_7(C_2^-) = 1 and exact residues!)
    c2059 = by_lbl["2059a1"]
    a2059 = "[" + ",".join(map(str, c2059["ainvs"])) + "]"
    P2059 = "[" + ",".join(c2059["gens"][0]) + "]"
    Q2059 = "[" + ",".join(c2059["gens"][1]) + "]"

    gp_code = r"""
mt_c2_exact(M, s, Dden, p, n, Qmod) = {
  my(m = p^(n+1), pn = p^n);
  my(g_step = Mod(1 + p, m)^(p - 1));
  my(lg_g = log(lift(g_step) + O(p^(n+1))) / p);
  my(inv_lg_g = lift(truncate(1 / lg_g + O(p^n))) % pn);
  my(c2 = 0);
  for(b = 1, (m - 1) / 2,
    if(b % p == 0, next);
    my(val = (2 * Dden * mseval(M, s, [oo, b/m])) % Qmod);
    if(val == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(lg_u = lift(truncate(log(u + O(p^(n+1))) / p + O(p^n))) % pn);
    my(j = (lg_u * inv_lg_g) % pn);
    my(w = binomial(j, 2) % Qmod);
    c2 = (c2 + w * val) % Qmod;
  );
  my(invD = lift(Mod(Dden, Qmod)^(-1)));
  return((c2 * invD) % Qmod);
};

check_curve(lbl, ainvs, P, Q, p, sha) = {
  my(E = ellinit(ainvs), cinf = if(E.disc > 0, 2, 1));
  my(lg = log(1 + p + O(p^9)));
  my(R = ellpadicregulator(E, p, 8, [P, Q]) / lg^2);
  my(Rw = R[1], Rpw = R[2]);
  my(Cp = (p - 1)*Rw + 2*p*Rpw);
  my(Cm = 2*Rw + (1 - p)*Rpw);
  my(Cm_naive = 2*Rw + Rpw);
  my(Cm_typo = 2*Rw + (p - 1)*Rpw);
  my(vSha = valuation(sha, p));
  my(vRw = valuation(Rw, p), vRpw = valuation(Rpw, p));
  my(vCp = valuation(sha * Cp, p), vCm = valuation(sha * Cm, p));
  my(min_R = min(vRw, vRpw));
  my(min_correct = min(vCp, vCm));
  my(min_extra_p = min(vCp + 1, vCm));
  my(detM = (p - 1)*(1 - p) - 4*p);
  printf("UNIMOD|%s|p=%d|sha=%d|detM=%d|v_detM=%d|vRw=%d|vRpw=%d|v_shaCp=%d|v_shaCm=%d|v_naiveCm=%d|v_typoCm=%d|min_correct=%d|rhs=%d|correct_ok=%d|min_extra_p=%d|extra_p_ok=%d\n",
         lbl, p, sha, detM, valuation(detM, p), vRw, vRpw, vCp, vCm,
         valuation(Cm_naive, p), valuation(Cm_typo, p),
         min_correct, vSha + min_R, min_correct == vSha + min_R,
         min_extra_p, min_extra_p == vSha + min_R);
};
""" + "\n".join(calls) + f"""
check_2059_thetas() = {{
  my(p = 7, E = ellinit({a2059}), P = {P2059}, Q = {Q2059});
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(lg = log(1 + p + O(p^8)));
  my(R = ellpadicregulator(E, p, 7, [P, Q]) / lg^2);
  my(Rw = R[1], Rpw = R[2]);
  my(Cp = (p - 1)*Rw + 2*p*Rpw);
  my(Cm = 2*Rw + (1 - p)*Rpw);
  my(Cm_typo = 2*Rw + (p - 1)*Rpw);
  my(th1 = mt_c2_exact(M, s, Dden, p, 1, p^2));
  my(th2 = mt_c2_exact(M, s, Dden, p, 2, p^3));
  my(th3 = mt_c2_exact(M, s, Dden, p, 3, p^4));
  my(th4 = mt_c2_exact(M, s, Dden, p, 4, p^5));
  my(o1 = th1 % p, p1 = lift(truncate(-Cp + O(p^2))) % p);
  my(o2 = (th2 / p) % p, p2 = lift(truncate(Cm + O(p^2))) % p);
  my(o3 = (th3 / p) % p^2, p3 = lift(truncate(Cp + O(p^3))) % p^2);
  my(o4 = (th4 / p^2) % p^2, p4 = lift(truncate(-Cm + O(p^3))) % p^2);
  my(p4_pos = lift(truncate(Cm + O(p^3))) % p^2);
  my(p4_typo = lift(truncate(-Cm_typo + O(p^3))) % p^2);
  my(p4_typo_pos = lift(truncate(Cm_typo + O(p^3))) % p^2);
  printf("THETA2059|th1_mod7=%d|pred1=%d|th2_div7_mod7=%d|pred2=%d|th3_div7_mod49=%d|pred3=%d|th4_div49_mod49=%d|pred4_negCm=%d|pred4_posCm=%d|pred4_typo_neg=%d|pred4_typo_pos=%d|v7_o4=%d\n",
         o1, p1, o2, p2, o3, p3, o4, p4, p4_pos, p4_typo, p4_typo_pos, valuation(o4, 7));
}};
check_2059_thetas();
"""

    lines = run_gp(gp_code)
    for line in lines:
        print(" ", line)

    receipt = {"gp_lines": lines, "elapsed_s": round(time.time() - t0, 3)}
    out_json = OUT_DIR / "mission3_pitstop_ss_unimodular.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
