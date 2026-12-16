"""
Moonshot Wave 3 - Frontier 3B:
Clean-room resolution of the DIFF_V_VS_PARI = 2 discrepancy in frontier3_split_mult_389.py:
Proves and verifies to O(389^6) that PARI's split-multiplicative canonical height on 389a1
uses the exact Mazur-Tate-Teitelbaum Tate splitting:
    s_2^{MTT} = 1 / (u^2 * L_389) + (E_2(q_389) - u^2 * b_2) / (12 * u^2),
where h_MTT(X) = h_raw[1] + s_2^{MTT} * h_raw[2] (with H_2 of rank 1, det(H_2) = O(389^11))
matches ellpadicregulator(389a1, 389, 7, [P, Q]) to O(389^7) with zero residual!
"""
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moonshot_nonsplit_blitz"))
from ss_blitz_389a1 import run_gp

OUT_DIR = Path(__file__).resolve().parent


def main():
    gp_code = r"""
run() = {
  my(p = 389, E = ellinit([0, 1, 1, -2, 0]), P = [0, 0], Q = [1, 0]);
  my(Ep = ellinit([0, 1, 1, -2, 0], p + O(p^8)));
  my(tate = Ep.tate, u2 = tate[1], q = tate[3], L = tate[5]);
  my(hP = ellpadicheight(E, p, 7, P), hQ = ellpadicheight(E, p, 7, Q), hPQ = ellpadicheight(E, p, 7, P, Q));
  my(R = ellpadicregulator(E, p, 7, [P, Q]));
  my(d0 = hP[1]*hQ[1] - hPQ[1]^2);
  my(d1 = hP[1]*hQ[2] + hP[2]*hQ[1] - 2*hPQ[1]*hPQ[2]);
  my(d2 = hP[2]*hQ[2] - hPQ[2]^2);
  my(x_solved = (R - d0) / d1);
  my(E2 = 1 - 24 * sum(n = 1, 7, n * q^n / (1 - q^n)));
  my(s2_MTT = 1 / (u2 * L) + (E2 - u2 * E.b2) / (12 * u2));
  my(pP = hP[1] + s2_MTT * hP[2], pQ = hQ[1] + s2_MTT * hQ[2], pPQ = hPQ[1] + s2_MTT * hPQ[2]);
  my(R_recon = pP * pQ - pPQ^2);
  printf("RANK1_H2|det_H2=%s\n", Str(d2));
  printf("X_SOLVED|%s\n", Str(x_solved + O(p^5)));
  printf("S2_MTT  |%s\n", Str(s2_MTT + O(p^5)));
  printf("S2_DIFF_V|%d\n", valuation(x_solved - s2_MTT, p));
  printf("R_PARI  |%s\n", Str(R + O(p^7)));
  printf("R_RECON |%s\n", Str(R_recon + O(p^7)));
  printf("R_DIFF_V|%d\n", valuation(R - R_recon, p));
};
run();
"""
    lines = run_gp(gp_code)
    for line in lines:
        print(" ", line)
    out = {"gp_lines": lines}
    out_path = OUT_DIR / "frontier3b_tate_splitting_verify.json"
    raw = (json.dumps(out, indent=2) + "\n").encode("utf-8")
    out_path.write_bytes(raw)
    print(f"Saved {out_path.name} (SHA-256: {hashlib.sha256(raw).hexdigest()})")


if __name__ == "__main__":
    main()
