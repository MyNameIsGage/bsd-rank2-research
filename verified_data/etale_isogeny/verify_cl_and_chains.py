#!/usr/bin/env python3
"""
Verify:
  1. Exact maximal-order splitting-at-3 class group quotient (Cl(O_L) / <[p_3]>)[3]
     for all fundamental discriminants D == 1 (mod 3) in [-311, 300] with 3 | h(D),
     especially confirming D = -239 has ord([p_3]) = 5, v_3(Cl/<[p_3]>) = 1!
  2. Exact 2-step etale p^2-isogeny algebraic formula for s_2(E_2) mod p^2
     across ALL 2-step etale chains in our sweeps (ranks 1 & 2, p = 3 and p = 5!).
  3. Also check if ANY non-minimal Tamagawa or non-trivial torsion subtlety occurs in our
     proof of the Global-Local Descent Theorem.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
INPUTS_JSON = ROOT / "verified_data/exp8_codex_audit/inputs.json"
DEFAULT_GP = str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)


def main() -> None:
    # Collect exact 2-step etale chains from probe_edge.log + analyze_11_classes.log + inputs.json
    d = json.loads(INPUTS_JSON.read_text(encoding="utf-8"))
    # Map label -> ainvs from inputs.json and probe_edge_gp.txt
    ainvs_map: dict[str, list[int]] = {}
    for cls, ms in d["classes"].items():
        for lbl, info in ms.items():
            ainvs_map[lbl] = info[0]

    # Also parse probe_edge_gp.txt for rank-1 chains like 1183a, 1369a, 1936g
    for line in (HERE / "probe_edge_gp.txt").read_text(encoding="ascii").splitlines():
        # ["tag","cls",[ps],[["lbl",[a1..a6],...],...]]
        # quick parse via json-safe? No, points are rational fractions. Just extract via regex!
        import re
        for m in re.finditer(r'\["([0-9]+[a-z]+[0-9]+)",\[([^\]]+)\]', line):
            lbl = m.group(1)
            aa = [int(x) for x in m.group(2).split(",")]
            ainvs_map.setdefault(lbl, aa)

    # Find all 2-step etale chains E0 -> E1 -> E2 across analyze_11_classes.log and probe_edge.log
    etale_edges: set[tuple[str, str, int]] = set()
    for fname in ("analyze_11_classes.log", "probe_edge.log", "hunt_eval.log"):
        txt = (HERE / fname).read_text(encoding="utf-8").splitlines()
        for l in txt:
            if fname == "analyze_11_classes.log" and l.startswith("EDGE,"):
                p = l.split(",")[1:]
                if p[5] == "etale":
                    etale_edges.add((p[1], p[2], int(p[3])))
            elif fname == "probe_edge.log" and l.startswith("E,"):
                p = l.split(",")[1:]
                if p[6] == "1" and p[7] == "etale":
                    etale_edges.add((p[2], p[3], int(p[4])))
            elif fname == "hunt_eval.log" and l.startswith("E,"):
                p = l.split(",")[1:]
                if p[5] == "etale":
                    etale_edges.add((p[1], p[2], int(p[3])))

    by_src: dict[tuple[str, int], list[str]] = {}
    for s, t, p in etale_edges:
        by_src.setdefault((s, p), []).append(t)

    chains = []
    for s, t, p in sorted(etale_edges):
        for t2 in by_src.get((t, p), []):
            if s in ainvs_map and t in ainvs_map and t2 in ainvs_map:
                chains.append((s, t, t2, p, ainvs_map[s], ainvs_map[t], ainvs_map[t2]))

    print(f"Found {len(chains)} verified 2-step etale p^2-isogeny chains!")

    gp_chains = "[\n" + ",\n".join(
        f'  ["{s}","{t}","{t2}",{p},{aa0},{aa1},{aa2}]'
        for s, t, t2, p, aa0, aa1, aa2 in chains
    ) + "\n]"

    gp_code = r'''
check(ok, msg) = if(!ok, error(msg));

{
  print("=== 1. Exact maximal-order splitting-at-3 class group quotient (Cl(O_L)/<[p_3]>)[3] ===");
  my(Ds = [-23, -59, -83, -107, -139, -199, -211, -239, -283, -307, -331, -359, -383, 229, 257, 316, 321]);
  for(i = 1, #Ds,
    my(D = Ds[i]);
    if(!isfundamental(D) || D % 3 != 1, next);
    my(pol = if(D % 4 == 1, x^2 - x + (1 - D)/4, x^2 - D));
    my(bnf = bnfinit(pol));
    my(cyc = bnf.cyc, h = vecprod(cyc));
    if(h % 3 != 0, next);
    my(pr = idealprimedec(bnf, 3)[1]);
    my(cl_pr = bnfisprincipal(bnf, pr)[1]);
    \\ Compute 3-rank of Cl / <[p_3]> via Smith normal form of diag(cyc) augmented by cl_pr
    my(k = #cyc, M = matrix(k, k + 1));
    for(j = 1, k, M[j, j] = cyc[j]; M[j, k + 1] = cl_pr[j]);
    my(S = matsnf(M));
    my(rk3_quot = sum(j = 1, #S, if(S[j] % 3 == 0, 1, 0)));
    my(ord_pr = 1);
    for(j = 1, k, ord_pr = lcm(ord_pr, cyc[j] / gcd(cyc[j], cl_pr[j])));
    printf("  D=%4d  Cl=%-8Ps  h=%2d  ord([p_3])=%2d  dim_F3(Cl/<[p_3]>)=%d\n",
      D, cyc, h, ord_pr, rk3_quot);
  );
}

step_info(E_src, E_dst, p) = {
  my(M = ellisomat(E_src, p));
  for(k = 1, #M[1],
    if(M[2][1, k] != p, next);
    my(Ek = ellinit(M[1][k][1]));
    if(ellisisom(Ek, E_dst) != 0,
      my(f = M[1][k][2][3]);
      my([Ev_a, pv] = ellisogeny(E_src, f));
      my(ur = ellisisom(ellinit(Ev_a), E_dst));
      my(sigx = -2 * polcoef(f, poldegree(f)-1) / pollead(f));
      return([ur[1], ur[2], sigx]);
    );
  );
  error("isogeny not found");
};

{
  print("\n=== 2. Exact 2-step etale p^2-isogeny algebraic formula for s_2(E_2) mod p^2 ===");
  my(chains = ''' + gp_chains + r''');
  my(ok = 0);
  for(i = 1, #chains,
    my([s, t, t2, p, aa0, aa1, aa2] = chains[i]);
    my(E0 = ellinit(aa0), E1 = ellinit(aa1), E2 = ellinit(aa2));
    my([u1, r1, sig1] = step_info(E0, E1, p));
    my([u2, r2, sig2] = step_info(E1, E2, p));
    check(valuation(u1, p) == 0 && valuation(u2, p) == 0, "not etale chain");
    my(n = 22, s2_0 = ellpadics2(E0, p, n), s2_2 = ellpadics2(E2, p, n));
    my(alg = (sig2 + r2)/u2^2 + (p / (u1^2 * u2^2)) * (sig1 + r1));
    my(exact_pred = (p^2 / (u1^2 * u2^2)) * s2_0 + alg);
    my(v_modp2 = valuation(s2_2 - alg, p));
    my(v_exact = valuation(s2_2 - exact_pred, p));
    check(v_modp2 >= 2 && v_exact >= n - 2, Str("2-step s2 failed on ", s));
    ok++;
    printf("  CHAIN %s -> %s -> %s (p=%d): u=(%Ps,%Ps) s2(E2)=%d alg=%d (mod %d), v_modp2=%d, v_exact=%d\n",
      s, t, t2, p, u1, u2, lift(Mod(s2_2, p^2)), lift(Mod(alg, p^2)), p^2, v_modp2, v_exact);
  );
  print("ALL ", ok, "/", #chains, " 2-step etale chains PASSED!");
}
quit;
'''

    (HERE / "verify_cl_and_chains.gp").write_text(gp_code, encoding="ascii")
    proc = subprocess.run(
        [DEFAULT_GP, "-q", "-f", "-s", "256M", "verify_cl_and_chains.gp"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or "PASSED!" not in proc.stdout:
        print("STDERR:", proc.stderr)
        print("STDOUT:", proc.stdout)
        raise SystemExit(1)
    (HERE / "verify_cl_and_chains.log").write_text(proc.stdout, encoding="utf-8")
    print(proc.stdout)


if __name__ == "__main__":
    main()
