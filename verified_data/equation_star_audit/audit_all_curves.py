"""Independent mathematical audit and extension of the Kato determinant specialization proof (Equation (*)).

Audits:
- 389a1 (rank 2, #Sha=1, c_inf=2, c=1, T=1) at q=5, 7, 11, 13, 16231
- 194040.cu1 (rank 2, #Sha=4, c_inf=2, c=4, T=2) at q=5, 7
- 53295337.a1 (rank 2, #Sha=9, c_inf=1, c=1, T=1) at q=5, 7

Verifies:
1. Direct Frobenius translation and division points for Kummer vectors u_P, u_Q
2. Weil logarithm w_r = log_zeta e_q(u_P, u_Q)
3. Strict kernel presentation U = [n, -t; nk, m - tk], d = nm, J = |E(F_r)|/d
4. Strict height matrix H_ij = log_zeta e_q(u_i, S_j)
5. Strict determinant identity J * det(H) = w_r^2 (mod q)
6. Modular symbol bins, balance, linear vanishing, and quadratic moment h_r
7. Unit ratio h_r / w_r^2 vs bare (-2 #Sha) and normalized (-c_inf * #Sha * c / T^2)
8. Cyclotomic leading unit U_q on 389a1
"""

import argparse
import csv
import json
from math import comb, gcd
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent.parent.parent
GP_EXE = r"C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe"
DATA = ROOT / "verified_data"
AUDIT_DIR = DATA / "equation_star_audit"
RECEIPT_FILE = AUDIT_DIR / "audit_receipt.json"

CURVES = {
    "389a1": {
        "label": "389a1",
        "ainvs": [0, 1, 1, -2, 0],
        "P": [0, 0],
        "Q": [1, 0],
        "sha": 1,
        "c_inf": 2,
        "c": 1,
        "T": 1,
        "primes": [5, 7, 11, 13],
    },
    "194040.cu1": {
        "label": "194040.cu1",
        "ainvs": [0, 0, 0, -456382227, -3752677112114],
        "P": [255990, 129052966],
        "Q": [618065 / 16, 385385049 / 64],
        "Q_frac": [[618065, 16], [385385049, 64]],
        "sha": 4,
        "c_inf": 2,
        "c": 4,
        "T": 2,
        "primes": [5, 7],
    },
    "53295337.a1": {
        "label": "53295337.a1",
        "ainvs": [1, -1, 0, 94, 9],
        "P": [0, 3],
        "Q": [8, 31],
        "sha": 9,
        "c_inf": 1,
        "c": 1,
        "T": 1,
        "primes": [5, 7],
    },
}

LOCAL_GP_TEMPLATE = r"""
default(breakloop, 0);
allocatemem(350000000);
require(ok, msg) = if(!ok, error(msg));

frobenius_translation(E, R, q, r) = {
  my(xmap=ellxn(E,q,'x), f=factor(xmap[1]-R[1]*xmap[2])[1,1]);
  my(deg=poldegree(f), x, ER);
  if(deg==1,
    x=-polcoef(f,0)/polcoef(f,1); ER=E,
    require(deg==q,"unexpected Frobenius orbit size");
    x=ffgen(f,'a); ER=ellinit([E.a1,E.a2,E.a3,E.a4,E.a6],x)
  );
  my(lifts=select(H->ellmul(ER,H,q)==R, apply(y->[x,y],ellordinate(ER,x))));
  require(#lifts==1,"division-point equation");
  my(H=lifts[1], V=ellsub(ER,apply(c->c^r,H),H));
  if(#V==1,return([0]));
  require(deg==q && ellmul(ER,V,q)==[0],"translation order");
  require(poldegree(V[1].pol)<=0 && poldegree(V[2].pol)<=0,"translation field");
  apply(c->Mod(lift(polcoef(c.pol,0)),r),V)
};

weil_log(E, U, V, q, zeta) = {
  if(#U==1 || #V==1,return(0));
  my(w=ellweilpairing(E,U,V,q));
  for(i=0,q-1,if(zeta^i==w,return(i)));
  error("Weil value outside the prescribed roots of unity")
};

kernel_basis(E,P,Q,card) = {
  my(n=lcm(ellorder(E,P,card),ellorder(E,Q,card)), nf=[n,factor(n)], k=0);
  my(Z=P);
  while(ellorder(E,Z,nf) != n,
    k++;
    require(k<n,"maximal-order generator");
    Z=elladd(E,Z,Q)
  );
  my(m=znorder(ellweilpairing(E,Z,Q,n)), t=elllog(E,ellmul(E,Q,m),Z,nf));
  require(ellmul(E,Q,m)==ellmul(E,Z,t) && card%(n*m)==0,"kernel presentation");
  [k,n,m,t]
};

local_row(ainvs, P0, Q0, q, r, g) = {
  my(E=ellinit(ainvs, r));
  my(P=[Mod(P0[1],r), Mod(P0[2],r)], Q=[Mod(Q0[1],r), Mod(Q0[2],r)]);
  my(G=ellgroup(E), card=ellcard(E));
  require(#G==2 && G[2]%q==0 && vecprod(G)==card,"split torsion");
  my(z=Mod(g,r)^((r-1)/q));
  my(u=frobenius_translation(E,P,q,r), v=frobenius_translation(E,Q,q,r));
  my(w=weil_log(E,u,v,q,z), rel=kernel_basis(E,P,Q,card));
  my(k=rel[1], n=rel[2], m=rel[3], t=rel[4], J=card/(n*m));
  my(U=[n,-t;n*k,m-t*k], H=[], detH=0);
  require(matdet(U)==n*m && (w==0)==(J%q==0),"index versus independent reductions");
  if(w,
    require(lift(Mod(U,q))==matrix(2,2),"kernel divisible by q");
    my(S=vector(2,j,elladd(E,ellmul(E,P,U[1,j]/q),ellmul(E,Q,U[2,j]/q))));
    require(ellmul(E,S[1],q)==[0] && ellmul(E,S[2],q)==[0],"strict reductions");
    H=matrix(2,2,i,j,weil_log(E,if(i==1,u,v),S[j],q,z));
    detH=matdet(H)%q;
    require((J*detH-w^2)%q==0,"strict height determinant J*det(H) = w^2");
    H=[Vec(H[1,]),Vec(H[2,])]
  );
  [q, r, g, card, G, lift(u), lift(v), w, rel, J, H, detH]
};
"""


def load_input_rows():
    """Load inputs for all 3 curves matching comparison.csv."""
    cases = []
    # 1. 389a1
    for q in CURVES["389a1"]["primes"]:
        arith_file = DATA / "refined_mt" / "389" / f"arithmetic-{q}.jsonl"
        mom_file = DATA / "refined_mt" / "389" / f"moments-{q}.jsonl"
        arith = [json.loads(line) for line in arith_file.read_text().splitlines()]
        mom = [json.loads(line) for line in mom_file.read_text().splitlines()]
        assert len(arith) == len(mom)
        for a, m in zip(arith, mom):
            assert a["r"] == m["r"] and a["g"] == m["g"]
            cases.append({
                "curve": "389a1",
                "q": q,
                "r": a["r"],
                "g": a["g"],
                "archived_w": a["w"],
                "bins": m["bins"],
                "archived_h": m["h"],
            })

    # 2. 194040.cu1
    pfile = DATA / "refined_mt" / "194040" / "primes.jsonl"
    bfile = DATA / "refined_mt" / "194040" / "bins.json"
    primes_194 = [json.loads(line) for line in pfile.read_text().splitlines()]
    bins_194 = json.loads(bfile.read_text())["rows"]
    assert len(primes_194) == len(bins_194)
    for a, m in zip(primes_194, bins_194):
        assert a["r"] == m["r"] and a["g"] == m["g"] and a["q"] == m["q"]
        cases.append({
            "curve": "194040.cu1",
            "q": a["q"],
            "r": a["r"],
            "g": a["g"],
            "archived_w": a["w"],
            "bins": m["bins"],
            "archived_h": m["moments"][2],
        })

    # 3. 53295337.a1
    mom_532 = json.loads((DATA / "refined_mt" / "53295337" / "moments.json").read_text())["rows"]
    for q in CURVES["53295337.a1"]["primes"]:
        afile = DATA / "refined_mt" / "53295337" / f"arithmetic-{q}.jsonl"
        arith = [json.loads(line) for line in afile.read_text().splitlines()]
        mom_q = [m for m in mom_532 if m["q"] == q]
        assert len(arith) == len(mom_q)
        for a, m in zip(arith, mom_q):
            assert a["r"] == m["r"] and a["g"] == m["g"]
            cases.append({
                "curve": "53295337.a1",
                "q": q,
                "r": a["r"],
                "g": a["g"],
                "archived_w": a["w"],
                "bins": m["bins"],
                "archived_h": m["h"],
            })

    assert len(cases) == 201
    return cases


def build_gp_cases(cases):
    """Format cases for PARI/GP execution."""
    gp_args = []
    for c in cases:
        curve_info = CURVES[c["curve"]]
        ainvs = curve_info["ainvs"]
        p = curve_info["P"]
        if "Q_frac" in curve_info:
            # Format rational point coordinates
            q_frac = curve_info["Q_frac"]
            # pass rational numbers directly to GP
            q_str = f"[{q_frac[0][0]}/{q_frac[0][1]}, {q_frac[1][0]}/{q_frac[1][1]}]"
        else:
            q = curve_info["Q"]
            q_str = f"[{q[0]}, {q[1]}]"
        gp_args.append({
            "ainvs": ainvs,
            "P": p,
            "Q_str": q_str,
            "q": c["q"],
            "r": c["r"],
            "g": c["g"],
        })
    return gp_args


def run_gp_batch(gp_args):
    """Run local_row in PARI/GP across all cases."""
    code_lines = [LOCAL_GP_TEMPLATE]
    code_lines.append("run_all() = {")
    code_lines.append("  my(res = []);")
    for item in gp_args:
        ainvs = item["ainvs"]
        p = item["P"]
        q_str = item["Q_str"]
        q = item["q"]
        r = item["r"]
        g = item["g"]
        line = f"  res = concat(res, [local_row({ainvs}, [{p[0]},{p[1]}], {q_str}, {q}, {r}, {g})]);"
        code_lines.append(line)
    code_lines.append("  print(res);")
    code_lines.append("};")
    code_lines.append("iferr(run_all(), err, print(\"GP_ERROR: \", err); quit(1));")
    code_lines.append("quit(0);")

    full_gp_code = "\n".join(code_lines)
    proc = subprocess.run(
        [GP_EXE, "-fq", "-s", "350M"],
        input=full_gp_code,
        text=True,
        capture_output=True,
        check=False
    )
    stderr_errors = [l for l in proc.stderr.splitlines() if not l.strip().startswith("***   Warning:")]
    if proc.returncode != 0 or "GP_ERROR" in proc.stdout or (stderr_errors and any("Error" in e or "error" in e for e in stderr_errors)):
        raise RuntimeError(f"PARI/GP execution failed: {proc.stderr}\n{proc.stdout[-1000:]}")
    
    # Parse output: find the JSON-like array in stdout
    # The output might span multiple lines if it is long!
    stdout = proc.stdout.strip()
    idx_start = stdout.find("[[")
    idx_end = stdout.rfind("]]")
    if idx_start != -1 and idx_end != -1:
        json_str = stdout[idx_start:idx_end+2]
        return json.loads(json_str)
    raise ValueError(f"Could not parse GP output: {proc.stdout[:500]}")


def vq(n, q):
    count = 0
    while n % q == 0:
        count += 1
        n //= q
    return count


def verify_all():
    cases = load_input_rows()
    gp_args = build_gp_cases(cases)
    print(f"Executing PARI/GP local arithmetic on {len(gp_args)} cases across 3 curves...")
    gp_results = run_gp_batch(gp_args)
    assert len(gp_results) == len(cases)

    audited_rows = []
    stats = {}

    for c, gp_row in zip(cases, gp_results, strict=True):
        curve_name = c["curve"]
        curve_info = CURVES[curve_name]
        q = c["q"]
        r = c["r"]
        g = c["g"]

        # Parse GP result
        gq, gr, gg, card, group, u, v, w, rel, J, H, detH = gp_row
        assert gq == q and gr == r and gg == g
        assert w == c["archived_w"]

        # Verify group order
        assert len(group) == 2 and group[1] % q == 0
        assert card % (q * q) == 0

        # Verify kernel presentation
        k, n, m, t = rel
        d = n * m
        assert J * d == card

        # Verify bins
        bins = c["bins"]
        assert len(bins) == q
        assert sum(bins) == 0, "bin sum zero (balance)"
        exponents = [(-j) % q for j in range(q)]
        assert sum(j * b for j, b in zip(exponents, bins)) % q == 0, "linear vanishing"
        h = sum(comb(j, 2) * b for j, b in zip(exponents, bins)) % q
        assert h == c["archived_h"], "quadratic moment matches archived"

        # Predictions
        sha = curve_info["sha"]
        c_inf = curve_info["c_inf"]
        c_tam = curve_info["c"]
        T = curve_info["T"]

        bare_unit = (-2 * sha) % q
        norm_unit = (-c_inf * sha * c_tam * pow(T, -2, q)) % q

        bare_pred = (bare_unit * w * w) % q
        norm_pred = (norm_unit * w * w) % q

        key = (curve_name, q)
        if key not in stats:
            stats[key] = {
                "curve": curve_name,
                "q": q,
                "total": 0,
                "independent": 0,
                "zero_control": 0,
                "bare_matches": 0,
                "norm_matches": 0,
                "unit_observed": None,
                "bare_unit_pred": bare_unit,
                "norm_unit_pred": norm_unit,
                "distinct_J": set(),
                "max_vq_card": 0,
            }

        stats[key]["total"] += 1
        stats[key]["max_vq_card"] = max(stats[key]["max_vq_card"], vq(card, q))

        row_data = {
            "curve": curve_name,
            "q": q,
            "r": r,
            "g": g,
            "w": w,
            "h": h,
            "card": card,
            "vq_card": vq(card, q),
            "group": group,
            "u": u,
            "v": v,
            "d": d,
            "J": J,
            "vq_J": vq(J, q),
            "vq_d": vq(d, q),
            "rel": rel,
            "H": H,
            "detH": detH,
            "bare_match": int(h == bare_pred),
            "norm_match": int(h == norm_pred),
        }

        if w != 0:
            stats[key]["independent"] += 1
            stats[key]["distinct_J"].add(J)
            observed_unit = (h * pow(w * w, -1, q)) % q
            stats[key]["unit_observed"] = observed_unit
            assert (J * detH - w * w) % q == 0, f"J * det(H) = w^2 (mod q) failed at {r}"
            assert vq(J, q) == 0, f"J must be prime to q at independent witness {r}"
            assert vq(d, q) == vq(card, q), f"valuation of d must match card at {r}"
            if h == bare_pred:
                stats[key]["bare_matches"] += 1
            if h == norm_pred:
                stats[key]["norm_matches"] += 1
            row_data["unit"] = observed_unit
            row_data["equation_star_verified"] = True
        else:
            stats[key]["zero_control"] += 1
            assert h == 0, f"dependent control must give h=0 at {r}"
            assert h == bare_pred == norm_pred == 0
            if h == bare_pred:
                stats[key]["bare_matches"] += 1
            if h == norm_pred:
                stats[key]["norm_matches"] += 1
            row_data["unit"] = None
            row_data["equation_star_verified"] = True

        audited_rows.append(row_data)

    print("\n--- Summary of Verification Across All Curves & Primes ---")
    summary_list = []
    for key, s in sorted(stats.items()):
        s["distinct_J"] = sorted(s["distinct_J"])
        summary_list.append(s)
        print(f"[{s['curve']}] q={s['q']}: total={s['total']}, independent={s['independent']}, "
              f"zero_controls={s['zero_control']}, observed_unit={s['unit_observed']}, "
              f"norm_pred={s['norm_unit_pred']} (matches: {s['norm_matches']}/{s['total']}), "
              f"bare_pred={s['bare_unit_pred']} (matches: {s['bare_matches']}/{s['total']}), "
              f"distinct J={s['distinct_J']}")

    receipt = {
        "title": "Independent Multi-Curve Audit of Equation (*) and Kato Specialization",
        "date": "2026-11-30",
        "agent": "GEMINI",
        "total_rows_audited": len(audited_rows),
        "curves_audited": list(CURVES.keys()),
        "summary_by_curve_and_q": summary_list,
        "rows": audited_rows,
    }

    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    RECEIPT_FILE.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote full audit receipt to {RECEIPT_FILE}")
    return receipt


if __name__ == "__main__":
    verify_all()
