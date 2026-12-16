"""Clean-room PARI/GP verification of the 4 depth-one regression controls in Audit.lean.
Does not import or read any code or CSV from BSD_Codex.
"""
import json
import os
import subprocess
from math import comb
from pathlib import Path

GP = os.getenv(
    "BSD_GP",
    str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"),
)

# Expected values from RankTwoBSD/Audit.lean lines 125-143
CONTROLS = [
    {
        "label": "389a1",
        "ainvs": "[0,1,1,-2,0]",
        "gens": "[[0,0],[1,0]]",
        "q": 7,
        "r": 281,
        "expected_bins": [0, -2, 2, 2, -2, 0, 0],
        "expected_h": 3,
    },
    {
        "label": "389a1",
        "ainvs": "[0,1,1,-2,0]",
        "gens": "[[0,0],[1,0]]",
        "q": 5,
        "r": 1171,
        "expected_bins": [-8, 8, -8, 4, 4],
        "expected_h": 3,
    },
    {
        "label": "433a1",
        "ainvs": "[1,0,0,0,1]",
        "gens": "[[0,1],[-1,1]]",
        "q": 5,
        "r": 10711,
        "expected_bins": [12, -29, 34, -29, 12],
        "expected_h": 4,
    },
    {
        "label": "389a1",
        "ainvs": "[0,1,1,-2,0]",
        "gens": "[[0,0],[1,0]]",
        "q": 5,
        "r": 1831,
        "expected_bins": [2, -8, -8, 2, 12],
        "expected_h": 0,
    },
]


def run_gp(code: str) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "256M"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=75,
        check=True,
    )
    if p.stderr.strip():
        raise RuntimeError(p.stderr)
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


def main() -> None:
    gp_lines = [
        "dlogz(z, zq, q) = for(k=0, q-1, if(zq^k == z, return(k))); error(\"bad z\");"
    ]
    for c in CONTROLS:
        gp_lines.append(
            f"""{{
E = ellinit({c['ainvs']});
q = {c['q']}; r = {c['r']};
aq = ellap(E, q); ar = ellap(E, r);
Er = ellinit({c['ainvs']}, r);
grp = ellgroup(Er);
ordEr = r + 1 - ar;
g = lift(znprimroot(r));
[M, s] = msfromell(E, 1);
D = denominator(s);
/* Compute exact fractional bin sums and integer numerator sums */
u = Mod(1, r);
Vnum = vector(q);
for(i = 0, r - 2,
  Vnum[1 + ((-i) % q)] += D * mseval(M, s, [oo, lift(u)/r]);
  u *= g
);
/* Check Kummer independence of P, Q in E(F_r)/qE(F_r) via Tate pairings */
[G1, G2] = ellgenerators(Er);
P = [Mod({c['gens']}[1][1], r), Mod({c['gens']}[1][2], r)];
Q = [Mod({c['gens']}[2][1], r), Mod({c['gens']}[2][2], r)];
T1 = ellmul(Er, G1, ellorder(Er, G1) / q);
T2 = ellmul(Er, G2, ellorder(Er, G2) / q);
zq = Mod(g, r)^((r - 1)/q);
e0 = ellweilpairing(Er, T1, T2, q);
c11 = dlogz(elltatepairing(Er, T1, P, q)^((r-1)/q), zq, q);
c12 = dlogz(elltatepairing(Er, T2, P, q)^((r-1)/q), zq, q);
c21 = dlogz(elltatepairing(Er, T1, Q, q)^((r-1)/q), zq, q);
c22 = dlogz(elltatepairing(Er, T2, Q, q)^((r-1)/q), zq, q);
detT = (c11*c22 - c12*c21) % q;
e0log = dlogz(e0, zq, q);
w2 = ((detT * lift(Mod(e0log, q)^(-1)))^2) % q;
print([q, r, E.disc, aq, ar, q+1-aq, ordEr, g, D, grp, Vnum, detT, e0log, w2]);
}}"""
        )

    out = run_gp("\n".join(gp_lines))
    assert len(out) == len(CONTROLS), f"Expected {len(CONTROLS)} lines, got {len(out)}: {out}"

    results = []
    for c, line in zip(CONTROLS, out):
        (
            q,
            r,
            disc,
            aq,
            ar,
            ordEq,
            ordEr,
            g,
            D,
            grp,
            Vnum,
            detT,
            e0log,
            w2,
        ) = json.loads(line)

        assert (r - 1) % q == 0 and (r - 1) % (q * q) != 0, "Not exact depth 1"
        assert len(grp) == 2 and grp[0] % q == 0 and grp[1] % q == 0, f"Not split: {grp}"
        assert all(v % D == 0 for v in Vnum), f"Non-integral normalized bins: {Vnum}, D={D}"
        bins = [v // D for v in Vnum]
        assert bins == c["expected_bins"], f"Bins mismatch: {bins} != {c['expected_bins']}"

        c0 = sum(bins) % q
        c1 = sum(j * b for j, b in enumerate(bins)) % q
        c2 = sum(comb(j, 2) * b for j, b in enumerate(bins)) % q
        assert c0 == 0, f"c0 != 0: {c0}"
        assert c1 == 0, f"c1 != 0: {c1}"
        assert c2 == c["expected_h"], f"c2 mismatch: {c2} != {c['expected_h']}"

        # Generator-change invariance: rescaling j -> u*j mod q multiplies c2 by u^2 mod q
        gen_scaling_ok = True
        for u in range(1, q):
            # Reindex bins by multiplying inverse log by u
            bins_u = [0] * q
            for j, b in enumerate(bins):
                bins_u[(u * j) % q] += b
            c0_u = sum(bins_u) % q
            c1_u = sum(j * b for j, b in enumerate(bins_u)) % q
            c2_u = sum(comb(j, 2) * b for j, b in enumerate(bins_u)) % q
            if c0_u != 0 or c1_u != 0 or c2_u != (u * u * c2) % q:
                gen_scaling_ok = False
        assert gen_scaling_ok, "Generator-change scaling failed"

        # Check universal ratio h / w^2 mod q (for 389a1: c_inf=2 -> -2; for 433a1: c_inf=1 -> -1)
        c_inf = 2 if disc > 0 else 1
        pred_h = (-c_inf * w2) % q
        assert pred_h == c2, f"Universal formula mismatch: pred={pred_h}, actual={c2}"

        rec = {
            "curve": c["label"],
            "q": q,
            "r": r,
            "disc": disc,
            "c_inf": c_inf,
            "a_q": aq,
            "ord_E_Fq": ordEq,
            "anomalous_at_q": (ordEq % q == 0),
            "a_r": ar,
            "E_Fr_group": grp,
            "fully_split_Eq": True,
            "v_q_r_minus_1": 1,
            "least_prim_root_g": g,
            "ms_denominator": D,
            "raw_numerator_bins": Vnum,
            "normalized_bins": bins,
            "raw_quadratic_sum": sum(comb(j, 2) * v for j, v in enumerate(Vnum)),
            "c0_mod_q": c0,
            "c1_mod_q": c1,
            "c2_mod_q": c2,
            "w_squared_mod_q": w2,
            "predicted_h_neg_cinf_w2": pred_h,
            "generator_scaling_invariant": gen_scaling_ok,
        }
        results.append(rec)
        print(
            f"[VERIFIED NUMERICALLY] {c['label']} (q={q}, r={r}, g={g}, D={D}, "
            f"anomalous={rec['anomalous_at_q']}, E(F_r)={grp}): "
            f"bins={bins}, (c0,c1,c2)=({c0},{c1},{c2}), w^2={w2}, -c_inf*w^2={pred_h}"
        )

    out_path = Path(__file__).resolve().parent / "cleanroom_controls.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
