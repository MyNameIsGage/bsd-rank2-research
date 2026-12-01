"""Calibrate the witness kernels on cross-audited board rows (Claude, 2026-12-01).
For each row: plain half-group sum vs Fricke-reduced sum (exact bins must coincide), and h_r against the
board value (synthesis/supersingular_ota_sweep.md, certificates table). Writes calibrate_witness.json."""
import json, os, subprocess, sys
import mslib

HERE = os.path.dirname(os.path.abspath(__file__))
GP = sys.argv[1]
ROWS = [(5, 13001, 3, 0), (5, 116201, 3, 3), (7, 38711, 7, 6), (11, 2678941, 2, 9), (13, 6016063, 3, 6),
        (17, 8080441, 7, 16), (19, 38078281, 7, 6), (23, 32884757, 2, 11), (31, 280446709, 2, 27),
        (29, 564252131, 2, 15)]
phi, inv = mslib.load_table(), mslib.inverse_table()
res = []
for q, r, g, h in ROWS:
    L = int(subprocess.run([GP, "-q"], input=f"print(znlog(Mod(389,{r}),Mod({g},{r})));quit\n", text=True,
                           capture_output=True, check=True).stdout)
    S1 = mslib.witness(r, g, q, phi, inv, nchunks=256)
    S2, info = mslib.witness_fricke(r, g, q, L, phi, inv, nchunks=256)
    row = dict(q=q, r=r, g=g, board_h=h, plain_moments=mslib.moments(S1, q), fricke_moments=mslib.moments(S2, q),
               bins_equal=S1 == S2, fixed_points=len(info["fixed"]), bins=S2)
    row["pass"] = row["bins_equal"] and row["fricke_moments"] == (0, 0, h)
    print({k: v for k, v in row.items() if k != "bins"}, flush=True)
    res.append(row)
json.dump(res, open(os.path.join(HERE, "calibrate_witness.json"), "w"), indent=1)
print("ALL PASS" if all(x["pass"] for x in res) else "FAILURES")
