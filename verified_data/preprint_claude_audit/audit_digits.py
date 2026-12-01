"""Recompute the h_r digits quoted in paper/rank2_bsd_389a1.tex and compare Table tab:blind with the
original blind-run rows (Claude, 2026-12-01). Uses the kernel of verified_data/kurihara_length2/mslib.py
(my own code; validated there on 11 board rows). Writes audit_digits.json."""
import csv, json, os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "kurihara_length2"))
import mslib

GP = sys.argv[1]
phi, inv = mslib.load_table(), mslib.inverse_table()


def gp(cmd):
    return subprocess.run([GP, "-q"], input=cmd + "\nquit\n", text=True, capture_output=True, check=True).stdout.strip()


# (q, r, g or None for least primitive root, manuscript digit, manuscript line)
ROWS = [(7, 38711, None, 6, "l.503/968"), (11, 2678941, None, 9, "l.503/969"), (13, 6016063, None, 6, "l.503/970"),
        (7, 1655123, None, 5, "l.968"), (11, 4080847, None, 9, "l.969"), (13, 8089693, None, 5, "l.970"),
        (7, 29827183, 28, 0, "l.491/979"), (7, 27992819, 28, 5, "l.979-980"), (5, 2715851, None, 3, "l.492-493"),
        (5, 13001, None, 0, "l.501"), (5, 116201, None, 3, "l.502")]
out = {"digits": [], "blind_table": []}
for q, r, g, doc, line in ROWS:
    elig = gp(f"E=ellinit([0,1,1,-2,0]); G=ellgroup(E,{r}); print([isprime({r}), ({r}-1)%({q}^2), #G==2 && G[2]%{q}==0, lift(znprimroot({r}))])")
    gg = g if g else int(elig.strip("[]").split(",")[3])
    S = mslib.witness(r, gg, q, phi, inv, nchunks=512)
    m = mslib.moments(S, q)
    row = dict(q=q, r=r, g=gg, eligibility=elig, moments=m, h=m[2], manuscript=doc, line=line, match=(m[2] == doc))
    print(row, flush=True)
    out["digits"].append(row)

# Table tab:blind (l.763-771) against the original blind CSVs
TAB = {"blindA_1325": [(78401, -110, 2, 2), (235789, -6824, 1, 1), (443941, 8192, 2, 2), (715303, -798, 0, 0),
                       (948053, 12720, 1, 1), (1315553, -11976, 1, 1)],
       "blindB_13120": [(165523, -294, 0, 0), (187573, 2026, 3, 1), (463247, 8015, 0, 0), (739117, 1680, 0, 0),
                        (949621, -743, 6, 2), (1314377, -728, 0, 0), (1367101, -47132, 6, 2), (1684327, -11992, 6, 2),
                        (2274287, 2007, 5, 4)]}
for name, rows in TAB.items():
    path = os.path.join(HERE, "..", "uniformity_claude_audit", f"{name}_rows.csv")
    data = {int(d["r"]): d for d in csv.DictReader(open(path))}
    for r, H, h, w2 in rows:
        d = data.get(r)
        if d is None:
            res = dict(curve=name, r=r, found=False)
        else:
            w = int(d["w"]) if d.get("w", "") not in ("", None) else None
            res = dict(curve=name, r=r, found=True, H_csv=int(d["H"]), h_csv=int(d["h"]), w_csv=w,
                       match=(int(d["H"]) == H and int(d["h"]) == h and (w is not None and (w * w) % 7 == w2)))
        print(res)
        out["blind_table"].append(res)
json.dump(out, open(os.path.join(HERE, "audit_digits.json"), "w"), indent=1)
print("digits match:", sum(x["match"] for x in out["digits"]), "/", len(out["digits"]),
      " blind rows match:", sum(x.get("match", False) for x in out["blind_table"]), "/", len(out["blind_table"]))
