"""Compare Table 1 (tab:exclusions) of paper/rank2_bsd_389a1.tex with verified_data/sw_exclusions/certificate.json
(Claude, 2026-12-01). For each row checks v = v_p(R_gamma) = v_p(c2) and u = c2/p^v mod p. Writes audit_table1.json."""
import json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
tex = open(os.path.join(ROOT, "paper", "rank2_bsd_389a1.tex"), encoding="utf-8").read()
blk = tex[tex.index(r"\label{tab:exclusions}"):tex.index(r"\end{tabular}", tex.index(r"\label{tab:exclusions}"))]
rows = []
for line in blk.splitlines():
    m = re.match(r"\s*(\w+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\w+)\s*&\s*(\d+)\s*&\s*(\d+)\s*&\s*(\d+)\s*\\\\", line)
    if m:
        g = m.groups()
        rows.append((g[0], int(g[1]), int(g[2]), int(g[3])))
        rows.append((g[4], int(g[5]), int(g[6]), int(g[7])))
cert = json.load(open(os.path.join(ROOT, "verified_data", "sw_exclusions", "certificate.json")))
Q = {(d["curve"], d["p"]): d for d in cert["qualified_pairs"]}
out = []
for curve, p, v, u in rows:
    d = Q.get((curve, p))
    if d is None:
        out.append(dict(curve=curve, p=p, found=False)); continue
    c2 = d["c2_mod_p_to_precision"]; prec = d["precision"]
    vc = 0; x = c2
    while x % p == 0 and vc < prec:
        x //= p; vc += 1
    uc = (c2 // p**vc) % p
    out.append(dict(curve=curve, p=p, v_tex=v, u_tex=u, v_reg=d["v_reg_gamma"], v_c2=d["v_c2"], u_cert=uc,
                    match=(v == d["v_reg_gamma"] == d["v_c2"] and u == uc)))
res = dict(table_rows=len(rows), certificate_pairs=len(Q), matched=sum(o.get("match", False) for o in out),
           missing_in_table=sorted(set(Q) - {(r[0], r[1]) for r in rows}), rows=out)
for o in out:
    print(o)
print({k: v for k, v in res.items() if k != "rows"})
json.dump(res, open(os.path.join(HERE, "audit_table1.json"), "w"), indent=1, default=str)
