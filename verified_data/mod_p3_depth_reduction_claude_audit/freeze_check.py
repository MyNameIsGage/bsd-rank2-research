"""Claude audit Exp 7, item 1: least e with C(y+p^e, r) = C(y, r) (mod p^3) for ALL integers y (y over a full period p^(m+4)),
i.e. F_r(eta) mod p^3 is constant on a-discs of depth d = e+1 (a mod p^d fixes eta mod p^(d-1)).  Claim: e = m+3, depth m+4, m = floor(log_p r)."""
from math import comb
import json
def ilog(r, p):
    m = 0
    while p ** (m + 1) <= r: m += 1
    return m
def frozen(p, r, e, mod=None):
    mod = mod or p ** 3; per = p ** (ilog(r, p) + 5)
    h = p ** e
    return all((comb(y + h, r) - comb(y, r)) % mod == 0 for y in range(per))
res = {}; bad = []
for p, rmax in ((3, 30), (5, 30), (7, 57)):
    for r in range(1, rmax + 1):
        m = ilog(r, p)
        e_min = next(e for e in range(0, m + 6) if frozen(p, r, e))
        depth = e_min + 1
        res[f"p{p}_r{r}"] = dict(m=m, least_depth=depth, claimed=4 + m)
        if depth != 4 + m: bad.append((p, r, depth, 4 + m))
        # mod p^2 analogue (the earlier theorem): depth 3 + m
        e2 = next(e for e in range(0, m + 6) if frozen(p, r, e, p ** 2))
        if e2 + 1 != 3 + m: bad.append(("mod p^2", p, r, e2 + 1, 3 + m))
print("mismatches:", bad)
print({k: v["least_depth"] for k, v in res.items() if k.split("_r")[1] in ("1","2","3","4","5","6","7","8","9","10","24","25","26","27","48","49","50")})
json.dump(dict(mismatches=bad, table=res), open("receipts/freeze_check.json", "w"), indent=1)
