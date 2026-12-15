"""Independent numerical symbol reconstruction and full polynomial translation."""
import hashlib
import json
import math
import re
import tempfile
from pathlib import Path

import numpy as np
from common import SIX, TIP, blob, gp, save


def sha(data):
    return hashlib.sha256(data).hexdigest()


def symbols(rec):
    p = rec["p"]
    d = max(v["depth"] for v in rec["higher_precision"].values())
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "fourier.txt"
        head = gp(f"""E=ellinit({rec['ainvs']}); N=ellglobalred(E)[1];
print([N,ellap(E,{p}),ellrootno(E),1+(E.disc>0),E.omega[1]])
V=ellan(E,ceil(6*sqrt(N)*{p**d}));
write("{path.as_posix()}", Str(V))
""")
        body = path.read_bytes()
    N, ap, sign, components, period = json.loads(head)
    assert N == int(rec["arithmetic"]["N"]) and sign == 1
    assert ap == int(rec["arithmetic"]["ap"]) and components == int(rec["arithmetic"]["cinf"])
    an = np.fromstring(body.strip()[1:-1], dtype=np.int32, sep=",").astype(float)
    assert len(an) == math.ceil(6*math.sqrt(N)*p**d)
    an /= np.arange(1, len(an)+1)
    tables = [{0: 0}]  # rank two
    residual = 0
    for j in range(1, d+1):
        m = p**j
        # Two unequal heights on the Fricke path. Sum residue classes in blocks.
        def real_sum(scale):
            n = m*math.ceil(5.2*math.sqrt(N)/scale)
            assert n <= len(an)
            vals = an[:n]*np.exp((-2*math.pi*scale/(m*math.sqrt(N)))*np.arange(1, n+1))
            return np.fft.rfft(np.roll(vals.reshape(-1, m).sum(axis=0), 1)).real

        left, right = real_sum(9/8), real_sum(8/9)
        table = {}
        for a in range(1, m):
            if a % p:
                b = pow(N*a, -1, m)
                t = 2*(left[min(a, m-a)] + sign*right[min(b, m-b)])/period
                residual = max(residual, abs(t-round(t)))
                table[a] = round(t)
        assert all(v == table[m-a] for a, v in table.items())
        if j >= 2:
            for a, v in tables[-1].items():
                assert sum(table[a+k*(m//p)] for k in range(p)) == ap*v-tables[-2][a % (m//p**2)]
        tables.append(table)
    assert residual < 1e-6
    return tables, ap, components


def scan(tables, ap, components, p, d):
    q = p**(d-1)
    m = p*q
    alpha, = [x for x in range(q) if x % p and (x*x-ap*x+p) % q == 0]
    # Kill Teichmueller factors by taking the (p-1)-st power.
    exponents = {pow(p+1, (p-1)*i, m): i for i in range(q)}
    bins = [0]*q
    for a, v in tables[d].items():
        i = exponents[pow(a, p-1, m)]
        bins[i] += alpha*v - tables[d-1][a % q]
    unit = pow(2*components*alpha**(d+1), -1, q)
    bins = [x*unit % q for x in bins]
    # Horner in 1+T, with no divisions or binomial coefficients.
    poly = []
    for b in reversed(bins):
        poly = [(u+v) % q for u, v in zip(poly+[0], [b]+poly)]
    def val(x):
        return sum(x % p**k == 0 for k in range(1, d))
    vals = list(map(val, poly))
    mu = min(vals)
    assert mu == min(map(val, bins))
    if d >= 4:
        assert mu < d-1
    return bins, poly, vals, [mu, vals.index(mu)]


def main():
    readme = blob(SIX+"README.md").decode()
    checks = {}
    for name, prefix in re.findall(r".(\w+\.json). \| .([0-9a-f]{16}).", readme):
        data = blob(SIX+name)
        digest = sha(data)
        row = dict(prefix=prefix, git=digest)
        if not digest.startswith(prefix):
            assert name == "cremona_rank2_sha_gt1.json"
            row["CRLF"] = sha(data.replace(b"\n", b"\r\n"))
            assert row["CRLF"].startswith(prefix)
        checks[name] = row
    assert len(checks) == 9
    claude = "4f6432933c81080cbdadde38026304a2603e3d64"
    old = json.loads(blob("verified_data/nontrivial_sha_rank2_claude_audit/receipts/iwasawa_scan.json", claude))
    results = {}
    for item in json.loads(blob(SIX+"summary_nontrivial_sha.json"))["curves"]:
        name = "receipt_"+item["id"]+".json"
        assert checks[name]["git"] == item["receipt_sha256"]
        rec = json.loads(blob(SIX+name))
        p = rec["p"]
        tabs, ap, components = symbols(rec)
        cid = re.sub("_c[23]_", "_", rec["id"])
        for d in range(3, len(tabs)):
            bins, poly, vals, pair = scan(tabs, ap, components, p, d)
            x, = [v for v in old if v["cid"] == cid and v["depth"] == d]
            assert pair == [x["mu_obs"], x["lambda_obs"]]
            assert poly[:12] == x["coeff_k_lt_12"] and vals[:20] == x["first_20_valuations"]
            assert poly[:2] == [0, 0] and poly[2] == item[f"c2_mod_p{d-1}"]
            if d >= 4:
                t = rec["higher_precision"][f"depth_{d}_mod_p{d-1}"]
                assert pair == [t["observed_mu"], t["observed_lambda"]]
                assert t["full_scan_degree"] == t["modulus"] == len(poly) == p**(d-1)
                assert t["min_bin_valuation"] == pair[0] and poly[:13] == t["c_full_mod_Q"]
                assert [v if v < d-1 else f">={d-1}" for v in vals[:13]] == t["c_full_valuations"]
                if d == 4:
                    assert item["c_vals_mod_p3"] == t["c_full_valuations"]
            results[f"{cid}_d{d}"] = dict(capped_pair=pair, all_zero=not any(poly),
                                           bins=bins, coefficients=poly)
        assert pair == [item["observed_mu"], item["observed_lambda"]]
        assert pair[0] == item["min_bin_valuation"]
        print(cid, pair)
    assert len(results) == len(old) == 14
    save("taylor.json", dict(peer=TIP, claude=claude, hashes=checks, scans=results))


if __name__ == "__main__":
    main()
