"""Replay every bin, moment and determinant from compact receipts, without GP or Clang."""
import hashlib
import json
from math import comb, isqrt
from pathlib import Path
import struct
import zlib

HERE = Path(__file__).resolve().parent


def read(label):
    return json.loads((HERE / (label + ".json")).read_bytes())


assert read("fricke")["stdout"] == ["fricke [389, 1, -1, [65, 65], 65]"]
primes = [48871,48883,48889]
assert [n for n in range(48870,48890) if all(n%d for d in range(2,isqrt(n)+1))] == primes
for p in [139] + primes:
    moment = read(f"moments-{p}")
    cubic = read(f"cubic-{p}")
    a = moment["ap"]
    payload = zlib.decompress((HERE / cubic["file"]).read_bytes())
    assert hashlib.sha256(payload).hexdigest() == cubic["uncompressed_sha256"]
    histogram = struct.unpack(f"<{p}i",payload)
    J = (-((pow(389,p-1,p*p)-1)//p))%p
    assert all(histogram[j] == histogram[(-J-j)%p] for j in range(p))
    fine = [sum(comb(j,k)*h for j,h in enumerate(histogram)) for k in range(4)]
    values = [v*pow(2*a*a,-1,p)%p for v in fine]
    assert values == cubic["coefficients_mod_q"]
    assert values[:3] == moment["coefficients_mod_q"]
    assert values[3] == ((-1-J*pow(2,-1,p))*values[2])%p
    assert fine[:2] == moment["moments"][:2]
    reduced = sum((comb(j,2)%p)*h for j,h in enumerate(histogram))
    assert (fine[2] if p == 139 else reduced) == moment["moments"][2]
    assert moment["moments"][3:] == [0,0,0,p*(p-1),0]
    assert [sum(row["moments"][k] for row in moment["chunks"]) for k in range(8)] == moment["moments"]
    if p == 139:
        continue
    result = read(f"result-{p}")
    c2 = values[2]
    R = result["normalized_regulator_mod_q2"]%p
    eps = (1-pow(a,-1,p))**2%p
    assert R and eps and c2 == R*eps%p and result["ratio"] == 1
    r,t,D,kr = result["frobenius"]
    assert D == t*t - 4*r and pow(D,(p-1)//2,p) == p-1 and kr == -1
    (r1,(u,v)), (r2,(x,y)) = result["saturation_rows"]
    assert r1 != r2 and (u*y-v*x)%p == result["saturation_determinant_mod_q"] != 0
print("PASS: 4 exact histograms, 3 ordinary prime certificates, 146782 reflection checks")
