"""
Independent functional-equation and layer-compatibility verifier for theta_389_D139_results.json.
Checks Theta((1+T)^-1 - 1) == + (1+T)^k * Theta(T) mod (q^n, T^q) across all 5 computed layers.
"""
import json
import math

def check_fe(poly, q, mod):
    deg = q
    def mul(a, b):
        r = [0]*deg
        for i in range(deg):
            for j in range(deg - i):
                r[i+j] = (r[i+j] + a[i]*b[j]) % mod
        return r
    tinv = [0] + [((-1)**k) % mod for k in range(1, deg)]
    pinv = [0]*deg
    cur = [1] + [0]*(deg-1)
    for k in range(deg):
        for j in range(deg):
            pinv[j] = (pinv[j] + poly[k]*cur[j]) % mod
        cur = mul(cur, tinv)
    hits = []
    for sgn in (1, -1):
        for k in range(mod):
            p1 = mul(poly, [math.comb(k, j) % mod for j in range(deg)])
            p1 = [(sgn * x) % mod for x in p1]
            if p1 == pinv:
                hits.append((sgn, k))
    return hits

def main():
    with open("verified_data/rank1_diagonal_integrality/theta_389_D139_results.json") as f:
        data = json.load(f)
    print("=== Functional Equation & Order-of-Vanishing Verification (389a1, K=Q(sqrt(-139))) ===")
    for key in ["q5_n2", "q5_n3", "q7_n2", "q11_n2", "q13_n2"]:
        r = data[key]
        q, n = r["q"], r["n_layer"]
        mod = q ** n
        poly = r["plus_s0_mod_qn"]
        assert poly[0] == 0 and poly[1] == 0, f"Order < 2 at {key}!"
        assert poly[2] % q != 0, f"v_q(c_2) != 0 at {key}!"
        hits = check_fe(poly, q, mod)
        assert len(hits) == 1 and hits[0][0] == 1, f"Unexpected FE hits at {key}: {hits}"
        print(f"  {key} (+s0) mod {mod:3d}: ord_T=2, v_q(c_2)=0, c_2={poly[2]:3d} (mod {q:2d} = {poly[2]%q}), FE=(+1, k={hits[0][1]})  PASS")
    # Layer compatibility at q=5
    a2 = data["q5_n2"]["plus_s0_mod_qn"]
    a3_mod25 = [c % 25 for c in data["q5_n3"]["plus_s0_mod_qn"]]
    assert a2 == a3_mod25
    k2 = check_fe(a2, 5, 25)[0][1]
    k3 = check_fe(data["q5_n3"]["plus_s0_mod_qn"], 5, 125)[0][1]
    assert k3 % 25 == k2
    print(f"  q=5 layer compatibility (n=3 mod 25 == n=2, k_3={k3} == k_2={k2} mod 25): PASS")

if __name__ == "__main__":
    main()
