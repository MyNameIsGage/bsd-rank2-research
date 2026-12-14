"""Exploration (<90 s): do the plus symbols of 234446a1 vanish identically at denominators 3^k?
Falsifiable question: is s(a/3^k) = 0 for all a, k <= 6?  Controls: l = 5, 7, 11, 13, 17 powers.
Note a_3 = -3 (3 is supersingular; a_3 = 0 mod 3)."""
import time
import fourier as F
t = time.time()
for l in (3, 5, 7, 11, 13, 17):
    k, out = 1, []
    while l ** k <= 3000:
        v, res = F.values(l ** k)
        out.append((k, int((v != 0).sum())))
        k += 1
    print(f"l={l} a_l={int(F.an_over_n(l)[l-1]*l)} nonzero counts by k: {out}")
print("seconds", round(time.time() - t, 1))
