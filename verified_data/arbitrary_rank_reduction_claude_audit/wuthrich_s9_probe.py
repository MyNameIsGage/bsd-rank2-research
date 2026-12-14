"""Probe for the Wuthrich (arXiv 1608.06423, p. 22) discrepancy: the paper prints
[1/27]^+ = [1/7]^- = 1, [1/7]^+ = 0 for 234446a1.  Question: what are all plus symbols with
denominator <= 40, and which small cusps have plus symbol +-1?  (Omega^+ = E.omega[1].)"""
import fourier as F
rows = {}
for m in range(1, 41):
    v, res = F.values(m)
    rows[m] = v
    ones = [a for a in range(m) if abs(v[a]) == 1]
    if m in (3, 9, 21, 27) or ones:
        print(f"m={m:2d} res={res:.0e} s(1/m)={v[1 % m]:+d} all-zero={not v.any()} first |s|=1 at a={ones[:6]}")
print("T3 at 1/9:", rows[27][1] + rows[27][10] + rows[27][19] + rows[3][1], "= a3*s(1/9) =", -3 * rows[9][1])
