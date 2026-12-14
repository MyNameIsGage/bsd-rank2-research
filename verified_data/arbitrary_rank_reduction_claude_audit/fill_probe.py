"""Probe: with direct Fourier lifts only for classes of cost <= CAP, how many classes do the
2-term, 3-term and conjugation relations reach?"""
import numpy as np, sys
from lifts import short_lifts, cost, cls, representatives, NCLS
c, d = short_lifts()
c0, d0 = representatives()
S = cls(-d0, c0)                 # x(c:d) = -x(-d:c)
U1 = cls(d0, -c0 - d0); U2 = cls(-c0 - d0, c0)   # x + x(U1) + x(U2) = 0
J = cls(-c0, d0)                 # plus part: x(c:d) = x(-c:d)
for CAP in map(float, sys.argv[1:]):
    known = np.maximum(cost(c), cost(d)) <= CAP
    dens = np.unique(np.concatenate([np.abs(c[known]), d[known]])); dens = dens[dens > 0]
    k0 = known.sum()
    for it in range(100):
        before = known.sum()
        known |= known[S] | known[J]
        known |= known[U1] & known[U2]
        if known.sum() == before:
            break
    print(f"CAP {CAP:.0e}: direct {k0}, after relations {known.sum()} / {NCLS}, "
          f"denominators {len(dens)}, total cost {int(cost(dens).sum()):.3e}")
