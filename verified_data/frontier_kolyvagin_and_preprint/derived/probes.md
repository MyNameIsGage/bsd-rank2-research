# Derived Heegner-class tests

The following tests were specified before running the new computations. Each PARI/GP process has an 80-second wall-clock timeout.

1. Does the rank-one generator from the fourth component of `ellrank` reduce into 3 times the local group at 17, while it survives at 5 and modulo 5 at 19? Test other auxiliary primes as controls.
2. Can a product over just one complex orbit recover the primitive cubic or quintic directly, bypassing the failed low-precision squared polynomial? Compare two independent precisions, record coefficients and tail controls, and check the resulting exact candidate against the previous reconstruction. Does a good reduction detect nondivisibility of the quintic point?
3. Does the cubic for the conductor-17 derivative admit a global 3-division point over its coordinate field? Test divisibility using the exact multiplication map.
4. Can a nonzero reduction at one auxiliary prime be transferred to the class indexed by that prime using the twist generator, the finite–singular relations and global reciprocity? Test the local inputs against Stein's finite-characteristic results. Include a different discriminant or coefficient prime as control.
5. For the recognised quintic orbit at conductor 19, does the multiplication-by-five pullback after translating by the rational point (0,0) minus (1,0) have a quintic factor? A factor and a field-of-definition check would identify the scalar up to sign for this orbit; the generator-independent class statement concerns its line.
6. Does the independent rank-one Heegner-point finder supply the missing rational point in the auxiliary discriminant -67 control? Compare exact membership and use a saturation step if a point is available.
