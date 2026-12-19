# Depth-one Lean checks

[CONJECTURE / LEAD] Can the inverse group element and all maximal minors be handled modulo the cube of the augmentation variable, keeping the old strong ray condition on the Ota–Rubin route? Check by building the library and inspecting the exported proof dependencies.

[CONJECTURE / LEAD] Do the retained inverse-log bins reproduce the three independent depth-one controls and a zero row, including the half-normalization at 433a1/5? Recompute the bins from PARI with a worker timeout of 75 seconds, then check them in Lean. Test whether dropping the generator threshold from three to two would still kill every quadratic coefficient.
