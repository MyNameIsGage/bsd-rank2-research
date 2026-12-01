# Certified edge table for 53295337.a1

Run from the repository root using Python 3 and PARI/GP. The reconstruction reuses the repository's [prime-level Fourier certificate](../../refined_mt/53295337/README.md), including its two exact number-theoretic transforms and its period and rounding bounds. Pass the installed GP executable with `--gp` when needed.

```sh
python -B verified_data/length4_and_sw_extension/cochain/rebuild.py --gp gp --workers 14 --ntt-workers 10
python -B verified_data/length4_and_sw_extension/cochain/scalar_crosscheck.py
```

The local `cache/` holds 214 reusable prime-trace blocks, the native library, `paired_edges.i8` (one signed byte per residue modulo 53295337) and `inverses.u32` (one little-endian integer per residue, with entry zero equal to zero). Every GP subprocess has a 70-second deadline. The routine checks the two archived full-array hashes, the coefficient prefix, the rounding inequality and four historical cusp-bin controls. See [reconstruction receipt](receipt.json) and [timings for every GP interval](trace_runs.json).

The [scalar cross-check](scalar_crosscheck.json) uses ordinary integer Euclidean remainders and one representative from each pair of opposite units. The path for argument y returns the symbol at its inverse, up to simultaneous sign. Inversion negates each of the four logarithms modulo 3. Thus the quartic product has the same residue after inversion. The signed integer totals depend on the chosen logarithm representatives. Their residues give the analytic digits for the displayed primitive roots and the positive real Néron period.

At conductor 27 the nine direct Fourier values for the numerators 4^j distinguish the two path orientations at j = 3 and 6. The scalar replay checks both against the [independent interval calculation](../lower_bound/signed.json). See the [nine exact cusp values in both orientations](orientation27.json).
