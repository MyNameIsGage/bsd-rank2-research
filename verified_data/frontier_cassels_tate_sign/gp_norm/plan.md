# Direct cyclic norm solver on 2834d1

Can PARI's relative norm solver initialize and find a verified norm preimage for the exact descent scalar? Present the degree-240 target field as one polynomial, pass the row-11 quintic as its cyclic extension of degree five, and try the generic solver with a hard 70-second process limit. Record the last completed stage. If initialization succeeds, convert the target and verify any proposed solution by a field norm in the original extension.

Does the smaller, generally non-Galois relative quintic over the degree-120 diagonal fixed field allow the same solver to initialize within 70 seconds? Use the verified absolute polynomial and scalar coordinates, pass flag zero, and check any candidate by its field norm.

After the initial reduced-field probe exhausted the 256 MB PARI stack, retry with the same verified inputs and a 1 GB stack under the same 70-second wall limit.
