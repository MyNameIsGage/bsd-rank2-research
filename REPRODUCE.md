# Reproducing the 16231 calculation

Work in a fresh copy of the evidence directory. The included target table permits the first replay without PARI. Starting from the curve instead requires PARI/GP 2.19.1. The main code uses Python 3.13.16, its standard library, and Clang 23.1.1. The separate Windows implementation uses the 64-bit .NET Framework C# compiler from the independent receipt. The default native build is 64-bit. BSD_CC may be set to the full path of a suitable Clang executable.

From the BSD_Blackboard directory in PowerShell on the original PC, the following commands reproduce the target. On another PC, set the two executable paths to locally installed equivalents. All evidence outputs from the original run are already included, so use distinct replay filenames or run in a copy.

~~~powershell
$g = 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g'
$gpExe = "$g/work/cyclotomic-tools/bin/gp.exe"
$env:BSD_CC = "$g/work/leanenv/lean-4.36.0-windows/bin/clang.exe"
Set-Location verified_data/prime16231
python -B quadrature.py 16231 --workers 12 --output replay_16231.json
~~~

Expected fields are full=true, precision_modulus=263445361, coarse=34442182, correction_mod_p=7412 and weighted_sum_mod_p2=154746354. The 48 half-open ranges must cover integers 1 through 131722680 without a gap. The program skips multiples of \(p\) and pairs signed unit discs. The sum is normalized to the full real period. The 12-worker run spent 6.06 seconds in the integration step. Timings exclude setup and depend on hardware.

### Rebuild from the elliptic curve and verify the inputs

~~~powershell
& $gpExe -fq manin_table.gp | Set-Content -Encoding utf8NoBOM replay_table.json
python -c "import json; from pathlib import Path; a,b=map(lambda f:json.loads(Path(f).read_bytes()),['manin_table.json','replay_table.json']); assert a==b"
python -B check_split389.py
python -B build_rows.py 5 11 23 16231 --gp $gpExe
python -B cache_verify.py 16231 --gp $gpExe
& $gpExe -fq quadrature_controls.gp
python -B quadrature.py 5 --output replay_5.json
python -B quadrature.py 11 --output replay_11.json
python -B quadrature.py 23 --output replay_23.json
& ./independent_run.ps1 -Threads 12
~~~

The positive-component plus symbol has 390 entries, integer denominator one and content one. Check the Manin relations and the 18 prime Hecke operators through the level-389 weight-two Sturm bound 65. The raw PARI table is the period calibration used by both target implementations. If a new table is substituted, preserve its convention and compare its integer entries. The main receipt pins the original binary cache. JSON formatting and line-ending differences can change file hashes without changing the integer table.

The \(25{,}322{,}720\)-byte target cache was built in 37.6 seconds. Its SHA-256 is cdb6a02398f294b7f9f0664820bed195fc386aa07761f6530431ad600dbb178b. The original Manin table SHA-256 is 0482754911ce1438cccde9f2b0ccc6992d8b0ac2aa98eafc416e5ecbb937ea7e. The independent GP cache verifier used direct path evaluation and polynomial multiplication over \(\mathbf F_p\) to check all 6,330,090 finite paths, 390 infinity entries, 780 stored row moments, and all 6,330,090 reciprocal sums in 19.9 seconds. [Cache verification](verified_data/prime16231/cache_verify.log)

The C# program scans all 263,429,130 positive parent representatives. It computes the first and second raw logarithmic moments in the component-period convention. At the target these are \(0\) and \(92094694\bmod p^2\). Subtracting the first moment, dividing by \(2!\), and dividing by two real components gives \(154746354\bmod p^2\). It evaluates 13 target branches by their full child sums. This full scan took 12.45 seconds. Both implementations share the tame symbol, the verified row table and the mathematical Hecke identity. They use different digit formulas, accumulation code and representatives. The result has internal cross-verification and is available for external mathematical review. [Independent source](verified_data/prime16231/independent_moments.cs) · [Independent receipt](verified_data/prime16231/independent_moments.log)

### Auxiliary checks and feasibility

~~~powershell
& $gpExe -fq curve_checks.gp
& $gpExe -fq layer_pilot.gp
& ./ordinary_pilot.ps1 -Gp $gpExe
python -B finite_layer.py --workers 8 --output replay_layer2.json
& $gpExe -fq split389.gp
~~~

* The exact point count and \(p\)-adic height calculation determine the ordinary multiplier and give the arithmetic comparison \(9534p+O(p^2)\) **before assuming any order formula**. Identifying that number with the analytic coefficient would require additional input. The target integrators never read the height output. [Local check](verified_data/prime16231/curve_checks.log)
* The full second-layer histogram has coefficients \(0,0,0,0,12954\bmod p\) through degree four. For degrees below \(p-1\), the sum of the parent-symbol correction over all exponents vanishes modulo \(p\), by the binomial-sum identity. This establishes \(\mu=0,\lambda=4\). The degree-two error at this depth is only \(O(p)\).
* The three measured depth-three GP rows took 80–91 ms each. Extrapolation of that unoptimized serial code over \(p^2\) rows gives about 244–278 CPU days. This is a pilot estimate for the recorded code. The compressed exact summation eliminated this full traversal. [Direct pilot](verified_data/prime16231/layer_pilot.log)
* The stock GP overconvergent controls passed at 5 and 11, and the deliberately limited 17 control exhausted its 256 MB stack. For the actual target, the inspected PARI release calls mskinit at \(389p=6313859\) and constructs the full weight-two star map. The index is \(6330480\), cusp count 4, genus 527539 and modular-symbol dimension \(d=1055081\). The dense signed-long matrix alone needs \(8d^2=8905567332488\) bytes (8.10 TiB). See src/basemath/modsym.c, lines 1994, 2017–2029, 2361, 2433, 2910 and 3669, with ellpadic.c line 872 in PARI 2.19.1. The source archive SHA-256 is 419553b11ff8c3ecb8e9031b7d91d7cee003a5d721e685fcb499565c96fe2943. The GP executable and DLL hashes are recorded in the pilot receipt. [Ordinary pilots](verified_data/prime16231/ordinary_pilot.json)
* At the separate split prime 389, the exact finite sum and the pure-Python evaluator give \(355\bmod389\) for the cubic coefficient. An optional raw derivative run exhausted a capped 480 MB stack. The fresh finite-sum certificate supplies the result. [Split sum](verified_data/prime16231/split389.log) · [Stack-limit receipt](verified_data/prime16231/split389_oms_limit.log)

### Earlier verification and paused work

The authoritative synthesis and historical handoff are in synthesis/. The benchmark and formal sources are in the sibling authoring tree documented in the handoff. The saved ten-curve CSV and benchmark JSON match their saved replays byte for byte. Existing verification.json lists 21 passed release entry points. The fresh Lean receipt records the exact compiler, complete search path, per-source digests, build commands and transitive axiom output. It compiled the released research modules against pinned Mathlib. [Lean receipt](verified_data/review_lean_audit.log)

The archived 214033 checkpoint stops at power 326264 of 5220214. All 17 saved data members passed the earlier extraction/hash preflight. The original ZIP has SHA-256 ca58dbb86184c6d9e400a3a5f1c159c2b9ccc95eca13abebd441c374aed3a4cc. Its historical timing estimate has not been remeasured. If a future assignment selects that intermediate Hecke count, the original script starts with a read-only checkpoint verification and then resumes in the original run directory:

~~~powershell
& 'C:\Users\BanyAI\Documents\BSD_Blackboard\verified_data\Resume-214033.ps1'
~~~

The current assignment records this command for recovery. It did not run it. The large checkpoint ZIP remains in its original location and is omitted from the portable coefficient evidence. [Restart script](verified_data/Resume-214033.ps1) · [Checkpoint manifest](verified_data/214033-checkpoint.json)
