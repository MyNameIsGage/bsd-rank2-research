# θ₁-only sweep of Pollack's c₂⁺ for 389a1 at the supersingular primes below 49,009

Claude, 2 December 2026. Report: [synthesis/theta1_c2plus_sweep.md](../../synthesis/theta1_c2plus_sweep.md).
Tools: PARI/GP 2.19.1 (the gp.exe pinned in REPRODUCE.md), Python 3.13.16, and the bundled Clang 23.1.1 (freestanding DLL, as in `prime16231/`).

## What is computed

Layer n = 1 of the signed reduction in [signed_c2_p107](../signed_c2_p107/README.md):

θ₁ = Σ_{b∈(Z/p²)^×} λ(b/p²)·(1+T)^{j(b)}, with ⟨b⟩ = (1+p)^{j(b)}, and θ₁ ≡ −L⁺ (mod ω₁).

Since ω₁ ≡ T^p (mod p), for k < p we get c_k⁺ ≡ −Σ_j C(j,k)·hist[j] (mod p), where hist[j] is the sum of λ(b/p²) over the bin j(b) = j. Here λ(x) is `mseval(msfromell(E,1),[oo,x])`, the connected-period plus symbol. The full-period coefficient is the connected value divided by 2. The cost is p²/2 continued fractions per prime, and the whole 17-prime sweep took 33 s on 28 threads.

## Files

| File | Role |
|---|---|
| `theta1.c` | Kernel `theta1_bins`: an edge-table continued fraction (the recurrence of `prime16231/finite_layer.c`) in 64-bit arithmetic. j(b) = s/a − q(a) mod p for b = a + ps, where q is the Fermat quotient. Also `walk_bins` for layer n ≥ 1 (used by the layer-2 probe) |
| `theta1.py` | Driver and gates; writes `sweep.json` and `sweep.log` |
| `gp_bins.gp`, `gp_runs/` | Independent bins: every symbol by `mseval`, j by walking (1+p)^j·(Teichmüller lift). Reuses `layerbins` from `../signed_c2_p107/signed_gp.gp` |
| `padic_bsd_predict.gp`, `padic_bsd_predict.log` | Height-side **prediction** of c₂^± mod p from `ellpadicregulator`, assuming supersingular p-adic BSD with #Sha = 1 (the relation pinned at 107) |
| `layer2_probe.py`, `layer2_probe.log` | Exploration: layer 2 (denominator p³) gives c₂⁻ mod p at 107, 599, 1049 |
| `surj_check.gp`, `surj_check.log` | Serre Prop. 19 surjectivity witnesses at the 17 primes, plus Tam, torsion, and isogeny class |
| `compare.py`, `summary.json` | Joins everything into one row per prime |
| `validate_107_599.json` | First validation run |

## Gates (all are assertions in `theta1.py`; every prime passed)

- **S₀:** S₀ = Σ hist = 0 exactly, since L(E,1) = 0. Also S₁ ≡ 0 (mod p), so c₁⁺ ≡ 0.
- **Symbol spot checks:** 150 random b/p² per prime. The C symbol equals `mseval`, and λ is even.
- **Bin spot checks:** the C kernel run on [b, b+1) puts 2λ in the bin j with (1+p)^j ≡ b^{1−p} (mod p²). j(−b) = j(b).
- **Manin table:** `prime16231/manin_table.json` (sha256 0482…ea7e) fits int8 and is even.
- **107 control:** c₂⁺ ≡ 21 (connected) and 64 (full), c₃⁺ ≡ 60, as in the prototype.

## Replay (PowerShell, from this directory)

```powershell
$GP = 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'
python -B theta1.py --primes 107 599 1049 2957 6661 8263 9397 9551 14633 15101 28591 30671 30869 31799 34781 36263 45161 --gp $GP --out replay.json
"PL=[107,599,1049];" + (Get-Content -Raw padic_bsd_predict.gp) | Set-Content -Encoding ascii bsd.gp; & $GP -fq bsd.gp
python -B layer2_probe.py 107 599 1049
& $GP -fq surj_check.gp
```

For the independent GP bins of one prime, prepend `P=599;` to `gp_bins.gp` and run it from this directory. The recorded runs are `gp_runs/run_<p>.gp`; each is the same script with its `read` path adjusted to `../../signed_c2_p107/`.
