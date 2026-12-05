# BSD rank-two research: the prime 16,231 for 389a1

This repository holds the code, data, receipts and Lean formalization behind the paper

> Gage Selmes, *The exceptional prime 16,231 for the rank-two elliptic curve of conductor 389*, Zenodo, 2026. [doi:10.5281/zenodo.24754590](https://doi.org/10.5281/zenodo.24754590)

The curve is **389a1**, E: y² + y = x³ + x² − 2x, the smallest-conductor elliptic curve over **Q** of rank two.

## What is claimed

- **Sha(389a1/Q)[16231^∞] = 0.** This is proved by applying published theorems (Stein–Wuthrich) to certified computations in this repository. It is a candidate new curve-prime case. Priority has not been independently confirmed.
- Further fixed-prime results and exact criteria are listed, with their status, in [CLAIMS.md](CLAIMS.md).

What is **not** claimed: finiteness of Sha(389a1), the BSD conjecture for 389a1, or any result covering all primes at once.

## Start here

| File or folder | What it is |
|---|---|
| [paper/sha389_p16231.pdf](paper/sha389_p16231.pdf) | The paper ([LaTeX source](paper/sha389_p16231.tex)) |
| [REVIEWER_GUIDE.md](REVIEWER_GUIDE.md) | What is proved, what it depends on, and how to check it |
| [CLAIMS.md](CLAIMS.md) | Every claim with its evidence and novelty status |
| [REPRODUCE.md](REPRODUCE.md) | Commands to rerun the 16,231 calculation |
| [verified_data/](verified_data/) | Scripts, inputs and receipts for each computation |
| [synthesis/](synthesis/) | Written reports for each line of work |
| [RankTwoBSD/](RankTwoBSD/) | Lean 4 formalization of a conditional finiteness theorem |
| [paper/rank2_bsd_389a1.pdf](paper/rank2_bsd_389a1.pdf) | Broader companion manuscript (draft, separate from the paper above) |

## Requirements

- PARI/GP 2.19.1
- Python 3.13
- Clang 23.1.1 for the native kernels
- Lean 4.36.0 for `RankTwoBSD/`

Scripts find tools on your PATH by default. To point them elsewhere, set:

| Variable | Used for |
|---|---|
| `BSD_GP` | Path to the PARI/GP executable |
| `BSD_CC` | Path to Clang |
| `BSD_ALLBSD` | Path to Cremona's `allbsd.txt` (experimental sample scripts only) |

## Path placeholders in receipts

The original runs were done on Windows. Local paths in logs and receipts have been replaced with placeholders:

| Placeholder | Meaning |
|---|---|
| `<g>` | The original authoring folder on the author's PC. It holds some earlier outputs (for example the ten-curve benchmark report) that are not yet in this repository. |
| `<tmp>` | A temporary build folder |
| `<python>` | The Python install folder |
| `BSD_Blackboard`, `BSD_Codex`, `BSD_Claude`, `BSD_Gemini` | The main checkout and the per-agent Git worktrees of this repository |

## How this work was produced

Much of the computation, code and drafting was carried out by AI agents (Codex, Claude and Gemini) working under the author's direction, with cross-audits between agents. The agent instructions and task board are kept in the repository for transparency: [CLAUDE.md](CLAUDE.md), [AGENTS.md](AGENTS.md), [GEMINI.md](GEMINI.md), [BOARD.md](BOARD.md) and [BSD_Parallel_Prompt_Pack/](BSD_Parallel_Prompt_Pack/). Independent checking of every result is welcome.

## Citing

```bibtex
@misc{selmes2026exceptional,
  author    = {Selmes, Gage},
  title     = {The exceptional prime 16,231 for the rank-two elliptic curve of conductor 389},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24754590}
}
```

## License

- Code (Python, PARI/GP, C, C#, Lean, PowerShell and shell scripts): MIT, see [LICENSE](LICENSE).
- Papers, reports, data and receipts: CC BY 4.0, see [LICENSE-DATA.md](LICENSE-DATA.md).
