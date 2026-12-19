#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "matplotlib>=3.9",
#   "numpy>=1.26",
# ]
# ///
"""Deterministic generator for Paper 1 (v3) vector figures (fig1–fig3).

Reads exclusively from committed, cross-audited repository receipts:
  - Fig 1: experiments/anomalous_prime_census/{census_table.csv,census_summary.json,exploratory_probes.json}
           & verified_data/exp8_codex_audit/pairs.csv
  - Fig 2: tools/hecke_row/benchmark.json
  - Fig 3: experiments/anomalous_kappa_anomaly/{sweep.csv,holdout.csv}

Usage:
  uv run paper/figures/generate_figures.py
  # or, if matplotlib & numpy are installed in the active environment:
  python -B paper/figures/generate_figures.py
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "legend.fontsize": 8.0,
        "legend.frameon": True,
        "legend.edgecolor": "#cccccc",
        "svg.fonttype": "path",
        "svg.hashsalt": "bsd-v3-paper1-figures",
        "pdf.fonttype": 42,
    })


def save_dual(fig: plt.Figure, stem: str, out_dir: Path, preview_dir: Path | None = None) -> None:
    pdf_path = out_dir / f"{stem}.pdf"
    svg_path = out_dir / f"{stem}.svg"
    fig.savefig(pdf_path, format="pdf", bbox_inches="tight", metadata={"CreationDate": None})
    fig.savefig(svg_path, format="svg", bbox_inches="tight", metadata={"Date": None})
    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview_dir / f"{stem}.png", format="png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def compute_distinct_exp8_counts() -> tuple[int, int, int]:
    """Compute distinct (label, p) totals from the cross-audited Exp 8 corpus."""
    census_dir = REPO_ROOT / "experiments" / "anomalous_prime_census"
    probes = json.loads((census_dir / "exploratory_probes.json").read_text(encoding="utf-8"))
    for key in (
        "probe1_p3_p5m5_rank2_10k",
        "probe2_nonoptimal_isogeny_iota0",
        "probe3_rank1_sha_p2_anomalous",
        "probe4_rank2_p3_both_10k_20k",
    ):
        assert probes[key]["criterion_pass_all"] is True, f"Probe {key} failed"

    pairs_csv = REPO_ROOT / "verified_data" / "exp8_codex_audit" / "pairs.csv"
    seen: set[tuple[str, int]] = set()
    with pairs_csv.open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            assert row["criterion_holds"] in ("True", "true", "1")
            seen.add((row["label"], int(row["p"])))

    # Cross-check against primary census + probe totals (30 primary r2_p3 overlap Probe 1)
    expected_distinct = (
        225
        + probes["probe1_p3_p5m5_rank2_10k"]["total"]
        - 30
        + probes["probe2_nonoptimal_isogeny_iota0"]["total"]
        + probes["probe3_rank1_sha_p2_anomalous"]["total"]
        + probes["probe4_rank2_p3_both_10k_20k"]["total_p3_10k_20k"]
    )
    total = len(seen)
    n_p3 = sum(1 for _, p in seen if p == 3)
    n_pge5 = sum(1 for _, p in seen if p >= 5)
    assert total == expected_distinct == 1178 and n_p3 == 913 and n_pge5 == 265, (
        total, expected_distinct, n_pge5, n_p3
    )
    return total, n_pge5, n_p3


def build_fig1(out_dir: Path, preview_dir: Path | None = None) -> None:
    census_dir = REPO_ROOT / "experiments" / "anomalous_prime_census"
    summary = json.loads((census_dir / "census_summary.json").read_text(encoding="utf-8"))
    with (census_dir / "census_table.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    assert summary["criterion_holds_all"] is True
    assert len(rows) == 225
    total_distinct, n_pge5, n_p3 = compute_distinct_exp8_counts()

    primes = [3, 5, 7, 11, 13]
    buckets = ["neither", "pure_regulator", "pure_local_torsion", "both"]

    counts: dict[tuple[int, int, str], int] = Counter()
    for row in rows:
        counts[(int(row["rank"]), int(row["p"]), row["bucket"])] += 1

    # Okabe-Ito colorblind-safe palette (darker tone for Rank 3)
    r2_colors = {
        "neither": "#56B4E9",
        "pure_regulator": "#E69F00",
        "pure_local_torsion": "#009E73",
        "both": "#CC79A7",
    }
    r3_colors = {
        "neither": "#0072B2",
        "pure_regulator": "#D55E00",
        "pure_local_torsion": "#006B4E",
        "both": "#882255",
    }

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.5, 5.1), gridspec_kw={"width_ratios": [1.55, 1.0]}
    )

    x = np.arange(len(primes))
    width = 0.36

    # Panel (a): Paired stacked bars (Rank 2 left, Rank 3 right)
    for rk, offset, palette, hatch in [
        (2, -width / 2 - 0.02, r2_colors, None),
        (3, +width / 2 + 0.02, r3_colors, "///"),
    ]:
        bottom = np.zeros(len(primes))
        for b in buckets:
            vals = np.array([counts[(rk, p, b)] for p in primes], dtype=float)
            if vals.sum() == 0:
                continue
            label_map = {
                "neither": f"neither (Rank {rk})",
                "pure_regulator": f"pure regulator (Rank {rk})",
                "pure_local_torsion": f"pure local torsion (Rank {rk})",
                "both": f"both (Rank {rk})",
            }
            bars = ax1.bar(
                x + offset,
                vals,
                width,
                bottom=bottom,
                color=palette[b],
                edgecolor="#222222",
                linewidth=0.65,
                hatch=hatch,
                label=label_map[b],
            )
            for xi, v, bot in zip(x + offset, vals, bottom):
                if v >= 1:
                    txt_color = "#ffffff" if (rk == 3 and b in ("neither", "pure_local_torsion", "both")) else "#111111"
                    ax1.text(
                        xi,
                        bot + v / 2.0,
                        f"{int(v)}",
                        ha="center",
                        va="center",
                        fontsize=7.8,
                        fontweight="bold",
                        color=txt_color,
                    )
            bottom += vals

    ax1.set_xticks(x)
    ax1.set_xticklabels([f"$p = {p}$" for p in primes])
    ax1.set_ylabel("Pair Count")
    ax1.set_ylim(0, 34)
    ax1.set_title("(a) Distribution of Mechanism Buckets by Prime $p$ and Rank", pad=10)
    ax1.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=True)

    # Panel (b): Fine drivers of the 21 primary v_p(kappa) >= 2 pairs
    drivers = summary["vK_ge_2_drivers"]
    driver_specs = [
        ("pure_reg_vR_ge_0", "Pure Reg.\n($v_p(R_\\gamma) \\geq 0$)", "#E69F00"),
        ("pure_tor_deep_chi", "Pure Tor.\n(Deep $\\chi$)", "#009E73"),
        ("both_mechanisms", "Both\nMechanisms", "#882255"),
    ]
    d_labels = [lbl for _, lbl, _ in driver_specs]
    d_vals = [int(drivers[k]) for k, _, _ in driver_specs]
    d_cols = [c for _, _, c in driver_specs]
    assert sum(d_vals) == int(summary["vK_ge_2_count"]) == 21

    bx = np.arange(len(driver_specs))
    bars2 = ax2.bar(bx, d_vals, width=0.52, color=d_cols, edgecolor="#222222", linewidth=0.7)
    for bar, val in zip(bars2, d_vals):
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            val + 0.35,
            f"{val}",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
        )

    ax2.set_xticks(bx)
    ax2.set_xticklabels(d_labels)
    ax2.set_ylabel("Count of $v_p(\\kappa) \\geq 2$ Pairs")
    ax2.set_ylim(0, 14.5)
    ax2.set_title("(b) Fine Drivers ($v_p(\\kappa) \\geq 2$) & Proof Scope", pad=10)
    ax2.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Updated callout box reflecting both Lean 4 (p >= 5) and patched analytic proof (p = 3, Katz s_2)
    note_text = (
        f"Lean 4 formalization: proved for $p \\geq 5$ (all ranks)\n"
        f"Analytic proof ($p = 3$): proved in Katz $s_2$-coords\n"
        f"Census: {total_distinct:,} distinct pairs "
        f"({n_pge5} $p\\geq 5$, {n_p3} $p=3$; 0 exceptions)"
    )
    ax2.text(
        0.5,
        0.96,
        note_text,
        transform=ax2.transAxes,
        ha="center",
        va="top",
        fontsize=7.9,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#f7f9fc", "edgecolor": "#4a6fa5", "linewidth": 0.8},
    )

    fig.tight_layout()
    save_dual(fig, "fig1_anomalous_census", out_dir, preview_dir)
    print(f"[fig1] OK: primary={len(rows)}, distinct={total_distinct} ({n_pge5} p>=5, {n_p3} p=3), vK>=2={d_vals}")


def build_fig2(out_dir: Path, preview_dir: Path | None = None) -> None:
    bench_path = REPO_ROOT / "tools" / "hecke_row" / "benchmark.json"
    data = json.loads(bench_path.read_text(encoding="utf-8"))
    cases = data["cases"]
    curves = list(cases.keys())

    cli_mib = [cases[c]["rows_summary"]["peak_process_kib"] / 1024.0 for c in curves]
    gp_mib = [cases[c]["direct_summary"]["peak_process_kib"] / 1024.0 for c in curves]
    cli_ms = [cases[c]["rows_summary"]["wall_ms"] for c in curves]
    gp_ms = [cases[c]["direct_summary"]["wall_ms"] for c in curves]

    x = np.arange(len(curves))
    width = 0.36
    c_cli = "#0072B2"
    c_gp = "#D55E00"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Panel (a): Peak RSS Memory (MiB, log scale)
    ax1.bar(x - width / 2, cli_mib, width, color=c_cli, edgecolor="#222222", linewidth=0.65, label="tools/hecke_row/ (CLI)")
    ax1.bar(x + width / 2, gp_mib, width, color=c_gp, edgecolor="#222222", linewidth=0.65, label="PARI/GP (Baseline)")
    ax1.set_yscale("log")
    ax1.set_ylim(8, 1600)
    ax1.set_xticks(x)
    ax1.set_xticklabels(curves)
    ax1.set_ylabel("Peak RSS Memory (MiB)")
    ax1.set_title("(a) Peak RSS Memory Footprint (log scale)", pad=10)
    ax1.grid(axis="y", which="major", linestyle="--", alpha=0.35, zorder=0)
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left")

    for xi, cm, gm in zip(x, cli_mib, gp_mib):
        ratio = gm / cm
        if ratio >= 1.5:
            ax1.text(
                xi + width / 2,
                gm * 1.16,
                f"{ratio:.1f}\u00d7",
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold",
                color="#9e3d00",
            )

    # Panel (b): Wall-Clock Runtime (ms, log scale)
    ax2.bar(x - width / 2, cli_ms, width, color=c_cli, edgecolor="#222222", linewidth=0.65, label="tools/hecke_row/ (CLI)")
    ax2.bar(x + width / 2, gp_ms, width, color=c_gp, edgecolor="#222222", linewidth=0.65, label="PARI/GP (Baseline)")
    ax2.set_yscale("log")
    ax2.set_ylim(80, 2200)
    ax2.set_xticks(x)
    ax2.set_xticklabels(curves)
    ax2.set_ylabel("Wall-Clock Runtime (ms)")
    ax2.set_title("(b) Wall-Clock Execution Time (log scale)", pad=10)
    ax2.grid(axis="y", which="major", linestyle="--", alpha=0.35, zorder=0)
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper left")

    for xi, ct, gt in zip(x, cli_ms, gp_ms):
        ratio = gt / ct
        y_top = max(ct, gt)
        color = "#005a8d" if ratio >= 1.0 else "#555555"
        ax2.text(
            xi,
            y_top * 1.14,
            f"{ratio:.2f}\u00d7",
            ha="center",
            va="bottom",
            fontsize=8.2,
            fontweight="bold" if ratio >= 1.0 else "normal",
            color=color,
        )

    fig.tight_layout()
    save_dual(fig, "fig2_hecke_row_benchmark", out_dir, preview_dir)
    ratios_mem = [round(g / c, 1) for c, g in zip(cli_mib, gp_mib)]
    ratios_time = [round(g / c, 2) for c, g in zip(cli_ms, gp_ms)]
    print(f"[fig2] OK: curves={curves}, mem_ratios={ratios_mem}, time_ratios={ratios_time}")


def build_fig3(out_dir: Path, preview_dir: Path | None = None) -> None:
    exp1_dir = REPO_ROOT / "experiments" / "anomalous_kappa_anomaly"
    rows = []
    for fn in ("sweep.csv", "holdout.csv"):
        with (exp1_dir / fn).open(encoding="utf-8") as f:
            rows.extend(csv.DictReader(f))

    vR_vals = [-2, -1, 0, 1]
    vK_vals = [0, 1, 2, 3, 4, 5]

    mats = {
        0: np.zeros((len(vR_vals), len(vK_vals)), dtype=int),
        1: np.zeros((len(vR_vals), len(vK_vals)), dtype=int),
    }
    failures = 0
    for row in rows:
        sp = int(row["split"])
        vR = int(row["vR"])
        vK = int(row["vK"])
        lhs = vK >= 1
        rhs = (vR >= -1) or (sp == 1)
        if lhs != rhs:
            failures += 1
        mats[sp][vR_vals.index(vR), vK_vals.index(vK)] += 1

    n_nonsplit = int(mats[0].sum())
    n_split = int(mats[1].sum())
    n_total = n_nonsplit + n_split
    assert failures == 0 and n_total == 982 and n_nonsplit == 798 and n_split == 184

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6))
    fig.suptitle(
        "Theorem Agreement Verification Matrix (Unified Sweep + Holdout)",
        fontsize=11.5,
        fontweight="bold",
        y=0.98,
    )

    panels = [
        (ax1, mats[0], "(a) Non-Split Pairs ($E(\\mathbb{Q}_p)[p] = 0$)", "Blues", False),
        (ax2, mats[1], "(b) Split Pairs ($E(\\mathbb{Q}_p)[p] \\neq 0$)", "Greens", True),
    ]

    for ax, mat, title, cmap_name, is_split in panels:
        display = np.log1p(mat.astype(float))
        vmax = float(np.log1p(mats[0].max()))
        ax.imshow(display, cmap=cmap_name, vmin=0.0, vmax=vmax, aspect="auto")

        # Highlight theorem-forbidden cells with subtle red dashed hatch
        for i, vR in enumerate(vR_vals):
            for j, vK in enumerate(vK_vals):
                val = int(mat[i, j])
                allowed = (vK >= 1) == ((vR >= -1) or is_split)
                if not allowed:
                    assert val == 0
                    rect = mpatches.Rectangle(
                        (j - 0.5, i - 0.5),
                        1.0,
                        1.0,
                        facecolor="#f8e6e6",
                        edgecolor="#c97a7a",
                        linewidth=0.6,
                        linestyle="--",
                        alpha=0.65,
                    )
                    ax.add_patch(rect)
                txt_color = "#ffffff" if display[i, j] > 0.55 * vmax else ("#999999" if val == 0 else "#111111")
                ax.text(
                    j,
                    i,
                    f"{val}",
                    ha="center",
                    va="center",
                    fontsize=9.2,
                    fontweight="bold" if val > 0 else "normal",
                    color=txt_color,
                )

        ax.set_xticks(range(len(vK_vals)))
        ax.set_xticklabels([f"$v_p(\\kappa) = {k}$" for k in vK_vals], fontsize=8.4)
        ax.set_yticks(range(len(vR_vals)))
        ax.set_yticklabels([f"$v_p(R_\\gamma) = {r}$" for r in vR_vals], fontsize=8.6)
        ax.set_title(title, pad=8)
        ax.set_xticks(np.arange(-0.5, len(vK_vals), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(vR_vals), 1), minor=True)
        ax.grid(which="minor", color="#cccccc", linestyle="-", linewidth=0.5)
        ax.tick_params(which="minor", bottom=False, left=False)

    banner = (
        f"Theorem Agreement (100% Verified): "
        f"$v_p(\\kappa) \\geq 1 \\Leftrightarrow v_p(R_\\gamma) \\geq -1\\ \\mathrm{{or}}\\ E(\\mathbb{{Q}}_p)[p] \\neq 0$\n"
        f"Verified on unified dataset ({n_total} pairs: {n_nonsplit} non-split, {n_split} split) with {failures} exceptions."
    )
    fig.text(
        0.5,
        0.02,
        banner,
        ha="center",
        va="bottom",
        fontsize=8.8,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#f4f6f9", "edgecolor": "#4a6fa5", "linewidth": 0.8},
    )

    fig.tight_layout(rect=(0.0, 0.13, 1.0, 0.93))
    save_dual(fig, "fig3_exp1_kappa_verification", out_dir, preview_dir)
    print(f"[fig3] OK: total={n_total} (nonsplit={n_nonsplit}, split={n_split}), failures={failures}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=OUT_DIR, help="Output directory for PDF/SVG figures.")
    parser.add_argument("--preview-dir", type=Path, default=None, help="Optional directory for 180-DPI PNG previews.")
    args = parser.parse_args()

    configure_style()
    args.outdir.mkdir(parents=True, exist_ok=True)
    build_fig1(args.outdir, args.preview_dir)
    build_fig2(args.outdir, args.preview_dir)
    build_fig3(args.outdir, args.preview_dir)
    print(f"All 3 figures written cleanly to {args.outdir}")


if __name__ == "__main__":
    main()
