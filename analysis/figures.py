"""Results figures for the README and the paper.

Run with ``make figures`` or ``python -m analysis.figures --all --outdir results/figures``.

Every number plotted is read from a CSV under ``results/``; nothing is typed into this file.

* Figure 1 (calc vs experiment) and Figure 4 (tautomer / pose breakdown) read
  ``results/headline_dg.csv`` and ``results/tautomer_breakdown.csv``. Those numbers are copied
  from the run reports in ``docs/`` and are real GROMACS + MBAR output.
* Figure 2 (cumulative dG along the lambda path) and Figure 3 (MBAR overlap matrices) need
  per-window numbers that only exist on the cluster. They read
  ``results/per_window/<campaign>__<leg>.cumulative.csv`` and ``...overlap.csv`` (format in
  ``results/per_window/README.md``). If a file is missing the figure is SKIPPED with a message;
  it is never drawn from estimated or placeholder data.

Units: kcal/mol, 298 K. Styling is plain matplotlib so the script runs on any clean clone.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PER_WINDOW = RESULTS / "per_window"

# Realistic one-replicate uncertainty used for the error bars in Figure 1. This is the upper end
# of the 0.3-0.5 kcal/mol range stated in the README, NOT a computed statistic; the MBAR sigma
# (0.04-0.06) only measures noise inside one run and is far too small to show as accuracy.
REALISTIC_SIGMA_KCAL = 0.5

# Okabe-Ito colours: colour-vision safe; every series also differs by marker, hatch or line style.
BLUE, ORANGE, GREEN, VERMILION, SKY, GREY, BLACK = (
    "#0072B2",
    "#E69F00",
    "#009E73",
    "#D55E00",
    "#56B4E9",
    "#6B6B6B",
    "#000000",
)

# Per-window legs. (file stem, label, is_water_leg). Stems must match the exported CSV names.
CAMPAIGNS = {
    "pilot": (
        "Phenol, Gln102 pocket (pilot)",
        [
            ("pilot__complex", "complex", False),
            ("pilot__ligand", "water", True),
        ],
    ),
    "his_phenol": (
        "Phenol, His102 pocket",
        [
            ("his_phenol__complex", "complex", False),
            # Water leg is the pilot's, reused unchanged (same ligand parameters).
            ("pilot__ligand", "water (pilot, reused)", True),
        ],
    ),
    "bromo": (
        "4-Bromoimidazole, His102 pocket",
        [
            ("bromo__T4_complex", "4-bromo, complex", False),
            ("bromo__T5i_complex", "5-bromo (i), complex", False),
            ("bromo__T5ii_complex", "5-bromo (ii), complex", False),
            ("bromo__T4_water", "4-bromo, water", True),
            ("bromo__T5_water", "5-bromo, water", True),
        ],
    ),
}
# Line look per leg. Colours match Figures 1 and 4: phenol blue, 4-bromo vermillion,
# 5-bromo sky blue; water legs grey and dashed with open markers.
LEG_LOOK = {
    "phenol_complex": dict(color=BLUE, marker="o", ls="-"),
    "water": dict(color=GREY, marker="s", ls="--"),
    "T4_complex": dict(color=VERMILION, marker="D", ls="-"),
    "T5i_complex": dict(color=SKY, marker="^", ls="-"),
    "T5ii_complex": dict(color=SKY, marker="v", ls=":"),
    "T4_water": dict(color=GREY, marker="D", ls="--"),
    "T5_water": dict(color=GREY, marker="^", ls="--"),
}
OVERLAP_LEGS = [
    ("pilot__complex", "Pilot phenol, complex"),
    ("pilot__ligand", "Pilot phenol, water"),
    ("his_phenol__complex", "His phenol, complex"),
    ("bromo__T4_complex", "4-bromo, complex"),
    ("bromo__T5i_complex", "5-bromo (i), complex"),
    ("bromo__T5ii_complex", "5-bromo (ii), complex"),
    ("bromo__T4_water", "4-bromo, water"),
    ("bromo__T5_water", "5-bromo, water"),
]
OVERLAP_FLAG = 0.03


def style() -> None:
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.labelsize": 9,
            "axes.titlesize": 9,
            "legend.fontsize": 8,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titlelocation": "left",
            "legend.frameon": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "savefig.dpi": 400,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def read_csv(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def panel_letter(ax, letter: str) -> None:
    ax.text(
        -0.16,
        1.04,
        letter,
        transform=ax.transAxes,
        fontsize=10,
        fontweight="bold",
        va="bottom",
        ha="left",
    )


# --------------------------------------------------------------------------- Figure 1
def fig_calc_vs_exp(rows: list[dict]):
    """Calculated vs experimental dG_bind with a y = x line and a +-1 kcal/mol band."""
    fig, ax = plt.subplots(figsize=(3.5, 3.5))
    lo, hi = -7.6, -2.8
    xs = np.array([lo, hi])
    ax.fill_between(xs, xs - 1, xs + 1, color="#E6E6E6", lw=0, zorder=0)
    ax.plot(xs, xs, color=GREY, lw=0.8, zorder=1)
    ax.text(-3.0, -3.35, "y = x", ha="right", va="top", fontsize=7, color=GREY)
    ax.text(-7.45, -6.3, "±1 kcal/mol", fontsize=7, color=GREY, ha="left", va="bottom")

    style_by_key = {
        "pilot_phenol": dict(marker="o", color=BLUE, mfc="white"),  # open: different temperature
        "his_phenol": dict(marker="s", color=BLUE, mfc=BLUE),
        "bromoimidazole": dict(marker="D", color=VERMILION, mfc=VERMILION),
    }
    labels = {  # short labels; pocket details go in the caption
        "pilot_phenol": ("Phenol, Gln102 pocket\n(pilot; exp. at 283 K)", (-7.45, -3.45)),
        "his_phenol": ("Phenol, His102 pocket", (-7.45, -4.75)),
        "bromoimidazole": ("4-Bromoimidazole,\nHis102 pocket", (-4.5, -6.72)),
    }
    for r in rows:
        x, y = float(r["dg_exp_kcal"]), float(r["dg_calc_kcal"])
        s = style_by_key[r["key"]]
        ax.errorbar(
            x,
            y,
            yerr=REALISTIC_SIGMA_KCAL,
            fmt=s["marker"],
            color=s["color"],
            mfc=s["mfc"],
            mec=s["color"],
            ms=6,
            mew=1.2,
            elinewidth=0.9,
            capsize=2.5,
            zorder=3,
        )
        text, (tx, ty) = labels[r["key"]]
        ax.annotate(
            text,
            (x, y),
            (tx, ty),
            fontsize=7,
            ha="left",
            va="center",
            arrowprops=dict(arrowstyle="-", color=GREY, lw=0.6, shrinkA=1, shrinkB=4),
        )
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("Experimental ΔG$_\\mathrm{bind}$ (kcal/mol)")
    ax.set_ylabel("Calculated ΔG$_\\mathrm{bind}$ (kcal/mol)")
    ax.set_title("Phenol binds too weakly,\nbromoimidazole too strongly")
    return fig


# --------------------------------------------------------------------------- Figure 4
def fig_tautomer_breakdown(rows: list[dict], itc: float):
    """Per-state dG_bind for 4-bromoimidazole; the combined value sits on the 4-bromo bar."""
    order = ["T4", "T5i", "T5ii", "T5", "combined"]
    by = {r["key"]: r for r in rows}
    missing = [k for k in order if k not in by]
    if missing:
        raise ValueError(f"tautomer_breakdown.csv lacks {missing}")
    look = {  # colour family = tautomer; hatch separates poses in greyscale
        "T4": dict(color=VERMILION, hatch=None),
        "T5i": dict(color="#9ECAE9", hatch="///"),
        "T5ii": dict(color="#9ECAE9", hatch="\\\\\\"),
        "T5": dict(color=SKY, hatch=None),
        "combined": dict(color="#3A3A3A", hatch=None),
    }
    fig, ax = plt.subplots(figsize=(3.05, 2.7))
    y = np.arange(len(order))[::-1].astype(float)
    y[-1] -= 0.35  # small gap before the combined bar
    for yi, k in zip(y, order, strict=True):
        v = float(by[k]["dg_bind_kcal"])
        ax.barh(
            yi,
            v,
            height=0.68,
            color=look[k]["color"],
            hatch=look[k]["hatch"],
            edgecolor="#333333",
            lw=0.6,
        )
        ax.text(
            v - 0.08,
            yi,
            f"{v:.2f}".replace("-", "\u2212"),
            ha="right",
            va="center",
            fontsize=7,
            bbox=dict(fc="white", ec="none", pad=1.5),
            zorder=4,
        )
    ax.axvline(itc, color=BLACK, lw=0.9, ls=(0, (4, 2)), zorder=3)
    ax.text(
        itc + 0.08,
        y[0] + 0.6,
        f"ITC {itc:.2f}".replace("-", "\u2212"),
        fontsize=7,
        ha="left",
        va="center",
    )
    ax.set_yticks(y, [by[k]["label"] for k in order])
    ax.set_xlim(-8.6, 0)
    ax.set_ylim(y[-1] - 0.6, y[0] + 0.85)
    ax.set_xlabel("ΔG$_\\mathrm{bind}$ (kcal/mol)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("The combined value is set by\nthe 4-bromo tautomer alone")
    return fig


# --------------------------------------------------------------------------- Figure 2
def per_window_path(stem: str, kind: str) -> Path:
    return PER_WINDOW / f"{stem}.{kind}.csv"


def load_cumulative(stem: str) -> dict[str, np.ndarray]:
    rows = read_csv(per_window_path(stem, "cumulative"))
    out = {
        k: np.array([float(r[k]) for r in rows]) for k in ("window", "dg_cum_kcal", "sigma_kcal")
    }
    if out["window"][0] != 0 or out["dg_cum_kcal"][0] != 0:
        raise ValueError(f"{stem}: cumulative curve must start at window 0 with dG 0")
    return out


def fig_cumulative():
    stems = {s for _, legs in CAMPAIGNS.values() for s, _, _ in legs}
    missing = sorted(s for s in stems if not per_window_path(s, "cumulative").exists())
    if missing:
        return None, missing
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.3), sharey=True)
    for ax, letter, (title, legs) in zip(axes, "abc", CAMPAIGNS.values(), strict=True):
        for stem, label, water in legs:
            look = LEG_LOOK[
                stem.split("__")[1]
                if stem.startswith("bromo")
                else ("water" if water else "phenol_complex")
            ]
            d = load_cumulative(stem)
            ax.errorbar(
                d["window"],
                d["dg_cum_kcal"],
                yerr=d["sigma_kcal"],
                label=label,
                color=look["color"],
                marker=look["marker"],
                ls=look["ls"],
                mfc="white" if water else look["color"],
                ms=3,
                lw=1.0,
                elinewidth=0.6,
            )
        ax.set_title(title)
        ax.set_xlabel("λ window")
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.3),
            fontsize=7,
            ncol=1 if len(legs) < 3 else 2,
            handlelength=2.2,
            columnspacing=1.0,
        )
        panel_letter(ax, letter)
    axes[0].set_ylabel("Cumulative ΔG, coupled → decoupled\n(kcal/mol)")
    fig.tight_layout(w_pad=0.6)
    return fig, []


# --------------------------------------------------------------------------- Figure 3
def load_overlap(stem: str) -> np.ndarray:
    m = np.loadtxt(per_window_path(stem, "overlap"), delimiter=",", comments="#", ndmin=2)
    if m.shape[0] != m.shape[1]:
        raise ValueError(f"{stem}: overlap matrix is {m.shape}, not square")
    if not np.allclose(m.sum(axis=1), 1.0, atol=1e-3):
        raise ValueError(f"{stem}: overlap matrix rows must sum to 1 (MBAR property)")
    return m


def fig_overlap():
    missing = [s for s, _ in OVERLAP_LEGS if not per_window_path(s, "overlap").exists()]
    if missing:
        return None, missing
    fig, axes = plt.subplots(2, 4, figsize=(7.0, 4.0))
    norm = LogNorm(vmin=1e-3, vmax=1.0)
    im = None
    for ax, letter, (stem, title) in zip(axes.flat, "abcdefgh", OVERLAP_LEGS, strict=True):
        m = load_overlap(stem)
        im = ax.imshow(np.clip(m, 1e-3, 1.0), norm=norm, cmap="viridis", origin="upper")
        n = m.shape[0]
        ticks = list(range(0, n, 10 if n > 20 else 5))
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.set_title(f"$\\bf{{{letter}}}$  {title}", fontsize=8)
        ax.spines[:].set_visible(True)
    fig.supxlabel("λ window", fontsize=9)
    fig.supylabel("λ window", fontsize=9)
    fig.tight_layout(rect=(0, 0, 0.9, 1))
    cax = fig.add_axes((0.915, 0.2, 0.015, 0.6))
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks([1e-3, OVERLAP_FLAG, 0.1, 1.0], labels=["≤0.001", "0.03", "0.1", "1"])
    cb.set_label(f"MBAR overlap (flag < {OVERLAP_FLAG})")
    return fig, []


# --------------------------------------------------------------------------- driver
def build_all(outdir: Path) -> dict[str, str]:
    """Write every figure whose inputs exist. Returns {figure: 'written' | 'SKIPPED: ...'}."""
    style()
    outdir.mkdir(parents=True, exist_ok=True)
    status = {}

    headline = read_csv(RESULTS / "headline_dg.csv")
    fig = fig_calc_vs_exp(headline)
    fig.savefig(outdir / "fig1_calc_vs_exp.png")
    plt.close(fig)
    status["fig1_calc_vs_exp"] = "written"

    itc = next(float(r["dg_exp_kcal"]) for r in headline if r["key"] == "bromoimidazole")
    fig = fig_tautomer_breakdown(read_csv(RESULTS / "tautomer_breakdown.csv"), itc)
    fig.savefig(outdir / "fig4_tautomer_breakdown.png")
    plt.close(fig)
    status["fig4_tautomer_breakdown"] = "written"

    for name, builder in (
        ("fig2_cumulative_dg", fig_cumulative),
        ("fig3_overlap_matrices", fig_overlap),
    ):
        fig, missing = builder()
        if fig is None:
            status[name] = (
                "SKIPPED: per-window data not in repo yet, missing "
                + ", ".join(f"results/per_window/{m}.*.csv" for m in missing)
                + " (export them on the cluster with analysis/export_per_window.py)"
            )
            continue
        fig.savefig(outdir / f"{name}.png")
        plt.close(fig)
        status[name] = "written"
    return status


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--all", action="store_true", help="build every figure (the only mode)")
    ap.add_argument("--outdir", type=Path, default=RESULTS / "figures")
    args = ap.parse_args(argv)
    if not args.all:
        ap.error("pass --all")
    for name, s in build_all(args.outdir).items():
        print(f"{name}: {s}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
