"""Binding free energy and diagnostics for T4L production runs.

    envs/multistate-abfe/bin/python -m analysis.pilot_dg

Reads ``06_prod_pilot/{complex,ligand}/lambda.NN/`` under the data root and writes
``06_prod_pilot/results.json`` and ``06_prod_pilot/figures/``. It stops on anything
unexpected (missing or short window, wrong lambda state, ΔG_confine mismatch).

For a complex-only run use --data PATH/06_prod_phenol --reuse-water
PATH/06_prod_pilot/results.json --restraints PATH/05_restraints_phenol/restraints.json.
Outputs then go directly under --data, never alongside the reused water file.

For 4 ns runs use --leg-dir PATH/LEG, adding --water-leg PATH/WATER and
--restraints FILE for a complex. The water leg is analysed separately once.

Two environment notes. In the analysis env jax is installed but cannot import
(NumPy ABI mismatch), so it is hidden and pymbar uses its NumPy solver. That env
has no MDAnalysis, so the cavity-water step re-runs this file with the
``abfe-setup`` interpreter (``--cavity-worker``).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import statistics
import subprocess
import sys
from pathlib import Path

import numpy as np

# Site-specific locations come from the environment (or --data / --mda-python).
DATA = Path(os.environ.get("ABFE_PILOT_DATA", "abfe-pilot"))
MDA_PYTHON = os.environ.get("ABFE_MDA_PYTHON", sys.executable)
REPO = Path(__file__).resolve().parents[1]

T_K = 298.0
BURN_PS = 200.0
PROD_PS = 2000.0
FRAME_PS = 0.1  # nstdhdl = 50 at 2 fs
EXPECTED_CONFINE = 7.199
OVERLAP_MIN = 0.03
LEGS = ("ligand", "complex")
CAVITY_WINDOWS = (0, 16, *range(25, 34))


def stop(msg: str):
    sys.exit(f"STOP: {msg}")


def _import_estimators():
    sys.modules["jax"] = None  # see module docstring
    import alchemlyb
    import pymbar
    from loguru import logger

    logger.disable("alchemlyb")
    return alchemlyb, pymbar


def schedule(leg: str) -> list[tuple[float, float, float]]:
    """Expected (coul, vdw, bonded) state of each window, from the YAML."""
    import yaml

    s = yaml.safe_load((REPO / "config/lambda_schedules.yaml").read_text())[leg]
    return list(zip(s["coul_lambdas"], s["vdw_lambdas"], s["bonded_lambdas"], strict=True))


def _state(names, values) -> tuple[float, float, float]:
    d = {n.removesuffix("-lambda"): float(v) for n, v in zip(names, values, strict=True)}
    return tuple(round(d.get(k, 0.0), 6) for k in ("coul", "vdw", "bonded"))


def check_window(u_nk, leg: str, w: int, states) -> None:
    names = list(u_nk.index.names)[1:]
    sampled = {_state(names, i[1:]) for i in u_nk.index.unique()}
    if sampled != {states[w]}:
        stop(f"{leg} window {w}: sampled state {sampled}, YAML says {states[w]}")
    cols = [_state(names, c) for c in u_nk.columns]
    if cols != states:
        stop(f"{leg} window {w}: dH/dl columns do not match the YAML schedule: {cols}")


def load_leg(leg: str, root: Path, *, directory=None, duration=PROD_PS) -> list:
    from alchemlyb.parsing.gmx import extract_u_nk

    states = schedule(leg)
    out = []
    for w in range(len(states)):
        d = (directory or root / leg) / f"lambda.{w:02d}"
        if directory and (not (d / "COMPLETE").is_file() or (d / "FAILED").exists()):
            stop(f"{d} not cleanly complete")
        for f in ("prod.gro", "dhdl.xvg"):
            if not (d / f).is_file():
                stop(f"{d / f} is missing")
        u = extract_u_nk(str(d / "dhdl.xvg"), T=T_K)
        # alchemlyb returns pandas nullable Float64, which NumPy ufuncs reject.
        u = u.astype("float64")
        for name in u.index.names:
            u.index = u.index.set_levels(
                u.index.levels[u.index.names.index(name)].astype("float64"), level=name
            )
        t = times(u)
        n = round(duration / FRAME_PS) + 1
        if len(t) != n or not np.allclose(np.diff(t), FRAME_PS, atol=1e-3):
            stop(f"{leg} window {w}: expected {n} frames {FRAME_PS} ps apart, got {len(t)}")
        if directory and (not np.allclose(t, np.arange(n) * FRAME_PS, atol=1e-3, rtol=0)
                          or not np.isfinite(u.to_numpy()).all()):
            stop(f"{d} invalid times or nonfinite reduced potentials")
        check_window(u, leg, w, states)
        out.append(u)
    return out


def times(df):
    return df.index.get_level_values("time").to_numpy()


def decorrelate(dfs: list) -> list:
    from alchemlyb.preprocessing.subsampling import decorrelate_u_nk

    return [decorrelate_u_nk(d, method="dE", remove_burnin=False) for d in dfs]


def fit(dfs: list):
    alchemlyb, _ = _import_estimators()
    from alchemlyb.estimators import MBAR

    return MBAR().fit(alchemlyb.concat(dfs))


def endpoint(est, kT: float) -> tuple[float, float]:
    return float(est.delta_f_.iloc[0, -1]) * kT, float(est.d_delta_f_.iloc[0, -1]) * kT


def sample_diagnostics(leg, prod, kept, figdir, label=None):
    import matplotlib.pyplot as plt
    from alchemlyb.preprocessing.subsampling import u_nk2series
    from pymbar.timeseries import statistical_inefficiency

    rows = []
    for w, (df, sub, state) in enumerate(zip(prod, kept, schedule(leg), strict=True)):
        # Same adjacent energy difference and PyMBAR estimator as decorrelate_u_nk.
        g = float(statistical_inefficiency(u_nk2series(df, method="dE")))
        if len(sub) != math.ceil(len(df) / math.ceil(g)):
            stop(f"{leg} {w}: retained count inconsistent with conservative subsampling")
        coul, vdw, bonded = state
        rows.append({
            "window": w, "bonded": bonded, "coul": coul, "vdw": vdw, "g": g,
            "tau_ps": (g - 1) * FRAME_PS / 2, "kept": len(sub), "below_100": len(sub) < 100,
        })
    leg = label or leg
    with (figdir.parent / f"samples_{leg}.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.bar(range(len(rows)), [r["kept"] for r in rows],
           color=["firebrick" if r["below_100"] else "steelblue" for r in rows])
    ax.axhline(100, ls="--", color="black", lw=1)
    ax.set(yscale="log", xlabel="Window", ylabel="Samples kept", xticks=range(len(rows)),
           title=f"{leg}: conservative subsampling after {BURN_PS:g} ps")
    fig.tight_layout()
    fig.savefig(figdir / f"samples_{leg}.png", dpi=150)
    plt.close(fig)
    return rows


def convergence(kept, kT, full):
    # alchemlyb 2.1's forward_backward_convergence drops len(df) % 10 samples
    # even at 100%, including entire windows with fewer than ten kept samples.
    curves = {"Forward": [], "Backward": [], "Forward_Error": [], "Backward_Error": []}
    for i in range(1, 11):
        sizes = [max(1, len(d) * i // 10) for d in kept]
        for direction in ("Forward", "Backward"):
            if i == 10:
                value, sigma = full
            else:
                chunks = [d.iloc[:n] if direction == "Forward" else d.iloc[-n:]
                          for d, n in zip(kept, sizes, strict=True)]
                value, sigma = endpoint(fit(chunks), kT)
            curves[direction].append(value)
            curves[direction + "_Error"].append(sigma)
    return curves


def analyse_leg(leg: str, raw: list, figdir: Path, *, label=None) -> dict:
    alchemlyb, _ = _import_estimators()
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from alchemlyb.estimators import BAR

    from analysis.units import kT_kcal

    kT = kT_kcal(T_K)
    prod = [d[times(d) - times(d).min() >= BURN_PS - 1e-6] for d in raw]
    kept = decorrelate(prod)
    diagnostics = sample_diagnostics(leg, prod, kept, figdir, label)
    leg = label or leg
    mbar = fit(kept)
    bar = BAR().fit(alchemlyb.concat(kept))
    g_mbar, s_mbar = endpoint(mbar, kT)
    g_bar = float(bar.delta_f_.iloc[0, -1]) * kT
    # alchemlyb gives NaN for non-adjacent BAR uncertainties. Sum the adjacent ones in
    # quadrature (this neglects the covariance between neighbouring pairs).
    d_adj = np.diag(bar.d_delta_f_.to_numpy(dtype=float), k=1)
    s_bar = float(np.sqrt(np.sum(d_adj**2))) * kT

    # Overlap. Report the smaller of the two directions for each neighbour pair.
    ov = np.asarray(mbar.overlap_matrix)
    neigh = [float(min(ov[i, i + 1], ov[i + 1, i])) for i in range(len(ov) - 1)]
    imin = int(np.argmin(neigh))
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(ov, vmin=0, vmax=max(0.3, float(ov.max())), cmap="viridis")
    fig.colorbar(im, ax=ax, label="overlap")
    ax.set(xlabel="window", ylabel="window", title=f"{leg}: MBAR overlap matrix")
    fig.tight_layout()
    fig.savefig(figdir / f"overlap_{leg}.png", dpi=150)
    plt.close(fig)

    # Forward / reverse.
    c = convergence(kept, kT, (g_mbar, s_mbar))
    x = np.arange(1, 11) / 10
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.errorbar(x, c["Forward"], c["Forward_Error"], marker="o", capsize=3, label="forward")
    ax.errorbar(x, c["Backward"], c["Backward_Error"], marker="s", capsize=3, label="reverse")
    ax.axhline(g_mbar, color="k", ls="--", lw=0.8, label="all kept data")
    ax.set(xlabel="fraction of kept production", ylabel="ΔG (kcal/mol)",
           title=f"{leg}: forward/reverse convergence, MBAR")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(figdir / f"convergence_{leg}.png", dpi=150)
    plt.close(fig)
    # At 0.5 the forward and reverse estimates use disjoint halves.
    fr_diff = c["Forward"][4] - c["Backward"][4]
    fr_sigma = math.hypot(c["Forward_Error"][4], c["Backward_Error"][4])

    # Half split of the kept production, each half decorrelated on its own.
    first, second = [], []
    # Named 4 ns runs require two full, independently decorrelated 2 ns blocks.
    for d in (raw if label else prod):
        t = times(d)
        mid = (t.min() + t.max()) / 2
        first.append(d[t < mid])
        second.append(d[t >= mid])
    m1, m2 = fit(decorrelate(first)), fit(decorrelate(second))
    g1, s1 = endpoint(m1, kT)
    g2, s2 = endpoint(m2, kT)
    adjacent_shift = np.diag(m2.delta_f_.to_numpy() - m1.delta_f_.to_numpy(), k=1) * kT
    diff, sd = g2 - g1, math.hypot(s1, s2)

    # MBAR overlaps scale with N_j. For named production legs spread the
    # minimum kept count evenly over each decorrelated time series. Preserve
    # the pilot's original every-tenth-frame diagnostic for old invocations.
    if label:
        n_eq = min(map(len, kept))
        eq = [d.iloc[np.linspace(0, len(d) - 1, n_eq, dtype=int)] for d in kept]
    else:
        eq = [d.iloc[:18000:10] for d in prod]
    e_all = fit(eq)
    e_ov = np.asarray(e_all.overlap_matrix)
    e_nb = [float(min(e_ov[i, i + 1], e_ov[i + 1, i])) for i in range(len(e_ov) - 1)]
    equal_n = {
        "samples_per_window": len(eq[0]),
        "mbar_dG_kcal": endpoint(e_all, kT)[0],
        "overlap_neighbour": e_nb,
        "overlap_min": min(e_nb),
        "overlap_min_pair": [int(np.argmin(e_nb)), int(np.argmin(e_nb)) + 1],
        "pairs_below_0.03": [[i, i + 1] for i, v in enumerate(e_nb) if v < OVERLAP_MIN],
    }
    if label:
        equal_n["matrix"] = e_ov.tolist()
        fig, ax = plt.subplots(figsize=(8, 7))
        fig.colorbar(ax.imshow(e_ov, vmin=0, cmap="viridis"), ax=ax, label="overlap")
        ax.set(xlabel="window", ylabel="window", title=f"{leg}: {n_eq} kept samples each")
        fig.tight_layout()
        fig.savefig(figdir / f"overlap_equal_{leg}.png", dpi=150)
        plt.close(fig)
    else:
        equal_n["half_split_kcal"] = [
            endpoint(fit([d.iloc[part] for d in eq]), kT)[0]
            for part in (slice(None, 900), slice(900, None))
        ]

    return {
        "equal_n_check": equal_n,
        "n_windows": len(raw),
        "samples_after_burnin": [len(d) for d in prod],
        "samples_kept": [len(d) for d in kept],
        "diagnostics": diagnostics,
        "mbar": {"dG_kcal": g_mbar, "sigma_kcal": s_mbar},
        "bar": {"dG_kcal": g_bar, "sigma_kcal": s_bar},
        "mbar_minus_bar_kcal": g_mbar - g_bar,
        "overlap": {
            "matrix": ov.tolist(),
            "neighbour": neigh,
            "min": neigh[imin],
            "min_pair": [imin, imin + 1],
            "pairs_below_0.03": [[i, i + 1] for i, v in enumerate(neigh) if v < OVERLAP_MIN],
        },
        "forward_reverse": {**c, "diff_at_half_kcal": fr_diff, "sigma_at_half_kcal": fr_sigma,
                            "agree_within_2sigma": abs(fr_diff) <= 2 * fr_sigma,
                            "flag_at_full": abs(c["Forward"][-1] - c["Backward"][-1]) >
                            2 * math.hypot(c["Forward_Error"][-1], c["Backward_Error"][-1])},
        "half_split": {
            "first_kcal": g1, "first_sigma_kcal": s1,
            "second_kcal": g2, "second_sigma_kcal": s2,
            "diff_kcal": diff, "sigma_diff_kcal": sd,
            "adjacent_shift_kcal": adjacent_shift.tolist(),
            "flag": abs(diff) > 2 * sd or (not label and abs(diff) > 0.5),
        },
    }


def confine(data: Path, restraints: Path | None = None) -> dict:
    from analysis.restraints import boresch_correction

    path = restraints or data / "05_restraints_w401/restraints.json"
    j = json.loads(path.read_text())["correction"]
    if j["temperature_K"] != T_K:
        stop(f"wrong restraint temperature in {path}")
    itp = path.with_name("boresch_intermolecular.itp").read_text()
    section, rows = None, {"bonds": [], "angles": [], "dihedrals": []}
    for line in itp.splitlines():
        m = re.match(r"\s*\[\s*(\w+)\s*\]", line)
        if m:
            section = m.group(1)
        elif section in rows and line.strip() and not line.lstrip().startswith(";"):
            rows[section].append(line.split())
    b, a, d = rows["bonds"], rows["angles"], rows["dihedrals"]
    if (len(b), len(a), len(d)) != (1, 2, 3):
        stop("unexpected number of Boresch terms in the itp")
    # The itp lists theta_B (L2-L1-P1) first and theta_A (L1-P1-P2) second.
    c = boresch_correction(
        r0=float(b[0][5]), thA=float(a[1][6]), thB=float(a[0][6]),
        K_r=float(b[0][6]), K_thA=float(a[1][7]), K_thB=float(a[0][7]),
        K_phiA=float(d[0][8]), K_phiB=float(d[1][8]), K_phiC=float(d[2][8]), T=T_K,
    )
    v = float(j["dG_confine_kcal"])
    if restraints is None and f"{v:.3f}" != f"{EXPECTED_CONFINE:.3f}":
        stop(f"ΔG_confine in restraints.json is {v:.4f}, expected +{EXPECTED_CONFINE}")
    if not math.isclose(c.dG_confine_kcal, v, abs_tol=0.002):
        stop(f"ΔG_confine recomputed from the itp is {c.dG_confine_kcal:.4f}, "
             f"expected {v}")
    return {"dG_confine_kcal": v, "recomputed_from_itp_kcal": c.dG_confine_kcal,
            "source": str(path)}


def restraint_sanity() -> dict:
    b = [s[2] for s in schedule("complex")]
    changes = [[i, i + 1] for i in range(len(b) - 1) if b[i] != b[i + 1]]
    if len(b) != 34 or changes != [[i, i + 1] for i in range(14)]:
        stop(f"restraint schedule unexpected: {len(b)} windows, changes at {changes}")
    return {"n_windows": 34, "bonded_lambda": b, "changes_between_windows": [0, 14],
            "matches_dhdl_files": True}


def cavity_worker(root: Path, windows) -> dict:
    from MDAnalysis.lib.distances import distance_array

    sys.path.insert(0, str(REPO))
    from run.check_flip import read_window

    out = {}
    for w in windows:
        d = root / "complex" / f"lambda.{w:02d}"
        u = read_window(d, root / "figures")
        wat, phe = u.atoms[2668], u.atoms[2608]
        if (wat.resname, wat.name) != ("WAT", "O") or (phe.resname, phe.name) != ("LIG", "O1"):
            stop(f"atom 2669/2609 are {wat.resname} {wat.name} / {phe.resname} {phe.name}")
        heavy = u.select_atoms("resname LIG and not name H*")
        ox = u.select_atoms("resname WAT and name O")
        if heavy.n_atoms != 7:
            stop(f"expected 7 ligand heavy atoms, found {heavy.n_atoms}")
        near, counts, t = [], [], []
        for ts in u.trajectory:
            if ts.time < BURN_PS - 1e-3:
                continue
            t.append(ts.time)
            box = ts.dimensions
            r = distance_array(phe.position[None], wat.position[None], box=box)[0, 0]
            near.append(r <= 3.5)
            dm = distance_array(heavy.positions, ox.positions, box=box)
            counts.append(int((dm.min(axis=0) <= 4.0).sum()))
        ta, na = np.asarray(t), np.asarray(near)
        blocks = [100 * float(na[(ta >= a) & (ta < a + 400)].mean())
                  for a in range(0, int(PROD_PS), 400) if ((ta >= a) & (ta < a + 400)).any()]
        out[str(w)] = {"frames": len(near), "pct_wat217_400ps_blocks": blocks, "pct_wat217_within_3.5A": 100 * float(np.mean(near)),
                       "mean_water_O_within_4A": float(np.mean(counts))}
    return out


def cost(root: Path, *, complex_only=False) -> dict:
    out = {}
    for leg in (("complex",) if complex_only else LEGS):
        f = (root if complex_only else root / leg) / "timing.tsv"
        if not f.is_file():
            stop(f"{f} is missing")
        rows = list(csv.reader(f.open(), delimiter="\t"))
        windows: dict[str, dict] = {}
        for row_leg, w, stage, job, host, gpu, nsday, wall, *ns in rows:
            if row_leg != leg:
                stop(f"unexpected {row_leg} timing in {f}")
            x = windows.setdefault(w, {"prod_wall_s": 0.0, "other_wall_s": 0.0,
                                       "gpus": set(), "jobs": set(), "segments": 0,
                                       "stage_ns": {}, "logged_prod_rates": []})
            if complex_only:
                x["stage_ns"][stage] = x["stage_ns"].get(stage, 0) + float(ns[0])
                if stage == "prod":
                    x["logged_prod_rates"].append(float(nsday))
            x["prod_wall_s" if stage == "prod" else "other_wall_s"] += float(wall)
            x["gpus"].add(f"{gpu} ({host})")
            x["jobs"].add(job)
            x["segments"] += stage == "prod"
        per = {}
        if set(windows) != {f"{i:02d}" for i in range(len(schedule(leg)))}:
            stop(f"missing or unexpected windows in {f}")
        for w, x in sorted(windows.items()):
            if complex_only and any(not math.isclose(x["stage_ns"].get(stage, -1), expected,
                                                     abs_tol=1e-5) for stage, expected in
                                    (("em", 0), ("nvt", .1), ("npt", 1), ("prod", 2))):
                stop(f"incomplete timing for {leg} window {w}")
            if x["prod_wall_s"] <= 0:
                stop(f"{leg} window {w} has no prod timing")
            rates = x["logged_prod_rates"]
            per[w] = {**x, "gpus": sorted(x["gpus"]), "jobs": sorted(x["jobs"]),
                      "prod_ns_per_day": rates[0] if len(rates) == 1 else
                      (PROD_PS / 1000) * 86400 / x["prod_wall_s"]}
        rates = [p["prod_ns_per_day"] for p in per.values()]
        prod_h = sum(p["prod_wall_s"] for p in per.values()) / 3600
        other_h = sum(p["other_wall_s"] for p in per.values()) / 3600
        out[leg] = {
            "windows": per,
            "prod_ns_per_day": {"min": min(rates), "median": statistics.median(rates),
                                "max": max(rates)},
            "gpu_hours": prod_h + other_h,
            "projected_gpu_hours_6ns": 3 * prod_h + other_h,
        }
    return out


def reuse_water(path: Path) -> dict:
    pilot = json.loads(path.read_text())
    water = pilot["legs"]["ligand"]
    if pilot["temperature_K"] != T_K or water["n_windows"] != len(schedule("ligand")):
        stop("pilot water temperature or window count mismatch")
    mbar = water["mbar"]
    if not math.isfinite(mbar["dG_kcal"]) or not 0 < mbar["sigma_kcal"] < math.inf:
        stop("invalid pilot water estimate or uncertainty")
    return {**water, "reused_from": str(path)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--reuse-water", type=Path, help="pilot results.json; --data is the new production folder")
    ap.add_argument("--restraints", type=Path, help="complex restraints.json with adjacent Boresch itp")
    ap.add_argument("--leg-dir", type=Path, help="analyse one named 4 ns production leg")
    ap.add_argument("--water-leg", type=Path, help="matching water directory for a named complex")
    ap.add_argument("--mda-python", default=MDA_PYTHON)
    ap.add_argument("--cavity-worker", action="store_true")
    args = ap.parse_args()
    if args.leg_dir:
        directory = args.leg_dir.resolve()
        label, root = directory.name, directory.parent
        if args.reuse_water or args.cavity_worker or bool(args.water_leg) != bool(args.restraints):
            ap.error("named complex requires --water-leg and --restraints; water takes neither")
        leg = "complex" if args.water_leg else "ligand"
        record = {"name": label, "temperature_K": T_K, "burn_in_ps": BURN_PS, "duration_ps": 4000}
        if args.water_leg:
            water = args.water_leg.resolve()
            if water.parent != root or not water.is_dir() or water == directory:
                ap.error("expected a separate water leg under the same production root")
            record["water_leg"] = water.name
            record["boresch"] = confine(root, args.restraints.resolve())
            record["restraint_sanity"] = restraint_sanity()
        figdir = root / "figures"
        figdir.mkdir(exist_ok=True)
        _import_estimators()
        raw = load_leg(leg, root, directory=directory, duration=4000)
        record.update(analyse_leg(leg, raw, figdir, label=label))
        (root / f"results_{label}.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        print(label, record["mbar"], record["bar"])
        return
    if bool(args.reuse_water) != bool(args.restraints):
        ap.error("supply --reuse-water and --restraints together")
    complex_only = args.reuse_water is not None
    root = args.data if complex_only else args.data / "06_prod_pilot"
    if complex_only and (not (root / "complex").is_dir() or root.resolve() == DATA.resolve()
                         or root.resolve() == args.reuse_water.resolve().parent):
        ap.error("--data must be a separate production directory containing complex/")
    if args.cavity_worker:
        print(json.dumps(cavity_worker(root, CAVITY_WINDOWS)))
        return

    water = reuse_water(args.reuse_water) if complex_only else None
    correction = confine(args.data, args.restraints)
    figdir = root / "figures"
    figdir.mkdir(exist_ok=True)
    res = {"temperature_K": T_K, "burn_in_ps": BURN_PS, "replicates": 1,
           "boresch": correction, "legs": {"ligand": water} if complex_only else {}}
    for leg in (("complex",) if complex_only else LEGS):
        res["legs"][leg] = analyse_leg(leg, load_leg(leg, root), figdir)
    res["restraint_sanity"] = restraint_sanity()
    wat, cplx = res["legs"]["ligand"]["mbar"], res["legs"]["complex"]["mbar"]
    res["binding"] = {
        "dG_bind_kcal": wat["dG_kcal"] - cplx["dG_kcal"] + res["boresch"]["dG_confine_kcal"],
        "sigma_kcal": math.hypot(wat["sigma_kcal"], cplx["sigma_kcal"]),
        "note": "one replicate: sigma is statistical only and underestimates the true error",
    }
    if complex_only:
        coord = root / "coordinates"
        flags = [str(x["window"]) for x in res["legs"]["complex"]["diagnostics"] if x["below_100"]]
        subprocess.run([
            args.mda_python, str(REPO / "run/check_flip.py"), "--prod-dir", str(root / "complex"),
            "--windows", "0-33", "--out-dir", str(coord), "--restraints", str(args.restraints),
            "--flagged", *flags,
        ], check=True)
        res["coordinates"] = json.loads((coord / "summary.json").read_text())
    else:
        worker = subprocess.run(
            [args.mda_python, __file__, "--cavity-worker", "--data", str(args.data)],
            check=True, stdout=subprocess.PIPE, text=True,
        )
        res["cavity_water"] = json.loads(worker.stdout)
    res["cost"] = cost(root, complex_only=complex_only)
    (root / "results.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps({"binding": res["binding"], "legs": {
        k: {x: v[x] for x in ("mbar", "bar", "half_split")} for k, v in res["legs"].items()
    }}, indent=2))


if __name__ == "__main__":
    main()
