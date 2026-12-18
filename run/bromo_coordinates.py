"""Full-window pose, restraint and pocket-water diagnostics for M102H bromo runs."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from MDAnalysis.lib.distances import (
    calc_angles,
    calc_bonds,
    calc_dihedrals,
    distance_array,
    minimize_vectors,
)

from run.check_flip import read_window
from run.m102h_bromo_step0 import LEGS, _kabsch, _rmsd

HEAVY = ["BR01", "C02", "C03", "N04", "C05", "N06"]
POSES = ["T4", "T5i", "T5ii"]


def groups(u):
    ca = u.select_atoms("protein and name CA")
    heavy = u.select_atoms("resname LIG and not name H*")
    if list(heavy.names) != HEAVY or not np.array_equal(ca.resids, np.arange(1, 165)):
        raise ValueError("unexpected CA or ligand order")
    return ca, heavy


def fit_points(ca, heavy, box):
    # Unwrap consecutive CAs, then put the intact ligand in His102's image.
    chain = np.vstack((ca[0], minimize_vectors(np.diff(ca, axis=0), box))).cumsum(axis=0)
    ligand = chain[101] + minimize_vectors(heavy - ca[101], box)
    return chain, ligand


def references(data):
    refs = []
    for info in LEGS.values():
        tag = info["tag"]
        u = mda.Universe(str(data / f"04_equil_{tag}/md10.tpr"),
                         str(data / f"05_restraints_{tag}/ClosestRestraintFrame.gro"))
        ca, heavy = groups(u)
        refs.append(fit_points(ca.positions.astype(float), heavy.positions.astype(float), u.dimensions))
    return refs


def analyse(task):
    root, leg, w, refs, anchors = task
    out = root / "coordinates"
    d = root / leg / f"lambda.{w:02d}"
    u = read_window(d, out)
    ca, heavy = groups(u)
    nd1, = u.select_atoms("resname HIE and resid 102 and name ND1")
    oxygens = u.select_atoms("resname WAT and name O")
    if not len(oxygens):
        raise ValueError(f"missing waters: {d}")
    labels = anchors["ligand"][::-1] + anchors["protein"]
    anchor_atoms = u.atoms[[a["index_0based"] for a in labels]]
    for atom, label in zip(anchor_atoms, labels, strict=True):
        if (atom.name, atom.resid, atom.resname) != (label["name"], label["resid"], label["resname"]):
            raise ValueError(f"anchor mismatch: {d} {label}")
    names = ["time_ps", "r_A", "theta_A_deg", "theta_B_deg", "phi_A_deg", "phi_B_deg",
             "phi_C_deg", "N04_ND1_A", "N06_ND1_A", *[p + "_rmsd_A" for p in POSES],
             "water_N04", "water_N06", "water_either", "bridge"]
    rows = []
    for ts in u.trajectory:
        box = ts.dimensions
        c, h = fit_points(ca.positions.astype(float), heavy.positions.astype(float), box)
        rmsd = []
        for ref_ca, ref_lig in refs:
            rot, shift = _kabsch(c, ref_ca)
            rmsd.append(_rmsd(h @ rot.T + shift, ref_lig))
        p = anchor_atoms.positions
        polar = np.vstack((heavy.positions[[3, 5]], nd1.position))
        near = distance_array(polar, oxygens.positions, box=box) <= 3.5
        either = near[0] | near[1]
        rows.append([
            ts.time, calc_bonds(p[2], p[3], box=box),
            np.degrees(calc_angles(*p[2:5], box=box)),
            np.degrees(calc_angles(*p[1:4], box=box)),
            *(np.degrees(calc_dihedrals(*p[i:i+4], box=box)) for i in range(3)),
            *distance_array(polar[:2], polar[2:], box=box).ravel(), *rmsd,
            near[0].any(), near[1].any(), either.any(), (either & near[2]).any(),
        ])
    values = np.asarray(rows)
    if (len(rows) != 401 or not np.allclose(values[:, 0], np.arange(401) * 10)
            or not np.isfinite(values).all()):
        raise ValueError(f"bad trajectory: {d}")
    np.savetxt(out / f"{leg}.{w:02d}.csv", values, fmt="%.6f", delimiter=",",
               header=",".join(names), comments="")
    result = {"leg": leg, "window": w}
    for prefix, x in [("", values), ("post200_", values[20:])]:
        hit = x[:, 9:12] <= 2
        for i, pose in enumerate(POSES):
            result[prefix + pose] = 100 * hit[:, i].mean()
        for i, name in enumerate(names[12:]):
            result[prefix + name] = 100 * x[:, 12+i].mean()
        result[prefix + "T5_both"] = 100 * (hit[:, 1] & hit[:, 2]).mean()
        if leg.startswith("T5"):
            own = POSES.index(leg.split("_")[0])
            result[prefix + "T5_other_only"] = 100 * (hit[:, 3-own] & ~hit[:, own]).mean()
        else:
            result[prefix + "T5_other_only"] = None
    return result


def plot_flagged(root):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for leg in LEGS:
        with (root / f"samples_{leg}.csv").open() as f:
            flagged = [int(r["window"]) for r in csv.DictReader(f) if int(r["kept"]) < 100]
        for w in flagged:
            x = np.genfromtxt(root / f"coordinates/{leg}.{w:02d}.csv", delimiter=",", names=True)
            fig, axes = plt.subplots(5, 2, figsize=(12, 10), sharex=True)
            for ax, name in zip(axes.flat, x.dtype.names[1:9], strict=False):
                ax.plot(x["time_ps"] / 1000, x[name], ".", ms=2)
                ax.set_ylabel(name)
            for pose in POSES:
                axes[4, 0].plot(x["time_ps"] / 1000, x[pose + "_rmsd_A"], lw=0.7, label=pose)
            axes[4, 0].axhline(2, color="grey", ls="--")
            axes[4, 0].set_ylabel("RMSD (Å)")
            axes[4, 0].legend(ncol=3, fontsize=8)
            for name in ("water_either", "bridge"):
                axes[4, 1].plot(x["time_ps"] / 1000, x[name], ".", ms=3, label=name)
            axes[4, 1].legend(fontsize=8)
            for ax in axes.flat:
                ax.axvspan(0, 0.2, color="grey", alpha=0.15)
            fig.suptitle(f"{leg} {w:02d} | fewer than 100 independent samples")
            fig.supxlabel("Time (ns)")
            fig.tight_layout()
            fig.savefig(root / f"figures/flagged_{leg}_{w:02d}.png", dpi=150)
            plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--plot-flagged", action="store_true", help="use saved coordinates and sample counts")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.plot_flagged:
        plot_flagged(root)
        return
    (root / "coordinates").mkdir(exist_ok=True)
    refs = references(root.parent)
    tasks = []
    for leg, info in LEGS.items():
        f = root.parent / f"05_restraints_{info['tag']}/restraints.json"
        anchors = json.loads(f.read_text())["anchor_atoms"]
        tasks.extend((root, leg, w, refs, anchors) for w in range(34))
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(analyse, tasks))
    with (root / "coordinates/summary.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)
    print(f"Validated {len(results)} complex trajectories")


if __name__ == "__main__":
    main()
