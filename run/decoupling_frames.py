#!/usr/bin/env python3
"""Real snapshots of the complex-leg decoupling, for the README animation.

Run on Hellbender, where the production trajectories live. CPU only.

Two steps:

``extract``
    For every complex-leg lambda window, read ``prod.tpr`` + ``prod.xtc``,
    put the protein, ligand and nearby water in one periodic image, fit every
    frame on all protein Cα atoms of window 00 frame 0, and

    * count water in the ligand site for **every** saved frame
      (``site_water.csv``, ``site_water_summary.csv``), and
    * write the last ``--frames-per-window`` saved frames as PDB files for
      rendering (``frames/w<NN>_f<K>.pdb``), with a ``manifest.csv`` row each.

``render``
    Ray-trace each PDB with open-source PyMOL into ``png/``, with one fixed
    camera for all frames. Nothing is interpolated or drawn by hand: every
    image is one saved MD frame.

Definitions (all distances in Å, minimum image, after the fit)
-------------------------------------------------------------
* **site centre**: mean ligand heavy-atom centroid over all frames of
  window 00 (fully interacting ligand). Fixed for the whole leg, so it marks
  where the bound ligand sits, not where the decoupled ligand drifts.
* **site water**: a water oxygen within ``--site-radius`` (default 3.0) of the
  site centre. A fully interacting ligand excludes water from this volume, so
  a site water means water has moved into the space the ligand occupied.
* **overlap water**: a water oxygen within ``--overlap-cutoff`` (default 2.2)
  of any ligand heavy atom in that frame. Only possible once the ligand's
  van der Waals interactions are (nearly) switched off.

The script only counts. Whether the counts mean "water fills the cavity" is a
judgement for the report, and the animation caption must follow the counts.

What the frames are NOT: the 34 windows are separate simulations with
different Hamiltonians, run in parallel. Consecutive images from different
windows are not a continuous trajectory in time.

PDB B-factor column (used by ``render``): 1 = Boresch anchor atom (first
ligand anchor and first protein anchor, i.e. the atoms of the distance term
r), 2 = site water oxygen, 0 = everything else.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

N_COMPLEX = 34
SHELL_RADIUS = 7.0  # waters written to the PDB (context only, never counted)


def schedule():
    import yaml

    cfg = yaml.safe_load((REPO / "config/lambda_schedules.yaml").read_text())["complex"]
    lam = {k: cfg[f"{k}_lambdas"] for k in ("bonded", "coul", "vdw")}
    if any(len(v) != N_COMPLEX for v in lam.values()):
        raise ValueError("complex schedule does not have 34 windows")
    return lam


def kabsch(mobile, ref):
    """Rotation R and shift t with mobile @ R.T + t ~= ref (least squares)."""
    mc, rc = mobile.mean(axis=0), ref.mean(axis=0)
    h = (mobile - mc).T @ (ref - rc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return rot, rc - mc @ rot.T


def image_frame(u, protein, ligand, waters_o, his_nd1, box):
    """Whole protein; ligand and every water put in the image nearest His102 ND1.

    Returns a copy of all positions (n_atoms x 3) with that imaging applied.
    """
    from MDAnalysis.lib.distances import minimize_vectors
    from MDAnalysis.lib.mdamath import make_whole

    make_whole(protein)
    pos = u.atoms.positions.astype(float).copy()
    anchor = his_nd1.position.astype(float)
    # Ligand: shift as one rigid body (it is whole: make it so first).
    make_whole(ligand)
    pos[ligand.indices] = u.atoms.positions[ligand.indices]
    c = pos[ligand.indices].mean(axis=0)
    pos[ligand.indices] += minimize_vectors((c - anchor)[None], box)[0] - (c - anchor)
    # Waters: shift each residue by the vector that images its oxygen.
    d = pos[waters_o.indices] - anchor
    shift = minimize_vectors(d, box) - d
    res_of_atom = u.atoms.resindices
    shift_by_res = np.zeros((len(u.residues), 3))
    shift_by_res[waters_o.resindices] = shift
    is_water = np.isin(res_of_atom, waters_o.resindices)
    pos[is_water] += shift_by_res[res_of_atom[is_water]]
    return pos


def load_window(leg_dir: Path, w: int, scratch: Path):
    from run.check_flip import read_window

    d = leg_dir / f"lambda.{w:02d}"
    for f in ("prod.tpr", "prod.xtc"):
        if not (d / f).is_file():
            raise FileNotFoundError(f"missing {d / f}")
    return read_window(d, scratch)


def groups(u, water_resname):
    protein = u.select_atoms("protein")
    ca = protein.select_atoms("name CA")
    ligand = u.select_atoms("resname LIG")
    heavy = ligand.select_atoms("not name H*")
    waters_o = u.select_atoms(f"resname {water_resname} and name O OW")
    nd1 = u.select_atoms("resid 102 and resname HIE HID HIS HIP and name ND1")
    if not len(ligand) or not len(waters_o) or len(nd1) != 1:
        raise ValueError(
            f"selection failed: {len(ligand)} LIG atoms, {len(waters_o)} water O "
            f"(resname {water_resname}), {len(nd1)} His102 ND1"
        )
    return protein, ca, ligand, heavy, waters_o, nd1[0]


def extract(args):
    import MDAnalysis as mda  # noqa: F401  (fail early if missing)

    lam = schedule()
    leg_dir = args.root / args.leg
    out = args.out
    (out / "frames").mkdir(parents=True, exist_ok=True)
    scratch = out / "scratch"
    scratch.mkdir(exist_ok=True)

    anchors = json.loads(args.restraints.read_text())["anchor_atoms"]
    anchor_idx = [anchors["ligand"][0]["index_0based"], anchors["protein"][0]["index_0based"]]

    windows = range(N_COMPLEX) if args.windows is None else args.windows
    if 0 not in windows:
        raise ValueError("window 00 is the fit and site reference; it must be included")

    # Reference: window 00 frame 0 Cα, then the site centre over all of window 00.
    u0 = load_window(leg_dir, 0, scratch)
    protein, ca, ligand, heavy, waters_o, nd1 = groups(u0, args.water_resname)
    u0.trajectory[0]
    ref_ca = image_frame(u0, protein, ligand, waters_o, nd1, u0.dimensions)[ca.indices]
    cents = []
    for ts in u0.trajectory:
        p = image_frame(u0, protein, ligand, waters_o, nd1, ts.dimensions)
        rot, t = kabsch(p[ca.indices], ref_ca)
        cents.append((p[heavy.indices] @ rot.T + t).mean(axis=0))
    centre = np.mean(cents, axis=0)

    per_frame = []
    summary = []
    manifest = []
    for w in windows:
        u = u0 if w == 0 else load_window(leg_dir, w, scratch)
        protein, ca, ligand, heavy, waters_o, nd1 = groups(u, args.water_resname)
        n = len(u.trajectory)
        keep = set(range(max(0, n - args.frames_per_window), n))
        site_counts, overlap_counts = [], []
        for i, ts in enumerate(u.trajectory):
            p = image_frame(u, protein, ligand, waters_o, nd1, ts.dimensions)
            rot, t = kabsch(p[ca.indices], ref_ca)
            p = p @ rot.T + t
            ow = p[waters_o.indices]
            r_site = np.linalg.norm(ow - centre, axis=1)
            site = r_site <= args.site_radius
            dmin = np.min(np.linalg.norm(ow[:, None, :] - p[heavy.indices][None], axis=2), axis=1)
            overlap = dmin <= args.overlap_cutoff
            site_counts.append(int(site.sum()))
            overlap_counts.append(int(overlap.sum()))
            per_frame.append(
                {
                    "window": w,
                    "frame": i,
                    "time_ps": round(float(ts.time), 3),
                    "site_waters": int(site.sum()),
                    "overlap_waters": int(overlap.sum()),
                    "nearest_water_to_site_centre_A": round(float(r_site.min()), 3),
                }
            )
            if i in keep:
                k = i - (n - args.frames_per_window)
                pdb = out / "frames" / f"w{w:02d}_f{k}.pdb"
                write_pdb(u, p, protein, ligand, waters_o, ow, r_site, site, anchor_idx, pdb)
                manifest.append(
                    {
                        "window": w,
                        "frame_in_window": k,
                        "md_frame": i,
                        "time_ps": round(float(ts.time), 3),
                        "bonded_lambda": lam["bonded"][w],
                        "coul_lambda": lam["coul"][w],
                        "vdw_lambda": lam["vdw"][w],
                        "site_waters": int(site.sum()),
                        "overlap_waters": int(overlap.sum()),
                        "pdb": pdb.name,
                        "png": pdb.with_suffix(".png").name,
                    }
                )
        sc, oc = np.array(site_counts), np.array(overlap_counts)
        summary.append(
            {
                "window": w,
                "n_frames": n,
                "bonded_lambda": lam["bonded"][w],
                "coul_lambda": lam["coul"][w],
                "vdw_lambda": lam["vdw"][w],
                "site_waters_mean": round(float(sc.mean()), 4),
                "frac_frames_site_water": round(float((sc > 0).mean()), 4),
                "overlap_waters_mean": round(float(oc.mean()), 4),
                "frac_frames_overlap_water": round(float((oc > 0).mean()), 4),
            }
        )
        print(
            f"window {w:02d}: {n} frames, site water in "
            f"{100 * (sc > 0).mean():.1f}% of frames, overlap in {100 * (oc > 0).mean():.1f}%"
        )

    write_csv(out / "site_water.csv", per_frame)
    write_csv(out / "site_water_summary.csv", summary)
    write_csv(out / "manifest.csv", manifest)
    meta = {
        "leg": args.leg,
        "root": f"$DATA/{args.root.name}",
        "restraints": f"$DATA/{args.restraints.parent.name}/{args.restraints.name}",
        "site_centre_A": [round(float(x), 3) for x in centre],
        "site_radius_A": args.site_radius,
        "overlap_cutoff_A": args.overlap_cutoff,
        "frames_per_window": args.frames_per_window,
        "windows": list(windows),
        "fit": "all protein CA onto window 00 frame 0",
        "note": "separate lambda windows, not one continuous trajectory",
    }
    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")


def write_pdb(u, p, protein, ligand, waters_o, ow, r_site, site, anchor_idx, path):
    """Protein + ligand + waters within SHELL_RADIUS of the site centre."""
    near_res = waters_o.resindices[r_site <= SHELL_RADIUS]
    sel = protein + ligand + u.residues[near_res].atoms
    tf = np.zeros(len(u.atoms))
    tf[anchor_idx] = 1.0
    tf[waters_o.indices[site]] = 2.0
    old_pos = u.atoms.positions.copy()
    old_tf = u.atoms.tempfactors.copy() if hasattr(u.atoms, "tempfactors") else None
    if old_tf is None:
        u.add_TopologyAttr("tempfactors")
    u.atoms.positions = p
    u.atoms.tempfactors = tf
    sel.write(str(path))
    u.atoms.positions = old_pos
    if old_tf is not None:
        u.atoms.tempfactors = old_tf


def write_csv(path, rows):
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------------------
# Rendering (open-source PyMOL, headless)
# ---------------------------------------------------------------------------
GREY = np.array([0.55, 0.55, 0.55])
ELEMENT_RGB = {
    "N": (0.19, 0.31, 0.97),
    "O": (1.0, 0.05, 0.05),
    "BR": (0.65, 0.16, 0.16),
    "C": (0.95, 0.65, 0.20),
    "H": (0.95, 0.95, 0.95),
}


def ligand_colours(coul_lambda):
    """Element colours blended to grey as the charges are switched off."""
    return {
        el: tuple((1 - coul_lambda) * np.array(rgb) + coul_lambda * GREY)
        for el, rgb in ELEMENT_RGB.items()
    }


STYLES = {
    # Flat, outlined look of the first cut (README GIF, b5a84a7).
    "cartoon": {
        "ray_trace_mode": 1,
        "ray_trace_color": "grey30",
        "ray_shadows": 0,
        "cartoon_transparency": 0.65,
        "specular": 0.2,
        "fog_start": 0.55,
    },
    # Ribbon protein, ball-and-stick ligand and His102, smooth lighting, no outlines.
    "ballstick": {
        "ray_trace_mode": 0,
        "ray_shadows": 0,
        "light_count": 2,
        "ambient": 0.35,
        "direct": 0.55,
        "reflect": 0.3,
        "specular": 0.4,
        "shininess": 40,
        "cartoon_transparency": 0.55,
        "cartoon_fancy_helices": 1,
        "cartoon_smooth_loops": 1,
        "fog_start": 0.5,
    },
    # Cut-away molecular surface of the pocket, ray traced with shadows and soft
    # lighting. PyMOL's ambient_occlusion_mode affects only OpenGL drawing, not
    # ray tracing, so depth here comes from shadows, two lights and depth cue.
    "surface": {
        "ray_trace_mode": 0,
        "ray_shadows": 1,
        "light_count": 3,
        "ambient": 0.28,
        "direct": 0.55,
        "reflect": 0.35,
        "specular": 0.25,
        "shininess": 30,
        "surface_quality": 2,
        "surface_color": "grey90",
        "ray_interior_color": "grey55",
        "fog_start": 0.6,
    },
}


def _setup_scene(row, out, style, show_restraint=True):
    from pymol import cmd

    cmd.delete("all")
    cmd.load(str(out / "frames" / row["pdb"]), "f")
    cmd.remove("hydro and not resn LIG")
    cmd.hide("everything")
    if style == "surface":
        cmd.show("surface", "f and polymer")
    else:
        cmd.show("cartoon", "f and polymer")
        cmd.color("grey80", "f and polymer")
    cmd.show("sticks", "f and resi 102 and polymer and not name N+C+O")
    cmd.color("grey50", "f and resi 102 and elem C")
    cmd.color("slate", "f and resi 102 and elem N")

    cmd.create("lig", "f and resn LIG")
    cmd.show("sticks", "lig")
    for el, rgb in ligand_colours(float(row["coul_lambda"])).items():
        cmd.set_color(f"lig_{el}", list(rgb))
        cmd.color(f"lig_{el}", f"lig and elem {el}")
    # Opacity follows vdW coupling. The decoupled ligand is still present and
    # restrained (it just no longer interacts), so it never disappears fully.
    cmd.set("stick_transparency", 0.8 * float(row["vdw_lambda"]), "lig")
    if style == "ballstick":
        his = "f and resi 102 and polymer and not name N+C+O"
        cmd.show("spheres", f"lig or ({his})")
        cmd.set("sphere_scale", 0.24, f"lig or ({his})")
        cmd.set_bond("stick_radius", 0.14, f"lig or ({his})")
        cmd.set("sphere_transparency", 0.8 * float(row["vdw_lambda"]), "lig")

    cmd.show("spheres", "f and resn WAT+SOL+HOH and name O+OW")
    cmd.color("lightblue", "f and resn WAT+SOL+HOH and name O+OW")
    cmd.set("sphere_transparency", 0.35 if style == "cartoon" else 0.0, "f")
    cmd.color("marine", "f and b > 1.5")  # site waters, counted in extract

    bonded = float(row["bonded_lambda"])
    if bonded > 0 and show_restraint:
        cmd.distance("spring", "lig and b > 0.5", "f and polymer and b > 0.5")
        cmd.hide("labels", "spring")
        cmd.set("dash_color", "magenta", "spring")
        cmd.set("dash_radius", 0.02 + 0.06 * bonded, "spring")

    hb = hbond_to_his102(cmd)
    # Drawn only while the ligand still carries charges: with coul-lambda = 1 the
    # same geometry is a contact, not a hydrogen bond (no electrostatics left).
    hb["drawn"] = bool(hb["geometric"] and float(row["coul_lambda"]) < 1.0)
    if hb["drawn"]:
        cmd.distance(
            "hbond", f"lig and name {hb['donor']}", "f and resi 102 and polymer and name ND1"
        )
        cmd.hide("labels", "hbond")
        cmd.set("dash_color", "yelloworange", "hbond")
        cmd.set("dash_radius", 0.06, "hbond")
        cmd.set("dash_gap", 0.12, "hbond")
        cmd.set("dash_length", 0.12, "hbond")
    return hb


HBOND_MAX_A = 3.5  # donor N to acceptor ND1
HBOND_MIN_DEG = 120.0  # N-H...ND1 angle


def hbond_geometry(n_xyz, h_xyz, acc_xyz):
    """(distance N...ND1 in A, angle N-H...ND1 in degrees)."""
    n, h, a = (np.asarray(x, float) for x in (n_xyz, h_xyz, acc_xyz))
    d = float(np.linalg.norm(a - n))
    v1, v2 = n - h, a - h
    cosang = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return d, float(np.degrees(np.arccos(np.clip(cosang, -1, 1))))


def hbond_to_his102(cmd):
    """Best ligand N-H...His102 ND1 hydrogen bond in the loaded frame, by geometry."""
    best = {"geometric": False, "donor": "", "d_A": float("nan"), "angle_deg": float("nan")}
    acc = cmd.get_coords("f and resi 102 and polymer and name ND1")
    if acc is None:
        return best
    hs = cmd.get_model("lig and elem H").atom
    for n_atom in cmd.get_model("lig and elem N").atom:
        for h_atom in hs:
            if np.linalg.norm(np.subtract(h_atom.coord, n_atom.coord)) > 1.15:
                continue
            d, ang = hbond_geometry(n_atom.coord, h_atom.coord, acc[0])
            if np.isnan(best["d_A"]) or d < best["d_A"]:
                best = {
                    "geometric": d <= HBOND_MAX_A and ang >= HBOND_MIN_DEG,
                    "donor": n_atom.name,
                    "d_A": round(d, 3),
                    "angle_deg": round(ang, 1),
                }
    return best


def _camera(args):
    """One fixed camera for every frame and every shard, from window 00 frame 0."""
    from pymol import cmd

    focus = "lig or (f and resi 102 and polymer)"
    cmd.orient(focus)
    cmd.zoom(focus, args.zoom_buffer)
    cmd.clip("slab", args.slab, "lig")
    view = list(cmd.get_view())
    if args.style == "surface":
        # Cut-away: the near clipping plane sits --front-cut A in front of the
        # ligand centre (the view origin), so the cavity wall between the camera
        # and the ligand is removed and the pocket interior is visible.
        dist = -view[11]
        view[15] = dist - args.front_cut
        view[16] = dist + args.slab / 2
    return view


def render(args):
    import pymol
    from pymol import cmd

    pymol.finish_launching(["pymol", "-cq"])
    out = args.out
    rows = list(csv.DictReader((out / "manifest.csv").open()))
    rows.sort(key=lambda r: (int(r["window"]), int(r["frame_in_window"])))
    png_dir = out / args.png_dir
    png_dir.mkdir(exist_ok=True)

    cmd.bg_color("white")
    common = {
        "ray_opaque_background": 1,
        "antialias": 2,
        "stick_radius": 0.22,
        "sphere_scale": 0.32,
        "dash_gap": 0.25,
        "depth_cue": 1,
    }
    for k, v in {**common, **STYLES[args.style]}.items():
        cmd.set(k, v)
    if args.threads:
        cmd.set("max_threads", args.threads)

    _setup_scene(rows[0], out, args.style)
    view = _camera(args)
    i, n = (int(x) for x in args.shard.split("/"))
    if i == 0:
        (png_dir / "view.txt").write_text(repr(view) + "\n")
    if args.frames_per_window is not None:
        per = {}
        for r in rows:
            per[r["window"]] = max(per.get(r["window"], 0), int(r["frame_in_window"]) + 1)
        rows = [
            r
            for r in rows
            if int(r["frame_in_window"]) >= per[r["window"]] - args.frames_per_window
        ]
    hb_rows = []
    for row in rows[i::n]:
        target = png_dir / row["png"]
        if target.exists() and args.skip_existing:
            continue
        hb = _setup_scene(row, out, args.style, not args.no_restraint)
        hb_rows.append({"png": row["png"], "window": row["window"], **hb})
        cmd.set_view(view)
        cmd.png(str(target), width=args.width, height=args.height, dpi=150, ray=1)
        print("rendered", target.name, flush=True)
    if hb_rows:
        write_csv(png_dir / f"hbonds_{i}of{n}.csv", hb_rows)


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = p.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract", help="count site water, write PDB frames and manifest")
    e.add_argument("root", type=Path, help="production root, e.g. $DATA/07_prod_bromo")
    e.add_argument("--leg", default="T4_complex")
    e.add_argument(
        "--restraints",
        type=Path,
        required=True,
        help="restraints.json with anchor_atoms, e.g. $DATA/05_restraints_T4/restraints.json",
    )
    e.add_argument("--out", type=Path, required=True)
    e.add_argument("--frames-per-window", type=int, default=4)
    e.add_argument("--windows", type=int, nargs="+", default=None)
    e.add_argument("--site-radius", type=float, default=3.0)
    e.add_argument("--overlap-cutoff", type=float, default=2.2)
    e.add_argument("--water-resname", default="WAT")
    r = sub.add_parser("render", help="ray-trace the PDB frames with PyMOL")
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--width", type=int, default=1440)
    r.add_argument("--height", type=int, default=1080)
    r.add_argument("--zoom-buffer", type=float, default=7.0)
    r.add_argument("--slab", type=float, default=22.0)
    r.add_argument("--style", choices=sorted(STYLES), default="cartoon")
    r.add_argument("--front-cut", type=float, default=2.5, help="surface style: near plane, A")
    r.add_argument("--png-dir", default="png", help="output subfolder of --out")
    r.add_argument("--shard", default="0/1", help="i/n: render rows i, i+n, ... (array jobs)")
    r.add_argument("--threads", type=int, default=0, help="PyMOL ray-tracing threads")
    r.add_argument("--skip-existing", action="store_true")
    r.add_argument(
        "--no-restraint",
        action="store_true",
        help="do not draw the Boresch restraint line (it is still in the simulation)",
    )
    r.add_argument(
        "--frames-per-window",
        type=int,
        default=None,
        help="render only the last K manifest frames of each window",
    )
    args = p.parse_args(argv)
    extract(args) if args.cmd == "extract" else render(args)


if __name__ == "__main__":
    main()
