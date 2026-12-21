"""Export per-window MBAR numbers as small CSVs for Figures 2 and 3.

Run on the cluster, where the dhdl.xvg files live, in the analysis environment:

    python -m analysis.export_per_window --leg-dir PATH/LEG --stem STEM \
        --leg-type {complex,ligand} --duration-ps {2000,4000} --results PATH/results.json \
        [--results-key KEY]

It repeats exactly the preprocessing of ``analysis.pilot_dg.analyse_leg`` (200 ps burn-in,
``decorrelate_u_nk(method="dE")``, MBAR at 298 K) and writes

* ``results/per_window/STEM.cumulative.csv``: window, lambdas, MBAR dG from window 0 to each
  window (kcal/mol, coupled -> decoupled) and its MBAR sigma;
* ``results/per_window/STEM.overlap.csv``: the MBAR overlap matrix.

It STOPS without writing if its final-window dG differs from the leg value stored in the
production ``results.json`` by more than 0.005 kcal/mol, or if its overlap matrix differs from
the stored one (the pilot's older results.json keeps only neighbour overlaps; those are
compared instead), so the exported curve is the one behind the reported number.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analysis import pilot_dg as P
from analysis.units import kT_kcal

OUT = Path(__file__).resolve().parents[1] / "results" / "per_window"
TOL_KCAL = 0.005


def check_overlap(stem: str, ov: np.ndarray, stored: dict) -> None:
    """Compare the refitted overlap with what the production run stored.

    Newer results files keep the full matrix. The pilot's results.json (written by an older
    pilot_dg) keeps only the neighbour overlaps, min(O[i, i+1], O[i+1, i]); compare those.
    """
    if "matrix" in stored:
        ref = np.asarray(stored["matrix"], dtype=float)
        if ref.shape != ov.shape or not np.allclose(ref, ov, atol=1e-4):
            P.stop(f"{stem}: overlap matrix differs from the stored one")
        return
    if "neighbour" not in stored:
        P.stop(f"{stem}: stored results hold neither an overlap matrix nor neighbour overlaps")
    ref = np.asarray(stored["neighbour"], dtype=float)
    got = np.array([min(ov[i, i + 1], ov[i + 1, i]) for i in range(len(ov) - 1)])
    if ref.shape != got.shape or not np.allclose(ref, got, atol=1e-4):
        P.stop(f"{stem}: neighbour overlaps differ from the stored ones")


def export(
    leg_dir: Path, stem: str, leg_type: str, duration_ps: float, stored: dict, outdir: Path = OUT
) -> tuple[float, float]:
    P._import_estimators()
    # Pilot / His-phenol layout is <root>/{complex,ligand}/ with no COMPLETE markers; the named
    # 4 ns bromo legs are <root>/<label>/ and are checked for COMPLETE, as in pilot_dg.
    directory = None if leg_dir.name == leg_type else leg_dir
    raw = P.load_leg(leg_type, leg_dir.parent, directory=directory, duration=duration_ps)
    prod = [d[P.times(d) - P.times(d).min() >= P.BURN_PS - 1e-6] for d in raw]
    mbar = P.fit(P.decorrelate(prod))
    kT = kT_kcal(P.T_K)
    dg = mbar.delta_f_.iloc[0, :].to_numpy(dtype=float) * kT
    sd = mbar.d_delta_f_.iloc[0, :].to_numpy(dtype=float) * kT
    ov = np.asarray(mbar.overlap_matrix, dtype=float)

    ref = stored["mbar"]["dG_kcal"]
    if abs(dg[-1] - ref) > TOL_KCAL:
        P.stop(f"{stem}: endpoint {dg[-1]:.4f} differs from stored {ref:.4f} kcal/mol")
    check_overlap(stem, ov, stored["overlap"])

    outdir.mkdir(parents=True, exist_ok=True)
    states = P.schedule(leg_type)
    src = (
        f"# source: {leg_dir.name}, MBAR at {P.T_K:g} K, {P.BURN_PS:g} ps burn-in, dE decorrelation"
    )
    with (outdir / f"{stem}.cumulative.csv").open("w") as f:
        f.write(src + "; kcal/mol, coupled -> decoupled\n")
        f.write("window,bonded,coul,vdw,dg_cum_kcal,sigma_kcal\n")
        # schedule() order is (coul, vdw, bonded)
        for w, ((c, v, b), g, s) in enumerate(zip(states, dg, sd, strict=True)):
            f.write(f"{w},{b:g},{c:g},{v:g},{g:.6f},{s:.6f}\n")
    np.savetxt(
        outdir / f"{stem}.overlap.csv",
        ov,
        delimiter=",",
        fmt="%.6e",
        header=src[2:] + "; MBAR overlap matrix, rows sum to 1",
    )
    return float(dg[-1]), float(ref)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--leg-dir", type=Path, required=True, help="folder holding lambda.NN/")
    ap.add_argument("--stem", required=True, help="output name, e.g. bromo__T4_complex")
    ap.add_argument("--leg-type", choices=("complex", "ligand"), required=True)
    ap.add_argument("--duration-ps", type=float, required=True)
    ap.add_argument("--results", type=Path, required=True, help="production results JSON")
    ap.add_argument(
        "--results-key",
        help="leg key inside results.json['legs'] (omit for per-leg results_<label>.json files)",
    )
    args = ap.parse_args()
    j = json.loads(args.results.read_text())
    stored = j["legs"][args.results_key] if args.results_key else j
    got, ref = export(args.leg_dir.resolve(), args.stem, args.leg_type, args.duration_ps, stored)
    print(f"{args.stem}: endpoint {got:.4f} (stored {ref:.4f}) kcal/mol -> {OUT}")


if __name__ == "__main__":
    main()
