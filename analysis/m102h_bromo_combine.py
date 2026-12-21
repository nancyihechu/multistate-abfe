"""Combine five MBAR legs, keeping the T5 water uncertainty shared."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from .multistate import State, combine_states
from .units import kT_kcal

T = 298.0
RT = kT_kcal(T)
OFFSETS = {1.98: "GFN2-xTB/ALPB", 3.01: "ωB97X-D/def2-TZVP/IEFPCM + xTB thermal"}
LEGS = ("T4_water", "T5_water", "T4_complex", "T5i_complex", "T5ii_complex")


def pose_sum(a, b):
    """Unweighted sum over distinct bound basins, with no normalization by two."""
    return -RT * np.logaddexp(-a / RT, -b / RT)


def tautomer_sum(t4, t5, offset, err4=0.0, err5=0.0):
    return combine_states([
        State("T4", t4, err4, kind="tautomer", offset_source="reference"),
        State("T5", t5, err5, offset, kind="tautomer", offset_source=OFFSETS[offset]),
    ], T, n_mc=None)


def combine_legs(legs, energies, errors):
    """Compute analytic errors from independent legs, not independent T5 poses."""
    values, sigmas = {}, {}
    for state in ("T4", "T5i", "T5ii"):
        complex_leg = state + "_complex"
        water = legs[complex_leg]["water_leg"]
        if water != state[:2] + "_water":
            raise ValueError(f"wrong water leg for {state}")
        correction = legs[complex_leg]["boresch"]["dG_confine_kcal"]
        values[state] = energies[water] - energies[complex_leg] + correction
        sigmas[state] = math.hypot(errors[water], errors[complex_leg])
    values["T5"] = float(pose_sum(values["T5i"], values["T5ii"]))
    terms = [errors["T5_water"]]
    for pose in ("T5i", "T5ii"):
        fraction = math.exp((values["T5"] - values[pose]) / RT)
        terms.append(fraction * errors[pose + "_complex"])
    sigmas["T5"] = math.hypot(*terms)
    for offset in OFFSETS:
        res = tautomer_sum(values["T4"], values["T5"], offset, sigmas["T4"], sigmas["T5"])
        key = f"combined_{offset}"
        values[key], sigmas[key] = res.dG_eff_kcal, res.sigma_analytic_kcal
    return values, sigmas


def summarise(legs):
    values = {k: v["mbar"]["dG_kcal"] for k, v in legs.items()}
    errors = {k: v["mbar"]["sigma_kcal"] for k, v in legs.items()}
    full, sigma = combine_legs(legs, values, errors)
    halves = [combine_legs(
        legs, {k: v["half_split"][h + "_kcal"] for k, v in legs.items()},
        {k: v["half_split"][h + "_sigma_kcal"] for k, v in legs.items()},
    ) for h in ("first", "second")]

    # Draw each leg once per trial. In particular, the same draw of T5_water
    # appears in both T5 poses, before the nonlinear pose sum.
    rng = np.random.default_rng(20261218)
    draws = {k: rng.normal(values[k], errors[k], 100_000) for k in LEGS}
    mc = {}
    for state in ("T4", "T5i", "T5ii"):
        c = state + "_complex"
        mc[state] = draws[legs[c]["water_leg"]] - draws[c] + legs[c]["boresch"]["dG_confine_kcal"]
    mc["T5"] = pose_sum(mc["T5i"], mc["T5ii"])
    for offset in OFFSETS:
        mc[f"combined_{offset}"] = pose_sum(mc["T4"], mc["T5"] + offset) - pose_sum(0, offset)
    return {k: {
        "dG_kcal": v, "sigma_kcal": sigma[k],
        "first": halves[0][0][k], "second": halves[1][0][k],
        "diff": halves[1][0][k] - halves[0][0][k],
        "sigma_diff": math.hypot(halves[0][1][k], halves[1][1][k]),
        "mc_16_50_84": np.percentile(mc[k], [16, 50, 84]).tolist(),
    } for k, v in full.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    legs = {k: json.loads((root / f"results_{k}.json").read_text()) for k in LEGS}
    for k, v in legs.items():
        if (v["name"] != k or v["temperature_K"] != T or v["duration_ps"] != 4000
                or v["n_windows"] != (20 if k.endswith("water") else 34)):
            raise ValueError(f"inconsistent leg: {k}")
    result = {"temperature_K": T, "offsets": OFFSETS, "offset_sigma": 0,
              "binding": summarise(legs), "legs": legs}
    (root / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result["binding"], indent=2))


if __name__ == "__main__":
    main()
