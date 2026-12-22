"""Unit handling for the analysis layer.

Policy for this repo, enforced here and nowhere else:

* GROMACS speaks **kJ/mol**. ``alchemlyb``/``pymbar`` give us reduced (dimensionless)
  free energies, which we multiply by kT to get kJ/mol.
* The analysis layer above the MBAR step speaks **kcal/mol**, always.
* The conversion happens exactly once, at the boundary, in :func:`kj_to_kcal`.

There is no unit-aware number type here on purpose: adding ``pint`` would be one
more pinned dependency for a repo whose point is the thermodynamics. Instead we
use a cheap tripwire, :func:`check_kcal_magnitude`, which catches the one mistake
that actually happens in practice -- feeding kJ/mol into a function that expects
kcal/mol. A 40 kJ/mol binding free energy is ~9.6 kcal/mol (plausible); a
40 kcal/mol binding free energy is 167 kJ/mol (not a thing). So a magnitude
filter catches the factor-of-4.184 slip, which is the whole point.
"""

from __future__ import annotations

from typing import Iterable

import numpy as np

__all__ = [
    "KJ_PER_KCAL",
    "KCAL_PER_KJ",
    "KB_KCAL",
    "KB_KJ",
    "LN10",
    "UnitError",
    "kj_to_kcal",
    "kcal_to_kj",
    "kT_kcal",
    "kT_kj",
    "check_kcal_magnitude",
]

#: Thermochemical calorie, exact by definition.
KJ_PER_KCAL: float = 4.184
KCAL_PER_KJ: float = 1.0 / KJ_PER_KCAL

#: Boltzmann constant / gas constant.
#: 8.314462618 J/mol/K (CODATA 2018) -> kJ/mol/K, then kcal/mol/K.
KB_KJ: float = 8.314462618e-3
KB_KCAL: float = KB_KJ * KCAL_PER_KJ  # 0.0019872043 kcal/mol/K

#: ln(10), the conversion between pKa units and free energy.
LN10: float = float(np.log(10.0))

#: Largest |free energy| in kcal/mol the *combination* layer will accept.
#:
#: Chosen, not guessed. The strongest known protein-ligand complex
#: (biotin-streptavidin) is about -21 kcal/mol, and solution offsets from pKa
#: span at most ~8 pH units = 11 kcal/mol. So 30 kcal/mol is comfortably above
#: anything legitimate here while still catching the realistic failure: a
#: -9 kcal/mol binding free energy left in kJ/mol is -38, which a looser
#: threshold would wave through. Do NOT reuse this constant for per-leg
#: decoupling free energies, which really can exceed 30 kcal/mol -- those live
#: below the conversion boundary and are checked in kJ/mol.
IMPLAUSIBLE_KCAL: float = 30.0


class UnitError(ValueError):
    """Raised when a quantity looks like it is in the wrong energy unit."""


def kj_to_kcal(x):
    """Convert kJ/mol -> kcal/mol. This is the single conversion boundary."""
    return np.asarray(x, dtype=float) * KCAL_PER_KJ if np.ndim(x) else float(x) * KCAL_PER_KJ


def kcal_to_kj(x):
    """Convert kcal/mol -> kJ/mol (for writing GROMACS inputs)."""
    return np.asarray(x, dtype=float) * KJ_PER_KCAL if np.ndim(x) else float(x) * KJ_PER_KCAL


def kT_kcal(temperature_K: float) -> float:
    """Thermal energy kT in kcal/mol.

    At 298 K (the project temperature) this is 0.59219 kcal/mol, so one pH unit
    away from a pKa costs ``ln(10) * kT = 1.3636`` kcal/mol.
    """
    if temperature_K <= 0:
        raise ValueError(f"temperature must be positive, got {temperature_K}")
    return KB_KCAL * float(temperature_K)


def kT_kj(temperature_K: float) -> float:
    """Thermal energy kT in kJ/mol."""
    if temperature_K <= 0:
        raise ValueError(f"temperature must be positive, got {temperature_K}")
    return KB_KJ * float(temperature_K)


def check_kcal_magnitude(values: Iterable[float], name: str = "value") -> np.ndarray:
    """Tripwire against kJ/mol values reaching a kcal/mol function.

    Heuristic, not a type system: rejects any |value| above
    :data:`IMPLAUSIBLE_KCAL` kcal/mol. The error message names the suspected
    cause so the fix is obvious.

    Returns the values as a float array so callers can use it inline.
    """
    arr = np.atleast_1d(np.asarray(values, dtype=float))
    if not np.all(np.isfinite(arr)):
        raise UnitError(f"{name} contains non-finite entries: {arr}")
    bad = np.abs(arr) > IMPLAUSIBLE_KCAL
    if np.any(bad):
        offenders = arr[bad]
        raise UnitError(
            f"{name} has entries with |value| > {IMPLAUSIBLE_KCAL} kcal/mol: "
            f"{offenders.tolist()}. The analysis layer is kcal/mol only. "
            f"If these are kJ/mol, convert with units.kj_to_kcal() first "
            f"(dividing by {KJ_PER_KCAL} would give {(offenders * KCAL_PER_KJ).tolist()})."
        )
    return arr
