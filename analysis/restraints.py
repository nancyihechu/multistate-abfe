r"""Boresch orientational restraints: the analytic standard-state correction.

Refactored from the working script used for the LRRK2 and MU8843 ABFE runs
(``restraints.py``, six-coordinate Boresch set, :math:`K_r = 4184` kJ/mol/nm²,
all angular and dihedral constants 41.84 kJ/mol/rad², :math:`V^\circ = 1.66`
nm³). ``tests/test_restraints.py`` pins the reference numbers that script
produced, so this refactor is verifiable rather than merely plausible.

What the restraints are for
--------------------------
When you decouple a ligand from a protein, the last few lambda windows describe
a ligand that barely interacts with anything. Nothing holds it in the pocket, so
it wanders -- out of the site, into bulk solvent, sometimes out of the box and
back in somewhere useless. The sampling problem this creates is severe and it is
not fixed by running longer: the ligand has to find its way back to the site to
contribute, and it will not.

The fix is to tie the ligand to the protein with a set of restraints that hold
its position *and* its orientation, strongly enough that it cannot leave. Six
coordinates are needed and sufficient, because a rigid body in a reference frame
has six degrees of freedom: three translational, three rotational. The Boresch
set uses three protein anchor atoms (P1, P2, P3) and three ligand anchor atoms
(L1, L2, L3) and restrains

====================  =====================  ======================
coordinate            atoms                  degree of freedom
====================  =====================  ======================
:math:`r`             P1-L1                  radial position
:math:`\theta_A`      P2-P1-L1               polar angle
:math:`\theta_B`      P1-L1-L2               polar angle
:math:`\phi_A`        P3-P2-P1-L1            azimuth
:math:`\phi_B`        P2-P1-L1-L2            rotation about the P1-L1 axis
:math:`\phi_C`        P1-L1-L2-L3            ligand twist
====================  =====================  ======================

But those restraints are a fiction you introduced. They confine the ligand to a
small region of the configurational space that the real, standard-state free
ligand explores, so their effect has to be removed analytically. That removal is
what this module computes.

The formula
-----------
.. math::

    \Delta G_{\rm release}^{\circ} = -k_BT \ln\left[
        \frac{8\pi^2 V^\circ}{r_0^2 \sin\theta_A \sin\theta_B}
        \cdot
        \frac{\sqrt{K_r K_{\theta_A} K_{\theta_B} K_{\phi_A} K_{\phi_B} K_{\phi_C}}}
             {(2\pi k_BT)^3}
    \right]

Three factors, each with a job. Taking them one at a time, because this is the
formula people copy without reading:

**1.** :math:`8\pi^2 V^\circ` -- *the space the free ligand is entitled to.*
:math:`V^\circ = 1.66` nm³ is the volume per molecule at the 1 M standard state
(:math:`1/N_A` litres per mole). :math:`8\pi^2` is the total orientational
volume: integrating the Euler angles,
:math:`\int_0^{2\pi}\!d\phi \int_0^{\pi}\!\sin\theta\, d\theta \int_0^{2\pi}\!d\psi = 8\pi^2`.
So the numerator is the position-and-orientation volume of one unrestrained
molecule at standard concentration. This is the only place the standard state
enters, which is why the result is called a standard-state correction.

**2.** :math:`r_0^2 \sin\theta_A \sin\theta_B` -- *the Jacobian, and the reason
anchor geometry matters.* The six restrained coordinates are curvilinear, not
Cartesian. Converting the volume element from Cartesian-plus-Euler to
:math:`(r, \theta_A, \theta_B, \phi_A, \phi_B, \phi_C)` produces

.. math:: dV\, d\Omega = r^2 \sin\theta_A \sin\theta_B \;
          dr\, d\theta_A\, d\theta_B\, d\phi_A\, d\phi_B\, d\phi_C

-- the same :math:`r^2 \sin\theta` you get in spherical polars, once for each of
the two angular pairs. Evaluated at the restraint minimum, it converts the
Gaussian widths of factor 3 (which are measured in the curvilinear coordinates)
into an actual volume. This factor is also the practical trap: as
:math:`\theta_A` or :math:`\theta_B` approaches 0 or :math:`\pi`,
:math:`\sin\theta \to 0`, the correction diverges, and the harmonic
approximation behind it has already failed. See the warning this module raises
and :func:`check_anchor_geometry`.

**3.** :math:`\sqrt{\prod K} / (2\pi k_BT)^3` -- *the volume the restraints
actually allow.* Each harmonic restraint has a Gaussian partition function
:math:`\int e^{-\beta K x^2/2} dx = \sqrt{2\pi k_BT / K}`. Six of them multiply
to :math:`(2\pi k_BT)^3 / \sqrt{\prod K}`, and here it appears inverted, so the
whole bracket is

.. math:: \frac{\text{space a free ligand explores}}
               {\text{space the restrained ligand explores}}

a dimensionless ratio, large (here :math:`\sim 7\times10^4`) because restraints
confine hard. :math:`-k_BT \ln` of it is the free energy of **releasing** the
restrained, non-interacting ligand into the standard state: negative, because
releasing something gains entropy.

Note the factor-of-two convention. GROMACS bonded restraint potentials are
:math:`\tfrac12 K (x - x_0)^2` (``[ bonds ] type 6``, ``[ angles ] type 1``,
``[ dihedrals ] type 2``), which is the convention this formula assumes. Writing
:math:`K(x-x_0)^2` instead would be wrong by :math:`k_BT \ln 2^3 = 1.24`
kcal/mol at 300 K -- a large error that looks entirely reasonable.

Assumptions, which are real
---------------------------
* The restraints are harmonic and their wells are narrow compared with the
  curvature of the Jacobian (the angles must stay away from 0 and :math:`\pi`).
* The restrained, decoupled ligand samples the Gaussian fully, i.e. the
  restraints are strong enough to dominate but not so strong that the
  integrator struggles.
* The ligand is treated as rigid for the purpose of the orientational volume.
  Internal flexibility is handled by the decoupling legs, not here.
* ``couple-intramol`` must be the same in the water and complex legs. It does
  not change this correction, which only concerns the six external degrees of
  freedom, but it does change what the decoupled endpoint is, and the cycle
  only closes if both legs end at the same endpoint.

  - ``no`` (GROMACS default): intramolecular non-bonded interactions stay at
    full strength at every lambda (GROMACS replaces them with exclusions plus
    explicit pair interactions), so the endpoint is the ligand in vacuum.
  - ``yes`` (the existing protocol): intramolecular Coulomb and LJ are also
    switched off. The endpoint is still **not** fully non-interacting: the 1-4
    pair interactions (``[ pairs ]``) are not turned off, and all bonded terms
    (bonds, angles, dihedrals) remain. Calling it an "ideal gas" endpoint is
    therefore only approximately true.
"""

from __future__ import annotations

import dataclasses
import json
import math
import warnings
from pathlib import Path

import numpy as np

from .units import KB_KJ, KCAL_PER_KJ

__all__ = [
    "AnchorGeometryWarning",
    "validate_polar_angles",
    "BoreschCorrection",
    "DEFAULT_K_R_KJ_NM2",
    "DEFAULT_K_ANGLE_KJ_RAD2",
    "STANDARD_VOLUME_NM3",
    "COLLINEARITY_MARGIN_DEG",
    "boresch_correction",
    "check_anchor_geometry",
    "write_restraints_json",
    "read_restraints_json",
]


class AnchorGeometryWarning(UserWarning):
    """Raised when anchor angles are close enough to collinear to break the formula."""


#: Force constants used in the existing protocol, in GROMACS units.
DEFAULT_K_R_KJ_NM2: float = 4184.0
DEFAULT_K_ANGLE_KJ_RAD2: float = 41.84

#: Volume per molecule at the 1 M standard state: 1/(N_A * 1 mol/L) in nm^3.
STANDARD_VOLUME_NM3: float = 1.66

#: How close to 0 or 180 degrees an anchor angle may come before we complain.
#: 10 degrees is not arbitrary: sin(10 deg) = 0.174, so the Jacobian has already
#: inflated the correction by -kT ln(0.174) = +1.04 kcal/mol relative to a
#: right-angle anchor, and the harmonic well at K = 41.84 kJ/mol/rad^2 has a
#: 1-sigma width of sqrt(kT/K) = 0.24 rad = 14 degrees -- wider than the
#: distance to the singularity. At that point the Gaussian integral in factor 3
#: is being taken over a region where the Jacobian of factor 2 is not constant,
#: which is exactly the approximation the derivation makes.
COLLINEARITY_MARGIN_DEG: float = 10.0


@dataclasses.dataclass(frozen=True)
class BoreschCorrection:
    """Result of :func:`boresch_correction`, with both signs named explicitly.

    Sign conventions are the single most common way to get an ABFE wrong by
    twice the correction, so neither field is called "the" correction.

    Attributes
    ----------
    dG_release_kcal
        Free energy of **releasing** the restraints from the decoupled ligand
        into the standard state. Negative: releasing gains entropy. This is
        ``dG_off`` in the legacy script.
    dG_confine_kcal
        The reverse -- the free energy cost of **confining** a free,
        non-interacting ligand at standard state into the restrained geometry.
        Positive. This is ``dG_on`` in the legacy script, and it is the term
        that enters the binding free energy (see :attr:`cycle_note`).
    """

    dG_release_kcal: float
    dG_confine_kcal: float
    r0_nm: float
    theta_A_deg: float
    theta_B_deg: float
    temperature_K: float
    V0_nm3: float
    force_constants_kj: dict[str, float]
    #: Dimensionless bracket -- the ratio of accessible volumes. Useful for
    #: spotting a nonsense geometry: it should be 1e3-1e6 for sane anchors.
    volume_ratio: float

    @property
    def cycle_note(self) -> str:
        """How this number enters the binding free energy, written out.

        Derived by walking the cycle rather than quoted, because the sign
        depends on how the GROMACS legs are defined and every paper defines
        them differently.

        With the lambda schedule used in this repo, each leg's GROMACS
        free energy runs from lambda=0 to lambda=1:

        * complex leg: restraints ON, then Coulomb OFF, then vdW OFF
          => ``dG_cplx``
        * solvent leg: Coulomb OFF, then vdW OFF, no restraints
          => ``dG_wat``

        Starting from (free ligand at standard state + apo protein):

        1. decouple the ligand in water:  ``+dG_wat``
        2. confine the non-interacting ligand into the restrained geometry:
           ``+dG_confine``
        3. recouple it in the complex with restraints on:
           ``-(coul + vdW parts of dG_cplx)``
        4. switch the restraints off in the fully interacting complex:
           ``-(restraint part of dG_cplx)``

        Steps 3 and 4 together are ``-dG_cplx``, so

            dG_bind = dG_wat - dG_cplx + dG_confine

        ``dG_confine`` is positive, so it makes binding *weaker*. That is
        correct and is worth being comfortable with: a restraint that pins the
        ligand in the site artificially stabilises the complex, and the
        correction removes that. It grows as the restraints get stiffer, and it
        is cancelled in the total by the restraint-on work inside ``dG_cplx``,
        which grows too. The sum is force-constant independent in the limit of
        perfect sampling; checking that the two move in opposite directions
        when you change K is a cheap, real diagnostic of both.
        """
        return (
            "dG_bind = dG_wat - dG_cplx + dG_confine  "
            "(legs measured lambda=0 -> lambda=1; complex leg includes "
            "restraints-on; see the full walk-through in cycle_note.__doc__)"
        )

    def as_dict(self) -> dict:
        d = dataclasses.asdict(self)
        d["cycle"] = self.cycle_note
        return d


def validate_polar_angles(theta_A_deg: float, theta_B_deg: float) -> None:
    """Raise ``ValueError`` unless both polar angles are finite and in [0, 180] deg.

    A negative or >180 degree "angle" almost always means a signed dihedral
    was read in place of a bond angle. If both angles are negative, the
    product sin(thA) * sin(thB) is positive, so the formula would silently
    return a plausible-looking number. That is why this raises, not warns.
    """
    for name, value in (("theta_A", theta_A_deg), ("theta_B", theta_B_deg)):
        if not np.isfinite(value):
            raise ValueError(f"{name} = {value} is not a finite angle")
        if not (0.0 <= value <= 180.0):
            raise ValueError(
                f"{name} = {value:.2f} deg is outside [0, 180]; Boresch polar "
                "angles are bond angles, not signed dihedrals"
            )


def check_anchor_geometry(
    theta_A_deg: float,
    theta_B_deg: float,
    margin_deg: float = COLLINEARITY_MARGIN_DEG,
    raise_instead: bool = False,
    T: float = 298.0,
) -> list[str]:
    r"""Warn if either anchor angle is near-collinear.

    The :math:`1/(\sin\theta_A \sin\theta_B)` Jacobian diverges at 0 and
    :math:`\pi`. Long before it actually diverges, the harmonic treatment has
    stopped being valid: at :math:`K_\theta = 41.84` kJ/mol/rad² the restraint
    well is ~14° wide, so an anchor angle 10° from the pole has a well that
    overlaps the singularity.

    This is not a theoretical nicety. It is the most common practical failure in
    anchor selection, because the obvious atoms to pick -- the ones nearest the
    ligand, along the line between the two molecules -- are precisely the ones
    that make P2-P1-L1 close to 180°.

    Angles that are not finite or lie outside [0, 180] degrees are input
    errors, not geometry problems, and always raise :class:`ValueError`
    (see :func:`validate_polar_angles`). For valid angles, returns the list of
    near-collinearity problems found (empty if the geometry is fine), and
    issues an :class:`AnchorGeometryWarning` for each unless ``raise_instead``.
    ``T`` (K) is only used to express the Jacobian inflation in kcal/mol.
    """
    validate_polar_angles(theta_A_deg, theta_B_deg)
    problems: list[str] = []
    for name, value in (("theta_A", theta_A_deg), ("theta_B", theta_B_deg)):
        distance = min(value, 180.0 - value)
        if distance < margin_deg:
            sine = math.sin(math.radians(value))
            if sine <= 0.0:
                inflation = "infinite (exactly collinear)"
            else:
                inflation = (
                    f"{-KB_KJ * T * KCAL_PER_KJ * math.log(sine):+.2f} kcal/mol"
                )
            problems.append(
                f"{name} = {value:.2f} deg is only {distance:.2f} deg from "
                f"collinear (sin = {sine:.4f}). The 1/sin(theta) Jacobian "
                f"inflates the correction by {inflation} at {T:g} K relative to a "
                f"90 deg anchor, and the harmonic approximation behind it is "
                f"not valid this close to the pole. Pick different anchor atoms."
            )

    for p in problems:
        if raise_instead:
            raise ValueError(p)
        warnings.warn(p, AnchorGeometryWarning, stacklevel=2)
    return problems


def boresch_correction(
    r0: float,
    thA: float,
    thB: float,
    K_r: float = DEFAULT_K_R_KJ_NM2,
    K_thA: float = DEFAULT_K_ANGLE_KJ_RAD2,
    K_thB: float = DEFAULT_K_ANGLE_KJ_RAD2,
    K_phiA: float = DEFAULT_K_ANGLE_KJ_RAD2,
    K_phiB: float = DEFAULT_K_ANGLE_KJ_RAD2,
    K_phiC: float = DEFAULT_K_ANGLE_KJ_RAD2,
    T: float = 298.0,
    V0: float = STANDARD_VOLUME_NM3,
    warn_collinear: bool = True,
) -> BoreschCorrection:
    r"""Analytic standard-state correction for a six-coordinate Boresch restraint set.

    See the module docstring for the derivation and for what each factor of the
    formula is doing.

    Parameters
    ----------
    r0
        Restrained P1-L1 distance at the restraint minimum, **nm**.
    thA, thB
        Restrained angles :math:`\theta_A` (P2-P1-L1) and :math:`\theta_B`
        (P1-L1-L2) at the minimum, **degrees** -- matching the units you read
        off the topology and the legacy script.
    K_r
        Distance force constant, **kJ/mol/nm²**, in the
        :math:`\tfrac12 K (r-r_0)^2` convention GROMACS uses.
    K_thA, K_thB, K_phiA, K_phiB, K_phiC
        Angular and dihedral force constants, **kJ/mol/rad²**, same convention.
    T
        Temperature, K. Default 298 K, the planned production temperature.
        Use the ``ref_t`` from the production mdp, not a remembered round
        number. The legacy LRRK2 reference numbers (6.673) were at 300 K.
    V0
        Standard-state volume per molecule, nm³. 1.66 for the 1 M standard
        state; change it only if you know why you are changing it.
    warn_collinear
        Run :func:`check_anchor_geometry` and warn on near-collinear anchors.
        Invalid angles (non-finite, or outside [0, 180] deg) raise
        ``ValueError`` regardless of this flag.

    Returns
    -------
    BoreschCorrection
        With ``dG_release_kcal`` (negative) and ``dG_confine_kcal`` (positive)
        named separately, both in **kcal/mol**. See
        :attr:`BoreschCorrection.cycle_note` for which one to add.

    Examples
    --------
    The reference geometry from the LRRK2 runs, at the legacy 300 K and at the
    298 K default:

    >>> c = boresch_correction(r0=0.632, thA=61.8, thB=102.7, T=300.0)
    >>> round(c.dG_release_kcal, 3)
    -6.673
    >>> round(c.dG_confine_kcal, 3)
    6.673
    >>> round(boresch_correction(r0=0.632, thA=61.8, thB=102.7).dG_confine_kcal, 3)
    6.64
    """
    if r0 <= 0:
        raise ValueError(f"r0 must be positive (nm), got {r0}")
    if V0 <= 0:
        raise ValueError(f"V0 must be positive (nm^3), got {V0}")
    if T <= 0:
        raise ValueError(f"T must be positive (K), got {T}")

    force_constants = {
        "K_r_kJ_mol_nm2": float(K_r),
        "K_thA_kJ_mol_rad2": float(K_thA),
        "K_thB_kJ_mol_rad2": float(K_thB),
        "K_phiA_kJ_mol_rad2": float(K_phiA),
        "K_phiB_kJ_mol_rad2": float(K_phiB),
        "K_phiC_kJ_mol_rad2": float(K_phiC),
    }
    for name, k in force_constants.items():
        if k <= 0:
            raise ValueError(
                f"{name} must be positive, got {k}. A zero force constant means "
                "that degree of freedom is unrestrained, and the analytic "
                "correction does not apply -- the formula assumes all six."
            )

    validate_polar_angles(thA, thB)
    if warn_collinear:
        check_anchor_geometry(thA, thB, T=T)

    # Degrees in, radians for the trigonometry. sin() wants radians; getting
    # this wrong is silent and gives a plausible-looking number.
    thA_rad = math.radians(float(thA))
    thB_rad = math.radians(float(thB))
    sin_product = math.sin(thA_rad) * math.sin(thB_rad)
    # Note the threshold rather than a test against exactly zero: sin(pi) in
    # double precision is 1.22e-16, not 0, so an anchor at exactly 180 degrees
    # would otherwise sail through and return a number built from floating-point
    # noise. Anything below 1e-12 is numerically collinear; a genuinely tiny but
    # meaningful angle of 1e-5 degrees gives a product of 1.7e-7 and still only
    # warns.
    if sin_product < 1e-12:
        raise ValueError(
            f"sin(thA) * sin(thB) = {sin_product:.3e} for thA = {thA} deg, "
            f"thB = {thB} deg; the correction is singular for collinear anchors "
            "and any number returned here would be meaningless. Choose "
            "different anchor atoms."
        )

    kT = KB_KJ * float(T)  # kJ/mol -- stay in GROMACS units until the last line

    # Factor 1 / Factor 2: space a free ligand explores, over the Jacobian.
    numerator = (8.0 * math.pi**2 * float(V0)) / (float(r0) ** 2 * sin_product)
    # Factor 3 (inverted): reciprocal of the restrained Gaussian volume.
    stiffness = math.sqrt(
        K_r * K_thA * K_thB * K_phiA * K_phiB * K_phiC
    ) / ((2.0 * math.pi * kT) ** 3)

    volume_ratio = numerator * stiffness
    dG_release_kj = -kT * math.log(volume_ratio)

    # The one and only unit conversion, at the boundary, as advertised.
    dG_release_kcal = dG_release_kj * KCAL_PER_KJ

    return BoreschCorrection(
        dG_release_kcal=float(dG_release_kcal),
        dG_confine_kcal=float(-dG_release_kcal),
        r0_nm=float(r0),
        theta_A_deg=float(thA),
        theta_B_deg=float(thB),
        temperature_K=float(T),
        V0_nm3=float(V0),
        force_constants_kj=force_constants,
        volume_ratio=float(volume_ratio),
    )


# ---------------------------------------------------------------------------
# Auditability: the chosen anchors and the resulting number, on disk
# ---------------------------------------------------------------------------


def write_restraints_json(
    path: str | Path,
    correction: BoreschCorrection,
    anchor_atoms: dict,
    extra: dict | None = None,
) -> Path:
    """Write the chosen anchors and the resulting correction to ``restraints.json``.

    One file per (ligand, state), so that six months later the number in the
    results table can be traced to the atoms it came from. This is the whole
    point: a standard-state correction is a few kcal/mol of the answer, and
    "the script printed it" is not an audit trail.

    ``anchor_atoms`` should carry both the indices and something human-readable
    (residue names and atom names), because indices alone become meaningless the
    moment the topology is rebuilt.
    """
    path = Path(path)
    payload = {
        "correction": correction.as_dict(),
        "anchor_atoms": anchor_atoms,
        "geometry_warnings": _collect_geometry_problems(correction),
    }
    if extra:
        payload["extra"] = extra
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return path


def _collect_geometry_problems(correction: BoreschCorrection) -> list[str]:
    """Geometry problems as data, without emitting warnings a second time."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", AnchorGeometryWarning)
        return check_anchor_geometry(
            correction.theta_A_deg, correction.theta_B_deg, T=correction.temperature_K
        )


def read_restraints_json(path: str | Path) -> dict:
    """Read back a ``restraints.json`` written by :func:`write_restraints_json`."""
    return json.loads(Path(path).read_text())
