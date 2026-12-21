r"""Tests for the Boresch standard-state correction.

The first test is the one that matters: it reproduces dG_confine for the phenol
pilot (T4L L99A/M102Q, PDB 1LI2), the project's own setup, reported in
docs/PILOT_SETUP_REPORT.md on the pilot branch. Everything else checks that the
refactor did not quietly change behaviour, and pins the analytic scalings that
make the formula auditable without a reference implementation.
"""

import json
import math

import numpy as np
import pytest

from analysis import units as u
from analysis.restraints import (
    DEFAULT_K_ANGLE_KJ_RAD2,
    DEFAULT_K_R_KJ_NM2,
    STANDARD_VOLUME_NM3,
    AnchorGeometryWarning,
    boresch_correction,
    check_anchor_geometry,
    read_restraints_json,
    validate_polar_angles,
    write_restraints_json,
)

# The reference geometry from the phenol pilot (T4L L99A/M102Q, 1LI2): means
# over the 10 ns unrestrained complex MD, anchors chosen by MDRestraintsGenerator
# (ligand C5/C6/C1; protein Ala99 CA, Ala99 C, Ile100 N):
#   r0  (L1-P1)        0.3948 nm, K = 4184.0
#   thA (L1-P1-P2)     82.9 deg,  K = 41.84
#   thB (L2-L1-P1)     66.9 deg,  K = 41.84
#   three dihedrals,   all K = 41.84
# Rounded to the precision quoted in the project notes; the unrounded means give
# +7.16199, which agrees to well inside the 5e-4 tolerance below.
REF = dict(r0=0.3948, thA=82.9, thB=66.9)

#: The pilot temperature (ref_t in the production mdp).
REF_T = 298.0

#: dG for REF at REF_T, to three decimals, kcal/mol.
REF_DG_OFF = -7.162
REF_DG_ON = +7.162

#: The module default temperature (the production ref_t). Same as REF_T.
DEFAULT_T = 298.0

#: The temperature the legacy restraints script used. Kept only for the
#: scaling test below, whose -1.2399 kcal/mol is quoted at 300 K.
LEGACY_T = 300.0


# ==========================================================================
# The regression test: reproduce the existing numbers
# ==========================================================================


def test_reproduces_the_reference_numbers():
    """Agreement with the phenol pilot's dG_confine at 298 K.

    If this fails, the code changed the science and not just the shape of the
    code.
    """
    c = boresch_correction(**REF, T=REF_T)
    assert c.dG_release_kcal == pytest.approx(REF_DG_OFF, abs=5e-4)
    assert c.dG_confine_kcal == pytest.approx(REF_DG_ON, abs=5e-4)


def test_defaults_match_the_legacy_protocol():
    """The defaults are the protocol, so changing them changes published numbers."""
    assert DEFAULT_K_R_KJ_NM2 == 4184.0
    assert DEFAULT_K_ANGLE_KJ_RAD2 == 41.84
    assert STANDARD_VOLUME_NM3 == 1.66
    # Passing them explicitly must give the same answer as relying on them.
    explicit = boresch_correction(
        r0=REF["r0"], thA=REF["thA"], thB=REF["thB"],
        K_r=4184.0, K_thA=41.84, K_thB=41.84,
        K_phiA=41.84, K_phiB=41.84, K_phiC=41.84,
        T=REF_T, V0=1.66,
    )
    assert explicit.dG_release_kcal == pytest.approx(REF_DG_OFF, abs=5e-4)
    implicit = boresch_correction(**REF, T=REF_T)
    assert explicit.dG_release_kcal == implicit.dG_release_kcal


def test_default_temperature_is_the_production_298K():
    """Default T matches the planned ref_t = 298 K, not the legacy script's 300 K."""
    c = boresch_correction(**REF)
    assert c.temperature_K == DEFAULT_T
    assert c.dG_confine_kcal == pytest.approx(REF_DG_ON, abs=5e-4)


def test_independent_reimplementation_of_the_formula():
    """Recompute from the formula in a different order, as an arithmetic check.

    Deliberately not a copy of the implementation: the bracket is assembled as
    a sum of logs rather than a product, so a mis-set exponent in either version
    shows up as a disagreement.
    """
    kT = u.KB_KJ * REF_T
    log_bracket = (
        math.log(8.0) + 2 * math.log(math.pi) + math.log(1.66)
        - 2 * math.log(0.3948)
        - math.log(math.sin(math.radians(82.9)))
        - math.log(math.sin(math.radians(66.9)))
        + 0.5 * (math.log(4184.0) + 5 * math.log(41.84))
        - 3 * (math.log(2.0) + math.log(math.pi) + math.log(kT))
    )
    expected_kcal = -kT * log_bracket * u.KCAL_PER_KJ
    assert boresch_correction(**REF, T=REF_T).dG_release_kcal == pytest.approx(
        expected_kcal, abs=1e-9
    )


def test_the_two_signs_are_exact_negatives():
    c = boresch_correction(**REF)
    assert c.dG_confine_kcal == pytest.approx(-c.dG_release_kcal, abs=0.0)
    # And the sign is the physically meaningful way round: releasing a confined
    # ligand into the standard state gains entropy, so it is favourable.
    assert c.dG_release_kcal < 0
    assert c.dG_confine_kcal > 0


def test_volume_ratio_is_dimensionless_and_sane():
    c = boresch_correction(**REF, T=REF_T)
    # exp(+dG_confine / kT) at 298 K: the ratio IS the correction, exponentiated.
    assert c.volume_ratio == pytest.approx(
        math.exp(c.dG_confine_kcal / u.kT_kcal(REF_T)), rel=1e-9
    )
    assert c.volume_ratio == pytest.approx(1.79e5, rel=1e-2)
    assert 1e3 < c.volume_ratio < 1e6  # the documented sane range for real anchors


def test_result_records_its_inputs():
    """The result object must be self-describing, so restraints.json is auditable."""
    c = boresch_correction(**REF, T=298.0)
    assert c.r0_nm == 0.3948
    assert c.theta_A_deg == 82.9
    assert c.theta_B_deg == 66.9
    assert c.temperature_K == 298.0
    assert c.V0_nm3 == STANDARD_VOLUME_NM3
    assert c.force_constants_kj["K_r_kJ_mol_nm2"] == 4184.0
    assert "dG_bind" in c.cycle_note


# ==========================================================================
# Analytic scalings -- each factor of the formula, checked separately
# ==========================================================================


def test_force_constant_scaling():
    r"""Doubling all six constants shifts the release free energy by :math:`-k_BT\ln 8`.

    Because :math:`\sqrt{\prod_{i=1}^{6} 2K_i} = 2^3 \sqrt{\prod K_i}`. At 300 K
    that is -1.24 kcal/mol, i.e. stiffer restraints confine harder and cost more
    to put on.
    """
    base = boresch_correction(**REF, T=LEGACY_T)
    doubled = boresch_correction(
        **REF,
        T=LEGACY_T,
        K_r=2 * DEFAULT_K_R_KJ_NM2,
        K_thA=2 * DEFAULT_K_ANGLE_KJ_RAD2,
        K_thB=2 * DEFAULT_K_ANGLE_KJ_RAD2,
        K_phiA=2 * DEFAULT_K_ANGLE_KJ_RAD2,
        K_phiB=2 * DEFAULT_K_ANGLE_KJ_RAD2,
        K_phiC=2 * DEFAULT_K_ANGLE_KJ_RAD2,
    )
    shift = doubled.dG_release_kcal - base.dG_release_kcal
    assert shift == pytest.approx(-u.kT_kcal(LEGACY_T) * math.log(8.0), abs=1e-9)
    assert shift == pytest.approx(-1.2399, abs=1e-3)
    # Stiffer restraints => bigger penalty to add to the binding free energy.
    assert doubled.dG_confine_kcal > base.dG_confine_kcal


def test_single_force_constant_scaling():
    """One constant doubled shifts by -kT ln(sqrt 2); the square root is explicit."""
    base = boresch_correction(**REF)
    one = boresch_correction(**REF, K_r=2 * DEFAULT_K_R_KJ_NM2)
    assert one.dG_release_kcal - base.dG_release_kcal == pytest.approx(
        -u.kT_kcal(DEFAULT_T) * 0.5 * math.log(2.0), abs=1e-9
    )


def test_standard_volume_scaling():
    """V0 enters linearly inside the log: the standard state, and nothing else."""
    base = boresch_correction(**REF, V0=1.66)
    doubled = boresch_correction(**REF, V0=3.32)
    assert doubled.dG_release_kcal - base.dG_release_kcal == pytest.approx(
        -u.kT_kcal(DEFAULT_T) * math.log(2.0), abs=1e-9
    )


def test_jacobian_r_squared_scaling():
    r"""Doubling :math:`r_0` shifts by :math:`+2k_BT\ln 2` -- the :math:`r^2` Jacobian.

    A longer anchor distance means the restrained ligand sweeps a larger
    spherical shell for the same angular stiffness, so it is less confined and
    the release free energy is less favourable. This is a real effect, not a
    bookkeeping one: a distant anchor atom restrains orientation more weakly.
    """
    base = boresch_correction(**REF)
    far = boresch_correction(r0=2 * REF["r0"], thA=REF["thA"], thB=REF["thB"])
    assert far.dG_release_kcal - base.dG_release_kcal == pytest.approx(
        +2 * u.kT_kcal(DEFAULT_T) * math.log(2.0), abs=1e-9
    )


def test_jacobian_sine_scaling():
    r"""The :math:`1/(\sin\theta_A\sin\theta_B)` factor, checked at 90 degrees.

    At thA = thB = 90 degrees both sines are 1 and the Jacobian term drops out
    entirely, which makes it the cleanest possible anchor geometry and the right
    thing for an anchor picker to aim at.
    """
    right_angles = boresch_correction(r0=REF["r0"], thA=90.0, thB=90.0)
    tilted = boresch_correction(**REF)
    kT = u.kT_kcal(DEFAULT_T)
    expected = kT * (
        math.log(math.sin(math.radians(REF["thA"])))
        + math.log(math.sin(math.radians(REF["thB"])))
    )
    assert tilted.dG_release_kcal - right_angles.dG_release_kcal == pytest.approx(
        expected, abs=1e-9
    )
    # Tilting away from 90 degrees always makes the release MORE favourable
    # (the Jacobian shrinks the free ligand's accessible volume less than...
    # no: sin < 1 inflates the numerator, so the ratio grows).
    assert tilted.dG_release_kcal < right_angles.dG_release_kcal


def test_temperature_dependence():
    """kT appears both as a prefactor and inside the log, so this is not linear in T."""
    at_298 = boresch_correction(**REF, T=298.0)
    at_300 = boresch_correction(**REF, T=300.0)
    assert at_298.dG_release_kcal != at_300.dG_release_kcal
    # The 2 K mismatch between the legacy mdp (ref_t = 298) and the legacy
    # restraints script (T = 300) is worth this much:
    assert abs(at_298.dG_release_kcal - at_300.dG_release_kcal) == pytest.approx(0.036, abs=0.002)


def test_temperature_mismatch_is_small_but_not_negligible():
    """0.03 kcal/mol is well below the MBAR error, but it is a systematic, free fix.

    Quantified here so the decision to unify the temperature is made on a number
    rather than on principle: it does not matter much, and it costs nothing.
    """
    delta = abs(
        boresch_correction(**REF, T=298.0).dG_release_kcal
        - boresch_correction(**REF, T=300.0).dG_release_kcal
    )
    assert 0.01 < delta < 0.10


# ==========================================================================
# Anchor geometry: the practical trap
# ==========================================================================


@pytest.mark.parametrize("bad_angle", [0.5, 3.0, 9.9, 170.1, 177.0, 179.5])
def test_warns_on_near_collinear_anchors(bad_angle):
    """Within 10 degrees of 0 or 180, the formula is being used out of range."""
    with pytest.warns(AnchorGeometryWarning, match="collinear"):
        boresch_correction(r0=REF["r0"], thA=bad_angle, thB=90.0)
    with pytest.warns(AnchorGeometryWarning, match="collinear"):
        boresch_correction(r0=REF["r0"], thA=90.0, thB=bad_angle)


@pytest.mark.parametrize("ok_angle", [10.1, 30.0, 66.9, 82.9, 90.0, 169.0])
def test_does_not_warn_on_reasonable_anchors(ok_angle):
    import warnings as _w

    with _w.catch_warnings():
        _w.simplefilter("error", AnchorGeometryWarning)
        boresch_correction(r0=REF["r0"], thA=ok_angle, thB=90.0)


def test_reference_geometry_is_clean():
    """The phenol pilot anchors pass the geometry check -- stated, not assumed."""
    assert check_anchor_geometry(REF["thA"], REF["thB"]) == []


def test_near_collinear_still_returns_a_number_but_an_inflated_one():
    """Warn, do not crash: the user may be reproducing someone else's bad choice.

    But show how bad it is. At thA = 2 degrees the correction is inflated by
    about 2 kcal/mol (-kT ln sin 2 deg = +1.99 at 298 K) relative to a
    right-angle anchor -- larger than most of
    the effects this repo is trying to measure.
    """
    with pytest.warns(AnchorGeometryWarning):
        bad = boresch_correction(r0=REF["r0"], thA=2.0, thB=90.0)
    good = boresch_correction(r0=REF["r0"], thA=90.0, thB=90.0)
    assert np.isfinite(bad.dG_release_kcal)
    assert bad.dG_release_kcal - good.dG_release_kcal < -1.9


def test_exactly_collinear_raises():
    with pytest.warns(AnchorGeometryWarning), pytest.raises(ValueError, match="singular"):
        boresch_correction(r0=REF["r0"], thA=0.0, thB=90.0)
    with pytest.warns(AnchorGeometryWarning), pytest.raises(ValueError, match="singular"):
        boresch_correction(r0=REF["r0"], thA=90.0, thB=0.0)


def test_numerically_collinear_raises_even_though_sin_pi_is_not_zero():
    """sin(radians(180)) is 1.22e-16 in double precision, not 0.

    Without a threshold, a 180 degree anchor returns a number assembled from
    floating-point noise instead of raising. Pinned because it is the kind of
    thing that silently produces a 20 kcal/mol 'correction'.
    """
    assert math.sin(math.radians(180.0)) != 0.0
    assert math.sin(math.radians(180.0)) < 1e-15
    with pytest.warns(AnchorGeometryWarning), pytest.raises(ValueError, match="singular"):
        boresch_correction(r0=REF["r0"], thA=180.0, thB=90.0)


def test_tiny_but_meaningful_angle_only_warns():
    """1e-5 degrees is absurd but not numerically degenerate: warn, do not raise."""
    with pytest.warns(AnchorGeometryWarning):
        c = boresch_correction(r0=REF["r0"], thA=1e-5, thB=90.0)
    assert np.isfinite(c.dG_release_kcal)


@pytest.mark.parametrize("thA, thB", [(-5.0, 90.0), (90.0, 200.0), (-61.8, -102.7)])
def test_angle_outside_range_raises(thA, thB):
    """A negative or >180 deg angle is an input error (a dihedral or radians), not a warning.

    (-61.8, -102.7) is the dangerous case: both sines are negative, so their
    product is positive and the formula would return a plausible number.
    """
    with pytest.raises(ValueError, match=r"outside \[0, 180\]"):
        check_anchor_geometry(thA, thB)
    with pytest.raises(ValueError, match=r"outside \[0, 180\]"):
        boresch_correction(r0=REF["r0"], thA=thA, thB=thB)
    # Turning off the collinearity warning must not turn off validation.
    with pytest.raises(ValueError, match=r"outside \[0, 180\]"):
        boresch_correction(r0=REF["r0"], thA=thA, thB=thB, warn_collinear=False)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), -float("inf")])
def test_non_finite_angle_raises(bad):
    with pytest.raises(ValueError, match="not a finite angle"):
        validate_polar_angles(bad, 90.0)
    with pytest.raises(ValueError, match="not a finite angle"):
        boresch_correction(r0=REF["r0"], thA=90.0, thB=bad, warn_collinear=False)


def test_boundary_angles_are_valid_input():
    """0 and 180 are valid angles (singular, so the formula raises later, but not as range errors)."""
    validate_polar_angles(0.0, 180.0)


def test_check_anchor_geometry_can_raise_instead():
    with pytest.raises(ValueError, match="collinear"):
        check_anchor_geometry(1.0, 90.0, raise_instead=True)


def test_custom_margin():
    import warnings as _w

    with _w.catch_warnings():
        _w.simplefilter("error", AnchorGeometryWarning)
        boresch_correction(r0=REF["r0"], thA=5.0, thB=90.0, warn_collinear=False)
    with _w.catch_warnings():
        _w.simplefilter("ignore", AnchorGeometryWarning)
        assert check_anchor_geometry(15.0, 90.0, margin_deg=20.0) != []
        assert check_anchor_geometry(15.0, 90.0, margin_deg=10.0) == []


# ==========================================================================
# Input validation
# ==========================================================================


@pytest.mark.parametrize("bad", [0.0, -0.1])
def test_nonpositive_r0_rejected(bad):
    with pytest.raises(ValueError, match="r0"):
        boresch_correction(r0=bad, thA=REF["thA"], thB=REF["thB"])


@pytest.mark.parametrize("bad", [0.0, -1.66])
def test_nonpositive_V0_rejected(bad):
    with pytest.raises(ValueError, match="V0"):
        boresch_correction(**REF, V0=bad)


@pytest.mark.parametrize("bad", [0.0, -300.0])
def test_nonpositive_temperature_rejected(bad):
    with pytest.raises(ValueError, match="T must be positive"):
        boresch_correction(**REF, T=bad)


def test_zero_force_constant_rejected_with_an_explanation():
    """A zero K means that DOF is unrestrained and the formula no longer applies."""
    with pytest.raises(ValueError, match="assumes all six"):
        boresch_correction(**REF, K_phiC=0.0)


# ==========================================================================
# Auditability
# ==========================================================================


def test_restraints_json_round_trip(tmp_path):
    c = boresch_correction(**REF, T=REF_T)
    anchors = {
        "protein": [
            {"index": 1564, "resname": "ALA", "resid": 99, "name": "CA"},
            {"index": 1570, "resname": "ALA", "resid": 99, "name": "C"},
            {"index": 1572, "resname": "ILE", "resid": 100, "name": "N"},
        ],
        "ligand": [
            {"index": 2607, "resname": "LIG", "resid": 163, "name": "C5"},
            {"index": 2608, "resname": "LIG", "resid": 163, "name": "C6"},
            {"index": 2603, "resname": "LIG", "resid": 163, "name": "C1"},
        ],
    }
    path = write_restraints_json(
        tmp_path / "T4L_LIG1" / "restraints.json",
        c,
        anchors,
        extra={"rmsf_window_ns": 2.0, "selection_criteria": "buried, low-RMSF, non-collinear"},
    )
    assert path.exists()

    back = read_restraints_json(path)
    assert back["correction"]["dG_release_kcal"] == pytest.approx(REF_DG_OFF, abs=5e-4)
    assert back["anchor_atoms"]["ligand"][0]["name"] == "C5"
    assert back["geometry_warnings"] == []
    assert back["extra"]["rmsf_window_ns"] == 2.0
    # Human-readable labels survive, because indices alone go stale on rebuild.
    assert all("resname" in a for a in back["anchor_atoms"]["protein"])
    # Valid JSON, stable key order, so diffs are reviewable.
    assert json.loads(path.read_text()) == back


def test_restraints_json_records_geometry_problems(tmp_path):
    with pytest.warns(AnchorGeometryWarning):
        c = boresch_correction(r0=REF["r0"], thA=3.0, thB=90.0)
    path = write_restraints_json(tmp_path / "restraints.json", c, {"protein": [], "ligand": []})
    back = read_restraints_json(path)
    assert len(back["geometry_warnings"]) == 1
    assert "collinear" in back["geometry_warnings"][0]


def test_writing_json_does_not_re_warn(tmp_path, recwarn):
    """The warning fires at computation time, not every time the result is serialised."""
    with pytest.warns(AnchorGeometryWarning):
        c = boresch_correction(r0=REF["r0"], thA=3.0, thB=90.0)
    recwarn.clear()
    write_restraints_json(tmp_path / "r.json", c, {})
    assert not [w for w in recwarn if issubclass(w.category, AnchorGeometryWarning)]
