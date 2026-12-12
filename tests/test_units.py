"""Unit-handling tests.

The point of this file is narrow and specific: make sure a kJ/mol number can
never reach the combination step wearing a kcal/mol label.
"""

import numpy as np
import pytest

from analysis import multistate as ms
from analysis import units as u


# --------------------------------------------------------------------------
# Round trips and constants
# --------------------------------------------------------------------------


@pytest.mark.parametrize("x", [0.0, 1.0, -41.84, 123.456, -9.1])
def test_kj_kcal_round_trip(x):
    assert u.kcal_to_kj(u.kj_to_kcal(x)) == pytest.approx(x, abs=1e-12)
    assert u.kj_to_kcal(u.kcal_to_kj(x)) == pytest.approx(x, abs=1e-12)


def test_calorie_is_exact():
    # 1 kcal = 4.184 kJ by definition of the thermochemical calorie.
    assert u.kj_to_kcal(4.184) == pytest.approx(1.0, abs=1e-15)


def test_gas_constant_matches_the_reference_script():
    # The legacy restraints.py uses K = 8.314472e-3 kJ/mol/K (CODATA 2002).
    # We use CODATA 2018, 8.314462618e-3. The difference is 1.1 ppm and must
    # stay far below any number we report, so assert the agreement explicitly
    # rather than leaving a silent discrepancy between old and new code.
    legacy = 8.314472e-3
    assert u.KB_KJ == pytest.approx(legacy, rel=2e-6)


def test_kT_values_at_300K():
    kT = u.kT_kcal(300.0)
    assert kT == pytest.approx(0.596161, abs=1e-5)
    # One pH unit away from a pKa costs ln(10) kT.
    assert u.LN10 * kT == pytest.approx(1.372712, abs=1e-5)


@pytest.mark.parametrize("bad_T", [0.0, -1.0, -300.0])
def test_nonpositive_temperature_rejected(bad_T):
    with pytest.raises(ValueError):
        u.kT_kcal(bad_T)


# --------------------------------------------------------------------------
# The tripwire
# --------------------------------------------------------------------------


def test_check_kcal_magnitude_passes_plausible_values():
    out = u.check_kcal_magnitude([-9.1, -11.3, 0.0], "dG")
    assert np.allclose(out, [-9.1, -11.3, 0.0])


def test_check_kcal_magnitude_rejects_nonfinite():
    with pytest.raises(u.UnitError):
        u.check_kcal_magnitude([np.nan, -9.1], "dG")
    with pytest.raises(u.UnitError):
        u.check_kcal_magnitude([np.inf], "dG")


def test_realistic_kj_binding_free_energies_never_reach_combine():
    """The case the threshold was actually chosen for.

    A pair of perfectly ordinary binding free energies, -9.1 and -11.3 kcal/mol,
    left in kJ/mol as -38.1 and -47.3. Both are implausible as kcal/mol
    (nothing binds a protein at -38 kcal/mol), so the tripwire must fire. This
    is the mistake that happens in practice, because GROMACS hands you kJ/mol
    and the numbers still *look* like free energies.
    """
    dG_kcal = np.array([-9.1, -11.3])
    dG_kj = u.kcal_to_kj(dG_kcal)  # -38.1, -47.3 kJ/mol
    assert np.all(np.abs(dG_kj) > u.IMPLAUSIBLE_KCAL)

    # Correct units: works.
    dG_eff, _, _ = ms.combine(dG_kcal, [0.0, 1.0], 300.0)
    assert np.isfinite(dG_eff)

    # Wrong units: refused, with a message that names the fix.
    with pytest.raises(u.UnitError, match="kcal/mol only"):
        ms.combine(dG_kj, [0.0, 1.0], 300.0)


def test_kj_offsets_never_reach_state_weights():
    # A 10 kcal/mol tautomer offset in kJ/mol is 41.84 -- over the threshold.
    with pytest.raises(u.UnitError):
        ms.state_weights(u.kcal_to_kj([0.0, 10.0]), 300.0)


def test_tripwire_message_suggests_the_conversion():
    with pytest.raises(u.UnitError) as exc:
        u.check_kcal_magnitude([-100.0], "dG_bind_kcal")
    msg = str(exc.value)
    assert "kj_to_kcal" in msg
    assert "dG_bind_kcal" in msg


def test_tripwire_is_a_heuristic_not_a_guarantee():
    """Documented blind spot: a small kJ/mol value looks like a small kcal/mol value.

    -4.0 kJ/mol is -0.96 kcal/mol. Nothing in this repo can tell those apart from
    the number alone, which is exactly why the conversion is confined to one
    function at the MBAR boundary instead of being re-derived per call site.
    """
    assert np.allclose(u.check_kcal_magnitude([-4.0], "dG"), [-4.0])
