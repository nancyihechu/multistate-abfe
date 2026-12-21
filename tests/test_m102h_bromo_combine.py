import math

import pytest

from analysis.m102h_bromo_combine import LEGS, RT, combine_legs, pose_sum, tautomer_sum


def test_distinct_equal_poses_have_twofold_degeneracy():
    assert pose_sum(-5, -5) == pytest.approx(-5 - RT * math.log(2))


def test_negligible_second_pose():
    assert pose_sum(-5, 12) == pytest.approx(-5, abs=1e-10)


def test_solution_weights_normalize_tautomers():
    ratio = math.exp(-1.98 / RT)
    expected = -RT * math.log((math.exp(4 / RT) + ratio * math.exp(6 / RT)) / (1 + ratio))
    assert tautomer_sum(-4, -6, 1.98).dG_eff_kcal == pytest.approx(expected)


def test_shared_water_uncertainty_does_not_average_down():
    legs = {k: {"water_leg": k[:2] + "_water", "boresch": {"dG_confine_kcal": 0}}
            for k in LEGS if k.endswith("complex")}
    errors = dict.fromkeys(LEGS, 0.0)
    errors["T5_water"] = 0.25
    _, sigma = combine_legs(legs, dict.fromkeys(LEGS, 0.0), errors)
    assert sigma["T5"] == pytest.approx(0.25)
