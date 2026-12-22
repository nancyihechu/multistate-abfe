r"""Tests for the multistate combination.

These are not coverage tests. Each one pins a statement that the README or
docs/THEORY.md makes out loud, so that the prose cannot drift away from the
code. If a test here fails, a sentence in the README has become false.
"""

import numpy as np
import pytest
from scipy import stats

from analysis import units as u
from analysis.multistate import (
    CombinedResult,
    MissingProvenanceError,
    State,
    analytic_sigma,
    combine,
    combine_states,
    join_states,
    monte_carlo_interval,
    naive_single_state,
    offset_loading_matrix,
    pka_err_to_offset_err,
    pka_error_source,
    solution_offset_from_pka,
    state_weights,
)

T = 300.0
KT = u.kT_kcal(T)


def mk(id_, dG, err=0.0, offset=0.0, offset_err=0.0, **kw):
    """Terse State constructor for tests; provenance filled in so it validates."""
    kw.setdefault("offset_source", "test fixture")
    return State(
        id=id_,
        dG_bind_kcal=dG,
        dG_bind_err_kcal=err,
        dG_sol_offset_kcal=offset,
        dG_sol_offset_err_kcal=offset_err,
        **kw,
    )


# ==========================================================================
# Section 1 sanity checks -- the four claims the method rests on
# ==========================================================================


@pytest.mark.parametrize(
    "dG, offsets",
    [
        ([-9.0, -11.0], [0.0, 1.5]),
        ([-5.0, -5.5, -12.0], [0.0, 0.4, 3.2]),
        ([-1.0, -20.0], [0.0, 8.0]),
        ([0.0, 0.0, 0.0], [0.0, 1.0, 2.0]),
        ([-11.0, -10.9], [0.0, -0.05]),
    ],
)
def test_combined_never_beats_the_best_state(dG, offsets):
    r"""Claim 1: :math:`\Delta G^{\rm eff} \ge \min_i \Delta G_i`.

    Combining states can never produce tighter binding than the best single
    state, because :math:`\sum_i w_i e^{-\beta \Delta G_i} \le
    e^{-\beta \Delta G_{\min}} \sum_i w_i = e^{-\beta \Delta G_{\min}}`.
    Mixing only ever costs you; the question is how much.
    """
    dG_eff, _, _ = combine(dG, offsets, T)
    assert dG_eff >= min(dG) - 1e-10


@pytest.mark.parametrize(
    "dG, offsets",
    [
        ([-9.0, -11.0], [0.0, 1.5]),
        ([-5.0, -5.5, -12.0], [0.0, 0.4, 3.2]),
    ],
)
def test_combined_is_bracketed_by_the_per_state_values(dG, offsets):
    """Corollary: the combined value also cannot be worse than the worst state."""
    dG_eff, _, _ = combine(dG, offsets, T)
    assert min(dG) - 1e-10 <= dG_eff <= max(dG) + 1e-10


def test_combined_beats_the_weighted_arithmetic_mean():
    r"""Jensen: :math:`\Delta G^{\rm eff} \le \sum_i w_i \Delta G_i`.

    Averaging the Boltzmann factors is not the same as averaging the free
    energies, and the exponential average is always the more favourable of the
    two. Anyone who 'averages their per-state ABFEs' is being pessimistic as
    well as wrong.
    """
    dG = [-9.0, -11.0, -10.0]
    offsets = [0.0, 1.0, 0.5]
    dG_eff, w, _ = combine(dG, offsets, T)
    arithmetic = float(np.dot(w, dG))
    assert dG_eff <= arithmetic + 1e-10
    assert dG_eff < arithmetic  # strictly, since the dG differ


@pytest.mark.parametrize("dominant_offset", [-15.0, -20.0, -25.0])
def test_single_dominant_weight_recovers_that_state(dominant_offset):
    r"""Claim 2: if :math:`w_1 \to 1` then :math:`\Delta G^{\rm eff} \to \Delta G_1`.

    This is the limit in which single-state ABFE is correct, and it is worth
    knowing where it lies. At 300 K an offset of -10 kcal/mol already gives
    :math:`w_1 = 1 - 5\times10^{-8}` -- and yet that is *not* enough here,
    because the rare state binds 6 kcal/mol better and a factor
    :math:`e^{+6/k_BT} \approx 2\times10^{4}` eats most of the population
    penalty. The limit needs the offset to beat the affinity gap, which is the
    same trade-off the whole repo is about. Hence -15 kcal/mol and beyond.

    Single-state ABFE is not wrong in general -- it is wrong when a competing
    state is within a few kT *after* its affinity advantage is counted.
    """
    dG = [-9.0, -15.0]  # state 2 binds far better but is vanishingly populated
    dG_eff, w, p = combine(dG, [dominant_offset, 0.0], T)
    assert w[0] == pytest.approx(1.0, abs=1e-4)
    assert dG_eff == pytest.approx(dG[0], abs=1e-3)
    # ...and it is the *solution* weight that does this, not the binding affinity:
    # the better binder still takes some bound population.
    assert p[1] > 0.0


@pytest.mark.parametrize("offsets", [[0.0, 0.0], [0.0, 2.0], [0.0, -3.7], [0.0, 1.0, 5.0]])
def test_equal_binding_free_energies_are_weight_independent(offsets):
    r"""Claim 3: if all :math:`\Delta G_i` are equal, the combination returns that value.

    No matter how the population is distributed. This is the control that says
    the machinery adds nothing when there is nothing to add -- state
    multiplicity by itself is not a free energy effect, only *differential*
    binding between states is.
    """
    common = -8.37
    dG = [common] * len(offsets)
    dG_eff, w, p = combine(dG, offsets, T)
    assert dG_eff == pytest.approx(common, abs=1e-12)
    # And the bound populations equal the solution weights: no reweighting.
    assert np.allclose(p, w, atol=1e-12)


@pytest.mark.parametrize(
    "dG, offsets",
    [
        ([-9.0, -11.0], [0.0, 1.5]),
        ([-5.0, -5.5, -12.0], [0.0, 0.4, 3.2]),
        ([-1.0, -25.0, -13.0], [0.0, 12.0, 6.0]),
    ],
)
def test_populations_are_normalised(dG, offsets):
    r"""Claim 4: :math:`\sum_i p_i^{\rm bound} = 1` and :math:`\sum_i w_i = 1`."""
    _, w, p = combine(dG, offsets, T)
    assert w.sum() == pytest.approx(1.0, abs=1e-12)
    assert p.sum() == pytest.approx(1.0, abs=1e-12)
    assert np.all(w >= 0) and np.all(p >= 0)


def test_reweighting_identity():
    r"""The relation that makes figure 2 readable.

    .. math:: \frac{p_i}{w_i} \Big/ \frac{p_j}{w_j} = e^{-\beta(\Delta G_i - \Delta G_j)}

    The enrichment of state *i* on binding, relative to state *j*, depends only
    on the difference of their binding free energies -- not on the weights. So
    the two stacked bars in figure 2 differ by exactly the per-state affinity
    ratio, which is why that figure is the whole argument in one picture.
    """
    dG = np.array([-11.0, -8.5])
    offsets = np.array([0.0, 1.2])
    _, w, p = combine(dG, offsets, T)
    lhs = (p[0] / w[0]) / (p[1] / w[1])
    rhs = np.exp(-(dG[0] - dG[1]) / KT)
    assert lhs == pytest.approx(rhs, rel=1e-10)


def test_the_cost_of_being_in_the_right_state():
    """The README's headline number: a 1%-populated state pays ~2.7 kcal/mol.

    Take a state that binds brilliantly (-14) but is 1% populated, against one
    that binds poorly (-5) and is 99% populated. The combined answer should be
    close to -14 + kT ln(1/0.01) = -11.3, i.e. the good binder minus its
    population penalty.
    """
    penalty = KT * np.log(1 / 0.01)
    assert penalty == pytest.approx(2.745, abs=0.01)  # 2.7 kcal/mol at 300 K

    offset_for_1_percent = KT * np.log(99.0)  # state 1 at 1%, state 2 at 99%
    dG_eff, w, p = combine([-14.0, -5.0], [offset_for_1_percent, 0.0], T)
    assert w[0] == pytest.approx(0.01, abs=1e-6)
    assert dG_eff == pytest.approx(-14.0 + penalty, abs=0.01)
    # The 1% state nonetheless owns the bound complex. That is the triage signal.
    assert p[0] > 0.99


# ==========================================================================
# Numerical hygiene
# ==========================================================================


def test_no_overflow_for_deeply_bound_states():
    """exp(+beta * 25 kcal/mol) is 1e18; the log-space implementation must not care."""
    dG_eff, _, p = combine([-25.0, -3.0], [0.0, 0.0], T)
    assert np.isfinite(dG_eff)
    assert dG_eff == pytest.approx(-25.0 + KT * np.log(2.0), abs=1e-6)
    assert np.isfinite(p).all()


def test_vanishing_weight_state_does_not_poison_the_sum():
    """A state 25 kcal/mol uphill in solution must drop out cleanly, not produce NaN.

    (25 rather than something more dramatic because units.IMPLAUSIBLE_KCAL caps
    the offsets this layer will accept at 30 kcal/mol -- an intentional trade:
    the tripwire that catches kJ/mol also forbids absurd offsets.)
    """
    dG_eff, w, p = combine([-9.0, -12.0], [0.0, 25.0], T)
    assert w[1] < 1e-15
    assert np.isfinite(dG_eff) and np.isfinite(p).all()
    assert dG_eff == pytest.approx(-9.0, abs=1e-9)
    assert p[1] < 1e-15


def test_mismatched_array_lengths_rejected():
    with pytest.raises(ValueError, match="offsets"):
        combine([-9.0, -10.0], [0.0], T)


def test_empty_input_rejected():
    with pytest.raises(ValueError):
        combine([], [], T)


# ==========================================================================
# Weights from pKa
# ==========================================================================


def test_pka_offset_sign_convention():
    """A base whose conjugate acid has pKa above the pH is mostly protonated."""
    # Conjugate acid pKa 8.3 at pH 7.4: cation favoured over neutral.
    off = solution_offset_from_pka(8.3, 7.4, T, proton_delta=+1)
    assert off < 0
    assert off == pytest.approx(-1.23544, abs=1e-5)

    # Below its pKa an acid stays protonated; above it, deprotonated.
    acid_deprot_low_pH = solution_offset_from_pka(4.5, 2.0, T, proton_delta=-1)
    acid_deprot_high_pH = solution_offset_from_pka(4.5, 7.4, T, proton_delta=-1)
    assert acid_deprot_low_pH > 0  # deprotonation is uphill at pH 2
    assert acid_deprot_high_pH < 0  # and downhill at pH 7.4


def test_pka_offset_at_the_pka_is_degenerate():
    """At pH = pKa the two states are 50:50, by definition of the pKa."""
    off = solution_offset_from_pka(7.4, 7.4, T, proton_delta=+1)
    assert off == 0.0
    w = state_weights([0.0, off], T)
    assert np.allclose(w, [0.5, 0.5])


def test_one_pH_unit_is_one_log_unit_of_population():
    """Sanity bridge between the pH world and the free energy world."""
    off = solution_offset_from_pka(pKa=8.4, pH=7.4, temperature_K=T, proton_delta=+1)
    assert off == pytest.approx(-u.LN10 * KT, rel=1e-12)
    w = state_weights([off, 0.0], T)
    assert w[0] / w[1] == pytest.approx(10.0, rel=1e-10)


def test_proton_delta_must_be_one_proton():
    with pytest.raises(ValueError, match="one proton at a time"):
        solution_offset_from_pka(8.3, 7.4, T, proton_delta=+2)


def test_pka_error_propagation_is_linear_and_large():
    """A +/- 1 unit predicted pKa is a 1.37 kcal/mol input uncertainty at 300 K.

    Worth stating because it is often bigger than the MBAR error it is being
    combined with -- which is the argument for recording pKa provenance in the
    config instead of hard-coding an offset.
    """
    assert pka_err_to_offset_err(1.0, T) == pytest.approx(1.372712, abs=1e-5)
    # Linear, so it scales exactly.
    assert pka_err_to_offset_err(0.7, T) == pytest.approx(0.7 * 1.372712, abs=1e-5)
    with pytest.raises(ValueError):
        pka_err_to_offset_err(-0.1, T)


# ==========================================================================
# Error propagation: analytic vs Monte Carlo
# ==========================================================================


def test_derivative_wrt_dG_is_the_bound_population():
    """Finite-difference check of the headline derivative, d(dG_eff)/d(dG_i) = p_i."""
    dG = np.array([-11.0, -9.0, -6.0])
    offsets = np.array([0.0, 0.8, 2.0])
    dG_eff, w, p = combine(dG, offsets, T)
    h = 1e-6
    for i in range(3):
        bumped = dG.copy()
        bumped[i] += h
        up, _, _ = combine(bumped, offsets, T)
        assert (up - dG_eff) / h == pytest.approx(p[i], abs=1e-5)


def test_derivative_wrt_offset_is_p_minus_w():
    """Finite-difference check of d(dG_eff)/dG_i^sol = p_i - w_i.

    The pretty one: sensitivity to a pKa is the *difference* between bound and
    free population. If binding does not reweight the states, the pKa does not
    matter at all.
    """
    dG = np.array([-11.0, -9.0, -6.0])
    offsets = np.array([0.0, 0.8, 2.0])
    dG_eff, w, p = combine(dG, offsets, T)
    h = 1e-6
    for i in range(3):
        bumped = offsets.copy()
        bumped[i] += h
        up, _, _ = combine(dG, bumped, T)
        assert (up - dG_eff) / h == pytest.approx(p[i] - w[i], abs=1e-5)


def test_pka_sensitivity_vanishes_without_reweighting():
    """Direct consequence: equal per-state dG => zero sensitivity to the offsets.

    So the pKa uncertainty and the multistate effect are the same phenomenon
    seen twice. You cannot have a large multistate correction and simultaneously
    claim the pKa does not matter.
    """
    dG = [-8.37, -8.37, -8.37]
    offsets = [0.0, 1.0, 2.5]
    _, w, p = combine(dG, offsets, T)
    sigma, var_dG, var_off = analytic_sigma(p, w, [0.3, 0.3, 0.3], [1.37, 1.37, 1.37])
    assert np.allclose(var_off, 0.0, atol=1e-20)
    assert sigma > 0  # the ABFE errors still contribute


def test_low_population_states_barely_affect_the_combined_error():
    """The README's 'you can afford a sloppy ABFE on a state that does not matter'.

    State 2 is 0.1% of the bound complex. Inflate its error tenfold and the
    combined uncertainty must hardly move.
    """
    dG = [-12.0, -7.0]
    offsets = [0.0, 0.0]
    _, w, p = combine(dG, offsets, T)
    assert p[1] < 1e-3

    tight, _, _ = analytic_sigma(p, w, [0.3, 0.3], [0.0, 0.0])
    sloppy, _, _ = analytic_sigma(p, w, [0.3, 3.0], [0.0, 0.0])
    assert sloppy == pytest.approx(tight, rel=1e-3)

    # Whereas inflating the *dominant* state's error moves it almost 1:1.
    dominant_sloppy, _, _ = analytic_sigma(p, w, [3.0, 0.3], [0.0, 0.0])
    assert dominant_sloppy == pytest.approx(10 * tight, rel=1e-2)


def test_analytic_and_mc_agree_when_well_conditioned():
    """Two near-degenerate states with small errors: delta method is fine."""
    dG = [-9.0, -9.2]
    offsets = [0.0, 0.3]
    errs = [0.15, 0.15]
    offset_errs = [0.0, 0.0]
    dG_eff, w, p = combine(dG, offsets, T)
    sigma, _, _ = analytic_sigma(p, w, errs, offset_errs)
    p16, p50, p84, _ = monte_carlo_interval(dG, errs, offsets, offset_errs, T, n_samples=40_000)
    sigma_mc = 0.5 * (p84 - p16)
    assert sigma_mc == pytest.approx(sigma, rel=0.05)
    assert p50 == pytest.approx(dG_eff, abs=0.05)


def test_delta_method_is_exact_for_a_dominated_case_with_only_abfe_errors():
    r"""The case where MC buys you nothing -- stated because it is counter-intuitive.

    When :math:`p_1 \to 1`, :math:`\Delta G^{\rm eff} \to \Delta G_1 +
    k_BT\ln(1/w_1)`, which is *linear* in :math:`\Delta G_1`. A Gaussian in
    gives a Gaussian out, so the delta method is not merely adequate, it is
    exact -- even with a 1.5 kcal/mol error bar. 'One state dominates' is
    therefore not the right trigger for reaching for Monte Carlo.
    """
    dG = [-12.0, -6.0]
    errs = [1.5, 1.5]
    offsets = [0.0, 0.0]
    offset_errs = [0.0, 0.0]
    dG_eff, w, p = combine(dG, offsets, T)
    assert p[0] > 0.9999
    sigma, _, _ = analytic_sigma(p, w, errs, offset_errs)
    p16, p50, p84, _ = monte_carlo_interval(dG, errs, offsets, offset_errs, T, n_samples=80_000)
    assert 0.5 * (p84 - p16) == pytest.approx(sigma, rel=0.02)
    assert p50 == pytest.approx(dG_eff, abs=0.02)


def test_mc_is_wider_and_skewed_when_states_are_degenerate_with_large_errors():
    """Failure mode 1: exponential-averaging bias.

    Two states at the same dG with sigma = 2 kcal/mol. The log-sum-exp is a soft
    minimum, so downward fluctuations are rewarded more than upward ones are
    punished. Assert the *direction*: the MC interval is wider than the analytic
    sigma, and the MC median sits BELOW (more favourable than) the point
    estimate. The point estimate is optimistic... no: it is the point estimate
    that is conservative here, and a reader who quotes only the analytic sigma
    understates both the spread and the skew.
    """
    dG = [-10.0, -10.0]
    errs = [2.0, 2.0]
    offsets = [0.0, 0.0]
    offset_errs = [0.0, 0.0]
    dG_eff, w, p = combine(dG, offsets, T)
    sigma, _, _ = analytic_sigma(p, w, errs, offset_errs)
    p16, p50, p84, samples = monte_carlo_interval(
        dG, errs, offsets, offset_errs, T, n_samples=80_000
    )
    sigma_mc = 0.5 * (p84 - p16)

    assert sigma_mc > sigma * 1.05, "MC must be materially wider here"
    assert p50 < dG_eff - 0.3, "MC median must sit below the point estimate"
    assert stats.skew(samples) < -0.05, "distribution must be left-skewed"
    # Asymmetric interval: the low side is longer than the high side.
    assert (dG_eff - p16) > (p84 - dG_eff)


def test_mc_disagrees_with_analytic_when_the_pka_is_uncertain():
    """Failure mode 2: offsets enter nonlinearly, through the weights.

    sigma_pKa = 1 unit (1.37 kcal/mol). The MC interval is materially wider than
    the analytic sigma and right-skewed, because a pKa shift that depopulates
    the good binder hurts a lot while one that populates it further helps little
    (the answer is already saturating at that state's own dG).
    """
    dG = [-12.0, -9.0]
    errs = [0.3, 0.3]
    offsets = [solution_offset_from_pka(8.3, 7.4, T, +1), 0.0]
    offset_errs = [pka_err_to_offset_err(1.0, T), 0.0]
    dG_eff, w, p = combine(dG, offsets, T)
    sigma, _, _ = analytic_sigma(p, w, errs, offset_errs)
    p16, p50, p84, samples = monte_carlo_interval(
        dG, errs, offsets, offset_errs, T, n_samples=80_000
    )
    sigma_mc = 0.5 * (p84 - p16)

    assert sigma_mc > sigma * 1.1, "MC must be materially wider here"
    assert stats.skew(samples) > 0.5, "distribution must be strongly right-skewed"
    assert p50 > dG_eff, "median shifted to the unfavourable side"


def test_analytic_can_also_overshoot_so_it_is_not_conservative():
    """And the delta method is not merely 'optimistic' -- it errs both ways.

    With sigma_pKa = 2 units the analytic sigma OVER-estimates the MC interval,
    because (p - w) is frozen at the point estimate and that derivative
    saturates. Stated as a test so nobody reads failure mode 2 as 'the analytic
    sigma is a safe lower bound'. It is not a bound at all.
    """
    dG = [-13.0, -9.0]
    errs = [0.3, 0.3]
    offsets = [2.0, 0.0]
    offset_errs = [pka_err_to_offset_err(2.0, T), 0.0]
    _, w, p = combine(dG, offsets, T)
    sigma, _, _ = analytic_sigma(p, w, errs, offset_errs)
    p16, _, p84 = monte_carlo_interval(dG, errs, offsets, offset_errs, T, n_samples=80_000)[:3]
    sigma_mc = 0.5 * (p84 - p16)
    assert sigma_mc < sigma * 0.85, "analytic sigma must overshoot in this regime"


def test_mc_is_reproducible_given_a_seed():
    args = ([-11.0, -9.0], [0.4, 0.4], [0.0, 0.5], [0.3, 0.0], T)
    a = monte_carlo_interval(*args, n_samples=5_000, seed=7)[:3]
    b = monte_carlo_interval(*args, n_samples=5_000, seed=7)[:3]
    c = monte_carlo_interval(*args, n_samples=5_000, seed=8)[:3]
    assert a == b
    assert a != c


def test_zero_errors_give_zero_spread():
    dG = [-11.0, -9.0]
    dG_eff, w, p = combine(dG, [0.0, 0.5], T)
    sigma, _, _ = analytic_sigma(p, w, [0.0, 0.0], [0.0, 0.0])
    assert sigma == 0.0
    p16, p50, p84, _ = monte_carlo_interval(dG, [0.0, 0.0], [0.0, 0.5], [0.0, 0.0], T, n_samples=200)
    assert p16 == pytest.approx(p84, abs=1e-12)
    assert p50 == pytest.approx(dG_eff, abs=1e-12)


def test_variance_contributions_sum_to_the_total():
    dG = [-11.0, -9.0, -7.0]
    offsets = [0.0, 0.5, 1.5]
    errs = [0.3, 0.4, 0.5]
    offset_errs = [0.0, 0.7, 0.7]
    _, w, p = combine(dG, offsets, T)
    sigma, var_dG, var_off = analytic_sigma(p, w, errs, offset_errs)
    assert sigma**2 == pytest.approx(var_dG.sum() + var_off.sum(), rel=1e-12)


# ==========================================================================
# The State / CombinedResult layer
# ==========================================================================


def test_state_requires_provenance():
    """Fail loudly on missing provenance -- a pKa with no source is not a fact."""
    with pytest.raises(MissingProvenanceError, match="offset_source"):
        State(id="LIG1_cation", dG_bind_kcal=-9.0, offset_source="")
    with pytest.raises(MissingProvenanceError):
        State(id="LIG1_cation", dG_bind_kcal=-9.0, offset_source="   ")
    # Explicitly naming it as the reference is acceptable provenance.
    State(id="LIG1_neutral", dG_bind_kcal=-9.0, offset_source="reference")


def test_state_rejects_negative_uncertainty():
    with pytest.raises(ValueError):
        mk("x", -9.0, err=-0.1)
    with pytest.raises(ValueError):
        mk("x", -9.0, offset_err=-0.1)


def test_combine_states_end_to_end():
    states = [
        mk("LIG1_neutral", -8.2, 0.35, 0.0, 0.0, offset_source="reference"),
        mk("LIG1_cation", -11.4, 0.42, solution_offset_from_pka(8.3, 7.4, T, +1),
           pka_err_to_offset_err(0.7, T), offset_source="experimental pKa 8.3"),
    ]
    res = combine_states(states, T, n_mc=20_000)
    assert isinstance(res, CombinedResult)
    assert res.state_ids == ("LIG1_neutral", "LIG1_cation")
    assert res.dG_eff_kcal >= min(s.dG_bind_kcal for s in states)
    assert res.w_solution.sum() == pytest.approx(1.0)
    assert res.p_bound.sum() == pytest.approx(1.0)
    assert res.sigma_analytic_kcal > 0
    assert res.sigma_mc_kcal is not None and res.sigma_mc_kcal > 0
    assert res.dominant_bound_state == "LIG1_cation"
    rows = res.as_rows()
    assert len(rows) == 2 and set(rows[0]) >= {"state_id", "w_solution", "p_bound"}


def test_combine_states_can_skip_mc():
    res = combine_states([mk("a", -9.0, 0.3, offset_source="reference")], T, n_mc=None)
    assert res.sigma_mc_kcal is None


def test_combine_states_warns_when_no_reference():
    states = [mk("a", -9.0, 0.3, offset=1.0), mk("b", -10.0, 0.3, offset=2.0)]
    with pytest.warns(UserWarning, match="reference"):
        combine_states(states, T)


def test_combine_states_rejects_duplicate_ids():
    with pytest.raises(ValueError, match="duplicate"):
        combine_states([mk("a", -9.0), mk("a", -10.0)], T)


def test_single_state_is_a_no_op():
    """One state in, the same number out. Single-state ABFE is the n=1 special case."""
    res = combine_states([mk("only", -9.37, 0.3, offset_source="reference")], T, n_mc=2000)
    assert res.dG_eff_kcal == pytest.approx(-9.37, abs=1e-12)
    assert res.w_solution[0] == pytest.approx(1.0)
    assert res.p_bound[0] == pytest.approx(1.0)
    assert res.sigma_analytic_kcal == pytest.approx(0.3, abs=1e-12)


def test_naive_single_state_picks_the_dominant_solution_state():
    states = [
        mk("neutral", -8.2, 0.3, 0.0, offset_source="reference"),
        mk("cation", -11.4, 0.3, -1.24, offset_source="pKa 8.3"),
    ]
    assert naive_single_state(states).id == "cation"
    # And the multistate answer differs from it -- that gap is figure 3.
    res = combine_states(states, T, n_mc=None)
    assert abs(res.dG_eff_kcal - (-11.4)) > 0.01


# ==========================================================================
# Protein side-chain states (the joint grid)
# ==========================================================================


def test_join_states_builds_the_product_ensemble():
    lig = [
        mk("neutral", 0.0, offset=0.0, offset_source="reference"),
        mk("cation", 0.0, offset=-1.24, offset_err=0.96, offset_source="pKa 8.3"),
    ]
    prot = [
        mk("Asp32H", 0.0, offset=0.0, offset_source="reference", kind="sidechain"),
        mk("Asp228H", 0.0, offset=0.9, offset_err=1.0, offset_source="apo estimate", kind="sidechain"),
    ]
    grid = np.array([[-8.0, -7.1], [-11.2, -10.4]])
    err = np.array([[0.4, 0.4], [0.5, 0.5]])
    joint = join_states(lig, prot, grid, err)

    assert [s.id for s in joint] == [
        "neutral|Asp32H", "neutral|Asp228H", "cation|Asp32H", "cation|Asp228H",
    ]
    # Offsets add, because solution and apo are independent subsystems.
    assert joint[3].dG_sol_offset_kcal == pytest.approx(-1.24 + 0.9)
    # Independent uncertainties add in quadrature.
    assert joint[3].dG_sol_offset_err_kcal == pytest.approx(np.hypot(0.96, 1.0))
    assert "ligand:" in joint[3].offset_source and "apo" in joint[3].offset_source


def test_joint_weights_factorise():
    """w_ij = w_i^sol * w_j^apo must fall out of the flattened offsets."""
    lig = [mk("L1", 0.0, offset=0.0, offset_source="ref"),
           mk("L2", 0.0, offset=1.0, offset_source="s")]
    prot = [mk("P1", 0.0, offset=0.0, offset_source="ref", kind="sidechain"),
            mk("P2", 0.0, offset=0.6, offset_source="s", kind="sidechain")]
    joint = join_states(lig, prot, np.zeros((2, 2)), np.zeros((2, 2)))
    w_joint = state_weights([s.dG_sol_offset_kcal for s in joint], T)
    w_lig = state_weights([0.0, 1.0], T)
    w_prot = state_weights([0.0, 0.6], T)
    expected = np.outer(w_lig, w_prot).ravel()
    assert np.allclose(w_joint, expected)


def test_join_states_validates_grid_shape():
    lig = [mk("L1", 0.0, offset_source="ref")]
    prot = [mk("P1", 0.0, offset_source="ref"), mk("P2", 0.0, offset=1.0, offset_source="s")]
    with pytest.raises(ValueError, match="shape"):
        join_states(lig, prot, np.zeros((2, 1)), np.zeros((2, 1)))


def test_protein_state_combination_uses_apo_weights():
    """One ligand, two side-chain states: the weights come from the apo protein.

    If the apo protein is 90:10 for Asp32H:Asp228H but the complex strongly
    prefers Asp228H, the combined answer is the Asp228H ABFE plus the apo
    population penalty -- exactly the ligand-state algebra with a different
    source for w.
    """
    apo_offset = KT * np.log(9.0)  # Asp228H is 10% of apo protein
    states = [
        mk("Asp32H", -8.0, 0.4, 0.0, offset_source="reference", kind="sidechain"),
        mk("Asp228H", -13.0, 0.4, apo_offset, offset_source="apo estimate", kind="sidechain"),
    ]
    res = combine_states(states, T, n_mc=None)
    assert res.w_solution[1] == pytest.approx(0.10, abs=1e-6)
    assert res.dominant_bound_state == "Asp228H"
    assert res.dG_eff_kcal == pytest.approx(-13.0 + KT * np.log(1 / 0.10), abs=0.02)


# ==========================================================================
# Temperature
# ==========================================================================


def test_temperature_enters_only_through_kT():
    """Same inputs at 298 K and 300 K differ, but only slightly -- and predictably.

    Pinned because the legacy mdp files use ref_t = 298 while the legacy
    restraints script uses T = 300. The difference is small; it is not zero.
    """
    dG = [-11.0, -9.0]
    offsets = [0.0, 0.5]
    at_298, _, _ = combine(dG, offsets, 298.0)
    at_300, _, _ = combine(dG, offsets, 300.0)
    assert at_298 != at_300
    assert abs(at_298 - at_300) < 0.02  # under 0.02 kcal/mol for a 2 K mismatch


def test_zero_temperature_rejected():
    with pytest.raises(ValueError):
        combine([-9.0], [0.0], 0.0)


# ==========================================================================
# Correlated offset errors: one pKa feeding several offsets
# ==========================================================================


def _protein_only_binding_grid():
    """Ligand x protein grid where binding depends ONLY on the protein state.

    Then the ligand populations are not reweighted by binding (p_i = w_i for
    the ligand marginal), so the ligand pKa cannot change dG_eff at all.
    The true uncertainty from the ligand pKa is exactly 0.
    """
    lig = [
        mk("neutral", 0.0, offset=0.0, offset_source="reference"),
        mk("cation", 0.0, offset=-1.24, offset_err=0.96, offset_source="pKa 8.3"),
    ]
    prot = [
        mk("AspA", 0.0, offset=0.0, offset_source="reference", kind="sidechain"),
        mk("AspB", 0.0, offset=0.9, offset_source="apo, exact", kind="sidechain"),
    ]
    grid = np.array([[-8.0, -10.0], [-8.0, -10.0]])
    return lig, prot, grid


def test_shared_ligand_pka_has_zero_sigma_when_truth_is_zero():
    lig, prot, grid = _protein_only_binding_grid()
    joint = join_states(lig, prot, grid, np.zeros((2, 2)))
    r = combine_states(joint, T, n_mc=20_000)
    assert r.sigma_analytic_kcal == pytest.approx(0.0, abs=1e-12)
    assert r.sigma_mc_kcal == pytest.approx(0.0, abs=1e-9)
    # The per-state shares cancel in pairs; the per-source view is clean.
    assert r.var_from_offsets.sum() == pytest.approx(0.0, abs=1e-12)
    assert r.var_from_offset_sources["cation:offset"] == pytest.approx(0.0, abs=1e-24)


def test_treating_the_shared_pka_as_independent_is_wrong():
    """Pin the old bug: independent treatment reports a large non-zero sigma."""
    lig, prot, grid = _protein_only_binding_grid()
    joint = join_states(lig, prot, grid, np.zeros((2, 2)))
    g = [s.dG_sol_offset_kcal for s in joint]
    s_g = [s.dG_sol_offset_err_kcal for s in joint]
    _, w, p = combine(grid.ravel(), g, T)
    wrong, _, _ = analytic_sigma(p, w, np.zeros(4), s_g)  # independent, diagonal
    assert wrong > 0.5  # ~0.83 kcal/mol of pure artefact


def test_shared_protein_offset_has_zero_sigma_when_truth_is_zero():
    """Mirror case: binding depends only on the ligand, apo offset is uncertain."""
    lig = [mk("L0", 0.0, offset=0.0, offset_source="reference"),
           mk("L1", 0.0, offset=0.5, offset_source="exact")]
    prot = [mk("P0", 0.0, offset=0.0, offset_source="reference", kind="sidechain"),
            mk("P1", 0.0, offset=0.3, offset_err=1.2, offset_source="apo", kind="sidechain")]
    grid = np.array([[-7.0, -7.0], [-11.0, -11.0]])
    r = combine_states(join_states(lig, prot, grid, np.zeros((2, 2))), T, n_mc=5_000)
    assert r.sigma_analytic_kcal == pytest.approx(0.0, abs=1e-12)
    assert r.sigma_mc_kcal == pytest.approx(0.0, abs=1e-9)


def test_join_states_carries_shared_source_names():
    lig, prot, grid = _protein_only_binding_grid()
    joint = join_states(lig, prot, grid, np.zeros((2, 2)))
    names, L = offset_loading_matrix(joint)
    k = names.index("cation:offset")
    # Both cation|* joint states load on the same cation pKa column.
    assert L[:, k] == pytest.approx([0.0, 0.0, 0.96, 0.96])


def _one_pka_two_offsets(pKa, sigma_pKa):
    """Neutral reference + two cation tautomers that share ONE pKa.

    Tautomer B2 sits a fixed 0.4 kcal/mol above B1 (that gap is treated as
    exact); both inherit the same pKa, so their offsets move together.
    """
    src = pka_error_source("pKa_amine", sigma_pKa, T, proton_delta=+1)
    off = solution_offset_from_pka(pKa, 7.4, T, proton_delta=+1)
    return [
        mk("N", -7.0, offset=0.0, offset_source="reference"),
        mk("B1", -10.0, offset=off, offset_source="pKa", offset_err_sources=(src,)),
        mk("B2", -8.5, offset=off + 0.4, offset_source="pKa + taut.", offset_err_sources=(src,)),
    ]


def test_one_pka_two_offsets_matches_the_exact_derivative():
    """Analytic sigma must equal |d dG_eff / d pKa| * sigma_pKa (finite difference)."""
    pKa, s_pKa, h = 7.8, 0.7, 1e-5

    def dg_eff(x):
        st = _one_pka_two_offsets(x, s_pKa)
        return combine([s.dG_bind_kcal for s in st], [s.dG_sol_offset_kcal for s in st], T)[0]

    truth = abs(dg_eff(pKa + h) - dg_eff(pKa - h)) / (2 * h) * s_pKa
    r = combine_states(_one_pka_two_offsets(pKa, s_pKa), T, n_mc=None)
    assert r.sigma_analytic_kcal == pytest.approx(truth, rel=1e-6)
    assert list(r.var_from_offset_sources) == ["N:offset", "pKa_amine"]


def test_one_pka_two_offsets_mc_agrees_in_the_linear_regime():
    states = _one_pka_two_offsets(7.8, 0.05)
    r = combine_states(states, T, n_mc=40_000)
    assert r.sigma_mc_kcal == pytest.approx(r.sigma_analytic_kcal, rel=0.03)


def test_state_fills_offset_err_from_sources_and_checks_consistency():
    s = mk("X", 0.0, offset=1.0, offset_err_sources=(("a", 0.3), ("b", -0.4)))
    assert s.dG_sol_offset_err_kcal == pytest.approx(0.5)
    assert s.error_sources() == {"a": 0.3, "b": -0.4}
    with pytest.raises(ValueError, match="disagrees"):
        mk("Y", 0.0, offset=1.0, offset_err=0.9, offset_err_sources=(("a", 0.5),))
    with pytest.raises(ValueError, match="unique"):
        mk("Z", 0.0, offset_err_sources=(("a", 0.1), ("a", 0.2)))


def test_pka_error_source_sign_and_size():
    name, a = pka_error_source("p", 1.0, T, proton_delta=+1)
    # Raising the pKa stabilises the protonated state: its offset goes DOWN.
    assert a == pytest.approx(-pka_err_to_offset_err(1.0, T))
    assert pka_error_source("p", 1.0, T, proton_delta=-1)[1] == pytest.approx(-a)


def test_independent_states_are_unchanged_by_the_covariance_path():
    """No shared sources -> identical numbers to the old diagonal code path."""
    dG, errs = [-9.0, -10.5, -8.0], [0.3, 0.4, 0.2]
    offs, offerr = [0.0, 0.8, -0.3], [0.0, 0.9, 0.5]
    states = [mk(f"S{i}", dG[i], errs[i], offs[i], offerr[i]) for i in range(3)]
    r = combine_states(states, T, n_mc=5_000, seed=11)
    _, w, p = combine(dG, offs, T)
    old_sigma, _, old_var_off = analytic_sigma(p, w, errs, offerr)
    assert r.sigma_analytic_kcal == pytest.approx(old_sigma, rel=1e-12)
    assert np.allclose(r.var_from_offsets, old_var_off)
    old_mc = monte_carlo_interval(dG, errs, offs, offerr, T, n_samples=5_000, seed=11)[:3]
    assert (r.mc_p16_kcal, r.mc_median_kcal, r.mc_p84_kcal) == pytest.approx(old_mc, rel=1e-12)
