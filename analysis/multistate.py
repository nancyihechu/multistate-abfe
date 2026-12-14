r"""THE CORE: Boltzmann combination of per-state absolute binding free energies.

Plain-language summary
----------------------
A ligand that can be neutral or cationic (or enol or keto, or ...) is not one
molecule with one binding free energy. It is a *mixture*. When you run ABFE you
pick one microstate, decouple it, and get the binding free energy **of that
microstate**. That number is not the binding free energy you measure in an assay
unless your guessed microstate happens to be the one that both exists in
solution and binds.

The measurable quantity is a ratio of partition functions -- everything bound
over everything free -- and when several microstates exist, each side of that
ratio is a *sum*. Taking the log of a sum is not the same as summing logs, which
is why you cannot average the per-state Delta G values. You have to average the
*Boltzmann factors*, weighted by how much of each state exists in solution:

.. math::

    \Delta G^{\rm eff} = -k_BT \ln \sum_i w_i\, e^{-\beta \Delta G_i}

The weight :math:`w_i` is the fraction of **free** ligand in state *i* at the
simulation pH. A state that binds brilliantly but is 1% populated pays
:math:`k_BT \ln(1/0.01) \approx 2.7` kcal/mol at 300 K for the privilege of
existing. That penalty is the cost of being in the right state, and single-state
ABFE silently throws it away.

Full derivation, including why the weights come from solution and not from the
complex: ``docs/THEORY.md``.

Sign conventions, stated once
-----------------------------
* ``dG_bind_kcal`` is :math:`\Delta G_i = G_i^{\rm cplx} - G_i^{\rm sol}`.
  **Negative = binds.**
* ``dG_sol_offset_kcal`` is :math:`G_i^{\rm sol} - G_{\rm ref}^{\rm sol}`, the
  free energy of state *i* in solution relative to a chosen reference state.
  **Negative = more populated than the reference.** The reference state has
  offset exactly 0.
* For protein side-chain states the offsets come from the **apo** protein
  instead of from solution, and are called ``apo`` offsets in the config. The
  algebra is identical; only the provenance of the weights changes.

Everything in this module is kcal/mol.
"""

from __future__ import annotations

import dataclasses
import warnings
from typing import Iterable, Sequence

import numpy as np

from .units import LN10, UnitError, check_kcal_magnitude, kT_kcal

__all__ = [
    "MissingProvenanceError",
    "State",
    "CombinedResult",
    "solution_offset_from_pka",
    "pka_err_to_offset_err",
    "pka_error_source",
    "offset_loading_matrix",
    "state_weights",
    "combine",
    "analytic_sigma",
    "monte_carlo_interval",
    "combine_states",
    "join_states",
    "naive_single_state",
]


class MissingProvenanceError(ValueError):
    """Raised when a state has no recorded source for its solution offset.

    This repo treats a pKa or tautomer offset as an **input with its own
    uncertainty**, not as a fact. A state with no recorded provenance is a
    number someone typed, and we refuse to combine it.
    """


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class State:
    """One microstate of a ligand (or of a protein side chain).

    Parameters
    ----------
    id
        Unique label, e.g. ``"LIG1_cation"``.
    dG_bind_kcal
        Per-state absolute binding free energy from ABFE, kcal/mol, negative
        means binds. This is the sum of the decoupling legs plus the Boresch
        standard-state correction.
    dG_bind_err_kcal
        1-sigma uncertainty on ``dG_bind_kcal``. In this repo that is MBAR
        statistical error only -- see the README limitations.
    dG_sol_offset_kcal
        Solution (or apo) free energy relative to the reference state, kcal/mol.
    dG_sol_offset_err_kcal
        1-sigma uncertainty on the offset. For a pKa-derived offset this is
        ``ln(10) * kT * sigma_pKa``; see :func:`pka_err_to_offset_err`.
    kind
        ``"protonation"``, ``"tautomer"``, or ``"sidechain"``. Documentation
        only -- the math does not branch on it.
    offset_source
        Free text provenance, e.g. ``"experimental pKa 8.3, Smith 2011"`` or
        ``"predicted, <tool> v1.2"`` or ``"reference"``. Must be non-empty.
    offset_err_sources
        Optional. *Where* the offset uncertainty comes from, as
        ``((source_name, loading_kcal), ...)``. ``loading_kcal`` is how much
        this offset moves, in kcal/mol, when that source moves by +1 sigma
        (it can be negative). Two states that list the **same source name**
        have correlated offset errors, and the error propagation treats them
        as moving together. Use this whenever one measured or predicted pKa
        feeds more than one offset (see :func:`pka_error_source`).

        Leave empty for the old behaviour: the offset error is then a private
        source of this state alone, named ``"<id>:offset"``, independent of
        every other state.

        If given, ``dG_sol_offset_err_kcal`` may be left at 0 and is filled
        in as ``sqrt(sum(loading**2))``; if both are given they must agree.
    """

    id: str
    dG_bind_kcal: float
    dG_bind_err_kcal: float = 0.0
    dG_sol_offset_kcal: float = 0.0
    dG_sol_offset_err_kcal: float = 0.0
    kind: str = "protonation"
    offset_source: str = ""
    offset_err_sources: tuple[tuple[str, float], ...] = ()

    def __post_init__(self) -> None:
        if self.dG_bind_err_kcal < 0 or self.dG_sol_offset_err_kcal < 0:
            raise ValueError(f"state {self.id}: uncertainties must be >= 0")
        if self.offset_err_sources:
            src = tuple((str(n), float(a)) for n, a in self.offset_err_sources)
            names = [n for n, _ in src]
            if any(not n.strip() for n in names) or len(set(names)) != len(names):
                raise ValueError(
                    f"state {self.id}: offset_err_sources names must be non-empty "
                    f"and unique, got {names}"
                )
            if not all(np.isfinite(a) for _, a in src):
                raise ValueError(f"state {self.id}: offset_err_sources loadings must be finite")
            norm = float(np.sqrt(sum(a * a for _, a in src)))
            object.__setattr__(self, "offset_err_sources", src)
            if self.dG_sol_offset_err_kcal == 0.0:
                object.__setattr__(self, "dG_sol_offset_err_kcal", norm)
            elif not np.isclose(self.dG_sol_offset_err_kcal, norm, rtol=1e-9, atol=1e-12):
                raise ValueError(
                    f"state {self.id}: dG_sol_offset_err_kcal={self.dG_sol_offset_err_kcal} "
                    f"disagrees with sqrt(sum(loading**2))={norm} from offset_err_sources. "
                    "Give one or the other, or make them consistent."
                )
        if not str(self.offset_source).strip():
            raise MissingProvenanceError(
                f"state {self.id!r} has an empty offset_source. Record where "
                f"dG_sol_offset_kcal came from (experiment, predictor + version, "
                f"QM level of theory, or 'reference' for the zero state). "
                f"See config/states.yaml."
            )


    def error_sources(self) -> dict[str, float]:
        """Offset error loadings by source name, kcal/mol per 1 sigma of the source.

        A state without explicit ``offset_err_sources`` gets one private
        source, ``"<id>:offset"``, so that it is independent of all others.
        """
        if self.offset_err_sources:
            return dict(self.offset_err_sources)
        return {f"{self.id}:offset": float(self.dG_sol_offset_err_kcal)}


@dataclasses.dataclass(frozen=True)
class CombinedResult:
    """Output of :func:`combine_states`. All energies kcal/mol."""

    state_ids: tuple[str, ...]
    dG_eff_kcal: float
    #: First-order (delta-method) 1-sigma on ``dG_eff_kcal``.
    sigma_analytic_kcal: float
    #: Solution (or apo) weights w_i; sums to 1.
    w_solution: np.ndarray
    #: Bound-state populations p_i; sums to 1. The interpretable output.
    p_bound: np.ndarray
    #: Per-state contribution to the analytic variance, from the ABFE terms.
    var_from_dG: np.ndarray
    #: Per-state contribution to the analytic variance, from the offset terms.
    var_from_offsets: np.ndarray
    temperature_K: float
    #: Monte Carlo 16th/50th/84th percentiles, if requested.
    mc_p16_kcal: float | None = None
    mc_median_kcal: float | None = None
    mc_p84_kcal: float | None = None
    #: Offset variance broken down by *independent* error source (e.g. one
    #: entry per pKa). Always >= 0 and sums to ``var_from_offsets.sum()``.
    var_from_offset_sources: dict = dataclasses.field(default_factory=dict)

    @property
    def sigma_mc_kcal(self) -> float | None:
        """Half-width of the MC 16-84 interval, for comparison with the analytic sigma."""
        if self.mc_p16_kcal is None or self.mc_p84_kcal is None:
            return None
        return 0.5 * (self.mc_p84_kcal - self.mc_p16_kcal)

    @property
    def dominant_bound_state(self) -> str:
        """Which microstate dominates the bound complex. The triage signal."""
        return self.state_ids[int(np.argmax(self.p_bound))]

    def as_rows(self) -> list[dict]:
        """Flatten to per-state records for pandas / CSV."""
        return [
            {
                "state_id": sid,
                "w_solution": float(w),
                "p_bound": float(p),
                "var_from_dG": float(vd),
                "var_from_offset": float(vo),
            }
            for sid, w, p, vd, vo in zip(
                self.state_ids, self.w_solution, self.p_bound,
                self.var_from_dG, self.var_from_offsets,
            )
        ]


# ---------------------------------------------------------------------------
# Where the weights come from
# ---------------------------------------------------------------------------


def solution_offset_from_pka(
    pKa: float,
    pH: float,
    temperature_K: float,
    proton_delta: int = +1,
) -> float:
    r"""Solution free energy offset of a protonation state, from pKa and pH.

    For the acid dissociation :math:`HA \rightleftharpoons A^- + H^+` with
    dissociation constant :math:`K_a`, the populations at a given pH satisfy

    .. math:: \frac{[A^-]}{[HA]} = 10^{\,\mathrm{pH} - pK_a}

    so the free energy of the protonated form relative to the deprotonated form is

    .. math:: G^{\rm sol}_{HA} - G^{\rm sol}_{A^-}
              = -k_BT \ln\frac{[HA]}{[A^-]}
              = +\ln(10)\, k_BT\,(\mathrm{pH} - pK_a)

    **Convention.** ``proton_delta`` is the number of protons this state has
    *relative to the reference state*: ``+1`` if this state carries one more
    proton than the reference, ``-1`` if one fewer. The returned value is
    :math:`G^{\rm sol}_{\rm state} - G^{\rm sol}_{\rm ref}`.

    The ``pKa`` passed in is always the pKa of the equilibrium **that removes
    the proton in question**, i.e. the pKa of the more-protonated member of the
    pair. For a basic amine ligand whose conjugate acid has pKa 8.3, the cation
    is the ``proton_delta = +1`` state and ``pKa = 8.3``.

    Examples
    --------
    Basic amine, conjugate acid pKa 8.3, at pH 7.4 and 300 K. The cation should
    be *favoured* (pKa above pH), so its offset relative to the neutral
    reference is negative:

    >>> round(solution_offset_from_pka(8.3, 7.4, 300.0, proton_delta=+1), 4)
    -1.2354

    One pH unit is worth ln(10) kT = 1.373 kcal/mol at 300 K.
    """
    if proton_delta not in (-1, +1):
        raise ValueError(
            f"proton_delta must be -1 or +1 (one proton at a time), got {proton_delta}. "
            "For a two-proton difference, chain two single-proton steps and add "
            "the offsets, with the appropriate macroscopic pKa for each step."
        )
    return float(proton_delta) * LN10 * kT_kcal(temperature_K) * (float(pH) - float(pKa))


def pka_err_to_offset_err(pKa_err: float, temperature_K: float) -> float:
    r"""Propagate a pKa uncertainty into an offset uncertainty, kcal/mol.

    The map from pKa to offset is linear, so this is exact:
    :math:`\sigma_{\Delta G} = \ln(10)\,k_BT\,\sigma_{pK_a}`.
    At 300 K, a 1-unit pKa uncertainty is 1.373 kcal/mol -- which is why a
    predicted pKa with +/- 1 unit of error is a *big* input uncertainty, often
    larger than the MBAR error on the ABFE itself.
    """
    if pKa_err < 0:
        raise ValueError("pKa_err must be >= 0")
    return LN10 * kT_kcal(temperature_K) * float(pKa_err)


def pka_error_source(
    name: str,
    pKa_err: float,
    temperature_K: float,
    proton_delta: int = +1,
) -> tuple[str, float]:
    r"""One entry for :attr:`State.offset_err_sources`, from a pKa uncertainty.

    The loading is the signed change in the offset from
    :func:`solution_offset_from_pka` when the pKa goes up by one sigma:

    .. math:: \frac{\partial G}{\partial pK_a}\,\sigma_{pK_a}
              = -\,\delta_{H}\,\ln(10)\,k_BT\,\sigma_{pK_a}

    Give the **same** ``name`` to every state whose offset uses this pKa, e.g.
    two cation tautomers that both sit one pKa away from the neutral
    reference, or every joint (ligand x protein) state built from one ligand
    state. The sign matters when two states depend on one pKa in opposite
    directions.

    >>> n, a = pka_error_source("pKa_amine", 1.0, 300.0, proton_delta=+1)
    >>> n, round(a, 4)
    ('pKa_amine', -1.3727)
    """
    if pKa_err < 0:
        raise ValueError("pKa_err must be >= 0")
    if proton_delta not in (-1, +1):
        raise ValueError(f"proton_delta must be -1 or +1, got {proton_delta}")
    return str(name), -float(proton_delta) * LN10 * kT_kcal(temperature_K) * float(pKa_err)


def offset_loading_matrix(states: Sequence[State]) -> tuple[tuple[str, ...], np.ndarray]:
    r"""Collect every state's offset error sources into one loading matrix.

    Returns ``(source_names, L)`` with ``L`` of shape ``(n_states, n_sources)``
    and ``L[i, k]`` the kcal/mol shift of state *i*'s offset per +1 sigma of
    source *k*. The sources are independent standard normals, so the offset
    covariance is :math:`C = L L^{\mathsf T}`. Sources are ordered by first
    appearance; for states with only private sources ``L`` is diagonal and
    everything reduces to the independent-errors case.
    """
    names: list[str] = []
    index: dict[str, int] = {}
    rows = [s.error_sources() for s in states]
    for r in rows:
        for n in r:
            if n not in index:
                index[n] = len(names)
                names.append(n)
    L = np.zeros((len(states), len(names)))
    for i, r in enumerate(rows):
        for n, a in r.items():
            L[i, index[n]] = a
    return tuple(names), L


def state_weights(offsets_kcal: Sequence[float], temperature_K: float) -> np.ndarray:
    r"""Boltzmann weights from relative solution (or apo) free energies.

    .. math:: w_i = \frac{e^{-\beta G_i^{\rm sol}}}
                        {\sum_k e^{-\beta G_k^{\rm sol}}}

    Computed as a softmax with a max-shift so that large offsets do not
    overflow. Returns an array summing to exactly 1 (to floating point).
    """
    g = check_kcal_magnitude(offsets_kcal, "dG_sol_offset_kcal")
    beta = 1.0 / kT_kcal(temperature_K)
    x = -beta * g
    x -= x.max()
    w = np.exp(x)
    return w / w.sum()


# ---------------------------------------------------------------------------
# The combination
# ---------------------------------------------------------------------------


def combine(
    dG_bind_kcal: Sequence[float],
    offsets_kcal: Sequence[float],
    temperature_K: float,
) -> tuple[float, np.ndarray, np.ndarray]:
    r"""Boltzmann-combine per-state binding free energies.

    .. math::

        \Delta G^{\rm eff} = -k_BT \ln \sum_i w_i e^{-\beta \Delta G_i},
        \qquad
        p_i^{\rm bound} = \frac{w_i e^{-\beta \Delta G_i}}
                               {\sum_k w_k e^{-\beta \Delta G_k}}

    Implemented in log space (log-sum-exp with a max shift). Doing this naively
    in linear space overflows for the deeply-bound states that matter:
    :math:`e^{+\beta \cdot 15\ \mathrm{kcal/mol}} \approx 10^{11}` at 300 K, and
    it gets worse for the per-leg numbers.

    Returns
    -------
    (dG_eff_kcal, w_solution, p_bound)
    """
    dG = check_kcal_magnitude(dG_bind_kcal, "dG_bind_kcal")
    g = check_kcal_magnitude(offsets_kcal, "dG_sol_offset_kcal")
    if dG.shape != g.shape:
        raise ValueError(
            f"got {dG.size} binding free energies but {g.size} solution offsets"
        )
    if dG.size == 0:
        raise ValueError("need at least one state")

    beta = 1.0 / kT_kcal(temperature_K)
    w = state_weights(g, temperature_K)

    # log(w_i) - beta * dG_i, then log-sum-exp.
    with np.errstate(divide="ignore"):
        log_terms = np.log(w) - beta * dG
    shift = np.max(log_terms)
    expo = np.exp(log_terms - shift)
    total = expo.sum()
    dG_eff = -(1.0 / beta) * (shift + np.log(total))
    p_bound = expo / total
    return float(dG_eff), w, p_bound


def analytic_sigma(
    p_bound: np.ndarray,
    w_solution: np.ndarray,
    dG_err_kcal: Sequence[float],
    offset_err_kcal: Sequence[float] | None,
    offset_loadings: np.ndarray | None = None,
) -> tuple[float, np.ndarray, np.ndarray]:
    r"""First-order (delta-method) uncertainty on :math:`\Delta G^{\rm eff}`.

    Two exact partial derivatives, both worth knowing by heart:

    .. math::

        \frac{\partial \Delta G^{\rm eff}}{\partial \Delta G_i} = p_i^{\rm bound}
        \qquad
        \frac{\partial \Delta G^{\rm eff}}{\partial G_i^{\rm sol}}
            = p_i^{\rm bound} - w_i

    The first says: **a state with low bound population barely affects the
    combined answer.** You can afford a sloppy ABFE on a state that does not
    matter, and you cannot afford one on the state that does.

    The second is prettier than it looks. The sensitivity to a pKa is the
    *difference* between how populated a state is when bound and how populated
    it is free. If binding does not reweight the states
    (:math:`p_i = w_i`), the pKa drops out of the answer entirely. All of the
    pKa sensitivity lives in the reweighting -- which is the same reweighting
    that makes the multistate treatment matter in the first place. You do not
    get one without the other.

    Assumes the per-state ABFEs are independent (separate simulations, so this
    is fair) and independent of the offsets.

    **Correlated offsets.** Offset errors are often *not* independent: one pKa
    can feed several offsets (two tautomers of one cation, or every joint
    ligand x protein state built from one ligand state). Pass
    ``offset_loadings`` (shape ``(n_states, n_sources)``, from
    :func:`offset_loading_matrix`) and the offset variance becomes

    .. math:: \sigma^2_{\rm off} = d^{\mathsf T} C\, d
              = \sum_k \Big(\sum_i d_i L_{ik}\Big)^2,
              \qquad d_i = p_i - w_i,\; C = L L^{\mathsf T}

    i.e. for each source, add up its effect on every state *first* and square
    afterwards. With ``offset_err_kcal`` only (``offset_loadings=None``) each
    state is its own source and this reduces to the old diagonal formula.

    Returns
    -------
    (sigma, var_from_dG, var_from_offsets)
        ``sigma`` is the total 1-sigma; the two arrays are the per-state
        variance contributions, which is what the figures break down. With
        correlated offsets the per-state offset share is
        :math:`d_i (C d)_i`: it still sums to the total, but an individual
        entry can be negative (a state whose error is cancelled by a partner
        state sharing the same source). Use the per-source breakdown in
        :class:`CombinedResult` for a decomposition that is always >= 0.
    """
    p = np.asarray(p_bound, dtype=float)
    w = np.asarray(w_solution, dtype=float)
    s_dG = np.atleast_1d(np.asarray(dG_err_kcal, dtype=float))
    L = _loadings(offset_err_kcal, offset_loadings, p.size)
    if not (p.shape == w.shape == s_dG.shape) or L.shape[0] != p.size:
        raise ValueError("p_bound, w_solution and the two error arrays must have equal length")

    d = p - w
    var_dG = (p**2) * (s_dG**2)
    var_g = d * (L @ (L.T @ d))
    var_total_g = float(np.sum((d @ L) ** 2))  # exact, >= 0, no cancellation noise
    return float(np.sqrt(var_dG.sum() + var_total_g)), var_dG, var_g


def _loadings(
    offset_err_kcal: Sequence[float] | None,
    offset_loadings: np.ndarray | None,
    n: int,
) -> np.ndarray:
    """Return the (n_states, n_sources) loading matrix from either input form."""
    if offset_loadings is not None:
        L = np.asarray(offset_loadings, dtype=float)
        if L.ndim != 2 or L.shape[0] != n:
            raise ValueError(f"offset_loadings must have shape ({n}, n_sources), got {L.shape}")
        if offset_err_kcal is not None:
            s_g = np.atleast_1d(np.asarray(offset_err_kcal, dtype=float))
            if s_g.shape != (n,) or not np.allclose(s_g, np.sqrt((L**2).sum(axis=1))):
                raise ValueError(
                    "offset_err_kcal disagrees with the row norms of offset_loadings; "
                    "pass offset_err_kcal=None when giving loadings"
                )
        return L
    if offset_err_kcal is None:
        raise ValueError("give offset_err_kcal or offset_loadings")
    s_g = np.atleast_1d(np.asarray(offset_err_kcal, dtype=float))
    if s_g.shape != (n,):
        raise ValueError("p_bound, w_solution and the two error arrays must have equal length")
    return np.diag(s_g)


def monte_carlo_interval(
    dG_bind_kcal: Sequence[float],
    dG_err_kcal: Sequence[float],
    offsets_kcal: Sequence[float],
    offset_err_kcal: Sequence[float] | None,
    temperature_K: float,
    n_samples: int = 20_000,
    seed: int | None = 20251212,
    offset_loadings: np.ndarray | None = None,
) -> tuple[float, float, float, np.ndarray]:
    r"""Monte Carlo uncertainty on :math:`\Delta G^{\rm eff}`.

    Draw each :math:`\Delta G_i \sim \mathcal{N}(\Delta G_i, \sigma_i)` and each
    offset error *source* from its own normal, recombine, repeat. Without
    ``offset_loadings`` every offset is its own source. With them, one draw of
    a shared pKa moves every offset that depends on it, in the same sample --
    which is what keeps correlated states correlated. Report the 16th, 50th and
    84th percentiles -- the quantiles that would be
    :math:`\mu - \sigma, \mu, \mu + \sigma` if the result were Gaussian.

    When to trust this instead of :func:`analytic_sigma`
    ----------------------------------------------------
    Not simply "whenever one state dominates" -- that turns out to be the one
    case where the delta method is *exact*. If :math:`p_1 \to 1` and only the
    ABFE errors matter, then
    :math:`\Delta G^{\rm eff} \to \Delta G_1 + k_BT\ln(1/w_1)`, which is linear
    in :math:`\Delta G_1`, so a Gaussian in gives a Gaussian out and the two
    estimators agree to three decimals (``tests/test_multistate.py`` asserts
    this, so the claim stays honest).

    The delta method actually breaks in two other places, and this repo's test
    suite pins both directions:

    1. **Near-degenerate states with large ABFE errors.** With two states at the
       same :math:`\Delta G` and :math:`\sigma = 2` kcal/mol, the MC interval is
       ~13% wider than the analytic sigma *and* its median sits ~0.8 kcal/mol
       **below** the point estimate. That is the familiar exponential-averaging
       bias: a log-sum-exp is a soft minimum, so it rewards downward
       fluctuations more than it punishes upward ones. The point estimate is
       therefore optimistic whenever the per-state errors are large compared
       with the spread of the per-state :math:`\Delta G`.

    2. **Large solution-offset (pKa) uncertainty.** The offsets enter through
       the weights, which is a genuinely nonlinear route. With
       :math:`\sigma_{pK_a} = 1` unit the MC interval is ~20% wider than the
       analytic one and strongly right-skewed. Push to
       :math:`\sigma_{pK_a} = 2` units and the analytic sigma *over*-shoots
       instead, by ~50%, because :math:`(p_i - w_i)` is evaluated at the point
       estimate and that derivative saturates. So the delta method is not
       conservative in a predictable direction here; it is simply the wrong
       tool once the offset uncertainty is comparable to the gaps between
       states.

    Rule of thumb for this repo: report the analytic sigma for the per-state
    breakdown (it is the thing that decomposes), and report the MC interval as
    the uncertainty on the combined number.

    Returns
    -------
    (p16, median, p84, samples)
    """
    rng = np.random.default_rng(seed)
    dG0 = check_kcal_magnitude(dG_bind_kcal, "dG_bind_kcal")
    g0 = check_kcal_magnitude(offsets_kcal, "dG_sol_offset_kcal")
    s_dG = np.atleast_1d(np.asarray(dG_err_kcal, dtype=float))
    n = dG0.size
    if offset_loadings is None and offset_err_kcal is not None:
        if np.atleast_1d(np.asarray(offset_err_kcal)).size != n:
            raise ValueError("all four per-state arrays must have equal length")
    if not (g0.size == s_dG.size == n):
        raise ValueError("all four per-state arrays must have equal length")
    L = _loadings(offset_err_kcal, offset_loadings, n)
    if n_samples < 1:
        raise ValueError("n_samples must be >= 1")

    beta = 1.0 / kT_kcal(temperature_K)
    dG = dG0 + rng.normal(0.0, 1.0, size=(n_samples, n)) * s_dG
    # With a diagonal L this is bit-for-bit the old independent draw.
    g = g0 + rng.normal(0.0, 1.0, size=(n_samples, L.shape[1])) @ L.T

    # Vectorised log-sum-exp over states, per sample.
    xw = -beta * g
    log_w = xw - _logsumexp(xw, axis=1, keepdims=True)
    log_terms = log_w - beta * dG
    dG_eff = -(1.0 / beta) * _logsumexp(log_terms, axis=1)

    p16, p50, p84 = np.percentile(dG_eff, [15.865, 50.0, 84.135])
    return float(p16), float(p50), float(p84), dG_eff


def _logsumexp(a: np.ndarray, axis: int | None = None, keepdims: bool = False) -> np.ndarray:
    """Local log-sum-exp so this module needs only numpy (scipy is used elsewhere)."""
    amax = np.max(a, axis=axis, keepdims=True)
    out = np.log(np.sum(np.exp(a - amax), axis=axis, keepdims=True)) + amax
    if not keepdims:
        out = np.squeeze(out, axis=axis) if axis is not None else out.reshape(())
    return out


# ---------------------------------------------------------------------------
# High-level entry point
# ---------------------------------------------------------------------------


def combine_states(
    states: Sequence[State],
    temperature_K: float,
    n_mc: int | None = 20_000,
    seed: int | None = 20251212,
    check_reference: bool = True,
) -> CombinedResult:
    """Combine a list of :class:`State` into one effective binding free energy.

    This is the function the notebook, the figures and the CSV writers call.

    Parameters
    ----------
    states
        Two or more microstates of the *same* ligand (or the same side chain).
        Exactly one of them should be the reference with offset 0.
    temperature_K
        Simulation temperature. Must match the ``ref_t`` actually used in the
        mdp files -- a 2 K mismatch is small, but it is free to get right.
    n_mc
        Monte Carlo samples; ``None`` to skip the MC estimate.
    check_reference
        Warn if no state has an offset of exactly 0. Offsets are *relative*, so
        a set with no zero still combines correctly, but it usually means a
        reference was mislabelled.
    """
    if len(states) == 0:
        raise ValueError("need at least one state")
    ids = [s.id for s in states]
    if len(set(ids)) != len(ids):
        raise ValueError(f"duplicate state ids: {ids}")

    dG = np.array([s.dG_bind_kcal for s in states], dtype=float)
    s_dG = np.array([s.dG_bind_err_kcal for s in states], dtype=float)
    g = np.array([s.dG_sol_offset_kcal for s in states], dtype=float)

    if check_reference and len(states) > 1 and not np.any(g == 0.0):
        warnings.warn(
            f"no state in {ids} has dG_sol_offset_kcal == 0; offsets are relative, "
            "so check that a reference state was declared.",
            stacklevel=2,
        )

    source_names, L = offset_loading_matrix(states)

    dG_eff, w, p = combine(dG, g, temperature_K)
    sigma, var_dG, var_g = analytic_sigma(p, w, s_dG, None, offset_loadings=L)
    var_by_source = {
        name: float(v) for name, v in zip(source_names, ((p - w) @ L) ** 2, strict=True)
    }

    # Sanity check that must hold for any valid input. Cheap, so always on.
    if dG_eff < dG.min() - 1e-8:
        raise AssertionError(
            f"combined dG {dG_eff:.6f} is below the best single state "
            f"{dG.min():.6f} kcal/mol, which is thermodynamically impossible. "
            "This is a bug in combine(), not in your data."
        )

    mc = (None, None, None)
    if n_mc:
        p16, p50, p84, _ = monte_carlo_interval(
            dG, s_dG, g, None, temperature_K, n_samples=n_mc, seed=seed,
            offset_loadings=L,
        )
        mc = (p16, p50, p84)

    return CombinedResult(
        state_ids=tuple(ids),
        dG_eff_kcal=dG_eff,
        sigma_analytic_kcal=sigma,
        w_solution=w,
        p_bound=p,
        var_from_dG=var_dG,
        var_from_offsets=var_g,
        temperature_K=float(temperature_K),
        mc_p16_kcal=mc[0],
        mc_median_kcal=mc[1],
        mc_p84_kcal=mc[2],
        var_from_offset_sources=var_by_source,
    )


def join_states(
    ligand_states: Sequence[State],
    protein_states: Sequence[State],
    dG_bind_grid_kcal: np.ndarray,
    dG_bind_err_grid_kcal: np.ndarray,
) -> list[State]:
    r"""Flatten a (ligand state) x (protein side-chain state) grid into one list.

    The unbound reference is *free ligand in solution* plus *apo protein*, which
    are independent systems, so their state probabilities multiply and their
    free energies add:

    .. math::

        w_{ij} = w_i^{\rm sol}\, w_j^{\rm apo}
        \quad\Longleftrightarrow\quad
        G_{ij} = G_i^{\rm sol} + G_j^{\rm apo}

    and :math:`\Delta G_{ij} = G^{\rm cplx}_{ij} - G^{\rm sol}_i - G^{\rm apo}_j`
    is the ABFE computed with the ligand in state *i* and the side chain held in
    state *j*. After flattening, :func:`combine_states` applies unchanged: the
    joint problem is the same Boltzmann sum over a bigger index set.

    **The approximation, stated plainly.** The side chain is held fixed inside
    each ABFE -- no protonation or tautomer interconversion is sampled during
    the simulation. If the side chain would actually flip on the timescale of
    the ABFE run, this decomposition double-counts nothing but it does assume
    the two ABFEs bracket the truth. This is the weakest link in the repo and
    the limitations section says so.

    **Error correlations.** Every joint state ``i|j`` inherits the ligand
    state's error sources *and* the protein state's error sources, by name.
    So ``cation|Asp32H`` and ``cation|Asp228H`` share the cation's pKa
    source and their offsets move together, as they physically must: there
    is only one cation pKa. Treating them as independent (the old
    behaviour) overstates or understates the error depending on the signs
    of :math:`p - w`, and can report a non-zero sigma where the true one is 0.

    Parameters
    ----------
    dG_bind_grid_kcal, dG_bind_err_grid_kcal
        Shape ``(n_ligand_states, n_protein_states)``.
    """
    dG = np.asarray(dG_bind_grid_kcal, dtype=float)
    err = np.asarray(dG_bind_err_grid_kcal, dtype=float)
    shape = (len(ligand_states), len(protein_states))
    if dG.shape != shape or err.shape != shape:
        raise ValueError(
            f"grids must have shape {shape} = (n_ligand_states, n_protein_states), "
            f"got {dG.shape} and {err.shape}"
        )

    joint: list[State] = []
    for i, ls in enumerate(ligand_states):
        for j, ps in enumerate(protein_states):
            # Shared sources keep their names, so combine_states sees that
            # e.g. every "cation|*" state uses the same cation pKa draw.
            sources: dict[str, float] = {}
            for name, a in [*ls.error_sources().items(), *ps.error_sources().items()]:
                sources[name] = sources.get(name, 0.0) + a
            joint.append(
                State(
                    id=f"{ls.id}|{ps.id}",
                    dG_bind_kcal=float(dG[i, j]),
                    dG_bind_err_kcal=float(err[i, j]),
                    dG_sol_offset_kcal=ls.dG_sol_offset_kcal + ps.dG_sol_offset_kcal,
                    kind="joint",
                    offset_source=f"ligand: {ls.offset_source}; protein(apo): {ps.offset_source}",
                    offset_err_sources=tuple(sources.items()),
                )
            )
    return joint


def naive_single_state(states: Sequence[State]) -> State:
    """The state a default protonator would have handed you: the most populated in solution.

    This is the straw man that figure 3 plots against the multistate result. It
    is not a straw man because it is stupid -- picking the dominant solution
    state is the sensible default and is what most published ABFE does. It is a
    straw man because it answers a different question.
    """
    if not states:
        raise ValueError("need at least one state")
    return min(states, key=lambda s: s.dG_sol_offset_kcal)
