"""Load and validate ``config/states.yaml`` and ``config/lambda_schedules.yaml``.

Why this module exists
----------------------
The YAML files are where the chemistry and the protocol are declared. If they
can drift from the code -- a pKa with no source, two reference states, a lambda
vector one entry short -- the error shows up weeks later as a wrong number. So
the loader refuses bad input at load time, and ``tests/test_config.py`` runs it
on the real config files on every ``make test``.

What it does NOT do: it never invents a value. Placeholder ligands
(``status: todo``) are checked for structure only; their offsets stay ``None``
and :func:`make_states` refuses to turn them into :class:`State` objects.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np
import yaml

from .multistate import (
    MissingProvenanceError,
    State,
    pka_err_to_offset_err,
    solution_offset_from_pka,
)

__all__ = [
    "ConfigError",
    "StateSpec",
    "LigandSpec",
    "load_states_config",
    "make_states",
    "load_lambda_schedules",
    "load_protein_state_sets",
]

VALID_STATUS = {"synthetic", "todo", "ready"}
VALID_KINDS = {"protonation", "tautomer", "sidechain"}


class ConfigError(ValueError):
    """The config file is malformed or internally inconsistent."""


@dataclasses.dataclass(frozen=True)
class StateSpec:
    """One microstate as declared in the config, before any ABFE exists."""

    id: str
    kind: str
    role: str
    net_charge: int | None
    simulate: bool
    offset_kcal: float | None
    offset_err_kcal: float | None
    offset_source: str | None


@dataclasses.dataclass(frozen=True)
class LigandSpec:
    id: str
    status: str
    pH: float | None
    states: tuple[StateSpec, ...]

    @property
    def is_complete(self) -> bool:
        return all(s.offset_kcal is not None for s in self.states)

    @property
    def changes_box_charge(self) -> bool:
        """True if any simulated state is charged (needs PROTOCOL.md section 6)."""
        return any(s.simulate and (s.net_charge or 0) != 0 for s in self.states)


def _state_from_dict(d: dict, pH: float | None, T: float, strict: bool) -> StateSpec:
    sid = d.get("id")
    if not sid:
        raise ConfigError("a state is missing its id")
    kind = d.get("kind", "protonation")
    if kind not in VALID_KINDS:
        raise ConfigError(f"{sid}: kind {kind!r} not in {sorted(VALID_KINDS)}")
    role = d.get("role")
    if role not in ("reference", "derived"):
        raise ConfigError(f"{sid}: role must be 'reference' or 'derived', got {role!r}")

    has_offset, has_pka = "offset" in d, "pka" in d
    if has_offset == has_pka:
        raise ConfigError(f"{sid}: give exactly one of 'offset' or 'pka'")

    value = err = source = None
    if has_offset:
        o = d["offset"]
        value, err, source = o.get("value_kcal"), o.get("err_kcal"), o.get("source")
    else:
        p = d["pka"]
        if p.get("proton_delta") not in (-1, 1):
            raise ConfigError(f"{sid}: pka.proton_delta must be +1 or -1")
        if role == "reference":
            raise ConfigError(f"{sid}: the reference state cannot be defined by a pKa")
        pka, pka_err, source = p.get("value"), p.get("err"), p.get("source")
        if pka is not None and pka_err is not None and pH is not None:
            value = solution_offset_from_pka(pka, pH, T, proton_delta=p["proton_delta"])
            err = pka_err_to_offset_err(pka_err, T)
            if source is not None and str(source).strip():
                source = f"{source} (pKa {pka} +/- {pka_err} at pH {pH}, {T} K)"

    if role == "reference" and value is not None and value != 0.0:
        raise ConfigError(f"{sid}: reference state must have offset exactly 0")

    if strict:
        missing = [n for n, v in (("value", value), ("err", err), ("source", source)) if v is None]
        if missing or not str(source).strip():
            raise MissingProvenanceError(
                f"{sid}: incomplete offset ({', '.join(missing) or 'empty source'}). "
                "A ligand marked synthetic/ready must have every offset, error and source."
            )

    return StateSpec(
        id=sid,
        kind=kind,
        role=role,
        net_charge=d.get("net_charge"),
        simulate=bool(d.get("simulate", True)),
        offset_kcal=None if value is None else float(value),
        offset_err_kcal=None if err is None else float(err),
        offset_source=source,
    )


def load_states_config(path: str | Path) -> tuple[float, dict[str, LigandSpec]]:
    """Return ``(temperature_K, {ligand_id: LigandSpec})`` after validation."""
    cfg = yaml.safe_load(Path(path).read_text())
    if cfg.get("schema_version") != 1:
        raise ConfigError("unsupported or missing schema_version (expected 1)")
    T = cfg.get("temperature_K")
    if not isinstance(T, (int, float)) or not 250.0 <= T <= 350.0:
        raise ConfigError(f"temperature_K must be a number in K, got {T!r}")
    T = float(T)

    ligands: dict[str, LigandSpec] = {}
    all_state_ids: set[str] = set()
    for lig in cfg.get("ligands", []):
        lid = lig.get("id")
        status = lig.get("status")
        if status not in VALID_STATUS:
            raise ConfigError(f"{lid}: status {status!r} not in {sorted(VALID_STATUS)}")
        if lid in ligands:
            raise ConfigError(f"duplicate ligand id {lid}")
        pH = lig.get("pH")
        strict = status != "todo"
        if strict and pH is None:
            raise ConfigError(f"{lid}: pH is required unless status is 'todo'")
        states = tuple(_state_from_dict(s, pH, T, strict) for s in lig.get("states", []))
        if not states:
            raise ConfigError(f"{lid}: no states")
        n_ref = sum(s.role == "reference" for s in states)
        if n_ref != 1:
            raise ConfigError(f"{lid}: need exactly one reference state, found {n_ref}")
        for s in states:
            if s.id in all_state_ids:
                raise ConfigError(f"duplicate state id {s.id}")
            all_state_ids.add(s.id)
        ligands[lid] = LigandSpec(id=lid, status=status, pH=pH, states=states)
    return T, ligands


def make_states(
    spec: LigandSpec,
    dG_bind_kcal: dict[str, float],
    dG_bind_err_kcal: dict[str, float],
    only_simulated: bool = True,
) -> list[State]:
    """Attach per-state ABFE results to the declared offsets -> list of :class:`State`.

    By default only states with ``simulate: true`` are returned. Refuses
    placeholder offsets.
    """
    chosen = [s for s in spec.states if s.simulate or not only_simulated]
    for s in chosen:  # check every offset before touching any result
        if s.offset_kcal is None or s.offset_err_kcal is None:
            raise MissingProvenanceError(f"{s.id}: offset not defined yet (status {spec.status})")
    out = []
    for s in chosen:
        out.append(
            State(
                id=s.id,
                dG_bind_kcal=float(dG_bind_kcal[s.id]),
                dG_bind_err_kcal=float(dG_bind_err_kcal[s.id]),
                dG_sol_offset_kcal=s.offset_kcal,
                dG_sol_offset_err_kcal=s.offset_err_kcal,
                kind=s.kind,
                offset_source=s.offset_source or "",
            )
        )
    return out


def load_lambda_schedules(path: str | Path) -> dict[str, dict[str, np.ndarray]]:
    """Load and sanity-check the lambda vectors for each leg.

    Checks, per leg: equal lengths matching ``n_windows``; values in [0, 1];
    each component non-decreasing; first window fully coupled; last window
    fully decoupled; and the order restraints -> Coulomb -> vdW (no Coulomb
    change while restraints are still switching, no vdW change while charges
    are still on).
    """
    cfg = yaml.safe_load(Path(path).read_text())
    out: dict[str, dict[str, np.ndarray]] = {}
    for leg in ("complex", "ligand"):
        if leg not in cfg:
            raise ConfigError(f"missing leg {leg!r}")
        d = cfg[leg]
        n = d["n_windows"]
        vec = {k: np.asarray(d[f"{k}_lambdas"], dtype=float) for k in ("bonded", "coul", "vdw")}
        for k, v in vec.items():
            if v.shape != (n,):
                raise ConfigError(f"{leg}.{k}_lambdas has {v.size} entries, n_windows is {n}")
            if np.any(v < 0) or np.any(v > 1):
                raise ConfigError(f"{leg}.{k}_lambdas outside [0, 1]")
            if np.any(np.diff(v) < 0):
                raise ConfigError(f"{leg}.{k}_lambdas is not non-decreasing")
        if vec["coul"][0] != 0 or vec["vdw"][0] != 0:
            raise ConfigError(f"{leg}: window 0 must be fully interacting")
        if vec["coul"][-1] != 1 or vec["vdw"][-1] != 1:
            raise ConfigError(f"{leg}: last window must be fully decoupled")
        if leg == "complex":
            if vec["bonded"][0] != 0 or vec["bonded"][-1] != 1:
                raise ConfigError("complex: restraints must go from off (0) to on (1)")
            if np.any((vec["coul"] > 0) & (vec["bonded"] < 1)):
                raise ConfigError("complex: Coulomb is switched off before restraints are fully on")
        else:
            if np.any(vec["bonded"] != 0):
                raise ConfigError("ligand leg must not switch on restraints")
        if np.any((vec["vdw"] > 0) & (vec["coul"] < 1)):
            raise ConfigError(f"{leg}: vdW is switched off while charges are still on")
        out[leg] = vec
    return out


def load_protein_state_sets(path: str | Path) -> dict[str, list[dict]]:
    """Structural checks for ``protein_state_sets`` (THEORY.md section 7).

    Returns ``{set_id: [state dicts]}``. Offsets are left as declared; a set
    with ``status: todo`` may contain ``None`` offsets, any other status may not.
    """
    cfg = yaml.safe_load(Path(path).read_text())
    ligand_ids = {lig.get("id") for lig in cfg.get("ligands", [])}
    out: dict[str, list[dict]] = {}
    for ps in cfg.get("protein_state_sets", []) or []:
        pid = ps.get("id")
        if ps.get("status") not in VALID_STATUS:
            raise ConfigError(f"{pid}: bad status {ps.get('status')!r}")
        if ps.get("applies_to_ligand") not in ligand_ids:
            raise ConfigError(
                f"{pid}: applies_to_ligand {ps.get('applies_to_ligand')!r} is not a ligand id"
            )
        states = ps.get("states") or []
        ids = [s.get("id") for s in states]
        if len(set(ids)) != len(ids) or None in ids:
            raise ConfigError(f"{pid}: missing or duplicate state ids {ids}")
        refs = [s for s in states if s.get("role") == "reference"]
        if len(refs) != 1 or refs[0]["apo_offset"].get("value_kcal") != 0.0:
            raise ConfigError(f"{pid}: need exactly one reference with apo_offset 0")
        if ps["status"] != "todo":
            for s in states:
                o = s.get("apo_offset") or {}
                if None in (o.get("value_kcal"), o.get("err_kcal")) or not o.get("source"):
                    raise MissingProvenanceError(f"{pid}/{s.get('id')}: incomplete apo_offset")
        out[pid] = states
    return out
