"""The config files are validated by the same code that will consume them.

These tests run on the REAL ``config/*.yaml`` files, so an edit that breaks the
schema (a pKa with no source, a second reference state, a lambda vector one
entry short, restraints switching off charges in the wrong order) fails
``make test`` immediately instead of producing a wrong number later.
"""

from __future__ import annotations

import dataclasses
import textwrap
from pathlib import Path

import numpy as np
import pytest

from analysis.config import (
    ConfigError,
    load_lambda_schedules,
    load_protein_state_sets,
    load_states_config,
    make_states,
)
from analysis.multistate import MissingProvenanceError, combine_states, solution_offset_from_pka

ROOT = Path(__file__).resolve().parents[1]
STATES = ROOT / "config" / "states.yaml"
LAMBDAS = ROOT / "config" / "lambda_schedules.yaml"


# --- the real files ---------------------------------------------------------


def test_real_states_file_loads():
    T, ligands = load_states_config(STATES)
    assert T == 298.0, "protocol temperature is 298 K; mdp ref_t must match"
    assert "SYN_AMINE" in ligands


def test_synthetic_example_offset_matches_theory_function():
    T, ligands = load_states_config(STATES)
    cation = next(s for s in ligands["SYN_AMINE"].states if s.id == "SYN_AMINE_cation")
    expected = solution_offset_from_pka(8.3, 7.4, T, proton_delta=+1)
    assert cation.offset_kcal == pytest.approx(expected)
    assert cation.offset_kcal < 0, "base below its pKa: cation must be favoured"
    assert "SYNTHETIC" in cation.offset_source


def test_synthetic_example_combines():
    _, ligands = load_states_config(STATES)
    spec = ligands["SYN_AMINE"]
    states = make_states(
        spec,
        {"SYN_AMINE_neutral": -8.0, "SYN_AMINE_cation": -9.0},
        {"SYN_AMINE_neutral": 0.3, "SYN_AMINE_cation": 0.3},
        only_simulated=False,
    )
    res = combine_states(states, 298.0, n_mc=None)
    assert -9.0 <= res.dG_eff_kcal <= -8.0


def test_placeholder_ligands_cannot_be_combined():
    _, ligands = load_states_config(STATES)
    bace = ligands["BACE_LIG1"]
    assert bace.status == "todo" and not bace.is_complete
    assert bace.changes_box_charge, "cationic BACE state must trigger the charge protocol"
    with pytest.raises(MissingProvenanceError):
        make_states(bace, {}, {})


def test_real_protein_state_sets_load():
    sets = load_protein_state_sets(STATES)
    assert len(sets["BACE1_dyad"]) == 4


def test_real_lambda_schedules_load_and_are_ordered():
    sch = load_lambda_schedules(LAMBDAS)
    assert sch["complex"]["vdw"].size == 34
    assert sch["ligand"]["vdw"].size == 20
    # restraints are fully on before any charge is removed
    c = sch["complex"]
    assert np.all(c["bonded"][c["coul"] > 0] == 1.0)


# --- the validator catches the mistakes it is for -------------------------------


def _write(tmp_path, text):
    p = tmp_path / "s.yaml"
    p.write_text(textwrap.dedent(text))
    return p


_HEADER = """\
schema_version: 1
temperature_K: 298.0
ligands:
  - id: L
    status: ready
    pH: 7.4
    states:
      - {id: L_n, role: reference, net_charge: 0, offset: {value_kcal: 0.0, err_kcal: 0.0, source: reference}}
"""


def test_missing_pka_source_is_refused(tmp_path):
    p = _write(
        tmp_path,
        _HEADER
        + "      - {id: L_c, role: derived, net_charge: 1, pka: {value: 8.0, err: 0.5, proton_delta: 1, source: null}}\n",
    )
    with pytest.raises(MissingProvenanceError):
        load_states_config(p)


def test_two_references_refused(tmp_path):
    p = _write(
        tmp_path,
        _HEADER
        + "      - {id: L_c, role: reference, net_charge: 1, offset: {value_kcal: 0.0, err_kcal: 0.0, source: x}}\n",
    )
    with pytest.raises(ConfigError, match="exactly one reference"):
        load_states_config(p)


def test_offset_and_pka_together_refused(tmp_path):
    p = _write(
        tmp_path,
        _HEADER
        + "      - {id: L_c, role: derived, offset: {value_kcal: -1.0, err_kcal: 0.1, source: x}, "
        "pka: {value: 8.0, err: 0.5, proton_delta: 1, source: y}}\n",
    )
    with pytest.raises(ConfigError, match="exactly one of"):
        load_states_config(p)


def test_temperature_in_celsius_refused(tmp_path):
    p = _write(tmp_path, _HEADER.replace("298.0", "25.0"))
    with pytest.raises(ConfigError, match="temperature_K"):
        load_states_config(p)


def _lambda_yaml(complex_bonded, complex_coul, complex_vdw):
    n = len(complex_vdw)
    return textwrap.dedent(f"""\
        complex:
          n_windows: {n}
          bonded_lambdas: {complex_bonded}
          coul_lambdas: {complex_coul}
          vdw_lambdas: {complex_vdw}
        ligand:
          n_windows: 3
          bonded_lambdas: [0, 0, 0]
          coul_lambdas: [0, 1, 1]
          vdw_lambdas: [0, 0, 1]
        """)


def test_lambda_wrong_order_refused(tmp_path):
    # Coulomb starts switching off while restraints are only half on.
    p = tmp_path / "l.yaml"
    p.write_text(_lambda_yaml([0, 0.5, 1, 1], [0, 0.5, 1, 1], [0, 0, 0, 1]))
    with pytest.raises(ConfigError, match="before restraints"):
        load_lambda_schedules(p)


def test_lambda_vdw_before_coulomb_refused(tmp_path):
    p = tmp_path / "l.yaml"
    p.write_text(_lambda_yaml([0, 1, 1, 1], [0, 0, 0.5, 1], [0, 0, 0.5, 1]))
    with pytest.raises(ConfigError, match="charges are still on"):
        load_lambda_schedules(p)


def test_lambda_length_mismatch_refused(tmp_path):
    p = tmp_path / "l.yaml"
    p.write_text(
        _lambda_yaml([0, 1, 1, 1], [0, 0, 1, 1], [0, 0, 1]).replace(
            "n_windows: 3\n  bonded", "n_windows: 4\n  bonded", 1
        )
    )
    with pytest.raises(ConfigError):
        load_lambda_schedules(p)


def test_statespec_is_frozen():
    _, ligands = load_states_config(STATES)
    s = ligands["SYN_AMINE"].states[0]
    with pytest.raises(dataclasses.FrozenInstanceError):
        s.offset_kcal = 1.0  # type: ignore[misc]
