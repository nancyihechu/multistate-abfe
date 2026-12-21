"""Tests for analysis/figures.py.

The real-data checks use the bundled CSVs under results/. The per-window checks write tiny
made-up CSVs into pytest's tmp_path only, to test plumbing; nothing synthetic is committed.
"""

import numpy as np
import pytest

from analysis import figures as F
from analysis.m102h_bromo_combine import pose_sum


def _rows(name):
    return {r["key"]: r for r in F.read_csv(F.RESULTS / name)}


def test_bundled_numbers_are_self_consistent():
    head, taut = _rows("headline_dg.csv"), _rows("tautomer_breakdown.csv")
    assert set(head) == {"pilot_phenol", "his_phenol", "bromoimidazole"}
    assert float(head["bromoimidazole"]["dg_calc_kcal"]) == float(taut["combined"]["dg_bind_kcal"])
    # Pose sum in the CSV must follow the repo's own combination rule (no division by two).
    t5 = pose_sum(float(taut["T5i"]["dg_bind_kcal"]), float(taut["T5ii"]["dg_bind_kcal"]))
    assert t5 == pytest.approx(float(taut["T5"]["dg_bind_kcal"]), abs=2e-3)


def test_build_all_skips_figures_without_per_window_data(tmp_path, monkeypatch):
    monkeypatch.setattr(F, "PER_WINDOW", tmp_path / "empty")
    status = F.build_all(tmp_path / "out")
    assert status["fig1_calc_vs_exp"] == "written"
    assert status["fig4_tautomer_breakdown"] == "written"
    assert status["fig2_cumulative_dg"].startswith("SKIPPED")
    assert status["fig3_overlap_matrices"].startswith("SKIPPED")
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == [
        "fig1_calc_vs_exp.png",
        "fig4_tautomer_breakdown.png",
    ]


def _write_fake_per_window(d, bad_overlap=False):
    d.mkdir()
    stems = {s for _, legs in F.CAMPAIGNS.values() for s, _, _ in legs}
    for s in stems:
        n = 20 if s.endswith(("water", "ligand")) else 34
        with (d / f"{s}.cumulative.csv").open("w") as f:
            f.write("window,bonded,coul,vdw,dg_cum_kcal,sigma_kcal\n")
            for i in range(n):
                f.write(f"{i},0,0,0,{0.5 * i},{0.01 * i}\n")
        m = np.eye(n) * 0.6 + np.eye(n, k=1) * 0.2 + np.eye(n, k=-1) * 0.2
        if not bad_overlap:
            m /= m.sum(axis=1, keepdims=True)
        np.savetxt(d / f"{s}.overlap.csv", m, delimiter=",")


def test_per_window_figures_draw_when_data_present(tmp_path, monkeypatch):
    _write_fake_per_window(tmp_path / "pw")
    monkeypatch.setattr(F, "PER_WINDOW", tmp_path / "pw")
    status = F.build_all(tmp_path / "out")
    assert all(v == "written" for v in status.values()), status


def test_overlap_rows_must_sum_to_one(tmp_path, monkeypatch):
    _write_fake_per_window(tmp_path / "pw", bad_overlap=True)
    monkeypatch.setattr(F, "PER_WINDOW", tmp_path / "pw")
    with pytest.raises(ValueError, match="sum to 1"):
        F.fig_overlap()


def test_exporter_writes_what_figures_read(tmp_path, monkeypatch):
    """Exporter plumbing with a stand-in MBAR fit (no alchemlyb, no cluster data)."""
    import pandas as pd

    from analysis import export_per_window as E
    from analysis import pilot_dg as P
    from analysis.units import kT_kcal

    n = len(P.schedule("ligand"))
    df = np.add.outer(np.zeros(n), np.arange(n) * 0.1)  # reduced units, row 0 = from window 0
    ov = np.eye(n) * 0.6 + np.eye(n, k=1) * 0.2 + np.eye(n, k=-1) * 0.2
    ov /= ov.sum(axis=1, keepdims=True)

    class FakeMBAR:
        delta_f_ = pd.DataFrame(df)
        d_delta_f_ = pd.DataFrame(df * 0.01)
        overlap_matrix = ov

    monkeypatch.setattr(P, "_import_estimators", lambda: None)
    monkeypatch.setattr(P, "load_leg", lambda *a, **k: [])
    monkeypatch.setattr(P, "decorrelate", lambda x: x)
    monkeypatch.setattr(P, "fit", lambda x: FakeMBAR())
    end = df[0, -1] * kT_kcal(P.T_K)
    stored = {"mbar": {"dG_kcal": end}, "overlap": {"matrix": ov.tolist()}}
    E.export(tmp_path / "ligand", "pilot__ligand", "ligand", 2000, stored, outdir=tmp_path)

    monkeypatch.setattr(F, "PER_WINDOW", tmp_path)
    d = F.load_cumulative("pilot__ligand")
    assert d["dg_cum_kcal"][-1] == pytest.approx(end, abs=1e-5)
    np.testing.assert_allclose(F.load_overlap("pilot__ligand"), ov, rtol=1e-5)
    rows = F.read_csv(tmp_path / "pilot__ligand.cumulative.csv")
    # Lambda columns must follow the YAML: coulomb switched off first, then vdW.
    assert (rows[4]["coul"], rows[4]["vdw"], rows[5]["vdw"]) == ("1", "0", "0.05")

    stored["mbar"]["dG_kcal"] = end + 0.1
    with pytest.raises(SystemExit):
        E.export(tmp_path / "ligand", "x", "ligand", 2000, stored, outdir=tmp_path)


def test_exporter_accepts_pilot_style_neighbour_overlaps(tmp_path, monkeypatch):
    """The pilot results.json stores only neighbour overlaps, not the full matrix."""
    from analysis import export_per_window as E

    n = 5
    ov = np.eye(n) * 0.6 + np.eye(n, k=1) * 0.2 + np.eye(n, k=-1) * 0.2
    ov /= ov.sum(axis=1, keepdims=True)
    neigh = [min(ov[i, i + 1], ov[i + 1, i]) for i in range(n - 1)]
    E.check_overlap("x", ov, {"neighbour": neigh})  # passes
    with pytest.raises(SystemExit, match="neighbour overlaps differ"):
        E.check_overlap("x", ov, {"neighbour": [v + 0.01 for v in neigh]})
    with pytest.raises(SystemExit, match="neither"):
        E.check_overlap("x", ov, {})


def test_bundled_per_window_endpoints_match_reports():
    """Exported curves must end at the leg values printed in the run reports (kcal/mol)."""
    reported = {
        "pilot__complex": 6.76,
        "pilot__ligand": -4.30,
        "his_phenol__complex": 7.176,
        "bromo__T4_complex": 24.256,
        "bromo__T5i_complex": 15.733,
        "bromo__T5ii_complex": 15.736,
        "bromo__T4_water": 10.554,
        "bromo__T5_water": 5.458,
    }
    for stem, value in reported.items():
        assert F.load_cumulative(stem)["dg_cum_kcal"][-1] == pytest.approx(value, abs=0.006)
        F.load_overlap(stem)  # square, rows sum to 1
