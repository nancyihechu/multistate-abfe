"""Tests for the decoupling-GIF assembly. All images here are SYNTHETIC
flat-colour placeholders made in the test; no simulation data is involved."""

import csv

import numpy as np
import pytest
from PIL import Image

from analysis import decoupling_gif as dg
from run import decoupling_frames as df


def _render_dir(tmp_path, windows=(0, 16, 33), per=2):
    lam = df.schedule()
    (tmp_path / "png").mkdir()
    rows = []
    for w in windows:
        for k in range(per):
            name = f"w{w:02d}_f{k}.png"
            Image.new("RGB", (400, 300), (200, 220 - 40 * k, 240 - 5 * w)).save(
                tmp_path / "png" / name
            )
            rows.append(
                {
                    "window": w,
                    "frame_in_window": k,
                    "md_frame": 398 + k,
                    "time_ps": 0,
                    "bonded_lambda": lam["bonded"][w],
                    "coul_lambda": lam["coul"][w],
                    "vdw_lambda": lam["vdw"][w],
                    "site_waters": 0,
                    "overlap_waters": 0,
                    "pdb": name.replace(".png", ".pdb"),
                    "png": name,
                }
            )
    with (tmp_path / "manifest.csv").open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    return tmp_path


def test_phase_follows_schedule():
    lam = df.schedule()
    ph = [
        dg.phase({"coul_lambda": c, "vdw_lambda": v})
        for c, v in zip(lam["coul"], lam["vdw"], strict=True)
    ]
    assert ph[:15] == ["restraints"] * 15
    assert ph[15:19] == ["charges"] * 4
    assert ph[19:] == ["vdw"] * 15


def test_gif_has_one_frame_per_manifest_row(tmp_path):
    d = _render_dir(tmp_path)
    out = tmp_path / "out.gif"
    mb = dg.build(d, out, width=360)
    assert 0 < mb < 5
    with Image.open(out) as g:
        assert g.n_frames == 6
        assert g.info["loop"] == 0


def test_missing_png_stops(tmp_path):
    d = _render_dir(tmp_path)
    (d / "png" / "w16_f1.png").unlink()
    with pytest.raises(FileNotFoundError):
        dg.build(d, tmp_path / "out.gif")


def test_size_limit_enforced(tmp_path):
    d = _render_dir(tmp_path)
    out = tmp_path / "out.gif"
    with pytest.raises(SystemExit):
        dg.build(d, out, width=360, max_mb=1e-6)
    assert not out.exists()


def test_charges_fade_to_grey():
    on, off = df.ligand_colours(0.0), df.ligand_colours(1.0)
    assert on["N"] == pytest.approx(df.ELEMENT_RGB["N"])
    assert off["N"] == pytest.approx(tuple(df.GREY))


def test_kabsch_recovers_rotation():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(20, 3))
    th = 0.7
    r = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    y = x @ r.T + [1.0, -2.0, 0.5]
    rot, t = df.kabsch(x, y)
    assert np.allclose(x @ rot.T + t, y)


def test_frames_per_window_keeps_last_frames(tmp_path):
    d = _render_dir(tmp_path, per=4)
    out = tmp_path / "out.gif"
    dg.build(d, out, width=360, frames_per_window=2)
    with Image.open(out) as g:
        assert g.n_frames == 6


def test_greys_stay_grey(tmp_path):
    frames = [
        Image.new("RGB", (40, 40), (128, 128, 128)),
        Image.new("RGB", (40, 40), (120, 60, 200)),
    ]
    q = dg.quantize_all(frames, 32)
    r, g, b = q[0].convert("RGB").getpixel((5, 5))
    assert r == g == b


@pytest.mark.skipif(__import__("shutil").which("ffmpeg") is None, reason="needs ffmpeg")
def test_mp4_written(tmp_path):
    d = _render_dir(tmp_path)
    mp4 = tmp_path / "out.mp4"
    dg.build(d, None, width=360, mp4=mp4)
    assert mp4.stat().st_size > 0


def test_hbond_geometry():
    # Linear N-H...N at 2.9 A: angle 180, distance 2.9.
    d, ang = df.hbond_geometry([0, 0, 0], [1.0, 0, 0], [2.9, 0, 0])
    assert d == pytest.approx(2.9)
    assert ang == pytest.approx(180.0)
    # H pointing away from the acceptor: angle well below the 120 degree cutoff.
    d, ang = df.hbond_geometry([0, 0, 0], [-1.0, 0, 0], [2.9, 0, 0])
    assert ang < 1.0


def test_side_by_side(tmp_path):
    left = _render_dir(tmp_path / "l") if (tmp_path / "l").mkdir() is None else None
    right = _render_dir(tmp_path / "r") if (tmp_path / "r").mkdir() is None else None
    out = tmp_path / "pair.gif"
    dg.build(left, out, width=480, restraint=False, pair=(right, None, "A", "B", ("a", "b")))
    with Image.open(out) as g:
        assert g.n_frames == 6
        assert g.size[0] == 480


def test_side_by_side_rejects_mismatch(tmp_path):
    (tmp_path / "l").mkdir()
    (tmp_path / "r").mkdir()
    left = _render_dir(tmp_path / "l")
    right = _render_dir(tmp_path / "r", windows=(0, 17, 33))
    with pytest.raises(ValueError):
        dg.build(left, tmp_path / "x.gif", pair=(right, None, "A", "B", ("a", "b")))
