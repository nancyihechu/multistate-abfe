"""Assemble rendered complex-leg frames into the README decoupling GIF.

Input is what ``run/decoupling_frames.py`` writes on the cluster:
``manifest.csv`` (one row per rendered MD frame, with its window, lambda
values and site-water count) and ``png/`` (one PyMOL image per row).

This script adds only text and a progress strip taken from the manifest. It
never creates, reorders or interpolates frames: if a PNG listed in the manifest
is missing, it stops.

    python -m analysis.decoupling_gif <render_dir> --out docs/img/decoupling.gif
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

N_COMPLEX = 34
PHASE_COLOURS = {"restraints": (120, 120, 200), "charges": (215, 120, 60), "vdw": (60, 150, 120)}
PHASE_TEXT = {
    "restraints": "1  Restraints switch on",
    "charges": "2  Charges switch off",
    "vdw": "3  van der Waals switches off",
}
CAPTION = "Snapshots from 34 separate λ windows (4 ns each), not one continuous trajectory"


def phase(row: dict) -> str:
    coul, vdw = float(row["coul_lambda"]), float(row["vdw_lambda"])
    if coul == 0 and vdw == 0:
        return "restraints"
    if vdw == 0:
        return "charges"
    return "vdw"


def read_manifest(render_dir: Path, png_dir: str = "png", frames_per_window=None) -> list[dict]:
    rows = list(csv.DictReader((render_dir / "manifest.csv").open()))
    if not rows:
        raise ValueError("manifest.csv is empty")
    rows.sort(key=lambda r: (int(r["window"]), int(r["frame_in_window"])))
    if frames_per_window is not None:
        n_per = {}
        for r in rows:
            n_per[r["window"]] = max(n_per.get(r["window"], 0), int(r["frame_in_window"]) + 1)
        # Keep the LAST k saved frames of each window (subsetting, never resampling).
        rows = [
            r for r in rows if int(r["frame_in_window"]) >= n_per[r["window"]] - frames_per_window
        ]
    missing = [r["png"] for r in rows if not (render_dir / png_dir / r["png"]).is_file()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} rendered frames missing, e.g. {missing[:3]}")
    return rows


def _font(size: int):
    for name in ("DejaVuSans.ttf", "Arial.ttf", "LiberationSans-Regular.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def label(row: dict) -> tuple[str, str]:
    w = int(row["window"])
    ph = phase(row)
    if ph == "restraints":
        detail = f"restraint λ = {float(row['bonded_lambda']):.3g}"
    elif ph == "charges":
        detail = f"charge λ = {float(row['coul_lambda']):.2f}"
    else:
        detail = f"vdW λ = {float(row['vdw_lambda']):.2f}"
    water = (
        row.get("water_text") or f"waters in ligand site (this frame): {int(row['site_waters'])}"
    )
    return f"{PHASE_TEXT[ph]}    window {w:02d}/{N_COMPLEX - 1}   {detail}", water


def compose(
    img: Image.Image,
    row: dict,
    width: int,
    crop: tuple | None,
    title: str | None = None,
    notes: tuple = (),
    restraint: bool = True,
) -> Image.Image:
    if crop:
        img = img.crop(crop)
    img = img.convert("RGB")
    h = round(img.height * width / img.width)
    img = img.resize((width, h), Image.LANCZOS)
    s = width / 720
    n_legend = 2 if restraint else 1
    band = round(width * 0.17) + round(17 * s) * (n_legend + len(notes)) + round(6 * s)
    head = round(30 * s) if title else 0
    canvas = Image.new("RGB", (width, head + h + band), "white")
    canvas.paste(img, (0, head))
    d = ImageDraw.Draw(canvas)
    if title:
        d.text((round(12 * s), round(6 * s)), title, fill=(20, 20, 20), font=_font(round(18 * s)))
    h += head
    big, small = _font(round(17 * s)), _font(round(13 * s))
    line1, line2 = label(row)
    y = h + round(6 * s)
    d.text((round(12 * s), y), line1, fill=(30, 30, 30), font=big)
    d.text((round(12 * s), y + round(24 * s)), line2, fill=(40, 80, 160), font=small)
    # Progress strip: one cell per window, coloured by phase, current one dark.
    x0, x1 = round(12 * s), width - round(12 * s)
    cy = y + round(48 * s)
    cell = (x1 - x0) / N_COMPLEX
    w_now = int(row["window"])
    for w in range(N_COMPLEX):
        ph = "restraints" if w <= 14 else "charges" if w <= 18 else "vdw"
        col = PHASE_COLOURS[ph] if w != w_now else (20, 20, 20)
        hgt = round(10 * s) if w == w_now else round(6 * s)
        d.rectangle(
            [
                x0 + w * cell + 1,
                cy + (round(10 * s) - hgt),
                x0 + (w + 1) * cell - 1,
                cy + round(10 * s),
            ],
            fill=col,
        )
    d.text((round(12 * s), cy + round(16 * s)), CAPTION, fill=(110, 110, 110), font=small)
    yl = legend(d, round(12 * s), cy + round(36 * s), s, small, restraint)
    for k, note in enumerate(notes):
        d.text((round(12 * s), yl + k * round(17 * s)), note, fill=(60, 60, 60), font=small)
    return canvas


def pair_image(img_l, img_r, width, crop_l, crop_r, title_l, title_r, gap=8):
    """Two panels side by side, each with its own title line, on one white canvas."""
    pw = (width - gap) // 2
    s = width / 720
    panels = []
    for img, crop in ((img_l, crop_l), (img_r, crop_r)):
        img = (img.crop(crop) if crop else img).convert("RGB")
        panels.append(img.resize((pw, round(img.height * pw / img.width)), Image.LANCZOS))
    head = round(22 * s)
    canvas = Image.new("RGB", (width, head + max(p.height for p in panels)), "white")
    d = ImageDraw.Draw(canvas)
    font = _font(round(12.5 * s))
    for k, (p, t) in enumerate(zip(panels, (title_l, title_r), strict=True)):
        x = k * (pw + gap)
        canvas.paste(p, (x, head))
        d.text((x + round(4 * s), round(4 * s)), t, fill=(20, 20, 20), font=font)
    return canvas


def read_pair(left: Path, right: Path, png_dir: str, frames_per_window):
    rows_l = read_manifest(left, png_dir, frames_per_window)
    rows_r = read_manifest(right, png_dir, frames_per_window)
    if [(r["window"], r["frame_in_window"]) for r in rows_l] != [
        (r["window"], r["frame_in_window"]) for r in rows_r
    ]:
        raise ValueError("left and right manifests do not have the same windows and frames")
    return rows_l, rows_r


RESTRAINT_RGB = (255, 0, 255)  # PyMOL magenta
HBOND_RGB = (255, 128, 0)  # PyMOL yelloworange is close to this; orange reads better on white


def legend(d, x, y, s, font, restraint=True):
    """Key for the dashed lines. Returns the y just below the last entry."""
    items = [(HBOND_RGB, 4, "H-bond to His102 (drawn while the ligand still has its charges)")]
    if restraint:
        items.insert(0, (RESTRAINT_RGB, 9, "Boresch restraint"))
    for k, (rgb, dash, text) in enumerate(items):
        yy = y + k * round(17 * s)
        mid = yy + round(7 * s)
        for j in range(0, round(30 * s), round(2 * dash * s)):
            d.line([x + j, mid, x + j + round(dash * s), mid], fill=rgb, width=max(2, round(3 * s)))
        d.text((x + round(38 * s), yy), text, fill=(60, 60, 60), font=font)
    return y + len(items) * round(17 * s)


FIXED_COLOURS = (
    [(v, v, v) for v in range(0, 256, 16)]
    + [(255, 255, 255), (30, 30, 30), (40, 80, 160), (110, 110, 110), (20, 20, 20)]
    + list(PHASE_COLOURS.values())
    + [(173, 216, 230), (26, 51, 230), (242, 166, 51), (48, 79, 247), (166, 41, 41)]
    + [RESTRAINT_RGB, HBOND_RGB, (60, 60, 60)]
)


def quantize_all(frames, colours):
    """One palette for the whole loop (no flicker), built from EVERY frame.

    Exact greys, text and phase-strip colours are reserved, so grey protein and
    labels cannot be pulled towards a tinted cluster colour when the palette is
    small. No dithering: dithering noise inflates GIF size.
    """
    n_free = max(8, colours - len(FIXED_COLOURS))
    thumbs = [f.resize((f.width // 2, f.height // 2)) for f in frames]
    strip = Image.new("RGB", (thumbs[0].width, thumbs[0].height * len(thumbs)))
    for i, t in enumerate(thumbs):
        strip.paste(t, (0, i * t.height))
    learnt = strip.quantize(colors=n_free, method=Image.Quantize.MEDIANCUT)
    pal = learnt.getpalette()[: 3 * n_free]
    for c in FIXED_COLOURS:
        pal.extend(c)
    pal_img = Image.new("P", (1, 1))
    pal_img.putpalette(pal + [0] * (768 - len(pal)))
    return [f.quantize(palette=pal_img, dither=Image.Dither.NONE) for f in frames]


def write_mp4(frames, path: Path, frame_ms: int, hold_ms: int) -> None:
    """Full-colour H.264 MP4 (no palette), same frames and labels as the GIF.

    The first and last frames are held by repeating them; nothing is interpolated.
    """
    import shutil
    import subprocess
    import tempfile

    if shutil.which("ffmpeg") is None:
        raise SystemExit("ffmpeg not found; install it (conda-forge ffmpeg)")
    hold = max(1, round(hold_ms / frame_ms))
    seq = [frames[0]] * hold + frames[1:-1] + [frames[-1]] * hold
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        for i, f in enumerate(seq):
            f.save(Path(tmp) / f"{i:05d}.png")
        subprocess.run(
            [
                "ffmpeg",
                "-y",
                "-loglevel",
                "error",
                "-framerate",
                f"{1000 / frame_ms:.4f}",
                "-i",
                str(Path(tmp) / "%05d.png"),
                "-vf",
                "pad=ceil(iw/2)*2:ceil(ih/2)*2",
                "-c:v",
                "libx264",
                "-pix_fmt",
                "yuv420p",
                "-crf",
                "18",
                str(path),
            ],
            check=True,
        )


def build(
    render_dir: Path,
    out: Path,
    width=720,
    frame_ms=110,
    hold_ms=1500,
    colours=128,
    crop=None,
    max_mb=5.0,
    allow_large=False,
    frames_per_window=None,
    png_dir="png",
    mp4=None,
    title=None,
    notes=(),
    restraint=True,
    pair=None,
) -> float:
    if pair is not None:
        right, crop_r, title_l, title_r, names = pair
        rows_l, rows_r = read_pair(render_dir, right, png_dir, frames_per_window)
        frames = []
        for rl, rr in zip(rows_l, rows_r, strict=True):
            img = pair_image(
                Image.open(render_dir / png_dir / rl["png"]),
                Image.open(right / png_dir / rr["png"]),
                width,
                crop,
                crop_r,
                title_l,
                title_r,
            )
            row = dict(rl)
            row["water_text"] = (
                f"waters in ligand site (this frame): {names[0]} {int(rl['site_waters'])}, "
                f"{names[1]} {int(rr['site_waters'])}"
            )
            frames.append(compose(img, row, width, None, None, notes, restraint))
        return _write(frames, out, colours, frame_ms, hold_ms, max_mb, allow_large, mp4)
    rows = read_manifest(render_dir, png_dir, frames_per_window)
    frames = [
        compose(
            Image.open(render_dir / png_dir / r["png"]), r, width, crop, title, notes, restraint
        )
        for r in rows
    ]
    return _write(frames, out, colours, frame_ms, hold_ms, max_mb, allow_large, mp4)


def _write(frames, out, colours, frame_ms, hold_ms, max_mb, allow_large, mp4):
    if mp4 is not None:
        write_mp4(frames, Path(mp4), frame_ms, hold_ms)
    if out is None:
        return 0.0
    q = quantize_all(frames, colours)
    durations = [frame_ms] * len(q)
    durations[0] = durations[-1] = hold_ms
    out.parent.mkdir(parents=True, exist_ok=True)
    q[0].save(
        out,
        save_all=True,
        append_images=q[1:],
        duration=durations,
        loop=0,
        optimize=True,
        disposal=1,
    )
    mb = out.stat().st_size / 1e6
    if mb > max_mb and not allow_large:
        out.unlink()
        raise SystemExit(
            f"GIF is {mb:.2f} MB > {max_mb} MB; try --colours 64, --width 640, "
            "a tighter --crop or --frames-per-window 2"
        )
    return mb


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("render_dir", type=Path)
    p.add_argument("--out", type=Path, default=Path("docs/img/decoupling.gif"))
    p.add_argument("--width", type=int, default=720)
    p.add_argument("--frame-ms", type=int, default=110)
    p.add_argument("--hold-ms", type=int, default=1500)
    p.add_argument("--colours", type=int, default=128)
    p.add_argument(
        "--crop",
        type=int,
        nargs=4,
        metavar=("L", "T", "R", "B"),
        default=None,
        help="crop box in rendered-PNG pixels, applied before resizing",
    )
    p.add_argument(
        "--frames-per-window",
        type=int,
        default=None,
        help="use only the last K rendered frames of each window (default: all)",
    )
    p.add_argument("--png-dir", default="png", help="subfolder of render_dir holding the PNGs")
    p.add_argument("--title", default=None, help="header line above the image")
    p.add_argument("--note", action="append", default=[], help="extra line under the legend")
    p.add_argument("--no-restraint", action="store_true", help="frames rendered without the line")
    p.add_argument("--right", type=Path, default=None, help="second render dir: side-by-side mode")
    p.add_argument("--right-crop", type=int, nargs=4, default=None, metavar=("L", "T", "R", "B"))
    p.add_argument("--left-title", default="", help="panel title (side-by-side mode)")
    p.add_argument("--right-title", default="", help="panel title (side-by-side mode)")
    p.add_argument(
        "--names", nargs=2, default=("left", "right"), help="short names for the water line"
    )
    p.add_argument("--mp4", type=Path, default=None, help="also write a full-colour MP4 here")
    p.add_argument("--no-gif", action="store_true", help="write only the MP4")
    p.add_argument("--max-mb", type=float, default=5.0)
    p.add_argument("--allow-large", action="store_true")
    a = p.parse_args(argv)
    mb = build(
        a.render_dir,
        None if a.no_gif else a.out,
        a.width,
        a.frame_ms,
        a.hold_ms,
        a.colours,
        tuple(a.crop) if a.crop else None,
        a.max_mb,
        a.allow_large,
        a.frames_per_window,
        a.png_dir,
        a.mp4,
        a.title,
        tuple(a.note),
        not a.no_restraint,
        None
        if a.right is None
        else (
            a.right,
            tuple(a.right_crop) if a.right_crop else None,
            a.left_title,
            a.right_title,
            a.names,
        ),
    )
    if not a.no_gif:
        print(f"wrote {a.out} ({mb:.2f} MB)")
    if a.mp4:
        print(f"wrote {a.mp4} ({a.mp4.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    sys.exit(main())
