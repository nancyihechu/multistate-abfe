"""Hand-drawn animation of the 4-bromo / 5-bromo tautomer story (loops, ~25 s).

Run with ``make movie`` or::

    python -m analysis.animate_tautomer_switch --outdir results/figures [--gif] [--preview]

What it shows, in order: the empty T4L L99A/M102H pocket with His102 (HIE); 4-bromoimidazole
settles with its NH on His102 (-6.74); an ALCHEMICAL fade swaps which nitrogen carries the H
(nothing travels: this is the measurement path, not a reaction); the same pocket holds 5-bromo
(-3.83, both poses summed); in water ~29 of 30 molecules are 4-bromo; a balance weighs each
state by population AND binding strength; they combine to -6.72, next to experiment -4.78.

Science rules this file must keep:

* The two tautomers do not interconvert on the simulation timescale; they are separate states.
  The morph fades one H out and the other in. No proton ever moves between the nitrogens.
* The combination is a Boltzmann sum, not a plain population-weighted average. The weights
  drawn on the balance are p_i * exp(-dG_i / kT), computed below, not typed in.
* All numbers are kcal/mol at 298 K and are checked against the reported values at start-up.

Style follows hand-drawn marker doodles (white page, red rules, CPK-ish balls, no arrows).
Pure numpy + Pillow + ffmpeg; fonts are fetched once from the Google Fonts GitHub repo
(Permanent Marker, Apache-2.0; Patrick Hand, OFL) into ~/.cache, with a fallback font.
"""

from __future__ import annotations

import argparse
import math
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from analysis.units import KB_KCAL

# ----------------------------------------------------------------------------------------------
# Numbers (reported values; see docs/ bromo production report). Do not edit without a new run.
# ----------------------------------------------------------------------------------------------
T_K = 298.0
DG_4BROMO = -6.74  # 4-bromo tautomer, HIE pocket, kcal/mol
DG_5BROMO = -3.83  # 5-bromo tautomer, both poses Boltzmann-summed, kcal/mol
OFFSET_5_MINUS_4 = 1.98  # tautomer free energy in water, G(5-bromo) - G(4-bromo), kcal/mol
DG_ITC = -4.78  # Merski & Shoichet 2013, ITC, 25 C, pH 5.0

KT = KB_KCAL * T_K
P5 = math.exp(-OFFSET_5_MINUS_4 / KT) / (1.0 + math.exp(-OFFSET_5_MINUS_4 / KT))
P4 = 1.0 - P5
W4 = P4 * math.exp(-DG_4BROMO / KT)  # Boltzmann weight of each state in the bound ensemble
W5 = P5 * math.exp(-DG_5BROMO / KT)
DG_COMBINED = -KT * math.log(W4 + W5)
WEIGHT_RATIO = W4 / W5

assert f"{100 * P4:.1f}" == "96.6" and f"{100 * P5:.1f}" == "3.4", (P4, P5)
assert f"{DG_COMBINED:.2f}" == "-6.72", DG_COMBINED

# ----------------------------------------------------------------------------------------------
# Canvas, timing, palette
# ----------------------------------------------------------------------------------------------
W, H = 1280, 720  # output size
SS = 2  # supersampling factor for smooth marker edges
FPS = 24
STORY = 25.0  # storyboard length in 'story seconds' (all timings below)
SLOW = 1.6  # playback stretch: the movie runs STORY * SLOW = 40 s
DURATION = STORY * SLOW

PAPER = (255, 255, 255, 255)
INK = (22, 22, 22, 255)
RULE = (214, 92, 104, 255)  # red page rules
PINK = (208, 71, 90, 255)  # tautomer names
PURPLE = (118, 104, 196, 255)  # notes
GREEN = (30, 140, 100, 255)  # experiment
GREY = (150, 150, 150, 255)
PROTEIN = (222, 222, 222, 255)
PROTEIN_HATCH = (196, 196, 196, 255)
WATER = (150, 190, 235, 255)

ELEMENT = {  # fill, hatch, display radius in angstrom (exaggerated, doodle style)
    "C": ((32, 32, 32), (70, 70, 70), 0.74),
    "N": ((70, 118, 222), (45, 88, 180), 0.72),
    "H": ((252, 252, 252), (226, 226, 226), 0.46),
    # The N-H hydrogen is the ONLY thing that differs between the two tautomers, so it gets its
    # own colour everywhere: gold H opposite the Br = 4-bromo, gold H next to the Br = 5-bromo.
    "HN": ((250, 196, 40), (222, 160, 20), 0.50),
    "Br": ((158, 64, 34), (120, 44, 22), 0.98),
}

# His102 is also an imidazole ring. Drawn in the protein's muted greys so it can never be read as
# a second copy of the ligand (first-cut feedback: it was mistaken for 4-bromo staying behind).
PROT_EL = {
    "C": ((192, 192, 192), (172, 172, 172), 0.74),
    "N": ((200, 208, 226), (182, 190, 210), 0.72),
    "H": ((250, 250, 250), (228, 228, 228), 0.46),
}

FONT_URLS = {
    "marker": "https://raw.githubusercontent.com/google/fonts/main/apache/permanentmarker/"
    "PermanentMarker-Regular.ttf",
    "hand": "https://raw.githubusercontent.com/google/fonts/main/ofl/patrickhand/"
    "PatrickHand-Regular.ttf",
}


def _font_path(kind: str) -> str | None:
    cache = Path.home() / ".cache" / "multistate-abfe" / "fonts"
    path = cache / FONT_URLS[kind].rsplit("/", 1)[1]
    if not path.exists():
        try:
            cache.mkdir(parents=True, exist_ok=True)
            urllib.request.urlretrieve(FONT_URLS[kind], path)
        except OSError as exc:
            print(f"font download failed ({exc}); using fallback font", file=sys.stderr)
            return None
    return str(path)


_FONTS: dict[tuple[str, int], ImageFont.FreeTypeFont] = {}


def font(kind: str, size: int) -> ImageFont.FreeTypeFont:
    key = (kind, size)
    if key not in _FONTS:
        path = _font_path(kind)
        try:
            _FONTS[key] = ImageFont.truetype(path or "DejaVuSans.ttf", size * SS)
        except OSError:
            _FONTS[key] = ImageFont.load_default(size * SS)
    return _FONTS[key]


def clamp(x: float) -> float:
    return 0.0 if x < 0 else 1.0 if x > 1 else x


def ease(x: float) -> float:
    x = clamp(x)
    return x * x * (3 - 2 * x)


def seg(t: float, a: float, b: float) -> float:
    """Eased progress of t through [a, b]."""
    return ease((t - a) / (b - a))


def window(t: float, a: float, b: float, fade: float = 0.5) -> float:
    """1 inside [a, b], fading in/out over `fade` seconds at each end."""
    return min(seg(t, a, a + fade), 1.0 - seg(t, b - fade, b))


# ----------------------------------------------------------------------------------------------
# Hand-drawn primitives (coordinates in output pixels; scaled by SS internally)
# ----------------------------------------------------------------------------------------------
def _rng(*keys: int) -> np.random.Generator:
    return np.random.default_rng(abs(hash(keys)) % (2**32))


def wobble_ring(cx, cy, r, seed, boil, amp=0.035, n=48):
    """Closed, slightly irregular circle: a marker-drawn ball. Changes a little with `boil`."""
    g = _rng(seed, boil)
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    k = np.arange(2, 5)
    ph = g.uniform(0, 2 * np.pi, k.size)
    a = g.uniform(0.3, 1.0, k.size) * amp
    rr = r * (1 + (a[:, None] * np.sin(k[:, None] * th + ph[:, None])).sum(0))
    return [
        ((cx + x) * SS, (cy + y) * SS)
        for x, y in zip(rr * np.cos(th), rr * np.sin(th), strict=True)
    ]


def wobble_path(pts, seed, boil, amp=1.2, step=10.0):
    """Polyline through `pts` with small sideways jitter, like a felt-tip line."""
    g = _rng(seed, boil)
    out = []
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:], strict=True):
        L = math.hypot(x1 - x0, y1 - y0)
        n = max(2, int(L / step))
        nx, ny = (-(y1 - y0) / (L or 1), (x1 - x0) / (L or 1))
        for i in range(n):
            s = i / n
            j = g.normal(0, amp) if 0 < i else 0.0
            out.append(((x0 + s * (x1 - x0) + j * nx) * SS, (y0 + s * (y1 - y0) + j * ny) * SS))
    out.append((pts[-1][0] * SS, pts[-1][1] * SS))
    return out


def marker_line(img, pts, color, width, seed, boil, alpha=1.0, amp=1.2):
    if alpha <= 0.01:
        return
    layer = Image.new("RGBA", img.size, (0, 0, 0, 0)) if alpha < 1 else img
    d = ImageDraw.Draw(layer)
    path = wobble_path(pts, seed, boil, amp)
    d.line(path, fill=color, width=int(width * SS), joint="curve")
    if alpha < 1:
        _fade_into(img, layer, alpha)


def _fade_into(base: Image.Image, layer: Image.Image, alpha: float, dest=(0, 0)):
    if alpha >= 0.999:
        base.alpha_composite(layer, dest)
        return
    a = layer.getchannel("A").point(lambda v: int(v * alpha))
    layer = layer.copy()
    layer.putalpha(a)
    base.alpha_composite(layer, dest)


def marker_ball(img, cx, cy, r, fill, hatch, seed, boil, alpha=1.0, outline=True):
    """Filled ball with diagonal marker hatching and a thin ink outline."""
    if alpha <= 0.01 or r <= 0:
        return
    pad = 6
    size = int((2 * r + 2 * pad) * SS)
    ox, oy = cx - r - pad, cy - r - pad
    poly = [(x - ox * SS, y - oy * SS) for x, y in wobble_ring(cx, cy, r, seed, boil)]
    mask = Image.new("L", (size, size), 0)
    ImageDraw.Draw(mask).polygon(poly, fill=255)
    patch = Image.new("RGBA", (size, size), fill + (255,))
    d = ImageDraw.Draw(patch)
    g = _rng(seed, boil, 7)
    sp = 5 * SS
    for i in range(-size, size, sp):
        j = g.normal(0, 0.8 * SS)
        d.line([(i + j, size), (i + size + j, 0)], fill=hatch + (255,), width=max(1, SS))
    patch.putalpha(mask)
    if outline:
        ImageDraw.Draw(patch).line(poly + [poly[0]], fill=INK, width=int(1.6 * SS), joint="curve")
    _fade_into(img, patch, alpha, (int(ox * SS), int(oy * SS)))


def hand_text(img, x, y, text, kind, size, color, alpha=1.0, reveal=1.0, anchor="la", tilt=0.0):
    """Handwritten label; `reveal` uncovers it left-to-right like it is being written."""
    if alpha <= 0.01 or reveal <= 0.0:
        return
    f = font(kind, size)
    lines = text.split("\n")
    lh = int(size * 1.15 * SS)
    widths = [int(f.getlength(s)) + 4 * SS for s in lines]
    tw, th = max(widths), lh * len(lines) + 6 * SS
    patch = Image.new("RGBA", (tw, th), (0, 0, 0, 0))
    d = ImageDraw.Draw(patch)
    for i, s in enumerate(lines):
        off = (tw - widths[i]) // 2 if anchor[0] == "m" else 0
        d.text((off, i * lh), s, font=f, fill=color)
    if reveal < 1:
        cut = int(tw * clamp(reveal))
        a = patch.getchannel("A")
        a.paste(0, (cut, 0, tw, th))
        patch.putalpha(a)
    if tilt:
        patch = patch.rotate(tilt, resample=Image.BICUBIC, expand=True)
    px = x * SS - {"m": patch.width // 2, "r": patch.width}.get(anchor[0], 0)
    py = y * SS - (patch.height // 2 if anchor[1] == "m" else 0)
    _fade_into(img, patch, alpha, (int(px), int(py)))


# ----------------------------------------------------------------------------------------------
# Molecules (2D, angstrom) -- imidazole ring is a regular pentagon, bond 1.36 A
# ----------------------------------------------------------------------------------------------
RING_R = 1.36 / (2 * math.sin(math.pi / 5))


def imidazole(rot_deg: float):
    """Ring positions for 4-bromoimidazole; vertex 0 = N1 at angle rot.

    Order around the ring: N1, C2, N3, C4, C5. Br sits on C4 for the whole movie. With H on N1
    the molecule is 4-bromo (Br next to the bare N); with H on N3 it is 5-bromo (Br next to NH).
    """
    names = ["N1", "C2", "N3", "C4", "C5"]
    out = {}
    for i, nm in enumerate(names):
        a = math.radians(rot_deg + 72 * i)
        out[nm] = (RING_R * math.cos(a), RING_R * math.sin(a), a)
    sub = {}
    for nm, (x, y, a) in out.items():
        u = (math.cos(a), math.sin(a))
        L = {"N1": 1.01, "N3": 1.01, "C2": 1.08, "C5": 1.08, "C4": 1.87}[nm]
        key = {"N1": "H1", "N3": "H3", "C2": "H2", "C5": "H5", "C4": "Br"}[nm]
        sub[key] = (x + L * u[0], y + L * u[1])
    return {k: v[:2] for k, v in out.items()}, sub


def draw_ligand(img, cx, cy, scale, rot, seed, boil, alpha=1.0, h1=1.0, h3=0.0):
    """Ball drawing of the ligand. h1/h3 = opacity of the H on N1 / N3 (alchemical fade)."""
    ring, sub = imidazole(rot)

    def P(xy):
        return cx + xy[0] * scale, cy + xy[1] * scale

    def ball(el, xy, s, a):
        fill, hatch, r = ELEMENT[el]
        x, y = P(xy)
        marker_ball(img, x, y, r * scale, fill, hatch, seed + s, boil, alpha * a)

    ball("Br", sub["Br"], 11, 1.0)
    ball("H", sub["H2"], 12, 1.0)
    ball("H", sub["H5"], 13, 1.0)
    ball("HN", sub["H1"], 14, h1)
    ball("HN", sub["H3"], 15, h3)
    for i, nm in enumerate(["C4", "C5", "C2", "N3", "N1"]):
        ball(nm[0], ring[nm], 20 + i, 1.0)
    return P(sub["H1"]), P(ring["N1"])


# ----------------------------------------------------------------------------------------------
# Scene geometry
# ----------------------------------------------------------------------------------------------
POCKET_C = (390.0, 400.0)
SCALE = 30.0  # px per angstrom in the pocket scene
LIG = (POCKET_C[0] - 45, POCKET_C[1] + 5)
LIG_ROT = 0.0  # N1 points right, at His102


def cavity_radius(th):
    base = 1 + 0.08 * np.sin(3 * th + 0.7) + 0.05 * np.sin(5 * th + 2.1)
    channel = np.exp(-(((th + np.pi / 2 + 0.15) / 0.30) ** 2))  # opening at the top
    return base, channel


def pocket_polys(boil):
    th = np.linspace(-np.pi, np.pi, 160, endpoint=False)
    g = _rng(501, boil)
    jit = 1 + g.normal(0, 0.004, th.size)
    base, ch = cavity_radius(th)
    cav_rx, cav_ry = 190.0 * base * jit, 118.0 * base * jit
    cav = np.c_[cav_rx * np.cos(th), cav_ry * np.sin(th)]
    cav[:, 1] -= ch * 125  # channel to the surface
    cav[:, 0] *= 1 - 0.45 * ch
    out_r = 1 + 0.06 * np.sin(4 * th + 1.3) + 0.04 * np.sin(7 * th)
    outer = np.c_[305 * out_r * jit * np.cos(th), 220 * out_r * jit * np.sin(th) + 15]
    cx, cy = POCKET_C
    to = lambda a: [((x + cx) * SS, (y + cy) * SS) for x, y in a]  # noqa: E731
    return to(outer), to(cav)


# His102 (HIE): ND1 (no H) faces the ligand NH; H on NE2 points away (towards Met106).
HIS_ROT = 180.0  # vertex 0 = ND1, pointing left


def his_geometry():
    h1_ang = imidazole(LIG_ROT)[1]["H1"]
    hx = LIG[0] + h1_ang[0] * SCALE
    ndx = hx + 1.9 * SCALE  # H...N 1.9 A
    hc = (ndx + RING_R * SCALE, LIG[1])
    names = ["ND1", "CE1", "NE2", "CD2", "CG"]  # around the ring from ND1
    atoms = {}
    for i, nm in enumerate(names):
        a = math.radians(HIS_ROT + 72 * i)
        atoms[nm] = (hc[0] + RING_R * SCALE * math.cos(a), hc[1] + RING_R * SCALE * math.sin(a), a)
    return hc, atoms


def draw_his(img, boil, alpha=1.0):
    hc, at = his_geometry()
    # Side-chain stalk from CG down into the protein wall (CB, then CA in the wall).
    cgx, cgy, a = at["CG"]
    u = (math.cos(a), math.sin(a))
    cb = (cgx + 1.5 * SCALE * u[0], cgy + 1.5 * SCALE * u[1])
    ca = (cb[0] + 1.6 * SCALE * 0.2, cb[1] + 1.6 * SCALE * 0.98)
    marker_line(img, [(cgx, cgy), cb, ca, (ca[0] + 15, ca[1] + 40)], INK, 9, 601, boil, alpha)
    marker_ball(img, *cb, PROT_EL["C"][2] * SCALE * 0.9, *PROT_EL["C"][:2], 602, boil, alpha)
    for nm in ("CE1", "CD2", "NE2"):
        x, y, a = at[nm]
        L = 1.01 if nm == "NE2" else 1.08
        marker_ball(
            img,
            x + L * SCALE * math.cos(a),
            y + L * SCALE * math.sin(a),
            PROT_EL["H"][2] * SCALE,
            *PROT_EL["H"][:2],
            610 + len(nm),
            boil,
            alpha,
        )
    for i, nm in enumerate(["CD2", "CG", "CE1", "NE2", "ND1"]):
        x, y, _ = at[nm]
        el = nm[0]
        marker_ball(img, x, y, PROT_EL[el][2] * SCALE, *PROT_EL[el][:2], 620 + i, boil, alpha)
    return at["ND1"][:2]


# ----------------------------------------------------------------------------------------------
# Scenes. Each draws onto a transparent RGBA layer; render() cross-fades them on the page.
# ----------------------------------------------------------------------------------------------
def page(boil):
    img = Image.new("RGBA", (W * SS, H * SS), PAPER)
    marker_line(img, [(30, 22), (W - 30, 22)], RULE, 7, 1, boil, amp=0.6)
    marker_line(img, [(30, H - 20), (W - 30, H - 20)], RULE, 7, 2, boil, amp=0.6)
    hand_text(img, 40, 34, "ONE LIGAND, TWO TAUTOMERS", "marker", 40, INK, tilt=0.4)
    hand_text(
        img, 44, 84, "4-bromoimidazole in T4 lysozyme L99A/M102H", "hand", 24, PURPLE, tilt=0.4
    )
    hand_text(
        img,
        40,
        H - 58,
        "MULTISTATE ABFE   ·   kcal/mol, 298 K   ·   His102 fixed as HIE   ·   1 replicate",
        "hand",
        22,
        GREY,
    )
    return img


def pocket_background(boil):
    img = Image.new("RGBA", (W * SS, H * SS), (0, 0, 0, 0))
    outer, cav = pocket_polys(boil)
    mask = Image.new("L", img.size, 0)
    md = ImageDraw.Draw(mask)
    md.polygon(outer, fill=255)
    md.polygon(cav, fill=0)
    fillimg = Image.new("RGBA", img.size, PROTEIN)
    d = ImageDraw.Draw(fillimg)
    g = _rng(77, boil)
    for i in range(-H * SS, W * SS, 9 * SS):
        j = g.normal(0, 1.2 * SS)
        d.line([(i + j, H * SS), (i + H * SS + j, 0)], fill=PROTEIN_HATCH, width=2 * SS)
    fillimg.putalpha(mask)
    img.alpha_composite(fillimg)
    d = ImageDraw.Draw(img)
    d.line(outer + [outer[0]], fill=INK, width=3 * SS, joint="curve")
    d.line(cav + [cav[0]], fill=INK, width=4 * SS, joint="curve")
    hand_text(img, 300, 572, "T4 LYSOZYME", "marker", 20, (120, 120, 120, 255), tilt=-1)
    nd1 = draw_his(img, boil)
    hand_text(
        img,
        nd1[0] + 95,
        nd1[1] + 70,
        "HIS102\n(protein)",
        "marker",
        22,
        (110, 110, 110, 255),
        tilt=-2,
    )
    return img


def scene_pocket(t, boil, bg):
    img = bg[boil].copy()
    # ligand entry: drifts down the channel and settles
    enter = seg(t, 1.0, 3.0)
    y0 = LIG[1] - 250
    lx = LIG[0] + 18 * math.sin(3.2 * (1 - enter)) * (1 - enter)
    ly = y0 + (LIG[1] - y0) * enter
    rot = LIG_ROT + 70 * (1 - enter) ** 2
    present = seg(t, 1.0, 1.4)
    if present <= 0:
        return img
    ghost = 1 - 0.4 * seg(t, 5.5, 6.2) + 0.4 * seg(t, 8.4, 9.0)
    swap = seg(t, 6.4, 8.4)
    shimmer = 0.08 * math.sin(2 * math.pi * 2.0 * t) if 5.5 < t < 9.0 else 0.0
    h1 = 1 - swap
    h3 = swap
    # dashed H-bond NH...ND1, only while the H on N1 is there and the ligand is settled
    hb = seg(t, 2.9, 3.3) * h1 * (ghost**2)
    if hb > 0.01:
        hx = LIG[0] + imidazole(LIG_ROT)[1]["H1"][0] * SCALE
        ndx = his_geometry()[1]["ND1"][0]
        n = 5
        for k in range(n):
            a = hx + 14 + (ndx - hx - 36) * k / n
            b = a + (ndx - hx - 36) / n * 0.55
            marker_line(img, [(a, LIG[1]), (b, LIG[1])], PURPLE, 3, 900 + k, 0, hb, amp=0.3)
    # one dashed pink outline around the single molecule while it is "ghostly": it is one
    # molecule changing, not a second one arriving
    halo = window(t, 5.6, 9.0, 0.5)
    if halo > 0.01:
        ring = wobble_ring(LIG[0] + 2, LIG[1], 3.3 * SCALE, 950, boil, amp=0.05, n=60)
        hl = Image.new("RGBA", img.size, (0, 0, 0, 0))
        hd = ImageDraw.Draw(hl)
        for k in range(0, 60, 2):
            hd.line([ring[k], ring[k + 1]], fill=PINK, width=3 * SS)
        _fade_into(img, hl, halo)
    draw_ligand(img, lx, ly, SCALE, rot, 100, boil, alpha=present * (ghost + shimmer), h1=h1, h3=h3)

    # labels on the right
    X = 790
    a4 = 1 - seg(t, 8.0, 8.6)
    hand_text(img, X, 190, "4-BROMO", "marker", 46, PINK, a4, seg(t, 2.6, 3.2), tilt=1)
    hand_text(img, X, 255, f"{DG_4BROMO:.2f}", "marker", 96, INK, a4, seg(t, 3.0, 3.8), tilt=1)
    hand_text(img, X + 285, 305, "kcal/mol", "hand", 26, GREY, a4 * seg(t, 3.6, 4.0))
    hand_text(
        img,
        X,
        395,
        "its N-H (gold H) points at His102",
        "hand",
        28,
        PURPLE,
        a4,
        seg(t, 3.8, 4.6),
        tilt=0.5,
    )
    note = window(t, 5.6, 9.3, 0.4)
    hand_text(
        img,
        X - 10,
        440,
        "not a real reaction -\nthis is how we measure\nthe difference",
        "hand",
        34,
        PURPLE,
        note,
        seg(t, 5.6, 6.6),
        tilt=-1.2,
    )
    hand_text(img, X, 190, "5-BROMO", "marker", 46, PINK, 1, seg(t, 8.8, 9.4), tilt=1)
    hand_text(img, X, 255, f"{DG_5BROMO:.2f}", "marker", 96, INK, 1, seg(t, 9.2, 10.0), tilt=1)
    hand_text(img, X + 285, 305, "kcal/mol", "hand", 26, GREY, seg(t, 9.8, 10.2))
    hand_text(img, X, 395, "(two poses, summed)", "hand", 26, GREY, 1, seg(t, 9.6, 10.2))
    hand_text(
        img, X - 10, 460, "THE POCKET\nNEVER CHANGED", "marker", 34, PURPLE, 1, seg(t, 10.1, 10.9)
    )
    return img


def scene_water(t, boil):
    img = Image.new("RGBA", (W * SS, H * SS), (0, 0, 0, 0))
    for k in range(9):  # doodled waves
        y = 150 + 56 * k
        pts = [(60 + 20 * i, y + 6 * math.sin(i * 0.9 + k + 0.6 * t)) for i in range(60)]
        marker_line(img, pts, WATER, 3, 300 + k, boil, 0.7, amp=0.5)
    g = np.random.default_rng(11)
    n = 30  # 29 + 1 -> 96.7%; the labels give the computed 96.6 / 3.4
    cols = 10
    special = 26  # bottom row, right above its own label
    tt = t - 12.0
    for i in range(n):
        r, c = divmod(i, cols)
        x = 110 + c * 108 + g.uniform(-18, 18) + 10 * math.sin(0.7 * tt + i)
        y = 200 + r * 120 + g.uniform(-15, 15) + 8 * math.cos(0.6 * tt + 1.7 * i)
        rot = g.uniform(0, 360) + 25 * tt * g.choice([-1, 1])
        is5 = i == special
        draw_ligand(
            img,
            x,
            y,
            13.0,
            rot,
            1000 + 40 * i,
            boil,
            1.0,
            h1=0.0 if is5 else 1.0,
            h3=1.0 if is5 else 0.0,
        )
        if is5:
            # findable: a pulsing pink circle and a handwritten tag on the single 5-bromo
            pulse = 1 + 0.12 * math.sin(2 * math.pi * 1.2 * tt)
            ring = wobble_ring(x, y, 50 * pulse, 77, boil, amp=0.06)
            ImageDraw.Draw(img).line(ring + [ring[0]], fill=PINK, width=5 * SS, joint="curve")
            spot = (x, y)
    bx, by = spot[0] - 52, spot[1] + 56
    ImageDraw.Draw(img).rounded_rectangle(
        [(bx - 6) * SS, (by - 4) * SS, (bx + 112) * SS, (by + 56) * SS],
        radius=10 * SS,
        fill=(255, 255, 255, 235),
    )
    hand_text(
        img,
        bx,
        by,
        "5-BROMO\nis this one",
        "marker",
        22,
        PINK,
        1,
        seg(t, 13.0, 13.6),
        anchor="la",
        tilt=3,
    )
    hand_text(img, 70, 120, "IN WATER, NO POCKET:", "marker", 30, INK, 1, seg(t, 12.9, 13.6))
    hand_text(
        img,
        430,
        122,
        "the molecules pick their own tautomer",
        "hand",
        28,
        PURPLE,
        1,
        seg(t, 13.4, 14.2),
    )
    hand_text(
        img,
        110,
        560,
        f"4-BROMO  {100 * P4:.1f}%",
        "marker",
        40,
        PINK,
        1,
        seg(t, 13.8, 14.5),
        tilt=1,
    )
    hand_text(
        img,
        700,
        560,
        f"5-BROMO  {100 * P5:.1f}%",
        "marker",
        40,
        PINK,
        1,
        seg(t, 14.2, 14.9),
        tilt=1,
    )
    hand_text(
        img,
        700,
        612,
        "(the circled one: 1 in 30. gold H next to the Br)",
        "hand",
        24,
        GREY,
        1,
        seg(t, 14.6, 15.1),
    )
    return img


BAL_APEX = (640.0, 330.0)
BAL_HALF = 300.0
BIG_R = 70.0


def balance_geometry(theta):
    ax, ay = BAL_APEX
    left = (ax - BAL_HALF * math.cos(theta), ay + BAL_HALF * math.sin(theta))
    right = (ax + BAL_HALF * math.cos(theta), ay - BAL_HALF * math.sin(theta))
    return left, right


def scene_balance(t, boil, blob_alpha=1.0, frame_alpha=1.0):
    img = Image.new("RGBA", (W * SS, H * SS), (0, 0, 0, 0))
    tip = seg(t, 16.8, 18.0)
    theta = math.radians(13.0) * (
        tip + 0.12 * math.sin(6 * (t - 18.0)) * math.exp(-3 * max(0, t - 18.0)) * (t > 18.0)
    )
    ax, ay = BAL_APEX
    fa = frame_alpha
    marker_line(
        img, [(ax, ay), (ax - 60, ay + 230), (ax + 60, ay + 230), (ax, ay)], INK, 5, 401, boil, fa
    )
    marker_line(img, [(ax - 110, ay + 232), (ax + 110, ay + 232)], INK, 5, 402, boil, fa)
    left, right = balance_geometry(theta)
    marker_line(img, [left, right], INK, 7, 403, boil, fa, amp=0.5)
    pans = []
    for k, (ex, ey) in enumerate((left, right)):
        py = ey + 120
        marker_line(img, [(ex, ey), (ex - 80, py)], INK, 3, 410 + k, boil, fa)
        marker_line(img, [(ex, ey), (ex + 80, py)], INK, 3, 412 + k, boil, fa)
        bowl = [(ex - 90 + 180 * s, py + 30 * math.sin(math.pi * s)) for s in np.linspace(0, 1, 18)]
        marker_line(img, bowl + [(ex - 90, py)], INK, 5, 414 + k, boil, fa)
        pans.append((ex, py))
    (lx, ly), (rx, ry) = pans
    big = (lx, ly - BIG_R + 8)
    small_r = max(1.6, BIG_R / math.sqrt(WEIGHT_RATIO))
    marker_ball(img, *big, BIG_R, PINK[:3], (180, 50, 70), 430, boil, blob_alpha)
    marker_ball(
        img, rx, ry - small_r, small_r, PINK[:3], (180, 50, 70), 431, boil, fa, outline=False
    )
    hand_text(img, lx, ly + 52, "4-BROMO", "marker", 30, PINK, fa, seg(t, 16.6, 17.1), anchor="ma")
    hand_text(img, rx, ry + 52, "5-BROMO", "marker", 30, PINK, fa, seg(t, 16.8, 17.3), anchor="ma")
    if t > 18.0:
        loop = wobble_ring(rx, ry - small_r, 14, 432, boil, amp=0.08)
        _ring = Image.new("RGBA", img.size, (0, 0, 0, 0))
        ImageDraw.Draw(_ring).line(loop + [loop[0]], fill=PINK, width=2 * SS, joint="curve")
        _fade_into(img, _ring, fa * seg(t, 18.0, 18.4))
    hand_text(img, rx + 20, ry - 40, "(that speck)", "hand", 22, GREY, fa * seg(t, 18.0, 18.4))
    hand_text(img, 70, 120, "EACH STATE COUNTS BY", "marker", 30, INK, fa, seg(t, 16.3, 16.9))
    hand_text(
        img,
        440,
        122,
        "how common it is  ×  how tightly it binds",
        "hand",
        30,
        PURPLE,
        fa,
        seg(t, 16.6, 17.4),
    )
    hand_text(
        img,
        70,
        168,
        "(a Boltzmann sum, not a plain average)",
        "hand",
        24,
        GREY,
        fa,
        seg(t, 17.2, 17.8),
    )
    ratio = int(round(WEIGHT_RATIO, -2))
    hand_text(
        img,
        70,
        200,
        f"4-bromo outweighs 5-bromo about {ratio:,} : 1",
        "hand",
        30,
        PURPLE,
        fa,
        seg(t, 18.0, 18.8),
    )
    return img, big


AX_Y = 430.0
AX_X0, AX_X1 = 160.0, 1120.0
AX_LO, AX_HI = -8.0, -3.0


def ax_x(v):
    return AX_X0 + (v - AX_LO) / (AX_HI - AX_LO) * (AX_X1 - AX_X0)


def scene_axis(t, boil, blob_from):
    img = Image.new("RGBA", (W * SS, H * SS), (0, 0, 0, 0))
    draw_in = seg(t, 18.9, 19.5)
    marker_line(
        img,
        [(AX_X0, AX_Y), (AX_X0 + (AX_X1 - AX_X0) * max(draw_in, 0.02), AX_Y)],
        INK,
        4,
        501,
        boil,
    )
    for v in range(-8, -2):
        a = seg(t, 18.9 + 0.08 * (v + 8), 19.3 + 0.08 * (v + 8))
        x = ax_x(v)
        marker_line(img, [(x, AX_Y - 10), (x, AX_Y + 10)], INK, 3, 510 + v, boil, a)
        hand_text(img, x, AX_Y + 18, f"{v}", "hand", 26, GREY, a, anchor="ma")
    hand_text(
        img,
        AX_X1 - 40,
        AX_Y + 56,
        "kcal/mol  (more negative = binds tighter)",
        "hand",
        22,
        GREY,
        draw_in,
        anchor="ma",
    )
    # faint ghost of the 4-bromo-only value
    gx = ax_x(DG_4BROMO)
    ga = 0.35 * seg(t, 19.0, 19.5)
    marker_ball(img, gx, AX_Y, 16, (200, 200, 200), (180, 180, 180), 520, boil, ga)
    hand_text(
        img,
        gx - 20,
        AX_Y - 62,
        f"ghost: 4-bromo alone {DG_4BROMO:.2f}",
        "hand",
        24,
        GREY,
        ga * 2.4,
        anchor="ra",
    )
    # the big blob flies from the balance pan and shrinks onto the axis
    m = seg(t, 19.2, 20.3)
    tx = ax_x(DG_COMBINED)
    bx = blob_from[0] + (tx - blob_from[0]) * m
    by = blob_from[1] + (AX_Y - blob_from[1]) * m - 120 * math.sin(math.pi * m)
    br = BIG_R + (16 - BIG_R) * m
    marker_ball(img, bx, by, br, PINK[:3], (180, 50, 70), 430, boil)
    hand_text(
        img,
        tx,
        AX_Y - 190,
        f"{DG_COMBINED:.2f}",
        "marker",
        64,
        INK,
        1,
        seg(t, 20.0, 20.6),
        anchor="ma",
        tilt=1,
    )
    hand_text(
        img, tx, AX_Y - 120, "COMBINED", "marker", 26, PINK, 1, seg(t, 20.2, 20.7), anchor="ma"
    )
    # experiment
    ex = ax_x(DG_ITC)
    ea = seg(t, 20.8, 21.3)
    star = [
        (
            ex + (20 if k % 2 == 0 else 8) * math.cos(math.pi / 2 + k * math.pi / 5),
            AX_Y - (20 if k % 2 == 0 else 8) * math.sin(math.pi / 2 + k * math.pi / 5),
        )
        for k in range(11)
    ]
    marker_line(img, star, GREEN, 4, 530, boil, ea, amp=0.4)
    hand_text(
        img,
        ex,
        AX_Y - 190,
        f"{DG_ITC:.2f}",
        "marker",
        64,
        GREEN,
        1,
        seg(t, 21.0, 21.6),
        anchor="ma",
        tilt=-1,
    )
    hand_text(
        img,
        ex,
        AX_Y - 120,
        "EXPERIMENT (ITC)",
        "marker",
        26,
        GREEN,
        1,
        seg(t, 21.2, 21.7),
        anchor="ma",
    )
    # the gap: a bracket below the axis, no arrows
    ga2 = seg(t, 21.7, 22.2)
    yb = AX_Y + 95
    marker_line(
        img, [(tx, yb - 16), (tx, yb), (ex, yb), (ex, yb - 16)], VERMILION_INK, 4, 540, boil, ga2
    )
    hand_text(
        img,
        (tx + ex) / 2,
        yb + 14,
        f"we overbind by about {abs(DG_COMBINED - DG_ITC):.1f} kcal/mol",
        "marker",
        30,
        VERMILION_INK,
        1,
        seg(t, 21.9, 22.7),
        anchor="ma",
    )
    hand_text(
        img,
        (tx + ex) / 2,
        yb + 62,
        "(one replicate; realistic error ±0.3-0.5)",
        "hand",
        22,
        GREY,
        seg(t, 22.5, 23.0),
        anchor="ma",
    )
    return img


VERMILION_INK = (200, 80, 30, 255)


# ----------------------------------------------------------------------------------------------
# Timeline
# ----------------------------------------------------------------------------------------------
class Renderer:
    def __init__(self):
        self.pages = [page(b) for b in range(3)]
        self.pocket_bg = [pocket_background(b) for b in range(3)]

    def frame(self, t: float) -> Image.Image:
        boil = int(t * SLOW * FPS) // 3 % 3  # redraw the "ink" every 3 frames, like hand animation
        img = self.pages[boil].copy()
        # scenes dip through the blank page rather than cross-dissolving two busy drawings
        a_pocket = 1 - seg(t, 12.0, 12.45)
        a_water = window(t, 12.45, 16.0, 0.45)
        a_bal = window(t, 16.0, 19.3, 0.4)
        a_axis = window(t, 18.9, 24.45, 0.45)
        a_loop = seg(t, 24.45, 25.0)  # empty pocket returns: identical to t = 0
        if a_pocket > 0:
            _fade_into(img, scene_pocket(t, boil, self.pocket_bg), a_pocket)
        if a_water > 0:
            _fade_into(img, scene_water(t, boil), a_water)
        blob_from = None
        if a_bal > 0 or 18.9 <= t:
            in_flight = t >= 19.2
            bal, blob_from = scene_balance(
                t, boil, blob_alpha=0.0 if in_flight else 1.0, frame_alpha=1.0
            )
            if a_bal > 0:
                _fade_into(img, bal, a_bal)
        if a_axis > 0:
            _fade_into(img, scene_axis(t, boil, blob_from), a_axis)
        if a_loop > 0:
            _fade_into(img, scene_pocket(0.0, boil, self.pocket_bg), a_loop)
        return img.convert("RGB").reduce(SS)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--gif", action="store_true", help="also write a 640 px, 12 fps GIF")
    ap.add_argument(
        "--preview",
        nargs="*",
        type=float,
        metavar="T",
        help="only write PNG stills at these times (s) for checking",
    )
    args = ap.parse_args(argv)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    print(f"p4={P4:.4f} p5={P5:.4f} combined={DG_COMBINED:.3f} weight ratio={WEIGHT_RATIO:.0f}")
    r = Renderer()
    if args.preview is not None:
        for t in args.preview or [0, 3, 5, 7.4, 11, 14, 18, 20.5, 23]:
            r.frame(t).save(out / f"tautomer_switch_t{t:05.1f}.png")
        return 0
    if not shutil.which("ffmpeg"):
        sys.exit("ffmpeg not found on PATH")
    mp4 = out / "tautomer_switch.mp4"
    n = int(DURATION * FPS)
    cmd = [
        "ffmpeg",
        "-y",
        "-loglevel",
        "error",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgb24",
        "-s",
        f"{W}x{H}",
        "-r",
        str(FPS),
        "-i",
        "-",
        "-c:v",
        "libx264",
        "-pix_fmt",
        "yuv420p",
        "-crf",
        "22",
        "-preset",
        "medium",
        "-movflags",
        "+faststart",
        str(mp4),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    for i in range(n):
        proc.stdin.write(r.frame(i / FPS / SLOW).tobytes())
        if i % FPS == 0:
            print(f"  {i / FPS:4.0f} s", end="\r", flush=True)
    proc.stdin.close()
    proc.wait()
    print(f"wrote {mp4}")
    if args.gif:
        gif = out / "tautomer_switch.gif"
        vf = "fps=12,scale=640:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=64[p];[b][p]paletteuse=dither=bayer:bayer_scale=4"
        subprocess.run(
            [
                "ffmpeg",
                "-y",
                "-loglevel",
                "error",
                "-i",
                str(mp4),
                "-vf",
                vf,
                "-loop",
                "0",
                str(gif),
            ],
            check=True,
        )
        print(f"wrote {gif}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
