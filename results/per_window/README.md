# Per-window MBAR numbers (for Figures 2 and 3)

Exported on the cluster with `analysis/export_per_window.py` (2026-12-21); every leg passed the
endpoint (0.005 kcal/mol) and overlap checks. Nothing here may be typed in by hand.

Two files per leg, named `<campaign>__<leg>`:

| stem | leg |
|---|---|
| `pilot__complex`, `pilot__ligand` | phenol pilot, T4L L99A/M102Q |
| `his_phenol__complex` | phenol, L99A/M102H, His102 = HIE (water leg = `pilot__ligand`, reused) |
| `bromo__T4_complex`, `bromo__T5i_complex`, `bromo__T5ii_complex` | 4-bromoimidazole complex legs |
| `bromo__T4_water`, `bromo__T5_water` | 4-bromoimidazole water legs |

* `<stem>.cumulative.csv`: `window,bonded,coul,vdw,dg_cum_kcal,sigma_kcal`. MBAR ΔG from
  window 0 to each window, kcal/mol at 298 K, coupled → decoupled; row 0 is 0. The last row
  equals the leg ΔG in the run report (the exporter refuses to write otherwise).
* `<stem>.overlap.csv`: the square MBAR overlap matrix, comma separated, rows sum to 1.

Note: with `couple-intramol = yes` the leg values are not hydration or solvation free energies
on their own; only water − complex + confine is physical.
