#!/usr/bin/env python3
"""Expand the lambda schedules into one set of mdp files per window, per leg.

The lambda vectors come from ``config/lambda_schedules.yaml`` and the
temperature from ``config/states.yaml``. Neither is duplicated here: if you want
a different schedule, edit the config and re-run this, so that the config stays
the single source of truth and the changelog in it stays meaningful.

Layout written (matching the SLURM template in docs/PROTOCOL.md section 10,
which does ``cd lambda.NN`` and reads ``../mdp/STAGE.NN.mdp``)::

    <outdir>/<leg>/mdp/em.00.mdp   nvt.00.mdp   npt.00.mdp   prod.00.mdp
                   /mdp/em.01.mdp   ...
                   /lambda.00/      (empty, the run script fills it)
                   /lambda.01/
                   ...

Four stages per window, because **every lambda state is a different
Hamiltonian**: you cannot minimise once and reuse it. All four carry the same
free-energy block and the same ``init-lambda-state``; they differ only in
integrator, length and restraints.

Usage
-----
    python setup/05_write_windows.py --outdir /path/to/abfe-pilot/03_windows \
        --ligand-moltype LIG --legs complex ligand
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from analysis.config import load_lambda_schedules  # noqa: E402

# ---------------------------------------------------------------------------
# Settings that are protocol, not taste. Every one of these is in
# docs/PROTOCOL.md sections 5 and 7; the comment says which and why.
# ---------------------------------------------------------------------------

#: Production length. PROTOCOL.md section 7, [DECIDED]: 6 ns at dt = 2 fs.
PROD_NSTEPS = 3_000_000
#: NVT 100 ps, NPT 1 ns (PROTOCOL.md section 7).
NVT_NSTEPS = 50_000
NPT_NSTEPS = 500_000
DT_PS = 0.002

#: EM: steepest descent until max force < 1000 kJ/mol/nm (PROTOCOL.md section 7).
EM_EMTOL = 1000.0
EM_NSTEPS = 50_000


def nonbonded_block() -> str:
    """PME + 1.2 nm cutoffs + potential-shift + DispCorr.

    PROTOCOL.md section 7, [DECIDED 2026-12-15]. ``vdw-modifier =
    potential-shift`` replaces the ``potential-switch`` carried over from the
    earlier protocol. ff14SB/TIP3P were fitted with a plain cutoff; shift is
    GROMACS' default and the closer match to that, whereas potential-switch
    additionally modifies the potential inside ``rvdw-switch``. There is no
    ``rvdw-switch`` line because shift does not use one.
    """
    return """\
; Neighbour searching and short-range non-bonded
cutoff-scheme            = verlet
nstlist                  = 100          ; verlet buffer makes this a performance knob only
pbc                      = xyz
verlet-buffer-tolerance  = 0.005
; Electrostatics
coulombtype              = PME
rcoulomb                 = 1.2
pme-order                = 4
fourierspacing           = 0.16
ewald-rtol               = 1e-5
; van der Waals
vdwtype                  = cutoff
vdw-modifier             = potential-shift
rvdw                     = 1.2
DispCorr                 = EnerPres     ; long-range dispersion for E and P
"""


def free_energy_block(
    leg: str,
    window: int,
    bonded: list[float],
    coul: list[float],
    vdw: list[float],
    moltype: str,
) -> str:
    """The free-energy block. PROTOCOL.md section 5, option by option.

    Direction, stated once more because it is the #1 source of confusion:
    with ``couple-lambda0 = vdw-q`` and ``couple-lambda1 = none``, a coul or vdw
    lambda of 0 means **fully interacting** and 1 means **switched off**. For
    ``bonded-lambdas``, 0 means the Boresch restraints are OFF and 1 means fully
    ON, because the topology writes force constant 0 in state A and K in state B.
    """
    def fmt(v: list[float]) -> str:
        return " ".join(f"{x:.3f}" for x in v)

    header_idx = " ".join(f"{i:5d}" for i in range(len(coul)))
    lines = f"""\
; ---------------------------------------------------------------------------
; Free energy / alchemical decoupling -- docs/PROTOCOL.md section 5
; ---------------------------------------------------------------------------
free-energy              = yes
init-lambda-state        = {window}
delta-lambda             = 0
couple-moltype           = {moltype}
couple-lambda0           = vdw-q        ; lambda 0 = ligand fully interacting
couple-lambda1           = none         ; lambda 1 = ligand fully decoupled
couple-intramol          = yes          ; intramolecular non-bonded also switched off,
                                        ; so the decoupled ligand cannot collapse into a
                                        ; gas-phase conformer. Identical in both legs, so
                                        ; it cancels in the cycle.
; Window index:           {header_idx}
bonded-lambdas           = {fmt(bonded)}
coul-lambdas             = {fmt(coul)}
vdw-lambdas              = {fmt(vdw)}
; Soft-core (Beutler et al. 1994)
sc-function              = beutler
sc-alpha                 = 0.5
sc-power                 = 1
sc-r-power               = 6            ; the only value Beutler soft-core allows
sc-sigma                 = 0.3
sc-coul                  = no           ; charges are already off where soft-core acts
; Output for MBAR
calc-lambda-neighbors    = -1           ; ALL neighbours: MBAR needs the full matrix.
                                        ; The earlier runs used 1, which gives BAR only.
nstdhdl                  = 50           ; every 100 fs, finer than the decorrelation time
dhdl-derivatives         = yes          ; keeps dH/dlambda so TI is available as a check
separate-dhdl-file       = yes          ; one dhdl.xvg per window, what alchemlyb reads
"""
    if leg == "ligand" and any(b != 0.0 for b in bonded):
        raise ValueError("ligand leg must have all-zero bonded-lambdas (no restraints in water)")
    return lines


def temperature_block(T: float, stage: str) -> str:
    """sd (Langevin) for everything. PROTOCOL.md section 7.

    GROMACS itself warns that proper sampling of a nearly decoupled state needs
    stochastic dynamics: a non-interacting ligand exchanges no energy with a
    thermostat that works through collisions with its neighbours, so with a
    global thermostat it is effectively unthermostatted.
    """
    gen = "yes" if stage == "nvt" else "no"
    seed = "-1" if stage == "nvt" else ""
    block = f"""\
; Temperature coupling -- handled by the sd integrator itself
tc-grps                  = system
tau-t                    = 1.0
ref-t                    = {T:g}
ld-seed                  = -1
gen-vel                  = {gen}
"""
    if stage == "nvt":
        block += f"gen-temp                 = {T:g}\ngen-seed                 = {seed}\n"
    return block


def pressure_block(stage: str) -> str:
    """C-rescale for NPT and production. PROTOCOL.md section 7 [PROPOSED].

    Bernetti & Bussi 2020. Correct volume fluctuations, stable even when
    starting away from equilibrium, and the GROMACS docs say it can be used for
    both equilibration and production -- so one barostat for both, which removes
    a source of trouble at no cost. Replaces Parrinello-Rahman from the earlier
    protocol.
    """
    if stage == "em":
        # Steepest descent ignores pressure coupling, and leaving a C-rescale
        # block here just makes grompp emit "Setting pcoupl from 'C-rescale' to
        # 'no'" for all 54 windows. Say nothing instead of being corrected.
        return "pcoupl                   = no\n"
    if stage == "nvt":
        return "pcoupl                   = no\n"
    return """\
; Pressure coupling
pcoupl                   = C-rescale
pcoupltype               = isotropic
tau-p                    = 1.0
compressibility          = 4.5e-5
ref-p                    = 1.0
"""


def constraints_block(stage: str) -> str:
    if stage == "em":
        # Minimise with no constraints on the ligand's own bonds: with
        # couple-intramol = yes the decoupled ligand needs its internal geometry
        # free to relax.
        return "constraints              = h-bonds\nconstraint-algorithm     = lincs\nlincs-order              = 4\nlincs-iter               = 1\n"
    return """\
constraints              = h-bonds
constraint-algorithm     = lincs
lincs-order              = 4
lincs-iter               = 1
continuation             = {cont}
""".format(cont="no" if stage == "nvt" else "yes")


def write_mdp(
    path: Path,
    stage: str,
    leg: str,
    window: int,
    bonded: list[float],
    coul: list[float],
    vdw: list[float],
    moltype: str,
    T: float,
) -> None:
    """Write one mdp file."""
    head = f"""\
; {stage}.{window:02d}.mdp -- {leg} leg, window {window}
; GENERATED by setup/05_write_windows.py. Do not edit by hand: edit
; config/lambda_schedules.yaml (vectors) or config/states.yaml (temperature)
; and re-run, so the config stays the single source of truth.
;
; bonded = {bonded[window]:.3f}  coul = {coul[window]:.3f}  vdw = {vdw[window]:.3f}
"""

    if stage == "em":
        run = f"""\
; Run control -- energy minimisation, per window (each lambda is a different Hamiltonian)
integrator               = steep
emtol                    = {EM_EMTOL:g}
emstep                   = 0.01
nsteps                   = {EM_NSTEPS}
"""
        out = """\
; Output
nstlog                   = 500
nstenergy                = 500
nstxout-compressed       = 0
"""
    else:
        nsteps = {"nvt": NVT_NSTEPS, "npt": NPT_NSTEPS, "prod": PROD_NSTEPS}[stage]
        ns = nsteps * DT_PS / 1000.0
        run = f"""\
; Run control
integrator               = sd            ; Langevin; required for the decoupled end state
tinit                    = 0
dt                       = {DT_PS}
nsteps                   = {nsteps}      ; {ns:g} ns
nstcomm                  = 100
comm-mode                = Linear
"""
        keep_traj = 5000 if stage == "prod" else 0
        out = f"""\
; Output
nstxout                  = 0
nstvout                  = 0
nstfout                  = 0
nstlog                   = 5000
nstenergy                = 5000
nstcalcenergy            = 50            ; must divide nstdhdl
nstxout-compressed       = {keep_traj}
"""

    body = [head, run, out, nonbonded_block()]

    # NVT restrains the solute so the box can settle without the protein moving.
    if stage == "nvt":
        body.append("; Position restraints on solute heavy atoms during NVT\ndefine                   = -DPOSRES\n")

    body.append(temperature_block(T, stage))
    body.append(pressure_block(stage))
    body.append(constraints_block(stage))
    body.append(free_energy_block(leg, window, bonded, coul, vdw, moltype))

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(body))


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--ligand-moltype", required=True,
                   help="the [ moleculetype ] name of the ligand -- this is couple-moltype")
    p.add_argument("--legs", nargs="+", default=["complex", "ligand"], choices=["complex", "ligand"])
    p.add_argument("--schedules", type=Path, default=REPO / "config" / "lambda_schedules.yaml")
    p.add_argument("--states", type=Path, default=REPO / "config" / "states.yaml")
    args = p.parse_args(argv)

    # Temperature from config, never a remembered round number.
    T = float(yaml.safe_load(args.states.read_text())["temperature_K"])

    # The loader validates direction, ordering and phase structure for us.
    sched = load_lambda_schedules(args.schedules)

    total = 0
    for leg in args.legs:
        vec = sched[leg]
        bonded = [float(x) for x in vec["bonded"]]
        coul = [float(x) for x in vec["coul"]]
        vdw = [float(x) for x in vec["vdw"]]
        n = len(coul)
        legdir = args.outdir / leg
        for w in range(n):
            for stage in ("em", "nvt", "npt", "prod"):
                write_mdp(
                    legdir / "mdp" / f"{stage}.{w:02d}.mdp",
                    stage, leg, w, bonded, coul, vdw, args.ligand_moltype, T,
                )
            (legdir / f"lambda.{w:02d}").mkdir(parents=True, exist_ok=True)
            total += 1
        print(f"{leg:8s}: {n} windows x 4 stages -> {legdir/'mdp'}")
        print(f"          bonded {bonded[0]:.2f}->{bonded[-1]:.2f}  "
              f"coul {coul[0]:.2f}->{coul[-1]:.2f}  vdw {vdw[0]:.2f}->{vdw[-1]:.2f}")

    print(f"\nT = {T:g} K (from {args.states.name}), production "
          f"{PROD_NSTEPS * DT_PS / 1000:g} ns per window")
    print(f"total windows: {total}  ({total * 4} mdp files)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
