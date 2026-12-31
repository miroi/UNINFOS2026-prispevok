#!/usr/bin/env python3
"""Optimalizácia konformérov 1,3-butadiénu pomocou ASE a MOPAC/PM7."""

from pathlib import Path
import csv
import sys

from ase.io import read, write
from ase.optimize import BFGS
from ase.calculators.mopac import MOPAC

INPUT = Path("butadien_conformers.sdf")
OUTDIR = Path("vysledky_pm7")
FMAX = 0.05  # eV/Å
MAX_STEPS = 250


def torsion_deg(atoms):
    """Vráti torzný uhol C=C-C=C v stupňoch."""
    carbon = [i for i, symbol in enumerate(atoms.get_chemical_symbols())
              if symbol == "C"]
    if len(carbon) != 4:
        return None
    try:
        return float(atoms.get_dihedral(*carbon))
    except Exception:
        return None


def main():
    if not INPUT.exists():
        sys.exit(f"Chýba vstupný súbor {INPUT}. Najprv spustite príkaz Open Babel z README.")

    OUTDIR.mkdir(exist_ok=True)
    conformers = read(str(INPUT), index=":")
    if not isinstance(conformers, list):
        conformers = [conformers]

    rows = []
    optimized = []

    for index, atoms in enumerate(conformers, start=1):
        workdir = OUTDIR / f"konformer_{index:02d}"
        workdir.mkdir(exist_ok=True)
        label = str(workdir / "butadien_pm7")

        try:
            atoms.calc = MOPAC(label=label, method="PM7", task="1SCF GRADIENTS")
            optimizer = BFGS(
                atoms,
                trajectory=str(workdir / f"konformer_{index:02d}.traj"),
                logfile=str(workdir / "bfgs.log"),
            )
            converged = optimizer.run(fmax=FMAX, steps=MAX_STEPS)
            energy = float(atoms.get_potential_energy())
            angle = torsion_deg(atoms)

            atoms.info["conformer_index"] = index
            atoms.info["energy_eV"] = energy
            atoms.info["bfgs_converged"] = bool(converged)
            optimized.append(atoms.copy())

            rows.append({
                "konformer": index,
                "energia_eV": f"{energy:.10f}",
                "torzny_uhol_CCCC_deg": "" if angle is None else f"{angle:.5f}",
                "konvergencia_BFGS": bool(converged),
                "pocet_krokov": optimizer.get_number_of_steps(),
            })
            print(f"{index:3d}: E = {energy: .8f} eV; konvergencia BFGS: {bool(converged)}")

        except Exception as exc:
            print(f"Konformer {index}: výpočet zlyhal: {exc}", file=sys.stderr)

    if not rows:
        sys.exit("Nepodarilo sa úspešne optimalizovať žiadny konformer. Skontrolujte MOPAC a jeho výstupy.")

    rows.sort(key=lambda row: float(row["energia_eV"]))
    with (OUTDIR / "energie.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    if optimized:
        write(str(OUTDIR / "optimalizovane_konformery.extxyz"), optimized, format="extxyz")

    print(f"\nÚspešne spracované konforméry: {len(rows)} / {len(conformers)}")
    print(f"Výsledky: {OUTDIR.resolve()}")
    print("Poznámka: energie v CSV sú energie PM7 v eV; porovnávajte ich v rámci rovnakej metódy.")


if __name__ == "__main__":
    main()
