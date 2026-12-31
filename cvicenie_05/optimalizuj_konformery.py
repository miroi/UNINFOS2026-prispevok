#!/usr/bin/env python3
"""Optimalizácia konformérov 1,3-butadiénu pomocou ASE a MOPAC/PM7."""

import argparse
from pathlib import Path
import csv
import sys

from ase.io import read, write
from ase.optimize import BFGS
from ase.calculators.mopac import MOPAC


def parse_args():
    """Spracuje argumenty príkazového riadka."""
    parser = argparse.ArgumentParser(
        description="Optimalizácia konformérov 1,3-butadiénu pomocou ASE a MOPAC/PM7."
    )
    parser.add_argument(
        "-i", "--input",
        type=Path,
        default=Path("butadien_conformers.sdf"),
        help="Vstupný SDF súbor (predvolene: butadien_conformers.sdf).",
    )
    parser.add_argument(
        "-o", "--output",
        type=Path,
        default=Path("vysledky_pm7"),
        help="Adresár pre výsledky (predvolene: vysledky_pm7).",
    )
    parser.add_argument(
        "--fmax",
        type=float,
        default=0.05,
        help="Kritérium konvergencie BFGS v eV/Å (predvolene: 0.05).",
    )
    parser.add_argument(
        "--max-steps",
        type=int,
        default=250,
        help="Maximálny počet krokov BFGS (predvolene: 250).",
    )
    args = parser.parse_args()
    if args.fmax <= 0:
        parser.error("--fmax musí byť kladné číslo.")
    if args.max_steps <= 0:
        parser.error("--max-steps musí byť kladné celé číslo.")
    return args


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
    args = parse_args()
    input_file = args.input
    outdir = args.output
    fmax = args.fmax
    max_steps = args.max_steps

    if not input_file.is_file():
        sys.exit(f"Chýba vstupný súbor {input_file}.")

    outdir.mkdir(parents=True, exist_ok=True)
    conformers = read(str(input_file), index=":")
    if not isinstance(conformers, list):
        conformers = [conformers]
    if not conformers:
        sys.exit(f"Vstupný súbor {input_file} neobsahuje žiadne konforméry.")

    print(f"Vstupný súbor: {input_file}")
    print(f"Počet načítaných konformérov: {len(conformers)}")
    print(f"Výstupný adresár: {outdir}")

    rows = []
    optimized = []

    for index, atoms in enumerate(conformers, start=1):
        workdir = outdir / f"konformer_{index:02d}"
        workdir.mkdir(parents=True, exist_ok=True)
        label = str(workdir / "butadien_pm7")

        try:
            atoms.calc = MOPAC(label=label, method="PM7", task="1SCF GRADIENTS")
            optimizer = BFGS(
                atoms,
                trajectory=str(workdir / f"konformer_{index:02d}.traj"),
                logfile=str(workdir / "bfgs.log"),
            )
            converged = optimizer.run(fmax=fmax, steps=max_steps)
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
    with (outdir / "energie.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    if optimized:
        write(str(outdir / "optimalizovane_konformery.extxyz"), optimized, format="extxyz")

    print(f"\nÚspešne spracované konforméry: {len(rows)} / {len(conformers)}")
    print(f"Výsledky: {outdir.resolve()}")
    print("Poznámka: energie v CSV sú energie PM7 v eV; porovnávajte ich v rámci rovnakej metódy.")


if __name__ == "__main__":
    main()
