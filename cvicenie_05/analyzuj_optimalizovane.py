#!/usr/bin/env python3
"""Rozdelenie optimalizovaných EXTXYZ štruktúr a analýza torzného uhla butadiénu.

Skript načíta všetky geometrie z viac-rámcového EXTXYZ súboru, uloží každú
geometriu ako samostatný XYZ súbor, vypočíta dihedrálny uhol C1-C2-C3-C4
a zapíše klasifikáciu s-cis / s-trans / medzipoloha do CSV.

Predpokladá poradie štyroch uhlíkov podľa SMILES C=CC=C.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from ase.io import read, write


def classify_dihedral(angle: float, tolerance: float) -> str:
    """Klasifikuje uhol v stupňoch: 0° = s-cis, 180° = s-trans."""
    cis_distance = min(angle, 360.0 - angle)
    trans_distance = abs(180.0 - angle)

    if cis_distance <= tolerance:
        return "s-cis"
    if trans_distance <= tolerance:
        return "s-trans"
    return "medzipoloha"


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Rozdelí optimalizované EXTXYZ štruktúry 1,3-butadiénu "
            "na XYZ súbory a analyzuje ich torzné uhly."
        )
    )
    parser.add_argument(
        "-i", "--input",
        type=Path,
        default=Path("vysledky_pm7_systematic/optimalizovane_konformery.extxyz"),
        help="Vstupný viac-rámcový EXTXYZ súbor.",
    )
    parser.add_argument(
        "-d", "--output-dir",
        type=Path,
        default=Path("vysledky_pm7_systematic/xyz"),
        help="Adresár pre samostatné XYZ súbory.",
    )
    parser.add_argument(
        "-o", "--output",
        type=Path,
        default=Path("vysledky_pm7_systematic/torzne_uhly.csv"),
        help="Výstupná CSV tabuľka.",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=30.0,
        help="Tolerancia klasifikácie v stupňoch (predvolené: 30).",
    )
    args = parser.parse_args()

    if not 0.0 <= args.tolerance < 90.0:
        parser.error("--tolerance musí byť v intervale 0 až menej ako 90 stupňov")
    if not args.input.is_file():
        print(f"Vstupný súbor neexistuje: {args.input}", file=sys.stderr)
        return 1

    try:
        structures = read(args.input, index=":", format="extxyz")
    except Exception as exc:
        print(f"Chyba pri načítaní {args.input}: {exc}", file=sys.stderr)
        return 1

    if not structures:
        print("Vstupný súbor neobsahuje žiadne štruktúry.", file=sys.stderr)
        return 1

    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    results: list[dict[str, object]] = []
    errors = 0

    for number, atoms in enumerate(structures, start=1):
        xyz_path = args.output_dir / f"konformer_{number:02d}.xyz"
        try:
            carbon_indices = [
                index
                for index, symbol in enumerate(atoms.get_chemical_symbols())
                if symbol == "C"
            ]
            if len(carbon_indices) != 4:
                raise ValueError(
                    f"očakávali sa 4 atómy uhlíka, nájdených: {len(carbon_indices)}"
                )

            # Predpokladá sa poradie uhlíkov C1-C2-C3-C4 podľa SMILES C=CC=C.
            angle = float(atoms.get_dihedral(*carbon_indices))
            conformation = classify_dihedral(angle, args.tolerance)

            # XYZ súbor zapisujeme až po úspešnom výpočte torzného uhla.
            write(xyz_path, atoms, format="xyz")

            results.append({
                "konformer": number,
                "subor": xyz_path.name,
                "torzny_uhol_stupne": round(angle, 3),
                "konformacia": conformation,
                "pocet_atomov": len(atoms),
            })
        except Exception as exc:
            errors += 1
            print(f"Preskakujem konformér {number}: {exc}", file=sys.stderr)

    if not results:
        print("Nepodarilo sa spracovať žiadnu štruktúru.", file=sys.stderr)
        return 1

    fields = [
        "konformer",
        "subor",
        "torzny_uhol_stupne",
        "konformacia",
        "pocet_atomov",
    ]
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results)

    counts = {"s-cis": 0, "s-trans": 0, "medzipoloha": 0}
    for result in results:
        counts[str(result["konformacia"])] += 1

    print("Analýza optimalizovaných konformérov 1,3-butadiénu (ASE)")
    print(f"Načítaných štruktúr: {len(structures)}")
    print(f"Úspešne analyzovaných: {len(results)}")
    print(f"Nespracovaných: {errors}")
    print(f"XYZ súbory: {args.output_dir.resolve()}")
    print(f"s-cis:        {counts['s-cis']}")
    print(f"s-trans:      {counts['s-trans']}")
    print(f"Medzipoloha:  {counts['medzipoloha']}")
    print(f"Výsledky CSV: {args.output.resolve()}")
    print(
        "\nUhol je definovaný v poradí C1-C2-C3-C4; "
        f"tolerancia klasifikácie je ±{args.tolerance:g}°."
    )
    print("Poznámka: poradie uhlíkov sa predpokladá podľa SMILES C=CC=C.")
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
