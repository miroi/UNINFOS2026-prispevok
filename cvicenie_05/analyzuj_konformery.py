#!/usr/bin/env python3
"""Analýza torzného uhla 1,3-butadiénu pomocou ASE.

Načíta samostatné XYZ súbory vytvorené napríklad príkazom:
    obabel butadien_conformers.sdf -O butadien_conformers.xyz -m

Určí torzný uhol C1-C2-C3-C4, orientačne klasifikuje geometriu
ako s-cis, s-trans alebo medzipolohu a uloží výsledky do CSV.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

from ase.io import read


def natural_key(path: Path) -> list[object]:
    """Zoradenie súborov prirodzene podľa čísel v názve."""
    return [
        int(part) if part.isdigit() else part.lower()
        for part in re.split(r"(\d+)", path.name)
    ]


def classify_dihedral(angle: float, tolerance: float) -> str:
    """Klasifikácia uhla v stupňoch; 0° = s-cis, 180° = s-trans."""
    cis_distance = min(angle, 360.0 - angle)
    trans_distance = abs(180.0 - angle)

    if cis_distance <= tolerance:
        return "s-cis"
    if trans_distance <= tolerance:
        return "s-trans"
    return "medzipoloha"


def analyze_file(path: Path, tolerance: float) -> dict[str, object]:
    atoms = read(path, format="xyz")

    carbon_indices = [
        index for index, symbol in enumerate(atoms.get_chemical_symbols())
        if symbol == "C"
    ]
    if len(carbon_indices) != 4:
        raise ValueError(
            f"očakávali sa 4 atómy uhlíka, nájdených: {len(carbon_indices)}"
        )

    # Predpokladá sa poradie uhlíkov C1-C2-C3-C4 podľa SMILES C=CC=C.
    angle = float(atoms.get_dihedral(*carbon_indices))
    conformation = classify_dihedral(angle, tolerance)

    return {
        "subor": path.name,
        "torzny_uhol_stupne": round(angle, 3),
        "konformacia": conformation,
        "pocet_atomov": len(atoms),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Vypočíta torzné uhly konformérov 1,3-butadiénu pomocou ASE."
    )
    parser.add_argument(
        "--pattern",
        default="butadien_conformers*.xyz",
        help="Glob vzor vstupných XYZ súborov (predvolené: %(default)s)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("butadien_torzne_uhly.csv"),
        help="Výstupná CSV tabuľka (predvolené: %(default)s)",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=30.0,
        help="Tolerancia v stupňoch pre klasifikáciu cis/trans (predvolené: 30)",
    )
    args = parser.parse_args()

    if not 0.0 <= args.tolerance < 90.0:
        parser.error("--tolerance musí byť v intervale 0 až menej ako 90 stupňov")

    files = sorted(Path(".").glob(args.pattern), key=natural_key)
    if not files:
        print(
            f"Nenašli sa XYZ súbory zodpovedajúce vzoru: {args.pattern}",
            file=sys.stderr,
        )
        return 1

    results: list[dict[str, object]] = []
    errors = 0
    for path in files:
        try:
            results.append(analyze_file(path, args.tolerance))
        except Exception as exc:
            errors += 1
            print(f"Preskakujem {path}: {exc}", file=sys.stderr)

    if not results:
        print("Nepodarilo sa analyzovať žiadny súbor.", file=sys.stderr)
        return 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "subor", "torzny_uhol_stupne", "konformacia", "pocet_atomov"
    ]
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    counts = {"s-cis": 0, "s-trans": 0, "medzipoloha": 0}
    for result in results:
        counts[str(result["konformacia"])] += 1

    print("Analýza konformérov 1,3-butadiénu (ASE)")
    print(f"Analyzovaných súborov: {len(results)}")
    print(f"Nespracovaných súborov: {errors}")
    print(f"s-cis:        {counts['s-cis']}")
    print(f"s-trans:      {counts['s-trans']}")
    print(f"Medzipoloha:  {counts['medzipoloha']}")
    print(f"Výsledky CSV: {args.output.resolve()}")
    print("\nUhol je definovaný v poradí C1-C2-C3-C4.")
    print("Klasifikácia používa toleranciu ±"
          f"{args.tolerance:g}° od 0° (s-cis) a 180° (s-trans).")
    return 0 if errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
