#!/usr/bin/env python3
"""Generovanie konformérov pomocou Open Babel (bez závislosti od ASE).

Príklad:
    python generuj_konformery.py
    python generuj_konformery.py --nconf 100 --output butadien_100.sdf
    python generuj_konformery.py --method weighted --output butadien_weighted.sdf
    python generuj_konformery.py --smiles "CCO" --name ethanol --nconf 20
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


DEFAULT_SMILES = "C=CC=C"
DEFAULT_NAME = "1,3-butadiene"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Vygeneruje 3D konforméry zadanej molekuly pomocou Open Babel."
    )
    parser.add_argument(
        "--smiles", default=DEFAULT_SMILES,
        help=f"SMILES zápis molekuly (predvolené: {DEFAULT_SMILES})",
    )
    parser.add_argument(
        "--name", default=DEFAULT_NAME,
        help=f"Názov molekuly (predvolený: {DEFAULT_NAME})",
    )
    parser.add_argument(
        "--nconf", type=int, default=30,
        help="Požadovaný počet konformérov (predvolené: 30)",
    )
    parser.add_argument(
        "--method", choices=("genetic", "weighted"), default="genetic",
        help="Stratégia vyhľadávania: genetic alebo weighted (predvolené: genetic)",
    )
    parser.add_argument(
        "--forcefield", default="MMFF94",
        help="Silové pole Open Babel (predvolené: MMFF94)",
    )
    parser.add_argument(
        "--output", type=Path, default=Path("butadien_conformers.sdf"),
        help="Výstupný SDF súbor (predvolené: butadien_conformers.sdf)",
    )
    parser.add_argument(
        "--obabel", default="obabel",
        help="Cesta k programu obabel alebo jeho názov v PATH",
    )
    return parser.parse_args()


def run() -> int:
    args = parse_args()

    if args.nconf < 1:
        print("Chyba: --nconf musí byť kladné celé číslo.", file=sys.stderr)
        return 2
    if not args.smiles.strip():
        print("Chyba: SMILES zápis nesmie byť prázdny.", file=sys.stderr)
        return 2

    executable = shutil.which(args.obabel)
    if executable is None:
        print(
            f"Chyba: program '{args.obabel}' sa nenašiel. "
            "Skontrolujte aktiváciu prostredia a príkaz 'which obabel'.",
            file=sys.stderr,
        )
        return 2

    output = args.output.expanduser().resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    smiles_file = output.with_suffix(".smi")

    smiles_file.write_text(
        f"{args.smiles.strip()} {args.name.strip()}\n",
        encoding="utf-8",
    )

    command = [
        executable,
        str(smiles_file),
        "-O", str(output),
        "--gen3d",
        "--conformer",
        "--nconf", str(args.nconf),
        "--ff", args.forcefield,
    ]

    if args.method == "genetic":
        command.extend(["--score", "energy", "--writeconformers"])
    else:
        command.append("--weighted")

    print("Open Babel – generovanie konformérov")
    print(f"Program:       {executable}")
    print(f"Molekula:      {args.name}")
    print(f"SMILES:        {args.smiles}")
    print(f"Metóda:        {args.method}")
    print(f"Silové pole:   {args.forcefield}")
    print(f"Požadovaný počet: {args.nconf}")
    print(f"Výstup:        {output}")
    print("\nSpúšťam:", " ".join(command))

    try:
        result = subprocess.run(command, text=True, capture_output=True, check=False)
    except OSError as exc:
        print(f"Chyba pri spúšťaní Open Babel: {exc}", file=sys.stderr)
        return 1

    if result.stdout:
        print(result.stdout, end="")
    if result.stderr:
        print(result.stderr, end="", file=sys.stderr)

    if result.returncode != 0:
        print(
            f"Open Babel skončil s návratovým kódom {result.returncode}. "
            "Skontrolujte jeho chybový výpis a podporu zvoleného silového poľa.",
            file=sys.stderr,
        )
        return result.returncode or 1

    if not output.exists() or output.stat().st_size == 0:
        print("Chyba: Open Babel nevytvoril neprázdny SDF súbor.", file=sys.stderr)
        return 1

    sdf_text = output.read_text(encoding="utf-8", errors="replace")
    count = sum(1 for line in sdf_text.splitlines() if line.strip() == "$$$$")
    if count == 0:
        print(
            "Upozornenie: v SDF súbore sa nenašli oddeľovače záznamov '$$$$'. "
            "Skontrolujte formát výstupu.",
            file=sys.stderr,
        )
        return 1

    print("\nHotovo.")
    print(f"Počet uložených konformérov: {count}")
    print(f"SDF súbor: {output}")
    print(f"SMILES vstup: {smiles_file.resolve()}")
    if count < args.nconf:
        print(
            "Poznámka: uložených konformérov je menej než požadovaný počet. "
            "Vyhľadávanie môže nájsť menej odlišných štruktúr, napríklad pre duplicity."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
