#!/usr/bin/env python3
"""Generovanie konformérov pomocou Open Babel (bez závislosti od ASE).

Generovanie prebieha v dvoch krokoch:
1. vytvorenie počiatočnej 3D geometrie pomocou --gen3d,
2. konformačné vyhľadávanie nad touto geometriou.

Príklady:
    python generuj_konformery.py
    python generuj_konformery.py --nconf 100 --output butadien_100.sdf
    python generuj_konformery.py --method genetic --output butadien_genetic.sdf
    python generuj_konformery.py --smiles "CCO" --name ethanol --nconf 20
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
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
        "--method", choices=("genetic", "weighted"), default="weighted",
        help="Stratégia vyhľadávania: weighted alebo genetic (predvolené: weighted)",
    )
    parser.add_argument(
        "--forcefield", default="MMFF94",
        help="Silové pole Open Babel (predvolené: MMFF94)",
    )
    parser.add_argument(
        "--log", action="store_true",
        help="Vypíše aj energetický log konformačného vyhľadávania",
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


def run_obabel(command: list[str]) -> subprocess.CompletedProcess[str] | None:
    """Spustí Open Babel, vypíše jeho výstup a vráti výsledok."""
    print("\nSpúšťam:", " ".join(command))
    try:
        result = subprocess.run(command, text=True, capture_output=True, check=False)
    except OSError as exc:
        print(f"Chyba pri spúšťaní Open Babel: {exc}", file=sys.stderr)
        return None

    if result.stdout:
        print(result.stdout, end="")
    if result.stderr:
        print(result.stderr, end="", file=sys.stderr)
    return result


def count_sdf_records(path: Path) -> int:
    """Spočíta SDF záznamy ukončené oddeľovačom $$$$."""
    text = path.read_text(encoding="utf-8", errors="replace")
    return sum(1 for line in text.splitlines() if line.strip() == "$$$$")


def run() -> int:
    args = parse_args()

    if args.nconf < 1:
        print("Chyba: --nconf musí byť kladné celé číslo.", file=sys.stderr)
        return 2
    if not args.smiles.strip():
        print("Chyba: SMILES zápis nesmie byť prázdny.", file=sys.stderr)
        return 2
    if not args.name.strip():
        print("Chyba: názov molekuly nesmie byť prázdny.", file=sys.stderr)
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

    print("Open Babel – generovanie konformérov")
    print(f"Program:          {executable}")
    print(f"Molekula:         {args.name}")
    print(f"SMILES:           {args.smiles}")
    print(f"Metóda:           {args.method}")
    print(f"Silové pole:      {args.forcefield}")
    print(f"Požadovaný počet: {args.nconf}")
    print(f"Výstup:           {output}")

    # Samostatná tvorba 3D geometrie pred konformačným vyhľadávaním
    # obchádza problém, pri ktorom GA pri priamom --gen3d --conformer
    # nedokáže vytvoriť počiatočnú množinu konformérov.
    with tempfile.TemporaryDirectory(prefix="obabel_conformers_", dir=output.parent) as tmp:
        initial = Path(tmp) / "initial_3d.sdf"

        initial_command = [
            executable, str(smiles_file), "-O", str(initial), "--gen3d"
        ]
        initial_result = run_obabel(initial_command)
        if initial_result is None:
            return 1
        if initial_result.returncode != 0:
            print(
                f"Chyba pri tvorbe počiatočnej 3D geometrie "
                f"(návratový kód {initial_result.returncode}).",
                file=sys.stderr,
            )
            return initial_result.returncode or 1
        if not initial.exists() or initial.stat().st_size == 0:
            print("Chyba: Open Babel nevytvoril počiatočný 3D súbor.", file=sys.stderr)
            return 1

        search_command = [
            executable, str(initial), "-O", str(output),
            "--conformer", "--nconf", str(args.nconf),
            "--ff", args.forcefield,
        ]
        if args.method == "weighted":
            search_command.extend(["--weighted", "--writeconformers"])
        else:
            search_command.extend(["--score", "energy", "--writeconformers"])
        if args.log:
            search_command.append("--log")

        search_result = run_obabel(search_command)
        if search_result is None:
            return 1
        if search_result.returncode != 0:
            print(
                f"Open Babel skončil s návratovým kódom {search_result.returncode}. "
                "Skontrolujte chybový výpis a podporu zvoleného silového poľa.",
                file=sys.stderr,
            )
            return search_result.returncode or 1

    if not output.exists() or output.stat().st_size == 0:
        print("Chyba: Open Babel nevytvoril neprázdny SDF súbor.", file=sys.stderr)
        return 1

    count = count_sdf_records(output)
    if count == 0:
        print(
            "Chyba: v SDF súbore sa nenašli oddeľovače záznamov '$$$$'. "
            "Skontrolujte formát výstupu.",
            file=sys.stderr,
        )
        return 1

    print("\nHotovo.")
    print(f"Počet SDF záznamov: {count}")
    print(f"SDF súbor:          {output}")
    print(f"SMILES vstup:       {smiles_file}")
    if count == args.nconf + 1:
        print(
            "Poznámka: súbor obsahuje o jeden záznam viac než --nconf; "
            "Open Babel pravdepodobne zapísal aj počiatočnú geometriu."
        )
    elif count != args.nconf:
        print(
            f"Poznámka: počet SDF záznamov ({count}) sa líši od požadovaného "
            f"počtu konformérov ({args.nconf}). Záznamy nemusia predstavovať "
            "navzájom odlišné geometrie."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
