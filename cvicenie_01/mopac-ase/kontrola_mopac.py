#!/usr/bin/env python3
r"""
kontrola_mopac.py
=================

Kontrolný skript pre MOPAC (PM7) + ASE na molekule etanolu (CH3CH2OH).

ÚČEL
----
Skript overuje funkčnosť prepojenia MOPAC (semiempirická kvantová chémia,
Hamiltonián PM7) a ASE (optimalizácia geometrie) na molekule etanolu.
Slúži ako diagnostický nástroj pre výučbové prostredie počítačového
molekulového modelovania – overí, že MOPAC je nainštalovaný, že funguje
ako ASE Calculator a že poskytuje zmysluplné geometrické výsledky.

ČO SKRIPT KONTROLUJE
--------------------
1. Experimentálne referenčné hodnoty pre trans-etanol (CCCBDB / Harmony et al.):
   - r(C-C) = 1.512 Å
   - r(C-O) = 1.425 Å
   - r(O-H) = 0.945 Å
   - uhol(C-C-O) = 107.8°
   - uhol(C-O-H) = 108.5°

2. Vytvorí deformovanú počiatočnú štruktúru etanolu (rattle, seed=42).

3. ASE optimalizácia:
   - pripojí MOPAC Calculator s metódou PM7 (alebo --method)
   - spustí BFGS optimalizáciu (fmax=0.01 eV/Å, alebo --fmax)
   - zarovná na referenčnú geometriu a vypočíta RMSD
   - extrahuje interné súradnice a porovná s experimentom

4. Vlastná MOPAC optimalizácia:
   - vytvorí MOPAC vstupný súbor (.mop) ručne (formát MOPAC)
   - spustí MOPAC binárku priamo (bez ASE BFGS)
   - načíta optimalizovanú geometriu z .arc súboru (ručný parser)
   - extrahuje interné súradnice a porovná s experimentom

5. Porovnanie ASE vs. MOPAC:
   - Δ r(C-C), Δ r(C-O), Δ r(O-H)
   - Δ uhol(C-C-O), Δ uhol(C-O-H)
   - RMSD medzi ASE a MOPAC geometriami

6. Súhrnná štatistika (max. odchýlka, priemerná odchýlka, RMSE)
   oddelene pre väzby a uhly, a celkový strávený čas.

EXPERIMENTÁLNE HODNOTY (CCCBDB / Harmony et al.)
------------------------------------------------
  r(C-C)       = 1.512 Å
  r(C-O)       = 1.425 Å
  r(O-H)       = 0.945 Å
  uhol(C-C-O)  = 107.8°
  uhol(C-O-H)  = 108.5°

POUŽITIE
--------
    python kontrola_mopac.py

    # s iným Hamiltoniánom
    python kontrola_mopac.py --method PM6

    # s iným konvergenčným kritériom BFGS
    python kontrola_mopac.py --fmax 0.005

    # s DEBUG výpismi
    python kontrola_mopac.py --debug

    # kombinácia
    python kontrola_mopac.py --method PM6 --fmax 0.005 --debug

POZNÁMKY
--------
- Skript predpokladá MOPAC >= 23.x (conda-forge balík `mopac`).
- MOPAC Calculator je importovaný z `ase.calculators.mopac`.
- Metóda PM7 je semiempirický Hamiltonián (Stewart 2013).
- Počet vlákien sa nastaví na počet dostupných CPU jadier (os.cpu_count()).
- Skript je určený pre Linux (používa MOPAC binárku).
- Atómové poradie v ASE molecule("CH3CH2OH"):
    C0 (metyl) – C1 (metylén) – O2 – H3 (hydroxyl) – H4..H8
- RMSD je počítané po zarovnaní (rotácia + transácia) voči referenčnej
  geometrii, ktorá je tiež molecule("CH3CH2OH") – teda ide o RMSD voči
  neoptimalizovanej štruktúre, nie voči experimentálnym súradniciam.
- Vlastná MOPAC optimalizácia používa priame volanie MOPAC binárky
  (subprocess) s kľúčovým slovom GRADIENTS. Vstupný .mop súbor sa
  zapisuje ručne (ASE nepodporuje format="mopac" pre write()).
  Výsledok sa číta z .arc súboru ručným parserom (ASE nepodporuje
  format="mopac" pre read()).
- DÔLEŽITÉ: MOPAC binárka očakáva názov súboru BEZ prípony (skúša .mop,
  .dat, .arc). Preto voláme `mopac ethanol` (nie `mopac ethanol.mop`).
  Pracovný adresár (cwd) je nastavený na mopac_native/.
- Formát súradníc v .arc súbore:
      C     1.19307569 +1  -0.42584762 +1  -0.00155205 +1
  Teda medzi súradnicami je číslo (+1 – náboj/typ atómu). Parser to
  toleruje pomocou regulárneho výrazu s \S+ medzi súradnicami.
- Obe optimalizácie (ASE BFGS a MOPAC native) by mali dať rovnaké
  geometrie (rovnaký Hamiltonián PM7, rovnaké počiatočné podmienky).
"""

import argparse
import os
import re
import subprocess
import time
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import molecule, minimize_rotation_and_translation
from ase.calculators.mopac import MOPAC
from ase.optimize import BFGS

# ============================================================
# 0. ARGPARSE – možnosti
# ============================================================
parser = argparse.ArgumentParser(
    description="Kontrolný skript pre MOPAC + ASE na molekule etanolu (CH3CH2OH)."
)
parser.add_argument(
    "--method",
    type=str,
    default="PM7",
    choices=["PM7", "PM6", "AM1", "RM1", "MNDO", "MNDO-d", "PM3"],
    help="Semiempirický Hamiltonián (predvolene PM7)",
)
parser.add_argument(
    "--fmax",
    type=float,
    default=0.01,
    help="Konvergenčné kritérium BFGS v eV/Å (predvolene 0.01)",
)
parser.add_argument(
    "--debug",
    action="store_true",
    help="Zapne DEBUG výpisy (predvolene vypnuté)",
)
args = parser.parse_args()

METHOD = args.method
FMAX = args.fmax

# ============================================================
# 0b. NASTAVENIE POČTU VLÁKIEN
# ============================================================
n_cores = os.cpu_count() or 6
os.environ["OMP_NUM_THREADS"] = str(n_cores)

# Začiatok merania celkového času
t_start = time.perf_counter()

# ============================================================
# 1. EXPERIMENTÁLNE HODNOTY PRE TRANS-ETANOL
# ============================================================
# Kľúče sú bez Unicode znakov – namiesto uhla je "uhol(...)".
exp_params = {
    "r(C-C) [A]": 1.512,
    "r(C-O) [A]": 1.425,
    "r(O-H) [A]": 0.945,
    "uhol(C-C-O) [deg]": 107.8,
    "uhol(C-O-H) [deg]": 108.5,
}

exp_atoms = molecule("CH3CH2OH")

print(f"Metoda: {METHOD} | fmax: {FMAX} eV/A | vlakna: {n_cores}\n")


# ============================================================
# 2. POMOCNÉ FUNKCIE
# ============================================================
def write_mop_file(path, atoms, method="PM7", threads=6):
    """
    Zapíše MOPAC vstupný súbor (.mop) ručne.

    Formát MOPAC:
      riadok 1: kľúčové slová (napr. PM7 GRADIENTS THREADS=6)
      riadok 2: prvý komentár (title)
      riadok 3: druhý komentár (prázdny)
      riadky 4+: atómové súradnice (symbol x y z)
    """
    lines = []
    lines.append(f"{method} GRADIENTS THREADS={threads}")
    lines.append("Title: ASE job")
    lines.append("")
    for atom in atoms:
        sym = atom.symbol
        x, y, z = atom.position
        lines.append(f"{sym:2s} {x:12.6f} {y:12.6f} {z:12.6f}")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def read_arc_file(path):
    r"""
    Prečíta MOPAC .arc súbor a vráti ASE Atoms.

    Formát súradníc v .arc:
      C     1.19307569 +1  -0.42584762 +1  -0.00155205 +1
    Teda medzi súradnicami je číslo (+1 - náboj/typ atómu).
    Parser hľadá blok "FINAL GEOMETRY OBTAINED" a potom parsuje
    riadky so symbolom prvku a tromi súradnicami (s \S+ medzi nimi).
    """
    with open(path, "r") as f:
        lines = f.readlines()

    # Nájdeme blok "FINAL GEOMETRY OBTAINED"
    start_idx = None
    for i, line in enumerate(lines):
        if "FINAL GEOMETRY OBTAINED" in line.upper():
            start_idx = i + 1
            break

    if start_idx is None:
        raise ValueError(f"V .arc súbore {path} sa nenašiel blok 'FINAL GEOMETRY OBTAINED'")

    # Regulárny výraz toleruje \S+ (napr. "+1") medzi súradnicami
    coord_re = re.compile(
        r"^\s*([A-Z][a-z]?)\s+(-?\d+\.\d+)\s+\S+\s+(-?\d+\.\d+)\s+\S+\s+(-?\d+\.\d+)"
    )
    symbols = []
    positions = []
    for line in lines[start_idx:]:
        stripped = line.strip()
        if not stripped:
            if symbols:
                break
            continue
        m = coord_re.match(line)
        if m:
            symbols.append(m.group(1))
            positions.append([float(m.group(2)), float(m.group(3)), float(m.group(4))])
        elif symbols:
            break

    if not symbols:
        raise ValueError(f"V .arc súbore {path} sa nepodarilo nájsť súradnice")

    return Atoms(symbols=symbols, positions=positions)


def summary_statistics(diffs):
    """
    Vráti súhrnnú štatistiku pre zoznam odchýlok:
    - max absolútna odchýlka
    - priemerná absolútna odchýlka
    - RMSE (root mean square error)
    """
    arr = np.array(diffs, dtype=float)
    max_abs = np.max(np.abs(arr))
    mean_abs = np.mean(np.abs(arr))
    rmse = np.sqrt(np.mean(arr ** 2))
    return max_abs, mean_abs, rmse


def print_stats(label, diffs_bonds, diffs_angles):
    """Vypíše oddelené štatistiky pre väzby a uhly."""
    print(f"{label}:")
    if diffs_bonds:
        mb, ab, rb = summary_statistics(diffs_bonds)
        print(f"  vazby:  max |d| = {mb:.4f}, mean |d| = {ab:.4f}, RMSE = {rb:.4f}")
    if diffs_angles:
        ma, aa, ra = summary_statistics(diffs_angles)
        print(f"  uhly:   max |d| = {ma:.4f}, mean |d| = {aa:.4f}, RMSE = {ra:.4f}")


# ============================================================
# 3. ASE OPTIMALIZÁCIA (BFGS + MOPAC Calculator)
# ============================================================
print("=" * 70)
print(f"ASE OPTIMALIZACIA (BFGS + MOPAC {METHOD})")
print("=" * 70)

atoms_ase = molecule("CH3CH2OH")
atoms_ase.rattle(stdev=0.05, seed=42)

atoms_ase.calc = MOPAC(
    label="ethanol_mopac_ase",
    method=METHOD,
    task=f"1SCF GRADIENTS THREADS={n_cores}",
)

print(f"Spustam ASE BFGS optimalizaciu na {n_cores} vlaknach (fmax={FMAX})...")
t_ase = time.perf_counter()
opt = BFGS(atoms_ase, logfile=None)
opt.run(fmax=FMAX)
elapsed_ase = time.perf_counter() - t_ase

if args.debug:
    print(f"  [DEBUG] BFGS krokov: {opt.nsteps}")
    print(f"  [DEBUG] Finalna energia: {atoms_ase.get_potential_energy():.6f} eV")

minimize_rotation_and_translation(exp_atoms, atoms_ase)
rmsd_ase = np.sqrt(np.mean(np.sum((atoms_ase.positions - exp_atoms.positions) ** 2, axis=1)))

calc_ase = {
    "r(C-C) [A]": atoms_ase.get_distance(0, 1),
    "r(C-O) [A]": atoms_ase.get_distance(1, 2),
    "r(O-H) [A]": atoms_ase.get_distance(2, 3),
    "uhol(C-C-O) [deg]": atoms_ase.get_angle(0, 1, 2),
    "uhol(C-O-H) [deg]": atoms_ase.get_angle(1, 2, 3),
}

print(f"Skonvergované v {opt.nsteps} BFGS krokoch ({elapsed_ase:.2f} s) | RMSD: {rmsd_ase:.5f} A\n")

# ============================================================
# 4. VLASTNÁ MOPAC OPTIMALIZÁCIA (priame volanie MOPAC)
# ============================================================
print("=" * 70)
print(f"VLASTNA MOPAC OPTIMALIZACIA (priame volanie MOPAC, {METHOD})")
print("=" * 70)

mopac_dir = Path("mopac_native")
mopac_dir.mkdir(exist_ok=True)

atoms_mopac = molecule("CH3CH2OH")
atoms_mopac.rattle(stdev=0.05, seed=42)

job_name = "ethanol"
mop_file = mopac_dir / f"{job_name}.mop"
arc_file = mopac_dir / f"{job_name}.arc"
out_file = mopac_dir / f"{job_name}.out"

write_mop_file(mop_file, atoms_mopac, method=METHOD, threads=n_cores)
print(f"MOPAC vstupny subor: {mop_file}")
print(f"Klucove slova: {METHOD} GRADIENTS THREADS={n_cores}")

print("Spustam MOPAC binarku...")
t_mopac = time.perf_counter()
try:
    result = subprocess.run(
        ["mopac", job_name],
        cwd=str(mopac_dir),
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed_mopac = time.perf_counter() - t_mopac
    if result.returncode != 0:
        print(f"MOPAC varovanie: returncode={result.returncode}")
        if result.stderr:
            print(f"stderr: {result.stderr[:500]}")
    if args.debug:
        print(f"  [DEBUG] MOPAC returncode: {result.returncode}")
        if result.stdout:
            print(f"  [DEBUG] MOPAC stdout (prvych 500 znakov): {result.stdout[:500]}")
except FileNotFoundError:
    print("CHYBA: prikaz 'mopac' nie je v PATH")
    elapsed_mopac = 0.0

if arc_file.exists():
    try:
        atoms_mopac_opt = read_arc_file(arc_file)
        minimize_rotation_and_translation(exp_atoms, atoms_mopac_opt)
        rmsd_mopac = np.sqrt(np.mean(np.sum((atoms_mopac_opt.positions - exp_atoms.positions) ** 2, axis=1)))

        calc_mopac = {
            "r(C-C) [A]": atoms_mopac_opt.get_distance(0, 1),
            "r(C-O) [A]": atoms_mopac_opt.get_distance(1, 2),
            "r(O-H) [A]": atoms_mopac_opt.get_distance(2, 3),
            "uhol(C-C-O) [deg]": atoms_mopac_opt.get_angle(0, 1, 2),
            "uhol(C-O-H) [deg]": atoms_mopac_opt.get_angle(1, 2, 3),
        }
        print(f"MOPAC hotovy ({elapsed_mopac:.2f} s) | RMSD: {rmsd_mopac:.5f} A\n")
    except Exception as e:
        print(f"CHYBA pri citani .arc suboru: {type(e).__name__}: {e}")
        atoms_mopac_opt = None
        calc_mopac = None
        rmsd_mopac = None
else:
    print(f"CHYBA: .arc subor {arc_file} neexistuje")
    atoms_mopac_opt = None
    calc_mopac = None
    rmsd_mopac = None

# ============================================================
# 5. POROVNANIE ASE vs. MOPAC
# ============================================================
if atoms_mopac_opt is not None:
    print("=" * 70)
    print("POROVNANIE ASE vs. MOPAC")
    print("=" * 70)

    rmsd_cross = np.sqrt(np.mean(np.sum((atoms_ase.positions - atoms_mopac_opt.positions) ** 2, axis=1)))

    print(f"{'Parameter':<18} | {'ASE (BFGS)':<12} | {'MOPAC (native)':<14} | {'d (ASE-MOPAC)':<14}")
    print("-" * 74)
    for key in exp_params:
        v_ase = calc_ase[key]
        v_mop = calc_mopac[key]
        print(f"{key:<18} | {v_ase:<12.4f} | {v_mop:<14.4f} | {v_ase - v_mop:<+14.4f}")
    print(f"\nRMSD (ASE vs. MOPAC): {rmsd_cross:.5f} A\n")

# ============================================================
# 6. SÚHRNNÁ TABUĽKA VS. EXPERIMENT
# ============================================================
print("=" * 70)
print("SUHRNNA TABULKA VS. EXPERIMENT")
print("=" * 70)

header = f"{'Parameter':<18} | {'ASE':<10} | {'MOPAC':<10} | {'Experiment':<10} | {'d ASE':<8} | {'d MOPAC':<8}"
print(header)
print("-" * len(header))
for key, exp_val in exp_params.items():
    v_ase = calc_ase[key]
    v_mop = calc_mopac[key] if calc_mopac else float("nan")
    print(
        f"{key:<18} | {v_ase:<10.4f} | {v_mop:<10.4f} | {exp_val:<10.4f} | "
        f"{v_ase - exp_val:<+8.4f} | {v_mop - exp_val:<+8.4f}"
    )
print("=" * len(header))

# ============================================================
# 6b. SÚHRNNÁ ŠTATISTIKA (oddelené väzby a uhly)
# ============================================================
print("\n" + "=" * 70)
print("SUHRNNA STATISTIKA ODCHYLIEK")
print("=" * 70)

# Rozdelenie kľúčov na väzby a uhly
bond_keys = [k for k in exp_params if k.startswith("r(")]
angle_keys = [k for k in exp_params if k.startswith("uhol(")]

# ASE vs. experiment
diffs_ase_bonds = [calc_ase[k] - exp_params[k] for k in bond_keys]
diffs_ase_angles = [calc_ase[k] - exp_params[k] for k in angle_keys]
print_stats("ASE vs. experiment", diffs_ase_bonds, diffs_ase_angles)

# MOPAC vs. experiment
if calc_mopac is not None:
    diffs_mopac_bonds = [calc_mopac[k] - exp_params[k] for k in bond_keys]
    diffs_mopac_angles = [calc_mopac[k] - exp_params[k] for k in angle_keys]
    print()
    print_stats("MOPAC vs. experiment", diffs_mopac_bonds, diffs_mopac_angles)

# ASE vs. MOPAC
if calc_mopac is not None:
    diffs_cross_bonds = [calc_ase[k] - calc_mopac[k] for k in bond_keys]
    diffs_cross_angles = [calc_ase[k] - calc_mopac[k] for k in angle_keys]
    print()
    print_stats("ASE vs. MOPAC", diffs_cross_bonds, diffs_cross_angles)

# ============================================================
# 7. CELKOVÝ ČAS
# ============================================================
t_total = time.perf_counter() - t_start
print()
print("=" * 70)
print("CELKOVY STRAVENY CAS")
print("=" * 70)
print(f"Celkovy cas skriptu:     {t_total:.3f} s")
print(f"  - ASE BFGS:            {elapsed_ase:.3f} s")
print(f"  - MOPAC native:        {elapsed_mopac:.3f} s")
print(f"Pocet vlakien:           {n_cores}")
