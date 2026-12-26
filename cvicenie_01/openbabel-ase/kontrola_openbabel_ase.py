#!/usr/bin/env python3
"""
kontrola_openbabel_ase.py
=========================

Kontrolný skript pre OpenBabel + ASE na molekule vody (H2O).

ÚČEL
----
Skript overuje funkčnosť prepojenia OpenBabel (silové polia) a ASE
(optimalizácia geometrie) na jednoduchej molekule vody. Slúži ako
diagnostický nástroj pre výučbové prostredie počítačového molekulového
modelovania – overí, že OpenBabel je nainštalovaný, že disponuje
silovými poľami a že ich možno použiť ako ASE Calculator.

ČO SKRIPT KONTROLUJE
--------------------
0. Verzie softvéru
   - verzia ASE, OpenBabel, Pythonu
   - voliteľne verzia príkazového riadka `obabel -V`
   - voliteľne kontrola verzie OpenBabel >= 3.2.0 (varovanie)

1. Dostupné silové polia v OpenBabel
   - testuje UFF, MMFF94, MMFF94s, GAFF, Ghemical
   - vypíše, ktoré sú dostupné

2. Pre každé dostupné silové pole:
   a) ASE optimalizácia geometrie (BFGS)
      - vytvorí molekulu H2O
      - pripojí OpenBabelFFCalculator
      - spustí BFGS optimalizáciu s fmax=0.01 eV/Å
      - uloží log súbor (textový) a traj súbor (binárny ASF)
      - vypíše počiatočnú a finálnu energiu
      - vypíše dĺžku väzby O-H a uhol H-O-H
      - vypíše RMSD voči experimentálnej geometrii

   b) Vlastná OpenBabel optimalizácia geometrie
      - vytvorí OBMol z H2O
      - nastaví silové pole
      - spustí ConjugateGradients(500, 1.0e-6)
      - získa optimalizované súradnice
      - vypíše O-H, uhol, RMSD voči experimentu

   c) Porovnanie ASE vs. OpenBabel
      - rozdiel v dĺžke väzby O-H
      - rozdiel v uhle H-O-H
      - RMSD medzi ASE a OpenBabel geometriami

   d) Voliteľne porovnanie s MACE-MP-0 (ak je dostupné a --mace)

3. Súhrnné tabuľky
   - ASE optimalizácia (všetky silové polia)
   - OpenBabel optimalizácia (všetky silové polia)
   - Porovnanie ASE vs. OpenBabel
   - Poznámka k mmff94 vs. mmff94s

4. Celkový strávený čas
   - celkový čas skriptu
   - počet testovaných silových polí
   - priemerný čas na silové pole
   - umiestnenie výstupných súborov

EXPERIMENTÁLNE HODNOTY (NIST, plynná H2O)
------------------------------------------
  r_e(O-H)   = 0.9578 Å
  uhol(H-O-H) = 104.48°

VÝSTUPNÉ SÚBORY
---------------
  openbabel_ase_output/
    ├── uff_ase_opt.log        (textový log BFGS)
    ├── uff_ase_opt.traj       (binárna trajektória ASF)
    ├── mmff94_ase_opt.log
    ├── mmff94_ase_opt.traj
    ├── mmff94s_ase_opt.log
    ├── mmff94s_ase_opt.traj
    ├── gaff_ase_opt.log
    ├── gaff_ase_opt.traj
    ├── ghemical_ase_opt.log
    └── ghemical_ase_opt.traj

POUŽITIE
--------
    python kontrola_openbabel_ase.py

    # s debug výpismi
    python kontrola_openbabel_ase.py --debug

    # s uložením výstupu do súboru
    python kontrola_openbabel_ase.py --output kontrola.txt

    # s JSON výstupom
    python kontrola_openbabel_ase.py --json vysledky.json

    # s porovnaním s MACE-MP-0
    python kontrola_openbabel_ase.py --mace

    # s kontrolou verzie OpenBabel
    python kontrola_openbabel_ase.py --check-version

    # kombinácia
    python kontrola_openbabel_ase.py --debug --output kontrola.txt --json vysledky.json --mace --check-version

POZNÁMKY
--------
- Skript predpokladá OpenBabel >= 3.2.0 (oficiálne PyPI wheels).
- OpenBabelFFCalculator je inšpirovaný ase_ff.py z projektu DeepConf.
- Pre OpenBabel 3.2.0+ je odporúčaná inštalácia: pip install openbabel
- Skript je určený pre Linux (používa OpenBabel Python bindings).
- Pri silových poliach, ktoré nie sú dostupné, skript vypíše "NEDOSTUPNÉ"
  a preskočí ich.
- Symbol prvku z OBAtom sa získa cez openbabel.GetSymbol(atomic_num),
  pretože OBElementTable bol odstránený v OpenBabel 3.0 a OBElements
  nie je atribútom modulu openbabel.
- DEBUG výpisy sú dostupné len s --debug (predvolene vypnuté).
- Pri --mace sa použije MACE-MP-0 (small) cez mace_mp; ak MACE nie je
  nainštalované, skript to oznámi a preskočí porovnanie.
- Pri --check-version sa porovná verzia OpenBabel s 3.2.0; ak je staršia,
  vypíše sa varovanie.
"""

import argparse
import json
import subprocess
import sys
import time
import warnings
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import openbabel
from ase import Atoms
from ase.build import molecule, minimize_rotation_and_translation
from ase.calculators.calculator import Calculator, all_properties
from ase.optimize import BFGS
from ase.units import kJ, mol

# Potlačíme varovania (OpenBabel/ASE môžu vypisovať rôzne warningy)
warnings.filterwarnings("ignore")

# ============================================================
# 0. ARGPARSE – možnosti
# ============================================================
parser = argparse.ArgumentParser(
    description="Kontrolný skript pre OpenBabel + ASE na molekule vody (H2O)."
)
parser.add_argument(
    "--debug",
    action="store_true",
    help="Zapne DEBUG výpisy (predvolene vypnuté)",
)
parser.add_argument(
    "--output",
    type=str,
    default=None,
    help="Uloží textový výstup do súboru (napr. kontrola.txt)",
)
parser.add_argument(
    "--json",
    type=str,
    default=None,
    help="Uloží JSON výstup do súboru (napr. vysledky.json)",
)
parser.add_argument(
    "--mace",
    action="store_true",
    help="Pridá porovnanie s MACE-MP-0 (ak je dostupné)",
)
parser.add_argument(
    "--check-version",
    action="store_true",
    help="Skontroluje verziu OpenBabel >= 3.2.0 (varovanie ak staršia)",
)
args = parser.parse_args()

# Ak je --output, presmerujeme výstup do súboru (tee-like)
_output_file = None
if args.output:
    _output_file = open(args.output, "w", encoding="utf-8")

# Uložíme pôvodnú vstavanú print (aby sme predišli rekurzii po premenovaní)
_builtin_print = print

def print_out(*a, **kw):
    """Vypíše na stdout a zároveň do súboru (ak je --output)."""
    _builtin_print(*a, **kw)
    if _output_file is not None:
        _builtin_print(*a, **kw, file=_output_file)

# Nahradíme print v celom skripte
print = print_out

# Začiatok merania celkového času
t_start = time.perf_counter()

# ============================================================
# 0b. VERZIE SOFTVÉRU
# ============================================================
try:
    ob_version = version("openbabel")
except PackageNotFoundError:
    ob_version = "neznáma"

print("=== Verzie softvéru ===")
print(f"ASE:       {__import__('ase').__version__}")
print(f"OpenBabel: {ob_version}")
print(f"Python:    {__import__('sys').version.split()[0]}")

if args.check_version:
    try:
        rc = subprocess.run(["obabel", "-V"], capture_output=True, text=True, check=False)
        if rc.returncode == 0 and rc.stdout.strip():
            print(f"obabel -V: {rc.stdout.strip()}")
        else:
            print("obabel -V: (nepodarilo sa zistiť)")
    except FileNotFoundError:
        print("obabel -V: príkaz 'obabel' nie je v PATH")

    if ob_version != "neznáma":
        try:
            ob_tuple = tuple(int(x) for x in ob_version.split(".")[:2])
            if ob_tuple < (3, 2):
                print(f"VAROVANIE: OpenBabel {ob_version} < 3.2.0 – odporúčame aktualizovať!")
            else:
                print(f"OpenBabel {ob_version} >= 3.2.0 – OK")
        except ValueError:
            print(f"VAROVANIE: nepodarilo sa parsovať verziu OpenBabel: {ob_version}")

print()


# ============================================================
# 1. OpenBabelFFCalculator pre ASE
# ============================================================
class OpenBabelFFCalculator(Calculator):
    """
    ASE Calculator používajúci silové polia OpenBabel.

    Táto trieda prepája ASE s OpenBabel:
    - prijme ASE Atoms
    - vytvorí OpenBabel OBMol
    - nastaví silové pole (UFF, MMFF94, ...)
    - vráti energiu (eV) a sily (eV/Å) do ASE
    """

    implemented_properties = ["energy", "forces"]

    def __init__(self, forcefield="uff", **kwargs):
        super().__init__(**kwargs)
        self.forcefield = forcefield

    def calculate(self, atoms=None, properties=all_properties, system_changes=all_properties):
        super().calculate(atoms, properties, system_changes)

        # 1. ASE Atoms -> OpenBabel OBMol
        obmol = openbabel.OBMol()
        for atom in atoms:
            a = obmol.NewAtom()
            a.SetAtomicNum(int(atom.number))
            a.SetVector(atom.position[0], atom.position[1], atom.position[2])
        obmol.ConnectTheDots()
        obmol.PerceiveBondOrders()

        # 2. Nájdenie silového poľa
        obff = openbabel.OBForceField.FindForceField(self.forcefield)
        if obff is None:
            raise ValueError(f"Silové pole '{self.forcefield}' nie je dostupné v OpenBabel.")
        obff.Setup(obmol)

        # 3. Energia
        energy = obff.Energy() * kJ / mol

        # 4. Sily
        forces = np.zeros((obmol.NumAtoms(), 3))
        for i in range(obmol.NumAtoms()):
            atom = obmol.GetAtom(i + 1)
            grad = obff.GetGradient(atom)
            forces[i] = np.array([grad.GetX(), grad.GetY(), grad.GetZ()]) * kJ / mol

        self.results["energy"] = energy
        self.results["forces"] = forces


# ============================================================
# 2. POMOCNÉ FUNKCIE
# ============================================================
def atoms_from_obmol(obmol):
    """
    Prevod OpenBabel OBMol -> ASE Atoms.
    Symbol prvku sa získa cez openbabel.GetSymbol(atomic_num)
    (v OpenBabel 3.x je GetSymbol priamo v module openbabel).
    """
    symbols = []
    positions = []
    for i in range(1, obmol.NumAtoms() + 1):
        atom = obmol.GetAtom(i)
        symbols.append(openbabel.GetSymbol(atom.GetAtomicNum()))
        positions.append([atom.GetX(), atom.GetY(), atom.GetZ()])
    return Atoms(symbols=symbols, positions=positions)


def internal_coords(atoms):
    """Vráti interné súradnice pre H2O: (r_OH, uhol_HOH)."""
    r_oh = atoms.get_distance(0, 1)
    angle = atoms.get_angle(1, 0, 2)
    return r_oh, angle


def rmsd_aligned(atoms1, atoms2):
    """RMSD po zarovnaní (rotácia + transácia) atoms1 na atoms2."""
    a1 = atoms1.copy()
    a2 = atoms2.copy()
    minimize_rotation_and_translation(a2, a1)
    return np.sqrt(np.mean(np.sum((a1.positions - a2.positions) ** 2, axis=1)))


# ============================================================
# 3. EXPERIMENTÁLNA GEOMETRIA H2O
# ============================================================
r_exp = 0.9578
theta_exp = np.deg2rad(104.48)
exp_atoms = Atoms(
    "OH2",
    positions=[
        [0.0, 0.0, 0.0],
        [0.0,  r_exp * np.sin(theta_exp / 2), -r_exp * np.cos(theta_exp / 2)],
        [0.0, -r_exp * np.sin(theta_exp / 2), -r_exp * np.cos(theta_exp / 2)],
    ],
)

# ============================================================
# 4. DOSTUPNÉ SILOVÉ POLIA
# ============================================================
FORCEFIELDS = ["uff", "mmff94", "mmff94s", "gaff", "ghemical"]

print("=== Dostupné silové polia v OpenBabel ===")
available = []
for ff in FORCEFIELDS:
    obff = openbabel.OBForceField.FindForceField(ff)
    status = "dostupné" if obff is not None else "NEDOSTUPNÉ"
    print(f"  {ff:<10} {status}")
    if obff is not None:
        available.append(ff)
print()

# ============================================================
# 4b. VOLITEĽNE: MACE-MP-0
# ============================================================
mace_calc = None
if args.mace:
    print("=== MACE-MP-0 ===")
    try:
        from mace.calculators import mace_mp
        mace_calc = mace_mp(model="small", device="cpu", default_dtype="float64")
        print("MACE-MP-0 (small) načítané OK")
    except Exception as e:
        print(f"MACE sa nepodarilo načítať: {type(e).__name__}: {e}")
        mace_calc = None
    print()

# ============================================================
# 5. TESTOVANIE KAŽDÉHO SILOVÉHO POĽA
# ============================================================
results = []
out_dir = Path("openbabel_ase_output")
out_dir.mkdir(exist_ok=True)
print(f"Výstupný adresár: {out_dir.resolve()}\n")

for ff_name in available:
    print("=" * 70)
    print(f"SILOVÉ POLE: {ff_name.upper()}")
    print("=" * 70)

    t_ff = time.perf_counter()

    try:
        # --------------------------------------------------------
        # 5a. ASE optimalizácia (BFGS)
        # --------------------------------------------------------
        if args.debug:
            print("  [DEBUG] 5a: ASE optimalizácia – začiatok")
        atoms_ase = molecule("H2O")
        calc = OpenBabelFFCalculator(forcefield=ff_name)
        atoms_ase.calc = calc
        e_init = atoms_ase.get_potential_energy()
        if args.debug:
            print(f"  [DEBUG] 5a: počiatočná energia = {e_init:.6f} eV")

        log_file = out_dir / f"{ff_name}_ase_opt.log"
        traj_file = out_dir / f"{ff_name}_ase_opt.traj"

        opt = BFGS(atoms_ase, logfile=str(log_file), trajectory=str(traj_file))
        opt.run(fmax=0.01)
        if args.debug:
            print(f"  [DEBUG] 5a: BFGS hotový, krokov = {opt.nsteps}")

        e_final = atoms_ase.get_potential_energy()
        r_ase, ang_ase = internal_coords(atoms_ase)
        rmsd_ase = rmsd_aligned(atoms_ase, exp_atoms)

        print("  --- ASE optimalizácia (BFGS) ---")
        print(f"    log súbor:          {log_file}")
        print(f"    traj súbor:         {traj_file}")
        print(f"    Počiatočná energia: {e_init:.6f} eV")
        print(f"    Finálna energia:    {e_final:.6f} eV")
        print(f"    Väzba O-H:          {r_ase:.4f} Å  (exp: {r_exp:.4f} Å | Δ: {r_ase - r_exp:+.4f} Å)")
        print(f"    Uhol H-O-H:         {ang_ase:.2f}°   (exp: 104.48° | Δ: {ang_ase - 104.48:+.2f}°)")
        print(f"    RMSD vs. exp:       {rmsd_ase:.5f} Å")

        # --------------------------------------------------------
        # 5b. Vlastná OpenBabel optimalizácia
        # --------------------------------------------------------
        if args.debug:
            print("  [DEBUG] 5b: OpenBabel optimalizácia – začiatok")
        obmol = openbabel.OBMol()
        for atom in molecule("H2O"):
            a = obmol.NewAtom()
            a.SetAtomicNum(int(atom.number))
            a.SetVector(atom.position[0], atom.position[1], atom.position[2])
        obmol.ConnectTheDots()
        obmol.PerceiveBondOrders()
        if args.debug:
            print(f"  [DEBUG] 5b: OBMol má {obmol.NumAtoms()} atómov")

        obff = openbabel.OBForceField.FindForceField(ff_name)
        if obff is None:
            raise ValueError(f"Silové pole '{ff_name}' nie je dostupné.")
        obff.Setup(obmol)
        if args.debug:
            print(f"  [DEBUG] 5b: Setup OK, energia pred optimalizáciou = {obff.Energy():.6f} kJ/mol")

        obff.ConjugateGradients(500, 1.0e-6)
        if args.debug:
            print(f"  [DEBUG] 5b: ConjugateGradients OK, energia po = {obff.Energy():.6f} kJ/mol")

        obff.GetCoordinates(obmol)
        if args.debug:
            print("  [DEBUG] 5b: GetCoordinates(obmol) OK")

        atoms_ob = atoms_from_obmol(obmol)
        r_ob, ang_ob = internal_coords(atoms_ob)
        rmsd_ob = rmsd_aligned(atoms_ob, exp_atoms)

        print("  --- OpenBabel optimalizácia (ConjugateGradients) ---")
        print(f"    Väzba O-H:          {r_ob:.4f} Å  (exp: {r_exp:.4f} Å | Δ: {r_ob - r_exp:+.4f} Å)")
        print(f"    Uhol H-O-H:         {ang_ob:.2f}°   (exp: 104.48° | Δ: {ang_ob - 104.48:+.2f}°)")
        print(f"    RMSD vs. exp:       {rmsd_ob:.5f} Å")

        # --------------------------------------------------------
        # 5c. Porovnanie ASE vs. OpenBabel
        # --------------------------------------------------------
        rmsd_cross = rmsd_aligned(atoms_ase, atoms_ob)
        print("  --- Porovnanie ASE vs. OpenBabel ---")
        print(f"    Δ r(O-H):           {r_ase - r_ob:+.4f} Å")
        print(f"    Δ uhol:             {ang_ase - ang_ob:+.2f}°")
        print(f"    RMSD (ASE vs. OB):  {rmsd_cross:.5f} Å")

        # --------------------------------------------------------
        # 5d. Voliteľne: porovnanie s MACE-MP-0
        # --------------------------------------------------------
        mace_data = None
        if mace_calc is not None:
            try:
                atoms_mace = molecule("H2O")
                atoms_mace.calc = mace_calc
                opt_m = BFGS(atoms_mace, logfile=None)
                opt_m.run(fmax=0.01)
                r_mace, ang_mace = internal_coords(atoms_mace)
                rmsd_mace_exp = rmsd_aligned(atoms_mace, exp_atoms)
                rmsd_mace_ase = rmsd_aligned(atoms_mace, atoms_ase)
                e_mace = atoms_mace.get_potential_energy()
                print("  --- MACE-MP-0 (small) ---")
                print(f"    Energia:            {e_mace:.6f} eV")
                print(f"    Väzba O-H:          {r_mace:.4f} Å  (exp: {r_exp:.4f} Å | Δ: {r_mace - r_exp:+.4f} Å)")
                print(f"    Uhol H-O-H:         {ang_mace:.2f}°   (exp: 104.48° | Δ: {ang_mace - 104.48:+.2f}°)")
                print(f"    RMSD vs. exp:       {rmsd_mace_exp:.5f} Å")
                print(f"    RMSD vs. ASE({ff_name}): {rmsd_mace_ase:.5f} Å")
                mace_data = {
                    "energy": e_mace,
                    "r_oh": r_mace,
                    "angle": ang_mace,
                    "rmsd_exp": rmsd_mace_exp,
                    "rmsd_vs_ase": rmsd_mace_ase,
                }
            except Exception as e:
                print(f"  MACE porovnanie zlyhalo: {type(e).__name__}: {e}")

        elapsed = time.perf_counter() - t_ff
        print(f"  Čas:                  {elapsed:.3f} s")

        results.append({
            "forcefield": ff_name,
            "ok": True,
            "energy": e_final,
            "r_ase": r_ase,
            "ang_ase": ang_ase,
            "rmsd_ase": rmsd_ase,
            "r_ob": r_ob,
            "ang_ob": ang_ob,
            "rmsd_ob": rmsd_ob,
            "rmsd_cross": rmsd_cross,
            "time": elapsed,
            "log_file": str(log_file),
            "traj_file": str(traj_file),
            "mace": mace_data,
        })

    except Exception as e:
        elapsed = time.perf_counter() - t_ff
        if args.debug:
            import traceback
            print(f"  [DEBUG] CHYBA: {type(e).__name__}: {e!r}")
            print(f"  [DEBUG] Traceback:")
            for line in traceback.format_exc().splitlines():
                print(f"    {line}")
        else:
            print(f"  CHYBA: {type(e).__name__}: {e!r}")
        print(f"  Čas: {elapsed:.3f} s")
        results.append({
            "forcefield": ff_name,
            "ok": False,
            "error": f"{type(e).__name__}: {e!r}",
            "time": elapsed,
        })

    print()

# ============================================================
# 6. SÚHRNNÉ TABUĽKY
# ============================================================
print("=" * 70)
print("SÚHRNNÁ TABUĽKA")
print("=" * 70)

print("\n--- ASE optimalizácia ---")
print(f"{'Pole':<10} {'O-H':<8} {'Δ O-H':<8} {'Uhol':<8} {'Δ uhol':<8} {'RMSD':<8} {'Čas':<6}")
print("-" * 70)
for r in results:
    if r["ok"]:
        print(
            f"{r['forcefield']:<10} "
            f"{r['r_ase']:<8.4f} "
            f"{r['r_ase'] - r_exp:<+8.4f} "
            f"{r['ang_ase']:<8.2f} "
            f"{r['ang_ase'] - 104.48:<+8.2f} "
            f"{r['rmsd_ase']:<8.5f} "
            f"{r['time']:<6.3f}"
        )
    else:
        print(f"{r['forcefield']:<10} CHYBA: {r.get('error', '')}")

print("\n--- OpenBabel optimalizácia ---")
print(f"{'Pole':<10} {'O-H':<8} {'Δ O-H':<8} {'Uhol':<8} {'Δ uhol':<8} {'RMSD':<8}")
print("-" * 70)
for r in results:
    if r["ok"]:
        print(
            f"{r['forcefield']:<10} "
            f"{r['r_ob']:<8.4f} "
            f"{r['r_ob'] - r_exp:<+8.4f} "
            f"{r['ang_ob']:<8.2f} "
            f"{r['ang_ob'] - 104.48:<+8.2f} "
            f"{r['rmsd_ob']:<8.5f}"
        )
    else:
        print(f"{r['forcefield']:<10} CHYBA")

print("\n--- Porovnanie ASE vs. OpenBabel ---")
print(f"{'Pole':<10} {'Δ r(O-H)':<10} {'Δ uhol':<10} {'RMSD':<10}")
print("-" * 70)
for r in results:
    if r["ok"]:
        print(
            f"{r['forcefield']:<10} "
            f"{r['r_ase'] - r['r_ob']:<+10.4f} "
            f"{r['ang_ase'] - r['ang_ob']:<+10.2f} "
            f"{r['rmsd_cross']:<10.5f}"
        )
    else:
        print(f"{r['forcefield']:<10} CHYBA")

print("\n--- Poznámka k mmff94 vs. mmff94s ---")
print("  Pre H2O sú výsledky mmff94 a mmff94s identické (rovnaká parameterizácia")
print("  pre vodu). Pre iné molekuly (napr. s funkčnými skupinami) sa môžu líšiť –")
print("  mmff94s je 'static' varianta optimalizovaná na minimalizáciu energie.")

if any(r.get("mace") for r in results if r["ok"]):
    print("\n--- MACE-MP-0 (small) porovnanie ---")
    print(f"{'Pole':<10} {'MACE O-H':<10} {'MACE uhol':<10} {'RMSD vs exp':<12} {'RMSD vs ASE':<12}")
    print("-" * 70)
    for r in results:
        if r["ok"] and r.get("mace"):
            m = r["mace"]
            print(
                f"{r['forcefield']:<10} "
                f"{m['r_oh']:<10.4f} "
                f"{m['angle']:<10.2f} "
                f"{m['rmsd_exp']:<12.5f} "
                f"{m['rmsd_vs_ase']:<12.5f}"
            )

# ============================================================
# 7. JSON VÝSTUP
# ============================================================
if args.json:
    json_data = {
        "verzie": {
            "ase": __import__("ase").__version__,
            "openbabel": ob_version,
            "python": sys.version.split()[0],
        },
        "experiment": {
            "r_oh": r_exp,
            "angle": 104.48,
        },
        "vysledky": results,
    }
    with open(args.json, "w", encoding="utf-8") as f:
        json.dump(json_data, f, indent=2, ensure_ascii=False)
    print(f"\nJSON výstup uložený do: {args.json}")

# ============================================================
# 8. CELKOVÝ ČAS
# ============================================================
t_total = time.perf_counter() - t_start
print()
print("=" * 70)
print("CELKOVÝ STRÁVENÝ ČAS")
print("=" * 70)
print(f"Celkový čas skriptu: {t_total:.3f} s")
print(f"Počet testovaných silových polí: {len(available)}")
ok_results = [r for r in results if r["ok"]]
if ok_results:
    print(f"Priemerný čas na silové pole: {sum(r['time'] for r in ok_results) / len(ok_results):.3f} s")
print(f"Výstupné súbory (log, traj): {out_dir.resolve()}")

# Zatvorenie výstupného súboru
if _output_file is not None:
    _output_file.close()
