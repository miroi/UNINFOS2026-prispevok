#!/usr/bin/env python3
r"""
kontrola_nwchem.py
==================

Kontrolný skript pre NWChem (DFT) + ASE na molekule H2.

ÚČEL
----
Skript overuje funkčnosť prepojenia NWChem (kvantová chémia, DFT)
a ASE (optimalizácia geometrie, vibrácie) na molekule H2.
Slúži ako diagnostický nástroj pre výučbové prostredie počítačového
molekulového modelovania – overí, že NWChem je nainštalovaný, že funguje
ako ASE Calculator a že poskytuje zmysluplné geometrické a spektrálne
výsledky.

ČO SKRIPT KONTROLUJE
--------------------
1. Experimentálne referenčné hodnoty pre H2 (NIST):
   - r_e(H-H) = 0.7414 Å
   - harmonická frekvencia ω_e = 4401.2 cm^-1

2. ASE optimalizácia:
   - vytvorí H2 s natiahnutou väzbou (0.80 Å)
   - pripojí NWChem Calculator (B3LYP/6-31G*)
   - spustí BFGS optimalizáciu (fmax=0.005 eV/Å)
   - uloží trajektóriu do h2_optimization.traj
   - vypíše r(H-H) a porovná s experimentom

3. ASE vibrácie:
   - spustí Vibrations (finite differences)
   - vypíše harmonickú frekvenciu a porovná s experimentom

4. Vlastná NWChem optimalizácia + frekvencia (jeden vstup):
   - vytvorí NWChem vstupný súbor (.nw) s "task dft optimize" a "task dft freq"
   - spustí NWChem binárku priamo (mpirun -np N nwchem)
   - presmeruje stdout do .nwo súboru
   - načíta optimalizovanú geometriu z .nwo súboru (Final sekcia)
   - načíta frekvenciu z .nwo súboru (Frequency / P.Frequency)
   - vypíše r(H-H) a frekvenciu, porovná s experimentom

5. Porovnanie ASE vs. NWChem (natívna optimalizácia a frekvencia).

6. Súhrnná štatistika a celkový strávený čas.

EXPERIMENTÁLNE HODNOTY (NIST)
-----------------------------
  r_e(H-H)   = 0.7414 Å
  ω_e(H-H)   = 4401.2 cm^-1

POUŽITIE
--------
    python kontrola_nwchem.py
    python kontrola_nwchem.py --debug

POZNÁMKY
--------
- Skript predpokladá NWChem >= 7.x (conda-forge balík `nwchem`).
- NWChem Calculator je importovaný z `ase.calculators.nwchem`.
- Metóda B3LYP/6-31G* je DFT s hybridným funkcionálom.
- Počet MPI rankov sa nastaví na počet dostupných CPU jadier (os.cpu_count()).
- Skript je určený pre Linux (používa NWChem binárku cez mpirun).
- Vlastná NWChem optimalizácia a frekvencia používajú priame volanie
  NWChem binárky (subprocess) s mpirun.
- Formát NWChem vstupného súboru (.nw) je jednoduchý textový formát.
- NWChem vypisuje výsledky na stdout, preto pri priamom volaní
  presmerujeme stdout do .nwo súboru (subprocess.run s stdout=f_out).
- Vlastný NWChem vstup obsahuje "task dft optimize" aj "task dft freq" –
  frekvencia sa počíta na optimalizovanej geometrii (v jednom behu).
- Parser hľadá:
  * r(H-H): sekcia "Final and change from initial internal coordinates"
            (fallback: posledný výskyt "Stretch 1 2 <cislo>")
  * freq: všetky riadky "Frequency ..." a "P.Frequency ...",
          vyfiltruje hodnoty > 10 cm^-1 a vezme maximum
- S --debug sa vypíšu diagnostické informácie o tom, čo parser našiel.
"""

import argparse
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from ase.build import molecule
from ase.calculators.nwchem import NWChem
from ase.optimize import BFGS
from ase.vibrations import Vibrations


# ============================================================
# 0. ARGPARSE
# ============================================================
parser = argparse.ArgumentParser(
    description="Kontrolný skript pre NWChem + ASE na molekule H2."
)
parser.add_argument(
    "--debug",
    action="store_true",
    help="Zapne DEBUG výpisy (predvolene vypnuté)",
)
args = parser.parse_args()

# ============================================================
# 0b. NASTAVENIE POČTU MPI RANKOV
# ============================================================
n_cores = os.cpu_count() or 6
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NWCHEM_COMMAND"] = f"mpirun -np {n_cores} nwchem"

# Začiatok merania celkového času
t_start = time.perf_counter()

# ============================================================
# 1. EXPERIMENTÁLNE HODNOTY PRE H2
# ============================================================
r_exp = 0.7414
freq_exp = 4401.2

print(f"Metoda: B3LYP/6-31G* | MPI ranky: {n_cores} | debug: {args.debug}\n")


# ============================================================
# 2. POMOCNÉ FUNKCIE
# ============================================================
def write_nwchem_input_opt_freq(path, atoms, xc="b3lyp", basis="6-31g*"):
    """
    Zapíše NWChem vstupný súbor (.nw) s optimalizáciou AJ frekvenciou
    v jednom behu. Frekvencia sa počíta na optimalizovanej geometrii.

    Formát NWChem:
      start <job>
      geometry units angstroms
        <symbol> x y z
      end
      basis
        * library <basis>
      end
      dft
        xc <xc>
      end
      task dft optimize
      task dft freq
    """
    lines = []
    lines.append(f"start {path.stem}")
    lines.append("geometry units angstroms")
    for atom in atoms:
        sym = atom.symbol
        x, y, z = atom.position
        lines.append(f"  {sym} {x:12.6f} {y:12.6f} {z:12.6f}")
    lines.append("end")
    lines.append("basis")
    lines.append(f"  * library {basis}")
    lines.append("end")
    lines.append("dft")
    lines.append(f"  xc {xc}")
    lines.append("end")
    lines.append("task dft optimize")
    lines.append("task dft freq")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def read_nwchem_out(path, debug=False):
    """
    Prečíta NWChem .nwo súbor a vráti slovník s výsledkami:
    - r_hh: dĺžka väzby H-H (Å) z optimalizovanej geometrie
    - freq: harmonická frekvencia (cm^-1)

    Pre vzdialenosť:
      1) prioritne hľadá v sekcii "Final and change from initial
         internal coordinates" (obsahuje finálnu optimalizovanú hodnotu)
      2) fallback: posledný výskyt "Stretch 1 2 <cislo>" v celom súbore

    Pre frekvenciu:
      prejde všetky riadky začínajúce "Frequency" alebo "P.Frequency",
      vyfiltruje hodnoty > 10 cm^-1 (ignoruje translačné/rotačné módy
      blízke nule) a vezme maximum (H-H stretching).
    """
    results = {"r_hh": None, "freq": None}
    with open(path, "r") as f:
        text = f.read()

    if debug:
        print(f"  [DEBUG] Čítam {path} ({len(text)} znakov)")

    # ---------- Vzdialenosť H-H ----------
    # 1) Prioritne zo sekcie "Final and change from initial internal coordinates"
    m = re.search(
        r"Final and change from initial internal coordinates.*?"
        r"Stretch\s+1\s+2\s+([\d.]+)",
        text,
        re.DOTALL,
    )
    if m:
        try:
            results["r_hh"] = float(m.group(1))
            if debug:
                print(f"  [DEBUG] r(H-H) z 'Final' sekcie: {results['r_hh']}")
        except ValueError:
            pass

    # 2) Fallback: posledný výskyt "Stretch 1 2 <cislo>" v celom súbore
    if results["r_hh"] is None:
        matches = re.findall(r"Stretch\s+1\s+2\s+([\d.]+)", text)
        if matches:
            try:
                results["r_hh"] = float(matches[-1])
                if debug:
                    print(
                        f"  [DEBUG] r(H-H) posledný výskyt "
                        f"(z {len(matches)}): {results['r_hh']}"
                    )
            except ValueError:
                pass

    if results["r_hh"] is None and debug:
        print("  [DEBUG] r(H-H) sa nenašlo – hľadám relevantné riadky:")
        for line in text.splitlines():
            if "stretch" in line.lower():
                print(f"    {line.strip()}")

    # ---------- Frekvencia ----------
    # NWChem vypisuje napr.:
    #   Frequency         -2.38       -2.38       -0.54       -0.54        0.48     4453.12
    #   P.Frequency        0.00        0.00        0.00        0.00        0.00     4453.12
    # Prejdeme všetky takéto riadky, vyfiltrujeme hodnoty > 10 cm^-1
    # (translačné/rotačné módy sú ~0 alebo záporné), vezmeme maximum.
    all_freqs = []
    for line in text.splitlines():
        s = line.strip()
        if not (s.startswith("Frequency") or s.startswith("P.Frequency")):
            continue
        # odstráň prefix ("Frequency" alebo "P.Frequency")
        parts = s.split(None, 1)
        if len(parts) < 2:
            continue
        rest = parts[1]
        for tok in rest.split():
            try:
                val = float(tok)
                if val > 10.0:
                    all_freqs.append(val)
            except ValueError:
                pass

    if all_freqs:
        results["freq"] = max(all_freqs)
        if debug:
            print(
                f"  [DEBUG] freq = {results['freq']} "
                f"(z {len(all_freqs)} kandidátov)"
            )

    if results["freq"] is None and debug:
        print("  [DEBUG] freq sa nenašlo – hľadám relevantné riadky:")
        for line in text.splitlines():
            if "frequency" in line.lower():
                print(f"    {line.strip()[:120]}")

    return results


# ============================================================
# 3. ASE OPTIMALIZÁCIA (BFGS + NWChem Calculator)
# ============================================================
print("=" * 70)
print("ASE OPTIMALIZACIA (BFGS + NWChem DFT)")
print("=" * 70)

atoms_ase = molecule("H2")
atoms_ase.set_distance(0, 1, 0.80)

atoms_ase.calc = NWChem(
    label="h2_nwchem_ase",
    theory="dft",
    xc="b3lyp",
    basis="6-31g*",
    task="gradient",
)

print(f"Spustam ASE BFGS optimalizaciu na {n_cores} MPI rankoch...")
t_ase = time.perf_counter()
opt = BFGS(atoms_ase, trajectory="h2_optimization.traj", logfile=None)
opt.run(fmax=0.005)
elapsed_ase = time.perf_counter() - t_ase

r_ase = atoms_ase.get_distance(0, 1)
r_diff_ase = r_ase - r_exp
r_pct_ase = (r_diff_ase / r_exp) * 100.0

print(f"Skonvergované v {opt.nsteps} BFGS krokoch ({elapsed_ase:.2f} s)")
print(
    f"  r(H-H) = {r_ase:.4f} A (exp: {r_exp:.4f} A, "
    f"diff: {r_diff_ase:+.4f} A, {r_pct_ase:+.2f}%)\n"
)

# ============================================================
# 4. ASE VIBRÁCIE (finite differences)
# ============================================================
print("=" * 70)
print("ASE VIBRACIE (finite differences)")
print("=" * 70)

vib_dir = "vib_h2"
if os.path.exists(vib_dir):
    shutil.rmtree(vib_dir)

print("Spustam ASE Vibrations...")
t_vib = time.perf_counter()
vib = Vibrations(atoms_ase, name=vib_dir)
vib.run()
freqs_cm1 = vib.get_frequencies().real
# Filtruj imaginárne/translačné módy (<= 10 cm^-1)
freqs_valid = freqs_cm1[freqs_cm1 > 10.0]
freq_ase = float(np.max(freqs_valid)) if len(freqs_valid) else float("nan")
vib.clean()
elapsed_vib = time.perf_counter() - t_vib

f_diff_ase = freq_ase - freq_exp
f_pct_ase = (f_diff_ase / freq_exp) * 100.0

print(f"Hotové ({elapsed_vib:.2f} s)")
print(
    f"  omega(H-H) = {freq_ase:.1f} cm^-1 (exp: {freq_exp:.1f} cm^-1, "
    f"diff: {f_diff_ase:+.1f} cm^-1, {f_pct_ase:+.2f}%)\n"
)

# ============================================================
# 5. VLASTNÁ NWChem OPTIMALIZÁCIA + FREKVENCIA (jeden vstup)
# ============================================================
print("=" * 70)
print("VLASTNA NWChem OPTIMALIZACIA + FREKVENCIA (jeden vstup)")
print("=" * 70)

nwchem_dir = Path("nwchem_native")
nwchem_dir.mkdir(exist_ok=True)

atoms_nw = molecule("H2")
atoms_nw.set_distance(0, 1, 0.80)

nw_input = nwchem_dir / "h2_opt_freq.nw"
nw_out = nwchem_dir / "h2_opt_freq.nwo"

# Vstup obsahuje "task dft optimize" AJ "task dft freq"
write_nwchem_input_opt_freq(nw_input, atoms_nw)
print(f"NWChem vstupny subor: {nw_input}")
print("Klucove slova: task dft optimize + task dft freq")

print(f"Spustam NWChem binarku (mpirun -np {n_cores} nwchem)...")
t_nw = time.perf_counter()
elapsed_nw = 0.0
try:
    with open(nw_out, "w") as f_out:
        result = subprocess.run(
            ["mpirun", "-np", str(n_cores), "nwchem", nw_input.name],
            cwd=str(nwchem_dir),
            stdout=f_out,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
    elapsed_nw = time.perf_counter() - t_nw
    if result.returncode != 0:
        print(f"NWChem varovanie: returncode={result.returncode}")
        if result.stderr:
            print(f"stderr: {result.stderr[:500]}")
except FileNotFoundError:
    print("CHYBA: prikaz 'mpirun' alebo 'nwchem' nie je v PATH")
    elapsed_nw = 0.0

# Načítame výsledky z .nwo súboru
r_nw = None
freq_nw = None

# Preddefinuj diff premenné (robustnosť voči NameError pri tlači)
r_diff_nw = float("nan")
f_diff_nw = float("nan")
r_pct_nw = float("nan")
f_pct_nw = float("nan")

if nw_out.exists():
    res = read_nwchem_out(nw_out, debug=args.debug)
    r_nw = res["r_hh"]
    freq_nw = res["freq"]

    if r_nw is not None:
        r_diff_nw = r_nw - r_exp
        r_pct_nw = (r_diff_nw / r_exp) * 100.0
    if freq_nw is not None:
        f_diff_nw = freq_nw - freq_exp
        f_pct_nw = (f_diff_nw / freq_exp) * 100.0

    if r_nw is not None and freq_nw is not None:
        print(f"NWChem hotovy ({elapsed_nw:.2f} s)")
        print(
            f"  r(H-H) = {r_nw:.4f} A (exp: {r_exp:.4f} A, "
            f"diff: {r_diff_nw:+.4f} A, {r_pct_nw:+.2f}%)"
        )
        print(
            f"  omega(H-H) = {freq_nw:.1f} cm^-1 (exp: {freq_exp:.1f} cm^-1, "
            f"diff: {f_diff_nw:+.1f} cm^-1, {f_pct_nw:+.2f}%)\n"
        )
    elif r_nw is not None or freq_nw is not None:
        print(
            f"NWChem hotovy ({elapsed_nw:.2f} s), "
            f"ale podarilo sa precitat len cast:"
        )
        if r_nw is not None:
            print(f"  r(H-H) = {r_nw:.4f} A")
        if freq_nw is not None:
            print(f"  omega(H-H) = {freq_nw:.1f} cm^-1")
        print()
    else:
        print(
            f"NWChem hotovy ({elapsed_nw:.2f} s), "
            f"ale nepodarilo sa precitat r(H-H) ani frekvenciu\n"
        )
else:
    print(f"CHYBA: .nwo subor {nw_out} neexistuje\n")

# ============================================================
# 6. POROVNANIE ASE vs. NWChem
# ============================================================
print("=" * 70)
print("POROVNANIE ASE vs. NWChem")
print("=" * 70)

r_nw_s = f"{r_nw:.4f}" if r_nw is not None else "nan"
f_nw_s = f"{freq_nw:.1f}" if freq_nw is not None else "nan"
dr_ase_nw = f"{r_ase - r_nw:+.4f}" if r_nw is not None else "nan"
df_ase_nw = f"{freq_ase - freq_nw:+.1f}" if freq_nw is not None else "nan"

print(
    f"{'Property':<18} | {'ASE (BFGS)':<12} | "
    f"{'NWChem (native)':<14} | {'d (ASE-NWChem)':<14}"
)
print("-" * 74)
print(f"{'r(H-H) [A]':<18} | {r_ase:<12.4f} | {r_nw_s:<14} | {dr_ase_nw:<14}")
print(
    f"{'omega(H-H) [cm^-1]':<18} | {freq_ase:<12.1f} | "
    f"{f_nw_s:<14} | {df_ase_nw:<14}"
)
print()

# ============================================================
# 7. SÚHRNNÁ TABUĽKA VS. EXPERIMENT
# ============================================================
print("=" * 70)
print("SUHRNNA TABULKA VS. EXPERIMENT")
print("=" * 70)

header = (
    f"{'Property':<18} | {'ASE':<10} | {'NWChem':<10} | "
    f"{'Experiment':<10} | {'d ASE':<8} | {'d NWChem':<8}"
)
print(header)
print("-" * len(header))
print(
    f"{'r(H-H) [A]':<18} | {r_ase:<10.4f} | {r_nw_s:<10} | "
    f"{r_exp:<10.4f} | {r_diff_ase:<+8.4f} | {r_diff_nw:<+8.4f}"
)
print(
    f"{'omega(H-H) [cm^-1]':<18} | {freq_ase:<10.1f} | {f_nw_s:<10} | "
    f"{freq_exp:<10.1f} | {f_diff_ase:<+8.1f} | {f_diff_nw:<+8.1f}"
)
print("=" * len(header))

# ============================================================
# 8. CELKOVÝ ČAS
# ============================================================
t_total = time.perf_counter() - t_start
print()
print("=" * 70)
print("CELKOVY STRAVENY CAS")
print("=" * 70)
print(f"Celkovy cas skriptu:     {t_total:.3f} s")
print(f"  - ASE BFGS:            {elapsed_ase:.3f} s ({opt.nsteps} krokov)")
print(f"  - ASE Vibrations:      {elapsed_vib:.3f} s")
print(f"  - NWChem native opt+freq: {elapsed_nw:.3f} s")
print(f"Pocet MPI rankov:        {n_cores}")
print(f"Vystupne subory:         {nwchem_dir.resolve()}")

# Zoznam .traj súborov
traj_files = sorted(
    filename
    for filename in os.listdir(".")
    if filename.lower().endswith(".traj") and os.path.isfile(filename)
)
print("\nASE trajectory files (.traj):")
if traj_files:
    for filename in traj_files:
        print(f"  {filename} ({os.path.getsize(filename)} bytes)")
else:
    print("  No .traj files found.")
